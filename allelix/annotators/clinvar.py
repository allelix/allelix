# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""ClinVar annotator. Source-attributed pathogenicity calls (ADR-0003).

ADR-0021: per-build SQLite caches. ClinVar publishes separate VCFs for
GRCh37 and GRCh38, and the strand orientation of REF/ALT can invert
between builds for the ~0.4% of the genome where the reference
assembly was rebuilt. Carrier-rule matches (ADR-0007) MUST be done
against the same build the user's data is on. The annotator holds one
SQLite cache per build (`clinvar.GRCh37.sqlite`, `clinvar.GRCh38.sqlite`)
and dispatches per-variant by `variant.build`.
"""

from __future__ import annotations

import contextlib
import logging
import os
import re
import sqlite3
from array import array
from bisect import bisect_left
from typing import TYPE_CHECKING, ClassVar

from allelix.annotators.base import Annotator, LicenseDescriptor, variant_locus
from allelix.databases import manager as _manager_module
from allelix.databases import sidecar as _sidecar
from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
from allelix.databases.cache_state import (
    READY,
    CacheState,
    CacheStatus,
    cache_state,
    connect_readonly,
)
from allelix.databases.loader_utils import (
    UnrecoveredJournalError,
    publish_cache,
    settle_for_publication,
)
from allelix.databases.manager import (
    CLINVAR_BUILD_LOG,
    CONTRIBUTES_TO_AGGREGATE,
    OUTSIDE_AGGREGATE_CONFLICTING,
    aggregate_germline_term,
    clinvar_condition_names,
    download,
    fetch_remote_text,
    get_database_info,
    get_database_record_count,
    is_disease_classification,
    is_pathogenic_aggregate,
    last_probe_failure_reason,
    load_clinvar_tsv,
    set_probe_failure_reason,
    verify_file_hash,
)
from allelix.databases.staging import owned_directory
from allelix.models import DI_ALLELES, NO_CALL_MARKER, Annotation, diploid_label
from allelix.parsers._helpers import normalize_chromosome
from allelix.utils.allele import (
    complement,
    resolve_rsid_at_locus,
    trim_allele_pair,
)
from allelix.utils.allele import is_rsid as _is_rsid
from allelix.utils.build_detect import BUILD_GRCH37, BUILD_GRCH38

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
    from pathlib import Path

    from allelix.models import Variant

logger = logging.getLogger(__name__)

CLINVAR_SUPPORTED_BUILDS: tuple[str, ...] = ("GRCh37", "GRCh38")

_BATCH_CHUNK = 500  # SQLite default SQLITE_MAX_VARIABLE_NUMBER is 999


# ADR-0071: the sections this version writes to and reads from a ClinVar
# sidecar. A change to any section's query is a new kind, so an older
# sidecar reads as missing.
_SIDECAR_KIND = "clinvar:4"
# The one-base REF == ALT rows ``reference_carried_sites`` reduces.
_REFERENCE_CARRIED_SQL = (
    "SELECT DISTINCT chromosome, position, ref, rsid, normal_allele "
    "FROM clinvar_variants WHERE ref = alt AND length(ref) = 1 AND rsid <> ''"
)
# Every distinct locus of the cache (L2): the position queries skip a
# position the cache does not hold, as it would return no row.
_LOCI_SQL = "SELECT DISTINCT chromosome, position FROM clinvar_variants ORDER BY 1, 2"
# Canonical normalized P/LP clinical_significance labels shared with
# same_gene_hets.py so the VCF hom-ref watch and grouping never diverge.
QUALIFYING_PLP_LABELS: frozenset[str] = frozenset(
    {
        "pathogenic",
        "likely_pathogenic",
        "pathogenic/likely_pathogenic",
        "pathogenic,_low_penetrance",
        "likely_pathogenic,_low_penetrance",
    }
)
# Un-capped P/LP rows whose normalized positions bound hom-ref phase contradiction
# tracking during VCF analysis (including reference-carried P/LP loci).
_PLP_PHASE_SQL = (
    "SELECT chromosome, position, ref, alt, clinical_significance "
    "FROM clinvar_variants "
    "WHERE position > 0 AND outside_aggregate = 0 "
    "AND REPLACE(LOWER(TRIM(clinical_significance)), ' ', '_') IN ("
    + ", ".join(f"'{label}'" for label in sorted(QUALIFYING_PLP_LABELS))
    + ")"
)


def _collect_plp_phase_loci(conn: sqlite3.Connection) -> dict[str, array[int]]:
    """Normalized per-chromosome sorted positions of un-capped ClinVar P/LP rows."""
    by_chrom: dict[str, set[int]] = {}
    for chrom, pos, ref, alt, clnsig in conn.execute(_PLP_PHASE_SQL):
        if not chrom or _normalize_clnsig(clnsig or "") not in QUALIFYING_PLP_LABELS:
            continue
        ipos = int(pos)
        ref_u = (ref or "").upper()
        alt_u = (alt or "").upper()
        positions = by_chrom.setdefault(normalize_chromosome(chrom), set())
        if ref_u and alt_u and ref_u != alt_u:
            positions.add(trim_allele_pair(ipos, ref_u, alt_u)[0])
        elif ref_u and len(ref_u) > 1:
            # Multi-base reference-carried rows (e.g. CA>CA at 1:100) can match a
            # heterozygous call whose trimmed position lies anywhere in REF's span.
            positions.update(range(ipos, ipos + len(ref_u)))
        else:
            positions.add(ipos)
    return {chrom: array("q", sorted(positions)) for chrom, positions in sorted(by_chrom.items())}


_MD5_HEX_RE = re.compile(r"^[0-9a-fA-F]{32}$")
_CHECKSUM_MAX_BYTES = 4096


def _fetch_checksum(source_url: str) -> str | None:
    """Read a bounded MD5 sidecar associated with this source's basename."""
    body = fetch_remote_text(source_url + ".md5", max_bytes=_CHECKSUM_MAX_BYTES)
    if not body or len(body.encode("utf-8")) > _CHECKSUM_MAX_BYTES:
        if body is not None and not last_probe_failure_reason():
            set_probe_failure_reason("empty or oversized checksum response")
        return None
    expected_name = source_url.rsplit("/", 1)[-1]
    digests: set[str] = set()
    for line in body.splitlines():
        parts = line.split(None, 1)
        if not parts:
            continue
        if not _MD5_HEX_RE.fullmatch(parts[0]):
            set_probe_failure_reason("unreadable checksum response")
            return None
        if len(parts) == 2:
            filename = parts[1].strip().removeprefix("*")
            if filename.rsplit("/", 1)[-1] != expected_name:
                set_probe_failure_reason("checksum filename mismatch")
                return None
        digests.add(parts[0].lower())
    if len(digests) != 1:
        set_probe_failure_reason("unreadable checksum response")
        return None
    return digests.pop()


def _holds_no_database(path: Path) -> bool:
    """True when ``path`` is readable but not an SQLite database, or one with no tables.

    A file that cannot be read, or a database that is locked, is not judged
    here: it raises, or keeps its cache, as before.
    """
    if not os.access(path, os.R_OK):
        return False
    try:
        with contextlib.closing(connect_readonly(path)) as conn:
            tables = conn.execute("SELECT COUNT(*) FROM sqlite_master").fetchone()[0]
    except sqlite3.OperationalError:
        return False
    except sqlite3.DatabaseError:
        return True
    return tables == 0


def clinvar_db_filename(build: str) -> str:
    """Per-build cache filename. Two coexisting SQLite files per data_dir."""
    return f"clinvar.{build}.sqlite"


def clinvar_record_name(build: str) -> str:
    """`database_versions` row name for a given build."""
    return f"clinvar.{build}"


# Allelix-derived magnitude scoring from ClinVar's CLNSIG. See ADR-0008.
_CLNSIG_MAGNITUDE: dict[str, float] = {
    "pathogenic": 9.0,
    "pathogenic/likely_pathogenic": 8.5,
    "likely_pathogenic": 7.0,
    "drug_response": 6.5,
    "risk_factor": 6.0,
    "uncertain_significance": 4.0,
    "conflicting_interpretations_of_pathogenicity": 4.0,
    "conflicting_classifications_of_pathogenicity": 4.0,
    # ADR-0045: the per-submission terms ClinVar uses beside the five-tier
    # scale.
    "pathogenic,_low_penetrance": 7.5,
    "likely_pathogenic,_low_penetrance": 6.5,
    "established_risk_allele": 6.0,
    "confers_sensitivity": 6.0,
    "likely_risk_allele": 5.0,
    "affects": 5.0,
    "protective": 5.0,
    "vus-high": 4.5,
    "uncertain_risk_allele": 4.0,
    "vus-mid": 4.0,
    "vus-low": 3.5,
    "not_provided": 2.0,
    "no_classification_for_the_single_variant": 2.0,
    "likely_benign": 2.0,
    "benign/likely_benign": 1.5,
    "benign": 1.0,
}


_BENIGN_CLNSIGS = frozenset({"benign", "likely_benign", "benign/likely_benign"})

# ADR-0045: when ClinVar's own aggregate classification of the variant is
# one of these, a submission is scored no higher than the aggregate.
_AGGREGATE_CAP: dict[str, float] = {
    "conflicting classifications of pathogenicity": 4.0,
    "benign": 1.0,
    "likely benign": 2.0,
    "benign/likely benign": 1.5,
}
# ADR-0045: an outranked P/LP submission whose review tier holds other
# disease classifications is scored as Conflicting.
_OUTSIDE_CONFLICT_CAP = 4.0
# ADR-0045 amendment (2.6.0): under these aggregates the top tier did not
# call the variant P/LP, so an outranked P/LP submission is scored as
# Conflicting too, even when its own tier agrees.
_OUTRANKED_CAPPED_TERMS = frozenset({"likely risk allele", "other"})


def _scored_magnitude(own: float, clnsig: str, aggregate: str, outside_aggregate: int) -> float:
    """A submission's magnitude, capped by ClinVar's view of the variant (ADR-0045).

    The aggregate's germline term judges disease classifications only. A
    drug response, risk factor or similar submission under "Benign; risk
    factor" is a different kind of claim and keeps its own magnitude.
    """
    if not is_disease_classification(clnsig):
        return own
    term = aggregate_germline_term(aggregate)
    cap = _AGGREGATE_CAP.get(term)
    if outside_aggregate == OUTSIDE_AGGREGATE_CONFLICTING or (
        outside_aggregate != CONTRIBUTES_TO_AGGREGATE and term in _OUTRANKED_CAPPED_TERMS
    ):
        cap = _OUTSIDE_CONFLICT_CAP if cap is None else min(cap, _OUTSIDE_CONFLICT_CAP)
    return own if cap is None else min(own, cap)


def _normalize_clnsig(value: str) -> str:
    return value.strip().lower().replace(" ", "_")


def _magnitude(clnsig: str) -> float | None:
    """The magnitude for a classification, or None when it has no score (ADR-0045)."""
    return _CLNSIG_MAGNITUDE.get(_normalize_clnsig(clnsig))


# ClinVar review-status ranking — lower index = stronger
# evidence per ClinVar's star-rating documentation. Used to pick the
# winning row when N SCVs with identical (significance, condition,
# gene) tuples collapse during per-SCV dedup; the surviving Annotation
# carries the highest-rated review_status across the group instead of
# silently dropping provenance.
#
# Real cache rows use the comma-and-underscore form
# (`criteria_provided,_multiple_submitters,_no_conflicts`). The rank
# helper normalizes via _normalize_clnsig so it's robust to spacing
# variation. Unknown values fall through to "weakest known."
_REVIEW_STATUS_RANK: tuple[str, ...] = (
    "practice_guideline",
    "reviewed_by_expert_panel",
    "criteria_provided,_multiple_submitters,_no_conflicts",
    "criteria_provided,_conflicting_classifications",
    "criteria_provided,_conflicting_interpretations",
    "criteria_provided,_single_submitter",
    "no_assertion_criteria_provided",
    "no_assertion_provided",
    "no_classification_provided",
)


def _review_status_rank(status: str) -> int:
    """Return the rank index for a review_status string.

    Lower index = stronger evidence. Unknown / unrecognized values get
    the max rank (weakest), so a known SCV always beats an unknown one
    when collapsing.
    """
    if not status:
        return len(_REVIEW_STATUS_RANK)
    normalized = _normalize_clnsig(status)
    for i, candidate in enumerate(_REVIEW_STATUS_RANK):
        if candidate == normalized:
            return i
    return len(_REVIEW_STATUS_RANK)


def _collapse_identical_scvs(annotations: list[Annotation]) -> list[Annotation]:
    """Collapse identical per-SCV rows from the TSV loader.

    Two Annotations are identical for dedup purposes if they share
    (rsid, significance, condition, gene, alt) and the row's locus and REF.
    The surviving row carries:

      - the strongest ``review_status`` across the collapsed group
        (per ``_REVIEW_STATUS_RANK``)
      - the union of ``references`` across the collapsed group
        (preserving first-seen order — never silently drops provenance)

    Distinct (significance, condition) pairs on the same variant are
    preserved as separate rows — that's exactly what the per-SCV loader was built to
    surface, and collapsing them would be the Frankenstein-pair
    regression the per-SCV loader retired.

    ``alt`` is in the key for the
    wrong-allele safety invariant. Two SCVs at a multi-allelic site
    can share (significance, condition, gene) but differ in alt — e.g.
    rs1065852 (G→A drug_response/Codeine_response + G→C drug_response/
    Codeine_response would be a hypothetical). Collapsing across alts
    would (a) drop a distinct-allele annotation and (b) mis-attach the
    surviving row's ``alt`` field to the merged result, breaking the
    downstream exact-(rsid, alt) lookup that gnomAD / AlphaMissense /
    CADD use for allele-specific enrichment. The previous v2.2.0 code
    emitted one Annotation per cache row, so this case was always
    handled correctly; the current dedup must preserve that property.

    The row's locus and REF are in the key too (ADR-0047): a call written
    untrimmed can match two ClinVar variants with one ALT, such as
    ``TTCTC>TTC,T`` 2/1 matching ``TTC>T`` (trimmed) and ``TTCTC>T``.
    ClinVar can give both one rsID, classification and condition.

    Input order is preserved for the kept rows: each group is replaced
    by its winner at the position of the group's first occurrence.
    """
    from dataclasses import replace

    groups: dict[tuple, list[Annotation]] = {}
    for a in annotations:
        key = (a.rsid, a.significance, a.condition, a.gene, a.alt, a.locus, a.locus_ref)
        groups.setdefault(key, []).append(a)

    out: list[Annotation] = []
    for group in groups.values():
        if len(group) == 1:
            out.append(group[0])
            continue
        winner = min(group, key=lambda a: _review_status_rank(a.review_status))
        seen_refs: set[str] = set()
        merged_refs: list[str] = []
        for a in group:
            for ref in a.references:
                if ref not in seen_refs:
                    seen_refs.add(ref)
                    merged_refs.append(ref)
        out.append(replace(winner, references=merged_refs))
    return out


_READABLE = frozenset({CacheState.READY, CacheState.OUTDATED})


class ClinVarAnnotator(Annotator):
    """Annotates variants with ClinVar's clinical significance classifications.

    Per-build aware (ADR-0021). At `setup()` time, downloads each
    requested build's VCF (default: both). At `annotate()` time,
    dispatches to the cache matching `variant.build`. If the matching
    cache is missing, the variant is skipped and a warning logged
    (db update needed).
    """

    name: ClassVar[str] = "clinvar"
    display_name: ClassVar[str] = "ClinVar"
    attribution: ClassVar[str] = "ClinVar"
    requires_download: ClassVar[bool] = True
    license: ClassVar[LicenseDescriptor] = LicenseDescriptor(
        spdx="custom-clinvar",
        license_url="https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/",
        attribution_text="ClinVar variant classifications from NCBI.",
        source_url="https://www.ncbi.nlm.nih.gov/clinvar/",
        commercial_ok=True,
    )

    def __init__(
        self,
        data_dir: Path,
        builds: tuple[str, ...] = CLINVAR_SUPPORTED_BUILDS,
        *,
        include_benign: bool = False,
        other_build_refs: Callable[[dict[str, str], str], dict[str, str]] | None = None,
    ) -> None:
        """Resolve per-build SQLite cache paths within `data_dir`.

        `builds` selects which builds this annotator instance manages.
        Default is both GRCh37 and GRCh38. Passing a single-element
        tuple (e.g. `("GRCh38",)`) restricts setup/refresh to that
        build — used by the CLI's `--build` flag.

        `include_benign` controls whether Benign/Likely_benign annotations
        are emitted. Default False suppresses them (ADR-0008 amendment).

        `other_build_refs` (``RsidIdentityAnnotator.normal_alleles_on_other_build``)
        gives the normal allele at a reference-carried rsID when the other
        build's ClinVar cache cannot (it is not installed, or not current).
        """
        super().__init__(data_dir)
        # Set by `db update --allow-clinvar-shrink` for one run; the notes
        # record each build whose smaller release it accepted.
        self.allow_shrink = False
        self.shrink_notes: list[str] = []
        self._other_build_refs = other_build_refs
        self._builds = tuple(builds)
        self._include_benign = include_benign
        # ADR-0045: rows whose classification has no score here; not shown.
        self._unrecognised_rows = 0
        # VCF records at a ClinVar position whose REF is none of the rows'.
        self._ref_mismatches = 0
        # ADR-0047: VCF calls that matched only after trimming an allele.
        self._trimmed_matches = 0
        # ADR-0051: array calls never matched against an aggregate-P/LP
        # row: i-probes at its locus, and D/I calls at its rsID.
        self._i_probes_at_plp_loci = 0
        self._di_calls_at_plp_rsids = 0
        # chip calls naming a base their own rsID does not list there,
        # not matched, at a locus with an aggregate-P/LP row.
        self._foreign_allele_calls_at_plp_loci = 0
        # rsID calls at an aggregate-P/LP locus whose rsID's alleles
        # nothing knows, not matched to another rsID's row there.
        self._unknown_allele_calls_at_plp_loci = 0
        # calls whose exact allele a row at their locus carries, not matched
        # because ClinVar places the call's own rsID elsewhere.
        self._placed_elsewhere_calls = 0
        # gnomAD's alleles of an rsID at a locus, asked only for a call
        # the identity table and ClinVar's own rows do not settle. None when
        # gnomAD is off or not ready (the pipeline wires it per run).
        self._allele_evidence_provider: Callable[[Variant], frozenset[str]] | None = None
        # per build, then chromosome, the aggregate-P/LP rows whose REF
        # is longer than ``_SHORT_INDEL`` (D/I-call naming), read in one scan;
        # cleared on close.
        self._long_indels: dict[str, dict[str, list[tuple[int, str, str, str]]]] = {}
        # calls ClinVar did not fully check, named in the report:
        # (call ID, reason) -> (call, P/LP gene or None, detail).
        self._unchecked: dict[tuple[str, str], tuple[str, str | None, str]] = {}
        # Normalized (chromosome, position) for each entry in ``self._unchecked``.
        self._unchecked_loci: dict[tuple[str, str], tuple[str, int]] = {}
        # Locus-preserving unchecked entries keyed by (site, reason, chrom, pos)
        # for positioned vendor probes so reused probe IDs never collapse.
        self._unchecked_entries: dict[
            tuple[str, str, str, int], tuple[set[str], str | None, str]
        ] = {}
        # rsID -> (the call as the file wrote it, gene) for those D/I calls.
        self._di_calls_at_plp: dict[str, tuple[str, str]] = {}
        for build in self._builds:
            if build not in CLINVAR_SUPPORTED_BUILDS:
                raise ValueError(
                    f"Unsupported ClinVar build {build!r}; expected one of "
                    f"{CLINVAR_SUPPORTED_BUILDS}"
                )
        self._db_paths: dict[str, Path] = {
            build: data_dir / clinvar_db_filename(build) for build in self._builds
        }
        self._conns: dict[str, sqlite3.Connection] = {}
        # ADR-0023: per-build (rsid -> single-base REF) cache. ClinPGx
        # consults this as its primary non-finding filter. Built lazily
        # on first lookup per build.
        self._ref_lookups: dict[str, dict[str, str]] = {}
        # Per build, the rsIDs where ``reference_for`` gives the normal
        # allele from the other build (the build's reference carries a
        # ClinVar variant allele), with that allele.
        self._normal_alleles: dict[str, dict[str, str]] = {}
        # Per (build, rsID, locus), the normal allele from the reference-
        # carried rows at that locus only (2.6.1), or None.
        self._normal_at_locus: dict[tuple[str, str, tuple[str, int]], str | None] = {}
        # Per build, whether its cache is ready for this version: rsID
        # resolution outside annotation uses only a ready cache.
        self._ready_builds: dict[str, bool] = {}
        # Per build, whether its cache carries the current interpreter-version
        # tag: read once, not on each ``reference_at`` / ``normal_allele_for``
        # call (2.6.1).
        self._current_builds: dict[str, bool] = {}
        # The single-base rows at the loci of the batch last prefetched
        # (``prefetch_rows_at``), per build: the loci asked, and the rows per
        # (rsID, locus). Only one batch is held, so memory stays bounded.
        self._prefetched_loci: dict[str, set[tuple[str, int]]] = {}
        self._prefetched_rows: dict[
            str, dict[tuple[str, tuple[str, int]], list[tuple[str, str, int, int]]]
        ] = {}
        self._prefetched_locus_rows: dict[
            str, dict[tuple[str, int], list[tuple[str, str, int]]]
        ] = {}
        self._vetoed_reference_loci: set[tuple[str, str, tuple[str, int]]] = set()
        # Per build, the cache's sidecar (ADR-0071) once looked for: None
        # when there is none that matches the cache as it is.
        self._sidecars: dict[str, _sidecar.Sidecar | None] = {}
        # Per build, the sidecar's loci as ``{chromosome: (positions, start,
        # end)}`` over one sorted array, once read; None without a sidecar.
        self._loci: dict[str, dict[str, tuple[array, int, int]] | None] = {}
        # Per build, normalized candidate P/LP positions for VCF hom-ref tracking.
        self._plp_phase_loci: dict[str, dict[str, array[int]]] = {}
        # Per build, the rows ``_rows_at_loci`` last read and the positions it
        # asked (L3): resolution and annotation of one batch ask the same
        # loci, so the second reads only what the first did not ask.
        self._held_rows: dict[str, tuple[set[tuple[str, int]], dict[tuple[str, int], list]]] = {}
        # Monotonic lifecycle counter bumped on ``close()`` or when any managed
        # backing SQLite cache changes on disk, so external reference-fallback
        # wrappers invalidate memoized answers immediately even without close().
        # Initialized lazily on first access so constructing a switched-off
        # registry never touches ClinVar cache files (ADR-0067).
        self._generation: int = 0
        self._backing_snapshot: dict[
            str,
            tuple[
                tuple[int, int, int, int, int] | None,
                tuple[int, int, int, int] | None,
                int | None,
            ],
        ] = {}

    def _build_fingerprint(
        self, build: str
    ) -> tuple[
        tuple[int, int, int, int, int] | None,
        tuple[int, int, int, int] | None,
        int | None,
    ]:
        """Lock-safe file stat, WAL stat, and open-connection ``PRAGMA data_version``.

        Never opens or closes a separate file descriptor on an SQLite database:
        on POSIX, closing any descriptor for the same inode releases all
        ``fcntl`` advisory locks held by the process on that file.
        """
        path = self._db_paths[build]
        try:
            st = path.stat()
            file_sig: tuple[int, int, int, int, int] | None = (
                st.st_dev,
                st.st_ino,
                st.st_size,
                st.st_mtime_ns,
                st.st_ctime_ns,
            )
        except OSError:
            file_sig = None
        wal_path = path.with_name(f"{path.name}-wal")
        try:
            wst = wal_path.stat()
            wal_sig: tuple[int, int, int, int] | None = (
                wst.st_dev,
                wst.st_ino,
                wst.st_size,
                wst.st_mtime_ns,
            )
        except OSError:
            wal_sig = None
        data_ver: int | None = None
        conn = self._conns.get(build)
        if conn is not None:
            try:
                row = conn.execute("PRAGMA data_version").fetchone()
                data_ver = int(row[0]) if row is not None else None
            except sqlite3.Error:
                data_ver = -1
        return (file_sig, wal_sig, data_ver)

    def _backing_fingerprint(
        self,
    ) -> dict[
        str,
        tuple[
            tuple[int, int, int, int, int] | None,
            tuple[int, int, int, int] | None,
            int | None,
        ],
    ]:
        """Lock-safe backing-cache snapshot across all managed builds."""
        return {build: self._build_fingerprint(build) for build in sorted(self._db_paths)}

    def _capture_build_snapshot(self, build: str) -> None:
        """Lazily record ``build``'s backing-file snapshot on first cache/readiness access."""
        if build not in self._backing_snapshot and build in self._db_paths:
            self._backing_snapshot[build] = self._build_fingerprint(build)

    def cache_generation(self) -> int:
        """Current owner lifecycle generation (advances on close or backing-file change)."""
        changed = False
        for build in sorted(self._db_paths):
            fp = self._build_fingerprint(build)
            prev = self._backing_snapshot.get(build)
            if prev is None:
                self._backing_snapshot[build] = fp
            elif fp != prev:
                changed = True
                break
        if changed:
            self.close()
            self._backing_snapshot = self._backing_fingerprint()
        return self._generation

    def setup_destinations(self) -> tuple[Path, ...]:
        """Each managed build's cache, and the build log every build appends to."""
        return (*self._db_paths.values(), self.data_dir / CLINVAR_BUILD_LOG)

    def serves_build(self, build: str) -> bool:
        """Only the builds this run manages (the ready caches, when any are)."""
        return build in self._db_paths

    def run_counts(self) -> dict[str, int]:
        """ADR-0045, ADR-0047, ADR-0051 and foreign-allele counts for the run so far."""
        return {
            "unrecognised_rows": self._unrecognised_rows,
            "trimmed_matches": self._trimmed_matches,
            "i_probes_at_plp_loci": self._i_probes_at_plp_loci,
            "di_calls_at_plp_rsids": self._di_calls_at_plp_rsids,
            "foreign_allele_calls_at_plp_loci": self._foreign_allele_calls_at_plp_loci,
            "unknown_allele_calls_at_plp_loci": self._unknown_allele_calls_at_plp_loci,
            "ref_mismatches": self._ref_mismatches,
            "placed_elsewhere_calls": self._placed_elsewhere_calls,
        }

    def _connection(self, build: str) -> sqlite3.Connection | None:
        """Return a lazy read-only connection to the per-build cache, or None if missing.

        ``idx_clinvar_position`` comes from the loader schema (every cache
        since v2.0.0), so nothing is built here (ADR-0048).
        """
        if build not in self._db_paths:
            return None
        if build not in self._conns:
            self._capture_build_snapshot(build)
            db_path = self._db_paths[build]
            # An outdated cache is still read (ClinPGx's REF filter uses it,
            # as before); one that cannot be read is not opened.
            if self._build_status(build).state not in _READABLE:
                return None
            self._conns[build] = connect_readonly(db_path)
            # Record the newly opened connection's initial PRAGMA data_version
            # without masking an external file/WAL change.
            if build in self._backing_snapshot:
                prev_file, prev_wal, _prev_dv = self._backing_snapshot[build]
                cur_file, cur_wal, cur_dv = self._build_fingerprint(build)
                if cur_file == prev_file and cur_wal == prev_wal:
                    self._backing_snapshot[build] = (cur_file, cur_wal, cur_dv)
        return self._conns[build]

    def setup(self) -> None:
        """Download the per-SCV TSV pair once and ingest both builds from it.

        Since v2.2 the VCF-per-build path is replaced by the
        variant_summary + submission_summary TSV pair. variant_summary
        carries per-(VariationID, Assembly) rows so the same downloaded
        file populates both GRCh37 and GRCh38 caches with no second
        download. submission_summary is build-agnostic; one fetch
        applies across builds.

        Freshness signal is derived from submission_summary's md5
        endpoint — that file drives the meaningful change cadence
        (per-SCV submissions land daily) and variant_summary turns over
        weekly on a slower clock.

        Both compressed sources are checked before ingest. All selected
        builds meet fixed/relative row floors and have final metadata
        before publication. Replacements are individually atomic; a later
        replacement failure reports any build already updated.

        The freshness signal is NCBI's submission_summary checksum, which
        also verifies that download, so a refresh is never done without it.
        A failed fetch is tried once more (a transient failure may clear).
        """
        from allelix.cli._progress import get_active_progress

        progress_emitter = get_active_progress()
        prev_stage = progress_emitter.current_stage if progress_emitter is not None else None
        if progress_emitter is not None:
            progress_emitter.current_stage = "db_download"
        signal = self._fetch_remote_signal_for_tsv() or self._fetch_remote_signal_for_tsv()
        if signal is None:
            why = last_probe_failure_reason()
            detail = f" ({why}, tried twice)" if why else ""
            raise RuntimeError(
                "ClinVar not refreshed: NCBI's checksum for submission_summary "
                f"is unavailable{detail}, so the download cannot be verified. Existing caches "
                "kept; try again later."
            )

        vs_url = _manager_module.CLINVAR_VARIANT_SUMMARY_URL
        ss_url = _manager_module.CLINVAR_SUBMISSION_SUMMARY_URL
        previous_counts = {build: self._previous_record_count(build) for build in self._builds}
        variant_md5 = _fetch_checksum(vs_url)
        if variant_md5 is None:
            why = last_probe_failure_reason()
            detail = f" ({why})" if why else ""
            raise RuntimeError(
                f"cannot verify variant_summary checksum{detail}; "
                "refresh aborted, existing caches kept"
            )
        self.data_dir.mkdir(parents=True, exist_ok=True)
        # All owned downloads and candidates live on the cache filesystem.
        # Validation completes for every selected build before publication.
        with owned_directory(self.data_dir, "clinvar") as staging:
            vs_path = staging / "variant_summary.txt.gz"
            ss_path = staging / "submission_summary.txt.gz"
            download(vs_url, vs_path)
            download(ss_url, ss_path)
            verify_file_hash(vs_path, "md5", variant_md5)
            verify_file_hash(ss_path, "md5", signal.removeprefix("md5:"))
            if progress_emitter is not None and prev_stage is not None:
                progress_emitter.current_stage = prev_stage
            candidates = {}
            for build in self._builds:
                candidate = staging / clinvar_db_filename(build)
                self._setup_one_from_tsv(
                    vs_path, ss_path, candidate, build, signal, vs_url, previous_counts[build]
                )
                candidates[build] = candidate
            self.close()
            # A recovery preflight: every selected build's old cache is settled
            # before any is replaced, so a refusal found then changes nothing.
            # Each move after it is atomic on its own; a later failure (a side
            # file that appears meanwhile, a failed rename) can leave an
            # earlier build updated, and the error says which.
            for build in candidates:
                settle_for_publication(self._db_paths[build])
            published: list[str] = []
            for build, candidate in candidates.items():
                try:
                    publish_cache(candidate, self._db_paths[build])
                except (OSError, UnrecoveredJournalError) as exc:
                    kept = (
                        "old cache kept"
                        if self._db_paths[build].exists()
                        else "no cache installed"
                    )
                    raise RuntimeError(
                        f"ClinVar {build}: publication failed; {kept}; "
                        f"already updated: {', '.join(published) or 'none'}. {exc}"
                    ) from exc
                published.append(build)

    def _previous_record_count(self, build: str) -> int | None:
        """Use existing metadata, refusing an unknown baseline without a full scan."""
        path = self._db_paths[build]
        if not path.exists():
            return None
        if _holds_no_database(path):
            # Nothing to protect (2.6.1): the file is not an SQLite database,
            # or one with no tables. It is replaced like a missing cache; the
            # absolute floor still applies.
            self.shrink_notes.append(
                f"ClinVar {build}: the existing {path.name} is not an SQLite database "
                "with ClinVar data; it is replaced, checked against the absolute floor only."
            )
            return None
        info = get_database_info(path, clinvar_record_name(build))
        if info is None:
            info = get_database_info(path, "clinvar")
        count: int | None = info["record_count"] if info is not None else None
        if count is None:
            count = get_database_record_count(path, clinvar_record_name(build))
        if count is None:
            count = get_database_record_count(path, "clinvar")
        if type(count) is not int or count <= 0:
            raise RuntimeError(
                f"ClinVar {build}: existing cache record count is missing or invalid; "
                "cannot establish the relative floor, existing caches kept"
            )
        return count

    def _setup_one_from_tsv(
        self,
        vs_path: Path,
        ss_path: Path,
        candidate: Path,
        build: str,
        signal: str,
        source_url: str,
        previous_count: int | None,
    ) -> None:
        """Finish and validate a candidate against the downloaded source pair."""
        note = load_clinvar_tsv(
            vs_path,
            ss_path,
            candidate,
            build,
            source_url=source_url,
            remote_signal=signal,
            record_name=clinvar_record_name(build),
            min_rows=_manager_module.CLINVAR_MIN_ROWS[build],
            previous_count=previous_count,
            build_log=self.data_dir / CLINVAR_BUILD_LOG,
            allow_shrink=self.allow_shrink,
        )
        if note is not None:
            self.shrink_notes.append(note)

    def is_ready(self) -> bool:
        """True iff EVERY managed build has a populated cache with the current tag."""
        return self.cache_status().ready

    def build_ready(self, build: str) -> bool:
        """Whether ``build``'s cache is present and current, so it may be queried."""
        if build not in self._db_paths:
            return False
        if build not in self._ready_builds:
            self._capture_build_snapshot(build)
            self._ready_builds[build] = self._build_status(build).ready
        return self._ready_builds[build]

    def cache_status(self) -> CacheStatus:
        """State across managed builds: WAL/READONLY_WAL first, else first unready, else ready."""
        first_unready: CacheStatus | None = None
        for build in self._builds:
            status = self._build_status(build)
            if status.state in (CacheState.WAL, CacheState.READONLY_WAL):
                return status
            if not status.ready and first_unready is None:
                first_unready = status
        return first_unready if first_unready is not None else READY

    def _build_status(self, build: str) -> CacheStatus:
        return cache_state(
            self._db_paths[build],
            clinvar_record_name(build),
            tag=f"iv:{CLINVAR_INTERPRETER_VERSION}",
            tables=("clinvar_variants",),
        )

    def _cache_is_current(self, build: str) -> bool:
        """True when ``build``'s cache carries the current interpreter-version tag."""
        if build not in self._db_paths:
            return False
        if build not in self._current_builds:
            self._capture_build_snapshot(build)
            info = get_database_info(self._db_paths[build], clinvar_record_name(build))
            self._current_builds[build] = info is not None and info.get("local_version_tag") == (
                f"iv:{CLINVAR_INTERPRETER_VERSION}"
            )
        return self._current_builds[build]

    def version(self) -> str | None:
        """Composite version string across managed builds.

        Format: `"GRCh37:<v>; GRCh38:<v>"` when both present, or a
        single `<build>:<v>` when only one is managed. None if none.
        """
        parts: list[str] = []
        for build in self._builds:
            info = get_database_info(self._db_paths[build], clinvar_record_name(build))
            if info is not None:
                parts.append(f"{build}:{info['version']}")
        return "; ".join(parts) if parts else None

    def record_count(self) -> int | None:
        """Total record count across managed build caches, or None if none cached."""
        total = 0
        any_present = False
        for build in self._builds:
            info = get_database_info(self._db_paths[build], clinvar_record_name(build))
            if info is not None:
                any_present = True
                total += info["record_count"]
        return total if any_present else None

    def close(self) -> None:
        """Close all open per-build connections. Safe to call repeatedly."""
        for conn in self._conns.values():
            conn.close()
        self._conns.clear()
        # The long-indel rows belong to the connection they were read from.
        self._long_indels.clear()
        self._ref_lookups.clear()
        self._normal_alleles.clear()
        self._normal_at_locus.clear()
        self._ready_builds.clear()
        self._current_builds.clear()
        self._prefetched_loci.clear()
        self._prefetched_rows.clear()
        self._prefetched_locus_rows.clear()
        self._vetoed_reference_loci.clear()
        self._sidecars.clear()
        self._loci.clear()
        self._plp_phase_loci.clear()
        self._held_rows.clear()
        self._generation += 1
        self._backing_snapshot.clear()

    def _sidecar_section(self, build: str, name: str) -> list | None:
        """Section ``name`` of ``build``'s sidecar (ADR-0071), or None: then read the cache."""
        if build not in self._db_paths:
            return None
        if build not in self._sidecars:
            self._capture_build_snapshot(build)
            self._sidecars[build] = _sidecar.load(
                self._db_paths[build], clinvar_record_name(build), _SIDECAR_KIND
            )
        found = self._sidecars[build]
        section = found.section(name) if found is not None else None
        return section if isinstance(section, list) else None

    def write_sidecars(self) -> list[str]:
        """Write each current build's sidecar that is missing or stale (``db update`` only).

        Returns the file names written. A cache that is not current, or that
        changes while it is read, gets none (ADR-0071).
        """
        written: list[str] = []
        for build, db_path in self._db_paths.items():
            conn = self._connection(build)
            if conn is None or not self._cache_is_current(build):
                continue
            record = clinvar_record_name(build)
            if _sidecar.load(db_path, record, _SIDECAR_KIND) is not None:
                continue
            stamp = _sidecar.stamp_of(db_path, record)
            if stamp is None:
                continue
            rows = [list(row) for row in conn.execute(_REFERENCE_CARRIED_SQL)]
            chromosomes: list[list] = []
            positions = array("i")
            for chrom, pos in conn.execute(_LOCI_SQL):
                if not chromosomes or chromosomes[-1][0] != chrom:
                    chromosomes.append([chrom, len(positions)])
                positions.append(pos)
            plp_loci = _collect_plp_phase_loci(conn)
            plp_chroms: list[list] = []
            plp_positions = array("q")
            for chrom, pos_arr in plp_loci.items():
                if pos_arr:
                    plp_chroms.append([chrom, len(plp_positions)])
                    plp_positions.extend(pos_arr)
            sections: dict[str, _sidecar.Section] = {
                "reference_carried_rows": rows,
                "locus_chromosomes": [[c, start] for c, start in chromosomes],
                "locus_positions": positions,
                "plp_phase_chromosomes": plp_chroms,
                "plp_phase_positions": plp_positions,
            }
            if _sidecar.write(db_path, record, _SIDECAR_KIND, stamp, sections):
                written.append(_sidecar.sidecar_path(db_path).name)
        self._sidecars.clear()
        self._loci.clear()
        self._plp_phase_loci.clear()
        return written

    def _held_loci(self, build: str) -> dict[str, tuple[array, int, int]] | None:
        """``build``'s sidecar loci by chromosome (L2), or None: then every position is queried."""
        if build not in self._loci:
            self._loci[build] = None
            chromosomes = self._sidecar_section(build, "locus_chromosomes")
            found = self._sidecars.get(build)
            positions = found.section("locus_positions") if found is not None else None
            if chromosomes is not None and isinstance(positions, array):
                bounds = [start for _, start in chromosomes] + [len(positions)]
                self._loci[build] = {
                    chrom: (positions, start, bounds[i + 1])
                    for i, (chrom, start) in enumerate(chromosomes)
                }
        return self._loci[build]

    def _held_positions(self, build: str, chrom: str, positions: Iterable[int]) -> list[int]:
        """The sorted ``positions`` on ``chrom`` that can have a row in ``build``'s cache.

        All of them without a sidecar; with one, only those it holds: a
        position it lacks has no row, so its query would return nothing.
        """
        wanted = sorted(positions)
        held = self._held_loci(build)
        if held is None:
            return wanted
        span = held.get(chrom)
        if span is None:
            return []
        values, lo, hi = span
        out: list[int] = []
        for pos in wanted:
            lo = bisect_left(values, pos, lo, hi)
            if lo < hi and values[lo] == pos:
                out.append(pos)
        return out

    def reference_for(self, rsid: str, build: str) -> str | None:
        """Return ClinVar's single-base REF allele for `rsid` in `build`, or None.

        ADR-0023: ClinPGx's primary non-finding filter calls this. If the
        return value matches both of the user's alleles, the user is
        homozygous reference and the ClinPGx annotation is a non-finding.

        Lazily builds an in-memory `(rsid -> REF)` map per build on first
        call so subsequent lookups are O(1). Multi-base REFs (indels) are
        skipped — array-based parsers can't call indels, so a multi-base
        REF can't validly suppress a single-base genotype.

        Where this build's reference carries a ClinVar variant allele (a
        REF == ALT row, F5 c.1601G>A on GRCh37), a homozygous-reference
        call is the variant genotype. There the normal allele is returned
        instead: the REF of the same ClinVar variant on the other build,
        when that row is a single-base REF != ALT (C for F5), so the same
        call is a non-finding on both builds. Without such a row (only one
        build's cache installed, or REF == ALT on both builds) it returns
        None and nothing is suppressed.

        Returns None when ClinVar has no data for the rsid in this build
        (or has only indel REFs). Callers fall through to secondary tiers.
        """
        if build not in self._db_paths:
            return None
        if build not in self._ref_lookups:
            self._ref_lookups[build] = self._load_ref_lookup(build)
        return self._ref_lookups[build].get(rsid)

    def records_of_rsids(
        self, rsids: set[str], build: str
    ) -> dict[str, set[tuple[str, int, str, str]]] | None:
        """Each rsID's ``(chrom, pos, ref, alt)`` records in ``build``'s cache (ADR-0052).

        None when this run has no readable cache for ``build``; rsIDs the
        cache does not hold are absent.
        """
        conn = self._connection(build)
        if conn is None:
            return None
        wanted = sorted(rsids)
        out: dict[str, set[tuple[str, int, str, str]]] = {}
        for start in range(0, len(wanted), _BATCH_CHUNK):
            chunk = wanted[start : start + _BATCH_CHUNK]
            placeholders = ",".join("?" * len(chunk))
            for rsid, chrom, pos, ref, alt in conn.execute(
                f"SELECT DISTINCT rsid, chromosome, position, ref, alt FROM clinvar_variants "
                f"WHERE rsid IN ({placeholders})",
                chunk,
            ):
                out.setdefault(rsid, set()).add((chrom, pos, ref, alt))
        return out

    def reads_build(self, build: str) -> bool:
        """True when this run has a ready, current cache for ``build``."""
        self.cache_generation()
        return self._cache_is_current(build) and self._connection(build) is not None

    def snv_alleles_at_loci(
        self, loci: Mapping[str, tuple[str, int]], build: str
    ) -> dict[str, set[tuple[str, str, str, int]]]:
        """``build``'s one-base ``(rsid, REF, ALT, normal_allele)`` rows at each exact locus.

        Returns ALL single-base ClinVar rows at ``loci[rsid] == (chrom, pos)``
        retaining each row's ``rsid`` column so callers can require matching
        (or empty) rsID support before authorizing suppression while still
        using every co-located row at ``(chrom, pos)`` to detect conflicts.
        """
        out: dict[str, set[tuple[str, str, str, int]]] = {}
        if not loci or not self._cache_is_current(build):
            return out
        conn = self._connection(build)
        if conn is None:
            return out
        by_chrom: dict[str, dict[int, set[str]]] = {}
        for rsid, (chrom, pos) in loci.items():
            if chrom and pos > 0:
                by_chrom.setdefault(chrom, {}).setdefault(pos, set()).add(rsid)
        for chrom, pos_map in by_chrom.items():
            positions = sorted(pos_map)
            for start in range(0, len(positions), _BATCH_CHUNK):
                chunk = positions[start : start + _BATCH_CHUNK]
                placeholders = ",".join("?" * len(chunk))
                for row_rsid, pos, ref, alt, normal in conn.execute(
                    "SELECT DISTINCT rsid, position, ref, alt, normal_allele "
                    "FROM clinvar_variants "
                    f"WHERE chromosome = ? AND position IN ({placeholders}) "
                    "AND length(ref) = 1 AND length(alt) = 1",
                    (chrom, *chunk),
                ):
                    entry = (row_rsid or "", ref, alt, int(normal))
                    for queried_rsid in pos_map.get(pos, ()):
                        out.setdefault(queried_rsid, set()).add(entry)
        return out

    def reference_vetoed_at(self, rsid: str, build: str, locus: tuple[str, int]) -> bool:
        """True if the latest input-build lookup vetoed a normal-allele candidate at ``locus``."""
        return (build, rsid, locus) in self._vetoed_reference_loci

    def reference_at(self, rsid: str, build: str, locus: tuple[str, int]) -> str | None:
        """ClinVar's REF for ``rsid`` at ``locus`` on ``build``, from the rows at that locus.

        The ADR-0023 hom-ref filter of ClinPGx and SNPedia uses this, so a
        call is suppressed only by ClinVar's REF at the call's own position.
        Only that locus's single-base rows count (2.6.1): the REF of another
        row of the same rsID, or the one-base anchor of an insertion, is
        never used. Where the reference carries the variant allele at the
        locus (a REF == ALT row), the answer is the normal allele of that
        locus's own VariationIDs on the other build (``_normal_at``), or
        None. Any candidate normal allele contradicted by a co-located
        single-base row at ``locus`` (regardless of row rsID or REF) is
        vetoed and returns None. A normal-allele record written REF == ALT
        gives no REF. An rsID ClinVar places elsewhere, or a call with no
        position, gives None and nothing is suppressed.
        """
        if not self._cache_is_current(build):
            return None
        rows = self._single_base_rows_at(rsid, build, locus)
        if any(ref == alt and not normal for ref, alt, _, normal in rows):
            return self._normal_at(rsid, build, locus, rows)
        refs = sorted({ref for ref, alt, _, _ in rows if ref != alt})
        if not refs:
            self._vetoed_reference_loci.discard((build, rsid, locus))
            return None
        candidate = refs[0]
        if _co_located_vetoes_candidate(candidate, self._locus_single_base_alleles(build, locus)):
            self._vetoed_reference_loci.add((build, rsid, locus))
            return None
        self._vetoed_reference_loci.discard((build, rsid, locus))
        return candidate

    def prefetch_rows_at(self, variants: Iterable[Variant]) -> None:
        """Read the single-base rows at every positioned call's locus in bulk.

        ClinPGx and SNPedia ask ``reference_at`` and ``normal_allele_for``
        about each call of a batch; this answers them from one query per
        chromosome and chunk instead of one per call (2.6.1). The batch
        replaces the one held before, unless its loci were all held already.
        """
        wanted: dict[str, set[tuple[str, int]]] = {}
        for v in variants:
            if v.position and v.chromosome:
                wanted.setdefault(v.build, set()).add(variant_locus(v))
        for build, loci in wanted.items():
            if not self._cache_is_current(build):
                continue
            if loci <= self._prefetched_loci.get(build, set()):
                continue
            conn = self._connection(build)
            if conn is None:
                continue
            normal_col = "normal_allele"
            by_chrom: dict[str, list[int]] = {}
            for chrom, pos in loci:
                by_chrom.setdefault(chrom, []).append(pos)
            rows: dict[tuple[str, tuple[str, int]], list[tuple[str, str, int, int]]] = {}
            locus_rows: dict[tuple[str, int], list[tuple[str, str, int]]] = {}
            for chrom, asked in by_chrom.items():
                positions = self._held_positions(build, chrom, asked)
                for start in range(0, len(positions), _BATCH_CHUNK):
                    chunk = positions[start : start + _BATCH_CHUNK]
                    placeholders = ",".join("?" * len(chunk))
                    for rsid, pos, ref, alt, variation_id, normal in conn.execute(
                        f"SELECT DISTINCT rsid, position, ref, alt, allele_id, {normal_col} "
                        f"FROM clinvar_variants WHERE chromosome = ? "
                        f"AND position IN ({placeholders}) "
                        "AND length(ref) = 1 AND length(alt) = 1",
                        (chrom, *chunk),
                    ):
                        loc = (chrom, pos)
                        rows.setdefault((rsid, loc), []).append((ref, alt, variation_id, normal))
                        locus_rows.setdefault(loc, []).append((ref, alt, int(normal)))
            self._prefetched_loci[build] = loci
            self._prefetched_rows[build] = rows
            self._prefetched_locus_rows[build] = locus_rows

    def _locus_single_base_alleles(
        self, build: str, locus: tuple[str, int]
    ) -> list[tuple[str, str, int]]:
        """All single-base ``(ref, alt, normal_allele)`` rows at ``locus`` regardless of rsID."""
        if not self._cache_is_current(build):
            return []
        if locus in self._prefetched_loci.get(build, ()):
            return self._prefetched_locus_rows.get(build, {}).get(locus, [])
        conn = self._connection(build)
        if conn is None:
            return []
        chrom, pos = locus
        return [
            (ref, alt, int(normal))
            for ref, alt, normal in conn.execute(
                "SELECT DISTINCT ref, alt, normal_allele FROM clinvar_variants "
                "WHERE chromosome = ? AND position = ? "
                "AND length(ref) = 1 AND length(alt) = 1",
                (chrom, pos),
            )
        ]

    def _single_base_rows_at(
        self, rsid: str, build: str, locus: tuple[str, int]
    ) -> list[tuple[str, str, int, int]]:
        """The (REF, ALT, VariationID, normal-allele flag) rows of ``rsid`` at ``locus``.

        Single-base REF and ALT only: an insertion's one-base anchor row is
        left out. A locus of the batch last prefetched (``prefetch_rows_at``)
        is answered from memory; any other takes one indexed query.
        """
        if not self._cache_is_current(build):
            return []
        if locus in self._prefetched_loci.get(build, ()):
            return self._prefetched_rows[build].get((rsid, locus), [])
        conn = self._connection(build)
        if conn is None:
            return []
        chrom, pos = locus
        return conn.execute(
            "SELECT DISTINCT ref, alt, allele_id, normal_allele FROM clinvar_variants "
            "WHERE rsid = ? AND chromosome = ? AND position = ? "
            "AND length(ref) = 1 AND length(alt) = 1",
            (rsid, chrom, pos),
        ).fetchall()

    def _normal_at(
        self,
        rsid: str,
        build: str,
        locus: tuple[str, int],
        rows: list[tuple[str, str, int, int]] | None = None,
    ) -> str | None:
        """The normal allele where ``build``'s reference carries ``rsid``'s variant at ``locus``.

        From the reference-carried rows at that locus only: their carried
        allele and VariationIDs, matched on the other build as
        ``_normal_alleles_on_other_build`` does. Another placement of the
        rsID never answers for this one (2.6.1). None where the locus holds
        no such row, the answer is not decided, or co-located single-base
        rows at ``locus`` veto the candidate normal allele.
        """
        if not self._cache_is_current(build):
            return None
        key = (build, rsid, locus)
        if key in self._normal_at_locus:
            return self._normal_at_locus[key]
        if rows is None:
            rows = self._single_base_rows_at(rsid, build, locus)
        carried_rows = [(ref, vid) for ref, alt, vid, normal in rows if ref == alt and not normal]
        carried = {ref for ref, _ in carried_rows}
        answer = None
        if len(carried) == 1:
            normal = self._normal_alleles_on_other_build(
                build, {rsid: {vid for _, vid in carried_rows}}, {rsid: next(iter(carried))}
            )
            answer = normal.get(rsid)
            if answer is not None and _co_located_vetoes_candidate(
                answer, self._locus_single_base_alleles(build, locus)
            ):
                self._vetoed_reference_loci.add((build, rsid, locus))
                answer = None
            else:
                self._vetoed_reference_loci.discard((build, rsid, locus))
        self._normal_at_locus[key] = answer
        return answer

    def _load_ref_lookup(self, build: str) -> dict[str, str]:
        """Read the per-build cache once and build the `(rsid -> REF)` map."""
        conn = self._connection(build)
        if conn is None or not self._cache_is_current(build):
            return {}
        # Single-base REFs only: indel anchor-base encoding (REF=CTT, etc.)
        # can't suppress a single-base array readout. The per-build cache
        # may have BOTH SNV and indel rows for the same rsid; the WHERE
        # filters those out so we keep only the SNV REF.
        #
        # Iterate the cursor directly instead of fetchall()
        # so peak memory is one row + the dict, not the entire result set
        # twice.
        # Rows without an rsID (ADR-0046) have nothing to look up by.
        cursor = conn.execute(
            "SELECT DISTINCT rsid, ref, alt, allele_id, normal_allele "
            "FROM clinvar_variants WHERE length(ref) = 1 AND rsid <> ''"
        )
        out: dict[str, str] = {}
        # rsID -> VariationIDs whose row is REF == ALT: this build's
        # reference carries their variant allele. A normal-allele record
        # written REF == ALT names the reference's own (normal) allele and
        # gives no REF (below).
        reference_carried: dict[str, set[int]] = {}
        # rsID -> the variant allele this build's reference carries.
        carried_ref: dict[str, str] = {}
        for rsid, ref, alt, variation_id, normal_allele in cursor:
            if ref == alt and not normal_allele:
                reference_carried.setdefault(rsid, set()).add(variation_id)
                carried_ref.setdefault(rsid, ref)
            if ref == alt and normal_allele:
                # A normal-allele record written REF == ALT gives no REF: its
                # normal allele can be the classified one (CASP12), so it must
                # not make a homozygous-reference call a ClinPGx or SNPedia
                # non-finding. Caches before iv:9 did not hold these records.
                continue
            # If a rsid has multiple single-base REFs (shouldn't happen at
            # one position but defending against future data shapes), keep
            # the first.
            if rsid not in out:
                out[rsid] = ref
        normal: dict[str, str] = {}
        if reference_carried:
            normal = self._normal_alleles_on_other_build(build, reference_carried, carried_ref)
            for rsid in reference_carried:
                if rsid in normal:
                    out[rsid] = normal[rsid]
                else:
                    out.pop(rsid, None)
        self._normal_alleles[build] = normal
        return out

    def reference_carried_sites(self, build: str) -> dict[tuple[str, int], tuple[str, str, bool]]:
        """``{(chrom, pos): (allele, rsid)}`` where ``build``'s reference carries a row's allele.

        The one-base REF == ALT rows of a current cache: a variant allele
        the reference carries (T at F5 rs6025 on GRCh37), or the normal
        allele of a normal-allele record (G at CASP12 rs497116 on GRCh37).
        A VCF says nothing at such a site for a person homozygous for that
        allele: no record, a ``0/0`` call or a reference block.
        The pipeline watches these positions and assesses a hom-ref call
        there as the homozygous genotype. The flag is True for a
        normal-allele record. Rows without an rsID, and positions with more
        than one such allele or rsID, are left out.
        """
        conn = self._connection(build)
        if conn is None or not self._cache_is_current(build):
            return {}
        # The query's rows as the sidecar holds them, in its order, else
        # read from the cache: one scan of every row (ADR-0071).
        rows = self._sidecar_section(build, "reference_carried_rows")
        found: dict[tuple[str, int], set[tuple[str, str, bool]]] = {}
        for chrom, pos, ref, rsid, normal_allele in (
            rows if rows is not None else conn.execute(_REFERENCE_CARRIED_SQL)
        ):
            found.setdefault((chrom, pos), set()).add((ref, rsid, bool(normal_allele)))
        return {locus: next(iter(v)) for locus, v in found.items() if len(v) == 1}

    def plp_phase_candidate_loci(self, build: str) -> dict[str, array[int]]:
        """Sorted per-chromosome normalized positions of un-capped ClinVar P/LP rows.

        Reads the stamped ADR-0071 sidecar when available (milliseconds, zero
        SQLite scan) and falls back cleanly to SQL when the sidecar is absent,
        stale, or unreadable, without ever writing to the cache directory.
        """
        self.cache_generation()
        cached = self._plp_phase_loci.get(build)
        if cached is not None:
            return cached
        if build not in self._db_paths:
            return {}
        plp_chroms = self._sidecar_section(build, "plp_phase_chromosomes")
        found = self._sidecars.get(build)
        plp_pos = found.section("plp_phase_positions") if found is not None else None
        if plp_chroms is not None and isinstance(plp_pos, array):
            bounds = [start for _, start in plp_chroms] + [len(plp_pos)]
            loaded = {
                chrom: plp_pos[start : bounds[i + 1]]
                for i, (chrom, start) in enumerate(plp_chroms)
            }
            self._plp_phase_loci[build] = loaded
            return loaded
        conn = self._connection(build)
        if conn is None:
            return {}
        loaded = _collect_plp_phase_loci(conn)
        self._plp_phase_loci[build] = loaded
        return loaded

    def normal_allele_for(
        self, rsid: str, build: str, locus: tuple[str, int] | None = None
    ) -> str | None:
        """The normal allele at `rsid` where `build`'s reference carries a variant, or None.

        With ``locus``, only the reference-carried rows at that locus answer
        (``_normal_at``, 2.6.1): another placement's normal allele never
        replaces the call's own REF, and a locus without such a row gives
        None. ClinPGx and SNPedia derive their ``alt`` against it there;
        everywhere else they keep ``Variant.ref``, even where ClinVar's REF
        differs from it. Without ``locus`` (a caller that has none), the
        rsID's single build-wide answer, as before 2.6.1: set only where
        ``reference_for`` returns the other build's REF of the same ClinVar
        variant (C at F5 rs6025 on GRCh37).
        """
        if locus is not None:
            return self._normal_at(rsid, build, locus)
        self.reference_for(rsid, build)
        return self._normal_alleles.get(build, {}).get(rsid)

    def _normal_alleles_on_other_build(
        self,
        build: str,
        reference_carried: dict[str, set[int]],
        carried_ref: dict[str, str],
    ) -> dict[str, str]:
        """The normal allele at each reference-carried rsID, from the other build.

        For each rsID, the single-base REF of the same VariationIDs on the
        other build where that row's REF differs from its ALT, written on
        this build's strand. ClinVar writes each build on its own forward
        strand, so the row's ALT, the same variant allele, gives the strand
        relation: the carried allele itself (same strand) or its complement
        (inverted). A row whose ALT is neither tells nothing. An rsID with
        no usable row, more than one candidate, or a candidate that is the
        carried allele itself, is left out.

        Without a current ClinVar cache for the other build (one build
        installed), the rsID identity table's REF on the other build is used
        instead (``other_build_refs``), when it is one base that differs
        from the allele this build's reference carries.
        """
        other = BUILD_GRCH38 if build == BUILD_GRCH37 else BUILD_GRCH37
        conn = self._connection(other)
        if conn is None or not self._cache_is_current(other):
            if self._other_build_refs is None:
                return {}
            return self._other_build_refs(carried_ref, build)
        rsids = sorted(reference_carried)
        candidates: dict[str, set[str]] = {}
        for start in range(0, len(rsids), _BATCH_CHUNK):
            chunk = rsids[start : start + _BATCH_CHUNK]
            placeholders = ",".join("?" * len(chunk))
            for rsid, ref, alt, variation_id in conn.execute(
                f"SELECT DISTINCT rsid, ref, alt, allele_id FROM clinvar_variants "
                f"WHERE rsid IN ({placeholders})",
                chunk,
            ):
                if variation_id not in reference_carried[rsid] or len(ref) != 1 or ref == alt:
                    continue
                carried = carried_ref[rsid]
                if alt == carried:
                    candidates.setdefault(rsid, set()).add(ref)
                elif len(alt) == 1 and alt == complement(carried):
                    candidates.setdefault(rsid, set()).add(complement(ref))
        return {
            rsid: next(iter(refs))
            for rsid, refs in candidates.items()
            if len(refs) == 1 and next(iter(refs)) != carried_ref[rsid]
        }

    def fetch_remote_signal(self) -> str | None:
        r"""Freshness signal derived from the per-SCV submission_summary md5.

        Before v2.2 this returned a composite VCF-md5 per build. Since
        v2.2, the cache is built from a build-agnostic
        TSV pair, and submission_summary's md5 endpoint is the change
        cadence we want to track (per-SCV submissions land daily; the
        slower-moving variant_summary only adds new VariationIDs).
        Returns the signal as ``"md5:<hex>"`` to keep ``setup()``'s
        ``signal.removeprefix("md5:")`` contract unchanged.
        """
        self.last_freshness_error: str | None = None
        signal = self._fetch_remote_signal_for_tsv()
        if signal is None:
            self.last_freshness_error = last_probe_failure_reason()
        return signal

    @staticmethod
    def _fetch_remote_signal_for_tsv() -> str | None:
        digest = _fetch_checksum(_manager_module.CLINVAR_SUBMISSION_SUMMARY_URL)
        return f"md5:{digest}" if digest is not None else None

    def cached_remote_signal(self) -> str | None:
        """Return the signal stamped at the last successful setup, or None.

        None if any managed build's cache is absent / unstamped or if the
        builds' stamps diverge (an interrupted partial reingest).

        Since v2.2 both builds share the same source TSVs and therefore
        the same remote_signal. We still cross-check that EVERY managed
        build's cache carries the stamp; a missing build means the
        last-setup didn't complete, treat as "no signal" and let
        ``db update`` decide.
        """
        signals: set[str] = set()
        for build in self._builds:
            info = get_database_info(self._db_paths[build], clinvar_record_name(build))
            if info is None or info["remote_signal"] is None:
                return None
            sig = info["remote_signal"]
            if not sig:
                return None
            signals.add(sig)
        if not signals:
            return None
        # All builds should carry the same signal (single download, single
        # ingest run). If they diverge — e.g. someone reingested one build
        # against a newer TSV — treat as "no signal" so the next
        # `db update` re-syncs both.
        if len(signals) > 1:
            return None
        return signals.pop()

    def annotate(self, variant: Variant) -> list[Annotation]:
        """Return ClinVar annotations for the alleles the user carries.

        Rows are selected by locus, never by rsID alone:
        the cache is queried at ``(chromosome, position)`` and a row
        annotates only when its REF agrees with ``variant.ref`` (when
        known) and the user carries its ALT. See ``_annotations_for``.

        ADR-0007 carrier rule, ADR-0011 indel-anchor protection and
        ADR-0035 strand-aware matching apply per row. ADR-0021: dispatch
        by ``variant.build``; a missing cache yields no annotations (the
        analyze-time build warning already told the user).
        """
        if variant.is_no_call and not variant.is_half_call:
            return []
        conn = self._connection(variant.build)
        if conn is None:
            return []
        self._count_di_calls_at_plp(conn, [variant])
        self._name_probe_di_calls(conn, [variant])
        rows = _candidate_rows(variant, self._rows_at_loci(conn, variant.build, [variant]))
        known = self._loci_of_rsids(conn, [variant])
        return self._annotations_for(variant, rows, known.get(variant.rsid))

    def bulk_resolve_rsids(self, variants: list[Variant]) -> dict[tuple[str, int, str, str], str]:
        """Resolve rsIDs by locus for variants with no usable ID.

        Real-world VCFs from variant callers (GATK HaplotypeCaller,
        DeepVariant) emit ``ID=.``. This queries ClinVar at
        ``(chromosome, position)`` and stamps ``variant.rsid`` in place
        when ``resolve_rsid_at_locus`` finds exactly one rsID whose rows
        explain every allele the user carries (duplicate
        per-SCV rows and ``1/2`` calls carrying two alts both resolve).

        Groups by ``variant.build`` and dispatches per-build (ADR-0021).
        A build whose cache is missing or not ready for this version (an
        older cache lacks columns this version reads) is skipped, as
        annotation skips it; the cache is never changed here.

        The returned ``{(chrom, pos, ref, alt): rsid}`` mapping carries
        the resolved coordinates so the pipeline's enrichment phase can
        do position-keyed gnomAD / AlphaMissense lookups. Only variants
        carrying a single alt contribute an entry: a ``1/2`` call has no
        single allele to stand for the rsID.
        """
        by_build: dict[str, list[Variant]] = {}
        for v in variants:
            if (v.is_no_call and not v.is_half_call) or not v.chromosome or v.position <= 0:
                continue
            if v.ref is None:
                # A call with neither an rsID nor a reference allele (array
                # vendor probes such as 23andMe ``i5000123``) has nothing to
                # confirm that the ClinVar row at its position is the same
                # variant; stay silent rather than guess.
                continue
            by_build.setdefault(v.build, []).append(v)

        resolved: dict[tuple[str, int, str, str], str] = {}
        for build, build_variants in by_build.items():
            if build not in self._db_paths:
                continue
            conn = self._connection(build) if self.build_ready(build) else None
            if conn is None:
                continue
            rows_at = self._rows_at_loci(conn, build, build_variants)
            for v in build_variants:
                rows = rows_at.get(variant_locus(v))
                if not rows:
                    continue
                hit = resolve_rsid_at_locus(
                    v.ref,
                    *v.carried_pair,
                    [(row[_R_REF], row[_R_ALT], row[_R_RSID]) for row in rows],
                )
                if hit is None:
                    continue
                rsid, pair = hit
                # stash the pre-resolution pseudo-rsID for audit /
                # debug before stamping. Debug-only — see
                # Variant.original_rsid docstring; the serialization-guard
                # test asserts this never reaches public output.
                v.original_rsid = v.rsid
                v.rsid = rsid
                if pair is not None:
                    resolved[(v.chromosome, v.position, *pair)] = rsid
        return resolved

    def batch_annotate(self, variants: Iterable[Variant]) -> Iterator[Annotation]:
        """Bulk-annotate via chunked locus queries per build.

        ClinVar holds one SQLite cache per build (ADR-0021). Variants are
        grouped by ``variant.build`` and each group's loci are fetched
        with chunked ``WHERE chromosome = ? AND position IN (...)``
        queries. Per-row filtering is shared with ``annotate`` through
        ``_annotations_for``, so the two paths cannot diverge.

        Variants whose build has no cache loaded are skipped silently —
        the build warning was already emitted at analyze time.
        """
        by_build: dict[str, list[Variant]] = {}
        for v in variants:
            if not v.is_no_call or v.is_half_call:
                by_build.setdefault(v.build, []).append(v)
        for build, build_variants in by_build.items():
            conn = self._connection(build)
            if conn is None:
                continue
            self._count_di_calls_at_plp(conn, build_variants)
            self._name_probe_di_calls(conn, build_variants)
            rows_at = self._rows_at_loci(conn, build, build_variants)
            matched: list[tuple[Variant, list[tuple], set[tuple[str, int]] | None]] = []
            need_loci: set[str] = set()
            for variant in build_variants:
                rows = _candidate_rows(variant, rows_at)
                if not rows:
                    continue
                if variant.is_di_call or not _is_rsid(variant.rsid):
                    matched.append((variant, rows, None))
                    continue
                record_locus = variant_locus(variant)
                candidate_loci = {record_locus} | {
                    (record_locus[0], t[0]) for t in _trimmed_alleles(variant)
                }
                if any(
                    row[_R_RSID] == variant.rsid and (row[0], row[_R_POS]) in candidate_loci
                    for row in rows
                ):
                    matched.append((variant, rows, candidate_loci))
                else:
                    need_loci.add(variant.rsid)
                    matched.append((variant, rows, None))
            known = self._loci_of(conn, need_loci) if need_loci else {}
            for variant, rows, local_loci in matched:
                yield from self._annotations_for(
                    variant,
                    rows,
                    local_loci if local_loci is not None else known.get(variant.rsid),
                )

    def alleles_at(
        self, keys: set[tuple[str, int, str, str]], build: str
    ) -> dict[tuple[str, int, str, str], tuple[tuple[str, ...], tuple[str, ...]]]:
        """Each ``(chrom, pos, REF, ALT)``'s rsIDs and ClinVar classifications, as written.

        For the CSQ field (2.8), whatever the call: the rows that are the
        key's allele as the analysis matches it (ADR-0047), at the key's
        position, REF and ALT as written or at its trimmed form
        (``trim_allele_pair``), in cache order. So a record with a ClinVar
        finding names and classifies it in CSQ as the report does. The
        classifications are each row's aggregate where ClinVar gives one,
        else its own. A key with no row is absent; so is every key when the
        build's cache cannot be read.
        """
        out: dict[tuple[str, int, str, str], tuple[tuple[str, ...], tuple[str, ...]]] = {}
        conn = self._connection(build)
        if conn is None or not keys:
            return out
        # Each row form (chrom, pos, REF, ALT) a key matches: as written, and trimmed.
        forms: dict[tuple[str, int, str, str], list[tuple[str, int, str, str]]] = {}
        for key in keys:
            chrom, pos, ref, alt = key
            for form in {key, (chrom, *trim_allele_pair(pos, ref, alt))}:
                forms.setdefault(form, []).append(key)
        by_chrom: dict[str, set[int]] = {}
        for chrom, pos, _ref, _alt in forms:
            by_chrom.setdefault(chrom, set()).add(pos)
        found: dict[tuple[str, int, str, str], tuple[list[str], list[str]]] = {}
        for chrom, positions in by_chrom.items():
            position_list = sorted(positions)
            for start in range(0, len(position_list), _BATCH_CHUNK):
                chunk = position_list[start : start + _BATCH_CHUNK]
                placeholders = ",".join("?" * len(chunk))
                for pos, ref, alt, rsid, own, aggregate in conn.execute(
                    "SELECT position, ref, alt, rsid, clinical_significance, aggregate"
                    " FROM clinvar_variants"
                    f" WHERE chromosome = ? AND position IN ({placeholders}) ORDER BY id",
                    (chrom, *chunk),
                ):
                    for key in forms.get((chrom, pos, ref.upper(), alt.upper()), ()):
                        rsids, terms = found.setdefault(key, ([], []))
                        if rsid and rsid not in rsids:
                            rsids.append(rsid)
                        term = aggregate or own
                        if term and term not in terms:
                            terms.append(term)
        return {key: (tuple(r), tuple(t)) for key, (r, t) in found.items()}

    def _rows_at_loci(
        self, conn: sqlite3.Connection, build: str, variants: Iterable[Variant]
    ) -> dict[tuple[str, int], list[tuple]]:
        """Fetch every cache row at the variants' loci, keyed by ``(chrom, pos)``.

        Rows come back in insertion order (``ORDER BY id``) so the per-SCV
        collapse and the resolver see a deterministic sequence regardless
        of SQLite's physical row order. Only positions ``build``'s cache can
        hold are queried (``_held_positions``), and a locus the previous call
        for ``build`` asked is answered from its rows (L3).
        """
        by_chrom: dict[str, set[int]] = {}
        for v in variants:
            if v.chromosome and v.position > 0:
                chrom, pos = variant_locus(v)
                by_chrom.setdefault(chrom, set()).add(pos)
                by_chrom[chrom].update(t[0] for t in _trimmed_alleles(v))
        asked, before = self._held_rows.get(build, (set(), {}))
        out: dict[tuple[str, int], list[tuple]] = {}
        now: set[tuple[str, int]] = set()
        for chrom, positions in by_chrom.items():
            position_list = []
            for pos in self._held_positions(build, chrom, positions):
                locus = (chrom, pos)
                now.add(locus)
                if locus in asked:
                    if locus in before:
                        out[locus] = before[locus]
                else:
                    position_list.append(pos)
            for start in range(0, len(position_list), _BATCH_CHUNK):
                chunk = position_list[start : start + _BATCH_CHUNK]
                placeholders = ",".join("?" * len(chunk))
                cursor = conn.execute(
                    f"SELECT chromosome, position, ref, alt, clinical_significance, "
                    f"condition, gene, review_status, allele_id, rsid, aggregate, "
                    f"submitters_same, submitters_total, outside_aggregate, "
                    f"aggregate_review_status "
                    f"FROM clinvar_variants "
                    f"WHERE chromosome = ? AND position IN ({placeholders}) ORDER BY id",
                    (chrom, *chunk),
                )
                for row in cursor:
                    out.setdefault((row[0], row[1]), []).append(row)
        # Only this call's loci are held: one batch at a time.
        self._held_rows[build] = (now, out)
        return out

    def _count_di_calls_at_plp(self, conn: sqlite3.Connection, variants: list[Variant]) -> None:
        """ADR-0051: count D/I array calls whose rsID has an aggregate-P/LP row.

        ``D`` and ``I`` are an array's codes for a deletion and an insertion
        allele, so they never equal a ClinVar ALT and are never matched.
        """
        di_calls = [
            v
            for v in variants
            if _is_rsid(v.rsid) and not {v.allele1, v.allele2}.isdisjoint(DI_ALLELES)
        ]
        rsids = sorted({v.rsid for v in di_calls})
        plp: set[str] = set()
        genes: dict[str, str] = {}
        for start in range(0, len(rsids), _BATCH_CHUNK):
            chunk = rsids[start : start + _BATCH_CHUNK]
            placeholders = ",".join("?" * len(chunk))
            for rsid, aggregate, gene in conn.execute(
                f"SELECT DISTINCT rsid, aggregate, gene FROM clinvar_variants "
                f"WHERE rsid IN ({placeholders}) ORDER BY id",
                chunk,
            ):
                if is_pathogenic_aggregate(aggregate or ""):
                    plp.add(rsid)
                    genes.setdefault(rsid, gene or "")
        self._di_calls_at_plp_rsids += sum(1 for v in di_calls if v.rsid in plp)
        for v in di_calls:
            if v.rsid in plp:
                self._di_calls_at_plp.setdefault(v.rsid, (v.genotype, genes[v.rsid]))

    def set_allele_evidence_provider(
        self, provider: Callable[[Variant], frozenset[str]] | None
    ) -> None:
        """Wire gnomAD's own-rsID alleles in as allele evidence for this run.

        Asked only when the identity table and ClinVar's own rows do not hold
        every called base, so the union does not depend on which source
        filled REF. None (gnomAD off or not ready) supplies nothing.
        """
        self._allele_evidence_provider = provider

    def _others_allowed(self, variant: Variant, rows: list[tuple]) -> bool:
        """Whether a chip call may match another rsID's row at its locus.

        The call's own rsID's single-base alleles there are the evidence: the
        identity table's SNV rows and gnomAD's rows (``allele_evidence``, from
        the resolution step), ClinVar's own SNV rows of the rsID here, and,
        when those do not hold every called base, gnomAD's rows of the rsID
        asked directly (``set_allele_evidence_provider``), so the union does
        not depend on which source filled REF. The
        call may match another rsID's row only when every called base is in
        that evidence. When it names a base outside it (``foreign_alleles``),
        or nothing knows the rsID's alleles (``unknown_alleles``), only its own
        rows match, and the call is counted and named at a P/LP locus. A VCF
        record (REF and ALT from the file), a sequence call, and a call whose
        REF was given with it rather than filled by the resolution step are
        not judged.
        """
        called = {a.upper() for a in variant.carried_pair if a and a != NO_CALL_MARKER}
        if variant.ref_from_input or not called or not called <= _SNV_BASES:
            return True
        pos = variant_locus(variant)[1]
        own = {
            a.upper()
            for row in rows
            if row[_R_RSID] == variant.rsid
            and row[_R_POS] == pos
            and len(row[_R_REF]) == 1
            and len(row[_R_ALT]) == 1
            for a in (row[_R_REF], row[_R_ALT])
        }
        evidence = (variant.allele_evidence or frozenset()) | own
        if evidence and called <= evidence:
            return True
        if self._allele_evidence_provider is not None:
            # gnomAD's rows of the rsID, whatever filled REF.
            evidence |= self._allele_evidence_provider(variant)
            if evidence and called <= evidence:
                return True
        if not evidence and variant.ref is not None and variant.allele_evidence is None:
            # A REF given with the call, not filled by the resolution step
            # (direct use of the annotator): judged by REF as before.
            return True
        other_rows = [row for row in rows if row[_R_RSID] and row[_R_RSID] != variant.rsid]
        gene = self._plp_gene_at_locus(variant, rows)
        if evidence:
            # A base outside the rsID's alleles: counted where a P/LP row
            # stands, with whether another rsID's row is there.
            if gene is not None:
                self._foreign_allele_calls_at_plp_loci += 1
            self._note_unchecked(
                variant, "foreign_alleles", gene, "other_rsid" if other_rows else ""
            )
        elif other_rows:
            # Nothing knows the rsID's alleles here: another rsID's row could
            # be taken for the call.
            other_gene = self._plp_gene_at_locus(variant, other_rows)
            if other_gene is not None:
                self._unknown_allele_calls_at_plp_loci += 1
            self._note_unchecked(variant, "unknown_alleles", other_gene, "other_rsid")
        return False

    def _note_unchecked(
        self, variant: Variant, reason: str, gene: str | None, detail: str = ""
    ) -> None:
        """Keep a call ClinVar did not fully check, for the report's naming.

        ``gene`` is the gene of an aggregate-P/LP row at the locus, or None
        where there is none (the call is then named only at a high-value rsID);
        a D/I call named by position under an rsID ClinVar holds gives that
        rsID's own gene.
        """
        key = (variant.rsid, reason)
        loc = variant_locus(variant)
        self._unchecked.setdefault(key, (variant.genotype, gene, detail))
        self._unchecked_loci.setdefault(key, loc)
        is_positioned_probe = not _is_rsid(variant.rsid) and bool(loc[0]) and loc[1] > 0
        ekey = (
            (variant.rsid, reason, loc[0], loc[1])
            if is_positioned_probe
            else (variant.rsid, reason, "", 0)
        )
        existing = self._unchecked_entries.get(ekey)
        if existing is None:
            self._unchecked_entries[ekey] = ({variant.genotype}, gene, detail)
        else:
            calls_set, prev_gene, prev_detail = existing
            calls_set.add(variant.genotype)
            chosen_gene = prev_gene
            if (
                (chosen_gene is None and gene is not None)
                or (chosen_gene == "" and gene)
                or (chosen_gene and gene and gene < chosen_gene)
            ):
                chosen_gene = gene
            chosen_detail = prev_detail
            if (not chosen_detail and detail) or (
                chosen_detail and detail and detail < chosen_detail
            ):
                chosen_detail = detail
            self._unchecked_entries[ekey] = (calls_set, chosen_gene, chosen_detail)

    @staticmethod
    def _plp_gene_at_locus(variant: Variant, rows: list[tuple]) -> str | None:
        """The gene of an aggregate-P/LP row at the call's position, or None."""
        pos = variant_locus(variant)[1]
        for row in rows:
            if row[_R_POS] == pos and is_pathogenic_aggregate(row[_R_AGGREGATE] or ""):
                return row[_R_GENE] or ""
        return None

    def unchecked(self) -> dict[tuple[str, str], tuple[str, str | None, str]]:
        """Calls ClinVar did not fully check: (ID, reason) -> (call, P/LP gene, detail).

        The gene is None where no aggregate-P/LP row stands at the locus. A D/I
        call named by position gives its rsID's own ClinVar gene where ClinVar
        holds the rsID, and says in the detail which row named it.
        """
        return dict(self._unchecked)

    def unchecked_loci(self) -> dict[tuple[str, str], tuple[str, int]]:
        """Normalized ``(chromosome, position)`` for each entry in ``unchecked()``."""
        return dict(self._unchecked_loci)

    def unchecked_entries(
        self,
    ) -> list[tuple[str, str, str, str | None, str, str, int]]:
        """Locus-preserving unchecked entries: (site, reason, call, gene, detail, chrom, pos)."""
        return [
            (site, reason, "; ".join(sorted(c for c in calls_set if c)), gene, detail, chrom, pos)
            for (site, reason, chrom, pos), (calls_set, gene, detail) in sorted(
                self._unchecked_entries.items()
            )
        ]

    def plp_genes(self, rsids: Iterable[str], build: str) -> dict[str, str]:
        """The rsIDs with an aggregate-P/LP row on ``build``, with ClinVar's gene."""
        wanted = sorted({r for r in rsids if _is_rsid(r)})
        conn = self._connection(build) if wanted else None
        if conn is None:
            return {}
        out: dict[str, str] = {}
        for start in range(0, len(wanted), _BATCH_CHUNK):
            chunk = wanted[start : start + _BATCH_CHUNK]
            placeholders = ",".join("?" * len(chunk))
            for rsid, aggregate, gene in conn.execute(
                f"SELECT DISTINCT rsid, aggregate, gene FROM clinvar_variants "
                f"WHERE rsid IN ({placeholders}) ORDER BY id",
                chunk,
            ):
                if is_pathogenic_aggregate(aggregate or ""):
                    out.setdefault(rsid, gene or "")
        return out

    def plp_at_sites(
        self, sites: Sequence[tuple[str, frozenset[tuple[int, str, str]]]], build: str
    ) -> list[tuple[str, str] | None]:
        """ClinVar's rsID and gene of an aggregate-P/LP row for each site's carried ALT.

        ``sites`` are (chromosome, the carried alleles) on ``build``, each
        allele ``(position, REF, ALT)`` against its own record's REF; the
        answer is aligned with them, one entry per site, so two sites at one
        position never share evidence. A row counts at an allele's key as
        written or trimmed (ADR-0047: ``GA>TA`` is ClinVar's ``G>T``,
        ``GACT>GAT`` its ``AC>A`` one base on): a P/LP row for an ALT the
        records do not carry does not. None where there is no such row.
        Read only (2.7.1, a contradicting split site).
        """
        conn = self._connection(build) if sites else None
        if conn is None:
            return [None for _ in sites]
        rows_at: dict[tuple[str, int], list[tuple]] = {}
        out: list[tuple[str, str] | None] = []
        for chrom, alleles in sites:
            keys = {(pos, ref.upper(), alt.upper()) for pos, ref, alt in alleles}
            keys |= {trim_allele_pair(*key) for key in keys}
            found = None
            for pos in sorted({key[0] for key in keys}):
                rows = rows_at.get((chrom, pos))
                if rows is None:
                    rows = rows_at[(chrom, pos)] = conn.execute(
                        "SELECT rsid, ref, alt, aggregate, gene FROM clinvar_variants "
                        "WHERE chromosome = ? AND position = ? ORDER BY id",
                        (chrom, pos),
                    ).fetchall()
                found = next(
                    (
                        (rsid or "", gene or "")
                        for rsid, row_ref, row_alt, aggregate, gene in rows
                        if (pos, (row_ref or "").upper(), (row_alt or "").upper()) in keys
                        and is_pathogenic_aggregate(aggregate or "")
                    ),
                    None,
                )
                if found is not None:
                    break
            out.append(found)
        return out

    def _name_probe_di_calls(self, conn: sqlite3.Connection, variants: list[Variant]) -> None:
        """Name a D/I call that ClinVar cannot place by rsID, by position.

        That is a vendor probe's D/I call (no rsID) and a D/I call under an rsID
        with no aggregate-P/LP row on this build (absent, merged or outdated, or
        held only as Benign or VUS); a P/LP rsID's D/I call is counted and named
        by rsID (``_count_di_calls_at_plp``), so it is not named twice. It
        is named by an aggregate-P/LP row at its own position, or by an
        aggregate-P/LP indel row at or before it whose reference span covers
        the position or ends at most ``_PROBE_INDEL_SLACK`` bases before it.
        The span is the REF's length: an insertion covers no reference base
        after its anchor. Indels with a REF up to ``_SHORT_INDEL`` bases are
        found in a fixed window behind the call; longer ones are read in one
        scan per build and looked up by chromosome (``_long_plp_indels``), so
        an unrelated long indel elsewhere does not widen every call's window.
        Naming only; the call is still not interpreted.

        The detail says which row named it. A call under an rsID
        ClinVar holds keeps that rsID's own ClinVar gene; a vendor probe's or
        an unheld rsID's call takes the naming row's gene.
        """
        di_calls = [v for v in variants if v.is_di_call and v.chromosome and v.position > 0]
        held = self._held_rsids(conn, {v.rsid for v in di_calls if _is_rsid(v.rsid)})
        for v in di_calls:
            plp, own_gene = held.get(v.rsid, (False, None))
            if plp:
                continue
            chrom, pos = variant_locus(v)
            # (gene, how the row reaches the call, bases from its REF's end to the call)
            named: tuple[str, str, int] | None = None
            for row_pos, ref, alt, row_gene, aggregate in conn.execute(
                "SELECT position, ref, alt, gene, aggregate FROM clinvar_variants "
                "WHERE chromosome = ? AND position BETWEEN ? AND ? ORDER BY id",
                (chrom, pos - _SHORT_INDEL - _PROBE_INDEL_SLACK, pos),
            ):
                if is_pathogenic_aggregate(aggregate or "") and (
                    row_pos == pos or _covers(row_pos, ref, alt, pos)
                ):
                    named = (row_gene or "", *_reach(row_pos, ref, pos))
                    break
            if named is None:
                long_rows = self._long_plp_indels(conn, v.build, chrom)
                named = next(
                    ((g, *_reach(at, ref, pos)) for at, ref, alt, g in long_rows
                     if _covers(at, ref, alt, pos)),
                    None,
                )  # fmt: skip
            if named is not None:
                gene, reach, gap = named
                row = (
                    "a Pathogenic or Likely pathogenic "
                    + ("variant" if reach == _AT else "indel")
                    + (f" in {gene}" if gene else "")
                )
                detail = {
                    _AT: f"{row} is at its position",
                    _SPANS: f"{row} covers its position",
                    _NEAR: f"{row} ends {gap} base{'s' if gap > 1 else ''} before its position",
                }[reach]
                if own_gene is not None:
                    # Only an rsID ClinVar holds is said to be classified otherwise.
                    detail += (
                        ". ClinVar does not classify this rsID itself as Pathogenic or "
                        "Likely pathogenic"
                    )
                self._note_unchecked(
                    v, "di_call", own_gene if own_gene is not None else gene, detail
                )

    def _long_plp_indels(
        self, conn: sqlite3.Connection, build: str, chrom: str
    ) -> list[tuple[int, str, str, str]]:
        """Aggregate-P/LP rows of a chromosome whose REF is longer than ``_SHORT_INDEL``.

        Every chromosome's are read in one scan of the table, once per build and
        connection, and cleared on ``close``: a query per chromosome went
        through the position index and a sort each time, many times slower
        than one scan for a chip with D/I calls on every chromosome.
        """
        if build not in self._long_indels:
            by_chrom: dict[str, list[tuple[int, str, str, str]]] = {}
            for row_chrom, row_pos, ref, alt, gene, aggregate in conn.execute(
                "SELECT chromosome, position, ref, alt, gene, aggregate FROM clinvar_variants "
                "WHERE length(ref) > ? ORDER BY id",
                (_SHORT_INDEL,),
            ):
                if is_pathogenic_aggregate(aggregate or ""):
                    by_chrom.setdefault(row_chrom, []).append((row_pos, ref, alt, gene or ""))
            self._long_indels[build] = by_chrom
        return self._long_indels[build].get(chrom, [])

    @staticmethod
    def _held_rsids(conn: sqlite3.Connection, rsids: set[str]) -> dict[str, tuple[bool, str]]:
        """The rsIDs among ``rsids`` ClinVar holds on this build: rsID -> (P/LP, gene).

        P/LP is whether any row's aggregate is Pathogenic or Likely pathogenic;
        such an rsID's D/I call is counted and named by rsID
        (``_count_di_calls_at_plp``). Any other rsID's D/I call, Benign or VUS
        rows included, is named by position, under the rsID's own
        ClinVar gene: its first row's with a gene, or "".
        """
        wanted = sorted(rsids)
        held: dict[str, tuple[bool, str]] = {}
        for start in range(0, len(wanted), _BATCH_CHUNK):
            chunk = wanted[start : start + _BATCH_CHUNK]
            placeholders = ",".join("?" * len(chunk))
            for rsid, aggregate, gene in conn.execute(
                f"SELECT rsid, aggregate, gene FROM clinvar_variants "
                f"WHERE rsid IN ({placeholders}) ORDER BY id",
                chunk,
            ):
                plp, own = held.get(rsid, (False, ""))
                held[rsid] = (plp or is_pathogenic_aggregate(aggregate or ""), own or gene or "")
        return held

    def di_calls_at_plp(self) -> dict[str, tuple[str, str]]:
        """The D/I calls ``di_calls_at_plp_rsids`` counts: rsID -> (call, gene)."""
        return dict(self._di_calls_at_plp)

    def loci_of_rsids(self, rsids: set[str], *, build: str) -> dict[str, set[tuple[str, int]]]:
        """Where ClinVar places each of ``rsids`` on ``build``; empty without a current cache.

        For the pipeline's reference-carried calls: an explicit record naming
        an rsID held only elsewhere keeps that rsID for the placement guard.
        """
        conn = self._connection(build)
        if conn is None or not self._cache_is_current(build):
            return {}
        return self._loci_of(conn, rsids)

    def _loci_of_rsids(
        self, conn: sqlite3.Connection, variants: Iterable[Variant]
    ) -> dict[str, set[tuple[str, int]]]:
        """Where ClinVar places each input rsID on this build, keyed by rsID."""
        return self._loci_of(conn, {v.rsid for v in variants})

    @staticmethod
    def _loci_of(conn: sqlite3.Connection, wanted: set[str]) -> dict[str, set[tuple[str, int]]]:
        """Where ClinVar places each of the ``wanted`` rsIDs, keyed by rsID."""
        rsids = sorted(r for r in wanted if _is_rsid(r))
        out: dict[str, set[tuple[str, int]]] = {}
        for start in range(0, len(rsids), _BATCH_CHUNK):
            chunk = rsids[start : start + _BATCH_CHUNK]
            placeholders = ",".join("?" * len(chunk))
            for rsid, chrom, pos in conn.execute(
                f"SELECT DISTINCT rsid, chromosome, position FROM clinvar_variants "
                f"WHERE rsid IN ({placeholders})",
                chunk,
            ):
                out.setdefault(rsid, set()).add((chrom, pos))
        return out

    def _annotations_for(
        self,
        variant: Variant,
        rows: list[tuple],
        rsid_loci: set[tuple[str, int]] | None = None,
    ) -> list[Annotation]:
        """Turn the cache rows at a variant's locus into Annotations.

        A row annotates only when all of these hold:

        - REF == ALT means this build's reference carries the row's allele:
          a variant allele (F5 c.1601G>A is T>T on GRCh37, whose reference
          base is the Leiden allele) or, for a normal-allele record (HGVS
          ``c.N=``, ``normal_allele``), the normal allele (CASP12 rs497116
          is G>G on GRCh37 and A>G on GRCh38; cache ``iv:9``). The loader
          drops REF == ALT rows that are not SNVs. Such a row annotates a
          user who carries its ALT, counting copies of it, like any other
          row; P/LP classifications of normal-allele records are dropped
          at load.
        - The row's REF equals ``variant.ref`` when the input supplies one.
          A VCF is forward strand by specification and an array call's REF
          comes from the identity table at the same forward locus, so a
          complemented REF is not the same variant: a one-base VCF REF that
          is none of the rows' one-base REFs is counted (``ref_mismatches``).
          Together with the locus this identifies the variant by
          ``(chrom, pos, ref, alt)`` rather than by rsID.
        - ADR-0011: ClinVar indels never match single-base array calls.
          A call whose REF came from the input (a VCF record) is exempt:
          REF equality already pins the variant, and a homozygous deletion
          to one base carries no multi-base allele (ADR-0047).
        - ADR-0035 / ADR-0007: the user carries the ALT.
        - ADR-0047: a VCF allele written untrimmed (``GTT>GT,G``,
          ``CA>TA``) also matches the row equal to its trimmed form, at
          the trimmed position. The annotation then carries the row's
          position and alleles; the genotype is shown as the file wrote it.
        - ADR-0047: a VCF half call (``./1``) is assessed on its called
          allele and shown as ``T/.``.
        - Benign rows are suppressed unless ``include_benign``.

        Two guards decide whether the locus may be matched at all:

        - A call with no reference allele is locus-matched only when
          ClinVar holds its rsID on this build (``rsid_loci``, every
          position ClinVar records for that rsID). That excludes array
          vendor probes without an rsID (23andMe ``i5000123``) and array
          calls whose rsID neither ClinVar nor the identity table holds (a
          withdrawn or merged ID): nothing confirms that the row at the
          position describes the same variant. The pipeline fills REF only
          from the identity rows of the call's own rsID, so a call with a
          REF is either one of those or a VCF record whose REF came from
          the file, and the REF check applies to it.
        - When the input carries an rsID that ClinVar places elsewhere
          and not at the input's locus, the rows at the locus belong to a
          different variant and are not reported under the input's rsID.

        - ADR-0046: a row without an rsID matches only a call whose REF
          came from the input file (``Variant.ref_from_input``, VCF).

        The Annotation's rsID is the matching row's when the input names
        another rsID ClinVar holds among these rows (another ALT of a
        multi-allelic record, an untrimmed allele's other form). Otherwise
        it is the input's when it has one (a merged or alias rsID is kept),
        then the row's, then the input's own ID (``""`` for a VCF ID of
        "."). Identical per-SCV rows collapse.
        """
        if (variant.is_no_call and not variant.is_half_call) or variant.is_di_call:
            # A D/I call, mixed (``AD``) or not, is not interpreted (ADR-0070).
            # ``annotate`` and ``batch_annotate`` have already counted it at a
            # P/LP rsID, and named a vendor probe's by the indel rows near it
            # (``_name_probe_di_calls``).
            return []
        if variant.ref is None and not rsid_loci:
            gene = self._plp_gene_at_locus(variant, rows)
            if gene is not None and _is_rsid(variant.rsid):
                # an rsID neither ClinVar nor the identity table knows,
                # at a P/LP position: nothing says the row is its variant.
                self._unknown_allele_calls_at_plp_loci += 1
                self._note_unchecked(variant, "unknown_alleles", gene)
            elif gene is not None and variant.rsid:
                # ADR-0051: a non-rsID vendor probe at a locus with an
                # aggregate-P/LP row, also named.
                self._i_probes_at_plp_loci += 1
                self._note_unchecked(variant, "vendor_probe", gene)
            return []
        # whether another rsID's row at the locus may match a chip
        # call. The call's own rows always may.
        others_allowed = self._others_allowed(variant, rows)
        record_locus = variant_locus(variant)
        trimmed = _trimmed_alleles(variant)
        if rsid_loci and not rsid_loci & (
            {record_locus} | {(record_locus[0], t[0]) for t in trimmed}
        ):
            if _carries_a_row_allele(variant, rows, trimmed):
                # The exact allele of another variant's row, not reported
                # under this rsID; counted, and named where it matters.
                self._placed_elsewhere_calls += 1
                self._note_unchecked(variant, "placed_elsewhere", None)
            return []
        allele1, allele2 = variant.carried_pair
        user_is_multibase = len(allele1) > 1 or len(allele2) > 1
        # ADR-0023: report the user's actual diploid call consistently
        # across annotators, not the matched ALT base alone.
        user_diploid = diploid_label(variant)
        matched_trimmed = False
        ref_agrees = False
        # The rsIDs ClinVar holds among these rows. A record naming one of
        # them can match the rows of the others (another ALT of a
        # multi-allelic record, an untrimmed allele's other form): each
        # such row carries its own rsID.
        locus_rsids = {row[_R_RSID] for row in rows if row[_R_RSID]}
        annotations: list[Annotation] = []
        for row in rows:
            (
                _chrom,
                row_pos,
                ref,
                alt,
                clnsig,
                condition,
                gene,
                review_status,
                allele_id,
                row_rsid,
                aggregate,
                submitters_same,
                submitters_total,
                outside_aggregate,
                aggregate_review_status,
            ) = row
            if not row_rsid and not variant.ref_from_input:
                # ADR-0046: a variant without an rsID is identified by its
                # locus and alleles alone, so only a REF read from the
                # input (VCF) can confirm it. An array call's REF comes
                # from the rsID identity table of its own rsID.
                continue
            if row_rsid != variant.rsid and not others_allowed:
                # another rsID's row, for a chip call whose bases
                # its own rsID's known alleles do not hold, or whose alleles
                # nothing knows.
                continue
            written = trimmed.get((row_pos, ref, alt))
            if written is not None:
                ref_agrees = True
                # ADR-0047: the row is a carried allele's trimmed form.
                carried = tuple(
                    _in_trimmed_frame(a, variant, row_pos, ref) for a in (allele1, allele2)
                )
                locus = (record_locus[0], row_pos)
            else:
                if row_pos != record_locus[1]:
                    continue
                # A REF from a VCF is forward strand by specification, and
                # an array call's REF comes from the identity table at the
                # same forward locus as ClinVar's: only an equal REF is the
                # same variant. A complemented REF is a mismatch.
                if variant.ref is not None and variant.ref != ref:
                    continue
                ref_agrees = True
                clinvar_is_indel = len(ref) > 1 or len(alt) > 1
                if clinvar_is_indel and not user_is_multibase and not variant.ref_from_input:
                    continue
                if alt not in (allele1, allele2):
                    continue
                carried = (allele1, allele2)
                locus = record_locus
            sig_label = _normalize_clnsig(clnsig) if clnsig else "unknown"
            if not self._include_benign and sig_label in _BENIGN_CLNSIGS:
                continue
            own_magnitude = _CLNSIG_MAGNITUDE.get(sig_label)
            if own_magnitude is None:
                # ADR-0045: a classification Allelix has no score for is not
                # shown, and the run counts it.
                self._unrecognised_rows += 1
                continue
            magnitude = _scored_magnitude(
                own_magnitude, clnsig or "", aggregate or "", outside_aggregate
            )
            description = (
                f"ClinVar classifies this allele as "
                f"{clnsig.replace('_', ' ') if clnsig else 'unknown significance'}"
            )
            references = [f"clinvar:allele/{allele_id}"] if allele_id else []
            matched_trimmed = matched_trimmed or written is not None
            if row_rsid and row_rsid in _rejected_rsids(variant):
                # the identity check rejected this name for the call: ClinVar's
                # row carrying it names nothing either
                row_rsid = ""
            annotations.append(
                Annotation(
                    source=self.name,
                    rsid=_chain_row_name(
                        variant,
                        (written if written is not None else alt),
                        row_rsid,
                        locus_rsids,
                        (row_pos, ref, alt),
                    )
                    if variant.naming
                    # A name the identity table rejected for this ALT
                    # (ADR-0063) never names its rows: ClinVar's own does.
                    else (
                        row_rsid
                        if _rejected_name(variant, written if written is not None else alt)
                        # At a site with more than one ALT: ClinVar's own rsID,
                        # else the ALT's one name (``alt_naming``), never a
                        # name that belongs to another ALT.
                        else row_rsid
                        or variant.alt_names.get(
                            (written if written is not None else alt).upper(), ""
                        )
                        if variant.alt_names is not None
                        else row_rsid
                        if row_rsid and variant.rsid in locus_rsids
                        else variant.rsid
                        if _is_rsid(variant.rsid)
                        else row_rsid or variant.rsid
                    ),
                    significance=f"clinvar_{sig_label}",
                    category="clinical",
                    magnitude=magnitude,
                    description=description,
                    attribution=self.attribution,
                    genotype_match=user_diploid,
                    references=references,
                    # A cache built before 2.5.2 kept every ID after the
                    # first; the names are cleaned as they are read.
                    condition=""
                    if not condition or condition == "."
                    else clinvar_condition_names(condition),
                    gene=gene or "",
                    review_status=review_status or "",
                    aggregate_review_status=aggregate_review_status or "",
                    alt=alt,
                    locus_ref=ref,
                    carried_alleles=carried,
                    locus=locus,
                    record_key=None
                    if written is None or variant.ref is None
                    else (variant.chromosome, variant.position, variant.ref, written),
                    reference_carries_alt=ref == alt,
                    clinvar_aggregate=aggregate or "",
                    submitters_same=submitters_same,
                    submitters_total=submitters_total,
                    aggregate_capped=magnitude < own_magnitude,
                    outside_aggregate=outside_aggregate != CONTRIBUTES_TO_AGGREGATE,
                )
            )
        if matched_trimmed:
            self._trimmed_matches += 1
        if (
            variant.ref_from_input
            and not ref_agrees
            and len(variant.ref or "") == 1
            and any(row[_R_POS] == record_locus[1] and len(row[_R_REF]) == 1 for row in rows)
        ):
            # A one-base VCF REF that is none of ClinVar's one-base REFs at
            # the position: mis-coordinated input, the complement included.
            self._ref_mismatches += 1
        return _collapse_identical_scvs(annotations)


# Column positions in ``_rows_at_loci`` rows used outside the unpacking.
_R_POS = 1
_R_REF = 2
_R_ALT = 3
_R_GENE = 6
_R_RSID = 9
_R_AGGREGATE = 10
# Bases a chip call's alleles must be to be judged by the foreign-allele guard.
_SNV_BASES = frozenset("ACGT")
# indels with a REF up to this length are found in a fixed window behind
# a D/I call; longer ones are read in one scan per build, by chromosome.
_SHORT_INDEL = 64
# how far past an indel row's span a vendor probe's D/I call may stand
# and still be named by it. ClinVar writes an indel left-aligned, while a chip
# can give a position at the right end of a short repeat (BRCA1 5382insC: the
# row at 41209079, the probe at 41209083). Naming only; nothing is matched.
_PROBE_INDEL_SLACK = 5


# How a P/LP row that names a D/I call reaches it: a row at the call's
# position, an indel whose REF span holds the position, or one whose span ends
# up to ``_PROBE_INDEL_SLACK`` bases before it.
_AT, _SPANS, _NEAR = "at", "spans", "near"


def _reach(row_pos: int, ref: str, pos: int) -> tuple[str, int]:
    """How a naming row at ``row_pos`` with ``ref`` reaches a call at ``pos``.

    With the number of bases from the row's last REF base to the call (0
    unless the call is past the REF span).
    """
    if row_pos == pos:
        return _AT, 0
    gap = pos - (row_pos + len(ref) - 1)
    return (_NEAR, gap) if gap > 0 else (_SPANS, 0)


def _covers(row_pos: int, ref: str, alt: str, pos: int) -> bool:
    """True when an indel row's reference span reaches ``pos``.

    Only an indel (REF or ALT longer than one base) has a span: its REF's
    bases, ``row_pos`` to ``row_pos + len(ref) - 1`` inclusive, plus up to
    ``_PROBE_INDEL_SLACK`` bases after the last. An insertion's REF is its anchor
    alone, so a long insertion reaches no further than a short one.
    """
    indel = len(ref) > 1 or len(alt) > 1
    return indel and row_pos <= pos <= row_pos + len(ref) - 1 + _PROBE_INDEL_SLACK


# An allele that has another shape at a trimmed row's position (the deletion
# ``GC>A`` beside ``GC>AC``, whose trimmed form is ``G>A``): VCF's symbol for
# an allele that overlaps the site differently. It is never a row's ALT, so it
# is not counted as a copy of one.
_OTHER_SHAPE = "*"


def _in_trimmed_frame(allele: str, variant: Variant, position: int, ref: str) -> str:
    """One of the call's alleles as written at a trimmed row's ``position`` and ``ref``."""
    if allele == NO_CALL_MARKER:
        return allele
    if allele == variant.ref:
        return ref
    trimmed = trim_allele_pair(variant.position, variant.ref or "", allele)
    return trimmed[2] if trimmed[:2] == (position, ref) else _OTHER_SHAPE


def _carries_a_row_allele(
    variant: Variant, rows: list[tuple], trimmed: dict[tuple[int, str, str], str]
) -> bool:
    """Whether the call carries a row's exact ALT at that row's position and REF.

    As written (the call's POS and REF), or trimmed (ADR-0047). A row whose
    ALT is the REF (the reference base carries ClinVar's allele) counts when
    the call carries that base.
    """
    pos = variant_locus(variant)[1]
    carried = {a for a in variant.carried_pair if a != NO_CALL_MARKER}
    for row in rows:
        ref, alt, at = row[_R_REF], row[_R_ALT], row[_R_POS]
        if at == pos and alt in carried and (variant.ref is None or ref == variant.ref):
            return True
        if (at, ref, alt) in trimmed:
            return True
    return False


def _chain_row_name(
    variant: Variant,
    allele: str,
    row_rsid: str,
    locus_rsids: frozenset[str] | set[str],
    row_allele: tuple[int, str, str] | None = None,
) -> str:
    """A ClinVar row's name for one ALT of the call, by the naming chain's stored result.

    The row is shown under its own rsID unless that is a rejected written or
    listed name; else under the ALT's name. A plain single-ALT record keeps
    2.7.1's rule (``naming_chain.clinvar_row_names``). ``row_allele``, the
    row's own ``(position, REF, ALT)``, picks the record of a split site whose
    trimmed allele it is, where two records write the same ALT (``GAC>G``
    beside ``GA>G``).
    """
    from allelix.annotators.naming_chain import clinvar_row_names
    from allelix.utils.allele import trim_allele_pair

    allele = allele.upper()
    record = variant.record_index
    site = variant.split_site
    own = None
    if site is not None and site.records and row_allele is not None:
        at, ref, alt = row_allele
        row = trim_allele_pair(at, ref.upper(), alt.upper())
        writers = [
            r
            for r in site.records
            if "," not in r.alt
            and trim_allele_pair(site.position, r.ref.upper(), r.alt.upper()) == row
        ]
        # the call's own record first: a sibling that writes the same ALT (a no-call or
        # filtered record beside a kept call) never lends the call its name
        callers = {rec for _a, rec in variant.allele_records or ()} | {variant.record_index}
        carried = {a.upper() for a in (variant.allele1, variant.allele2)} - {NO_CALL_MARKER}
        own = next((r for r in writers if r.index in callers), None)
        if own is None and not (allele in carried and variant.record_index is not None):
            own = writers[0] if writers else None
    if own is not None:
        # the record whose trimmed allele the row is; the call may write that
        # allele in the site's frame (GA>G as GC against GAC)
        record, allele = own.index, own.alt.upper()
    else:
        for a, rec in variant.allele_records or ():
            if a.upper() == allele:
                record = rec
                break
    naming = variant.naming or {}
    named = naming.get((record, allele))
    if named is None:
        # another spelling of the same allele on one of the call's own records;
        # never a sibling record's name for the same ALT
        mine = {rec for _a, rec in variant.allele_records or ()} | {record, variant.record_index}
        named = next((n for (rec, a), n in naming.items() if a == allele and rec in mine), None)
    if named is None:
        return row_rsid or variant.rsid
    names = clinvar_row_names(named, locus_rsids=frozenset(locus_rsids))
    return names.get(row_rsid, named.rsid) if row_rsid else names[""]


def _rejected_rsids(variant: Variant) -> frozenset[str]:
    """The written rsIDs the identity check rejected for a split-site call's ALTs.

    A name found only by position and then dropped is not among them: ClinVar's
    own row is positional evidence of its own, and its rsID still names it.
    """
    site = variant.split_site
    if site is None:
        return frozenset()
    return frozenset(
        b.rsid for b in site.alleles if b.rejected and b.rsid and b.source != "position"
    )


def _rejected_name(variant: Variant, allele: str) -> bool:
    """Whether a split-site call's name for ``allele`` (as the call writes it) was rejected."""
    site = variant.split_site
    if site is None:
        return False
    allele = allele.upper()
    return any(b.rejected and b.alt.upper() == allele for b in site.alleles)


def _trimmed_alleles(variant: Variant) -> dict[tuple[int, str, str], str]:
    """A VCF call's carried alleles that its record wrote untrimmed (ADR-0047).

    Maps each one's trimmed ``(position, ref, alt)`` to the allele as
    written. Empty for a call whose REF did not come from the input:
    trimming against a REF from a reference table would be a guess.
    """
    if not variant.ref_from_input or variant.ref is None:
        return {}
    if len(variant.ref) == 1:
        # ``trim_allele_pair`` keeps a one-base REF as it is.
        return {}
    out: dict[tuple[int, str, str], str] = {}
    for allele in set(variant.carried_pair):
        if allele in (variant.ref, NO_CALL_MARKER):
            continue
        key = trim_allele_pair(variant.position, variant.ref, allele)
        if key != (variant.position, variant.ref, allele):
            out[key] = allele
    return out


def _candidate_rows(variant: Variant, rows_at: dict[tuple[str, int], list[tuple]]) -> list[tuple]:
    """The cache rows at a call's locus, plus those at its trimmed alleles' positions."""
    chrom, pos = variant_locus(variant)
    rows = list(rows_at.get((chrom, pos), []))
    for trimmed_pos in sorted({t[0] for t in _trimmed_alleles(variant)} - {pos}):
        rows.extend(rows_at.get((chrom, trimmed_pos), []))
    return rows


def _co_located_vetoes_candidate(
    candidate: str,
    locus_alleles: Iterable[tuple[str, str, int]],
) -> bool:
    """Return True if co-located single-base ClinVar rows at the locus contradict ``candidate``.

    Any co-located ``normal_allele == 0`` row whose ``alt == candidate`` marks
    ``candidate`` as a variant and always vetoes it. When the locus carries
    ``normal_allele == 0`` variant rows, any co-located ``normal_allele == 1``
    record naming a different (or multiple conflicting) normal allele also
    vetoes ``candidate``. On a locus holding only ``normal_allele == 1`` rows,
    only an unambiguous non-reference-carried ``ref != alt`` record whose
    single ``ref == candidate`` (and single ``alt != candidate``, such as
    CASP12 on GRCh38) is preserved; any ``ref == alt`` normal-allele row or
    disagreeing normal-only records veto ``candidate``.
    """
    var_alleles: set[str] = set()
    exp_normals: set[str] = set()
    normal_refs: set[str] = set()
    has_ref_eq_alt_normal = False
    for ref, alt, normal in locus_alleles:
        if normal:
            exp_normals.add(alt)
            normal_refs.add(ref)
            if ref == alt:
                has_ref_eq_alt_normal = True
        else:
            var_alleles.add(alt)
    if candidate in var_alleles:
        return True
    if var_alleles:
        return bool(exp_normals) and exp_normals != {candidate}
    if not exp_normals:
        return False
    # Normal-only locus: preserve only an unambiguous ref != alt normal record
    # whose single ref equals candidate and single alt differs from candidate.
    if has_ref_eq_alt_normal or candidate in exp_normals:
        return True
    return len(exp_normals) != 1 or normal_refs != {candidate}
