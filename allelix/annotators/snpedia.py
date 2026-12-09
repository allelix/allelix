# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""SNPedia annotator. Structured SQL lookups against pre-parsed genotype data.

Reads from the ``snpedia_genotypes`` table in the SNPedia SQLite archive.
The pre-built cache is downloaded from HuggingFace during ``db update``.
It can also be built locally via ``scripts/scrape_snpedia.py`` followed
by ``scripts/parse_snpedia.py``.

SNPedia content is CC-BY-NC-SA 3.0 US. Attribution is required in all
reports.
"""

from __future__ import annotations

import contextlib
import sqlite3
from typing import TYPE_CHECKING, ClassVar

from allelix.annotators.base import (
    Annotator,
    LicenseDescriptor,
    carried_alt,
    forward_alleles_at_call,
    is_clinvar_homref,
    variant_locus,
)
from allelix.databases.cache_state import (
    READY,
    CacheState,
    CacheStatus,
    cache_state,
    connect_readonly,
)
from allelix.databases.loader_utils import publish_cache
from allelix.databases.manager import (
    download,
    verify_file_hash,
)
from allelix.databases.snpedia_loader import (
    SNPEDIA_CACHE_URL,
    SNPEDIA_EXPECTED_SHA256,
    install_prebuilt_cache,
)
from allelix.databases.staging import owned_directory
from allelix.models import Annotation, diploid_label
from allelix.utils.allele import (
    STRAND_ABSTAIN_REASONS,
    STRAND_COMPLEMENT,
    STRAND_DIRECT,
    STRAND_NO_FIT,
    STRAND_NOT_IN_IDENTITY,
    complement,
    forward_strand_reading,
    is_single_base,
    stated_orientation_fits,
)

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Iterator
    from pathlib import Path

    from allelix.annotators.base import ForwardSiteProvider, NormalAlleleProvider
    from allelix.annotators.rsid_identity import ForwardSite
    from allelix.models import Variant


_BATCH_CHUNK = 500  # SQLite default SQLITE_MAX_VARIABLE_NUMBER is 999

SNPEDIA_DB_FILENAME = "snpedia.sqlite"
SNPEDIA_RECORD_NAME = "snpedia"

_REPUTE_CATEGORY: dict[str, str] = {
    "good": "trait",
    "bad": "clinical",
    "not set": "trait",
    "": "trait",
}

_SUMMARY_SUPPRESS_SUBSTRINGS: tuple[str, ...] = (
    "mis-oriented",
    "mis-orientation",
    "wrong strand",
    "orientation uncertain",
)

_PALINDROMIC_SITE_ALLELES: frozenset[frozenset[str]] = frozenset(
    {frozenset({"A", "T"}), frozenset({"C", "G"})}
)


def _site_is_palindromic(rows: list[tuple]) -> bool:
    """Return whether all genotype rows identify an A/T or C/G SNP."""
    alleles = {
        allele
        for row in rows
        for allele in row[:2]
        if len(allele) == 1 and allele in {"A", "C", "G", "T"}
    }
    return frozenset(alleles) in _PALINDROMIC_SITE_ALLELES


def _forward_genotype(
    allele1: str,
    allele2: str,
    orientation: str | None,
) -> tuple[str, str]:
    """Return a SNPedia genotype normalized to the reference-forward strand."""
    if orientation == "minus":
        allele1, allele2 = complement(allele1), complement(allele2)
    return (allele1, allele2) if allele1 <= allele2 else (allele2, allele1)


def _known_orientation(orientation: str | None) -> str | None:
    """``plus`` or ``minus`` when the page states it, else None."""
    normalized = (orientation or "").strip().lower()
    return normalized if normalized in {"plus", "minus"} else None


def _orientation_without_identity(
    orientation: str | None, site_is_palindromic: bool
) -> str | None:
    """A row's orientation from the page alone: unknown reads as plus unless palindromic."""
    known = _known_orientation(orientation)
    if known is not None:
        return known
    return None if site_is_palindromic else "plus"


class SNPediaAnnotator(Annotator):
    """Annotates variants with SNPedia genotype data via structured SQL lookups."""

    name: ClassVar[str] = "snpedia"
    display_name: ClassVar[str] = "SNPedia"
    attribution: ClassVar[str] = "SNPedia"
    requires_download: ClassVar[bool] = True
    server_driven_freshness: ClassVar[bool] = False
    license: ClassVar[LicenseDescriptor] = LicenseDescriptor(
        spdx="CC-BY-NC-SA-3.0-US",
        license_url="https://creativecommons.org/licenses/by-nc-sa/3.0/us/",
        attribution_text=(
            "SNPedia annotations sourced from SNPedia, used under CC BY-NC-SA 3.0 US."
        ),
        source_url="https://www.snpedia.com",
        commercial_ok=False,
    )

    def __init__(
        self,
        data_dir: Path,
        clinvar_ref_provider: Callable[[str, str, tuple[str, int]], str | None] | None = None,
        normal_allele_provider: NormalAlleleProvider | None = None,
        forward_site_provider: ForwardSiteProvider | None = None,
        reference_prefetch: Callable[[list[Variant]], None] | None = None,
    ) -> None:
        """Initialize with path to the data directory.

        ``clinvar_ref_provider`` is a ``(rsid, build, locus) -> ref_base | None``
        callable used by the ADR-0023 hom-ref check. In production it is
        wired to ``ClinVarAnnotator.reference_at``, which answers only where
        ClinVar places the rsID at the call's locus. ``None`` disables the
        check (tests, standalone use).

        ``normal_allele_provider`` gives the normal allele where the build's
        reference carries a ClinVar variant allele, for deriving ``alt``
        (``base.carried_alt``); wired to ``ClinVarAnnotator.normal_allele_for``.

        ``forward_site_provider`` gives each rsID's forward alleles on a
        build (``RsidIdentityAnnotator.forward_sites``), the strand check
        for genotype rows. ``None`` keeps the page's orientation
        alone (tests, standalone use).

        ``reference_prefetch`` is given each batch before the reference
        providers are asked about it, so they can answer from one bulk
        lookup (``ReferenceCarriedFallback.prefetch``). ``None`` asks them
        per call.
        """
        super().__init__(data_dir)
        self._db_path = data_dir / SNPEDIA_DB_FILENAME
        self._conn: sqlite3.Connection | None = None
        self._known_rsids: frozenset[str] | None = None
        self._clinvar_ref_provider = clinvar_ref_provider
        self._normal_allele_provider = normal_allele_provider
        self._forward_site_provider = forward_site_provider
        self._reference_prefetch = reference_prefetch
        self._strand_abstained = dict.fromkeys(STRAND_ABSTAIN_REASONS, 0)
        # whether a D/I call at a vendor i ID reads that probe's page.
        self._vendor_probe_pages = False

    def read_vendor_probe_pages(self, enabled: bool) -> None:
        """Let a D/I call at an ``i`` ID read its page, for a 23andMe file only.

        A 23andMe ``i`` ID names 23andMe's own probe, and SNPedia's page for it
        is written for that probe, so the page says which indel the call names.
        The pipeline turns this on only when the 23andMe parser read the file;
        everywhere else a D/I call reaches no source (ADR-0070).
        """
        self._vendor_probe_pages = enabled

    def _connection(self) -> sqlite3.Connection:
        if self._conn is None:
            self._conn = connect_readonly(self._db_path)
        return self._conn

    def _known_source_rsids(self) -> frozenset[str]:
        """All distinct lowercased rsIDs present in ``snpedia_genotypes``."""
        if self._known_rsids is None:
            conn = self._connection()
            self._known_rsids = frozenset(
                rsid
                for (rsid,) in conn.execute("SELECT DISTINCT rsid FROM snpedia_genotypes")
                if rsid
            )
        return self._known_rsids

    def setup(self) -> None:
        """Download the pre-built SNPedia cache from HuggingFace.

        The HuggingFace asset contains raw wiki markup (third-party,
        CC-BY-NC-SA). It is installed and parsed into structured genotype
        rows in this setup's own staging directory, and moved onto the cache
        only once parsed (2.6.1): an interrupted, failed or concurrent
        refresh keeps the cache you had. A parse that leaves no usable cache
        raises, so it is never reported as installed.
        """
        # This setup's own download directory: another setup of the same
        # cache can neither replace nor remove the file it verifies.
        with owned_directory(self.data_dir, "snpedia") as staging:
            gz_path = staging / "snpedia.sqlite.gz"
            download(SNPEDIA_CACHE_URL, gz_path)
            verify_file_hash(gz_path, "sha256", SNPEDIA_EXPECTED_SHA256)
            staged = staging / SNPEDIA_DB_FILENAME
            install_prebuilt_cache(
                gz_path,
                staged,
                source_url=SNPEDIA_CACHE_URL,
                remote_signal=f"sha256:{SNPEDIA_EXPECTED_SHA256}",
            )
            gz_path.unlink()
            self._parse_and_publish(staged)

    def _parse_and_publish(self, staged: Path) -> None:
        """Parse the raw pages in ``staged`` and move it onto the cache once it is ready."""
        from allelix.databases.snpedia_parser import (
            detect_raw_table,
            has_structured_table,
            parse_raw_pages,
            parser_is_current,
        )

        with contextlib.closing(sqlite3.connect(staged)) as conn:
            has_rows = has_structured_table(conn)
            current = has_rows and parser_is_current(conn)
            raw_table = None if current else detect_raw_table(conn)
            if raw_table is not None:
                snp_count = conn.execute(
                    f"SELECT COUNT(*) FROM {raw_table} WHERE category='snp'"
                ).fetchone()[0]
                genotype_count = conn.execute(
                    f"SELECT COUNT(*) FROM {raw_table} WHERE category='genotype'"
                ).fetchone()[0]
        if raw_table is not None:
            reason = "parser version changed" if has_rows else "one-time"
            print(
                f"Parsing {snp_count} SNP pages + {genotype_count} genotype pages"
                f" into structured table ({reason}, ~5 min)...",
                flush=True,
            )
            parsed = parse_raw_pages(str(staged))
            print(f"Parsed {parsed} SNPedia genotype rows.", flush=True)
        status = self._status_of(staged)
        if not status.ready:
            why = status.detail or status.state.value
            raise RuntimeError(
                f"SNPedia pages did not parse into a usable cache ({why}); "
                "the cache you had is kept"
            )
        self.close()
        publish_cache(staged, self._db_path)

    def reference_call_rsids(self) -> Iterable[str]:
        """Every rsID with a row here, streamed (ADR-0064); none when the cache is not ready."""
        if not self.is_ready():
            return ()
        rows = self._connection().execute("SELECT DISTINCT rsid FROM snpedia_genotypes")
        return (rsid for (rsid,) in rows if rsid)

    def reference_block_allele_masks(self) -> Iterable[tuple[str, int]]:
        """Stream ``(rsid, ref_base_mask)`` for ref-actionable SNPedia SNV sites (ADR-0075)."""
        if not self.is_ready():
            return ()
        from allelix.annotators.base import REF_PAIR_MASK

        rows = self._connection().execute(
            "SELECT DISTINCT rsid, allele1 FROM snpedia_genotypes "
            "WHERE UPPER(allele1) = UPPER(allele2) AND LENGTH(allele1) = 1"
        )

        def _iter() -> Iterator[tuple[str, int]]:
            for rsid, a1 in rows:
                if not rsid or not a1:
                    continue
                base = a1.upper()
                if base in REF_PAIR_MASK:
                    yield (rsid, REF_PAIR_MASK[base])

        return _iter()

    def is_ready(self) -> bool:
        """Return True when the parsed SNPedia genotype table exists and has data."""
        return self.cache_status().ready

    def cache_status(self) -> CacheStatus:
        """State of the SNPedia cache (ADR-0048).

        Raw pages not yet parsed, or parsed by an older parser, are
        ``outdated``: the update step parses them (``prepare_cache``).
        """
        return self._status_of(self._db_path)

    def _status_of(self, path: Path) -> CacheStatus:
        """The state of the SNPedia cache at ``path``: the live cache or a staged one."""
        status = cache_state(path, None)
        if not status.ready:
            return status
        from allelix.databases.snpedia_parser import (
            detect_raw_table,
            has_structured_table,
            parser_is_current,
        )

        try:
            with contextlib.closing(connect_readonly(path)) as conn:
                if has_structured_table(conn):
                    if parser_is_current(conn):
                        return READY
                    return CacheStatus(CacheState.OUTDATED, path, "parser version changed")
                if detect_raw_table(conn) is not None:
                    return CacheStatus(CacheState.OUTDATED, path, "pages not parsed yet")
        except sqlite3.DatabaseError as exc:
            return CacheStatus(CacheState.CORRUPT, path, str(exc))
        return CacheStatus(
            CacheState.CORRUPT, path, "no rows in snpedia_genotypes and no raw pages"
        )

    def prepare_cache(self) -> bool:
        """Parse the raw pages into structured rows (one-time, ~2 minutes).

        Also runs when the parser version changed. The work is done on a copy
        in this operation's own staging directory and moved onto the cache once
        ready; if it fails, the cache is left as it was, and the reason is
        printed.
        """
        if self.cache_status().state is not CacheState.OUTDATED:
            return False
        try:
            with owned_directory(self.data_dir, "snpedia") as staging:
                staged = staging / SNPEDIA_DB_FILENAME
                with (
                    contextlib.closing(connect_readonly(self._db_path)) as source,
                    contextlib.closing(sqlite3.connect(staged)) as copy,
                ):
                    source.backup(copy)
                self._parse_and_publish(staged)
        except (sqlite3.DatabaseError, RuntimeError, OSError) as exc:
            print(f"SNPedia: could not parse the pages ({exc}); the cache you had is kept.")
            return False
        return True

    def version(self) -> str | None:
        """Return a version string from the database_versions table."""
        if not self._db_path.exists():
            return None
        try:
            with contextlib.closing(connect_readonly(self._db_path)) as conn:
                row = conn.execute(
                    "SELECT version FROM database_versions WHERE name = ?",
                    (SNPEDIA_RECORD_NAME,),
                ).fetchone()
                if row and row[0]:
                    return row[0]
                return None
        except (sqlite3.OperationalError, sqlite3.DatabaseError):
            return None

    def record_count(self) -> int | None:
        """Return the number of genotype rows in the structured table."""
        if not self._db_path.exists():
            return None
        try:
            with contextlib.closing(connect_readonly(self._db_path)) as conn:
                count = conn.execute("SELECT COUNT(*) FROM snpedia_genotypes").fetchone()[0]
                return count
        except (sqlite3.OperationalError, sqlite3.DatabaseError):
            return None

    def close(self) -> None:
        """Close the SQLite connection."""
        if self._conn is not None:
            self._conn.close()
            self._conn = None
        self._known_rsids = None

    def fetch_remote_signal(self) -> str | None:
        """Code-driven source — no runtime freshness probe (ADR-0030)."""
        return None

    def cached_remote_signal(self) -> str | None:
        """Code-driven source — no cached signal to compare (ADR-0030)."""
        return None

    def run_counts(self) -> dict[str, int]:
        """SNPedia sites not assessed for strand, by reason."""
        return dict(self._strand_abstained)

    def _row_orientations(
        self,
        variant: Variant,
        snp_id: str,
        rows: list[tuple],
        sites: dict[str, ForwardSite] | None,
    ) -> list[str | None]:
        """Each row's orientation for matching (``plus``/``minus``), or None to skip it.

        Rows of single bases at an rsID are read against the identity
        table's forward alleles, each page on its own (ADR-0066): a stated
        orientation must put the genotype among them; an unknown one is
        read as written when only that fits, complemented when only its
        complement fits, and abstains when both fit (``palindromic`` or
        ``both_fit``) or neither does. Another page at the rsID never
        decides a page's reading. rsIDs the table does not place at the
        call abstain too; abstentions are counted once per site and reason.
        Other rows (indels, i-IDs), and every row when no identity table is
        wired, keep the page's orientation with the palindrome guard.
        """
        site_is_palindromic = _site_is_palindromic(rows)
        out = [_orientation_without_identity(row[6], site_is_palindromic) for row in rows]
        if sites is None or not snp_id.startswith("rs"):
            return out
        snv = [is_single_base(row[0]) and is_single_base(row[1]) for row in rows]
        if not any(snv):
            return out
        forward = forward_alleles_at_call(variant, sites)
        reasons: set[str] = set()
        for i, (row, is_snv) in enumerate(zip(rows, snv, strict=True)):
            if not is_snv:
                continue
            out[i] = None
            if forward is None:
                reasons.add(STRAND_NOT_IN_IDENTITY)
                continue
            known = _known_orientation(row[6])
            if known is not None:
                # A stated orientation is independently known (ADR-0066).
                if stated_orientation_fits(_forward_genotype(row[0], row[1], known), forward):
                    out[i] = known
                else:
                    reasons.add(STRAND_NO_FIT)
            else:
                # An unknown orientation: this page's own reading (ADR-0066).
                reading = forward_strand_reading(row[:2], forward)
                if reading == STRAND_DIRECT:
                    out[i] = "plus"
                elif reading == STRAND_COMPLEMENT:
                    out[i] = "minus"
                else:
                    reasons.add(reading)
        for reason in reasons:
            self._strand_abstained[reason] += 1
        return out

    def annotate(self, variant: Variant) -> list[Annotation]:
        """Return SNPedia annotations matching the user's genotype."""
        candidate = self._candidate(variant)
        if candidate is None:
            return []
        snp_id, snp_url_path, sorted_alleles = candidate
        rows = (
            self._connection()
            .execute(
                "SELECT allele1, allele2, magnitude, repute, summary, gene, orientation "
                "FROM snpedia_genotypes "
                "WHERE rsid = ?",
                (snp_id,),
            )
            .fetchall()
        )
        if not rows:
            return []
        sites = self._forward_sites({snp_id}, variant.build)
        return list(
            self._annotations_for(variant, snp_id, snp_url_path, sorted_alleles, rows, sites)
        )

    def _candidate(self, variant: Variant) -> tuple[str, str, tuple[str, str]] | None:
        """``(snp_id, page path, sorted alleles)`` for a call SNPedia can match, else None."""
        snp_id = variant.rsid.lower()
        if variant.is_no_call or (
            variant.is_di_call and not (self._vendor_probe_pages and snp_id.startswith("i"))
        ):
            # A D/I call is not interpreted (ADR-0070), except at a 23andMe
            # file's own i-probe page.
            return None
        if snp_id.startswith("rs"):
            snp_num = snp_id[2:]
            snp_url_path = f"Rs{snp_num}"
        elif snp_id.startswith("i"):
            snp_num = snp_id[1:]
            snp_url_path = f"I{snp_num}"
        else:
            return None
        if not snp_num or not snp_num.isdigit():
            return None
        if snp_id.startswith("rs") and is_clinvar_homref(variant, self._clinvar_ref_provider):
            return None
        a1, a2 = variant.allele1.upper(), variant.allele2.upper()
        sorted_alleles = (a1, a2) if a1 <= a2 else (a2, a1)
        return snp_id, snp_url_path, sorted_alleles

    def _forward_sites(self, rsids: set[str], build: str) -> dict[str, ForwardSite] | None:
        if self._forward_site_provider is None:
            return None
        return self._forward_site_provider({r for r in rsids if r.startswith("rs")}, build)

    def batch_annotate(self, variants: Iterable[Variant]) -> Iterator[Annotation]:
        """Bulk-annotate via chunked ``WHERE rsid IN (...)`` queries.

        Pre-filters (no-call, non-rs/i prefix, ClinVar-homref for rs
        variants) are applied per-variant before the SQL batch. The
        ``(rsid, allele1, allele2)`` three-key match from ``annotate``
        is preserved by fetching all rows for the rsid and filtering
        the allele tuple per variant — SNPedia typically has <5 rows
        per rsid, so the over-fetch is negligible vs. the saved
        per-variant round-trips.
        """
        variants = list(variants)
        if not variants:
            return
        known_rsids = self._known_source_rsids()
        relevant = [v for v in variants if not v.is_no_call and v.rsid.lower() in known_rsids]
        if not relevant:
            return
        ref_owner = getattr(self._reference_prefetch, "__self__", None)
        batch_scope = getattr(ref_owner, "batch_scope", None)
        scope_ctx = batch_scope() if callable(batch_scope) else contextlib.nullcontext()
        out: list[Annotation] = []
        with scope_ctx:
            if self._reference_prefetch is not None:
                self._reference_prefetch(relevant)
            candidates: list[tuple[Variant, str, str, tuple[str, str]]] = []
            for variant in relevant:
                candidate = self._candidate(variant)
                if candidate is not None:
                    candidates.append((variant, *candidate))

            if not candidates:
                return
            rsids = list({snp_id for _, snp_id, _, _ in candidates})

            conn = self._connection()
            rows_by_rsid: dict[str, list[tuple]] = {}
            for start in range(0, len(rsids), _BATCH_CHUNK):
                chunk = rsids[start : start + _BATCH_CHUNK]
                placeholders = ",".join("?" * len(chunk))
                cursor = conn.execute(
                    f"SELECT rsid, allele1, allele2, magnitude, repute, summary, gene, "
                    f"orientation "
                    f"FROM snpedia_genotypes WHERE rsid IN ({placeholders})",
                    chunk,
                )
                for row in cursor:
                    rows_by_rsid.setdefault(row[0], []).append(row[1:])

            sites_by_build: dict[str, dict[str, ForwardSite] | None] = {}
            for build in {variant.build for variant, *_ in candidates}:
                wanted = {
                    snp_id
                    for variant, snp_id, _, _ in candidates
                    if variant.build == build and snp_id in rows_by_rsid
                }
                sites_by_build[build] = self._forward_sites(wanted, build)

            for variant, snp_id, snp_url_path, sorted_alleles in candidates:
                rows = rows_by_rsid.get(snp_id)
                if not rows:
                    continue
                out.extend(
                    self._annotations_for(
                        variant,
                        snp_id,
                        snp_url_path,
                        sorted_alleles,
                        rows,
                        sites_by_build[variant.build],
                    )
                )
        yield from out

    def _annotations_for(
        self,
        variant: Variant,
        snp_id: str,
        snp_url_path: str,
        sorted_alleles: tuple[str, str],
        rows: list[tuple],
        sites: dict[str, ForwardSite] | None,
    ) -> Iterator[Annotation]:
        """The annotations of one call from its rsID's genotype rows."""
        orientations = self._row_orientations(variant, snp_id, rows, sites)
        for row, orientation in zip(rows, orientations, strict=True):
            if orientation is None:
                continue
            allele1, allele2, magnitude, repute, summary, gene, _ = row
            forward_genotype = _forward_genotype(allele1, allele2, orientation)
            if forward_genotype != sorted_alleles:
                continue
            if not summary:
                continue
            summary_lower = summary.lower()
            if any(p in summary_lower for p in _SUMMARY_SUPPRESS_SUBSTRINGS):
                continue
            if magnitude is None:
                magnitude = 0.0
            repute_lower = (repute or "").strip().lower()
            category = _REPUTE_CATEGORY.get(repute_lower, "trait")
            description = f"SNPedia: {summary}"
            forward_allele1, forward_allele2 = forward_genotype
            alt, reference_carries_alt = carried_alt(
                variant, forward_allele1, forward_allele2, self._normal_allele_provider
            )
            # The matched genotype is the call's own, labelled as every source
            # labels it (``diploid_label``): a slash keeps the boundary of a
            # sequence allele, so ``GAC/GAC`` stays homozygous.
            genotype_match = diploid_label(variant)
            yield Annotation(
                source=self.name,
                rsid=variant.rsid,
                significance=f"snpedia_{repute_lower}" if repute_lower else "snpedia_genotype",
                category=category,
                magnitude=magnitude,
                description=description,
                attribution=self.attribution,
                genotype_match=genotype_match,
                references=[f"https://www.snpedia.com/index.php/{snp_url_path}"],
                gene=gene or "",
                alt=alt,
                locus_ref=variant.ref,
                reference_carries_alt=reference_carries_alt,
                carried_alleles=(forward_allele1, forward_allele2),
                locus=variant_locus(variant),
            )
