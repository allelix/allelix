# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""GWAS Catalog annotator. Source-attributed trait associations."""

from __future__ import annotations

import contextlib
import logging
import math
import os
import re
import shutil
import sqlite3
import zipfile
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING, ClassVar, NamedTuple

from allelix.annotators.base import (
    Annotator,
    LicenseDescriptor,
    forward_alleles_at_call,
    variant_locus,
)
from allelix.annotators.rare_alleles import prune_rare_alleles
from allelix.databases.cache_state import CacheState, CacheStatus, cache_state, connect_readonly
from allelix.databases.gwas_loader import (
    _CATEGORIZER_VERSION,
    _REQUIRED_GWAS_COLUMNS,
    GWAS_CATALOG_URL,
    GWAS_DB_FILENAME,
    GWAS_MIN_ROWS,
    _ci_identifies_odds_ratio,
    _raises_odds,
    gwas_source_hash,
    load_gwas_tsv,
    retained_source_stamp,
    source_skip_counts,
)
from allelix.databases.loader_utils import check_zip_expansion
from allelix.databases.manager import (
    _ensure_local_version_tag_column,
    download,
    get_database_info,
    head_request_headers,
    http_signal,
    parse_baked_version,
)
from allelix.databases.staging import owned_directory
from allelix.models import NO_CALL_MARKER, Annotation, diploid_label
from allelix.utils.allele import (
    STRAND_ABSTAIN_REASONS,
    STRAND_COMPLEMENT,
    STRAND_DIRECT,
    STRAND_FORWARD_CONFLICT,
    STRAND_NOT_IN_IDENTITY,
    base_at_ref_offset,
    complement,
    forward_strand_reading,
    is_single_base,
    trim_allele_pair,
)

_EXCLUDED_TRAIT_CATEGORIES = frozenset(
    {
        "body_measurement",
        "lipid_measurement",
        "hematological_measurement",
        "other_measurement",
        "behavioral",
    }
)

_MUST_INCLUDE_RSIDS = frozenset(
    {
        "rs10737680",  # CFH — age-related macular degeneration
        "rs11209026",  # IL23R — inflammatory bowel disease
        "rs9271366",  # HLA-DRB1 — multiple sclerosis
    }
)

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator

    from allelix.annotators.base import ForwardSiteProvider, RareAlleleProvider
    from allelix.annotators.rsid_identity import ForwardSite
    from allelix.models import Variant

logger = logging.getLogger(__name__)

# The GWAS Catalog table a refresh loaded, kept in the data directory.
GWAS_TSV_FILENAME = "gwas_catalog_associations.tsv"

_BATCH_CHUNK = 500  # SQLite default SQLITE_MAX_VARIABLE_NUMBER is 999

# ADR-0035: PheCode often arrives embedded in the upstream DISEASE/TRAIT
# field (e.g. ``"Type 2 diabetes (PheCode 250.2)"``). The annotator extracts it
# at the boundary so downstream code reads ``Annotation.phecode`` as a
# structured field instead of regex-parsing prose. The trimmed trait flows into
# ``Annotation.trait``; ``description`` is rebuilt below from the structured
# parts so display surfaces still show the PheCode label.
_PHECODE_SUFFIX_RE = re.compile(r"\s*\(PheCode\s+([\d.]+)\)\s*$")


def _split_trait_and_phecode(raw_trait: str) -> tuple[str, str]:
    """Split an upstream trait into (clean_trait, phecode).

    PheCode (when present) is returned as a bare numeric string like
    ``"250.2"``. Returns ``""`` for phecode when no PheCode suffix is found.
    The clean trait is stripped of trailing whitespace.
    """
    m = _PHECODE_SUFFIX_RE.search(raw_trait)
    if m is None:
        return raw_trait.strip(), ""
    return raw_trait[: m.start()].rstrip(), m.group(1)


_MLOG_5E_100 = -math.log10(5e-100)
_MLOG_5E_20 = -math.log10(5e-20)
_MLOG_5E_8 = -math.log10(5e-8)
_MLOG_5E_6 = -math.log10(5e-6)
_MLOG_5E_4 = -math.log10(5e-4)


def _effective_mlog(p_value: float | None, pvalue_mlog: float | None) -> float | None:
    """Return ``-log10(p)`` from ``pvalue_mlog`` when present, else from ``p_value``."""
    if pvalue_mlog is not None and math.isfinite(pvalue_mlog) and pvalue_mlog >= 0.0:
        return pvalue_mlog
    if p_value is not None and math.isfinite(p_value) and p_value > 0.0:
        return max(0.0, -math.log10(p_value))
    return None


def format_gwas_pvalue(p_value: float | None, pvalue_mlog: float | None = None) -> str:
    """Format a GWAS p-value without IEEE-754 underflow to ``0.0e+00``."""
    if p_value is not None and math.isfinite(p_value) and p_value > 0.0:
        return f"{p_value:.1e}"
    if pvalue_mlog is not None and math.isfinite(pvalue_mlog) and pvalue_mlog >= 0.0:
        if pvalue_mlog == 0.0:
            return "1.0e+00"
        exp = math.ceil(pvalue_mlog)
        mantissa = 10.0 ** (exp - pvalue_mlog)
        if round(mantissa, 1) >= 10.0:
            mantissa = 1.0
            exp -= 1
        return f"{mantissa:.1f}e-{exp}"
    return "N/A"


def _magnitude(
    p_value: float | None,
    or_beta: float | None,
    ci_text: str | None = None,
    *,
    pvalue_mlog: float | None = None,
) -> float:
    """Derive magnitude from p-value (or ``-log10(p)``) and a confirmed odds ratio.

    Boundary comparisons are inclusive (``<=`` on p-value, ``>=`` on
    ``-log10(p)``) so the canonical genome-wide-significance threshold
    ``p = 5e-8`` lands inside the significant bucket rather than the suggestive
    bucket below it. Extreme p-values (``< 1e-308``) have ``p_value=None`` and
    score from ``pvalue_mlog`` without underflowing to ``0.0``.

    ``or_beta`` is not interpreted as an odds ratio unless
    ``ci_text`` positively identifies the Catalog's ratio-interval shape.
    Beta coefficients are unit-dependent and receive no modifier.
    """
    if p_value is not None:
        if p_value <= 5e-100:
            base = 8.0
        elif p_value <= 5e-20:
            base = 7.0
        elif p_value <= 5e-8:
            base = 6.0
        elif p_value <= 5e-6:
            base = 4.0
        elif p_value <= 5e-4:
            base = 3.0
        else:
            base = 2.0
    elif pvalue_mlog is not None and math.isfinite(pvalue_mlog) and pvalue_mlog >= 0.0:
        if pvalue_mlog >= _MLOG_5E_100:
            base = 8.0
        elif pvalue_mlog >= _MLOG_5E_20:
            base = 7.0
        elif pvalue_mlog >= _MLOG_5E_8:
            base = 6.0
        elif pvalue_mlog >= _MLOG_5E_6:
            base = 4.0
        elif pvalue_mlog >= _MLOG_5E_4:
            base = 3.0
        else:
            base = 2.0
    else:
        base = 2.0

    if _ci_identifies_odds_ratio(ci_text) and or_beta is not None and or_beta > 0:
        if or_beta >= 3.0 or or_beta <= 0.33:
            base = min(base + 1.0, 9.0)
        elif or_beta >= 2.0 or or_beta <= 0.5:
            base = min(base + 0.5, 9.0)

    return base


_UNKNOWN_RISK_ALLELE_MAG_CAP = 3.0


EFFECT_INCREASES = "increases"
EFFECT_DECREASES = "decreases"
EFFECT_UNKNOWN = "unknown"
EFFECT_ODDS_RATIO = "odds_ratio"
EFFECT_BETA = "beta"


def _effect_direction(
    risk_allele: str | None, or_beta: float | None, ci_text: str | None
) -> tuple[str, str]:
    """``(direction, measure)`` of the study's effect allele.

    An odds ratio (the CI shape ``_magnitude`` trusts) above 1 increases,
    below 1 decreases. The Catalog writes a beta without its sign and puts
    the direction in the CI text ("unit increase", "unit decrease"); a
    negative beta without that text decreases. No risk allele, an odds
    ratio of exactly 1, or nothing that names the measure: unknown.
    """
    if risk_allele is None or or_beta is None:
        return EFFECT_UNKNOWN, ""
    if _ci_identifies_odds_ratio(ci_text):
        if or_beta > 1:
            return EFFECT_INCREASES, EFFECT_ODDS_RATIO
        if 0 < or_beta < 1:
            return EFFECT_DECREASES, EFFECT_ODDS_RATIO
        return EFFECT_UNKNOWN, ""
    text = (ci_text or "").lower()
    if "decrease" in text:
        signed = -abs(or_beta)
    elif "increase" in text or or_beta < 0:
        signed = or_beta
    else:
        return EFFECT_UNKNOWN, ""
    if signed > 0:
        return EFFECT_INCREASES, EFFECT_BETA
    if signed < 0:
        return EFFECT_DECREASES, EFFECT_BETA
    return EFFECT_UNKNOWN, ""


class GWASCatalogAnnotator(Annotator):
    """Annotates variants with GWAS Catalog trait associations."""

    name: ClassVar[str] = "gwas"
    display_name: ClassVar[str] = "GWAS Catalog"
    attribution: ClassVar[str] = "GWAS Catalog"
    requires_download: ClassVar[bool] = True
    license: ClassVar[LicenseDescriptor] = LicenseDescriptor(
        spdx="custom-embl-ebi",
        license_url="https://www.ebi.ac.uk/gwas/docs/about",
        attribution_text=(
            "GWAS Catalog data sourced from NHGRI-EBI GWAS Catalog,"
            " available under EMBL-EBI Terms of Use."
        ),
        source_url="https://www.ebi.ac.uk/gwas/",
        commercial_ok=True,
    )

    def __init__(
        self,
        data_dir: Path,
        *,
        filter_traits: bool = True,
        forward_site_provider: ForwardSiteProvider | None = None,
        rare_allele_provider: RareAlleleProvider | None = None,
    ) -> None:
        """Initialize with path to the data directory.

        ``forward_site_provider`` gives each rsID's forward alleles on a
        build (``RsidIdentityAnnotator.forward_sites``) for reading risk
        alleles on the forward strand. ``None`` compares them as
        written (tests, standalone use).
        """
        super().__init__(data_dir)
        self._db_path = data_dir / GWAS_DB_FILENAME
        self._conn: sqlite3.Connection | None = None
        self._filter_traits = filter_traits
        self._forward_site_provider = forward_site_provider
        self._rare_allele_provider = rare_allele_provider
        self._strand_abstained = dict.fromkeys(
            (*STRAND_ABSTAIN_REASONS, STRAND_FORWARD_CONFLICT), 0
        )

    def _connection(self) -> sqlite3.Connection:
        if self._conn is None:
            self._conn = connect_readonly(self._db_path)
        return self._conn

    def setup(self, *, force: bool = False) -> None:
        """Download GWAS Catalog associations ZIP, extract TSV, and ingest.

        ``force`` (``db update --force``) refreshes when the freshness signal
        is unavailable. The source publishes no checksum, so the download's
        checks (TLS, Content-Length, row floor) are the same either way; no
        signal is stored, so the next ordinary update refreshes again.
        """
        url = GWAS_CATALOG_URL
        signal = self.fetch_remote_signal()
        if signal is None and not force:
            msg = (
                "cannot verify remote freshness signal. "
                "Refresh aborted to avoid persisting an incomplete cache stamp. "
                "Retry, or pass --force if you accept that next `db update` "
                "will re-download to re-establish the signal."
            )
            raise RuntimeError(msg)
        # This refresh's own download directory: the archive and the table
        # extracted from it are the bytes this refresh fetched, until its
        # load finishes; another refresh can neither replace nor remove them.
        with owned_directory(self.data_dir, "gwas") as staging:
            zip_path = staging / "gwas_catalog_associations.zip"
            tsv_path = staging / GWAS_TSV_FILENAME
            # No content-hash verification: EBI publishes no checksum for this
            # file and the content is mutable, so there is nothing to pin or
            # fetch. TLS + Content-Length truncation guard only. See ADR-0029.
            download(url, zip_path)
            with zipfile.ZipFile(zip_path) as zf:
                tsv_names = [n for n in zf.namelist() if n.endswith(".tsv")]
                if not tsv_names:
                    msg = f"No .tsv file found in {zip_path.name}"
                    raise RuntimeError(msg)
                # The one table it unpacks, within the unpack limit, before
                # it is read.
                check_zip_expansion(zf, [zf.getinfo(tsv_names[0])], zip_path.name)
                extracted = Path(zf.extract(tsv_names[0], staging / "extracted"))
                extracted.rename(tsv_path)
            load_gwas_tsv(
                tsv_path,
                self._db_path,
                source_url=url,
                remote_signal=signal,
                min_rows=GWAS_MIN_ROWS,
                content_hash=gwas_source_hash(tsv_path),
            )
            # The table this load read is kept for a re-ingest when the
            # categorizer changes (``prepare_cache``). The cache records its
            # hash, so a table another refresh published here is never read
            # as this cache's source. The table is published after the
            # cache, never before: ``prepare_cache`` relies on that order.
            os.replace(tsv_path, self.data_dir / GWAS_TSV_FILENAME)

    def reference_call_rsids(self) -> Iterable[str]:
        """Every rsID with a row here, streamed (ADR-0064); none when the cache is not ready."""
        if not self.is_ready():
            return ()
        rows = self._connection().execute("SELECT DISTINCT rsid FROM gwas_associations")
        return (rsid for (rsid,) in rows if rsid)

    def is_ready(self) -> bool:
        """Return True when the local GWAS cache exists and has current schema."""
        return self.cache_status().ready

    def cache_status(self) -> CacheStatus:
        """State of the GWAS cache: the categorizer tag and the columns (ADR-0048)."""
        return cache_state(
            self._db_path,
            "gwas",
            tag=f"cv:{_CATEGORIZER_VERSION}",
            tables=("gwas_associations",),
            columns={"gwas_associations": _REQUIRED_GWAS_COLUMNS},
        )

    def prepare_cache(self) -> bool:
        """Bring an outdated cache up to date without the network (ADR-0048).

        1. No tag (legacy cache or ``|cv:`` still in ``remote_signal``):
           one-shot migration via ``_stamp_existing_gwas_cache``.
        2. Stale tag (categorizer bumped): re-ingest from the cached TSV
           if it is still on disk and is the table this cache was built
           from (its ``content_hash``). The rebuilt cache keeps the signal
           and hash read with it, so its rows and stamp describe one
           source. A table from another refresh is not read; ``db update``
           then downloads again. The stamp is read after the table is
           copied, so a cache built before 2.6.0, which records no hash,
           re-ingests its own table with its own signal.
        """
        if self.cache_status().state is not CacheState.OUTDATED:
            return False
        info = get_database_info(self._db_path, "gwas")
        if (
            info is not None
            and not info.get("local_version_tag")
            and _stamp_existing_gwas_cache(self._db_path)
            and self.cache_status().ready
        ):
            return True
        tsv_path = self.data_dir / GWAS_TSV_FILENAME
        if not tsv_path.exists():
            return False
        try:
            with owned_directory(self.data_dir, "gwas") as staging:
                # This re-ingest's own copy of the table: a refresh that
                # publishes another one meanwhile changes neither what is
                # checked nor what is loaded.
                source = staging / GWAS_TSV_FILENAME
                try:
                    os.link(tsv_path, source)
                except OSError:
                    shutil.copyfile(tsv_path, source)
                # Read after the copy is taken. A refresh publishes its cache
                # before its table, so a cache that still records no hash
                # here was not replaced by one before the copy: the copy is
                # that cache's own table, also on the compatibility path.
                signal, built_from = retained_source_stamp(self._db_path)
                source_hash = gwas_source_hash(source)
                if built_from is not None and source_hash != built_from:
                    print(
                        "GWAS categorizer changed, but the cached TSV is not the table "
                        "this cache was built from; `allelix db update` rebuilds it.",
                        flush=True,
                    )
                    return False
                print(
                    "GWAS categorizer changed — re-ingesting from cached TSV...",
                    flush=True,
                )
                load_gwas_tsv(
                    source,
                    self._db_path,
                    source_url=GWAS_CATALOG_URL,
                    remote_signal=signal,
                    min_rows=GWAS_MIN_ROWS,
                    content_hash=source_hash,
                )
        except Exception:
            logger.warning("Auto-reingest from cached TSV failed", exc_info=True)
            return False
        return True

    def version(self) -> str | None:
        """Return the cached database version string, or None."""
        info = get_database_info(self._db_path, "gwas")
        return info["version"] if info else None

    def record_count(self) -> int | None:
        """Return the number of cached GWAS association records, or None."""
        info = get_database_info(self._db_path, "gwas")
        return info["record_count"] if info else None

    def source_skip_counts(self) -> dict[str, int] | None:
        """The cached release's source rows skipped by risk-allele owner, by reason.

        ``other_snp`` and ``unattributed``; None without a cache, or
        for a cache built before 2.7.0. Read-only.
        """
        if not self._db_path.exists():
            return None
        try:
            with contextlib.closing(connect_readonly(self._db_path)) as conn:
                return source_skip_counts(conn)
        except sqlite3.Error:
            return None

    def close(self) -> None:
        """Close the SQLite connection if open."""
        if self._conn is not None:
            self._conn.close()
            self._conn = None

    def fetch_remote_signal(self) -> str | None:
        """Probe the GWAS Catalog URL for its ETag and Last-Modified (ADR-0012)."""
        headers = head_request_headers(GWAS_CATALOG_URL)
        if headers is None:
            return None
        return http_signal(headers)

    def cached_remote_signal(self) -> str | None:
        """Return the remote signal stored during the last successful ingest."""
        info = get_database_info(self._db_path, "gwas")
        if not info or not info["remote_signal"]:
            return None
        return info["remote_signal"] or None

    def run_counts(self) -> dict[str, int]:
        """Association rows not assessed for strand, by reason."""
        return dict(self._strand_abstained)

    def _forward_sites(self, rsids: set[str], build: str) -> dict[str, ForwardSite] | None:
        if self._forward_site_provider is None:
            return None
        return self._forward_site_provider(rsids, build)

    def _rare_alleles(self, rsids: set[str], build: str) -> dict[str, frozenset[str]]:
        if self._rare_allele_provider is None or not rsids:
            return {}
        return self._rare_allele_provider(rsids, build)

    def _forward_risk_allele(self, risk_allele: str, forward: frozenset[str] | None) -> str | None:
        """The risk allele on the forward strand, or None (counted) when it abstains."""
        if forward is None:
            self._strand_abstained[STRAND_NOT_IN_IDENTITY] += 1
            return None
        reading = forward_strand_reading((risk_allele,), forward)
        if reading == STRAND_DIRECT:
            return risk_allele
        if reading == STRAND_COMPLEMENT:
            return complement(risk_allele)
        self._strand_abstained[reading] += 1
        return None

    def annotate(self, variant: Variant) -> list[Annotation]:
        """Return GWAS Catalog annotations for variants the user carries.

        Carrier matching uses the risk allele when specified, read on the
        forward strand against the rsID identity table. When the
        GWAS entry doesn't specify a risk allele, the annotation fires
        on rsid match alone with a magnitude penalty. A VCF half call
        (``./1``) is assessed on its called allele (ADR-0047).
        """
        if (variant.is_no_call and not variant.is_half_call) or variant.is_di_call:
            # A D/I call is not interpreted (ADR-0070).
            return []

        sql = (
            "SELECT risk_allele, trait, p_value, pvalue_mlog, or_beta, ci_text, gene, "
            "study_accession, pubmed_id, trait_category, mapped_trait_uri "
            "FROM gwas_associations WHERE rsid = ?"
        )
        rows = self._connection().execute(sql, (variant.rsid,)).fetchall()
        if not rows:
            return []
        sites = self._forward_sites({variant.rsid}, variant.build)
        rare = self._rare_alleles({variant.rsid}, variant.build) if sites else {}
        return list(self._annotations_for(variant, rows, sites, rare))

    def batch_annotate(self, variants: Iterable[Variant]) -> Iterator[Annotation]:
        """Bulk-annotate via chunked ``WHERE rsid IN (...)`` queries.

        Replaces N per-variant queries with ceil(N/500) batched queries.
        At WGS scale (4-6M variants) this is the difference between
        annotation completing in minutes vs. hours.

        Per-variant filters (no-call rejection, strand reading, risk-allele
        carrier check, trait-category exclusion, unknown-risk-allele
        magnitude cap) are applied after the SQL — same logic as
        ``annotate``, same outputs, same order.
        """
        # A D/I call is not interpreted (ADR-0070).
        variants_list = [
            v for v in variants if (not v.is_no_call or v.is_half_call) and not v.is_di_call
        ]
        if not variants_list:
            return
        rsids = list({v.rsid for v in variants_list})

        conn = self._connection()
        rows_by_rsid: dict[str, list[tuple]] = {}
        for start in range(0, len(rsids), _BATCH_CHUNK):
            chunk = rsids[start : start + _BATCH_CHUNK]
            placeholders = ",".join("?" * len(chunk))
            cursor = conn.execute(
                f"SELECT rsid, risk_allele, trait, p_value, pvalue_mlog, or_beta, ci_text, gene, "
                f"study_accession, pubmed_id, trait_category, mapped_trait_uri "
                f"FROM gwas_associations WHERE rsid IN ({placeholders})",
                chunk,
            )
            for row in cursor:
                rows_by_rsid.setdefault(row[0], []).append(row[1:])

        sites_by_build: dict[str, dict[str, ForwardSite] | None] = {}
        rare_by_build: dict[str, dict[str, frozenset[str]]] = {}
        for build in {v.build for v in variants_list}:
            wanted = {v.rsid for v in variants_list if v.build == build and v.rsid in rows_by_rsid}
            sites = self._forward_sites(wanted, build)
            sites_by_build[build] = sites
            # Only the sites with three or more alleles can have one to set aside.
            rare_by_build[build] = self._rare_alleles(
                {rsid for rsid, (_, _, alleles) in (sites or {}).items() if len(alleles) >= 3},
                build,
            )

        for variant in variants_list:
            rows = rows_by_rsid.get(variant.rsid)
            if not rows:
                continue
            yield from self._annotations_for(
                variant, rows, sites_by_build[variant.build], rare_by_build[variant.build]
            )

    def _annotations_for(
        self,
        variant: Variant,
        rows: list[tuple],
        sites: dict[str, ForwardSite] | None,
        rare: dict[str, frozenset[str]],
    ) -> Iterator[Annotation]:
        """The annotations of one call from its rsID's association rows.

        ``sites`` is None when no identity table is wired (tests,
        standalone use): risk alleles are then compared as written.
        ``rare`` holds the rsIDs' gnomAD-rare ALTs, set aside from the
        reading where the call does not carry them (`prune_rare_alleles`).
        """
        user_diploid = diploid_label(variant)
        proj = _project_padded_call(variant, sites)
        if proj is not None:
            forward = prune_rare_alleles(
                proj.forward, rare.get(variant.rsid, frozenset()), proj.prune_variant
            )
        else:
            forward = forward_alleles_at_call(variant, sites) if sites is not None else None
            forward = prune_rare_alleles(forward, rare.get(variant.rsid, frozenset()), variant)
        conflicted = _forward_conflicts(rows, forward if sites is not None else None, sites)
        for row in rows:
            (
                risk_allele,
                trait,
                p_value,
                pvalue_mlog,
                or_beta,
                ci_text,
                gene,
                study_accession,
                pubmed_id,
                trait_category,
                mapped_trait_uri,
            ) = row
            effective_mlog = _effective_mlog(p_value, pvalue_mlog)

            if (
                _raises_odds(risk_allele, or_beta, ci_text)
                and _trait_group(mapped_trait_uri, trait) in conflicted
            ):
                # Rows of one variant and trait that read as two forward
                # alleles: none is assessed, whatever the genotype (2.8).
                self._strand_abstained[STRAND_FORWARD_CONFLICT] += 1
                continue

            if self._filter_traits and trait_category in _EXCLUDED_TRAIT_CATEGORIES:
                continue

            if risk_allele is not None:
                if sites is not None:
                    risk_allele = self._forward_risk_allele(risk_allele, forward)
                    if risk_allele is None:
                        continue
                if proj is not None:
                    if risk_allele not in (proj.base1, proj.base2):
                        continue
                elif (variant.ref_from_input and len(variant.ref or "") > 1) or (
                    variant.allele1 != risk_allele and variant.allele2 != risk_allele
                ):
                    continue
                mag = _magnitude(p_value, or_beta, ci_text, pvalue_mlog=effective_mlog)
                risk_note = ""
            else:
                # ADR-0024: unknown risk allele fires on rsID match alone
                # but capped at 3.0 so it doesn't pass typical --min-magnitude
                # thresholds. Without knowing which allele is the risk allele,
                # we can't apply the carrier rule (ADR-0007).
                mag = min(
                    _magnitude(p_value, or_beta, ci_text, pvalue_mlog=effective_mlog),
                    _UNKNOWN_RISK_ALLELE_MAG_CAP,
                )
                risk_note = " (risk allele not specified in study)"

            clean_trait, phecode = _split_trait_and_phecode(trait)
            phecode_suffix = f" (PheCode {phecode})" if phecode else ""
            p_str = f"p={format_gwas_pvalue(p_value, effective_mlog)}"
            gene_str = gene or "—"
            description = (
                f"GWAS Catalog: {clean_trait}{phecode_suffix} "
                f"({p_str}, gene: {gene_str}){risk_note}"
            )

            references: list[str] = []
            if pubmed_id:
                references.append(f"pubmed:{pubmed_id}")
            if study_accession:
                references.append(f"gwas:{study_accession}")

            direction, measure = _effect_direction(risk_allele, or_beta, ci_text)
            if proj is not None:
                locus = (variant_locus(variant)[0], proj.snp_pos)
                locus_ref: str | None = proj.ref_base
                carried = tuple(b for b in (proj.base1, proj.base2) if b is not None)
                record_key = _padded_record_key(variant, proj, risk_allele)
            else:
                locus = variant_locus(variant)
                locus_ref = variant.ref
                carried = (variant.allele1, variant.allele2)
                record_key = None
            yield Annotation(
                source=self.name,
                rsid=variant.rsid,
                significance="gwas_association",
                category="trait",
                magnitude=mag,
                description=description,
                attribution=self.attribution,
                genotype_match=user_diploid,
                references=references,
                condition=clean_trait,
                gene=gene or "",
                alt=risk_allele or "",
                locus_ref=locus_ref,
                carried_alleles=carried,
                locus=locus,
                record_key=record_key,
                is_must_include=variant.rsid in _MUST_INCLUDE_RSIDS,
                trait=clean_trait,
                p_value=p_value,
                pvalue_mlog=effective_mlog,
                phecode=phecode,
                effect_direction=direction,
                effect_measure=measure,
            )


class _PaddedProjection(NamedTuple):
    """A padded VCF call projected onto its rsID's single-base SNP position."""

    snp_pos: int
    ref_base: str
    base1: str | None
    base2: str | None
    forward: frozenset[str] | None
    prune_variant: Variant


def _project_padded_call(
    variant: Variant, sites: dict[str, ForwardSite] | None
) -> _PaddedProjection | None:
    """Project a padded VCF call onto the rsID's single-base SNP position, or None.

    Applies only to VCF calls (``ref_from_input=True``) whose REF or carried alleles
    carry padding/indel bases (length > 1). Plain single-base calls, array calls, and
    calls whose rsID is not placed inside the record's REF span return None so the
    standard path handles them unchanged.
    """
    if (
        not variant.ref_from_input
        or not variant.ref
        or variant.position <= 0
        or (len(variant.ref) <= 1 and len(variant.allele1) <= 1 and len(variant.allele2) <= 1)
    ):
        return None
    if sites is not None:
        site = sites.get(variant.rsid)
        if site is None:
            return None
        chrom, pos, alleles = site
        if variant_locus(variant)[0] != chrom or not (
            variant.position <= pos < variant.position + len(variant.ref)
        ):
            return None
        snp_pos = pos
        forward: frozenset[str] | None = alleles
    else:
        inferred = _infer_padded_snp_pos(variant)
        if inferred is None:
            return None
        snp_pos = inferred
        forward = None
    offset = snp_pos - variant.position
    ref_base = variant.ref[offset].upper()
    base1 = base_at_ref_offset(variant.allele1, variant.ref, offset)
    base2 = base_at_ref_offset(variant.allele2, variant.ref, offset)
    prune_variant = replace(
        variant,
        position=snp_pos,
        ref=ref_base,
        allele1=base1 or NO_CALL_MARKER,
        allele2=base2 or NO_CALL_MARKER,
    )
    return _PaddedProjection(
        snp_pos=snp_pos,
        ref_base=ref_base,
        base1=base1,
        base2=base2,
        forward=forward,
        prune_variant=prune_variant,
    )


def _infer_padded_snp_pos(variant: Variant) -> int | None:
    """Infer a single-base SNP position for a padded call when no identity table is wired.

    For ``len(ref) == 1`` (an SNV beside an insertion), offset 0 is the only reference
    base. For ``len(ref) > 1``, infer the unique single-base SNV position from carried
    non-reference alleles via ``trim_allele_pair``; return None when no SNV is carried
    or two carried SNVs sit at different offsets (avoiding false matches on a left
    anchor base).
    """
    ref = variant.ref
    if not ref:
        return None
    if len(ref) == 1:
        return variant.position
    snv_positions: set[int] = set()
    for allele in (variant.allele1, variant.allele2):
        if not allele or allele in (NO_CALL_MARKER, ref):
            continue
        pos, t_ref, t_alt = trim_allele_pair(variant.position, ref, allele)
        if is_single_base(t_ref) and is_single_base(t_alt):
            snv_positions.add(pos)
    if len(snv_positions) != 1:
        return None
    return next(iter(snv_positions))


def _padded_record_key(
    variant: Variant, proj: _PaddedProjection, risk_allele: str | None
) -> tuple[str, int, str, str] | None:
    """Record key linking a projected padded GWAS finding back to its input VCF record."""
    if variant.ref is None:
        return None
    if risk_allele and risk_allele != proj.ref_base:
        for raw, base in ((variant.allele1, proj.base1), (variant.allele2, proj.base2)):
            if base == risk_allele and raw != variant.ref:
                return (variant.chromosome, variant.position, variant.ref, raw)
    if proj.snp_pos != variant.position:
        # Keep the input record's position for ploidy/site attribution without
        # matching an indel ALT in --vcf-out when the risk allele is REF or unknown.
        return (variant.chromosome, variant.position, variant.ref, variant.ref)
    return None


def _trait_group(mapped_trait_uri: str | None, trait: str) -> tuple[str, str]:
    """One rsID's vote group (`gwas_loader._vote_group`): its exact URI, else its exact trait."""
    return ("uri", mapped_trait_uri) if mapped_trait_uri else ("trait", trait)


def _forward_conflicts(
    rows: list[tuple], forward: frozenset[str] | None, sites: dict[str, ForwardSite] | None
) -> set[tuple[str, str]]:
    """The vote groups whose odds-raising rows read as two different forward alleles.

    Read for every row before any carrier check or row choice, so no
    genotype can be told that both alleles of one site raise the odds of one
    trait. A row whose strand reading abstains stands for no allele; rows
    that do not raise the odds (`_raises_odds`) take no part. Without an
    identity table (``sites`` None) the alleles are compared as written.
    """
    seen: dict[tuple[str, str], set[str]] = {}
    for risk_allele, trait, _p, _mlog, or_beta, ci_text, *_rest, mapped_trait_uri in rows:
        if not _raises_odds(risk_allele, or_beta, ci_text):
            continue
        allele = risk_allele
        if sites is not None:
            reading = forward_strand_reading((risk_allele,), forward) if forward else None
            if reading == STRAND_DIRECT:
                allele = risk_allele
            elif reading == STRAND_COMPLEMENT:
                allele = complement(risk_allele)
            else:
                continue
        seen.setdefault(_trait_group(mapped_trait_uri, trait), set()).add(allele)
    return {group for group, alleles in seen.items() if len(alleles) > 1}


def _stamp_existing_gwas_cache(db_path: Path) -> bool:
    """One-shot migration: stamp ``local_version_tag`` on a GWAS cache.

    Handles legacy caches with ``|cv:N`` baked into ``remote_signal``
    by moving the tag and cleaning the signal, but only when ``N`` is the
    current categorizer version. A cache without the marker, or with
    another ``N``, has unknown or old data: it is left unstamped and the
    caller re-ingests or re-downloads it. Returns True if the current
    categorizer version is now stamped.
    """
    if not db_path.exists():
        return False
    tag = f"cv:{_CATEGORIZER_VERSION}"
    try:
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            _ensure_local_version_tag_column(conn)
            row = conn.execute(
                "SELECT remote_signal, local_version_tag FROM database_versions WHERE name='gwas'"
            ).fetchone()
            if not row:
                return False
            sig, existing_tag = row
            if existing_tag == tag:
                return True
            if existing_tag is not None:
                return False
            if parse_baked_version(sig, "cv") != _CATEGORIZER_VERSION:
                return False
            clean_signal = (sig or "").split("|cv:")[0]
            conn.execute(
                "UPDATE database_versions "
                "SET remote_signal = ?, local_version_tag = ? "
                "WHERE name = 'gwas'",
                (clean_signal, tag),
            )
            conn.commit()
        return True
    except (sqlite3.OperationalError, sqlite3.DatabaseError):
        return False
