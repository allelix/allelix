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
from collections import Counter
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
from allelix.databases import gwas_genome_af_loader as genome_af_pins
from allelix.databases.cache_state import CacheState, CacheStatus, cache_state, connect_readonly
from allelix.databases.gwas_genome_af_loader import (
    GWAS_GENOME_AF_DB_FILENAME,
    GwasGenomeAfCache,
)
from allelix.databases.gwas_loader import (
    _CATEGORIZER_VERSION,
    _REQUIRED_GWAS_COLUMNS,
    _REQUIRED_GWAS_VOTE_COLUMNS,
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
    download,
    get_database_info,
    head_request_headers,
    http_signal,
    last_probe_failure_reason,
    verify_file_hash,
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
        gnomad_enabled: bool = True,
    ) -> None:
        """Initialize with path to the data directory.

        ``forward_site_provider`` gives each rsID's forward alleles on a
        build (``RsidIdentityAnnotator.forward_sites``) for reading risk
        alleles on the forward strand. ``None`` compares them as
        written (tests, standalone use). ``gnomad_enabled`` gates companion
        ``gwas_genome_af.sqlite`` downloads and lookups (ADR-0067, ADR-0074).
        """
        super().__init__(data_dir)
        self._db_path = data_dir / GWAS_DB_FILENAME
        self._conn: sqlite3.Connection | None = None
        self._filter_traits = filter_traits
        self._forward_site_provider = forward_site_provider
        self._rare_allele_provider = rare_allele_provider
        self._gnomad_enabled = gnomad_enabled
        self._genome_af_cache: GwasGenomeAfCache | None = (
            GwasGenomeAfCache(data_dir) if gnomad_enabled else None
        )
        self._strand_abstained = dict.fromkeys(
            (*STRAND_ABSTAIN_REASONS, STRAND_FORWARD_CONFLICT), 0
        )

    @property
    def genome_af_cache(self) -> GwasGenomeAfCache | None:
        """Companion whole-genome AF cache, or None when gnomAD is disabled (ADR-0067)."""
        return self._genome_af_cache

    @property
    def rare_allele_provider(self) -> RareAlleleProvider | None:
        """Rare-allele provider used for multi-allelic strand pruning, or None."""
        return self._rare_allele_provider

    def _needs_companion_download(self) -> bool:
        """True when gnomAD is enabled, a companion pin is published, and it is not ready."""
        return (
            self._gnomad_enabled
            and self._genome_af_cache is not None
            and genome_af_pins.is_published()
            and not self._genome_af_cache.cache_status().ready
        )

    def needs_companion_update(self) -> bool:
        """True when the companion ``gwas_genome_af.sqlite`` cache needs to be installed."""
        return self._needs_companion_download()

    def companion_write_destinations(self) -> tuple[Path, ...]:
        """Files written by ``setup_companion()`` when repairing only the companion cache."""
        if self._gnomad_enabled and genome_af_pins.is_published():
            return (self.data_dir / GWAS_GENOME_AF_DB_FILENAME,)
        return ()

    def setup_destinations(self) -> tuple[Path, ...]:
        """Cache files managed by GWAS (plus ``gwas_genome_af.sqlite`` when gnomAD is enabled)."""
        if self._gnomad_enabled:
            return (self._db_path, self.data_dir / GWAS_GENOME_AF_DB_FILENAME)
        return (self._db_path,)

    def setup_write_destinations(self, *, force: bool = False) -> tuple[Path, ...]:
        """Files ``setup()`` will actually write or replace on this run."""
        if force:
            if self._gnomad_enabled and genome_af_pins.is_published():
                return (self._db_path, self.data_dir / GWAS_GENOME_AF_DB_FILENAME)
            return (self._db_path,)
        dests: list[Path] = [self._db_path]
        if self._needs_companion_download():
            dests.append(self.data_dir / GWAS_GENOME_AF_DB_FILENAME)
        return tuple(dests)

    def _check_companion_wal(self) -> None:
        """Fail closed before downloading if the companion cache is stuck in WAL mode."""
        if (
            self._gnomad_enabled
            and self._genome_af_cache is not None
            and genome_af_pins.is_published()
        ):
            comp_status = self._genome_af_cache.cache_status()
            if comp_status.state in (CacheState.WAL, CacheState.READONLY_WAL):
                msg = (
                    f"{comp_status.path} is still in WAL mode and could not be converted; "
                    "nothing was downloaded."
                )
                raise RuntimeError(msg)

    def setup_companion(self) -> None:
        """Download, verify SHA-256, and install ``gwas_genome_af.sqlite``."""
        if not self._gnomad_enabled or not genome_af_pins.is_published():
            return
        self._check_companion_wal()
        url = genome_af_pins.GWAS_GENOME_AF_CACHE_URL
        sha256 = genome_af_pins.GWAS_GENOME_AF_EXPECTED_SHA256
        with owned_directory(self.data_dir, "gwas") as staging:
            gz_path = staging / f"{GWAS_GENOME_AF_DB_FILENAME}.gz"
            download(url, gz_path)
            verify_file_hash(gz_path, "sha256", sha256)
            if self._genome_af_cache is not None:
                self._genome_af_cache.close()
            genome_af_pins.install_prebuilt_cache(
                gz_path,
                self.data_dir / GWAS_GENOME_AF_DB_FILENAME,
                source_url=url,
                remote_signal=genome_af_pins.signal(sha256),
            )

    def _connection(self) -> sqlite3.Connection:
        if self._conn is None:
            self._conn = connect_readonly(self._db_path)
        return self._conn

    def setup(self, *, force: bool = False) -> None:
        """Download GWAS Catalog associations ZIP, extract TSV, and ingest.

        Always refreshes ``gwas.sqlite`` and, when gnomAD is enabled and a
        companion pin is published, installs or refreshes ``gwas_genome_af.sqlite``
        as needed (ADR-0074). Callers wanting companion-only repair without
        re-downloading EBI invoke ``setup_companion()`` directly.
        """
        if force or self._needs_companion_download():
            self._check_companion_wal()
        url = GWAS_CATALOG_URL
        signal = self.fetch_remote_signal()
        if signal is None and not force:
            why = getattr(self, "last_freshness_error", None)
            detail = f" ({why})" if why else ""
            msg = (
                f"cannot verify remote freshness signal{detail}. "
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
            self.close()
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
        if force or self._needs_companion_download():
            self.setup_companion()

    def reference_call_rsids(self) -> Iterable[str]:
        """Every rsID with a row here, streamed (ADR-0064); none when the cache is not ready."""
        if not self.is_ready():
            return ()
        rows = self._connection().execute("SELECT DISTINCT rsid FROM gwas_associations")
        return (rsid for (rsid,) in rows if rsid)

    def reference_block_allele_masks(self) -> Iterable[tuple[str, int]]:
        """Stream ``(rsid, ref_base_mask)`` for ref-actionable GWAS SNV sites (ADR-0075)."""
        if not self.is_ready():
            return ()
        from allelix.annotators.base import REF_ALL_MASK, REF_PAIR_MASK

        rows = self._connection().execute(
            "SELECT DISTINCT rsid, risk_allele FROM gwas_associations"
        )

        def _iter() -> Iterator[tuple[str, int]]:
            pair_get = REF_PAIR_MASK.get
            for rsid, risk_allele in rows:
                if not rsid:
                    continue
                if risk_allele is None:
                    yield (rsid, REF_ALL_MASK)
                    continue
                mask = pair_get(risk_allele)
                if mask is not None:
                    yield (rsid, mask)
                    continue
                ra = risk_allele.strip().upper()
                if not ra or ra == "?":
                    yield (rsid, REF_ALL_MASK)
                elif (mask := pair_get(ra)) is not None:
                    yield (rsid, mask)

        return _iter()

    def is_ready(self) -> bool:
        """Return True when the local GWAS cache exists and has current schema."""
        return self.cache_status().ready

    def is_update_ready(self) -> bool:
        """True when ``gwas.sqlite`` and (if enabled & pinned) companion AF cache are ready."""
        if not self.is_ready():
            return False
        return not self._needs_companion_download()

    def cache_status(self) -> CacheStatus:
        """State of the GWAS cache: the categorizer tag and the columns (ADR-0048)."""
        return cache_state(
            self._db_path,
            "gwas",
            tag=f"cv:{_CATEGORIZER_VERSION}",
            tables=("gwas_associations",),
            columns={
                "gwas_associations": _REQUIRED_GWAS_COLUMNS,
                "gwas_direction_votes": _REQUIRED_GWAS_VOTE_COLUMNS,
            },
        )

    def update_cache_status(self) -> CacheStatus:
        """WAL/READONLY_WAL preflight status across primary and enabled companion caches."""
        status = self.cache_status()
        if status.state in (CacheState.WAL, CacheState.READONLY_WAL):
            return status
        if (
            self._gnomad_enabled
            and self._genome_af_cache is not None
            and genome_af_pins.is_published()
        ):
            comp = self._genome_af_cache.cache_status()
            if comp.state in (CacheState.WAL, CacheState.READONLY_WAL):
                return comp
        return status

    def prepare_cache(self) -> bool:
        """Bring an outdated cache up to date without the network (ADR-0048).

        When the categorizer version has bumped, re-ingest from the cached TSV
        if it is still on disk and matches the table this cache was built from
        (its ``content_hash``). The rebuilt cache keeps the signal and hash
        read with it, so its rows and stamp describe one source. A table from
        another refresh is not read; ``db update`` then downloads again.
        """
        if self.cache_status().state is not CacheState.OUTDATED:
            return False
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
                self.close()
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
        """Close the SQLite connections if open."""
        if self._conn is not None:
            self._conn.close()
            self._conn = None
        if self._genome_af_cache is not None:
            self._genome_af_cache.close()

    def fetch_remote_signal(self) -> str | None:
        """Probe the GWAS Catalog URL for its ETag and Last-Modified (ADR-0012)."""
        self.last_freshness_error: str | None = None
        headers = head_request_headers(GWAS_CATALOG_URL)
        if headers is None:
            self.last_freshness_error = last_probe_failure_reason()
            return None
        signal = http_signal(headers)
        if signal is None:
            self.last_freshness_error = "answered without a freshness header"
        return signal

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
            "SELECT risk_allele, trait, p_value, pvalue_mlog, or_beta, or_or_beta_text, ci_text, "
            "gene, study_accession, pubmed_id, trait_category, mapped_trait_uri, "
            "odds_raising_count "
            "FROM gwas_associations WHERE rsid = ?"
        )
        conn = self._connection()
        rows = conn.execute(sql, (variant.rsid,)).fetchall()
        if not rows:
            return []
        vote_rows = conn.execute(
            "SELECT group_kind, group_value, risk_allele, odds_raising_count "
            "FROM gwas_direction_votes WHERE rsid = ?",
            (variant.rsid,),
        ).fetchall()
        sites = self._forward_sites({variant.rsid}, variant.build)
        rare = self._rare_alleles({variant.rsid}, variant.build) if sites else {}
        return list(self._annotations_for(variant, rows, sites, rare, vote_rows=vote_rows))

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
                f"SELECT rsid, risk_allele, trait, p_value, pvalue_mlog, or_beta, "
                f"or_or_beta_text, ci_text, gene, study_accession, pubmed_id, trait_category, "
                f"mapped_trait_uri, odds_raising_count "
                f"FROM gwas_associations WHERE rsid IN ({placeholders})",
                chunk,
            )
            for row in cursor:
                rows_by_rsid.setdefault(row[0], []).append(row[1:])

        votes_by_rsid: dict[str, list[tuple[str, str, str, int]]] = {}
        matched_rsids = list(rows_by_rsid)
        for start in range(0, len(matched_rsids), _BATCH_CHUNK):
            chunk = matched_rsids[start : start + _BATCH_CHUNK]
            placeholders = ",".join("?" * len(chunk))
            vcur = conn.execute(
                f"SELECT rsid, group_kind, group_value, risk_allele, odds_raising_count "
                f"FROM gwas_direction_votes WHERE rsid IN ({placeholders})",
                chunk,
            )
            for vrow in vcur:
                votes_by_rsid.setdefault(vrow[0], []).append(
                    (vrow[1], vrow[2], vrow[3], int(vrow[4]))
                )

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
                variant,
                rows,
                sites_by_build[variant.build],
                rare_by_build[variant.build],
                vote_rows=votes_by_rsid.get(variant.rsid, ()),
            )

    def _annotations_for(
        self,
        variant: Variant,
        rows: list[tuple],
        sites: dict[str, ForwardSite] | None,
        rare: dict[str, frozenset[str]],
        *,
        vote_rows: Iterable[tuple[str, str, str, int]] = (),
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
        conflict_winners = _direction_winners_runtime(
            rows, forward if sites is not None else None, sites, vote_rows=vote_rows
        )
        biallelic_forward: frozenset[str] = (
            forward
            if (sites is not None and forward is not None and len(forward) == 2)
            else frozenset()
        )
        deduped: dict[
            tuple[str, str | frozenset[str] | None, str],
            tuple[tuple[int, float, str, str], Annotation],
        ] = {}
        for row in rows:
            (
                risk_allele,
                trait,
                p_value,
                pvalue_mlog,
                or_beta,
                or_or_beta_text,
                ci_text,
                gene,
                study_accession,
                pubmed_id,
                trait_category,
                mapped_trait_uri,
                _odds_raising_count,
            ) = row
            effective_mlog = _effective_mlog(p_value, pvalue_mlog)
            raw_risk_allele = risk_allele

            if _raises_odds(risk_allele, or_beta, ci_text):
                group = _trait_group(mapped_trait_uri, trait)
                if group in conflict_winners:
                    resolved = _resolve_forward_allele_silent(
                        risk_allele, forward if sites is not None else None, sites
                    )
                    if resolved is not None and resolved != conflict_winners[group]:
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
            direction, measure = _effect_direction(risk_allele, or_beta, ci_text)
            effect_str = _format_gwas_effect(
                or_beta, ci_text, measure, or_or_beta_text=or_or_beta_text
            )
            effect_part = f", {effect_str}" if effect_str else ""
            strand_note = (
                f", reported allele: {raw_risk_allele}"
                if raw_risk_allele is not None
                and risk_allele is not None
                and raw_risk_allele != risk_allele
                else ""
            )
            description = (
                f"GWAS Catalog: {clean_trait}{phecode_suffix} "
                f"({p_str}{effect_part}{strand_note}, gene: {gene_str}){risk_note}"
            )

            references: list[str] = []
            if pubmed_id:
                references.append(f"pubmed:{pubmed_id}")
            if study_accession:
                references.append(f"gwas:{study_accession}")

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
            ann = Annotation(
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
                gwas_biallelic_alleles=biallelic_forward
                if risk_allele is not None
                else frozenset(),
            )
            # Post-carrier deduplication (ADR-0074 section 3):
            # - Resolved biallelic {REF, ALT} sites: collapse carried opposite-allele
            #   rows on (rsid, frozenset({REF, ALT}), trait) keeping original allele/effect.
            # - Multi-allelic, standalone, or risk_allele IS NULL: key on resolved allele.
            dedup_key: tuple[str, str | frozenset[str] | None, str] = (
                (variant.rsid, biallelic_forward, trait)
                if (biallelic_forward and risk_allele is not None)
                else (variant.rsid, risk_allele, trait)
            )
            rank = _gwas_row_rank(
                effective_mlog, p_value, risk_allele or "", study_accession or ""
            )
            existing = deduped.get(dedup_key)
            if existing is None or rank < existing[0]:
                deduped[dedup_key] = (rank, ann)

        for _, ann in deduped.values():
            yield ann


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


def _gwas_row_rank(
    effective_mlog: float | None,
    p_value: float | None,
    risk_allele: str,
    study_accession: str,
) -> tuple[int, float, str, str]:
    """Lower tuple sorts first (most significant GWAS row wins post-carrier dedup)."""
    if effective_mlog is not None and math.isfinite(effective_mlog):
        return (0, -effective_mlog, risk_allele, study_accession)
    if p_value is not None and math.isfinite(p_value) and p_value > 0:
        return (0, math.log10(p_value), risk_allele, study_accession)
    return (1, 0.0, risk_allele, study_accession)


def _resolve_forward_allele_silent(
    risk_allele: str | None,
    forward: frozenset[str] | None,
    sites: dict[str, ForwardSite] | None,
) -> str | None:
    """Resolve ``risk_allele`` onto the forward strand without mutating abstention counters."""
    if risk_allele is None:
        return None
    if sites is None:
        return risk_allele
    if not forward:
        return None
    reading = forward_strand_reading((risk_allele,), forward)
    if reading == STRAND_DIRECT:
        return risk_allele
    if reading == STRAND_COMPLEMENT:
        return complement(risk_allele)
    return None


def _format_gwas_effect(
    or_beta: float | None,
    ci_text: str | None,
    measure: str,
    *,
    or_or_beta_text: str | None = None,
) -> str:
    """Format the study's author-reported effect size and CI text verbatim."""
    ci = (ci_text or "").strip()
    raw_val = (or_or_beta_text or "").strip()
    if raw_val:
        val = raw_val
    elif or_beta is not None and math.isfinite(or_beta):
        val = f"{or_beta:g}"
    else:
        return ci
    if measure == EFFECT_ODDS_RATIO:
        label = f"OR={val}"
    elif measure == EFFECT_BETA:
        label = f"beta={val}"
    else:
        label = f"effect={val}"
    return f"{label} {ci}" if ci else label


def _direction_winners_runtime(
    rows: list[tuple],
    forward: frozenset[str] | None,
    sites: dict[str, ForwardSite] | None,
    *,
    vote_rows: Iterable[tuple[str, str, str, int]] = (),
) -> dict[tuple[str, str], str | None]:
    """Per-vote-group strict majority forward allele on biallelic sites (ADR-0074).

    Returns a mapping ONLY for vote groups where at least two distinct forward
    alleles carry odds-raising (``OR > 1``) votes:
    - ``winner`` (str): strict majority forward allele (minority rows abstain).
    - ``None``: tie at the top (all odds-raising rows in the group abstain).

    Authoritative vote counts come from ``gwas_direction_votes`` (``vote_rows``),
    populated independently of display-row ``(rsid, risk_allele, trait)`` dedup so
    a stronger study on one mapped URI cannot erase votes on another. Falls back
    to ``rows`` when ``vote_rows`` is empty (synthetic unit tests inserting
    directly into ``gwas_associations``).

    Resolved ``>= 3``-allele sites return ``{}`` so distinct non-REF risk ALTs
    (*ABO*, *APOE*, *HLA*) are not suppressed as biallelic conflicts.
    """
    if sites is not None and (forward is None or len(forward) >= 3):
        return {}
    raw_votes: dict[tuple[tuple[str, str], str], int] = {}
    for group_kind, group_value, raw_allele, count in vote_rows:
        if not raw_allele or count <= 0:
            continue
        key = ((group_kind, group_value), raw_allele)
        if count > raw_votes.get(key, 0):
            raw_votes[key] = count

    synthetic_votes: Counter[tuple[tuple[str, str], str]] = Counter()
    for (
        risk_allele,
        trait,
        _p,
        _mlog,
        or_beta,
        _or_text,
        ci_text,
        *_rest,
        mapped_trait_uri,
        or_count,
    ) in rows:
        if risk_allele is None:
            continue
        group = _trait_group(mapped_trait_uri, trait)
        key = (group, risk_allele)
        if key in raw_votes:
            continue
        if or_count and or_count > 0:
            if or_count > raw_votes.get(key, 0):
                raw_votes[key] = or_count
        elif _raises_odds(risk_allele, or_beta, ci_text):
            synthetic_votes[key] += 1

    merged_raw: dict[tuple[tuple[str, str], str], int] = dict(raw_votes)
    for key, count in synthetic_votes.items():
        if key not in merged_raw:
            merged_raw[key] = count

    group_votes: dict[tuple[str, str], Counter[str]] = {}
    for (group, raw_allele), count in merged_raw.items():
        resolved = _resolve_forward_allele_silent(raw_allele, forward, sites)
        if resolved is None:
            continue
        group_votes.setdefault(group, Counter())[resolved] += count

    winners: dict[tuple[str, str], str | None] = {}
    for group, counts in group_votes.items():
        if len(counts) <= 1:
            continue
        ranked = counts.most_common(2)
        winners[group] = ranked[0][0] if ranked[0][1] > ranked[1][1] else None
    return winners
