# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""gnomAD population frequency enrichment.

gnomAD is not a clinical annotator — it does not produce Annotation
objects. It enriches existing annotations with population allele
frequency context. The pipeline calls ``bulk_lookup()`` after all
annotators have run, and stamps each annotation's ``allele_frequency``
field.

License: ODbL v1.0 (Open Database License). We extract only rsID +
allele frequencies (no SpliceAI or other restrictively licensed fields).
"""

from __future__ import annotations

import sqlite3
from typing import TYPE_CHECKING, ClassVar

from allelix.annotators.base import Annotator, LicenseDescriptor
from allelix.databases._versions import GNOMAD_SCHEMA_VERSION
from allelix.databases.cache_state import (
    CacheStatus,
    cache_state,
    connect_readonly,
)
from allelix.databases.gnomad_loader import (
    GNOMAD_CACHE_URL,
    GNOMAD_DB_FILENAME,
    GNOMAD_EXPECTED_SHA256,
    install_prebuilt_cache,
)
from allelix.databases.manager import (
    download,
    get_database_info,
    verify_file_hash,
)
from allelix.databases.staging import owned_directory

if TYPE_CHECKING:
    from pathlib import Path

    from allelix.models import Annotation, Variant


_BULK_BATCH_SIZE = 900
# The CSQ field's group names for the af_<group> columns, in column order.
_CSQ_GROUPS = ("AFR", "AMR", "ASJ", "EAS", "FIN", "NFE", "SAS")
# Positions bound per position-lookup statement, plus one chromosome:
# 999 parameters, the SQLite default limit every query here respects.
_POSITIONS_PER_STATEMENT = 998

# Per database file (path, mtime, size): each rsID inside a joined value -> those values.
_JOINED_BY_FILE: dict[tuple[str, int, int], dict[str, tuple[str, ...]]] = {}


def rsid_names(value: str) -> tuple[str, ...]:
    """The rsIDs one gnomAD ``rsid`` value holds, in its order.

    dbSNP merges leave some rows with several rsIDs joined by ``;``
    (``rs1;rs2``); each is a name, and none is the joined text.
    """
    return tuple(dict.fromkeys(x.strip() for x in value.split(";") if x.strip()))


def point_outbred_af(af: float | None, af_popmax: float | None) -> float | None:
    """Point outbred frequency ``max(af, af_popmax)`` for rarity and plausibility checks.

    Never returns ``0.0`` when both values are absent: missing cache coverage
    stays ``None`` so callers record ``no_frequency`` rather than treating an
    unmeasured allele as zero.
    """
    if af is None:
        return af_popmax
    if af_popmax is None:
        return af
    return max(af, af_popmax)


class GnomadAnnotator(Annotator):
    """Population frequency enrichment from gnomAD.

    Subclasses Annotator for ``db update`` / ``db status`` / ``is_ready()``
    integration. ``annotate()`` always returns ``[]`` — gnomAD does not
    participate in the per-variant annotation loop.
    """

    name: ClassVar[str] = "gnomad"
    display_name: ClassVar[str] = "gnomAD"
    attribution: ClassVar[str] = "gnomAD"
    requires_download: ClassVar[bool] = True
    server_driven_freshness: ClassVar[bool] = False
    license: ClassVar[LicenseDescriptor] = LicenseDescriptor(
        spdx="ODbL-1.0",
        license_url="https://opendatacommons.org/licenses/odbl/1-0/",
        attribution_text=("Population frequencies sourced from gnomAD, used under ODbL v1.0."),
        source_url="https://gnomad.broadinstitute.org",
        commercial_ok=True,
    )

    def __init__(self, data_dir: Path) -> None:
        """Bind to the data directory."""
        super().__init__(data_dir)
        self._db_path = data_dir / GNOMAD_DB_FILENAME
        self._conn: sqlite3.Connection | None = None
        self._joined: dict[str, tuple[str, ...]] | None = None
        self._queried: bool = False

    @property
    def queried(self) -> bool:
        """True when at least one non-empty query executed against this cache since reset."""
        return self._queried

    def reset_queried(self) -> None:
        """Reset per-run query tracking before a new analysis run."""
        self._queried = False

    def _joined_values(self) -> dict[str, tuple[str, ...]]:
        """Each rsID inside a joined value -> those values, so a lookup by it finds its row.

        The column holds the joined text, so the values are read from the
        table once per database file, whatever this annotator read before.
        """
        if self._joined is None:
            conn = self._connection()
            stat = self._db_path.stat()
            key = (str(self._db_path.resolve()), stat.st_mtime_ns, stat.st_size)
            if key not in _JOINED_BY_FILE:
                found: dict[str, list[str]] = {}
                for (value,) in conn.execute(
                    "SELECT DISTINCT rsid FROM gnomad_frequencies WHERE rsid LIKE '%;%'"
                ):
                    for rsid in rsid_names(value):
                        found.setdefault(rsid, []).append(value)
                _JOINED_BY_FILE[key] = {k: tuple(v) for k, v in found.items()}
            self._joined = _JOINED_BY_FILE[key]
        return self._joined

    def _values(self, rsids: set[str]) -> dict[str, set[str]]:
        """Each ``rsid`` column value to ask for -> the requested rsIDs it answers."""
        joined = self._joined_values()
        out: dict[str, set[str]] = {}
        for rsid in rsids:
            for value in (rsid, *joined.get(rsid, ())):
                out.setdefault(value, set()).add(rsid)
        return out

    def _connection(self) -> sqlite3.Connection:
        if self._conn is None:
            if not self._db_path.exists():
                raise FileNotFoundError(
                    f"gnomAD cache not found at {self._db_path}. Run `allelix db update` first."
                )
            self._conn = connect_readonly(self._db_path)
        return self._conn

    def setup(self) -> None:
        """Download the pre-built gnomAD exome frequency cache from HuggingFace."""
        # This setup's own download directory: another setup of the same
        # cache can neither replace nor remove the file it verifies.
        with owned_directory(self.data_dir, "gnomad") as staging:
            gz_path = staging / "gnomad.sqlite.gz"
            download(GNOMAD_CACHE_URL, gz_path)
            verify_file_hash(gz_path, "sha256", GNOMAD_EXPECTED_SHA256)
            install_prebuilt_cache(
                gz_path,
                self._db_path,
                source_url=GNOMAD_CACHE_URL,
                remote_signal=f"sha256:{GNOMAD_EXPECTED_SHA256}",
            )

    def is_ready(self) -> bool:
        """True when the gnomAD SQLite cache exists with current schema version.

        A cache with no ``local_version_tag`` is not ready. Accepting it
        would defeat ``GNOMAD_SCHEMA_VERSION``: after a bump, every
        untagged legacy cache would silently pass as the new version.
        Rejecting it tells the user to re-run ``db update``.
        """
        return self.cache_status().ready

    def cache_status(self) -> CacheStatus:
        """State of the gnomAD cache (ADR-0048)."""
        return cache_state(
            self._db_path,
            "gnomad",
            tag=f"sv:{GNOMAD_SCHEMA_VERSION}",
            tables=("gnomad_frequencies",),
            expected_source_sha256=GNOMAD_EXPECTED_SHA256,
        )

    def version(self) -> str | None:
        """Return the cached database version, or None."""
        info = get_database_info(self._db_path, "gnomad")
        return info["version"] if info else None

    def record_count(self) -> int | None:
        """Return the number of rsIDs in the cache, or None."""
        info = get_database_info(self._db_path, "gnomad")
        return info["record_count"] if info else None

    def close(self) -> None:
        """Close the SQLite connection if open."""
        if self._conn is not None:
            self._conn.close()
            self._conn = None
        self._joined = None
        self._queried = False

    def fetch_remote_signal(self) -> str | None:
        """Code-driven source — no runtime freshness probe (ADR-0030)."""
        return None

    def cached_remote_signal(self) -> str | None:
        """Code-driven source — no cached signal to compare (ADR-0030)."""
        return None

    def annotate(self, variant: Variant) -> list[Annotation]:
        """Not used — gnomAD enriches, does not annotate. Always returns []."""
        return []

    def lookup(self, rsid: str) -> float | None:
        """Return global allele frequency for a single rsID, or None."""
        return self.bulk_lookup({rsid}).get(rsid)

    def bulk_lookup(self, rsids: set[str]) -> dict[str, float]:
        """Return ``{rsid: af}`` for all rsIDs found in the cache.

        Fallback for annotations without a known alt allele. Uses MAX to
        resolve multi-allelic sites. Prefer ``bulk_lookup_by_alt`` when alt
        is available.

        Batches into chunks of 900 to stay within SQLite's variable limit.
        """
        if not rsids:
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[str, float] = {}
        values = self._values(rsids)
        value_list = list(values)
        for i in range(0, len(value_list), _BULK_BATCH_SIZE):
            batch = value_list[i : i + _BULK_BATCH_SIZE]
            placeholders = ",".join("?" * len(batch))
            rows = conn.execute(
                f"SELECT rsid, MAX(af) FROM gnomad_frequencies"
                f" WHERE rsid IN ({placeholders}) GROUP BY rsid",
                batch,
            ).fetchall()
            for value, af in rows:
                if af is not None:
                    for rsid in values[value]:
                        result[rsid] = max(af, result.get(rsid, af))
        return result

    def bulk_resolve_coordinates(
        self, rsids: set[str]
    ) -> dict[str, list[tuple[str, int, str, str]]]:
        """Return ``{rsid: [(chrom, pos, ref, alt), ...]}`` from the gnomAD cache.

        Maps rsIDs to genomic coordinates for coordinate-based lookups
        (CADD, future VCF-keyed sources). Multi-allelic sites return
        multiple tuples per rsid.
        """
        if not rsids:
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[str, list[tuple[str, int, str, str]]] = {}
        values = self._values(rsids)
        value_list = list(values)
        for i in range(0, len(value_list), _BULK_BATCH_SIZE):
            batch = value_list[i : i + _BULK_BATCH_SIZE]
            placeholders = ",".join("?" * len(batch))
            rows = conn.execute(
                f"SELECT rsid, chrom, pos, ref, alt FROM gnomad_frequencies"
                f" WHERE rsid IN ({placeholders})",
                batch,
            ).fetchall()
            for value, chrom, pos, ref, alt in rows:
                for rsid in values[value]:
                    result.setdefault(rsid, []).append((chrom, pos, ref, alt))
        return result

    def bulk_resolve_rsids_from_positions(
        self, positions: set[tuple[str, int]]
    ) -> dict[tuple[str, int], list[tuple[str, str, str]]]:
        """Reverse-lookup rsIDs by ``(chromosome, position)``.

        Counterpart to :meth:`bulk_resolve_coordinates` for the
        flow: a VCF variant arriving with an empty ID column (DeepVariant
        gVCFs, GIAB GRCh38 benchmarks, anything that doesn't stamp dbSNP
        IDs) is parsed as a positional pseudo-ID. The ClinVar resolver
        (:meth:`allelix.annotators.clinvar.ClinVarAnnotator.bulk_resolve_rsids`)
        recovers an rsID only for variants in ClinVar's curated subset —
        which excludes most pharmacogenomic, GWAS-only, and SNPedia-only
        rsIDs commonly found in wellness panels. This method fills the
        gap by querying ``gnomad_frequencies`` (keyed on the full dbSNP
        rsID universe with published allele frequencies).

        Returns ``{(chrom, pos): [(ref, alt, rsid), ...]}``, one row per rsID a
        row's value holds (``rsid_names``). Multi-allelic
        positions return multiple rows; the caller is responsible for
        applying carrier-rule disambiguation (matching the user's allele
        pair as a subset of ``{ref, alt}`` and abstaining on ties — same
        pattern as the ClinVar resolver).

        Bare chromosomes are expected on both the input set and the
        ``gnomad_frequencies.chrom`` column — Allelix normalizes all
        internal chromosome identifiers to bare form
        (:func:`allelix.parsers._helpers.normalize_chromosome`).
        """
        if not positions:
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[tuple[str, int], list[tuple[str, str, str]]] = {}
        # One statement per chromosome per chunk of up to
        # ``_POSITIONS_PER_STATEMENT`` positions: ``chrom = ? AND pos IN
        # (...)``. SQLite plans this as a search on both columns of the
        # primary key, ``(chrom, pos, ref, alt)``. The row-value form
        # ``(chrom, pos) IN ((?, ?), ...)`` searched on ``chrom`` alone on
        # SQLite 3.45.1 (Ubuntu 24.04), reading a whole chromosome per
        # statement. The input is grouped by chromosome first, so a batch
        # in file order costs one statement per ~1,000 positions.
        by_chrom: dict[str, list[int]] = {}
        for chrom, pos in positions:
            by_chrom.setdefault(chrom, []).append(pos)
        for chrom, chrom_positions in by_chrom.items():
            chrom_positions.sort()
            for i in range(0, len(chrom_positions), _POSITIONS_PER_STATEMENT):
                chunk = chrom_positions[i : i + _POSITIONS_PER_STATEMENT]
                placeholders = ",".join("?" * len(chunk))
                rows = conn.execute(
                    f"SELECT chrom, pos, ref, alt, rsid FROM gnomad_frequencies"
                    f" WHERE chrom = ? AND pos IN ({placeholders})"
                    f" AND rsid IS NOT NULL AND rsid != ''",
                    (chrom, *chunk),
                ).fetchall()
                for c, p, ref, alt, value in rows:
                    if not value:
                        continue
                    if ";" not in value:
                        stripped = value.strip()
                        if stripped:
                            result.setdefault((c, p), []).append((ref, alt, stripped))
                    else:
                        names = rsid_names(value)
                        if names:
                            bucket = result.setdefault((c, p), [])
                            for rsid in names:
                                bucket.append((ref, alt, rsid))
        # Deterministic ordering for the carrier-rule pass.
        for rows in result.values():
            if len(rows) > 1:
                rows.sort()
        return result

    def bulk_lookup_by_alt(self, keys: set[tuple[str, str]]) -> dict[tuple[str, str], float]:
        """Return ``{(rsid, alt): af}`` for exact allele matches."""
        if not keys:
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[tuple[str, str], float] = {}
        # each (rsid column value, alt) to ask for -> the requested keys it answers
        asked: dict[tuple[str, str], set[tuple[str, str]]] = {}
        joined = self._joined_values()
        for rsid, alt in keys:
            for value in (rsid, *joined.get(rsid, ())):
                asked.setdefault((value, alt), set()).add((rsid, alt))
        key_list = list(asked)
        batch_size = _BULK_BATCH_SIZE // 2
        for i in range(0, len(key_list), batch_size):
            batch = key_list[i : i + batch_size]
            clauses = " OR ".join(["(rsid = ? AND alt = ?)"] * len(batch))
            params = [v for rsid, alt in batch for v in (rsid, alt)]
            rows = conn.execute(
                f"SELECT rsid, alt, af FROM gnomad_frequencies WHERE {clauses}",
                params,
            ).fetchall()
            for value, alt, af in rows:
                if af is not None:
                    for key in asked.get((value, alt), ()):
                        result[key] = af
        return result

    def sites_frequencies(
        self, sites: set[tuple[str, int, str]]
    ) -> dict[tuple[str, int, str], dict[str, float | None]]:
        """Every ALT gnomAD lists at each ``(chrom, pos, ref)``, with its frequency.

        An ALT whose frequency gnomAD does not give is kept, as None; a site
        gnomAD does not list is absent. Each site is a prefix of the
        ``(chrom, pos, ref, alt)`` primary key.
        """
        result: dict[tuple[str, int, str], dict[str, float | None]] = {}
        if not sites:
            return result
        conn = self._connection()
        self._queried = True
        site_list = sorted(sites)
        batch_size = _BULK_BATCH_SIZE // 3
        for i in range(0, len(site_list), batch_size):
            batch = site_list[i : i + batch_size]
            clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ?)"] * len(batch))
            params = [v for site in batch for v in site]
            for chrom, pos, ref, alt, af in conn.execute(
                f"SELECT chrom, pos, ref, alt, af FROM gnomad_frequencies WHERE {clauses}",
                params,
            ):
                result.setdefault((chrom, pos, ref), {})[alt] = af
        return result

    def sites_group_frequencies(
        self, sites: set[tuple[str, int, str]]
    ) -> dict[tuple[str, int, str], dict[str, tuple[object, ...]]] | None:
        """Every ALT gnomAD lists at each ``(chrom, pos, ref)``, with its frequencies as stored.

        ``(af, af_popmax, af_afr, af_amr, af_asj, af_eas, af_fin, af_nfe,
        af_sas)`` per ALT, unchecked (a stored value may be NULL or not a
        frequency). A site gnomAD does not list is absent; returns ``None``
        when the cache is not ready or cannot be queried, distinguishing an
        unavailable cache from a completed lookup with zero matching sites.
        """
        if not self.is_ready():
            return None
        result: dict[tuple[str, int, str], dict[str, tuple[object, ...]]] = {}
        if not sites:
            return result
        try:
            conn = self._connection()
            site_list = sorted(sites)
            batch_size = _BULK_BATCH_SIZE // 3
            for i in range(0, len(site_list), batch_size):
                batch = site_list[i : i + batch_size]
                clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ?)"] * len(batch))
                params = [v for site in batch for v in site]
                for chrom, pos, ref, alt, *frequencies in conn.execute(
                    "SELECT chrom, pos, ref, alt, af, af_popmax, af_afr, af_amr, af_asj, "
                    f"af_eas, af_fin, af_nfe, af_sas FROM gnomad_frequencies WHERE {clauses}",
                    params,
                ):
                    result.setdefault((chrom, pos, ref), {})[alt] = tuple(frequencies)
        except (sqlite3.Error, FileNotFoundError):
            return None
        self._queried = True
        return result

    def bulk_lookup_by_position(
        self, keys: set[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], float]:
        """Return ``{(chrom, pos, ref, alt): af}`` via primary-key lookup.

        Position-keyed fallback for rsID-less VCFs (ClinVar resolved their
        rsIDs from coordinates; the gnomAD rsID index may not include those
        rsIDs even when the position is in gnomAD). Hits the
        ``(chrom, pos, ref, alt)`` primary key directly, so each row is
        an O(log n) lookup.
        """
        if not keys:
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[tuple[str, int, str, str], float] = {}
        key_list = list(keys)
        batch_size = _BULK_BATCH_SIZE // 4
        for i in range(0, len(key_list), batch_size):
            batch = key_list[i : i + batch_size]
            clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ? AND alt = ?)"] * len(batch))
            params = [v for k in batch for v in k]
            rows = conn.execute(
                f"SELECT chrom, pos, ref, alt, af FROM gnomad_frequencies WHERE {clauses}",
                params,
            ).fetchall()
            for chrom, pos, ref, alt, af in rows:
                if af is not None:
                    result[(chrom, pos, ref, alt)] = af
        return result

    def bulk_lookup_point_frequencies_by_position(
        self, keys: set[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], tuple[float | None, float | None]]:
        """Return ``{(chrom, pos, ref, alt): (af, af_popmax)}`` via primary-key lookup.

        Returns both the global ``af`` (for display enrichment) and the outbred
        continental group maximum ``af_popmax`` (``AF_grpmax``) so rarity and
        plausibility checks can use ``max(af, af_popmax)`` without diluting
        ancestry-enriched alleles or conflating missing values with zero.
        """
        if not keys:
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[tuple[str, int, str, str], tuple[float | None, float | None]] = {}
        key_list = list(keys)
        batch_size = _BULK_BATCH_SIZE // 4
        for i in range(0, len(key_list), batch_size):
            batch = key_list[i : i + batch_size]
            clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ? AND alt = ?)"] * len(batch))
            params = [v for k in batch for v in k]
            rows = conn.execute(
                "SELECT chrom, pos, ref, alt, af, af_popmax "
                f"FROM gnomad_frequencies WHERE {clauses}",
                params,
            ).fetchall()
            for chrom, pos, ref, alt, af, af_popmax in rows:
                if af is not None or af_popmax is not None:
                    result[(chrom, pos, ref, alt)] = (af, af_popmax)
        return result

    def bulk_lookup_enrichment_frequencies_by_position(
        self, keys: set[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], tuple[float | None, float | None, float | None]]:
        """Return ``{(chrom, pos, ref, alt): (af, af_popmax, faf95_max)}`` in one query.

        Reads the allele-verified ``faf95_max`` alongside point frequencies from
        the same primary-key row so report display surfaces can show FAF95
        without extra queries or altering BA1 eligibility.
        """
        if not keys:
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[
            tuple[str, int, str, str], tuple[float | None, float | None, float | None]
        ] = {}
        key_list = list(keys)
        batch_size = _BULK_BATCH_SIZE // 4
        for i in range(0, len(key_list), batch_size):
            batch = key_list[i : i + batch_size]
            clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ? AND alt = ?)"] * len(batch))
            params = [v for k in batch for v in k]
            rows = conn.execute(
                "SELECT chrom, pos, ref, alt, af, af_popmax, faf95_max "
                f"FROM gnomad_frequencies WHERE {clauses}",
                params,
            ).fetchall()
            for chrom, pos, ref, alt, af, af_popmax, faf95_max in rows:
                if af is not None or af_popmax is not None or faf95_max is not None:
                    result[(chrom, pos, ref, alt)] = (af, af_popmax, faf95_max)
        return result

    def bulk_lookup_faf95_by_position(
        self, keys: set[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], float]:
        """Return ``{(chrom, pos, ref, alt): faf95_max}`` via primary-key lookup.

        Rows whose ``faf95_max`` is NULL (for example singletons with AC <= 1,
        where gnomAD omits ``fafmax_faf95_max``) are omitted so BA1 callers
        read absence as "not common" rather than 0.0.
        """
        if not keys:
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[tuple[str, int, str, str], float] = {}
        key_list = list(keys)
        batch_size = _BULK_BATCH_SIZE // 4
        for i in range(0, len(key_list), batch_size):
            batch = key_list[i : i + batch_size]
            clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ? AND alt = ?)"] * len(batch))
            params = [v for k in batch for v in k]
            rows = conn.execute(
                f"SELECT chrom, pos, ref, alt, faf95_max FROM gnomad_frequencies WHERE {clauses}",
                params,
            ).fetchall()
            for chrom, pos, ref, alt, faf95_max in rows:
                if faf95_max is not None:
                    result[(chrom, pos, ref, alt)] = faf95_max
        return result

    def bulk_rows_by_position(
        self, keys: set[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], dict[str, float | str | None]]:
        """Each key's frequencies: ``AF``, the groups, ``MAX_AF`` and ``MAX_AF_POPS``.

        For the CSQ field (2.8); the names are VEP's group names. A key
        gnomAD does not list is absent.
        """
        result: dict[tuple[str, int, str, str], dict[str, float | str | None]] = {}
        if not keys:
            return result
        conn = self._connection()
        self._queried = True
        key_list = sorted(keys)
        batch_size = _BULK_BATCH_SIZE // 4
        for i in range(0, len(key_list), batch_size):
            batch = key_list[i : i + batch_size]
            clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ? AND alt = ?)"] * len(batch))
            params = [v for k in batch for v in k]
            for row in conn.execute(
                "SELECT chrom, pos, ref, alt, af, af_afr, af_amr, af_asj, af_eas, af_fin,"
                " af_nfe, af_sas, af_popmax, popmax"
                f" FROM gnomad_frequencies WHERE {clauses}",
                params,
            ):
                chrom, pos, ref, alt, af, *groups, af_max, max_pop = row
                result[(chrom, pos, ref, alt)] = {
                    "AF": af,
                    **dict(zip(_CSQ_GROUPS, groups, strict=True)),
                    "MAX_AF": af_max,
                    "MAX_AF_POPS": max_pop,
                }
        return result
