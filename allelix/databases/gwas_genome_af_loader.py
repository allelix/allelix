# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""GWAS whole-genome gnomAD v4.1 companion cache loader (ADR-0074).

Stores compact ``WITHOUT ROWID`` allele frequencies (``gwas_genome_af``) and
site allele numbers (``site_an``) keyed on GRCh38 coordinates for GWAS Catalog
and multi-allelic non-coding SNV loci. Owned by ``GWASCatalogAnnotator`` as a
companion cache alongside ``gwas.sqlite``; skipped whenever gnomAD is disabled
(ADR-0067).
"""

from __future__ import annotations

import contextlib
import math
import sqlite3
from typing import TYPE_CHECKING

from allelix.databases._versions import GWAS_GENOME_AF_SCHEMA_VERSION
from allelix.databases.cache_state import CacheStatus, cache_state, connect_readonly
from allelix.databases.loader_utils import install_prebuilt_gz_cache, publish_cache
from allelix.databases.manager import get_database_info
from allelix.databases.schema import GWAS_GENOME_AF_SCHEMA
from allelix.databases.staging import owned_staging

if TYPE_CHECKING:
    from collections.abc import Iterable
    from pathlib import Path

GWAS_GENOME_AF_DB_FILENAME = "gwas_genome_af.sqlite"
GWAS_GENOME_AF_RECORD_NAME = "gwas_genome_af"
SCHEMA_TAG = f"sv:{GWAS_GENOME_AF_SCHEMA_VERSION}"

# Pinned Hugging Face dataset URL and SHA-256 digest (ADR-0029).
# Immutable 40-hex commit pin on allelix/allelix-gwas-genome-af.
GWAS_GENOME_AF_CACHE_URL = (
    "https://huggingface.co/datasets/allelix/allelix-gwas-genome-af"
    "/resolve/a7f5524eab0af10a4cf1e5e2ef2664d49e9a5a67/gwas_genome_af.v4.1.sv1.sqlite.gz"
)
GWAS_GENOME_AF_EXPECTED_SHA256 = "dcc58d1476b62468c3d14d3d05ad2592f9890d540fb20d49e1babde5ca343d09"

_BATCH_SIZE = 50_000
_QUERY_PARAMS_LIMIT = 900
_REQUIRED_AF_COLUMNS = frozenset({"chrom", "pos", "ref", "alt", "af", "af_grpmax", "max_group_af"})
_REQUIRED_AN_COLUMNS = frozenset({"chrom", "pos", "ref", "an"})


def _valid_freq(value: object) -> float | None:
    """Return ``value`` as a finite frequency in ``[0.0, 1.0]``, or None."""
    if isinstance(value, bool) or not isinstance(value, int | float):
        return None
    freq = float(value)
    if not math.isfinite(freq) or not 0.0 <= freq <= 1.0:
        return None
    return freq


def is_published() -> bool:
    """Whether this build pins a published ``gwas_genome_af.sqlite.gz`` asset."""
    return bool(GWAS_GENOME_AF_CACHE_URL and GWAS_GENOME_AF_EXPECTED_SHA256)


def signal(sha256: str) -> str:
    """Freshness signal stamped on an installed companion cache."""
    return f"sha256:{sha256}"


class GwasGenomeAfCache:
    """Read-only accessor for the ``gwas_genome_af.sqlite`` companion cache (ADR-0074)."""

    def __init__(self, data_dir: Path) -> None:
        """Bind to ``data_dir`` without opening the database until queried."""
        self._db_path = data_dir / GWAS_GENOME_AF_DB_FILENAME
        self._conn: sqlite3.Connection | None = None
        self._queried: bool = False

    @property
    def queried(self) -> bool:
        """True when at least one non-empty query executed against this cache since reset."""
        return self._queried

    def reset_queried(self) -> None:
        """Reset per-run query tracking before a new analysis run."""
        self._queried = False

    @property
    def db_path(self) -> Path:
        """Path to the companion SQLite file."""
        return self._db_path

    def _connection(self) -> sqlite3.Connection:
        if self._conn is None:
            self._conn = connect_readonly(self._db_path)
        return self._conn

    def close(self) -> None:
        """Close the SQLite connection if open."""
        if self._conn is not None:
            self._conn.close()
            self._conn = None
        self._queried = False

    def cache_status(self) -> CacheStatus:
        """Return the companion cache's readiness and integrity status."""
        pin = GWAS_GENOME_AF_EXPECTED_SHA256 or None
        return cache_state(
            self._db_path,
            GWAS_GENOME_AF_RECORD_NAME,
            tag=SCHEMA_TAG,
            tables=("gwas_genome_af", "site_an"),
            columns={
                "gwas_genome_af": _REQUIRED_AF_COLUMNS,
                "site_an": _REQUIRED_AN_COLUMNS,
            },
            expected_source_sha256=pin,
        )

    def is_ready(self) -> bool:
        """True when the companion cache exists, matches schema, and passes integrity."""
        return self.cache_status().ready

    def version(self) -> str | None:
        """Return the companion cache's recorded version string, or None when unavailable."""
        if not self.is_ready():
            return None
        info = get_database_info(self._db_path, GWAS_GENOME_AF_RECORD_NAME)
        return str(info["version"]) if info and info.get("version") else None

    def sites_max_group_frequencies(
        self, sites: set[tuple[str, int, str]]
    ) -> tuple[
        dict[tuple[str, int, str], dict[str, object]],
        dict[tuple[str, int, str], int],
    ]:
        """Return ``(freqs_by_site, an_by_site)`` for GRCh38 ``(chrom, pos, ref)`` sites.

        ``freqs_by_site[(chrom, pos, ref)][alt] = max_group_af`` as stored;
        ``an_by_site[(chrom, pos, ref)] = an`` from ``site_an``. Returns empty
        dicts when the companion cache is absent or not ready.
        """
        freqs: dict[tuple[str, int, str], dict[str, object]] = {}
        site_an: dict[tuple[str, int, str], int] = {}
        if not sites or not self.is_ready():
            return freqs, site_an
        conn = self._connection()
        self._queried = True
        site_list = sorted(sites)
        batch_size = _QUERY_PARAMS_LIMIT // 3
        for i in range(0, len(site_list), batch_size):
            batch = site_list[i : i + batch_size]
            clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ?)"] * len(batch))
            params = [v for site in batch for v in site]
            for chrom, pos, ref, alt, max_group_af in conn.execute(
                f"SELECT chrom, pos, ref, alt, max_group_af FROM gwas_genome_af WHERE {clauses}",
                params,
            ):
                freqs.setdefault((chrom, pos, ref), {})[alt] = max_group_af
            for chrom, pos, ref, an in conn.execute(
                f"SELECT chrom, pos, ref, an FROM site_an WHERE {clauses}",
                params,
            ):
                if isinstance(an, int) and not isinstance(an, bool) and an >= 0:
                    site_an[(chrom, pos, ref)] = an
        return freqs, site_an

    def bulk_lookup_point_frequencies_by_position(
        self, keys: set[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], tuple[float | None, float | None]]:
        """Return ``{(chrom, pos, ref, alt): (af, af_grpmax)}`` on GRCh38 primary keys."""
        if not keys or not self.is_ready():
            return {}
        conn = self._connection()
        self._queried = True
        result: dict[tuple[str, int, str, str], tuple[float | None, float | None]] = {}
        key_list = sorted(keys)
        batch_size = _QUERY_PARAMS_LIMIT // 4
        for i in range(0, len(key_list), batch_size):
            batch = key_list[i : i + batch_size]
            clauses = " OR ".join(["(chrom = ? AND pos = ? AND ref = ? AND alt = ?)"] * len(batch))
            params = [v for key in batch for v in key]
            for chrom, pos, ref, alt, af, af_grpmax in conn.execute(
                f"SELECT chrom, pos, ref, alt, af, af_grpmax FROM gwas_genome_af WHERE {clauses}",
                params,
            ):
                clean_af = _valid_freq(af)
                clean_grpmax = _valid_freq(af_grpmax)
                if clean_af is None and clean_grpmax is None:
                    continue
                result[(chrom, pos, ref, alt)] = (clean_af, clean_grpmax)
        return result


def install_prebuilt_cache(
    gz_path: Path,
    db_path: Path,
    *,
    source_url: str = "",
    remote_signal: str | None = None,
) -> None:
    """Decompress a verified gzipped companion SQLite cache into place."""
    install_prebuilt_gz_cache(
        gz_path,
        db_path,
        GWAS_GENOME_AF_RECORD_NAME,
        source_url=source_url,
        remote_signal=remote_signal,
        schema_version_tag=SCHEMA_TAG,
    )


def write_gwas_genome_af_db(
    af_rows: Iterable[tuple[str, int, str, str, float | None, float | None, float | None]],
    an_rows: Iterable[tuple[str, int, str, int]],
    db_path: Path,
    *,
    version: str,
    source_url: str,
    downloaded_at: str,
    remote_signal: str = "",
) -> tuple[int, int]:
    """Write ``gwas_genome_af.sqlite`` atomically and return ``(af_count, an_count)``.

    Duplicate ``(chrom, pos, ref, alt)`` AF rows (for example, an SNV emitted
    both directly and from a trimmed overlapping multi-allelic block) combine
    via monotone non-null ``MAX`` so an ``AC0`` or zero-AF duplicate never
    overwrites a common allele frequency. Duplicate ``(chrom, pos, ref)``
    ``site_an`` rows likewise combine via ``MAX(an)``, so a single above-floor
    record qualifies the site for absence pruning.
    """
    with owned_staging(db_path) as tmp_path:
        with contextlib.closing(sqlite3.connect(tmp_path)) as conn:
            conn.executescript(GWAS_GENOME_AF_SCHEMA)
            af_sql = (
                "INSERT INTO gwas_genome_af "
                "(chrom, pos, ref, alt, af, af_grpmax, max_group_af) "
                "VALUES (?, ?, ?, ?, ?, ?, ?) "
                "ON CONFLICT(chrom, pos, ref, alt) DO UPDATE SET "
                "af = COALESCE(MAX(gwas_genome_af.af, excluded.af), "
                "gwas_genome_af.af, excluded.af), "
                "af_grpmax = COALESCE(MAX(gwas_genome_af.af_grpmax, excluded.af_grpmax), "
                "gwas_genome_af.af_grpmax, excluded.af_grpmax), "
                "max_group_af = COALESCE("
                "MAX(gwas_genome_af.max_group_af, excluded.max_group_af), "
                "gwas_genome_af.max_group_af, excluded.max_group_af)"
            )
            an_sql = (
                "INSERT INTO site_an (chrom, pos, ref, an) VALUES (?, ?, ?, ?) "
                "ON CONFLICT(chrom, pos, ref) DO UPDATE SET an = MAX(site_an.an, excluded.an)"
            )

            af_batch: list[
                tuple[str, int, str, str, float | None, float | None, float | None]
            ] = []
            poisoned_max_group: set[tuple[str, int, str, str]] = set()
            for chrom, pos, ref, alt, af, af_grpmax, max_group_af in af_rows:
                clean_af = _valid_freq(af)
                clean_grpmax = _valid_freq(af_grpmax)
                clean_max: float | None
                if max_group_af is not None and _valid_freq(max_group_af) is None:
                    # Explicit malformed/NaN marker from builder or caller: poison key
                    # so no duplicate row can supply a lower/zero max_group_af.
                    poisoned_max_group.add((chrom, pos, ref, alt))
                    clean_max = None
                elif max_group_af is None and (clean_af is not None or clean_grpmax is not None):
                    # A valid row with an AF always carries a non-NULL max_group_af;
                    # NULL max_group_af alongside a valid AF marks malformed group AFs.
                    poisoned_max_group.add((chrom, pos, ref, alt))
                    clean_max = None
                else:
                    clean_max = _valid_freq(max_group_af)
                af_batch.append((chrom, pos, ref, alt, clean_af, clean_grpmax, clean_max))
                if len(af_batch) >= _BATCH_SIZE:
                    conn.executemany(af_sql, af_batch)
                    af_batch.clear()
            if af_batch:
                conn.executemany(af_sql, af_batch)

            if poisoned_max_group:
                poison_sql = (
                    "UPDATE gwas_genome_af SET max_group_af = NULL "
                    "WHERE chrom = ? AND pos = ? AND ref = ? AND alt = ?"
                )
                poison_list = sorted(poisoned_max_group)
                for i in range(0, len(poison_list), _BATCH_SIZE):
                    conn.executemany(poison_sql, poison_list[i : i + _BATCH_SIZE])

            an_batch: list[tuple[str, int, str, int]] = []
            for an_row in an_rows:
                an_batch.append(an_row)
                if len(an_batch) >= _BATCH_SIZE:
                    conn.executemany(an_sql, an_batch)
                    an_batch.clear()
            if an_batch:
                conn.executemany(an_sql, an_batch)

            an_count = int(conn.execute("SELECT COUNT(*) FROM site_an").fetchone()[0])
            exact_af_count = int(conn.execute("SELECT COUNT(*) FROM gwas_genome_af").fetchone()[0])
            conn.execute(
                "INSERT OR REPLACE INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, "
                "remote_signal, local_version_tag) VALUES (?, ?, ?, ?, ?, ?, ?)",
                (
                    GWAS_GENOME_AF_RECORD_NAME,
                    source_url,
                    version,
                    downloaded_at,
                    exact_af_count,
                    remote_signal,
                    SCHEMA_TAG,
                ),
            )
            conn.commit()
            conn.execute("VACUUM")
        publish_cache(tmp_path, db_path)
    return exact_af_count, an_count
