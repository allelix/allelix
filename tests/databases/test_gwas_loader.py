# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for the GWAS Catalog SQLite loader."""

from __future__ import annotations

import contextlib
import sqlite3
from typing import TYPE_CHECKING

import pytest

from allelix.annotators.gwas import GWASCatalogAnnotator
from allelix.databases import gwas_loader
from allelix.databases.gwas_loader import (
    _CATEGORIZER_VERSION,
    classify_gwas_trait,
    load_gwas_tsv,
)
from allelix.databases.schema import GWAS_SCHEMA

if TYPE_CHECKING:
    from pathlib import Path


class TestBatchedInsert:
    """Exercise the batch-flush path in load_gwas_tsv."""

    def test_batched_insert_flushes(
        self, tmp_path: Path, mock_gwas_tsv: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(gwas_loader, "INSERT_BATCH_SIZE", 3)
        executemany_by_table: dict[str, list[int]] = {}
        real_connect = sqlite3.connect

        class _SpyConn:
            def __init__(self, real: sqlite3.Connection) -> None:
                self._real = real

            def executemany(self, sql: str, seq: list) -> sqlite3.Cursor:
                seq_list = list(seq)
                table = "votes" if "gwas_direction_votes" in sql else "associations"
                executemany_by_table.setdefault(table, []).append(len(seq_list))
                return self._real.executemany(sql, seq_list)

            def __getattr__(self, name: str) -> object:
                return getattr(self._real, name)

        def spying_connect(*args: object, **kwargs: object) -> _SpyConn:
            return _SpyConn(real_connect(*args, **kwargs))

        monkeypatch.setattr(sqlite3, "connect", spying_connect)

        db = tmp_path / "gwas.sqlite"
        count = load_gwas_tsv(mock_gwas_tsv, db, source_url="test://batch")
        assert count == 8
        # 8 association records / batch_size 3 = 2 full batches + 1 remainder;
        # direction votes likewise flush in chunks of batch_size 3.
        assert executemany_by_table["associations"] == [3, 3, 2]
        assert executemany_by_table["votes"] == [3, 3, 1]


class TestClassifierDiseaseTrait:
    """classify_gwas_trait uses DISEASE/TRAIT when MAPPED_TRAIT is empty."""

    def test_uses_disease_trait_when_mapped_trait_empty(self) -> None:
        assert (
            classify_gwas_trait(
                mapped_trait="",
                mapped_trait_uri="http://purl.obolibrary.org/obo/HP_0000924",
                disease_trait="Impedance of whole body (UKB data field 23106)",
            )
            == "body_measurement"
        )

    def test_uses_disease_trait_for_arm_impedance(self) -> None:
        assert (
            classify_gwas_trait(
                "",
                "http://purl.obolibrary.org/obo/HP_0000924",
                disease_trait="Impedance of arm left (UKB data field 23110)",
            )
            == "body_measurement"
        )
        assert (
            classify_gwas_trait(
                "",
                "http://purl.obolibrary.org/obo/HP_0000924",
                disease_trait="Impedance of arm right (UKB data field 23109)",
            )
            == "body_measurement"
        )

    def test_uses_mapped_trait_when_disease_trait_empty(self) -> None:
        assert (
            classify_gwas_trait(
                mapped_trait="Whole body water mass",
                mapped_trait_uri="",
            )
            == "body_measurement"
        )


class TestSchemaIsCurrentEdge:
    """GWASCatalogAnnotator.cache_status() defensive branches."""

    def test_missing_file_returns_false(self, tmp_path: Path) -> None:
        with GWASCatalogAnnotator(tmp_path) as ann:
            assert not ann.cache_status().ready

    def test_empty_db_returns_false(self, tmp_path: Path) -> None:
        db = tmp_path / "gwas.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(GWAS_SCHEMA)
        with GWASCatalogAnnotator(tmp_path) as ann:
            assert not ann.cache_status().ready

    def test_missing_gwas_table_returns_false(self, tmp_path: Path) -> None:
        db = tmp_path / "gwas.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript("""
                CREATE TABLE database_versions (
                    name TEXT PRIMARY KEY,
                    source_url TEXT NOT NULL,
                    version TEXT,
                    downloaded_at TEXT NOT NULL,
                    record_count INTEGER NOT NULL,
                    remote_signal TEXT,
                    local_version_tag TEXT
                );
            """)
            conn.execute(
                "INSERT INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, "
                "remote_signal, local_version_tag) "
                "VALUES ('gwas', 'http://x', '2026', '2026-01-01T00:00:00Z', "
                "0, 'etag:abc', ?)",
                (f"cv:{_CATEGORIZER_VERSION}",),
            )
            conn.commit()
        with GWASCatalogAnnotator(tmp_path) as ann:
            assert not ann.cache_status().ready


class TestCategorizerVersion:
    """_CATEGORIZER_VERSION marker in local_version_tag for cache invalidation."""

    def test_schema_is_current_rejects_cache_without_cv_tag(self, tmp_path: Path) -> None:
        db = tmp_path / "gwas.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(GWAS_SCHEMA)
            conn.execute(
                "INSERT INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, "
                "remote_signal, local_version_tag) "
                "VALUES ('gwas', 'http://x', '2026-05-19', "
                "'2026-05-19T00:00:00Z', 0, 'etag:abc', NULL)",
            )
            conn.commit()
        with GWASCatalogAnnotator(tmp_path) as ann:
            assert not ann.cache_status().ready

    def test_schema_is_current_accepts_matching_cv_tag(self, tmp_path: Path) -> None:
        db = tmp_path / "gwas.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(GWAS_SCHEMA)
            conn.execute(
                "INSERT INTO gwas_associations "
                "(rsid, risk_allele, trait, p_value, study_accession) "
                "VALUES ('rs1', 'A', 'Height', 1e-10, 'GCST1')"
            )
            conn.execute(
                "INSERT INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, "
                "remote_signal, local_version_tag) "
                "VALUES ('gwas', 'http://x', '2026-05-19', "
                "'2026-05-19T00:00:00Z', 1, 'etag:abc', ?)",
                (f"cv:{_CATEGORIZER_VERSION}",),
            )
            conn.commit()
        with GWASCatalogAnnotator(tmp_path) as ann:
            assert ann.cache_status().ready

    def test_schema_is_current_rejects_old_cv_tag(self, tmp_path: Path) -> None:
        db = tmp_path / "gwas.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(GWAS_SCHEMA)
            conn.execute(
                "INSERT INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, "
                "remote_signal, local_version_tag) "
                "VALUES ('gwas', 'http://x', '2026-05-19', "
                "'2026-05-19T00:00:00Z', 0, 'etag:abc', 'cv:1')",
            )
            conn.commit()
        with GWASCatalogAnnotator(tmp_path) as ann:
            assert not ann.cache_status().ready

    def test_load_stamps_categorizer_version(self, tmp_path: Path, mock_gwas_tsv: Path) -> None:
        db = tmp_path / "gwas.sqlite"
        load_gwas_tsv(mock_gwas_tsv, db, source_url="test://cv", remote_signal="etag:xyz")
        with contextlib.closing(sqlite3.connect(db)) as conn:
            row = conn.execute(
                "SELECT remote_signal, local_version_tag FROM database_versions WHERE name='gwas'"
            ).fetchone()
        assert row is not None
        assert row[0] == "etag:xyz"
        assert row[1] == f"cv:{_CATEGORIZER_VERSION}"


class TestMinRowsFloor:
    """The post-load row-count sanity gate catches mid-stream truncation.

    Production callers pass ``min_rows=GWAS_MIN_ROWS``. A truncated download
    (chunked transfer without Content-Length, connection drop mid-stream)
    produces a parseable-but-short TSV that previously committed silently
    to the cache. The floor check raises before ``os.replace`` so the cache
    isn't overwritten with the short file.
    """

    def test_below_floor_raises_and_keeps_cache_clean(self, mock_gwas_tsv, tmp_path) -> None:
        from allelix.databases.gwas_loader import load_gwas_tsv

        db = tmp_path / "gwas.sqlite"
        # Mock fixture has a handful of rows; set min_rows above that.
        with pytest.raises(OSError, match="rows ingested"):
            load_gwas_tsv(mock_gwas_tsv, db, source_url="test://truncated", min_rows=999_999)
        # tmp_path cleaned, real db not created
        assert not db.exists()
        # No staging file of this load is left (``owned_staging``).
        assert not list(tmp_path.glob(".gwas.sqlite.*"))

    def test_default_min_rows_zero_loads_small_fixtures(self, mock_gwas_tsv, tmp_path) -> None:
        """Default ``min_rows=0`` lets test fixtures load regardless of size."""
        from allelix.databases.gwas_loader import load_gwas_tsv

        db = tmp_path / "gwas.sqlite"
        count = load_gwas_tsv(mock_gwas_tsv, db, source_url="test://small")
        assert count > 0
        assert db.exists()

    def test_at_or_above_floor_succeeds(self, mock_gwas_tsv, tmp_path) -> None:
        """``min_rows`` ≤ actual count → load completes."""
        from allelix.databases.gwas_loader import load_gwas_tsv

        db = tmp_path / "gwas.sqlite"
        # Pick a floor at 1 — the mock fixture has more than that.
        count = load_gwas_tsv(mock_gwas_tsv, db, source_url="test://at-floor", min_rows=1)
        assert count >= 1
        assert db.exists()


class TestPvalueMlog:
    """Extreme GWAS p-values (< 1e-308) are preserved in -log10(p) space without 0.0 underflow."""

    @pytest.mark.parametrize(
        ("p_raw", "mlog_raw", "expect_p", "expect_mlog"),
        [
            ("2E-15", "14.69897", 2e-15, 14.69897),
            ("2E-15", "", 2e-15, 14.698970004336019),
            ("1E-308", "308", 1e-308, 308.0),
            ("1E-309", "309", None, 309.0),
            ("5E-500", "499.30103", None, 499.30103),
            ("5E-500", "", None, 499.301029995664),
            ("0", "350.5", None, 350.5),
            ("0", "", None, None),
            ("", "8.0", 1e-8, 8.0),
            ("", "400.0", None, 400.0),
            ("NR", "NR", None, None),
            ("nan", "inf", None, None),
            ("-1e-5", "-3.0", None, None),
        ],
    )
    def test_parse_gwas_pvalues(
        self,
        p_raw: str,
        mlog_raw: str,
        expect_p: float | None,
        expect_mlog: float | None,
    ) -> None:
        from allelix.databases.gwas_loader import _parse_gwas_pvalues

        p_val, mlog = _parse_gwas_pvalues(p_raw, mlog_raw)
        if expect_p is None:
            assert p_val is None
        else:
            assert p_val == pytest.approx(expect_p, rel=1e-9)
        if expect_mlog is None:
            assert mlog is None
        else:
            assert mlog == pytest.approx(expect_mlog, rel=1e-9)

    def test_dedup_ranks_extreme_pvalues_by_mlog_and_persists_column(self, tmp_path: Path) -> None:
        """Two studies below 1e-308 (1E-400 vs 1E-500) rank by PVALUE_MLOG, never tying at 0.0."""
        from allelix.databases.gwas_loader import load_gwas_tsv

        header = (
            "SNPS\tDISEASE/TRAIT\tSTRONGEST SNP-RISK ALLELE\tP-VALUE\tPVALUE_MLOG\t"
            "OR or BETA\t95% CI (TEXT)\tMAPPED_GENE\tSTUDY ACCESSION\tPUBMEDID\t"
            "RISK ALLELE FREQUENCY\tCONTEXT\tMAPPED_TRAIT\tMAPPED_TRAIT_URI\n"
        )
        rows = (
            "rs123456\tLDL cholesterol\trs123456-A\t1E-400\t400.0\t1.5\t[1.3-1.7]\t"
            "APOE\tGCST0001\t111111\t0.2\tmissense\tLDL\thttp://example/1\n"
            "rs123456\tLDL cholesterol\trs123456-A\t5E-500\t499.30103\t1.8\t[1.5-2.1]\t"
            "APOE\tGCST0002\t222222\t0.2\tmissense\tLDL\thttp://example/1\n"
        )
        tsv = tmp_path / "gwas.tsv"
        tsv.write_text(header + rows, encoding="utf-8")
        db = tmp_path / "gwas.sqlite"
        assert load_gwas_tsv(tsv, db, source_url="test://mlog") == 1
        with GWASCatalogAnnotator(tmp_path) as ann:
            assert ann.cache_status().ready

        conn = sqlite3.connect(db)
        try:
            row = conn.execute(
                "SELECT p_value, pvalue_mlog, study_accession FROM gwas_associations "
                "WHERE rsid = 'rs123456'"
            ).fetchone()
        finally:
            conn.close()
        assert row is not None
        assert row[0] is None
        assert row[1] == pytest.approx(499.30103)
        assert row[2] == "GCST0002"
