# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for VCF parsing and SQLite cache loading."""

from __future__ import annotations

import contextlib
import sqlite3
from typing import TYPE_CHECKING

from allelix.databases.manager import (
    get_database_info,
    update_remote_signal,
)

if TYPE_CHECKING:
    from pathlib import Path


class TestGetDatabaseInfo:
    def test_missing_file_returns_none(self, tmp_path: Path):
        assert get_database_info(tmp_path / "nope.sqlite", "clinvar") is None

    def test_unknown_database_returns_none(self, tmp_path: Path):
        """A populated cache returns None for a name that isn't stored."""
        db = tmp_path / "clinvar.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(
                "CREATE TABLE database_versions ("
                "name TEXT PRIMARY KEY, source_url TEXT NOT NULL, "
                "version TEXT, downloaded_at TEXT NOT NULL, "
                "record_count INTEGER NOT NULL, remote_signal TEXT, "
                "local_version_tag TEXT);"
            )
            conn.execute(
                "INSERT INTO database_versions VALUES (?, ?, ?, ?, ?, ?, ?)",
                ("clinvar", "url", "20260101", "2026-06-01", 100, "md5:x", "iv:3"),
            )
            conn.commit()
        assert get_database_info(db, "pharmgkb") is None

    def test_garbage_file_returns_none(self, tmp_path: Path):
        f = tmp_path / "garbage.sqlite"
        f.write_text("not a database", encoding="utf-8")
        assert get_database_info(f, "clinvar") is None

    def test_legacy_v041_schema_returns_none(self, tmp_path: Path):
        """A v0.4.1 cache lacks remote_signal and local_version_tag and returns None."""
        db = tmp_path / "legacy.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(
                """
                CREATE TABLE database_versions (
                    name TEXT PRIMARY KEY,
                    source_url TEXT NOT NULL,
                    version TEXT,
                    downloaded_at TEXT NOT NULL,
                    record_count INTEGER NOT NULL
                );
                """
            )
            conn.execute(
                "INSERT INTO database_versions VALUES (?, ?, ?, ?, ?)",
                ("clinvar", "old://url", "20240101", "2024-01-01T00:00:00", 100),
            )
            conn.commit()

        assert get_database_info(db, "clinvar") is None

    def test_pre_v150_schema_returns_none_without_changing_the_file(self, tmp_path: Path):
        """A pre-v1.5.0 cache without local_version_tag returns None read-only (ADR-0048)."""
        db = tmp_path / "pre150.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(
                """
                CREATE TABLE database_versions (
                    name TEXT PRIMARY KEY,
                    source_url TEXT NOT NULL,
                    version TEXT,
                    downloaded_at TEXT NOT NULL,
                    record_count INTEGER NOT NULL,
                    remote_signal TEXT
                );
                """
            )
            conn.execute(
                "INSERT INTO database_versions VALUES (?, ?, ?, ?, ?, ?)",
                ("gnomad", "hf://url", "4.1", "2026-01-01T00:00:00", 16000000, "etag:abc"),
            )
            conn.commit()

        assert get_database_info(db, "gnomad") is None

        with contextlib.closing(sqlite3.connect(db)) as conn:
            cols = {row[1] for row in conn.execute("PRAGMA table_info(database_versions)")}
            assert "local_version_tag" not in cols

    def test_v041_schema_unknown_name_returns_none(self, tmp_path: Path):
        """4-column fallback returns None when the row doesn't match."""
        db = tmp_path / "legacy.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(
                "CREATE TABLE database_versions ("
                "name TEXT PRIMARY KEY, source_url TEXT NOT NULL, "
                "version TEXT, downloaded_at TEXT NOT NULL, "
                "record_count INTEGER NOT NULL);"
            )
            conn.execute(
                "INSERT INTO database_versions VALUES (?, ?, ?, ?, ?)",
                ("clinvar", "url", "20240101", "2024-01-01", 100),
            )
            conn.commit()
        assert get_database_info(db, "missing_name") is None

    def test_pre_v150_unknown_name_returns_none(self, tmp_path: Path):
        """5-column fallback returns None when the row doesn't match."""
        db = tmp_path / "pre150.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(
                "CREATE TABLE database_versions ("
                "name TEXT PRIMARY KEY, source_url TEXT NOT NULL, "
                "version TEXT, downloaded_at TEXT NOT NULL, "
                "record_count INTEGER NOT NULL, remote_signal TEXT);"
            )
            conn.execute(
                "INSERT INTO database_versions VALUES (?, ?, ?, ?, ?, ?)",
                ("clinvar", "url", "20240101", "2024-01-01", 100, "etag:x"),
            )
            conn.commit()
        assert get_database_info(db, "missing_name") is None

    def test_pre_v150_five_column_clinvar_refresh_recovers_record_count_and_shrink_guard(
        self, tmp_path: Path
    ):
        """ADR-0053 shrink-guard reads record_count from a 5-column pre-v1.5.0 ClinVar cache
        so `db update` can rebuild it while still enforcing the relative shrink floor."""
        from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_db_filename
        from allelix.databases.manager import get_database_record_count

        db = tmp_path / clinvar_db_filename("GRCh37")
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(
                """
                CREATE TABLE clinvar_variants (rsid TEXT, chromosome TEXT, position INTEGER);
                INSERT INTO clinvar_variants VALUES ('rs1', '1', 100);
                CREATE TABLE database_versions (
                    name TEXT PRIMARY KEY,
                    source_url TEXT NOT NULL,
                    version TEXT,
                    downloaded_at TEXT NOT NULL,
                    record_count INTEGER NOT NULL
                );
                """
            )
            conn.execute(
                "INSERT INTO database_versions VALUES (?, ?, ?, ?, ?)",
                ("clinvar", "old://url", "20240101", "2024-01-01T00:00:00", 100),
            )
            conn.commit()

        # Analysis metadata stays strict (None); narrow refresh helper recovers count=100.
        assert get_database_info(db, "clinvar") is None
        assert get_database_record_count(db, "clinvar") == 100
        assert get_database_record_count(db, "missing_name") is None
        assert get_database_record_count(tmp_path / "does_not_exist.sqlite", "clinvar") is None
        bad_db = tmp_path / "corrupt.sqlite"
        bad_db.write_bytes(b"not-sqlite")
        assert get_database_record_count(bad_db, "clinvar") is None
        non_int_db = tmp_path / "non_int.sqlite"
        with contextlib.closing(sqlite3.connect(non_int_db)) as conn:
            conn.execute(
                "CREATE TABLE database_versions (name TEXT PRIMARY KEY, record_count TEXT)"
            )
            conn.execute("INSERT INTO database_versions VALUES ('clinvar', 'not-an-int')")
            conn.commit()
        assert get_database_record_count(non_int_db, "clinvar") is None
        wal_db = tmp_path / "wal.sqlite"
        with contextlib.closing(sqlite3.connect(wal_db)) as conn:
            conn.execute("PRAGMA journal_mode=WAL")
            conn.execute(
                "CREATE TABLE database_versions (name TEXT PRIMARY KEY, record_count INTEGER)"
            )
            conn.execute("INSERT INTO database_versions VALUES ('clinvar', 50)")
            conn.commit()
        assert get_database_record_count(wal_db, "clinvar") is None
        with ClinVarAnnotator(tmp_path, builds=("GRCh37",)) as cv:
            assert cv._previous_record_count("GRCh37") == 100


class TestUpdateRemoteSignal:
    """2.6.0: a signal kept for unchanged content lands only on that content."""

    def _cache(self, path: Path) -> Path:
        with contextlib.closing(sqlite3.connect(path)) as conn:
            conn.execute(
                "CREATE TABLE database_versions (name TEXT PRIMARY KEY, "
                "remote_signal TEXT, content_hash TEXT)"
            )
            conn.execute("INSERT INTO database_versions VALUES ('pharmgkb', 'old', 'sha256:a')")
            conn.commit()
        return path

    def _signal(self, path: Path) -> str:
        with contextlib.closing(sqlite3.connect(path)) as conn:
            return conn.execute("SELECT remote_signal FROM database_versions").fetchone()[0]

    def test_stored_while_the_cache_holds_the_checked_content(self, tmp_path: Path):
        db = self._cache(tmp_path / "c.sqlite")
        assert update_remote_signal(db, "pharmgkb", "new", content_hash="sha256:a") is True
        assert self._signal(db) == "new"

    def test_not_stored_on_other_content(self, tmp_path: Path):
        db = self._cache(tmp_path / "c.sqlite")
        assert update_remote_signal(db, "pharmgkb", "new", content_hash="sha256:b") is False
        assert self._signal(db) == "old"

    def test_unconditional_without_a_hash(self, tmp_path: Path):
        db = self._cache(tmp_path / "c.sqlite")
        assert update_remote_signal(db, "pharmgkb", "new") is True
        assert self._signal(db) == "new"
