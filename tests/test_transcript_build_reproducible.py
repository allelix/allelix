"""Published cache bytes depend on their source date, never the machine's clock."""

import contextlib
import datetime
import importlib.util
import inspect
import sqlite3
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest


def _builder():

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "transcript_build_under_test", root / "scripts/build_transcript_cache.py"
    )
    assert spec is not None and spec.loader is not None
    builder = importlib.util.module_from_spec(spec)
    original_path = sys.path[:]
    try:
        spec.loader.exec_module(builder)
    finally:
        sys.path[:] = original_path
    return builder


def _stamp(builder, conn, source_date):
    args = (conn, "transcripts", "fixed synthetic input", 0, "synthetic")
    # Exercise the pre-source-date implementation as a behavioral baseline,
    # rather than failing merely because its signature had five arguments.
    if "date" in inspect.signature(builder._stamp).parameters:
        builder._stamp(*args, source_date)
    else:
        builder._stamp(*args)


def test_transcript_cache_stamp_does_not_change_identical_builds_by_wall_clock(
    tmp_path, monkeypatch
):
    from allelix.databases.schema import TRANSCRIPT_SCHEMA

    builder = _builder()
    artifacts, stamps = [], []
    for day in (20, 21):

        class Clock(datetime.datetime):
            @classmethod
            def now(cls, tz=None, *, day=day):
                return datetime.datetime(2026, 11, day, 12, tzinfo=tz)

        monkeypatch.setattr(
            builder,
            "_dt",
            SimpleNamespace(datetime=Clock, date=datetime.date, UTC=datetime.UTC),
            raising=False,
        )
        path = tmp_path / f"day-{day}.sqlite"
        with contextlib.closing(sqlite3.connect(path)) as conn, conn:
            conn.executescript(TRANSCRIPT_SCHEMA)
            _stamp(builder, conn, "2025-10-01")
            stamps.append(
                conn.execute("SELECT downloaded_at FROM database_versions").fetchone()[0]
            )
        digest = builder._finish(path, True)
        artifacts.append(
            (path.read_bytes(), path.with_name(path.name + ".gz").read_bytes(), digest)
        )
    assert artifacts[0][0] == artifacts[1][0], "The wall clock changed the SQLite artifact"
    assert artifacts[0][1] == artifacts[1][1], "The wall clock changed the compressed artifact"
    assert artifacts[0][2] == artifacts[1][2], (
        "Identical source inputs need identical pinned hashes"
    )
    assert stamps == ["2025-10-01", "2025-10-01"]


@pytest.mark.parametrize("source_date", ["20261120", "2026-W47-5", "2026-11-31", "not-a-date", ""])
def test_source_date_refuses_invalid_or_non_calendar_date_spelling(tmp_path, source_date):
    from allelix.databases.schema import TRANSCRIPT_SCHEMA

    builder = _builder()
    with contextlib.closing(sqlite3.connect(tmp_path / "cache.sqlite")) as conn, conn:
        conn.executescript(TRANSCRIPT_SCHEMA)
        with pytest.raises(ValueError):
            _stamp(builder, conn, source_date)
        assert conn.execute("SELECT count(*) FROM database_versions").fetchone()[0] == 0


def test_requested_source_date_is_recorded_without_substitution(tmp_path):
    from allelix.databases.schema import TRANSCRIPT_SCHEMA

    builder = _builder()
    for source_date in ("2024-02-29", "2025-10-01"):
        with contextlib.closing(sqlite3.connect(tmp_path / f"{source_date}.sqlite")) as conn, conn:
            conn.executescript(TRANSCRIPT_SCHEMA)
            _stamp(builder, conn, source_date)
            assert conn.execute("SELECT downloaded_at FROM database_versions").fetchone() == (
                source_date,
            )
