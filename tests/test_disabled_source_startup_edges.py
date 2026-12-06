"""Disabled caches cannot change startup writes or whether a report can run."""

import contextlib
import sqlite3

import pytest
from click.testing import CliRunner
from test_disabled_source_reports import CHOICES, _configure, _floors, _prepare

from allelix.annotators import get_annotators
from allelix.cli import main

COMMANDS = ("analyze", "methylation", "pharmacogenomics")


def _caches(data, source):
    return sorted(data.glob("clinvar.*.sqlite" if source == "clinvar" else source + ".sqlite"))


def _offline(monkeypatch, data):
    for annotator in get_annotators(data):
        monkeypatch.setattr(type(annotator), "fetch_remote_signal", lambda self: None)


def _args(command, path, data, output, options, *, no_update=False):
    return [
        command,
        str(path),
        "--data-dir",
        str(data),
        "--build",
        "grch38",
        "--output",
        str(output),
        *_floors(command),
        *options,
        *(["--no-update"] if no_update else []),
    ]


@pytest.mark.parametrize("command", COMMANDS)
@pytest.mark.parametrize("source,method", CHOICES)
def test_report_startup_leaves_switched_off_wal_caches_untouched(
    tmp_path, monkeypatch, command, source, method
):
    data, path = _prepare(tmp_path, "GRCh38")
    options = _configure(data, source, method, command=command)
    caches = _caches(data, source)
    assert caches
    for cache in caches:
        with contextlib.closing(sqlite3.connect(cache)) as conn:
            assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"
    before = {p.name: p.read_bytes() for p in caches}
    assert all(raw[18:20] == b"\x02\x02" for raw in before.values())
    _offline(monkeypatch, data)
    output = tmp_path / "report.json"
    result = CliRunner().invoke(main, _args(command, path, data, output, options))
    assert result.exit_code == 0, (result.output, result.exception)
    assert output.exists()
    assert {p.name: p.read_bytes() for p in caches} == before
    assert not any(p.name + ": converted" in result.output for p in caches)


@pytest.mark.parametrize("command", COMMANDS)
@pytest.mark.parametrize("source,method", CHOICES)
def test_only_a_switched_off_cache_cannot_make_the_report_runnable(
    tmp_path, command, source, method
):
    data, path = _prepare(tmp_path, "GRCh38")
    options = _configure(data, source, method, command=command)
    kept = _caches(data, source)
    assert kept
    for cache in data.glob("*.sqlite"):
        if cache not in kept:
            cache.rename(cache.with_suffix(".parked"))
    output = tmp_path / "report.json"
    args = _args(command, path, data, output, options, no_update=True)
    present = CliRunner().invoke(main, args)
    present_written = output.exists()
    if output.exists():
        output.unlink()
    for cache in kept:
        cache.rename(cache.with_suffix(".parked"))
    absent = CliRunner().invoke(main, args)
    assert absent.exit_code == 1, (absent.output, absent.exception)
    assert not output.exists()
    assert (present.exit_code, present_written) == (absent.exit_code, output.exists()), (
        present.output,
        present.exception,
    )
    assert present.output == absent.output


@pytest.mark.parametrize("command", COMMANDS)
def test_an_enabled_wal_cache_is_still_prepared(tmp_path, monkeypatch, command):
    data, path = _prepare(tmp_path, "GRCh38")
    _configure(data)
    cache = data / "gnomad.sqlite"
    with contextlib.closing(sqlite3.connect(cache)) as conn:
        assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"
    assert cache.read_bytes()[18:20] == b"\x02\x02"
    _offline(monkeypatch, data)
    result = CliRunner().invoke(main, _args(command, path, data, tmp_path / "report.json", ()))
    assert result.exit_code == 0, (result.output, result.exception)
    assert cache.read_bytes()[18:20] == b"\x01\x01"
    assert "gnomad.sqlite: converted" in result.output


def test_prepare_caches_leaves_disabled_transcripts_and_unrelated_sqlite_untouched(
    tmp_path, monkeypatch
):
    """Automatic WAL conversion touches only eligible active Allelix caches."""
    data, path = _prepare(tmp_path, "GRCh38")
    (data / "config.toml").write_text("[sources]\ntranscripts = false\n", encoding="utf-8")

    # WAL-mode transcript caches and an unrelated user SQLite file beside an active WAL cache.
    untouched_paths = [
        data / "transcripts.GRCh38.sqlite",
        data / "transcript_windows.GRCh38.sqlite",
        data / "transcripts.GRCh37.sqlite",
        data / "transcript_windows.GRCh37.sqlite",
        data / "unrelated_user.sqlite",
    ]
    for db in untouched_paths:
        with contextlib.closing(sqlite3.connect(db)) as conn:
            assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"
            conn.execute("CREATE TABLE t (x INT)")
            conn.commit()
    active_cache = data / "gnomad.sqlite"
    with contextlib.closing(sqlite3.connect(active_cache)) as conn:
        assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"

    before_untouched = {p.name: p.read_bytes() for p in untouched_paths}
    assert all(raw[18:20] == b"\x02\x02" for raw in before_untouched.values())

    _offline(monkeypatch, data)
    output = tmp_path / "report.json"
    result = CliRunner().invoke(main, _args("analyze", path, data, output, ()))
    assert result.exit_code == 0, (result.output, result.exception)
    assert active_cache.read_bytes()[18:20] == b"\x01\x01"
    assert {p.name: p.read_bytes() for p in untouched_paths} == before_untouched
    for p in untouched_paths:
        assert f"{p.name}: converted" not in result.output


def test_prepare_caches_all_sources_switched_off_leaves_legacy_clinvar_untouched(tmp_path):
    """With every source switched off, _prepare_caches converts nothing."""
    from allelix.cli import _helpers

    data = tmp_path / "data"
    data.mkdir()
    paths = [
        data / "clinvar.sqlite",
        data / "transcripts.GRCh38.sqlite",
        data / "unrelated_user.sqlite",
    ]
    for db in paths:
        with contextlib.closing(sqlite3.connect(db)) as conn:
            assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"
            conn.execute("CREATE TABLE t (x INT)")
            conn.commit()
    before = {p.name: p.read_bytes() for p in paths}
    registry = get_annotators(data)
    _helpers._prepare_caches([], data, switched_off=registry, convert_all_owned=False)
    assert {p.name: p.read_bytes() for p in paths} == before


def test_db_update_only_clinvar_still_converts_other_owned_wal_caches(tmp_path, monkeypatch):
    """Explicit db update --only clinvar still converts other owned WAL caches (ADR-0067)."""
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.cli import db as db_mod

    data, _path = _prepare(tmp_path, "GRCh38")
    gnomad_db = data / "gnomad.sqlite"
    unrelated_db = data / "unrelated_user.sqlite"
    for db in (gnomad_db, unrelated_db):
        with contextlib.closing(sqlite3.connect(db)) as conn:
            assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"
            conn.execute("CREATE TABLE IF NOT EXISTS keep_t (x INT)")
            conn.commit()
    unrelated_before = unrelated_db.read_bytes()
    assert gnomad_db.read_bytes()[18:20] == b"\x02\x02"
    assert unrelated_before[18:20] == b"\x02\x02"

    monkeypatch.setattr(ClinVarAnnotator, "fetch_remote_signal", lambda self: None)
    monkeypatch.setattr(db_mod, "_print_source_skips", lambda _a: None)
    res = CliRunner().invoke(main, ["db", "update", "--only", "clinvar", "--data-dir", str(data)])
    assert res.exit_code == 0, res.output
    assert gnomad_db.read_bytes()[18:20] == b"\x01\x01"
    assert unrelated_db.read_bytes() == unrelated_before


def test_db_update_only_clinvar_survives_inaccessible_peer_symlink(
    tmp_path, monkeypatch, require_unreadable_files
):
    """An owned symlink in an unsearchable dir must not abort WAL conversion of other caches."""
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.cli import db as db_mod

    data, _path = _prepare(tmp_path, "GRCh38")
    gnomad_db = data / "gnomad.sqlite"
    with contextlib.closing(sqlite3.connect(gnomad_db)) as conn:
        assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"
        conn.execute("CREATE TABLE IF NOT EXISTS keep_t (x INT)")
        conn.commit()
    assert gnomad_db.read_bytes()[18:20] == b"\x02\x02"

    locked_dir = tmp_path / "locked_peer"
    locked_dir.mkdir()
    locked_target = locked_dir / "alphamissense.sqlite"
    locked_target.write_bytes(b"placeholder")
    peer_link = data / "alphamissense.sqlite"
    peer_link.unlink(missing_ok=True)
    peer_link.symlink_to(locked_target)

    monkeypatch.setattr(ClinVarAnnotator, "fetch_remote_signal", lambda self: None)
    monkeypatch.setattr(db_mod, "_print_source_skips", lambda _a: None)
    locked_dir.chmod(0o000)
    try:
        res = CliRunner().invoke(
            main, ["db", "update", "--only", "clinvar", "--data-dir", str(data)]
        )
        assert res.exit_code == 0, res.output
        assert gnomad_db.read_bytes()[18:20] == b"\x01\x01"
    finally:
        locked_dir.chmod(0o700)
