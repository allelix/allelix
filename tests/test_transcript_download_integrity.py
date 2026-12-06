"""Pinned transcript and window downloads refuse changed bytes before publication.

The transport alone is replaced. Gzip, SQLite, hashing, publication and
readiness are exercised by the production implementation.
"""

import contextlib
import gzip
import hashlib
import importlib
import socket
import sqlite3
from pathlib import Path

import pytest

BUILDS = ("GRCh37", "GRCh38")
KINDS = ("transcripts", "transcript_windows")


def _api():
    loader = importlib.import_module("allelix.databases.transcript_loader")
    annotator = importlib.import_module("allelix.annotators.transcripts")
    return loader, annotator


def _new(annotator, data, build=None):
    return annotator.TranscriptAnnotator(data, build=build)


def _sha(payload):
    return hashlib.sha256(payload).hexdigest()


def _payloads(root, build, generation, *, transcripts=None, genome=None):
    from allelix.consequence.cache import write_transcripts, write_windows
    from allelix.consequence.model import Exon, Transcript
    from allelix.databases.schema import TRANSCRIPT_SCHEMA, TRANSCRIPT_WINDOWS_SCHEMA

    class Genome:
        def sequence(self, chrom, start, end):
            return "A" * (end - start + 1)

    tx = Transcript(
        "ENST00000888001.1",
        "ENSG00000888001.1",
        "SYNTHETIC",
        "1",
        1,
        (Exon(1, 100, 120),),
        refseq="NR_00888001.1",
        biotype="lncRNA",
    )
    root.mkdir(parents=True, exist_ok=True)
    out = {}
    for kind, schema in zip(KINDS, (TRANSCRIPT_SCHEMA, TRANSCRIPT_WINDOWS_SCHEMA), strict=True):
        path = root / f"{kind}.{build}.sqlite"
        with contextlib.closing(sqlite3.connect(path)) as conn, conn:
            conn.executescript(schema)
            if kind == "transcripts":
                count = write_transcripts(conn, transcripts if transcripts is not None else [tx])
            else:
                count = write_windows(
                    conn,
                    transcripts if transcripts is not None else [tx],
                    genome if genome is not None else Genome(),
                    10,
                )
                conn.execute(
                    "INSERT INTO source_files (name, url, sha256, size, release)"
                    " VALUES (?, '', ?, ?, ?)",
                    (
                        f"transcripts.{build}.sqlite.gz",
                        _sha(out["transcripts"]),
                        len(out["transcripts"]),
                        build,
                    ),
                )
            conn.execute(
                "INSERT INTO database_versions"
                " (name, source_url, version, downloaded_at, record_count, local_version_tag)"
                " VALUES (?, 'synthetic', ?, '2026-01-01', ?, 'sv:1')",
                (kind, generation, count),
            )
        payload = gzip.compress(path.read_bytes(), mtime=0)
        assert gzip.decompress(payload).startswith(b"SQLite format 3\0")
        out[kind] = payload
    return out


def _transport(monkeypatch, loader, annotator, payloads, build, requests):
    from allelix.databases import manager

    def no_network(*args, **kwargs):
        pytest.fail("The synthetic integrity test attempted an external connection")

    monkeypatch.setattr(socket.socket, "connect", no_network)
    urls = {}
    for kind, url_key, sha_key in (
        ("transcripts", "TRANSCRIPT_CACHE_URLS", "TRANSCRIPT_CACHE_SHA256"),
        ("transcript_windows", "WINDOW_CACHE_URLS", "WINDOW_CACHE_SHA256"),
    ):
        url = f"https://synthetic.invalid/immutable/{kind}.{build}.sqlite.gz"
        urls[url] = kind
        monkeypatch.setitem(getattr(loader, url_key), build, url)
        monkeypatch.setitem(getattr(loader, sha_key), build, _sha(payloads[kind]))

    def download(url, dest):
        assert url in urls, f"Unexpected source URL: {url}"
        dest = Path(dest)
        requests.append((urls[url], dest))
        dest.write_bytes(payloads[urls[url]])

    monkeypatch.setattr(annotator, "download", download)
    monkeypatch.setattr(manager, "download", download)


def _snapshot(root):
    return {p.relative_to(root).as_posix(): p.read_bytes() for p in root.rglob("*") if p.is_file()}


def _close(subject):
    subject.close()


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("wrong_kind", KINDS)
@pytest.mark.parametrize("existing", [False, True])
def test_wrong_compressed_digest_refuses_before_install_and_preserves_pair(
    tmp_path,
    monkeypatch,
    build,
    wrong_kind,
    existing,
):
    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    requests = []
    if existing:
        old = _payloads(tmp_path / "old-source", build, "old synthetic release")
        with monkeypatch.context() as patch:
            _transport(patch, loader, annotator, old, build, requests)
            subject = _new(annotator, data, build)
            try:
                subject.setup()
                assert subject.is_ready(), "The preservation control must start ready"
            finally:
                _close(subject)
    before = _snapshot(data)
    requests.clear()
    payloads = _payloads(tmp_path / "new-source", build, "new synthetic release")
    _transport(monkeypatch, loader, annotator, payloads, build, requests)
    pin = "TRANSCRIPT_CACHE_SHA256" if wrong_kind == "transcripts" else "WINDOW_CACHE_SHA256"
    wrong_sha = "0" * 64
    assert wrong_sha != _sha(payloads[wrong_kind])
    monkeypatch.setitem(getattr(loader, pin), build, wrong_sha)
    subject = _new(annotator, data, build)
    try:
        with pytest.raises(OSError) as exc:
            subject.setup()
        assert wrong_sha in str(exc.value), "The refusal must be the SHA check, not SQLite/gzip"
        assert _sha(payloads[wrong_kind]) in str(exc.value)
    finally:
        _close(subject)
    assert any(kind == wrong_kind for kind, _ in requests), "The bad download must be reached"
    assert _snapshot(data) == before, "A refused download changed or partly installed the pair"
    for _, path in requests:
        assert path.is_relative_to(data), "Downloads must stay in the owned data staging tree"
        assert not path.exists(), "The setup's download must be removed after refusal"


@pytest.mark.parametrize("build", BUILDS)
def test_same_valid_payload_with_matching_hash_installs_and_is_ready(tmp_path, monkeypatch, build):
    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = _payloads(tmp_path / "source", build, "synthetic release")
    requests = []
    _transport(monkeypatch, loader, annotator, payloads, build, requests)
    subject = _new(annotator, data, build)
    try:
        subject.setup()
        assert subject.is_ready()
        for kind in KINDS:
            path = data / f"{kind}.{build}.sqlite"
            with contextlib.closing(sqlite3.connect(f"{path.as_uri()}?mode=ro", uri=True)) as conn:
                stamps = conn.execute(
                    "SELECT remote_signal, local_version_tag FROM database_versions"
                ).fetchall()
                assert (f"sha256:{_sha(payloads[kind])}", "sv:1") in stamps
    finally:
        _close(subject)
    assert sorted(kind for kind, _ in requests) == sorted(KINDS)
    assert all(not path.exists() for _, path in requests)


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("empty_kind", KINDS)
def test_missing_digest_refuses_before_downloading(tmp_path, monkeypatch, build, empty_kind):
    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = _payloads(tmp_path / "source", build, "synthetic release")
    requests = []
    _transport(monkeypatch, loader, annotator, payloads, build, requests)
    pin = "TRANSCRIPT_CACHE_SHA256" if empty_kind == "transcripts" else "WINDOW_CACHE_SHA256"
    monkeypatch.setitem(getattr(loader, pin), build, "")
    subject = _new(annotator, data, build)
    try:
        with pytest.raises(RuntimeError, match="no published cache is pinned"):
            subject.setup()
    finally:
        _close(subject)
    assert not requests, "An incomplete pin set must be refused before download"
    assert not _snapshot(data)


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("damage", ["transcript_stamp", "window_stamp", "source_link", "schema"])
def test_ready_pair_rejects_a_changed_pin_stamp_source_link_or_schema(
    tmp_path, monkeypatch, build, damage
):
    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = _payloads(tmp_path / "source", build, "synthetic release")
    _transport(monkeypatch, loader, annotator, payloads, build, [])
    subject = _new(annotator, data, build)
    try:
        subject.setup()
        assert subject.is_ready(), "The readiness mutation needs a genuinely ready control"
    finally:
        _close(subject)
    kind = "transcripts" if damage in ("transcript_stamp", "schema") else "transcript_windows"
    with contextlib.closing(sqlite3.connect(data / f"{kind}.{build}.sqlite")) as conn, conn:
        if damage.endswith("stamp"):
            conn.execute("UPDATE database_versions SET remote_signal = ?", ("sha256:" + "f" * 64,))
        elif damage == "schema":
            conn.execute("UPDATE database_versions SET local_version_tag = 'sv:999'")
        else:
            changed = conn.execute(
                "UPDATE source_files SET sha256 = ? WHERE name = ?",
                ("f" * 64, f"transcripts.{build}.sqlite.gz"),
            ).rowcount
            assert changed == 1, "The fixture must exercise the transcript-to-window link"
    subject = _new(annotator, data, build)
    try:
        assert not subject.is_ready(), "An inconsistent installed pair must not be used"
        assert not subject.cache_status().ready
    finally:
        _close(subject)


def _both_transport(monkeypatch, loader, annotator, payloads, requests):
    urls = {}
    for build in ("GRCh38", "GRCh37"):
        for kind, url_key, sha_key in (
            ("transcripts", "TRANSCRIPT_CACHE_URLS", "TRANSCRIPT_CACHE_SHA256"),
            ("transcript_windows", "WINDOW_CACHE_URLS", "WINDOW_CACHE_SHA256"),
        ):
            url = f"https://synthetic.invalid/immutable/{kind}.{build}.sqlite.gz"
            urls[url] = (build, kind)
            monkeypatch.setitem(getattr(loader, url_key), build, url)
            monkeypatch.setitem(getattr(loader, sha_key), build, _sha(payloads[build][kind]))

    def download(url, dest):
        assert url in urls, f"Unexpected source URL: {url}"
        build, kind = urls[url]
        requests.append((build, kind, Path(dest)))
        Path(dest).write_bytes(payloads[build][kind])

    def no_network(*args, **kwargs):
        pytest.fail("The synthetic integrity test attempted an external connection")

    monkeypatch.setattr(socket.socket, "connect", no_network)
    monkeypatch.setattr(annotator, "download", download)


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize(
    "table_name",
    [
        "TRANSCRIPT_CACHE_URLS",
        "TRANSCRIPT_CACHE_SHA256",
        "WINDOW_CACHE_URLS",
        "WINDOW_CACHE_SHA256",
    ],
)
def test_unbound_setup_checks_all_pins_before_downloading(
    tmp_path, monkeypatch, build, table_name
):
    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = {b: _payloads(tmp_path / b, b, "synthetic release") for b in BUILDS}
    requests = []
    _both_transport(monkeypatch, loader, annotator, payloads, requests)
    monkeypatch.setitem(getattr(loader, table_name), build, "")
    subject = annotator.TranscriptAnnotator(data)
    try:
        with pytest.raises(RuntimeError, match="no published cache is pinned"):
            subject.setup()
    finally:
        _close(subject)
    assert not requests
    assert not _snapshot(data)


@pytest.mark.parametrize("wrong_kind", KINDS)
def test_later_build_hash_failure_preserves_its_pair_after_first_build_is_installed(
    tmp_path,
    monkeypatch,
    wrong_kind,
):
    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    old = {b: _payloads(tmp_path / "old" / b, b, "old synthetic release") for b in BUILDS}
    requests = []
    with monkeypatch.context() as patch:
        _both_transport(patch, loader, annotator, old, requests)
        subject = annotator.TranscriptAnnotator(data)
        try:
            subject.setup()
            assert all(subject.cache_status(b).ready for b in BUILDS)
        finally:
            _close(subject)
    before = _snapshot(data)
    new = {b: _payloads(tmp_path / "new" / b, b, "new synthetic release") for b in BUILDS}
    requests.clear()
    _both_transport(monkeypatch, loader, annotator, new, requests)
    pin = "TRANSCRIPT_CACHE_SHA256" if wrong_kind == "transcripts" else "WINDOW_CACHE_SHA256"
    monkeypatch.setitem(getattr(loader, pin), "GRCh37", "0" * 64)
    subject = annotator.TranscriptAnnotator(data)
    try:
        with pytest.raises(OSError, match="Integrity check failed"):
            subject.setup()
        assert subject.cache_status("GRCh38").ready
        assert subject.open("GRCh38") is not None
        assert not subject.cache_status("GRCh37").ready
        assert subject.open("GRCh37") is None
        assert subject.is_ready(), "An unbound reader is ready if at least one build is ready"
    finally:
        _close(subject)
    after = _snapshot(data)
    assert after.keys() == before.keys(), "No downloaded or staged file may remain"
    for kind in KINDS:
        old_build = f"{kind}.GRCh37.sqlite"
        assert after[old_build] == before[old_build], "The refused build's old pair must survive"
        new_build = f"{kind}.GRCh38.sqlite"
        assert after[new_build] != before[new_build], (
            "The verified earlier build must be installed"
        )
    assert any(build == "GRCh37" and kind == wrong_kind for build, kind, _ in requests)
    assert all(not path.exists() for _, _, path in requests)


def test_db_update_repairs_missing_grch37_without_redownloading_grch38(tmp_path, monkeypatch):
    """db update repairs a missing GRCh37 pair without re-downloading an already-ready GRCh38."""
    from click.testing import CliRunner

    from allelix.cli import db as db_mod
    from allelix.cli import main

    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = {b: _payloads(tmp_path / "src" / b, b, f"rel-{b}") for b in BUILDS}
    requests: list[tuple[str, str, Path]] = []
    _both_transport(monkeypatch, loader, annotator, payloads, requests)

    subject = annotator.TranscriptAnnotator(data)
    assert set(p.name for p in subject.setup_destinations()) == {
        "transcripts.GRCh38.sqlite",
        "transcript_windows.GRCh38.sqlite",
        "transcripts.GRCh37.sqlite",
        "transcript_windows.GRCh37.sqlite",
    }
    subject.setup()
    assert subject.cache_status().ready

    # Remove GRCh37 pair; GRCh38 remains healthy so single-build is_ready() stays True,
    # while cache_status() reports GRCh37 missing.
    (data / "transcripts.GRCh37.sqlite").unlink()
    (data / "transcript_windows.GRCh37.sqlite").unlink()
    assert subject.is_ready()
    assert subject.cache_status("GRCh38").ready
    assert not subject.cache_status("GRCh37").ready
    assert not subject.cache_status().ready

    requests.clear()
    monkeypatch.setattr(
        db_mod, "get_annotators", lambda resolved, **_kw: [annotator.TranscriptAnnotator(resolved)]
    )
    res = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res.exit_code == 0, res.output
    assert "already current" not in res.output
    assert {b for b, _k, _p in requests} == {"GRCh37"}
    assert subject.cache_status().ready

    # Ordinary db update now sees both builds ready and downloads nothing.
    requests.clear()
    res2 = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res2.exit_code == 0, res2.output
    assert "already current" in res2.output
    assert requests == []

    # --force refreshes both builds.
    requests.clear()
    res3 = CliRunner().invoke(main, ["db", "update", "--force", "--data-dir", str(data)])
    assert res3.exit_code == 0, res3.output
    assert {b for b, _k, _p in requests} == {"GRCh37", "GRCh38"}


def test_cache_status_prioritizes_wal_across_builds(tmp_path, monkeypatch):
    """Unbound cache_status() reports WAL on GRCh37 even when GRCh38 is ready or missing."""
    import contextlib
    import sqlite3

    from allelix.databases.cache_state import CacheState

    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = {b: _payloads(tmp_path / "src" / b, b, f"rel-{b}") for b in BUILDS}
    _both_transport(monkeypatch, loader, annotator, payloads, [])

    subject = annotator.TranscriptAnnotator(data)
    subject.setup()
    with contextlib.closing(sqlite3.connect(data / "transcripts.GRCh37.sqlite")) as conn:
        assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"

    assert subject.cache_status().state is CacheState.WAL
    assert subject.cache_status().path == data / "transcripts.GRCh37.sqlite"
    (data / "transcripts.GRCh38.sqlite").unlink()
    assert subject.cache_status().state is CacheState.WAL
    assert subject.cache_status().path == data / "transcripts.GRCh37.sqlite"


@pytest.mark.parametrize(
    ("healthy_build", "missing_build"), [("GRCh38", "GRCh37"), ("GRCh37", "GRCh38")]
)
def test_db_update_write_destinations_target_only_missing_build_unless_forced(
    tmp_path, monkeypatch, healthy_build, missing_build
):
    """Ordinary repair targets only the missing build's pair; --force targets both builds."""
    from click.testing import CliRunner

    from allelix.cli import db as db_mod
    from allelix.cli import main

    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = {b: _payloads(tmp_path / "src" / b, b, f"rel-{b}") for b in BUILDS}
    requests: list[tuple[str, str, Path]] = []
    _both_transport(monkeypatch, loader, annotator, payloads, requests)

    subject = annotator.TranscriptAnnotator(data)
    subject.setup()
    for kind in KINDS:
        (data / f"{kind}.{missing_build}.sqlite").unlink()

    missing_paths = tuple(data / f"{kind}.{missing_build}.sqlite" for kind in KINDS)
    assert subject.setup_write_destinations(force=False) == missing_paths
    assert set(subject.setup_write_destinations(force=True)) == set(subject.setup_destinations())

    monkeypatch.setattr(
        db_mod, "get_annotators", lambda resolved, **_kw: [annotator.TranscriptAnnotator(resolved)]
    )
    requests.clear()
    res = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res.exit_code == 0, res.output
    assert {b for b, _k, _p in requests} == {missing_build}
    assert subject.cache_status().ready


@pytest.mark.parametrize(
    ("healthy_build", "missing_build"), [("GRCh38", "GRCh37"), ("GRCh37", "GRCh38")]
)
def test_db_update_repairs_missing_build_when_healthy_peer_is_readonly(
    tmp_path, monkeypatch, require_readonly_filesystem, healthy_build, missing_build
):
    """Mode-0444 healthy transcript pair must not block ordinary repair of the missing build."""
    import os

    from click.testing import CliRunner

    from allelix.cli import db as db_mod
    from allelix.cli import main

    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = {b: _payloads(tmp_path / "src" / b, b, f"rel-{b}") for b in BUILDS}
    requests: list[tuple[str, str, Path]] = []
    _both_transport(monkeypatch, loader, annotator, payloads, requests)

    subject = annotator.TranscriptAnnotator(data)
    subject.setup()
    for kind in KINDS:
        (data / f"{kind}.{missing_build}.sqlite").unlink()

    healthy_paths = [data / f"{kind}.{healthy_build}.sqlite" for kind in KINDS]
    monkeypatch.setattr(
        db_mod, "get_annotators", lambda resolved, **_kw: [annotator.TranscriptAnnotator(resolved)]
    )
    try:
        for p in healthy_paths:
            p.chmod(0o444)
            assert not os.access(p, os.W_OK)

        # Ordinary db update preflights and fetches only the missing build.
        requests.clear()
        res = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
        assert res.exit_code == 0, res.output
        assert {b for b, _k, _p in requests} == {missing_build}
        assert subject.cache_status().ready

        # --force preflights both builds and stops cleanly before downloading on mode-0444 peer.
        requests.clear()
        forced = CliRunner().invoke(main, ["db", "update", "--force", "--data-dir", str(data)])
        assert forced.exit_code != 0
        assert requests == []
    finally:
        for p in healthy_paths:
            if p.exists():
                p.chmod(0o644)


@pytest.mark.parametrize("extra_args", [[], ["--force"]], ids=["ordinary", "force"])
def test_missing_transcript_does_not_mask_held_open_wal_window_during_db_update(
    tmp_path, monkeypatch, extra_args
):
    """A missing transcript must not mask a held WAL window file (ordinary or --force)."""
    import contextlib
    import sqlite3

    from click.testing import CliRunner

    from allelix.cli import db as db_mod
    from allelix.cli import main
    from allelix.databases.cache_state import CacheState

    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = {b: _payloads(tmp_path / "src" / b, b, f"rel-{b}") for b in BUILDS}
    requests: list[tuple[str, str, Path]] = []
    _both_transport(monkeypatch, loader, annotator, payloads, requests)

    subject = annotator.TranscriptAnnotator(data)
    subject.setup()
    win_path = data / "transcript_windows.GRCh37.sqlite"
    tx_path = data / "transcripts.GRCh37.sqlite"
    with contextlib.closing(sqlite3.connect(win_path)) as conn:
        assert conn.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"
    tx_path.unlink()

    # Hold an active write lock on the WAL window DB so conversion cannot switch journal mode.
    with contextlib.closing(sqlite3.connect(win_path, timeout=0.1)) as holder:
        holder.execute("BEGIN IMMEDIATE")
        assert subject.cache_status("GRCh37").state is CacheState.WAL
        assert subject.cache_status("GRCh37").path == win_path
        assert subject.cache_status().state is CacheState.WAL
        assert subject.cache_status().path == win_path

        requests.clear()
        monkeypatch.setattr(
            db_mod,
            "get_annotators",
            lambda resolved, **_kw: [annotator.TranscriptAnnotator(resolved)],
        )
        res = CliRunner().invoke(main, ["db", "update", *extra_args, "--data-dir", str(data)])
        assert res.exit_code == 1, res.output
        assert "WAL" in res.output
        assert requests == []
        assert not tx_path.exists()
        holder.rollback()
