# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for operational, cache-locking, freshness-reason, diff, console, and script hardening."""

from __future__ import annotations

import contextlib
import errno
import gzip
import hashlib
import io
import os
import socket
import sqlite3
import ssl
import subprocess
import sys
import time
import urllib.error
from pathlib import Path

import pytest
from click.testing import CliRunner
from rich.console import Console

from allelix.annotators.clinvar import ClinVarAnnotator
from allelix.annotators.gwas import GWASCatalogAnnotator
from allelix.annotators.pharmgkb import PharmGKBAnnotator
from allelix.annotators.snpedia import SNPediaAnnotator
from allelix.cli import main
from allelix.cli.db import _sweep_dead_staging
from allelix.databases import manager as db_manager
from allelix.databases._versions import (
    CLINVAR_INTERPRETER_VERSION,
    GWAS_CATEGORIZER_VERSION,
    PHARMGKB_INTERPRETER_VERSION,
)
from allelix.databases.schema import CLINVAR_SCHEMA, GWAS_SCHEMA, PHARMGKB_SCHEMA
from allelix.databases.staging import (
    cache_update_lock,
    owned_directory,
    owned_staging,
)
from allelix.models import Annotation
from allelix.reports._pipeline import AnalysisResult
from allelix.reports.diff import compute_diff
from allelix.reports.terminal import render_terminal
from allelix.utils.markup import literal, warning_mark
from allelix.utils.plausibility import IMPLAUSIBLE, SUSPICIOUS

_REPO = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# 1. Cross-platform cache locking & dead-staging sweep
# ---------------------------------------------------------------------------


def test_dead_staging_sweep_removes_crashed_leftovers_and_preserves_user_files(
    tmp_path: Path,
) -> None:
    """Exclusive db update start sweeps crashed staging entries but preserves user files."""
    data = tmp_path / "data"
    data.mkdir()
    # Dead staging file and staging directory owned by allelix
    dead_file = data / ".gwas.sqlite.0123456789abcdef.tmp"
    dead_file.write_text("leftover", encoding="utf-8")
    from allelix.databases.staging import STAGING_MARKER_FILENAME

    dead_dir = data / ".clinvar-abcd1234"
    dead_dir.mkdir()
    (dead_dir / STAGING_MARKER_FILENAME).write_text("allelix-staging\n", encoding="utf-8")
    (dead_dir / "variant_summary.txt.gz").write_text("partial", encoding="utf-8")
    # Real cache and user file must stay untouched
    live_cache = data / "gwas.sqlite"
    live_cache.write_text("live", encoding="utf-8")
    user_file = data / "notes.txt"
    user_file.write_text("mine", encoding="utf-8")

    with cache_update_lock(data, on_exclusive=lambda: _sweep_dead_staging(data)):
        assert not dead_file.exists()
        assert not dead_dir.exists()
        assert live_cache.exists()
        assert user_file.exists()


def test_db_clean_refuses_while_writer_lock_held_and_releases_on_sigkill(tmp_path: Path) -> None:
    """db clean refuses while a live writer holds LOCK_SH and succeeds after SIGKILL."""
    data = tmp_path / "data"
    data.mkdir()
    (data / "gwas.sqlite").write_text("synthetic", encoding="utf-8")

    # Spawn a real child holding cache_writer_lock so OS lock ownership is cross-process.
    ready_file = tmp_path / "ready"
    script = (
        "import sys, time\n"
        "from pathlib import Path\n"
        "from allelix.databases.staging import cache_writer_lock\n"
        "data = Path(sys.argv[1])\n"
        "ready = Path(sys.argv[2])\n"
        "with cache_writer_lock(data):\n"
        "    ready.write_text('locked')\n"
        "    time.sleep(30)\n"
    )
    env = {**os.environ, "PYTHONPATH": str(_REPO)}
    child = subprocess.Popen([sys.executable, "-c", script, str(data), str(ready_file)], env=env)
    try:
        deadline = time.monotonic() + 10.0
        while not ready_file.exists() and time.monotonic() < deadline:
            time.sleep(0.05)
        assert ready_file.exists(), "child did not acquire writer lock in time"

        # 1. db clean must refuse while writer is alive
        res = CliRunner().invoke(main, ["db", "clean", "--data-dir", str(data), "--yes"])
        assert res.exit_code != 0
        assert "another database update or clean is active" in res.output
        assert (data / "gwas.sqlite").exists()

        # 2. Sibling update skips sweep while another writer holds LOCK_SH
        with cache_update_lock(data, on_exclusive=lambda: nonlocal_mark()):
            pass

        # 3. Hard-kill child: OS kernel automatically releases lock
        child.kill()
        child.wait(timeout=5)
    finally:
        if child.poll() is None:
            child.kill()
            child.wait(timeout=5)

    # After kill, db clean acquires exclusive lock cleanly and leaves data_dir spotless
    res_after = CliRunner().invoke(main, ["db", "clean", "--data-dir", str(data), "--yes"])
    assert res_after.exit_code == 0, res_after.output
    from allelix.databases.staging import CACHE_LOCK_FILENAME

    ignored = {CACHE_LOCK_FILENAME}
    assert [p.name for p in data.iterdir() if p.name not in ignored] == []


def nonlocal_mark() -> None:
    raise AssertionError("sweep callback must not run while a sibling writer holds LOCK_SH")


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX fork open-file-description semantics")
def test_cache_lock_survives_parent_close_when_forked_child_holds_fd(tmp_path: Path) -> None:
    """Releasing via os.close without LOCK_UN keeps a forked child's shared lock intact."""
    data = tmp_path / "data"
    data.mkdir()
    r_ready, w_ready = os.pipe()
    r_stop, w_stop = os.pipe()

    # Use a subprocess so pytest-xdist worker process never forks directly.
    script = (
        "import os, sys, time\n"
        "from pathlib import Path\n"
        "from allelix.databases.staging import (\n"
        "    CacheLockError, _open_and_lock, cache_exclusive_lock,\n"
        ")\n"
        "data = Path(sys.argv[1])\n"
        "fd = _open_and_lock(data, exclusive=False, blocking=True)\n"
        "r_go, w_go = os.pipe()\n"
        "r_end, w_end = os.pipe()\n"
        "pid = os.fork()\n"
        "if pid == 0:\n"
        "    os.close(r_go)\n"
        "    os.close(w_end)\n"
        "    os.write(w_go, b'1')\n"
        "    os.close(w_go)\n"
        "    os.read(r_end, 1)\n"
        "    os.close(fd)\n"
        "    os._exit(0)\n"
        "os.close(w_go)\n"
        "os.close(r_end)\n"
        "os.read(r_go, 1)\n"
        "os.close(r_go)\n"
        "# Parent closes its fd without LOCK_UN; forked child still owns the shared lock.\n"
        "os.close(fd)\n"
        "try:\n"
        "    with cache_exclusive_lock(data):\n"
        "        raise SystemExit('ERROR: acquired exclusive lock while forked child held fd')\n"
        "except CacheLockError:\n"
        "    pass\n"
        "os.write(w_end, b'x')\n"
        "os.close(w_end)\n"
        "os.waitpid(pid, 0)\n"
        "# Once forked child closes fd, exclusive lock succeeds.\n"
        "with cache_exclusive_lock(data):\n"
        "    pass\n"
    )
    os.close(r_ready)
    os.close(w_ready)
    os.close(r_stop)
    os.close(w_stop)
    env = {**os.environ, "PYTHONPATH": str(_REPO)}
    proc = subprocess.run(
        [sys.executable, "-c", script, str(data)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout


def test_owned_staging_and_directory_cleanup_on_normal_exit(tmp_path: Path) -> None:
    target = tmp_path / "cache.sqlite"
    with owned_staging(target) as st:
        assert st.exists()
    assert not st.exists()
    with owned_directory(tmp_path, "test") as d:
        assert d.is_dir()
    assert not d.exists()


# ---------------------------------------------------------------------------
# 2. analyze --no-update read-only on missing --data-dir & SNPedia SHA-256
# ---------------------------------------------------------------------------


def test_analyze_no_update_does_not_create_missing_data_dir(tmp_path: Path) -> None:
    """analyze --no-update with a nonexistent --data-dir must not create the directory."""
    missing_dir = tmp_path / "never_created" / "cache"
    vcf = tmp_path / "sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t1000\trs1801133\tG\tA\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    res = CliRunner().invoke(
        main, ["analyze", str(vcf), "--no-update", "--data-dir", str(missing_dir)]
    )
    assert res.exit_code != 0
    assert "No annotators are ready" in res.output
    assert not missing_dir.exists()
    assert not missing_dir.parent.exists()


def test_snpedia_setup_records_sha256_provenance_without_invalidating_legacy(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """SNPedia install records sha256 provenance while caches lacking it stay ready."""
    data = tmp_path / "data"
    data.mkdir()

    # Build a tiny raw-pages SQLite gz matching SNPedia's HuggingFace asset shape.
    raw_db = tmp_path / "raw.sqlite"
    with contextlib.closing(sqlite3.connect(raw_db)) as conn:
        conn.execute(
            "CREATE TABLE pages "
            "(title TEXT PRIMARY KEY, category TEXT, content TEXT, scraped_at TEXT)"
        )
        conn.execute(
            "INSERT INTO pages VALUES ('Rs1801133', 'snp', '{{Rsnum|Gene=MTHFR}}', '2026-01-01')"
        )
        conn.execute(
            "INSERT INTO pages VALUES ('Rs1801133(C;T)', 'genotype', "
            "'{{Genotype|magnitude=2.0|repute=Bad|summary=Test}}', '2026-01-01')"
        )
        conn.commit()
    gz_bytes = gzip.compress(raw_db.read_bytes())
    digest = hashlib.sha256(gz_bytes).hexdigest()

    import allelix.annotators.snpedia as snp_mod

    monkeypatch.setattr(snp_mod, "SNPEDIA_EXPECTED_SHA256", digest)
    monkeypatch.setattr(snp_mod, "download", lambda _url, dst: dst.write_bytes(gz_bytes))

    ann = SNPediaAnnotator(data)
    ann.setup()
    assert ann.is_ready()
    with contextlib.closing(sqlite3.connect(data / "snpedia.sqlite")) as conn:
        sig = conn.execute(
            "SELECT remote_signal FROM database_versions WHERE name = 'snpedia'"
        ).fetchone()
    assert sig == (f"sha256:{digest}",)

    # Clearing remote_signal (simulating an existing cache built earlier) must NOT invalidate it.
    with contextlib.closing(sqlite3.connect(data / "snpedia.sqlite")) as conn:
        conn.execute("UPDATE database_versions SET remote_signal = '' WHERE name = 'snpedia'")
        conn.commit()
    assert SNPediaAnnotator(data).is_ready()


# ---------------------------------------------------------------------------
# 3. Concise network/freshness failure reasons across ClinVar, ClinPGx, GWAS
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("exc", "expected_fragment"),
    [
        (TimeoutError("timed out"), "timed out after 15 s"),
        (
            urllib.error.URLError(socket.gaierror(-2, "Name or service not known")),
            "DNS lookup failed",
        ),
        (
            urllib.error.URLError(ssl.SSLCertVerificationError("certificate verify failed")),
            "TLS certificate not verified",
        ),
        (
            urllib.error.HTTPError("https://example.invalid", 503, "Unavailable", {}, None),  # type: ignore[arg-type]
            "HTTP 503",
        ),
        (urllib.error.URLError(ConnectionResetError("reset")), "connection reset"),
        (urllib.error.URLError(ConnectionRefusedError("refused")), "connection refused"),
    ],
    ids=["timeout", "dns", "tls", "http_503", "conn_reset", "conn_refused"],
)
def test_freshness_failure_reasons_surface_on_clinvar_clinpgx_and_gwas(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    exc: Exception,
    expected_fragment: str,
) -> None:
    """Each network error class produces its concise reason on ClinVar, ClinPGx, and GWAS."""
    data = tmp_path / "data"
    data.mkdir()

    def failing_open_url(_req, timeout=15):
        raise exc

    monkeypatch.setattr(db_manager, "open_url", failing_open_url)

    # ClinVar
    cv = ClinVarAnnotator(data, builds=("GRCh38",))
    assert cv.fetch_remote_signal() is None
    assert expected_fragment in (cv.last_freshness_error or "")
    with pytest.raises(RuntimeError, match=expected_fragment):
        cv.setup()

    # ClinPGx
    pgx = PharmGKBAnnotator(data)
    assert pgx.fetch_remote_signal() is None
    assert expected_fragment in (pgx.last_freshness_error or "")
    with pytest.raises(RuntimeError, match=expected_fragment):
        pgx.setup()

    # GWAS
    gwas = GWASCatalogAnnotator(data)
    assert gwas.fetch_remote_signal() is None
    assert expected_fragment in (gwas.last_freshness_error or "")
    with pytest.raises(RuntimeError, match=expected_fragment):
        gwas.setup()


def test_missing_freshness_headers_report_clear_reason(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """HTTP 200 without ETag or Last-Modified reports 'answered without a freshness header'."""
    data = tmp_path / "data"
    data.mkdir()

    class _EmptyHeadResp:
        def __init__(self) -> None:
            self.headers: dict[str, str] = {}

        def __enter__(self):
            return self

        def __exit__(self, *_a):
            return None

    monkeypatch.setattr(db_manager, "open_url", lambda _req, timeout=15: _EmptyHeadResp())

    pgx = PharmGKBAnnotator(data)
    assert pgx.fetch_remote_signal() is None
    assert pgx.last_freshness_error == "answered without a freshness header"

    gwas = GWASCatalogAnnotator(data)
    assert gwas.fetch_remote_signal() is None
    assert gwas.last_freshness_error == "answered without a freshness header"


def test_db_update_prints_freshness_failure_reason(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """db update prints the concise failure reason in its skipped-freshness notice."""
    data = tmp_path / "data"
    data.mkdir()
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as conn:
        conn.executescript(GWAS_SCHEMA)
        conn.execute(
            "INSERT INTO gwas_associations (rsid, trait, risk_allele, p_value, study_accession) "
            "VALUES ('rs1', 'Height', 'A', 1e-10, 'GCST1')"
        )
        conn.execute(
            "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
            "record_count, remote_signal, local_version_tag) "
            "VALUES ('gwas', 'https://example.invalid', '2026', '2026-01-01', 1, 'etag:\"1\"', ?)",
            (f"cv:{GWAS_CATEGORIZER_VERSION}",),
        )
        conn.commit()
    with contextlib.closing(sqlite3.connect(data / "clinvar.GRCh38.sqlite")) as conn:
        conn.executescript(CLINVAR_SCHEMA)
        conn.execute(
            "INSERT INTO clinvar_variants (rsid, chromosome, position, ref, alt, "
            "clinical_significance, condition, gene, review_status, allele_id) "
            "VALUES ('rs1', '1', 100, 'A', 'G', 'Pathogenic', 'Cond', 'G1', 'reviewed', 1)"
        )
        conn.execute(
            "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
            "record_count, remote_signal, local_version_tag) "
            "VALUES ('clinvar.GRCh38', 'https://example.invalid', '2026', '2026-01-01', 1, "
            "'md5:abc', ?)",
            (f"iv:{CLINVAR_INTERPRETER_VERSION}",),
        )
        conn.commit()
    with contextlib.closing(sqlite3.connect(data / "pharmgkb.sqlite")) as conn:
        conn.executescript(PHARMGKB_SCHEMA)
        conn.execute(
            "INSERT INTO pharmgkb_annotations (rsid, genotype, gene, drugs, phenotype, "
            "phenotype_category, annotation_text, level_of_evidence, score, pgkb_annotation_id, "
            "allele_function, function_class, is_nonfinding) "
            "VALUES ('rs1', 'AG', 'CYP2C19', 'drug', 'pheno', 'Efficacy', 'text', '1A', 10.0, "
            "'1', '', 'decreased', 0)"
        )
        conn.execute(
            "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
            "record_count, remote_signal, local_version_tag) "
            "VALUES ('pharmgkb', 'https://example.invalid', '2026', '2026-01-01', 1, "
            "'pgkb:etag:\"1\"|cpic:lastchange:2026-01-01', ?)",
            (f"iv:{PHARMGKB_INTERPRETER_VERSION}",),
        )
        conn.commit()

    def raise_dns(_req, timeout=15):
        raise urllib.error.URLError(socket.gaierror(-2, "Name or service not known"))

    monkeypatch.setattr(db_manager, "open_url", raise_dns)
    import allelix.cli.db as db_cli

    monkeypatch.setattr(
        db_cli,
        "get_annotators",
        lambda folder, **kw: [
            ClinVarAnnotator(folder, builds=("GRCh38",)),
            PharmGKBAnnotator(folder),
            GWASCatalogAnnotator(folder),
        ],
    )
    res = CliRunner(env={"COLUMNS": "200"}).invoke(
        main, ["db", "update", "--data-dir", str(data), "--build", "grch38"]
    )
    assert res.exit_code == 0, res.output
    assert " ".join(res.output.split()).count("DNS lookup failed") == 3


# ---------------------------------------------------------------------------
# 4. --diff linear-time pairing under one crowded pairing key
# ---------------------------------------------------------------------------


def test_diff_pairing_is_linear_under_one_crowded_key() -> None:
    """2,000 findings sharing one diff key pair accurately in linear time."""
    n = 2_000
    current = [
        Annotation(
            source="gwas",
            rsid="rs1801133",
            significance="gwas_association",
            category="trait",
            magnitude=3.0,
            description=f"Study {i}",
            attribution="GWAS Catalog",
            genotype_match="AG",
            condition="Blood pressure",
            alt="A",
            locus_ref="G",
            carried_alleles=("G", "A"),
            locus=("1", 11796321),
        )
        for i in range(n)
    ]
    previous = [
        {
            "source": "gwas",
            "rsid": "rs1801133",
            "significance": "gwas_association",
            "magnitude": 3.0,
            "description": f"Study {i}" if i < n // 2 else f"Old study {i}",
            "genotype_match": "AG",
            "condition": "Blood pressure",
            "alt": "A",
            "chromosome": "1",
            "position": 11796321,
        }
        for i in range(n)
    ]
    t0 = time.perf_counter()
    diff = compute_diff(current, previous, "2026-01-01")
    elapsed = time.perf_counter() - t0
    assert elapsed < 2.0, f"expected linear-time pairing, took {elapsed:.2f}s"
    assert len(diff.new) == 0
    assert len(diff.removed) == 0
    assert len(diff.changed) == n // 2


# ---------------------------------------------------------------------------
# 5. Console fallback glyph, strict UTF-8 undecodable path, and markup escaping
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("encoding", "expected_mark"),
    [
        ("utf-8", "⚠"),
        ("cp1252", "!"),
        ("ascii", "!"),
    ],
)
def test_terminal_implausible_mark_distinct_from_suspicious_across_encodings(
    tmp_path: Path, encoding: str, expected_mark: str
) -> None:
    """cp1252 and ASCII consoles render '!' for implausible so it stays distinct from '?'."""
    p = tmp_path / "sample.vcf"
    p.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
    anns = [
        Annotation(
            source="clinvar",
            rsid="rs1",
            significance="clinvar_pathogenic",
            category="clinical",
            magnitude=9.0,
            description="Pathogenic",
            attribution="ClinVar",
            genotype_match="GG",
            alt="G",
            locus_ref="A",
            carried_alleles=("G", "G"),
            locus=("1", 100),
            plausibility=IMPLAUSIBLE,
        ),
        Annotation(
            source="clinvar",
            rsid="rs2",
            significance="clinvar_pathogenic",
            category="clinical",
            magnitude=8.0,
            description="Pathogenic",
            attribution="ClinVar",
            genotype_match="AG",
            alt="G",
            locus_ref="A",
            carried_alleles=("A", "G"),
            locus=("1", 200),
            plausibility=SUSPICIOUS,
        ),
    ]
    res = AnalysisResult(
        file_path=p,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=2,
        skipped_count=0,
        annotations=anns,
        annotators_used=[("clinvar", "2026-01-01")],
        sample_id="S1",
    )
    raw = io.BytesIO()
    wrapper = io.TextIOWrapper(raw, encoding=encoding, errors="replace")
    con = Console(file=wrapper, width=200, no_color=True, legacy_windows=False)
    assert warning_mark(con) == expected_mark
    render_terminal(res, con)
    wrapper.flush()
    rendered = raw.getvalue().decode(encoding)
    assert f"{expected_mark} or ? means" in rendered
    assert f"With the default limits: {expected_mark}, two copies" in rendered
    assert "GG " + expected_mark in rendered
    assert "AG ?" in rendered


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX raw-byte filename semantics")
def test_strict_utf8_console_handles_undecodable_posix_path(tmp_path: Path) -> None:
    """Strict UTF-8 console prints undecodable POSIX filename bytes without UnicodeEncodeError."""
    bad_dir = Path(os.fsdecode(bytes(tmp_path) + b"/caf\xe9"))
    try:
        bad_dir.mkdir()
    except OSError as exc:
        if exc.errno == errno.EILSEQ:
            pytest.skip("filesystem refuses non-UTF-8 paths")
        raise
    (bad_dir / "gwas.sqlite").write_text("synthetic", encoding="utf-8")

    env = {**os.environ, "PYTHONPATH": str(_REPO), "PYTHONIOENCODING": "utf-8:strict"}
    code = (
        "import sys; from allelix.cli import main; sys.argv = ['allelix', *sys.argv[1:]]; main()"
    )
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            code,
            "db",
            "clean",
            "--dry-run",
            "--data-dir",
            os.fsdecode(bad_dir),
        ],
        capture_output=True,
        env=env,
        timeout=60,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr.decode("utf-8", "replace")
    assert b"UnicodeEncodeError" not in proc.stderr
    assert b"caf\xe9" in proc.stdout


def test_literal_escaping_preserves_backslash_brackets_and_joined_names(tmp_path: Path) -> None:
    """literal() preserves backslash-before-non-tag '[' and never forms tags across joins."""
    for text in (
        r"Type \[1] form",
        r"Type \\[1] form",
        r"Type \[bold]hi",
    ):
        buf = io.StringIO()
        Console(file=buf, no_color=True, width=200).print(literal(text), end="")
        assert buf.getvalue() == text

    buf = io.StringIO()
    Console(file=buf, no_color=True, width=200).print(
        f"{literal('[draft')}, {literal('notes]')}", end=""
    )
    assert buf.getvalue() == "[draft, notes]"

    buf2 = io.StringIO()
    Console(file=buf2, no_color=True, width=200).print(f"{literal('x[/')}{literal(']')}", end="")
    assert buf2.getvalue() == "x[/]"

    # End-to-end db clean with user files '[draft' and 'notes]'
    data = tmp_path / "data"
    data.mkdir()
    (data / "[draft").write_text("user1", encoding="utf-8")
    (data / "notes]").write_text("user2", encoding="utf-8")
    res = CliRunner().invoke(main, ["db", "clean", "--dry-run", "--data-dir", str(data)])
    assert res.exit_code == 0, res.output
    assert "[draft" in res.output
    assert "notes]" in res.output


# ---------------------------------------------------------------------------
# 6. Maintainer script hardening
# ---------------------------------------------------------------------------


def test_build_rsid_identity_cache_filter_source_does_not_invoke_shell(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """filter_source streams via direct argv lists (no bash -c injection)."""
    import importlib.util

    script_path = _REPO / "scripts" / "build_rsid_identity_cache.py"
    source_text = script_path.read_text(encoding="utf-8")
    assert "bash" not in source_text
    assert '"-c"' not in source_text

    spec = importlib.util.spec_from_file_location("build_rsid_identity_cache", script_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    monkeypatch.chdir(tmp_path)
    marker = tmp_path / "pwned"
    injected_name = tmp_path / "safe'; touch pwned; echo '.vcf.gz"
    injected_name.write_bytes(gzip.compress(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n"))
    bloom = mod.RsidBloom()
    out_tsv = tmp_path / "out.tsv"
    mod.filter_source(str(injected_name), bloom, out_tsv)
    assert not marker.exists()
    assert out_tsv.exists()


def test_fetch_testdata_script_verifies_pinned_sha256_before_unpack() -> None:
    """scripts/fetch_testdata.sh pins and verifies SHA-256 before tar extraction."""
    text = (_REPO / "scripts" / "fetch_testdata.sh").read_text(encoding="utf-8")
    assert "RELEASE_SHA256=" in text
    assert "verify_sha256" in text
    assert text.index("verify_sha256 test_data.tar.gz") < text.index("tar -xzf test_data.tar.gz")


@pytest.mark.parametrize(
    ("exc", "timeout", "expected"),
    [
        (urllib.error.HTTPError("https://x", 502, "Bad Gateway", None, None), 15, "HTTP 502"),
        (
            urllib.error.URLError(ssl.SSLCertVerificationError(1, "verify failed")),
            15,
            "TLS certificate not verified",
        ),
        (urllib.error.URLError(ssl.SSLError("handshake failure")), 15, "TLS handshake failed"),
        (urllib.error.URLError(socket.gaierror(-2, "no name")), 15, "DNS lookup failed"),
        (urllib.error.URLError(TimeoutError("slow")), 15, "timed out after 15 s"),
        (urllib.error.URLError(TimeoutError("slow")), None, "timed out"),
        (urllib.error.URLError(TimeoutError("slow")), 1.5, "timed out after 1.5 s"),
        (urllib.error.URLError(ConnectionRefusedError("nope")), 15, "connection refused"),
        (urllib.error.URLError(ConnectionResetError("rst")), 15, "connection reset"),
        (urllib.error.URLError("refused non-HTTPS redirect"), 15, "refused redirect to non-HTTPS"),
        (urllib.error.URLError("custom gateway error"), 15, "custom gateway error"),
        (urllib.error.URLError("   "), 15, "network error"),
        (urllib.error.URLError(OSError("request timed out")), 0, "timed out"),
        (urllib.error.URLError(OSError("Name or service not known")), 15, "DNS lookup failed"),
        (urllib.error.URLError(OSError("Connection refused by host")), 15, "connection refused"),
        (urllib.error.URLError(OSError("Connection reset by peer")), 15, "connection reset"),
        (urllib.error.URLError(OSError(101, "Network is unreachable")), 15, "network unreachable"),
        (urllib.error.URLError(OSError(113, "No route to host")), 15, "no route to host"),
        (urllib.error.URLError(OSError("unusual socket error")), 15, "unusual socket error"),
        (urllib.error.URLError(OSError("")), 15, "network error"),
        (RuntimeError("unexpected failure"), 15, "network error"),
    ],
)
def test_describe_probe_error_classifications(
    exc: Exception, timeout: float | None, expected: str
) -> None:
    """Every probe error shape maps to a concise, accurate user-facing reason."""
    assert db_manager.describe_probe_error(exc, timeout=timeout) == expected


def test_cache_lock_retries_on_inode_mismatch_and_cleans_up_on_callback_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """_open_and_lock retries if directory inode swaps; cache_update_lock closes fd on error."""
    from allelix.databases import staging

    data = tmp_path / "data"
    data.mkdir()
    lock_path = data / staging.CACHE_LOCK_FILENAME
    real_stat = os.stat
    calls = {"n": 0}

    def _flaky_stat(path: object, *args: object, **kwargs: object) -> os.stat_result:
        res = real_stat(path, *args, **kwargs)  # type: ignore[arg-type]
        if Path(path) == lock_path and calls["n"] == 0:  # type: ignore[arg-type]
            calls["n"] += 1
            return os.stat_result((res.st_mode, res.st_ino + 1, *res[2:]))
        return res

    monkeypatch.setattr(staging.os, "stat", _flaky_stat)
    with staging.cache_writer_lock(data):
        if sys.platform != "win32":
            assert calls["n"] == 1

    with (
        pytest.raises(RuntimeError, match="boom"),
        staging.cache_update_lock(
            data, on_exclusive=lambda: (_ for _ in ()).throw(RuntimeError("boom"))
        ),
    ):
        pass
    # Lock was released cleanly on callback failure, so an exclusive lock succeeds immediately.
    with staging.cache_exclusive_lock(data):
        pass

    # If lock file vanishes mid-race before os.stat, _open_and_lock recreates and retries.
    fnf_calls = {"n": 0}

    def _fnf_once(path: object, *args: object, **kwargs: object) -> os.stat_result:
        if Path(path) == lock_path:  # type: ignore[arg-type]
            fnf_calls["n"] += 1
            if fnf_calls["n"] == 1:
                raise FileNotFoundError(str(path))
        return real_stat(path, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(staging.os, "stat", _fnf_once)
    with staging.cache_writer_lock(data):
        if sys.platform != "win32":
            assert fnf_calls["n"] >= 2


def test_db_update_sweep_preserves_unmarked_user_backup_matching_staging_shape(
    tmp_path: Path,
) -> None:
    """Routine startup sweep removes only marked staging dirs, never .clinvar-20261206/ backups."""
    from allelix.cli.db import _clean_plan, _sweep_dead_staging
    from allelix.databases.staging import (
        STAGING_MARKER_FILENAME,
        WIN32_LOCK_FILENAME,
        is_marked_staging_directory,
        owned_directory,
    )

    data = tmp_path / "data"
    data.mkdir()

    # User dated backup matching staging dir shape AND child filename (unmarked).
    user_backup = data / ".clinvar-20261206"
    user_backup.mkdir()
    backup_file = user_backup / "variant_summary.txt.gz"
    backup_file.write_bytes(b"user-backup")
    assert is_marked_staging_directory(user_backup) is False

    # Genuine marked staging directory left by a crashed update.
    crashed_dir = data / ".clinvar-abcd1234"
    crashed_dir.mkdir()
    (crashed_dir / STAGING_MARKER_FILENAME).write_text("allelix-staging\n", encoding="utf-8")
    (crashed_dir / "variant_summary.txt.gz").write_bytes(b"partial")
    assert is_marked_staging_directory(crashed_dir) is True

    # Windows cache-anchored lock file must be preserved by both sweep and clean.
    win_lock = data / WIN32_LOCK_FILENAME
    win_lock.write_bytes(b"")

    swept = _sweep_dead_staging(data)
    assert swept == 1
    assert not crashed_dir.exists()
    assert backup_file.exists() and backup_file.read_bytes() == b"user-backup"
    assert win_lock.exists()

    # owned_directory writes the marker automatically and cleans itself on exit.
    with owned_directory(data, "gwas") as live_dir:
        assert is_marked_staging_directory(live_dir) is True
        remove, keep = _clean_plan(data, keep_cadd=False)
        assert live_dir in remove
        assert win_lock not in remove and win_lock not in keep


def test_prepare_caches_holds_writer_lock_against_concurrent_update_and_clean(
    tmp_path: Path,
) -> None:
    """_prepare_caches holds cache_writer_lock against concurrent db update/clean."""
    data = tmp_path / "data"
    data.mkdir()
    ready_flag = tmp_path / "ready"
    release_flag = tmp_path / "release"
    live_dir_record = tmp_path / "live_dir.txt"

    # Subprocess enters _prepare_caches with an outdated annotator that stages a GWAS dir.
    worker_code = f"""
import time
from pathlib import Path
from allelix.cli import _helpers
from allelix.databases.cache_state import CacheState, CacheStatus
from allelix.databases.staging import owned_directory

data = Path({str(data)!r})
ready = Path({str(ready_flag)!r})
release = Path({str(release_flag)!r})
rec = Path({str(live_dir_record)!r})

class _DummyOutdated:
    name = "gwas"
    def __enter__(self): return self
    def __exit__(self, *a): return None
    def setup_destinations(self): return [data / "gwas.sqlite"]
    def cache_status(self):
        return CacheStatus(CacheState.OUTDATED, "outdated")
    def prepare_cache(self):
        with owned_directory(data, "gwas") as d:
            tsv = d / "gwas_catalog_associations.tsv"
            tsv.write_text("x", encoding="utf-8")
            rec.write_text(str(d), encoding="utf-8")
            ready.write_text("1", encoding="utf-8")
            while not release.exists():
                time.sleep(0.02)
            assert tsv.exists(), "live staging file was deleted by concurrent process!"

_helpers._prepare_caches([_DummyOutdated()], data)
"""
    proc = subprocess.Popen([sys.executable, "-c", worker_code])
    try:
        deadline = time.monotonic() + 10.0
        while not ready_flag.exists() and time.monotonic() < deadline:
            time.sleep(0.02)
        assert ready_flag.exists(), "worker did not reach staged GWAS state"
        live_dir = Path(live_dir_record.read_text(encoding="utf-8"))
        assert live_dir.exists()

        # Concurrent db clean must fail closed (cannot acquire exclusive lock).
        clean_res = CliRunner().invoke(main, ["db", "clean", "--yes", "--data-dir", str(data)])
        assert clean_res.exit_code != 0
        assert live_dir.exists()

        # Concurrent cache_update_lock must skip on_exclusive sweep while _prepare_caches runs.
        swept_called = []
        with cache_update_lock(data, on_exclusive=lambda: swept_called.append(True)):
            assert swept_called == []
            assert live_dir.exists()
    finally:
        release_flag.write_text("go", encoding="utf-8")
        assert proc.wait(timeout=10) == 0


def test_win32_locking_prototypes_64bit_handle_2byte_downgrade_and_cache_anchor(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Win32 lock helper binds 64-bit HANDLE argtypes, checks UnlockFileEx, anchors in data_dir."""
    import ctypes
    from types import SimpleNamespace

    from allelix.databases import staging

    data = tmp_path / "shared_cache"
    data.mkdir()

    # Same cache directory resolves to identical lock path under distinct TEMP env vars.
    monkeypatch.setenv("TEMP", str(tmp_path / "temp_user_a"))
    path_a = staging._win32_lock_path(data)
    monkeypatch.setenv("TEMP", str(tmp_path / "temp_user_b"))
    path_b = staging._win32_lock_path(data)
    assert path_a == path_b == data / staging.WIN32_LOCK_FILENAME

    calls: list[tuple[str, int, int, int, int]] = []
    handle_64 = 0x1_8000_0042

    def _lock_fn(handle, flags, _res, low, _high, ov_ptr):
        ov = ctypes.cast(ov_ptr, ctypes.POINTER(staging._Overlapped)).contents
        calls.append(("lock", handle, flags, ov.Offset, low))
        return 1

    def _unlock_fn(handle, _res, low, _high, ov_ptr):
        ov = ctypes.cast(ov_ptr, ctypes.POINTER(staging._Overlapped)).contents
        calls.append(("unlock", handle, 0, ov.Offset, low))
        return 1

    fake_k32 = SimpleNamespace(LockFileEx=_lock_fn, UnlockFileEx=_unlock_fn)
    staging._configure_win32_kernel32(fake_k32)
    assert fake_k32.LockFileEx.argtypes[0] is ctypes.c_void_p
    assert fake_k32.LockFileEx.restype is ctypes.c_int
    assert fake_k32.UnlockFileEx.argtypes[0] is ctypes.c_void_p
    assert fake_k32.UnlockFileEx.restype is ctypes.c_int

    # Exclusive update acquires byte 0 then byte 1; downgrade holds byte 0 across byte 1 switch.
    staging._win32_try_exclusive_update(fake_k32, handle_64)
    staging._win32_downgrade_update_lock(fake_k32, handle_64)
    ex_nb = staging._WIN32_LOCKFILE_EXCLUSIVE_LOCK | staging._WIN32_LOCKFILE_FAIL_IMMEDIATELY
    assert calls == [
        ("lock", handle_64, ex_nb, 0, 1),
        ("lock", handle_64, ex_nb, 1, 1),
        ("unlock", handle_64, 0, 1, 1),
        ("lock", handle_64, 0, 1, 1),
        ("unlock", handle_64, 0, 0, 1),
    ]

    # Contention on byte 1 rolls back byte 0 lock and raises BlockingIOError.
    calls.clear()
    byte1_busy = {"n": 0}

    def _busy_byte1(handle, flags, _res, low, _high, ov_ptr):
        ov = ctypes.cast(ov_ptr, ctypes.POINTER(staging._Overlapped)).contents
        calls.append(("lock", handle, flags, ov.Offset, low))
        byte1_busy["n"] += 1
        return 1 if byte1_busy["n"] == 1 else 0

    fake_busy = SimpleNamespace(LockFileEx=_busy_byte1, UnlockFileEx=_unlock_fn)
    with pytest.raises(BlockingIOError):
        staging._win32_try_exclusive_update(fake_busy, handle_64, get_last_error=lambda: 33)
    assert calls[-1] == ("unlock", handle_64, 0, 0, 1)

    # Non-busy LockFileEx error and UnlockFileEx failure raise OSError.
    fake_fail = SimpleNamespace(
        LockFileEx=lambda *a: 0,
        UnlockFileEx=lambda *a: 0,
    )
    with pytest.raises(OSError, match="winerror 6"):
        staging._win32_lock_range(
            fake_fail,
            handle_64,
            offset=0,
            length=1,
            exclusive=True,
            blocking=False,
            get_last_error=lambda: 6,
        )
    with pytest.raises(OSError, match="UnlockFileEx failed"):
        staging._win32_unlock_range(
            fake_fail, handle_64, offset=0, length=1, get_last_error=lambda: 158
        )


def test_db_update_escapes_rich_markup_in_probe_error_notice(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Brackets inside URLError reasons are escaped via literal() in db update console output."""
    data = tmp_path / "data"
    data.mkdir()
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as conn:
        conn.executescript(GWAS_SCHEMA)
        conn.execute(
            "INSERT INTO gwas_associations (rsid, trait, risk_allele, p_value, study_accession) "
            "VALUES ('rs1', 'Height', 'A', 1e-10, 'GCST1')"
        )
        conn.execute(
            "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
            "record_count, remote_signal, local_version_tag) "
            "VALUES ('gwas', 'https://example.invalid', '2026', '2026-01-01', 1, 'etag:\"1\"', ?)",
            (f"cv:{GWAS_CATEGORIZER_VERSION}",),
        )
        conn.commit()

    from allelix.cli import db as cli_db

    def _boom(_req, timeout=15):
        raise urllib.error.URLError("[/yellow][red]proxy reset")

    monkeypatch.setattr(db_manager, "open_url", _boom)
    monkeypatch.setattr(cli_db, "get_annotators", lambda d, **_kw: [GWASCatalogAnnotator(d)])
    res = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res.exit_code == 0, res.output
    assert "[/yellow][red]proxy reset" in res.output


def test_script_https_and_atomic_stream_failure_guards(tmp_path: Path) -> None:
    """fetch_testdata uses -fsSL + zip check; identity builder rejects http:// & partial TSV."""
    import importlib.util

    fetch_text = (_REPO / "scripts" / "fetch_testdata.sh").read_text(encoding="utf-8")
    assert 'curl -fsSL --proto-redir =https -o "$gwas_tmp" "$GWAS_URL"' in fetch_text
    assert 'mv "$gwas_tmp" "$DEST/gwas_catalog.zip"' in fetch_text

    script_path = _REPO / "scripts" / "build_rsid_identity_cache.py"
    spec = importlib.util.spec_from_file_location("build_rsid_identity_cache_guard", script_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    out_tsv = tmp_path / "candidates.GRCh37.tsv"
    with pytest.raises(SystemExit, match="insecure http://"):
        mod.filter_source("http://example.invalid/db.vcf.gz", mod.RsidBloom(), out_tsv)
    assert not out_tsv.exists()

    # Corrupt local gzip input fails stream and leaves neither out_tsv nor .tmp behind.
    bad_gz = tmp_path / "bad.vcf.gz"
    bad_gz.write_bytes(b"not-a-gzip-stream")
    with pytest.raises(SystemExit, match="failed with exit code"):
        mod.filter_source(str(bad_gz), mod.RsidBloom(), out_tsv)
    assert not out_tsv.exists()
    assert not out_tsv.with_name(out_tsv.name + ".tmp").exists()


def test_staging_edge_paths_file_marker_collision_and_unlink_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Cover non-dir marker check, staging name collision retry/exhaustion, and unlink warning."""
    from allelix.databases import staging

    reg_file = tmp_path / "regular.txt"
    reg_file.write_text("x", encoding="utf-8")
    assert staging.is_marked_staging_directory(reg_file) is False

    target = tmp_path / "cache.sqlite"
    # Collision on first token, success on second token.
    tokens = iter(["0000000000000001", "0000000000000001", "0000000000000002"])
    (tmp_path / ".cache.sqlite.0000000000000001.tmp").write_text("taken", encoding="utf-8")
    monkeypatch.setattr(staging.secrets, "token_hex", lambda _n: next(tokens))
    with staging.owned_staging(target) as st:
        assert st.name == ".cache.sqlite.0000000000000002.tmp"

    # Exhausting all attempts raises FileExistsError.
    monkeypatch.setattr(staging.secrets, "token_hex", lambda _n: "0000000000000001")
    with (
        pytest.raises(FileExistsError, match="no free staging name"),
        staging.owned_staging(target),
    ):
        pass

    # Unlink failure logs warning instead of crashing exit.
    monkeypatch.setattr(staging.secrets, "token_hex", lambda _n: "0000000000000003")
    real_unlink = Path.unlink

    def _fail_unlink(self: Path, *args: object, **kwargs: object) -> None:
        if self.name == ".cache.sqlite.0000000000000003.tmp":
            raise OSError("busy")
        real_unlink(self, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(Path, "unlink", _fail_unlink)
    with staging.owned_staging(target):
        pass


def test_clinvar_production_staging_writes_marker_and_is_swept_on_crash(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Real ClinVar staging creates a marked dir swept on crash; user backups stay untouched."""
    from allelix.annotators import clinvar as clinvar_mod
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.cli.db import _sweep_dead_staging
    from allelix.databases.staging import STAGING_MARKER_FILENAME

    data = tmp_path / "data"
    data.mkdir()
    user_backup = data / ".clinvar-20261206"
    user_backup.mkdir()
    (user_backup / "variant_summary.txt.gz").write_text("user backup", encoding="utf-8")
    (user_backup / "clinvar.GRCh37.sqlite").write_bytes(b"user-backup-sqlite")

    # Simulate a crash mid-download inside ClinVar's real setup() staging block,
    # including a completed plain candidate clinvar.GRCh37.sqlite staged before publication.
    leaked_dir: list[Path] = []

    def _fake_fetch_checksum(_url: str) -> str:
        return "0" * 32

    def _fake_download(_url: str, dest: Path) -> None:
        staging_dir = dest.parent
        assert staging_dir.name.startswith(".clinvar-")
        assert (staging_dir / STAGING_MARKER_FILENAME).is_file()
        # Preserve a marked staging dir copy (exact 8-char suffix) like a hard-kill leaves,
        # holding both the download and a completed plain candidate SQLite file + side file.
        crashed = data / ".clinvar-abcd1234"
        crashed.mkdir()
        (crashed / STAGING_MARKER_FILENAME).write_text(
            (staging_dir / STAGING_MARKER_FILENAME).read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        (crashed / "variant_summary.txt.gz").write_bytes(b"partial")
        (crashed / "clinvar.GRCh37.sqlite").write_bytes(b"staged-candidate")
        (crashed / "clinvar.GRCh37.sqlite-journal").write_bytes(b"staged-journal")
        leaked_dir.append(crashed)
        raise RuntimeError("simulated mid-download crash")

    monkeypatch.setattr(clinvar_mod, "_fetch_checksum", _fake_fetch_checksum)
    monkeypatch.setattr(clinvar_mod, "download", _fake_download)

    ann = ClinVarAnnotator(data, builds=("GRCh38",))
    monkeypatch.setattr(ann, "_fetch_remote_signal_for_tsv", lambda: "md5:" + "0" * 32)
    with pytest.raises(RuntimeError, match="simulated mid-download crash"):
        ann.setup()
    assert len(leaked_dir) == 1 and leaked_dir[0].exists()

    swept = _sweep_dead_staging(data)
    assert swept == 1
    assert not leaked_dir[0].exists()
    assert (user_backup / "variant_summary.txt.gz").read_text(encoding="utf-8") == "user backup"
    assert (user_backup / "clinvar.GRCh37.sqlite").read_bytes() == b"user-backup-sqlite"


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX directory fd recovery path")
def test_posix_open_and_lock_does_not_double_close_on_mkdir_permission_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """If data_dir vanishes and mkdir raises PermissionError, fd is closed once (no EBADF)."""
    from allelix.databases import staging

    data = tmp_path / "data"
    data.mkdir()
    lock_path = data / staging.CACHE_LOCK_FILENAME
    closed_fds: list[int] = []
    real_open = os.open
    real_close = os.close
    real_stat = os.stat
    real_mkdir = Path.mkdir
    opened = False
    vanished = False

    def _spy_open(path: object, flags: int, *args: object, **kwargs: object) -> int:
        nonlocal opened
        if Path(str(path)) == lock_path:
            opened = True
        return real_open(path, flags, *args, **kwargs)  # type: ignore[arg-type]

    def _spy_close(fd: int) -> None:
        closed_fds.append(fd)
        real_close(fd)

    def _vanishing_stat(path: object, *args: object, **kwargs: object) -> os.stat_result:
        nonlocal vanished
        if opened and not vanished and Path(str(path)) == lock_path:
            vanished = True
            raise FileNotFoundError("lock vanished")
        return real_stat(path, *args, **kwargs)  # type: ignore[arg-type]

    def _denied_mkdir(self: Path, *args: object, **kwargs: object) -> None:
        if self == data and vanished:
            raise PermissionError("cannot recreate cache dir")
        real_mkdir(self, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(staging.os, "open", _spy_open)
    monkeypatch.setattr(staging.os, "close", _spy_close)
    monkeypatch.setattr(staging.os, "stat", _vanishing_stat)
    monkeypatch.setattr(Path, "mkdir", _denied_mkdir)

    with pytest.raises(PermissionError, match="cannot recreate cache dir"):
        staging._open_and_lock(data, exclusive=False, blocking=True)
    assert len(closed_fds) == 1


def test_fetch_testdata_zip_crc_check_and_identity_builder_keep_work_retry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """fetch_testdata.sh rejects CRC-corrupt ZIPs; identity builder --keep-work retry is safe."""
    import importlib.util
    import zipfile

    # 1. Verify the Python testzip() check in scripts/fetch_testdata.sh rejects CRC corruption.
    fetch_text = (_REPO / "scripts" / "fetch_testdata.sh").read_text(encoding="utf-8")
    assert "zf.testzip()" in fetch_text
    assert "unzip -tq" not in fetch_text

    good_zip = tmp_path / "good.zip"
    with zipfile.ZipFile(good_zip, "w", compression=zipfile.ZIP_STORED) as zf:
        zf.writestr("gwas.tsv", "hello world\n" * 50)
    bad_zip = tmp_path / "corrupt_crc.zip"
    raw = bytearray(good_zip.read_bytes())
    # Corrupt a stored payload byte so the member CRC-32 check fails.
    payload_offset = raw.index(b"hello world")
    raw[payload_offset] ^= 0xFF
    bad_zip.write_bytes(bytes(raw))

    check_code = (
        "import sys, zipfile\n"
        "with zipfile.ZipFile(sys.argv[1]) as zf:\n"
        "    bad = zf.testzip()\n"
        "if bad is not None:\n"
        '    sys.exit(f"Corrupt ZIP member: {bad}")\n'
    )
    ok_proc = subprocess.run([sys.executable, "-c", check_code, str(good_zip)], check=False)
    assert ok_proc.returncode == 0
    bad_proc = subprocess.run(
        [sys.executable, "-c", check_code, str(bad_zip)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad_proc.returncode != 0
    assert "Corrupt ZIP member" in bad_proc.stderr

    # 2. Verify build_rsid_identity_cache.py --keep-work retry yields identical non-empty output.
    data_dir = tmp_path / "caches"
    data_dir.mkdir()
    with contextlib.closing(sqlite3.connect(data_dir / "gwas.sqlite")) as conn:
        conn.executescript(GWAS_SCHEMA)
        conn.execute(
            "INSERT INTO gwas_associations (rsid, trait, risk_allele, p_value, study_accession) "
            "VALUES ('rs12345', 'Height', 'G', 1e-10, 'GCST1')"
        )
        conn.commit()

    vcf37 = tmp_path / "dbsnp37.vcf.gz"
    vcf38 = tmp_path / "dbsnp38.vcf.gz"
    vcf37.write_bytes(
        gzip.compress(
            b"##fileformat=VCFv4.2\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            b"NC_000001.10\t1000\trs12345\tA\tG\t.\t.\t.\n"
        )
    )
    vcf38.write_bytes(
        gzip.compress(
            b"##fileformat=VCFv4.2\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            b"NC_000001.11\t2000\trs12345\tA\tG\t.\t.\t.\n"
        )
    )

    script_path = _REPO / "scripts" / "build_rsid_identity_cache.py"
    spec = importlib.util.spec_from_file_location("build_rsid_identity_retry", script_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    work_dir = tmp_path / "work"
    out_db = tmp_path / "rsid_identity.sqlite"

    def _seed_universe(work: sqlite3.Connection, _data_dir: Path) -> int:
        work.execute("INSERT OR IGNORE INTO universe (rsid) VALUES ('rs12345')")
        work.commit()
        return 1

    monkeypatch.setattr(mod, "collect_universe", _seed_universe)
    argv = [
        "build_rsid_identity_cache.py",
        "--data-dir",
        str(data_dir),
        "--grch37-vcf",
        str(vcf37),
        "--grch38-vcf",
        str(vcf38),
        "--work-dir",
        str(work_dir),
        "--output",
        str(out_db),
        "--keep-work",
    ]
    monkeypatch.setattr(sys, "argv", argv)
    mod.main()
    with contextlib.closing(sqlite3.connect(out_db)) as conn:
        first_rows = conn.execute(
            "SELECT rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 FROM rsid_identity"
        ).fetchall()
    assert first_rows == [("rs12345", "1", 1000, "A", "G", 2000, "A", "G")]

    # Second run reuses candidates.*.tsv via --keep-work and must produce identical rows.
    mod.main()
    with contextlib.closing(sqlite3.connect(out_db)) as conn:
        second_rows = conn.execute(
            "SELECT rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 FROM rsid_identity"
        ).fetchall()
    assert second_rows == first_rows


def test_staging_cleanup_sweeps_integrity_sidecars_and_snpedia_skips_throwaway_stamp(
    tmp_path: Path,
) -> None:
    """Staging sweep and db clean handle .integrity files; raw SNPedia skips throwaway stamp."""
    from allelix.cli.db import _clean_plan, _sweep_dead_staging
    from allelix.databases.cache_state import integrity_stamp_path
    from allelix.databases.snpedia_loader import install_prebuilt_cache as install_snpedia
    from allelix.databases.snpedia_parser import _STRUCTURED_SCHEMA as SNPEDIA_SCHEMA
    from allelix.databases.staging import STAGING_MARKER_FILENAME

    # (a) Crashed .snpedia-<8>/ dir with marker, snpedia.sqlite, and snpedia.sqlite.integrity
    #     is swept by BOTH _clean_plan and _sweep_dead_staging.
    data1 = tmp_path / "data_clean"
    data1.mkdir()
    crashed_dir1 = data1 / ".snpedia-abcd1234"
    crashed_dir1.mkdir()
    (crashed_dir1 / STAGING_MARKER_FILENAME).write_text("snpedia\n", encoding="utf-8")
    (crashed_dir1 / "snpedia.sqlite").write_bytes(b"raw")
    (crashed_dir1 / "snpedia.sqlite.integrity").write_text('{"sha256":"0"}', encoding="utf-8")
    (crashed_dir1 / ".snpedia.sqlite.integrity.0123456789abcdef.tmp").write_text(
        "partial", encoding="utf-8"
    )
    remove, kept = _clean_plan(data1, keep_cadd=False)
    assert crashed_dir1 in remove and not kept

    swept1 = _sweep_dead_staging(data1)
    assert swept1 == 1
    assert not crashed_dir1.exists()

    # (b) Crashed root .gwas_genome_af.sqlite.integrity.<16hex>.tmp is swept cleanly.
    data2 = tmp_path / "data_root"
    data2.mkdir()
    root_tmp = data2 / ".gwas_genome_af.sqlite.integrity.0123456789abcdef.tmp"
    root_tmp.write_text("partial", encoding="utf-8")
    unrelated = data2 / ".unknown.sqlite.integrity.0123456789abcdef.tmp"
    unrelated.write_text("keep", encoding="utf-8")
    swept2 = _sweep_dead_staging(data2)
    assert swept2 == 1
    assert not root_tmp.exists()
    assert unrelated.exists()

    # (c) Raw SNPedia pre-parse staging does not write a throwaway .integrity sidecar.
    raw_src = tmp_path / "raw_snpedia.sqlite"
    with contextlib.closing(sqlite3.connect(raw_src)) as conn:
        conn.executescript(SNPEDIA_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count) "
            "VALUES ('snpedia', 'https://example.invalid', '2026-01', '2026-01-01', 0)"
        )
        conn.commit()
    gz_path = tmp_path / "snpedia.sqlite.gz"
    gz_path.write_bytes(gzip.compress(raw_src.read_bytes()))
    staging_dir = tmp_path / ".snpedia-deadbeef"
    staging_dir.mkdir()
    staged_db = staging_dir / "snpedia.sqlite"
    install_snpedia(
        gz_path,
        staged_db,
        source_url="https://example.invalid/snpedia.sqlite.gz",
        remote_signal="sha256:" + ("a" * 64),
    )
    assert staged_db.is_file()
    assert not integrity_stamp_path(staged_db).exists()


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX NFS-safe flock locking")
@pytest.mark.parametrize("err_code", [errno.ENOSYS, errno.EOPNOTSUPP, errno.ENOLCK])
def test_posix_cache_lock_uses_writable_lockfile_and_handles_unsupported_fs(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
    err_code: int,
) -> None:
    """POSIX opens .allelix.lock O_CREAT|O_RDWR; unsupported FS warns & skips on_exclusive."""
    import logging

    from allelix.databases import staging

    data = tmp_path / "data"
    data.mkdir()
    lock_path = data / staging.CACHE_LOCK_FILENAME

    # 1. Verify POSIX opens regular .allelix.lock with O_CREAT | O_RDWR (NFS-safe).
    seen_flags: list[tuple[Path, int]] = []
    real_open = os.open

    def _spy_open(path: object, flags: int, *args: object, **kwargs: object) -> int:
        seen_flags.append((Path(str(path)), flags))
        return real_open(path, flags, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(staging.os, "open", _spy_open)
    with staging.cache_writer_lock(data):
        assert lock_path.is_file()
    assert seen_flags == [(lock_path, os.O_CREAT | os.O_RDWR)]
    monkeypatch.setattr(staging.os, "open", real_open)

    # 2. Unsupported locking errno logs warning and yields cleanly across all 3 lock contexts,
    #    skipping on_exclusive in cache_update_lock (fail-safe when exclusivity is unverified).
    def _unsupported_lock(
        _fd: int, *, exclusive: bool, blocking: bool, update_exclusive: bool = False
    ) -> None:
        raise OSError(err_code, os.strerror(err_code))

    monkeypatch.setattr(staging, "_acquire_os_lock", _unsupported_lock)
    swept: list[bool] = []
    with caplog.at_level(logging.WARNING, logger="allelix.databases.staging"):
        with staging.cache_writer_lock(data):
            pass
        with staging.cache_exclusive_lock(data) as locked:
            assert locked is False
        with staging.cache_update_lock(data, on_exclusive=lambda: swept.append(True)):
            pass
    assert swept == []
    assert any("Advisory file locking is unsupported" in rec.message for rec in caplog.records)

    # 2b. db clean surfaces lock-less fallback directly on CLI stderr (even under --yes)
    #     and documents it in --help; --dry-run does not acquire the lock or warn.
    (data / "gwas.sqlite").write_bytes(b"placeholder")
    runner = CliRunner()
    help_res = runner.invoke(main, ["db", "clean", "--help"])
    assert help_res.exit_code == 0, help_res.output
    assert "advisory file locking" in help_res.output.lower()

    dry_res = runner.invoke(main, ["db", "clean", "--data-dir", str(data), "--dry-run"])
    assert dry_res.exit_code == 0, dry_res.output
    assert "without an OS lock" not in dry_res.stderr
    assert (data / "gwas.sqlite").exists()

    clean_res = runner.invoke(main, ["db", "clean", "--data-dir", str(data), "--yes"])
    assert clean_res.exit_code == 0, clean_res.output
    assert "advisory file locking is unsupported" in clean_res.stderr.lower()
    assert "without an os lock" in clean_res.stderr.lower()
    assert not (data / "gwas.sqlite").exists()

    # 3. BlockingIOError and PermissionError STILL fail closed.
    def _busy_lock(
        _fd: int, *, exclusive: bool, blocking: bool, update_exclusive: bool = False
    ) -> None:
        if exclusive:
            raise BlockingIOError(errno.EAGAIN, "busy")

    monkeypatch.setattr(staging, "_acquire_os_lock", _busy_lock)
    with pytest.raises(staging.CacheLockError), staging.cache_exclusive_lock(data):
        pass
    with staging.cache_update_lock(data, on_exclusive=lambda: swept.append(True)):
        pass
    assert swept == []

    def _denied_lock(
        _fd: int, *, exclusive: bool, blocking: bool, update_exclusive: bool = False
    ) -> None:
        raise PermissionError(errno.EACCES, "permission denied")

    monkeypatch.setattr(staging, "_acquire_os_lock", _denied_lock)
    with pytest.raises(PermissionError), staging.cache_writer_lock(data):
        pass


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX permissions")
def test_posix_readonly_lock_fallback_and_error_handling(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Shared-dir O_RDONLY lock fallback handles 0444 lock files, NFS EBADF, and access errors."""
    import allelix.databases.staging as staging

    data = tmp_path / "shared"
    data.mkdir()
    lock_file = data / staging.CACHE_LOCK_FILENAME
    lock_file.write_bytes(b"")

    # Simulate another user owning a 0444 .allelix.lock (O_RDWR fails with PermissionError,
    # O_RDONLY succeeds and flock still works).
    real_open = os.open

    def _open_ro_fallback(path: object, flags: int, mode: int = 0o777) -> int:
        if Path(str(path)) == lock_file and (flags & os.O_RDWR):
            raise PermissionError(errno.EACCES, "permission denied", str(path))
        return real_open(str(path), flags, mode)

    monkeypatch.setattr(os, "open", _open_ro_fallback)
    with staging.cache_writer_lock(data):
        pass
    with staging.cache_exclusive_lock(data) as locked:
        assert locked is True

    # On NFS, flock(LOCK_EX) on an O_RDONLY fallback fd returns EBADF -> proceed unlocked.
    def _ebadf_lock(
        _fd: int, *, exclusive: bool, blocking: bool, update_exclusive: bool = False
    ) -> None:
        if exclusive:
            raise OSError(errno.EBADF, "bad file descriptor")

    monkeypatch.setattr(staging, "_acquire_os_lock", _ebadf_lock)
    with staging.cache_exclusive_lock(data) as locked:
        assert locked is False

    # Unreadable lock file (both O_RDWR and O_RDONLY fail) raises CacheLockError cleanly.
    def _open_all_denied(path: object, flags: int, mode: int = 0o777) -> int:
        if Path(str(path)) == lock_file:
            raise PermissionError(errno.EACCES, "permission denied", str(path))
        return real_open(str(path), flags, mode)

    monkeypatch.setattr(os, "open", _open_all_denied)
    with (
        pytest.raises(staging.CacheLockError, match="--no-update"),
        staging.cache_writer_lock(data),
    ):
        pass

    # Missing lock file when O_CREAT|O_RDWR raises PermissionError also raises CacheLockError.
    lock_file.unlink()
    with (
        pytest.raises(staging.CacheLockError, match="--no-update"),
        staging.cache_writer_lock(data),
    ):
        pass


def test_emit_lock_wait_notice_routes_through_progress_json_when_active(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Lock wait notice emits NDJSON under --progress-json and plain stderr otherwise."""
    import io
    import json

    from allelix.cli._helpers import _emit_lock_wait_notice
    from allelix.cli._progress import ProgressEmitter, _active_emitter

    # Plain CLI mode writes one notice to stderr.
    _emit_lock_wait_notice(tmp_path)
    captured = capsys.readouterr()
    assert "Waiting for another allelix process" in captured.err

    # Active --progress-json emitter writes valid NDJSON only (zero plain text on stderr).
    buf = io.StringIO()
    emitter = ProgressEmitter(stream=buf)
    token = _active_emitter.set(emitter)
    try:
        _emit_lock_wait_notice(tmp_path)
    finally:
        _active_emitter.reset(token)
    assert capsys.readouterr().err == ""
    event = json.loads(buf.getvalue().strip())
    assert event["status"] == "progress"
    assert "Waiting for another allelix process" in event["message"]


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX flock semantics")
def test_db_clean_prompt_does_not_hold_lock_and_shared_lock_emits_wait_notice(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """db clean must not hold cache_exclusive_lock while waiting at click.confirm."""
    import click

    import allelix.databases.staging as staging

    data = tmp_path / "data"
    data.mkdir()
    (data / "gwas.sqlite").write_bytes(b"dummy")

    prompt_checked: list[bool] = []

    def _confirm_while_checking_lock(_msg: str, default: bool = False) -> bool:
        del default
        # A concurrent writer lock must succeed without blocking during the prompt!
        with staging.cache_writer_lock(data):
            prompt_checked.append(True)
        return True

    monkeypatch.setattr(click, "confirm", _confirm_while_checking_lock)
    res = CliRunner().invoke(main, ["db", "clean", "--data-dir", str(data)])
    assert res.exit_code == 0, res.output
    assert prompt_checked == [True]
    assert not (data / "gwas.sqlite").exists()

    # If files disappear between prompt and lock acquisition, db clean finishes cleanly.
    (data / "gwas.sqlite").write_bytes(b"dummy")

    def _confirm_and_remove(_msg: str, default: bool = False) -> bool:
        del default
        (data / "gwas.sqlite").unlink()
        return True

    monkeypatch.setattr(click, "confirm", _confirm_and_remove)
    res2 = CliRunner().invoke(main, ["db", "clean", "--data-dir", str(data)])
    assert res2.exit_code == 0, res2.output
    assert "Nothing to clean" in res2.output

    # Blocking on cache_writer_lock / cache_update_lock invokes on_wait once before blocking.
    waits: list[str] = []
    calls = {"n": 0}
    real_open_and_lock = staging._open_and_lock

    def _busy_once(
        d: Path, *, exclusive: bool, blocking: bool, update_exclusive: bool = False
    ) -> int | None:
        if not blocking:
            calls["n"] += 1
            raise BlockingIOError(errno.EAGAIN, "busy")
        return real_open_and_lock(
            d, exclusive=exclusive, blocking=True, update_exclusive=update_exclusive
        )

    monkeypatch.setattr(staging, "_open_and_lock", _busy_once)
    with staging.cache_writer_lock(data, on_wait=lambda: waits.append("writer")):
        pass
    with staging.cache_update_lock(data, on_wait=lambda: waits.append("update")):
        pass
    assert waits == ["writer", "update"]
