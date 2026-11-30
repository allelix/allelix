# Database text ending in a backslash, and the CHANGELOG note on the ASCII console.
#
# The comment on each test says what it checks and how 2.6.1 behaved.
#
# Synthetic data only; no network (subprocesses run with --no-update).

from __future__ import annotations

import contextlib
import os
import re
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner

import allelix
from allelix.annotators.clinvar import clinvar_db_filename
from allelix.cli import main
from test_annotation_parity_and_named_disclosures import _mthfr, _vcf

# The source tree of the allelix under test.
REPO = Path(__file__).resolve().parents[1]

# A POSIX ASCII locale as the 2.6.2 CHANGELOG means it: stdout ascii/surrogateescape.
C_LOCALE = {"LC_ALL": "C", "LANG": "C", "PYTHONUTF8": "0", "PYTHONCOERCECLOCALE": "0"}
CLINVAR_ONLY = (
    "[sources]\nclinvar = true\npharmgkb = false\nsnpedia = false\ngwas = false\n"
    "gnomad = false\nalphamissense = false\ncadd = false\nrsid_identity = true\n"
)
CHILD = (
    "import sys; from allelix.cli import main; "
    "print(f'streams: {sys.stdout.encoding}/{sys.stdout.errors}', file=sys.stderr); "
    "sys.argv = ['allelix', *sys.argv[1:]]; main()"
)


def _child_env(**extra: str) -> dict[str, str]:
    env = {
        k: v
        for k, v in os.environ.items()
        if not k.startswith(("LC_", "LANG", "PYTHONIO", "PYTHONUTF8", "PYTHONCOERCE"))
    }
    env.update(extra, PYTHONPATH=str(REPO))
    return env


def _allelix(*args: str, env: dict[str, str]) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(
        [sys.executable, "-c", CHILD, *args],
        capture_output=True,
        env=env,
        timeout=180,
        check=False,
    )


def _data(tmp_path: Path, *, config: str | None = None) -> tuple[Path, int]:
    data = tmp_path / "data"
    pos = _mthfr(data, "GRCh37")
    if config is not None:
        (data / "config.toml").write_text(config)
    return data, pos


# ---------------------------------------------------------------------------
# rich.markup.escape() doubles a trailing backslash, so database text that ends
# in "\" would be shown with two backslashes wherever the escaped text is not
# followed by a closing tag (table cells, "(version ...)"). It is shown as
# written ("GENE\", not "GENE\\"). 2.6.1 did not escape the text and printed it
# as written.
# ---------------------------------------------------------------------------
def test_database_text_ending_in_a_backslash_is_shown_as_written(tmp_path):
    data, pos = _data(tmp_path)
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as conn:
        conn.execute("UPDATE gwas_associations SET trait = 'Trait ends \\'")
        conn.commit()
    with contextlib.closing(sqlite3.connect(data / clinvar_db_filename("GRCh37"))) as conn:
        conn.execute("UPDATE clinvar_variants SET condition = 'Condition ends \\', gene = 'GENE\\'")
        conn.commit()
    vcf = _vcf(tmp_path / "input.vcf", [("rs1801133", "1", pos, "G", "A", "0/1", ".")])
    args = [
        "analyze", str(vcf), "--build", "grch37", "--data-dir", str(data), "--no-update",
        "--min-magnitude", "0", "--gwas-min-magnitude", "0",
    ]
    result = CliRunner(env={"COLUMNS": "300"}).invoke(main, args)
    assert result.exit_code == 0, result.output
    out = result.output
    assert "Condition ends \\" in out and "Trait ends \\" in out and "GENE\\" in out
    assert "\\\\" not in out, [line for line in out.splitlines() if "\\\\" in line]


# ---------------------------------------------------------------------------
# The CHANGELOG names every setting that makes the console ASCII. On the
# supported Pythons (>=3.12) LC_ALL=C alone turns on UTF-8 mode (PEP 540), so
# stdout is utf-8/surrogateescape and 2.6.1 did not crash; the crash needs
# PYTHONUTF8=0 as well, so a trigger given as "a POSIX ASCII locale (LC_ALL=C,
# with PYTHONIOENCODING unset)" alone is not enough. 2.6.1 has no 2.6.2 section.
# ---------------------------------------------------------------------------
def test_changelog_names_the_setting_that_makes_the_console_ascii():
    probe = subprocess.run(
        [sys.executable, "-c", "import sys; print(sys.stdout.encoding, sys.stdout.errors)"],
        capture_output=True,
        env=_child_env(LC_ALL="C"),
        check=True,
    )
    assert probe.stdout.split() == [b"utf-8", b"surrogateescape"]  # LC_ALL=C alone is not ASCII
    text = (REPO / "CHANGELOG.md").read_text(encoding="utf-8")
    section = text.split("## [2.6.2]", 1)[1].split("\n## [", 1)[0]
    entry = next(p for p in section.split("\n- ") if "UnicodeEncodeError" in p)
    assert "PYTHONUTF8" in entry or "-X utf8" in entry, entry
