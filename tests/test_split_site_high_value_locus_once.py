"""A contradicting site named under a high-value rsID is not also named by its locus.

Two rules together: records G>A 1/1 + G>C 0/1 with dot IDs at rs4680's
identity placement, where ClinVar's P/LP rows have no rsID, were listed twice,
under rs4680 and under the locus, and the console counted two sites. The site
is already named under an rsID, so the locus entry is left out; the P/LP row
stays as rs4680's evidence. A site named under no rsID keeps its locus entry.
"""

import sqlite3
from contextlib import closing

import pytest
from split_site_contract_helpers import BUILDS, POS, by_source, data_dir, record, run, write_vcf

HV = "rs4680"


def _data(path, *, placed=True):
    """P/LP rows at the site without an rsID; rs4680 placed there unless not ``placed``."""
    data = data_dir(path, identity=True, rsid=HV, pathogenic=True, alts="AC")
    for name in ("clinvar.GRCh37.sqlite", "clinvar.GRCh38.sqlite"):
        with closing(sqlite3.connect(data / name)) as conn, conn:
            conn.execute("UPDATE clinvar_variants SET rsid=''")
    if not placed:
        with closing(sqlite3.connect(data / "rsid_identity.sqlite")) as conn, conn:
            conn.execute("UPDATE rsid_identity SET pos37=pos37+1, pos38=pos38+1")
    return data


def _run(tmp_path, build, data):
    rows = [record("A", "1/1", rsid="."), record("C", "0/1", rsid=".")]
    return run(
        data,
        write_vcf(tmp_path / "input.vcf", build, rows),
        tmp_path / "out.json",
        build,
        extra=("--show-unchecked",),
    )


def _named(report):
    return [r for r in report.get("high_value_unchecked", []) if r.get("reason") == "split_site"]


@pytest.mark.parametrize("build", BUILDS)
def test_site_named_under_the_high_value_rsid_has_no_locus_entry(tmp_path, build):
    report, text = _run(tmp_path, build, _data(tmp_path / "data"))
    assert all(not found for found in by_source(report).values()), "Still withheld"
    locus = f"1:{POS[build]}"
    named = _named(report)
    assert [r["rsid"] for r in named] == [HV], "Named once, under the high-value rsID"
    assert f"{locus} (SYNGENE)" in named[0]["message"], "The P/LP row is its evidence"
    assert locus not in [r["rsid"] for r in report.get("high_value_unchecked", [])]
    flat = " ".join(text.split())
    assert f"{locus} (SYNGENE)" in flat
    assert f"⚠ {locus}:" not in text, "No console line names the site by its locus"
    assert "Warning: 1 high-value or Pathogenic site(s) could not be checked:" in flat


@pytest.mark.parametrize("build", BUILDS)
def test_site_with_no_rsid_keeps_its_locus_entry(tmp_path, build):
    report, _text = _run(tmp_path, build, _data(tmp_path / "data", placed=False))
    assert [r["rsid"] for r in _named(report)] == [f"1:{POS[build]}"]
