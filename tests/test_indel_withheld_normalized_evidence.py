"""A withheld site's carried allele names its own normalized pathogenic row."""

import sqlite3
from contextlib import closing

import pytest
from indel_split_helpers import OTHER, POS, RS, analyze, data, findings, minimal, source

FOREIGN = "rs880271299"
SHAPES = {
    "padded_base": (("GA", "TA"), ("GA", "A")),
    "shared_frame_base": (("G", "T"), ("GA", "A")),
    "shifted_deletion": (("GACT", "GAT"), ("GACT", "GT")),
}


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("shape", SHAPES)
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("written", [False, True])
@pytest.mark.parametrize("carried_row", [True, False])
def test_withheld_site_uses_only_its_carried_normalized_pathogenic_row(
    tmp_path, build, shape, reverse, written, carried_row
):
    first, second = SHAPES[shape]
    # Start with distinct ready rows; replace their keys independently below.
    root = data(tmp_path / "data", "G", ("A", "C"))
    for assembly, position in POS.items():
        with closing(sqlite3.connect(root / f"clinvar.{assembly}.sqlite")) as conn, conn:
            at, ref, alt = minimal(position, *first)
            if not carried_row:
                at, ref, alt = minimal(at, ref, "TTT")
            conn.execute(
                "UPDATE clinvar_variants SET position=?, ref=?, alt=? WHERE rsid=?",
                (at, ref, alt, RS),
            )
            at, ref, alt = minimal(position, *second)
            conn.execute(
                "UPDATE clinvar_variants SET position=?, ref=?, alt=?, "
                "clinical_significance='Benign', aggregate='Benign' WHERE rsid=?",
                (at, ref, alt, OTHER),
            )

    rid = FOREIGN if written else "."
    target = (*first, rid, "1/1", "PASS", ".")
    sibling = (*second, rid, "0/1", "PASS", ".")
    # Verify positional evidence independently of an unrelated written name.
    standalone = source(
        tmp_path / "standalone.vcf",
        build,
        "G",
        ("A", "C"),
        rows=[(*first, ".", "1/1", "PASS", ".")],
    )
    control = analyze(root, standalone, tmp_path / "standalone.json", build)
    matched = [a for a in findings(control, "clinvar") if a["rsid"] == RS]
    assert bool(matched) is carried_row, "The ordinary carried-row control must be real"

    rows = [target, sibling]
    if reverse:
        rows.reverse()
    path = source(tmp_path / "withheld.vcf", build, "G", ("A", "C"), rows=rows)
    report = analyze(root, path, tmp_path / "withheld.json", build)
    assert not report["annotations"]
    assert report["input"]["total_variants"] == 2, "Only the unrelated flanks remain"
    counted = [w for w in report["report_warnings"] if w["code"] == "split_site_calls"]
    assert len(counted) == 1 and counted[0]["count"] == 2
    named = [
        item for item in report.get("high_value_unchecked", []) if item["reason"] == "split_site"
    ]
    if carried_row:
        assert len(named) == 1, "A carried normalized P/LP row must name the withheld site"
        assert named[0]["rsid"] == (FOREIGN if written else RS)
        if written:
            assert RS in str(named[0]) and "VERIFYGENE" in str(named[0])
        else:
            assert named[0]["gene"] == "VERIFYGENE"
    else:
        assert named == [], "An uncarried P/LP row must not name the site"
