"""A sibling record whose GT names only REF and missing is consistent with the passing record.

vt decompose writes ``G A,T`` called ``0/1`` as ``0/1`` + ``0/.`` (phased:
``0|1`` + ``0|.``). The ``0/.`` record says nothing about T, so the call is the
passing record's own genotype, ``G/A``, for every source, as the bcftools form
``0/1`` + ``0/0`` gives it; the site is not counted in ``split_site_calls``.
A fully missing ``./.`` sibling says nothing about the other copy, which could
hold the other ALT: a passing ``0/1`` beside it stays a half call.
"""

import pytest
from single_locus_source_caches import P38, R1, analyze, caches, found, vcf


@pytest.mark.parametrize(
    "gts", [("0/1", "0/."), ("0|1", "0|."), ("0/.", "0/1"), ("1/0", "./0"), ("1|0", ".|0")]
)
def test_a_heterozygote_beside_a_ref_and_missing_sibling_keeps_its_genotype(tmp_path, gts):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A")],
        identity=[(R1, P38, "G", "A")],
        pharmgkb=[(R1, "AG")],
        snpedia=[(R1, "A", "G")],
    )
    first, second = gts
    rows = (
        [(P38, ".", "G", "A", first), (P38, ".", "G", "T", second)]
        if "1" in first
        else [(P38, ".", "G", "T", first), (P38, ".", "G", "A", second)]
    )
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json")
    assert found(report, "clinvar") == {(R1, "A", "heterozygous")}
    assert found(report, "pharmgkb") and found(report, "snpedia")
    codes = {w["code"] for w in report["report_warnings"]}
    assert "split_site_calls" not in codes, codes


def test_a_heterozygote_beside_a_fully_missing_sibling_stays_a_half_call(tmp_path):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")], identity=[(R1, P38, "G", "A")])
    rows = [(P38, ".", "G", "A", "0/1"), (P38, ".", "G", "T", "./.")]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json")
    assert found(report, "clinvar") == {(R1, "A", "half_call")}
