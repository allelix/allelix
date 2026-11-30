"""In one phase set, a REF-and-missing sibling must put its REF on the heterozygote's REF copy.

``0|1`` with ``0|.``, and ``1|0`` with ``.|0``, are vt's phased form of one
heterozygote; ``0|1`` with ``.|0`` says haplotype 2 is REF where the other
record says it is the ALT, so the site is a half call.
"""

import pytest
from single_locus_source_caches import P38, R1, analyze, caches, found, vcf


@pytest.mark.parametrize(
    ("called", "sibling", "whole"),
    [("0|1", "0|.", True), ("1|0", ".|0", True), ("0|1", ".|0", False), ("1|0", "0|.", False)],
)
def test_a_phased_sibling_must_put_its_ref_on_the_ref_haplotype(tmp_path, called, sibling, whole):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A")],
        identity=[(R1, P38, "G", "A")],
        pharmgkb=[(R1, "AG")],
        snpedia=[(R1, "A", "G")],
    )
    rows = [(P38, ".", "G", "A", called), (P38, ".", "G", "T", sibling)]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json")
    zygosity = "heterozygous" if whole else "half_call"
    assert found(report, "clinvar") == {(R1, "A", zygosity)}
    assert bool(found(report, "pharmgkb")) == whole, report["annotations"]
