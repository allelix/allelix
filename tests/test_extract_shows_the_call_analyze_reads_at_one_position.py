"""extract shows the call analyze reads when a 0/0 record of the other ALT comes first.

bcftools norm -m- writes a ``0/2`` call on ``G A,T`` as ``G A 0/0`` then
``G T 0/1``, copying the ID to both records. analyze reads the ``G/T`` call
under that rsID, so extract shows ``G/T``, not the ``0/0`` record's ``G/G``,
whether or not the identity table or gnomAD places the rsID. The same holds
for ``GA>G 0/0`` then ``GAA>G 1/1``.
"""

from __future__ import annotations

import pytest
from sibling_naming_caches import P38, R1, analyze, caches, extract_genotypes, findings, vcf

SHAPES = {
    "bcftools_0_2_split": (
        [("1", P38, R1, "G", "A", "0/0"), ("1", P38, R1, "G", "T", "0/1")],
        [("", "1", P38, "G", "T")],
        ("T", "G/T"),
    ),
    "deletions_0_0_then_1_1": (
        [("1", P38, R1, "GA", "G", "0/0"), ("1", P38, R1, "GAA", "G", "1/1")],
        [("", "1", P38, "GAA", "G")],
        ("G", "G/G"),
    ),
}


@pytest.mark.parametrize("shape", list(SHAPES))
def test_an_unplaced_rsid_shows_the_call(tmp_path, shape):
    rows, clinvar, (alt, shown) = SHAPES[shape]
    data = caches(tmp_path / "data", clinvar=clinvar, identity_on=True)
    src = vcf(tmp_path / "in.vcf", rows)
    report = analyze(data, src, tmp_path / "o.json")
    assert (R1, alt) in findings(report, "clinvar")
    assert extract_genotypes(data, src, [R1])[R1] == shown
