"""Records with disjoint changes at one position are named each on its own, as in 2.7.1.

``1:777201 G>A 0/1`` writes R1 beside the deletion ``GA>G 0/1`` (ID ``.``)
after the same padding base: the two change different reference bases, a
compound haplotype. The SNV keeps R1, its ClinVar finding is labelled R1 and
extract answers R1 with the SNV's ``G/A``, though ClinVar's deletion row (or
the identity table's deletion row) also carries R1 (formats.md: each record
is read on its own, as 2.7.1 read every indel record). Where the deletion is
read first, it answers R1 in extract too, by file order, as in 2.7.1.
"""

from __future__ import annotations

import pytest
from sibling_naming_caches import P38, R1, analyze, caches, extract_genotypes, findings, vcf

CASES = {
    "clinvar_row_of_the_deletion_carries_it": dict(
        clinvar=[("", "1", P38, "G", "A"), (R1, "1", P38, "GA", "G")], identity=[]
    ),
    "identity_places_it_on_the_deletion": dict(
        clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "GA", "G")],
        identity=[(R1, "1", P38, "GA", "G")],
    ),
}


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("case", list(CASES))
def test_the_snv_keeps_its_written_rsid(tmp_path, case, reverse):
    spec = CASES[case]
    data = caches(
        tmp_path / "data", clinvar=spec["clinvar"], identity=spec["identity"], identity_on=True
    )
    rows = [("1", P38, R1, "G", "A", "0/1"), ("1", P38, ".", "GA", "G", "0/1")]
    if reverse:
        rows.reverse()
    src = vcf(tmp_path / "in.vcf", rows)
    report = analyze(data, src, tmp_path / "o.json")
    assert (R1, "A") in findings(report, "clinvar"), findings(report, "clinvar")
    # with the deletion read first, both records answer R1 (its own ClinVar row or
    # placement names it) and extract shows the first, the deletion, as 2.7.1 did
    assert extract_genotypes(data, src, [R1])[R1] == ("GA/G" if reverse else "G/A")
