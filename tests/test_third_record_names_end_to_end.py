"""End to end, a record read third at a call's position can reject the call's written name.

``G>A`` writes R1 beside ``G>T`` and ``G>C`` at ``0/0``; the identity table
places R1 on C. ClinVar's row for A is reported without an rsID, whether A is
a plain record or a gVCF's ``A,<NON_REF>``, and whether C is read second or
third, on both builds. Only the contract helpers are used, so the same file
reads any earlier tree.
"""

from __future__ import annotations

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, vcf


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("alt_field", ["A", "A,<NON_REF>"])
@pytest.mark.parametrize("late_c", [False, True])
def test_the_third_record_rejects_the_first_records_name_end_to_end(
    tmp_path, build, alt_field, late_c
):
    pos = P38 if build == "GRCh38" else P37
    data = caches(tmp_path / "data", identity=[(R1, P38, "G", "C")], clinvar=[("", P38, "G", "A")])
    neighbors = [(pos, ".", "G", "T", "0/0"), (pos, ".", "G", "C", "0/0")]
    if not late_c:
        neighbors.reverse()
    source = vcf(tmp_path / "input.vcf", [(pos, R1, "G", alt_field, "0/1"), *neighbors])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    clinvar = {(a["rsid"], a["alt"]) for a in report["annotations"] if a["source"] == "clinvar"}
    assert clinvar == {("", "A")}, clinvar
