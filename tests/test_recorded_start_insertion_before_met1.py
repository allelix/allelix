"""An in-frame insertion before Met1 that loses the start has no protein name.

VEP 116 reads these as start_lost + start_retained_variant with the change at
residue 1 alone, and writes them in a range form that is no valid name
(p.Leu1_?0, p.His1_?0). The terms are VEP's; the name is VEP's or none.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("start_insertion_before_met1")
CONTROLS = cases("start_lost_frameshift_met1")


def test_the_witnesses_are_vep_range_forms_at_residue_one():
    assert len(CASES) == 24
    assert {c["transcript"] for c in CASES} == {"ENST00000003084.11", "ENST00000335295.4"}
    for c in CASES:
        assert c["protein_start"] == c["protein_end"] == 1
        assert c["vep_hgvsp"].endswith("1_?0")
        assert c["amino_acids"].startswith("M/") and c["amino_acids"].endswith("M")
        assert set(c["expected"]["consequence_terms"]) == {"start_lost", "start_retained_variant"}
        assert c["expected"]["hgvsp"] == ""


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_an_insertion_before_met1_has_no_protein_name(case, output):
    assert_recorded(case, output)


@pytest.mark.parametrize("case", CONTROLS, ids=[c["label"] for c in CONTROLS])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_start_lost_frameshift_at_residue_one_keeps_p_met1(case, output):
    assert case["expected"]["hgvsp"].endswith(":p.Met1?")
    assert_recorded(case, output)
