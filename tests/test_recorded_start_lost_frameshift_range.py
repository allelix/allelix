"""A start-lost frameshift whose protein change spans more than one residue has no name.

VEP 116 writes such a change in a range form that is not a valid name
(DERPC and TMEM217B TTC>AA, Protein_position 1-2: p.Met1_?2; its reply batches
b0315 and b0689 of the stop-region replay, IDs s63180 and s137914). One whose
change is the start codon's residue alone keeps VEP's p.Met1? (Protein_position
1). Terms and HGVSc stay VEP's.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

RANGE = cases("start_lost_frameshift_range")
MET1 = cases("start_lost_frameshift_met1")


@pytest.mark.parametrize("case", RANGE, ids=[c["label"] for c in RANGE])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_two_residue_start_lost_frameshift_has_no_name(case, output):
    assert case["expected"]["hgvsp"].endswith(":p.Met1_?2")
    assert_recorded({**case, "expected": {**case["expected"], "hgvsp": ""}}, output)


@pytest.mark.parametrize("case", MET1, ids=[c["label"] for c in MET1])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_one_residue_start_lost_frameshift_keeps_p_met1(case, output):
    assert_recorded(case, output)
