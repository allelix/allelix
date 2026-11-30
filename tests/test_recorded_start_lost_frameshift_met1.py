"""A frameshift that loses the start keeps VEP 116's p.Met1?, where that is its name."""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("start_lost_frameshift_met1")


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_start_lost_frameshift_keeps_p_met1(case, output):
    assert case["expected"]["hgvsp"].endswith(":p.Met1?")
    assert_recorded(case, output)
