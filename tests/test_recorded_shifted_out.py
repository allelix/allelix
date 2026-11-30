"""Insertion and deletion mirrors shifted into untranslated sequence omit HGVSp."""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("shifted_out")


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("reflected", [False, True], ids=["recorded", "opposite-strand"])
def test_shifted_out_matches_recorded_answer(case, output, reflected):
    assert_recorded(case, output, reflected)
