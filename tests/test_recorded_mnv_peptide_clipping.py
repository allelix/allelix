"""Same-length edits preserve the recorded VEP peptide clipping and unchanged controls."""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("mnv_peptide_clipping")


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("reflected", [False, True])
def test_mnv_protein_name_matches_the_recorded_answer(case, output, reflected):
    assert_recorded(case, output, reflected)
