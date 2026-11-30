"""A change over a transcript end has no HGVSc; its terms are VEP 116's recorded ones.

VEP 116 names such a change by its clipped part inside the transcript (HBB
``TGTAAG>TTT`` as ``c.-49C>A``), which misdescribes it: Allelix writes no
HGVSc. VEP's own name is kept beside each case as ``vep_hgvsc``.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("transcript_edge")


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("reflected", [False, True], ids=["recorded", "opposite-strand"])
def test_transcript_edge_matches_recorded_answer(case, output, reflected):
    assert_recorded(case, output, reflected)
