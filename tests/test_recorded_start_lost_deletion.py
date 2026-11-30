"""An in-frame deletion that loses the start is named as VEP 116 names it.

VEP clips the residues its two peptides share at the start and writes the
first changed one with "?" (AQP5 TGAA>T: p.Lys3?; RASA2 TGGC>T: p.Ala5?;
MTRR TGAG>T: p.Arg3?), beside start_lost, start_retained_variant and
inframe_deletion.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = [
    c
    for c in cases("start_lost_deletion")
    if "inframe_deletion" in c["expected"]["consequence_terms"]
]


def test_the_three_inframe_deletions_are_recorded():
    assert sorted(c["label"] for c in CASES) == ["AQP5-Lys3?", "MTRR-Arg3?", "RASA2-Ala5?"]


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_lost_start_deletion_matches_the_recorded_answer(case, output):
    assert_recorded(case, output)


FRAMESHIFTS = [
    c
    for c in cases("start_lost_deletion")
    if "frameshift_variant" in c["expected"]["consequence_terms"]
]


def test_the_two_start_lost_frameshifts_are_recorded():
    assert sorted(c["label"] for c in FRAMESHIFTS) == ["DDX3X-His3_?2", "PANK2-Gly3?"]


@pytest.mark.parametrize("case", FRAMESHIFTS, ids=[c["label"] for c in FRAMESHIFTS])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_start_lost_frameshift_keeps_vep_s_terms_and_has_no_protein_name(case, output):
    # VEP 116 names PANK2's p.Gly3? and DDX3X's malformed p.His3_?2; nothing in the change
    # tells the two apart, so a start-lost frameshift whose name is not p.Met1? is not named
    # (p.Met1? is kept). Terms and HGVSc stay VEP's.
    assert_recorded({**case, "expected": {**case["expected"], "hgvsp": ""}}, output)
