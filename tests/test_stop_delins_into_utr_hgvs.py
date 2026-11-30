"""A stop-lost delins into the UTR keeps VEP's empty protein field, with its reason stated."""

import re
from pathlib import Path

import pytest
from recorded_consequence_helpers import assert_recorded, cases

RECORDED = [c for c in cases("stop_region") if c["family"] == "cds_utr"]


@pytest.mark.parametrize("case", RECORDED, ids=lambda c: c["label"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_stop_lost_delins_crossing_into_the_utr_matches_the_recorded_vep_answer(case, output):
    assert_recorded(case, output)


def test_empty_protein_for_a_delins_crossing_the_cds_end_is_documented():
    text = (Path(__file__).resolve().parents[1] / "docs" / "formats.md").read_text()
    bullets = [" ".join(x.split()) for x in re.findall(r"(?ms)^  - (.*?)(?=^  - |^- |\Z)", text)]
    assert any(
        all(word in bullet for word in ("delins", "3' UTR", "stop_lost", "no HGVSp", "VEP"))
        for bullet in bullets
    )
