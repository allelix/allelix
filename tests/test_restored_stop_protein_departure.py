"""A restored stop must not be described as an extension with no known stop."""

from pathlib import Path

import pytest
from consequence_shape_helpers import Scene
from recorded_consequence_helpers import assert_recorded, cases
from test_stop_mnv_protein_anchor import _protein

# Retain VEP's exact replies in the fixture. Its delextTer? does not describe
# the translated protein here, so only HGVSp is deliberately omitted.
# One of them (ATP7B TCAG>T) restores the stop at its old position, so its protein is
# unchanged: the unchanged-stop terms replace VEP's, as for any change at the stop
# that leaves the protein as it was.
AT_THE_OLD_POSITION = {"ATP7B-51934756-TCAG-T"}
UNCHANGED_TERMS = ["stop_retained_variant", "synonymous_variant"]
RECORDED = [
    {
        **c,
        "expected": {
            **c["expected"],
            "hgvsp": "",
            **(
                {"consequence_terms": UNCHANGED_TERMS} if c["label"] in AT_THE_OLD_POSITION else {}
            ),
        },
    }
    for c in cases("stop_region")
    if c["family"] == "restored_stop"
]


@pytest.mark.parametrize("case", RECORDED, ids=lambda c: c["label"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_stop_restored_at_or_before_its_old_position_has_no_false_extension(case, output):
    assert_recorded(case, output)


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("shape", ["sense_and_stop", "stop", "junction"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_shorter_or_unchanged_protein_is_not_an_open_extension(strand, shape, output):
    cds = "ATGGCAATCTGA"
    scene = Scene([(101, "C" * 20 + cds + "TGACTTCCCTAA")], [(101, 170)], (121, 132), strand)
    pos, ref = {"sense_and_stop": (127, "ATCTGA"), "stop": (130, "TGA"), "junction": (129, "CTG")}[
        shape
    ]
    entry = scene.entry(pos, ref, "")
    assert _protein(entry, output) == ""


def test_the_restored_stop_departure_is_documented():
    text = " ".join(
        (Path(__file__).resolve().parents[1] / "docs" / "formats.md").read_text().split()
    )
    assert "at or before" in text
    assert "delextTer?" in text
    assert "no HGVSp" in text
