"""An in-frame edit moves a retained Sec codon with the rest of the protein."""

import pytest
from consequence_shape_helpers import PROTEIN, Scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    "start,gone,came,expected",
    [
        (104, "GCT", "", "Ala2del"),
        (107, "", "GGT", "Ala2_Gln3insGly"),
        (113, "", "GGT", "Sec4_Lys5insGly"),
        (116, "CCC", "", "Pro6del"),
        (110, "TGA", "", "Sec4del"),
    ],
)
def test_retained_sec_is_not_turned_into_a_stop_by_an_inframe_edit(
    strand, start, gone, came, expected
):
    scene = Scene([(101, "ATGGCTCAGTGAAAGCCCTAA")], [(101, 135)], (101, 121), strand, sec=(4,))
    entry = scene.entry(start, gone, came)
    assert entry.hgvsp == f"{PROTEIN}:p.{expected}"
    assert "stop_lost" not in entry.terms


@pytest.mark.parametrize("strand", [1, -1])
def test_changing_the_sec_codon_itself_still_changes_the_protein(strand):
    scene = Scene([(101, "ATGGCTCAGTGAAAGCCCTAA")], [(101, 135)], (101, 121), strand, sec=(4,))
    entry = scene.entry(112, "A", "G")
    assert entry.hgvsp == f"{PROTEIN}:p.Sec4Trp"
    assert "missense_variant" in entry.terms
