"""A codon inserted directly before Sec moves that retained codon downstream."""

import pytest
from consequence_shape_helpers import PROTEIN, Scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    "start,inserted,expected",
    [
        (110, "GGT", "Gln3_Sec4insGly"),
        (110, "GGTGGT", "Gln3_Sec4insGlyGly"),
        (107, "GGT", "Ala2_Gln3insGly"),
        (113, "GGT", "Sec4_Lys5insGly"),
    ],
)
def test_an_inserted_codon_keeps_the_retained_sec(strand, start, inserted, expected):
    scene = Scene([(101, "ATGGCTCAGTGAAAGCCCTAA")], [(101, 135)], (101, 121), strand, sec=(4,))
    entry = scene.entry(start, "", inserted)
    assert entry.hgvsp == f"{PROTEIN}:p.{expected}"
    assert entry.terms == frozenset({"inframe_insertion"})
