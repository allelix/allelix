"""A padded insertion outside the RNA has no transcript HGVS.

VEP 116 minimises a one-ALT record whose REF and ALT differ in length
(``Parser::post_process_vfs``): the padded 21-base change is the insertion of
one A past the transcript's 3' end, outside the RNA on either strand.
"""

import pytest
from consequence_shape_helpers import TX, Scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("coding", [False, True])
@pytest.mark.parametrize("prefix_length", [11, 21])
def test_trimmed_insertion_must_have_transcript_coordinates(strand, coding, prefix_length):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA")],
        [(101, 140)],
        (101, 118) if coding else None,
        strand,
    )
    shared = "C" * prefix_length
    entry = scene.entry(124, shared, shared + "A")
    if prefix_length == 21:
        assert entry.hgvsc == ""
    else:
        suffix = "c.*16_*17insA" if coding else "n.34_35insA"
        assert entry.hgvsc == f"{TX}:{suffix}"
    assert entry.hgvsp == ""
    assert "hgvs_window" not in entry.flags
    assert entry.terms
