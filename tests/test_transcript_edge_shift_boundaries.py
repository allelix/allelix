"""Terminal deletions and overhanging repeats use the whole deletion's shift."""

import pytest
from consequence_shape_helpers import TX, Scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("coding", [False, True])
@pytest.mark.parametrize("length", [1, 3])
def test_a_deletion_already_on_the_last_base_keeps_its_hgvsc(strand, coding, length):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (137, "CAAT")],
        [(101, 140)],
        (101, 118) if coding else None,
        strand,
    )
    start, gone = (140, "T") if length == 1 else (138, "AAT")
    suffix = (
        ("c.*22del" if coding else "n.40del")
        if length == 1
        else ("c.*20_*22del" if coding else "n.38_40del")
    )
    assert scene.entry(start, gone, "").hgvsc == f"{TX}:{suffix}"


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    # VEP 116's clipped, shifted names: n.1_2del, n.9_10del
    "sequence",
    ["TGCACACACA", "TGCATGCATGCAC"],
)
def test_a_crossing_deletion_has_no_hgvsc_however_far_it_shifts(strand, sequence):
    scene = Scene([(99, sequence)], [(101, 140)], None, strand)
    assert scene.entry(99, "TGCA", "").hgvsc == ""
