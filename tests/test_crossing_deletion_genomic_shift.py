"""A deletion crossing a transcript's 3' end has no HGVSc, whether or not it shifts.

VEP 116 writes none where the deletion's genomic shift passes the transcript
(DNALI1's TTACTGC>T over the last two bases) and otherwise names its part
inside (``c.*21_*22del`` below); a name of part of the change is not written.
"""

import pytest
from consequence_shape_helpers import Scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("after,expected", [("T", ""), ("A", "")])
def test_a_crossing_deletion_that_shifts_has_no_hgvsc(strand, after, expected):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (139, "TACG" + after)],
        [(101, 140)],
        (101, 118),
        strand,
    )
    entry = scene.entry(139, "TACG", "")
    assert entry.hgvsc == expected
