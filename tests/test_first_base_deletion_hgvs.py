"""Deletion clipping follows the VEP allele, not a padding base outside the transcript."""

import pytest
from consequence_shape_helpers import TX, Scene
from recorded_consequence_helpers import assert_recorded, cases

RECORDED = [c for c in cases("stop_region") if c["family"] == "first_base"]


@pytest.mark.parametrize("case", RECORDED, ids=lambda c: c["label"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_first_base_deletion_has_the_recorded_vep_transcript_name(case, output):
    assert_recorded(case, output)


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("coding", [False, True])
@pytest.mark.parametrize("deleted", ["GC", "GTA"])
def test_deletion_wholly_inside_the_transcript_keeps_all_deleted_bases(strand, coding, deleted):
    scene = Scene(
        [(100, deleted[-1] + deleted + "C" * 17), (141, "ATGAAATAA")],
        [(101, 170)],
        (141, 149) if coding else None,
        strand,
    )
    entry = scene.entry(101, deleted, "")
    # The first base is c.-40 or n.1. No repeat after the deletion shifts it.
    suffix = f"c.-40_-{41 - len(deleted)}del" if coding else f"n.1_{len(deleted)}del"
    assert entry.hgvsc == f"{TX}:{suffix}"
