"""Coding insertions at an exon edge keep their frame effect on either strand."""

import pytest
from consequence_shape_helpers import Scene


def _scene(strand):
    return Scene(
        [(101, "ATGGCTCAAG"), (201, "AAGGCTAA")], [(101, 110), (201, 218)], (101, 208), strand
    )


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("bases", ["G", "GT", "GTGA"])
def test_insertion_at_the_coding_exon_end_changes_the_reading_frame(strand, bases):
    entry = _scene(strand).entry(111, "", bases)
    assert "frameshift_variant" in entry.terms
    assert entry.impact == "HIGH"
    assert entry.cds_position == "10-11"
    assert entry.protein_position == "4"


@pytest.mark.parametrize("strand", [1, -1])
def test_a_whole_codon_insertion_at_the_exon_end_does_not_shift_frame(strand):
    entry = _scene(strand).entry(111, "", "GTG")
    assert "frameshift_variant" not in entry.terms
    assert "inframe_insertion" in entry.terms
    assert entry.cds_position == "10-11"


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("start,gone", [(110, "G"), (109, "AG"), (108, "AAG")])
def test_deletions_ending_at_the_exon_boundary_keep_the_coding_frame_rule(strand, start, gone):
    entry = _scene(strand).entry(start, gone, "")
    assert ("frameshift_variant" in entry.terms) == (len(gone) % 3 != 0)
    if len(gone) == 3:
        assert "inframe_deletion" in entry.terms


@pytest.mark.parametrize("strand", [1, -1])
def test_an_insertion_wholly_in_the_intron_does_not_acquire_a_coding_effect(strand):
    entry = _scene(strand).entry(150, "", "GTGA")
    assert "frameshift_variant" not in entry.terms
    assert entry.cds_position == ""
