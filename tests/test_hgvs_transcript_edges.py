"""HGVS withholds crossing deletions, refuses terminal shifts, and limits duplications to RNA."""

import pytest
from consequence_shape_helpers import TX, Scene


def _scene(strand, coding=True):
    return Scene(
        [(101, "AGTCCGATCAATGGCTCAAGGCCCCTAA"), (138, "TAG")],
        [(101, 140)],
        (111, 128) if coding else None,
        strand,
    )


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("coding", [False, True])
@pytest.mark.parametrize("edge", ["five", "three"])
def test_deletion_crossing_a_transcript_edge_has_no_hgvsc(strand, coding, edge):
    # VEP 116 names only the bases inside (c.-10_-9del, n.1_2del, c.*11_*12del, n.39_40del)
    scene = _scene(strand, coding)
    start, gone = (98, "CCCAG") if edge == "five" else (139, "AGCCC")
    entry = scene.entry(start, gone, "")
    assert entry.hgvsc == "" and entry.hgvsp == ""


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("coding", [False, True])
@pytest.mark.parametrize("insertion", [False, True])
def test_a_repeat_shift_to_the_last_transcript_base_has_no_hgvsc(strand, coding, insertion):
    # VEP 116 shifts on the genome: the repeat continues beyond the
    # transcript, so the shifted indel leaves it.
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (133, "GAAAAAAAA")],
        [(101, 140)],
        (101, 118) if coding else None,
        strand,
    )
    entry = scene.entry(136, "", "A") if insertion else scene.entry(136, "A", "")
    assert entry.hgvsc == ""
    assert entry.terms
    assert "hgvs_window" not in entry.flags


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("coding", [False, True])
def test_a_deletion_shifted_onto_the_last_base_keeps_its_hgvsc_where_the_run_ends_there(
    strand, coding
):
    # The base after the transcript is C rather than A, so VEP 116's genomic
    # shift stops on the last base and the deletion is named there.
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (133, "GAAAAAAAC")],
        [(101, 140)],
        (101, 118) if coding else None,
        strand,
    )
    entry = scene.entry(136, "A", "")
    assert entry.hgvsc == f"{TX}:{'c.*22del' if coding else 'n.40del'}"
    assert "hgvs_window" not in entry.flags


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("insertion", [False, True])
def test_a_repeat_ending_before_the_transcript_end_keeps_its_hgvsc(strand, insertion):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (133, "GAAAAACG")], [(101, 140)], (101, 118), strand
    )
    entry = scene.entry(136, "", "A") if insertion else scene.entry(136, "A", "")
    assert entry.hgvsc == f"{TX}:c.*20{'dup' if insertion else 'del'}"


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("coding", [False, True])
def test_duplication_crossing_the_first_transcript_base_is_an_insertion(strand, coding):
    scene = Scene([(98, "AGTAGTCC")], [(101, 140)], (111, 128) if coding else None, strand)
    entry = scene.entry(104, "", "AGTAGT")
    suffix = "c.-8_-7insAGTAGT" if coding else "n.3_4insAGTAGT"
    assert entry.hgvsc == f"{TX}:{suffix}"


@pytest.mark.parametrize("strand", [1, -1])
def test_duplication_wholly_inside_the_transcript_remains_a_duplication(strand):
    scene = Scene([(98, "AGTAGTCC")], [(101, 140)], (111, 128), strand)
    entry = scene.entry(104, "", "AGT")
    assert entry.hgvsc == f"{TX}:c.-10_-8dup"


@pytest.mark.parametrize("strand", [1, -1])
def test_an_overhanging_repeat_deletion_has_no_hgvsc(strand):
    # VEP 116 clips it and shifts the clipped part (c.-5_-4del)
    scene = Scene([(97, "AGAGAGAGAGAC")], [(101, 140)], (111, 128), strand)
    entry = scene.entry(97, "AGAGAG", "")
    assert entry.hgvsc == ""
