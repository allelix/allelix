"""Protein HGVS requires the shifted allele to remain inside the CDS."""

import pytest
from consequence_shape_helpers import PROTEIN, Scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("tail", ["C", "AAAAAC"])
def test_an_insertion_that_shifts_across_the_stop_has_no_hgvsp(strand, tail):
    scene = Scene([(101, "ATGGCTCAATAA" + tail)], [(101, 140)], (101, 112), strand)
    entry = scene.entry(111, "", "A")
    assert "stop_retained_variant" in entry.terms
    assert entry.hgvsp == ""
    assert entry.cds_position == "10-11"
    assert entry.hgvsc


@pytest.mark.parametrize("strand", [1, -1])
def test_an_insertion_shifting_from_cds_into_an_intron_keeps_terms_but_no_hgvsp(strand):
    scene = Scene(
        [(101, "ATGGCTCAAGGTGGTGGTGGTGGTAC"), (201, "CCCTAA")],
        [(101, 112), (201, 220)],
        (101, 206),
        strand,
    )
    entry = scene.entry(110, "", "GGT")
    assert "inframe_insertion" in entry.terms
    assert entry.hgvsp == ""
    assert entry.cds_position
    assert "+" in entry.hgvsc


@pytest.mark.parametrize("strand", [1, -1])
def test_an_insertion_remaining_in_cds_keeps_its_protein_hgvs(strand):
    scene = Scene([(101, "ATGGCTCAGAAGCCCTAA")], [(101, 140)], (101, 118), strand)
    entry = scene.entry(107, "", "GGT")
    assert entry.hgvsp == f"{PROTEIN}:p.Ala2_Gln3insGly"


@pytest.mark.parametrize("strand", [1, -1])
def test_a_stop_retaining_deletion_inside_cds_still_names_the_unchanged_stop(strand):
    scene = Scene([(101, "ATGGCTTAGAC")], [(101, 140)], (101, 109), strand)
    entry = scene.entry(109, "G", "")
    assert "stop_retained_variant" in entry.terms
    assert entry.hgvsp == f"{PROTEIN}:p.Ter3%3D"
