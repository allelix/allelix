"""An intronic base anchored on the final stop base has no HGVSc.

VEP 116 writes it with a star coordinate (``c.*-3C>A``, ``c.*3A>G``,
``c.*3_*4del``), which is no HGVS position; the terms are VEP's. An intronic
base beside another exon edge keeps its name (``c.17+3C>A``).
"""

import pytest
from consequence_shape_helpers import TX, Scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("distance", [3, 7])
def test_an_intron_before_the_final_stop_base_has_no_hgvsc(strand, distance):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (201, "A")], [(101, 117), (201, 230)], (101, 201), strand
    )
    entry = scene.entry(201 - distance, "C", "A")
    assert entry.hgvsc == ""  # VEP 116: c.*-{distance}C>A
    assert "intron_variant" in entry.terms


@pytest.mark.parametrize("strand", [1, -1])
def test_an_intron_after_the_final_stop_base_has_no_hgvsc(strand):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (120, "GATGC")], [(101, 118), (201, 230)], (101, 118), strand
    )
    entry = scene.entry(121, "A", "G")
    assert entry.hgvsc == ""  # VEP 116: c.*3A>G


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("insertion", [False, True])
def test_an_indel_after_the_stop_exon_has_no_hgvsc(strand, insertion):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (120, "GATGC")], [(101, 118), (201, 230)], (101, 118), strand
    )
    entry = scene.entry(123, "", "AT") if insertion else scene.entry(121, "AT", "")
    assert entry.hgvsc == ""  # VEP 116: c.*3_*4dup, c.*3_*4del


@pytest.mark.parametrize("strand", [1, -1])
def test_an_anchor_before_the_last_stop_base_keeps_its_coding_number(strand):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCTAA"), (201, "A")], [(101, 117), (201, 230)], (101, 201), strand
    )
    entry = scene.entry(120, "C", "A")
    assert entry.hgvsc == f"{TX}:c.17+3C>A"
