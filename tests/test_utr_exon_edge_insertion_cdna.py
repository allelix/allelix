"""An insertion at a UTR exon's edge takes VEP 116's cDNA position.

As on the CDS, VEP gives the intronic flank the next transcript position, so
the insertion maps: ``c.-1+1dup`` at cDNA ``139-140`` (ENST00000644903.1 in
VEP 116's answers).
"""

import pytest
from consequence_shape_helpers import Scene


@pytest.mark.parametrize("strand", [1, -1])
def test_an_insertion_beside_a_utr_exon_edge_has_cdna_coordinates(strand):
    scene = Scene(
        [(101, "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTG"), (141, "TTTTT")],
        [(101, 140), (201, 260)],
        (211, 250),
        strand,
    )
    entry = scene.entry(141, "", "A")
    assert entry.cdna_position == "40-41"
    assert entry.hgvsc.endswith("c.-11_-11+1insA")
