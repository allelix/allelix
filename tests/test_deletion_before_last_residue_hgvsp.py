"""VEP 116 does not shift a deleted residue onto the protein's last residue.

VEP shifts a deleted peptide 3' along the residues its translation still has
after it; a deletion ending just before the last residue is not shifted
(ENST00000557640.2 ``c.589_591del``: VEP 116 writes ``p.Ser197del``).
"""

import pytest
from consequence_shape_helpers import Scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    "cds,expected",
    [
        # M A S S *: the deleted Ser is just before the last residue
        ("ATGGCTTCTAGTTAA", "p.Ser3del"),
        # M A S S G *: one residue further from the end, VEP shifts it
        ("ATGGCTTCTAGTGGTTAA", "p.Ser4del"),
    ],
)
def test_a_deletion_before_the_last_residue_keeps_its_codon(strand, cds, expected):
    scene = Scene([(101, cds + "CCCCC")], [(101, 140)], (101, 100 + len(cds)), strand)
    entry = scene.entry(107, "TCT", "")
    assert entry.hgvsp.endswith(expected), entry.hgvsp
