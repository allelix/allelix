"""True protein names beside selenocysteine codons, on both strands.

- In ``ATG GCT AGC TGA CGC TGA AAG CCC TAA`` (Sec4 and Sec6), deleting one Sec
  and the Arg between them, in either spelling, leaves one Sec codon in place
  and the true name ``p.Arg5_Sec6del``.
- ``TAA`` inserted between Gln3 and Sec4 ends the protein there:
  ``stop_gained``, named ``p.Sec4delinsTer``.
"""

from __future__ import annotations

import pytest
from consequence_shape_helpers import PROTEIN, Scene

SEC_SCENE = "ATGGCTCAGTGAAAGCCCTAA"  # M A Q U K P *, Sec at residue 4
TWO_SEC = "ATGGCTAGCTGACGCTGAAAGCCCTAA"  # M A S U R U K P *, Sec at residues 4 and 6


def _scene(sequence, strand, sec):
    return Scene(
        [(101, sequence)],
        [(101, 100 + len(sequence))],
        (101, 100 + len(sequence)),
        strand,
        sec=sec,
    )


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    "start,gone,came",
    [
        (110, "TGACGC", ""),  # Sec4 and Arg5 as written
        (113, "CGCTGA", ""),  # Arg5 and Sec6, the right-shifted spelling
    ],
)
def test_a_true_deletion_name_in_a_sec_repeat_is_kept(strand, start, gone, came):
    entry = _scene(TWO_SEC, strand, (4, 6)).entry(start, gone, came)
    assert set(entry.terms) == {"inframe_deletion"}, entry
    assert entry.hgvsp == f"{PROTEIN}:p.Arg5_Sec6del", entry


@pytest.mark.parametrize("strand", [1, -1])
def test_a_real_stop_inserted_before_a_sec_keeps_its_name(strand):
    entry = _scene(SEC_SCENE, strand, (4,)).entry(110, "", "TAA")  # Gln3 TAA Sec4
    assert "stop_gained" in entry.terms, entry
    assert entry.hgvsp == f"{PROTEIN}:p.Sec4delinsTer", entry
