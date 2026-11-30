"""Re-formed mitochondrial stops use VEP's codon-peptide naming path.

When VEP does not select a frameshift name, it reads the codon peptides with
mitochondrial code 2. A re-formed AGA or AGG is a stop on this path, and its
true retained-stop name is kept, as for TAA and TAG.
"""

from dataclasses import replace

import pytest
from consequence_shape_helpers import PROTEIN, Scene

UTR = "CCTAACC" + "C" * 10


def _entry(cds, index, inserted):
    body = "C" * 20 + cds + UTR
    scene = Scene([(101, body)], [(101, 100 + len(body))], (121, 120 + len(cds)), 1)
    scene.tx = replace(scene.tx, codon_table=2, flags=frozenset())
    return scene.entry(121 + index, "", inserted)


@pytest.mark.parametrize(
    ("cds", "inserted"),
    [("ATGAAAGCTAGG", "A"), ("ATGAAAGCTAGA", "G")],  # the stop re-formed as AGA, as AGG
)
def test_a_mitochondrial_stop_keeps_the_codon_paths_reference_name(cds, inserted):
    entry = _entry(cds, 11, inserted)
    assert "stop_retained_variant" in entry.terms
    assert entry.hgvsp == f"{PROTEIN}:p.Ter4%3D"


@pytest.mark.parametrize(
    ("cds", "inserted"),
    [("ATGAAAGCTTAA", "G"), ("ATGAAAGCTTAG", "A")],  # the stop re-formed as TAG, as TAA
)
def test_a_stop_both_codes_read_keeps_its_name(cds, inserted):
    entry = _entry(cds, 11, inserted)
    assert entry.hgvsp == f"{PROTEIN}:p.Ter4%3D"
