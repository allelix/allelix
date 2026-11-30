"""VEP 116 minimises a single-ALT record whose REF and ALT differ in length.

``Parser::post_process_vfs`` sends any such "non-minimised indel" through
``minimise_alleles`` (``trim_sequences``: shared leading bases, then trailing),
with or without ``--minimal``, and reports the minimised allele: ``ACA>CA`` is
the deletion ``A/-``, ``GAA>ACCCTA`` the delins ``GA/ACCCT`` (VEP 116's answers).
A record with several ALTs is not minimised there.
"""

import pytest
from consequence_shape_helpers import Scene

from allelix.consequence.caller import call_record

FIELDS = (
    "terms",
    "cdna_position",
    "cds_position",
    "protein_position",
    "amino_acids",
    "codons",
    "hgvsc",
    "hgvsp",
)


def _scene(strand):
    return Scene([(101, "ATGGCTCAAGGCACATGCCCCTAA")], [(91, 150)], (101, 124), strand)


@pytest.mark.parametrize("strand", [1, -1])
def test_an_unbalanced_single_alt_is_the_minimal_change(strand):
    scene = _scene(strand)
    # ACA>CA at 113-115 (no shared first base): VEP calls it the deletion of A at 113
    padded = scene.entry(113, "ACA", "CA")
    minimal = scene.entry(113, "A", "")
    assert padded.allele == "-"
    for field in (
        "terms",
        "cdna_position",
        "cds_position",
        "protein_position",
        "amino_acids",
        "codons",
        "hgvsc",
        "hgvsp",
    ):
        assert getattr(padded, field) == getattr(minimal, field), field


def test_a_two_alt_record_is_not_minimised():
    scene = _scene(1)
    first, second = call_record(113, "ACA", ["CA", "GCA"], [scene.tx], scene)
    assert [e.allele for e in first] == ["CA"]
    assert [e.allele for e in second] == ["GCA"]
