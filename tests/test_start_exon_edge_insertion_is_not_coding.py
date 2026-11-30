"""An insertion before the CDS's first base, where the CDS starts an exon, is not coding.

Its flanks are the intronic base before the exon and ``c.1``; the bases go in
before the ATG, which stays intact, so the protein is unchanged. Its terms are
VEP 116's ``5_prime_UTR_variant`` and ``splice_region_variant``, impact LOW,
and it has no HGVSp (VEP 116 writes ``p.Met1AsnfsTer?`` for SGCG ``c.1dup``,
a name of a change the protein does not have). The mirror of an insertion
after the stop's last base where the stop ends an exon. An insertion at an
internal CDS exon edge is still coding.
"""

import pytest
from consequence_shape_helpers import TX, Scene


def _scene(strand):
    # exon 1 101-115 is 5' UTR; intron 116-200; exon 2 201-230 starts with the CDS
    # (M A K S G *, 201-218) and ends in 3' UTR
    return Scene(
        [(101, "GCCGCCGCCGCCGCC"), (201, "ATGGCTAAATCAGGCTGACCGCCGCCGCCG")],
        [(101, 115), (201, 230)],
        (201, 218),
        strand,
    )


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    ("came", "name"),
    [("A", "c.1dup"), ("GG", "c.1-1_1insGG"), ("ATG", "c.1_3dup"), ("CCCA", "c.1-1_1insCCCA")],
)
def test_an_insertion_before_c1_at_an_exon_start_leaves_the_protein_unchanged(strand, came, name):
    entry = _scene(strand).entry(201, "", came)
    assert entry.hgvsc == f"{TX}:{name}", entry.hgvsc
    assert entry.consequence == "splice_region_variant&5_prime_UTR_variant", entry.consequence
    assert entry.impact == "LOW" and entry.hgvsp == ""
    assert entry.cds_position == "" and entry.amino_acids == ""


@pytest.mark.parametrize("strand", [1, -1])
def test_an_insertion_at_an_internal_coding_exon_edge_is_still_coding(strand):
    # two exons inside the CDS: the insertion after the first exon's last coding base
    scene = Scene(
        [(101, "ATGGCTAAA"), (201, "TCAGGCTGACCGCC")],
        [(101, 109), (201, 214)],
        (101, 209),
        strand,
    )
    entry = scene.entry(110, "", "A")
    assert "frameshift_variant" in entry.terms and entry.impact == "HIGH", entry.consequence
