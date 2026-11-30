"""The HGVSp boundary at a mitochondrial partial stop codon.

No HGVSp for a change in the partial codon, for an in-frame indel in the last
whole codon (its name runs through the partial codon), or for a frameshift
whose name would start at the partial codon (VEP builds those from the partial
peptide X: ``p.Ser262SerfsTer?``, ``p.116=``). A frameshift named from an
earlier residue, the last whole codon included, keeps VEP's name
(``p.Leu347TyrfsTer?``); so does a substitution in the last whole codon.
An insertion just before the partial codon gets the ordinary poly-A coding
terms, with no partial-codon marker. Its protein name is kept only when
the standard-table and table-2 builders give the identical name.
HGVSc stays VEP's; a change inside the partial codon itself takes its terms
from the codon polyadenylation completes.
"""

import pytest
from test_consequence_terms_synthetic import T5, _one, _ref


@pytest.mark.parametrize(
    "pos,ref,alt,expected",
    [
        # a frameshift in codon 2, the last whole codon: named from Lys2
        (713, "TA", "T", "ENSP00000000005.1:p.Lys2AsnfsTer?"),
        # an in-frame insertion in codon 2, the last whole codon: none
        (714, "A", "AGGC", ""),
        # codon 2 deleted, in frame: none
        (713, "TAAA", "T", ""),
    ],
)
def test_the_last_whole_codon_boundary(pos, ref, alt, expected):
    assert _ref(pos, len(ref)) == ref
    entry = _one(pos, ref, alt, T5)
    assert entry.hgvsp == expected


def test_a_missense_in_the_codon_before_the_partial_stop_keeps_its_hgvsp():
    entry = _one(715, "A", "C", T5)
    assert entry.hgvsp == "ENSP00000000005.1:p.Lys2Thr"


def test_a_boundary_insertion_with_different_coding_table_names_has_none():
    # AAA|T + A: the inserted base precedes the intact partial-codon T.
    # The new ATA reads as Met in table 2 and Ile in the standard table.
    entry = _one(716, "A", "AA", T5)
    assert entry.terms == frozenset({"frameshift_variant"})
    assert entry.impact == "HIGH"
    assert entry.hgvsp == ""
    assert entry.hgvsc
