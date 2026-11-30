"""Completed terminal proteins keep premature stops and pure deletions distinct."""

import pytest
from test_mt_terminal_sequence_effects import completed_protein, public
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("pos,ref,alt", [(4257, "AACCTA", "AT"), (4259, "CCTA", "GAC")])
def test_a_partial_codon_edit_that_makes_an_earlier_stop_is_stop_gained(pos, ref, alt, output):
    tx, genome = model_reference(next(m for m in MODELS if m["model"]["symbol"] == "MT-ND1"))
    cds = genome.sequence("MT", tx.cds_start, tx.cds_end)
    at = pos - tx.cds_start
    assert cds[at : at + len(ref)] == ref
    before = completed_protein(cds)
    after = completed_protein(cds[:at] + alt + cds[at + len(ref) :])
    assert len(before) == 318 and after == before[:317]
    assert (len(alt) - len(ref)) % 3
    (entry,) = call(pos, ref, alt, [tx], genome)
    terms, impact, name = public(entry, ("MT", pos, ref, alt), output)
    assert {"stop_gained", "incomplete_terminal_codon_variant"} <= terms
    assert not {"stop_lost", "stop_retained_variant"} & terms
    assert impact == "HIGH"
    assert name == ""


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_removing_one_whole_residue_keeps_the_pure_deletion_term(output):
    tx, genome = model_reference(next(m for m in MODELS if m["model"]["symbol"] == "MT-ND2"))
    pos, ref, alt = 5508, "TTAT", "T"
    cds = genome.sequence("MT", tx.cds_start, tx.cds_end)
    at = pos - tx.cds_start
    assert cds[at : at + len(ref)] == ref
    before = completed_protein(cds)
    after = completed_protein(cds[:at] + alt + cds[at + len(ref) :])
    assert before[-1] == "L" and after == before[:-1]
    (entry,) = call(pos, ref, alt, [tx], genome)
    terms, impact, name = public(entry, ("MT", pos, ref, alt), output)
    assert terms == {
        "inframe_deletion",
        "stop_retained_variant",
        "incomplete_terminal_codon_variant",
    }
    assert impact == "MODERATE"
    assert name == ""
