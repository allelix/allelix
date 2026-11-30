"""Edited mitochondrial terminal sequences retain their ordinary protein effects."""

from itertools import product

import pytest
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

# Independent vertebrate mitochondrial translation, not the caller's predicates.
TABLE = dict(
    zip(
        ("".join(c) for c in product("TCAG", repeat=3)),
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        strict=True,
    )
)


def completed_protein(cds):
    cds += "A" * (-len(cds) % 3)
    peptide = "M" + "".join(TABLE[cds[i : i + 3]] for i in range(3, len(cds), 3))
    assert "*" in peptide
    return peptide.split("*", 1)[0]


def public(entry, key, output):
    if output == "caller":
        return set(entry.terms), entry.impact, entry.hgvsp
    if output == "json":
        row = entry_dict(entry, key)
        return set(row["terms"]), row["impact"], row["hgvsp"] or ""
    row = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
    return set(row["Consequence"].split("&")), row["IMPACT"], row["HGVSp"]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize(
    "symbol,pos,ref,alt,residue,old,new",
    [
        ("MT-ND2", 5510, "AT", "CAG", 347, "L", "F"),
        ("MT-ND3", 10403, "AT", "CAG", 115, "E", "D"),
        ("MT-ND1", 4258, "ACCT", "CAAAG", 318, "T", "Q"),
        ("MT-ND1", 4259, "CCT", "GCAG", 318, "T", "S"),
        ("MT-ND2", 5506, "TCTT", "GAAAG", 346, "I", "*"),
    ],
)
def test_terminal_delins_terms_describe_the_edited_protein(
    symbol, pos, ref, alt, residue, old, new, output
):
    item = next(m for m in MODELS if m["model"]["symbol"] == symbol)
    tx, genome = model_reference(item)
    cds = genome.sequence("MT", tx.cds_start, tx.cds_end)
    at = pos - tx.cds_start
    assert cds[at : at + len(ref)] == ref
    before = completed_protein(cds)
    after = completed_protein(cds[:at] + alt + cds[at + len(ref) :])
    assert before[residue - 1] == old
    if new == "*":
        assert after == before[: residue - 1]
    else:
        assert after == before[: residue - 1] + new + before[residue:]
    (entry,) = call(pos, ref, alt, [tx], genome)
    terms, impact, name = public(entry, ("MT", pos, ref, alt), output)
    if new == "*":
        assert "stop_gained" in terms
        assert not {"stop_retained_variant", "stop_lost"} & terms
        assert impact == "HIGH"
        assert "incomplete_terminal_codon_variant" not in terms
    else:
        assert {"protein_altering_variant", "missense_variant"} & terms
        assert {"stop_retained_variant", "incomplete_terminal_codon_variant"} <= terms
        assert not {"stop_gained", "stop_lost"} & terms
        assert impact == "MODERATE"
        assert name == ""


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_an_earlier_stop_is_not_reported_as_a_lost_terminal_stop(output):
    item = next(m for m in MODELS if m["model"]["symbol"] == "MT-ND1")
    tx, genome = model_reference(item)
    pos, ref, alt = 4257, "AACC", "CAGAA"
    cds = genome.sequence("MT", tx.cds_start, tx.cds_end)
    at = pos - tx.cds_start
    assert cds[at : at + len(ref)] == ref
    before = completed_protein(cds)
    after = completed_protein(cds[:at] + alt + cds[at + len(ref) :])
    assert len(after) < len(before)
    assert (len(alt) - len(ref)) % 3 != 0
    (entry,) = call(pos, ref, alt, [tx], genome)
    terms, impact, _ = public(entry, ("MT", pos, ref, alt), output)
    assert "stop_gained" in terms
    assert not {"stop_lost", "stop_retained_variant"} & terms
    assert impact == "HIGH"
