"""Partial-stop effects follow the edited CDS, excluding unchanged padding."""

import pytest
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

CASES = [
    ("MT-ND1", 4259, "CCT", "GAT", "stop_gained", "HIGH", False, "p.Thr318Ter"),
    ("MT-ND1", 4259, "CCT", "GAC", "stop_gained", "HIGH", True, ""),
    ("MT-ND2", 5509, "TAT", "AAT", "stop_gained", "HIGH", False, "p.Leu347Ter"),
    ("MT-CO3", 9988, "CTT", "AAT", "stop_gained", "HIGH", False, "p.Ser261Ter"),
    ("MT-ND1", 4259, "CCT", "GCT", "missense_variant", "MODERATE", False, "p.Thr318Ser"),
    (
        "MT-ND1",
        4260,
        "CT",
        "CAAAT",
        "inframe_insertion",
        "MODERATE",
        False,
        "",
    ),
    ("MT-ND1", 4260, "CT", "CACCT", "inframe_insertion", "MODERATE", False, "p.Thr318dup"),
    ("MT-ND2", 5508, "TTAT", "T", "inframe_deletion", "MODERATE", True, ""),
    ("MT-CO3", 9987, "TCTT", "T", "inframe_deletion", "MODERATE", True, ""),
    ("MT-ND1", 4262, "A", "G", "stop_lost", "HIGH", True, ""),
]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("symbol,pos,ref,alt,term,impact,completed,protein", CASES)
def test_terminal_effect_comes_from_changed_bases_and_the_edited_cds(
    symbol, pos, ref, alt, term, impact, completed, protein, output
):
    item = next(m for m in MODELS if m["model"]["symbol"] == symbol)
    tx, genome = model_reference(item)
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    if output == "caller":
        terms, actual_impact, actual_protein = entry.terms, entry.impact, entry.hgvsp
    elif output == "json":
        result = entry_dict(entry, ("MT", pos, ref, alt))
        terms, actual_impact, actual_protein = result["terms"], result["impact"], result["hgvsp"]
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        terms = result["Consequence"].split("&")
        actual_impact, actual_protein = result["IMPACT"], result["HGVSp"]
    assert term in terms
    if term == "inframe_insertion":
        assert set(terms) == {"inframe_insertion"}
    assert actual_impact == impact
    if completed is not None:
        assert ("incomplete_terminal_codon_variant" in terms) == completed
    if term != "stop_lost":
        assert "stop_lost" not in terms
    if term != "stop_gained":
        assert "stop_gained" not in terms
    if protein == "":
        assert not actual_protein
    elif protein is not None:
        assert actual_protein and actual_protein.endswith(":" + protein)


@pytest.mark.parametrize(
    "symbol,pos,ref,alt,plain_ref,plain_alt",
    [
        ("MT-ND1", 4259, "CCT", "GAT", "CC", "GA"),
        ("MT-ND2", 5509, "TAT", "AAT", "T", "A"),
        ("MT-CO3", 9988, "CTT", "AAT", "CT", "AA"),
        ("MT-ND1", 4259, "CCT", "GCT", "C", "G"),
    ],
)
def test_unchanged_partial_stop_padding_preserves_the_whole_codon_call(
    symbol, pos, ref, alt, plain_ref, plain_alt
):
    item = next(m for m in MODELS if m["model"]["symbol"] == symbol)
    tx, genome = model_reference(item)
    (plain,) = call(pos, plain_ref, plain_alt, [tx], genome)
    (padded,) = call(pos, ref, alt, [tx], genome)
    assert (padded.terms, padded.impact, padded.hgvsc, padded.hgvsp) == (
        plain.terms,
        plain.impact,
        plain.hgvsc,
        plain.hgvsp,
    )
