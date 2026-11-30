"""Whole-codon MT indels use poly-A terms while retaining the protein-name boundary."""

import pytest
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

CASES = [
    (
        "MT-ND1",
        4260,
        "C",
        "AGA",
        {"frameshift_variant"},
        "HIGH",
        "ENST00000361390.2:c.954delinsAGA",
        "",
    ),
    (
        "MT-ND2",
        5508,
        "TT",
        "AAG",
        {"frameshift_variant"},
        "HIGH",
        "ENST00000361453.3:c.1039_1040delinsAAG",
        "",
    ),
    (
        "MT-CO3",
        9988,
        "C",
        "TAA",
        {"frameshift_variant"},
        "HIGH",
        "ENST00000362079.2:c.782delinsTAA",
        "",
    ),
    (
        "MT-ND1",
        4259,
        "C",
        "CTTT",
        {"inframe_insertion"},
        "MODERATE",
        "ENST00000361390.2:c.953_954insTTT",
        "",
    ),
    (
        "MT-ND1",
        4259,
        "C",
        "G",
        {"missense_variant"},
        "MODERATE",
        "ENST00000361390.2:c.953C>G",
        "ENSP00000354687.2:p.Thr318Ser",
    ),
    (
        "MT-ND2",
        5508,
        "TT",
        "T",
        {"frameshift_variant"},
        "HIGH",
        "ENST00000361453.3:c.1040del",
        "ENSP00000355046.4:p.Leu347TyrfsTer?",
    ),
]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("symbol,pos,ref,alt,terms,impact,hgvsc,hgvsp", CASES)
def test_last_whole_codon_terms_and_names_have_separate_rules(
    symbol, pos, ref, alt, terms, impact, hgvsc, hgvsp, output
):
    item = next(m for m in MODELS if m["model"]["symbol"] == symbol)
    tx, genome = model_reference(item)
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    partial_start = tx.cds_start + len(tx.cds(genome)) // 3 * 3
    assert partial_start - 3 <= pos <= pos + len(ref) - 1 < partial_start
    (entry,) = call(pos, ref, alt, [tx], genome)
    assert entry.transcript == tx
    assert entry.hgvsc == hgvsc
    assert entry.flags == frozenset()
    if output == "caller":
        actual_terms, actual_impact, protein = entry.terms, entry.impact, entry.hgvsp
    elif output == "json":
        result = entry_dict(entry, ("MT", pos, ref, alt))
        actual_terms, actual_impact, protein = result["terms"], result["impact"], result["hgvsp"]
        assert result["hgvsc"] == hgvsc
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        actual_terms = result["Consequence"].split("&")
        actual_impact, protein = result["IMPACT"], result["HGVSp"]
        assert result["HGVSc"] == hgvsc
    assert set(actual_terms) == terms
    assert actual_impact == impact
    assert (protein or "").replace("%3D", "=") == hgvsp
