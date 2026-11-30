"""Changes of whole residues beside an altered partial stop retain delins terms."""

import pytest
from test_consequence_terms_synthetic import T5, _one, _ref

from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict


@pytest.mark.parametrize("pos,ref,alt", [(715, "AAT", "CCCTAA"), (714, "AAAT", "C")])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_partial_stop_completion_does_not_turn_peptide_delins_into_pure_indels(
    pos, ref, alt, output
):
    # Reference ATT AAA T completes to Met Lys Ter. The insertion changes it
    # to Met Thr Leu Lys..., the deletion to Met Gln Lys...: both replace
    # residues, rather than simply inserting or deleting an unchanged peptide.
    assert _ref(pos, len(ref)) == ref
    entry = _one(pos, ref, alt, T5)
    assert entry.transcript == T5
    if output == "caller":
        terms, impact, protein = entry.terms, entry.impact, entry.hgvsp
    elif output == "json":
        result = entry_dict(entry, ("1", pos, ref, alt))
        terms, impact, protein = result["terms"], result["impact"], result["hgvsp"]
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        terms, impact, protein = (
            result["Consequence"].split("&"),
            result["IMPACT"],
            result["HGVSp"],
        )
    assert set(terms) == {
        "protein_altering_variant",
        "stop_lost",
        "incomplete_terminal_codon_variant",
    }
    assert impact == "HIGH"
    assert not protein
