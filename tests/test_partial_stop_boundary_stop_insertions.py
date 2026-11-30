"""Boundary terms use the coding context; absent reference names stay empty."""

import pytest
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

# HGVSc preserves the existing genomic-context answer, including the shift past
# the transcript end. The virtual coding tail must not change that answer.
CASES = [
    ("TAG", "", ""),
    ("AGA", "ENST00000361390.2:c.954_955insAGA", ""),
    ("AGG", "ENST00000361390.2:c.954_955insAGG", ""),
    ("TAA", "", ""),
]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("triplet,hgvsc,hgvsp", CASES)
def test_stop_inserted_before_partial_bases_keeps_the_ordinary_answer(
    triplet, hgvsc, hgvsp, output
):
    item = next(m for m in MODELS if m["model"]["symbol"] == "MT-ND1")
    tx, genome = model_reference(item)
    assert genome.sequence("MT", 4258, 4262) == "ACCTA"
    assert tx.cds_end == 4262
    (entry,) = call(4260, "C", "C" + triplet, [tx], genome)
    assert entry.transcript == tx
    assert entry.hgvsc == hgvsc
    assert entry.flags == frozenset()
    assert entry.cdna_position == "954-955"
    assert entry.cds_position == "954-955"
    if output == "caller":
        terms, impact = entry.terms, entry.impact
        protein = entry.hgvsp.replace("%3D", "=")
    elif output == "json":
        result = entry_dict(entry, ("MT", 4260, "C", "C" + triplet))
        terms, impact = result["terms"], result["impact"]
        protein = result["hgvsp"] or ""
        assert result["hgvsc"] == (hgvsc or None)
        assert result["transcript"] == tx.transcript
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        terms, impact = result["Consequence"].split("&"), result["IMPACT"]
        protein = result["HGVSp"].replace("%3D", "=")
        assert result["HGVSc"] == hgvsc
        assert result["Feature"] == tx.transcript
    assert set(terms) == {"inframe_insertion", "stop_retained_variant"}
    assert impact == "MODERATE"
    assert protein == hgvsp
