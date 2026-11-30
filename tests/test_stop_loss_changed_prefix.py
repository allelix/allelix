"""A stop-loss protein name includes changed residues before the reference stop."""

import json
from pathlib import Path

import pytest
from test_stop_codon_indel_hgvs import CASES as CONTROLS
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.model import Exon, Transcript
from allelix.consequence.report import entry_dict

CASES = json.loads((Path(__file__).parent / "fixtures/stop_overlap_vep116.json").read_text())


@pytest.mark.parametrize(
    "case", CASES, ids=["reverse-whole-codon", "forward-whole-codon", "forward-part-codon"]
)
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_changed_prefix_uses_recorded_vep_protein_range(case, output):
    template = next(x for x in CONTROLS if x["model"]["transcript"] == case["transcript"])
    model = dict(template["model"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    tx = Transcript(**model)
    reference = Genome(case["chrom"], template["windows"])
    assert (
        reference.sequence(case["chrom"], case["pos"], case["pos"] + len(case["ref"]) - 1)
        == case["ref"]
    )
    (entry,) = call(case["pos"], case["ref"], case["alt"], [tx], reference)
    expected = case["expected"]
    assert set(entry.terms) == set(expected["consequence_terms"])
    assert entry.hgvsc == expected["hgvsc"]
    if output == "caller":
        actual = entry.hgvsp
    elif output == "json":
        key = case["chrom"], case["pos"], case["ref"], case["alt"]
        actual = entry_dict(entry, key)["hgvsp"]
    else:
        fields = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        assert fields["HGVSc"] == expected["hgvsc"]
        actual = fields["HGVSp"]
    assert actual == expected["hgvsp"]
