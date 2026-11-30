"""Partial-stop edits crossing each MT gene end give entries instead of assertions."""

import json
from pathlib import Path

import pytest
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call
from allelix.consequence.coding import Codons
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.model import Change, Exon, Transcript
from allelix.consequence.report import entry_dict

DATA = json.loads((Path(__file__).parent / "fixtures/mt_partial_stop_vep116.json").read_text())
MODELS = list(DATA["models"].values())


def model_reference(item):
    model = dict(item["model"])
    model["exons"] = tuple(Exon(**e) for e in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    return Transcript(**model), Genome("MT", item["windows"])


def crossing_input(tx, genome, kind):
    end = tx.cds_end
    if kind == "deletion":
        pos = end - 1
        ref = genome.sequence("MT", pos, end + 1)
        alt = ref[0]
    else:
        pos = end
        ref = genome.sequence("MT", pos, end + 1)
        alt = {"MT-ND1": "GC", "MT-CYB": "CA"}.get(
            tx.symbol, "".join("C" if b != "C" else "G" for b in ref)
        )
    return pos, ref, alt


@pytest.mark.parametrize("item", MODELS, ids=[m["model"]["symbol"] for m in MODELS])
@pytest.mark.parametrize("kind", ["deletion", "substitution"])
def test_unmapped_cds_end_gives_no_completed_stop_terms(item, kind):
    tx, genome = model_reference(item)
    pos, ref, alt = crossing_input(tx, genome, kind)
    change = Change(pos + 1, ref[1:], "") if kind == "deletion" else Change(pos, ref, alt)
    codons = Codons(change, tx, genome)
    assert codons.cds_start is not None and codons.cds_end is None
    assert codons.completed_stop_terms() is None


@pytest.mark.parametrize("item", MODELS, ids=[m["model"]["symbol"] for m in MODELS])
@pytest.mark.parametrize("kind", ["deletion", "substitution"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_partial_stop_crossing_the_gene_end_survives_each_output(item, kind, output):
    tx, genome = model_reference(item)
    pos, ref, alt = crossing_input(tx, genome, kind)
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    assert entry.terms
    if output == "caller":
        assert not entry.hgvsp
    elif output == "json":
        result = entry_dict(entry, ("MT", pos, ref, alt))
        assert result["terms"]
        assert not result["hgvsp"]
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        assert result["Consequence"]
        assert not result["HGVSp"]
