"""Padding affects VEP's displayed allele but not whether an MT start was changed."""

import pytest
from test_mt_start_indels_and_name_paths import MODELS as START_MODELS
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict


def entry_for(symbol, pos, ref, alt):
    item = START_MODELS.get(symbol)
    if item is None:
        item = next(m for m in MODELS if m["model"]["symbol"] == symbol)
    tx, genome = model_reference(item)
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    return entry


def public(entry, key, output):
    if output == "caller":
        return set(entry.terms), entry.hgvsp.replace("%3D", "=")
    if output == "json":
        row = entry_dict(entry, key)
        return set(row["terms"]), row["hgvsp"] or ""
    row = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
    return set(row["Consequence"].split("&")), row["HGVSp"].replace("%3D", "=")


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("ref,alt", [("GT", "GC"), ("GTT", "GCT")])
def test_unchanged_start_padding_adds_neither_start_term(ref, alt, output):
    entry = entry_for("MT-CO1", 5906, ref, alt)
    terms, _ = public(entry, ("MT", 5906, ref, alt), output)
    assert "missense_variant" in terms
    assert not {"start_lost", "start_retained_variant"} & terms


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize(
    "symbol,pos,ref,alt",
    [("MT-CO1", 5906, "GT", "GC"), ("MT-ND1", 3309, "AC", "AT")],
)
def test_replaced_start_loss_does_not_get_a_new_protein_name(symbol, pos, ref, alt, output):
    entry = entry_for(symbol, pos, ref, alt)
    _, name = public(entry, ("MT", pos, ref, alt), output)
    assert name == ""


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_synonymous_padding_keeps_the_full_vep_codon_span(output):
    entry = entry_for("MT-ND1", 3312, "CA", "TA")
    _, name = public(entry, ("MT", 3312, "CA", "TA"), output)
    assert name == f"{entry.transcript.protein}:p.ProMet2="
    if output == "json":
        row = entry_dict(entry, ("MT", 3312, "CA", "TA"))
        assert row["protein_position"] == "2-3"
        assert row["amino_acids"] == "PM"
    elif output == "csq":
        row = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        assert row["CDS_position"] == "6-7"
        assert row["Protein_position"] == "2-3"
        assert row["Amino_acids"] == "PM"
        assert row["Codons"] == "ccCAtg/ccTAtg"
    else:
        assert entry.cds_position == "6-7"
        assert entry.protein_position == "2-3"
        assert entry.amino_acids == "PM"
        assert entry.codons == "ccCAtg/ccTAtg"


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_different_true_insertion_and_duplication_forms_remain_unnamed(output):
    entry = entry_for("MT-ND2", 5503, "T", "TAAT")
    terms, name = public(entry, ("MT", 5503, "T", "TAAT"), output)
    assert "inframe_insertion" in terms
    assert name == ""
