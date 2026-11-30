"""Retained mitochondrial starts and every protein-naming path obey the code checks."""

import json
from dataclasses import replace
from pathlib import Path

import pytest
from consequence_shape_helpers import Scene
from test_partial_stop_crossing_gene_end import model_reference

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

MODELS = json.loads(
    (Path(__file__).parent / "fixtures/mt_start_and_stop_models.json").read_text()
)["models"]


def public_values(entry, key, output):
    if output == "caller":
        return set(entry.terms), entry.hgvsp.replace("%3D", "=")
    if output == "json":
        row = entry_dict(entry, key)
        return set(row["terms"]), row["hgvsp"] or ""
    row = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
    return set(row["Consequence"].split("&")), row["HGVSp"].replace("%3D", "=")


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize(
    "symbol,pos,ref,alt,gained",
    [
        ("MT-ND3", 10059, "A", "AT", False),  # ATA -> ATT; residue two becomes Lys.
        ("MT-ND3", 10059, "A", "ATC", False),  # TAA lies beyond the touched-codon peptide MX.
        ("MT-ND6", 14669, "ATC", "A", False),  # Minus-strand ATG -> ATT.
    ],
)
def test_an_indel_leaving_a_mitochondrial_start_is_not_start_lost(
    symbol, pos, ref, alt, gained, output
):
    tx, genome = model_reference(MODELS[symbol])
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    terms, name = public_values(entry, ("MT", pos, ref, alt), output)
    assert {"start_retained_variant", "frameshift_variant"} <= terms
    assert "start_lost" not in terms
    assert ("stop_gained" in terms) == gained
    # The alternate initiator is Ile in the standard translation, Met in table 2.
    # A downstream table-2 name must not replace the differing standard-table name.
    assert name == ""


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("strand", [1, -1])
def test_an_in_frame_indel_can_keep_a_changed_start(strand, output):
    cds = "ATGAAAGCTGGTTAA"
    body = "C" * 20 + cds + "C" * 30
    scene = Scene([(101, body)], [(101, 100 + len(body))], (121, 120 + len(cds)), strand)
    scene.tx = replace(scene.tx, codon_table=2)
    entry = scene.entry(123, "G", "AAAA")  # ATG -> ATA, plus a Lys codon.
    terms, name = public_values(entry, ("1", 123, "G", "AAAA"), output)
    assert {"start_retained_variant", "inframe_insertion"} <= terms
    assert not {"start_lost", "frameshift_variant"} & terms
    # VEP 116 reads the new codon 1 by the transcript's code, where ATA is Met, so its
    # name is the mitochondrial code's: one name, written
    assert name.endswith(":p.Lys2dup"), name


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("strand", [1, -1])
def test_an_indel_leaving_the_first_three_bases_unchanged_has_no_start_term(strand, output):
    cds = "ATGAAAGCTGGTTAA"
    body = "C" * 20 + cds + "C" * 30
    scene = Scene([(101, body)], [(101, 100 + len(body))], (121, 120 + len(cds)), strand)
    scene.tx = replace(scene.tx, codon_table=2)
    entry = scene.entry(123, "", "G")  # ATG -> ATGG; the first codon is still ATG.
    terms, _ = public_values(entry, ("1", 122, "T", "TG"), output)
    assert "frameshift_variant" in terms
    assert not {"start_lost", "start_retained_variant"} & terms


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize(
    "symbol,pos,ref,alt,name",
    [
        ("MT-ND3", 10058, "AA", "A", "p.Met1?"),  # Edited initiator TAA, lost in both codes.
        ("MT-ND6", 14670, "TCA", "T", "p.Met1?"),  # Edited initiator AAT.
        ("MT-ND4L", 10764, "T", "TAG", "p.Ter99="),  # TAG is a stop in both codes.
        ("MT-ND6", 14151, "T", "TA", ""),  # The recorded reference gives no protein name.
        ("MT-ND6", 14151, "T", "TTA", ""),  # The recorded reference gives no protein name.
        ("MT-ND6", 14149, "C", "CAT", "p.Ter175="),  # VEP uses the mitochondrial codon path.
        ("MT-CO1", 7443, "A", "AG", "p.Ter514="),  # VEP uses the mitochondrial codon path.
    ],
)
def test_start_loss_and_retained_stop_names_are_not_exempt_from_the_two_codes(
    symbol, pos, ref, alt, name, output
):
    tx, genome = model_reference(MODELS[symbol])
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    terms, protein = public_values(entry, ("MT", pos, ref, alt), output)
    assert ("start_lost" if name == "p.Met1?" else "stop_retained_variant") in terms
    assert protein == (f"{tx.protein}:{name}" if name else "")
