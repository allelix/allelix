"""Edits entering a partial stop are completed even when their first base precedes it."""

from dataclasses import replace

import pytest
from consequence_shape_helpers import Scene
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict


def check(entry, expected, output, key):
    if output == "caller":
        terms, impact, protein = entry.terms, entry.impact, entry.hgvsp
    elif output == "json":
        result = entry_dict(entry, key)
        terms, impact, protein = result["terms"], result["impact"], result["hgvsp"]
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        terms, impact, protein = (
            result["Consequence"].split("&"),
            result["IMPACT"],
            result["HGVSp"],
        )
    opposite = "stop_retained_variant" if expected == "stop_lost" else "stop_lost"
    assert {expected, "incomplete_terminal_codon_variant"} <= set(terms)
    assert opposite not in terms
    assert impact == ("HIGH" if expected == "stop_lost" else "LOW")
    assert not protein


@pytest.mark.parametrize("item", MODELS, ids=[m["model"]["symbol"] for m in MODELS])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_leading_base_does_not_change_a_partial_stop_substitutions_effect(item, output):
    tx, genome = model_reference(item)
    length = tx.cds_end - tx.cds_start + 1
    first = tx.cds_start + length // 3 * 3
    assert genome.sequence("MT", first, first) == "T"
    pos = first - 1
    ref = genome.sequence("MT", pos, first)
    alt = ref[0] + "C"  # CA(A), never a stop in mitochondrial table 2.
    (plain,) = call(first, "T", "C", [tx], genome)
    (padded,) = call(pos, ref, alt, [tx], genome)
    for entry in (plain, padded):
        check(entry, "stop_lost", output, ("MT", pos, ref, alt))
    assert plain.terms == padded.terms
    assert plain.hgvsc == padded.hgvsc


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize(
    "alt,terminal,expected",
    [
        ("GCA", "CAA", "stop_lost"),
        ("GAG", "AGA", "stop_retained_variant"),
    ],
)
def test_edit_from_last_whole_codon_completes_only_the_changed_partial_codon(
    strand, output, alt, terminal, expected
):
    cds = "ATGAAAGCTGGTCAATA"
    scene = Scene([(101, "C" * 20 + cds + "GCGCGCGC")], [(101, 170)], (121, 137), strand)
    scene.tx = replace(scene.tx, codon_table=2, flags=frozenset({"incomplete_stop"}))
    # The last whole CAA becomes synonymous CAG. The terminal TA becomes CA or AG.
    assert (alt[1:] + "AAA")[:3] == terminal
    entry = scene.entry(135, "ATA", alt)
    check(entry, expected, output, ("1", 135, "ATA", alt))


@pytest.mark.parametrize(
    "symbol,pos,ref,alt",
    [
        ("MT-ND1", 4260, "CT", "CC"),
        ("MT-ND1", 4260, "CT", "TC"),
        ("MT-CO3", 9989, "TT", "CC"),
    ],
)
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_recorded_overlap_examples_are_stop_losses(symbol, pos, ref, alt, output):
    item = next(m for m in MODELS if m["model"]["symbol"] == symbol)
    tx, genome = model_reference(item)
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    check(entry, "stop_lost", output, ("MT", pos, ref, alt))
