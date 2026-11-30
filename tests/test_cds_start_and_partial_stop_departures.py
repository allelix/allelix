"""Protein notation departs from VEP only at the ruled start and partial-stop boundaries."""

from dataclasses import replace
from pathlib import Path

import pytest
from consequence_shape_helpers import MIRROR, PROTEIN, Scene
from recorded_consequence_helpers import assert_recorded, cases

from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict


@pytest.mark.parametrize("case", cases("mt_upstream_frameshift"), ids=lambda c: c["label"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_last_whole_mt_frameshifts_keep_recorded_names_with_polya_terms(case, output):
    # The stored VEP replies stay unchanged. Ordinary poly-A controls give
    # frameshift_variant alone; each recorded frameshift name remains true.
    expected = {**case["expected"], "consequence_terms": ["frameshift_variant"]}
    assert_recorded({**case, "expected": expected}, output)


def _scene(strand, mitochondrial=False):
    cds = "ATGAAAGCTGGTCAAT" if mitochondrial else "ATGAAAGCTGGTCAATAA"
    scene = Scene([(101, "C" * 20 + cds + "C" * 20)], [(101, 176)], (121, 120 + len(cds)), strand)
    if mitochondrial:
        scene.tx = replace(scene.tx, codon_table=2, flags=frozenset({"incomplete_stop"}))
    return scene


def _assert_output(scene, pos, ref, alt, term, hgvsc, hgvsp, output):
    entry = scene.entry(pos, ref, alt)
    assert entry.terms == frozenset({term})
    assert entry.hgvsc.endswith(hgvsc)
    if output == "caller":
        assert entry.hgvsp == hgvsp
    elif output == "json":
        position = pos if scene.strand > 0 else MIRROR - (pos + len(ref) - 1)
        result = entry_dict(entry, ("1", position, ref, alt))
        assert result["hgvsp"] == (hgvsp or None)
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        assert result["HGVSp"] == hgvsp


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("inserted", ["A", "ATG", "CGT"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_an_insertion_before_the_intact_start_keeps_the_utr_term_and_no_protein(
    strand, inserted, output
):
    scene = _scene(strand)
    entry = scene.entry(121, "", inserted)
    assert entry.hgvsc
    _assert_output(scene, 121, "", inserted, "5_prime_UTR_variant", entry.hgvsc, "", output)


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize(
    "pos,ref,alt,term,hgvsc,hgvsp",
    [
        (133, "CAA", "", "inframe_deletion", "c.13_15del", ""),
        (134, "", "GGC", "inframe_insertion", "c.13_14insGGC", ""),
        (125, "", "C", "frameshift_variant", "c.4_5insC", f"{PROTEIN}:p.Lys2ThrfsTer?"),
        (124, "", "T", "frameshift_variant", "c.3_4insT", f"{PROTEIN}:p.Lys2Ter"),
        (133, "C", "A", "missense_variant", "c.13C>A", f"{PROTEIN}:p.Gln5Lys"),
    ],
)
def test_partial_stop_protein_refusal_stops_at_the_last_whole_codon(
    strand, output, pos, ref, alt, term, hgvsc, hgvsp
):
    _assert_output(_scene(strand, True), pos, ref, alt, term, hgvsc, hgvsp, output)


def test_the_cds_start_departure_explains_its_term():
    text = (Path(__file__).resolve().parents[1] / "docs" / "formats.md").read_text()
    start = text.index("an insertion between `c.-1` and `c.1`")
    paragraph = " ".join(text[start:].split("\n  -", 1)[0].split())
    assert "5_prime_UTR_variant" in paragraph
    assert "no HGVSp" in paragraph
