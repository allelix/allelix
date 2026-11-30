"""A frameshift that forms a stop in its new codons, before a stop, read by its trimmed shape.

VEP 116's nuclear replies (CFTR and USP1 on the plus strand, HBB and RERE on
the minus strand) read such a change by its shape. A pure insertion just
before the stop that keeps it is inframe_insertion (or protein_altering_variant)
with stop_retained_variant, MODERATE. A delins, the stop kept or premature, on
any codon phase, is frameshift_variant with stop_gained, HIGH. The six genes
whose stop is completed by polyadenylation read the same shapes in the last
whole codons the same way, with the stops of the mitochondrial code (AGA and
AGG among them). VEP's own MT replies for those rows read the incomplete stop
instead, and every one differs from this reading.

Where the stop is kept and the protein is unchanged (the bases go in at the
stop, or a deletion leaves the stop where it was), the terms are the
unchanged-stop ones, ``synonymous_variant`` and ``stop_retained_variant``
(LOW), whatever VEP's.
"""

import json
from collections import Counter
from pathlib import Path

import pytest
from test_partial_stop_crossing_gene_end import MODELS as MT_MODELS
from test_partial_stop_crossing_gene_end import model_reference
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call
from allelix.consequence.model import Exon, Transcript

FIXTURES = Path(__file__).parent / "fixtures"
DATA = json.loads((FIXTURES / "stop_forming_frameshift_vep116.json").read_text())
NUCLEAR = DATA["nuclear"]
MT = DATA["mt"]
MT_BY_SYMBOL = {m["model"]["symbol"]: model_reference(m) for m in MT_MODELS}
KEPT_INSERTION = (
    {"inframe_insertion", "protein_altering_variant"},
    "stop_retained_variant",
    "MODERATE",
)
DELINS = {"frameshift_variant", "stop_gained"}
# the rows whose stop is kept with the protein unchanged
UNCHANGED = ("at_stop", "kept_unchanged", "control_inframe_stop")
ALTERING = {
    "frameshift_variant",
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "protein_altering_variant",
}


def _nuclear(case):
    item = DATA["models"][case["transcript"]]
    model = dict(item["model"])
    model["exons"] = tuple(Exon(**e) for e in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    tx, genome = Transcript(**model), Genome(case["chrom"], item["windows"])
    end = case["pos"] + len(case["ref"]) - 1
    assert genome.sequence(case["chrom"], case["pos"], end) == case["ref"]
    (entry,) = call(case["pos"], case["ref"], case["alt"], [tx], genome)
    return entry


def _mt(row):
    tx, genome = MT_BY_SYMBOL[row["key"].split("|", 1)[0]]
    assert genome.sequence("MT", row["pos"], row["pos"] + len(row["ref"]) - 1) == row["ref"]
    (entry,) = call(row["pos"], row["ref"], row["alt"], [tx], genome)
    return entry


def test_the_recorded_rows_are_the_frozen_sets():
    assert len(NUCLEAR) == 36
    assert Counter((r["normalised"], r["phase"], r["stop"], r["protein_changed"]) for r in MT) == {
        ("0->4", None, "kept", False): 96,
        ("0->5", None, "kept", False): 384,
        ("1->5", 3, "kept", False): 168,
        ("1->5", 2, "kept", True): 192,
        ("1->5", 3, "kept", True): 48,
        ("1->5", 2, "premature", True): 24,
    }


@pytest.mark.parametrize("case", NUCLEAR, ids=[c["key"] for c in NUCLEAR])
def test_nuclear_terms_and_impact_are_vep_s(case):
    entry = _nuclear(case)
    terms, impact = set(case["expected"]["consequence_terms"]), case["expected"]["impact"]
    if case["label"].split("|", 1)[0] in UNCHANGED:
        terms, impact = (terms - ALTERING) | {"synonymous_variant", "stop_retained_variant"}, "LOW"
    assert set(entry.terms) == terms
    assert entry.impact == impact
    assert entry.hgvsc == case["expected"]["hgvsc"]


@pytest.mark.parametrize(
    "case",
    [c for c in NUCLEAR if not c["label"].startswith("control")],
    ids=[c["key"] for c in NUCLEAR if not c["label"].startswith("control")],
)
def test_vep_reads_a_stop_forming_frameshift_by_its_trimmed_shape(case):
    terms, impact = set(case["expected"]["consequence_terms"]), case["expected"]["impact"]
    if case["normalised"].startswith("0->") and case["stop"] == "kept":
        alternatives, stop, moderate = KEPT_INSERTION
        assert len(terms & alternatives) == 1 and stop in terms and len(terms) == 2, terms
        assert impact == moderate
    else:
        assert terms == DELINS and impact == "HIGH", (terms, impact)


SHAPES = sorted({(r["normalised"], r["phase"], r["stop"]) for r in MT}, key=str)


@pytest.mark.parametrize("shape", SHAPES, ids=[str(s) for s in SHAPES])
def test_mt_reads_the_shape_as_the_nuclear_path_does(shape):
    rows = [r for r in MT if (r["normalised"], r["phase"], r["stop"]) == shape]
    found = Counter()
    for row in rows:
        entry = _mt(row)
        terms = set(entry.terms)
        if row["normalised"].startswith("0->"):
            assert terms == {"inframe_insertion", "stop_retained_variant"}, (row["key"], terms)
            assert entry.impact == "MODERATE", row["key"]
        else:
            assert terms == DELINS, (row["key"], terms)
            assert entry.impact == "HIGH", row["key"]
        # VEP's MT reply reads the incomplete stop: a documented departure on every row
        assert (sorted(terms), entry.impact) != tuple(row["vep_mt"][:2]), row["key"]
        found[(tuple(sorted(terms)), entry.impact)] += 1
    assert sum(found.values()) == len(rows)


def test_vep_s_own_mt_replies_split_shapes_the_nuclear_path_reads_alike():
    # the rows VEP's MT reply reads as this product did before: 21 kept and 6 premature
    moderate = Counter(
        (r["normalised"], r["stop"])
        for r in MT
        if r["normalised"] == "1->5" and r["vep_mt"][1] != "HIGH"
    )
    assert moderate == {("1->5", "kept"): 21, ("1->5", "premature"): 6}
    assert {tuple(r["vep_mt"][0]) for r in MT if r["normalised"] != "1->5"} == {
        ("incomplete_terminal_codon_variant", "inframe_insertion", "stop_gained")
    }


def test_formats_states_the_reading():
    formats = Path(__file__).resolve().parents[1] / "docs" / "formats.md"
    text = " ".join(formats.read_text().split())
    assert "as the nuclear path reads the same shape, with table-2 stops" in text
