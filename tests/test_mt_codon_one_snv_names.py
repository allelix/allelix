"""Every MT codon-1 substitution VEP 116 answered: this code's terms, and the name both give.

The chrM replay's stored VEP 116 replies hold 117 single-base changes in codon 1 of
the 13 MT protein transcripts. A change that leaves codon 1 a start codon of the
vertebrate mitochondrial code (ATT, ATC, ATA, ATG, GTG) is ``start_retained_variant``
(LOW); any other is ``start_lost`` (HIGH), with ``stop_gained`` where codon 1 becomes
a stop. The name in this code is ``p.Met1=`` for a kept start and ``p.Met1?`` for a
lost one, and it is written only where VEP 116's own name is identical (the
identical-names rule).

VEP 116 reads the new codon 1 by the transcript's code: ATA and ATG are Met there,
so an ATG>ATA change is ``synonymous_variant``, ``p.Met1=`` (ten of these), while ATT
and ATC read Ile, so VEP calls an ATA>ATC change ``start_lost``, ``p.Met1?``, and the
names differ. The model of VEP's name must give VEP's stored name for every one.
"""

import json
from pathlib import Path

import pytest
from test_mt_start_indels_and_name_paths import public_values
from test_partial_stop_crossing_gene_end import model_reference

from allelix.consequence import hgvs
from allelix.consequence.caller import call
from allelix.consequence.codons import translate_codon

FIXTURES = Path(__file__).parent / "fixtures"
DATA = json.loads((FIXTURES / "mt_codon_one_snv_vep116.json").read_text())
MODELS = json.loads((FIXTURES / DATA["models_from"]).read_text())["models"]
CASES = DATA["cases"]
STARTS = {"ATT", "ATC", "ATA", "ATG", "GTG"}


def _entry(case):
    tx, genome = model_reference(MODELS[case["transcript"]])
    assert tx.transcript == case["transcript"]
    assert genome.sequence("MT", case["pos"], case["pos"]) == case["ref"]
    (entry,) = call(case["pos"], case["ref"], case["alt"], [tx], genome)
    return entry


def _expected(case):
    """This code's terms, impact and name, from formats.md's codon-1 rule and VEP's own name."""
    codon = case["vep"]["codons"].split("/")[1].upper()
    vep = case["vep"]["hgvsp"]
    if codon in STARTS:
        terms, impact, ours = {"start_retained_variant"}, "LOW", "p.Met1="
    else:
        terms, impact, ours = {"start_lost"}, "HIGH", "p.Met1?"
        if translate_codon(codon, 2) == "*":
            terms.add("stop_gained")
    return terms, impact, vep if vep.endswith(ours) else ""


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
def test_a_codon_one_substitution_has_this_codes_terms_and_the_name_both_readings_give(
    case, output
):
    entry = _entry(case)
    terms, impact, name = _expected(case)
    got_terms, got_name = public_values(
        entry, ("MT", case["pos"], case["ref"], case["alt"]), output
    )
    assert got_terms == terms, (entry.consequence, case["vep"])
    assert entry.impact == impact
    assert entry.hgvsc == case["vep"]["hgvsc"]
    assert got_name == name, (entry.hgvsp, case["vep"]["hgvsp"])


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
def test_the_model_of_veps_name_gives_veps_stored_name(case, monkeypatch):
    readings = []
    original = hgvs._two_codes

    def capture(table2, vep):
        readings.append((table2, vep))
        return original(table2, vep)

    monkeypatch.setattr(hgvs, "_two_codes", capture)
    _entry(case)
    assert readings, "no name comparison was made"
    assert {vep.replace("%3D", "=") for _, vep in readings} == {case["vep"]["hgvsp"]}, readings


def test_the_ten_met_kept_changes_are_named_as_vep_names_them():
    ten = [c for c in CASES if c["vep"]["consequence_terms"] == ["synonymous_variant"]]
    assert len(ten) == 10
    for case in ten:
        assert case["vep"]["hgvsp"].endswith(":p.Met1=")
        entry = _entry(case)
        assert entry.terms == frozenset({"start_retained_variant"})
        assert entry.hgvsp.replace("%3D", "=") == case["vep"]["hgvsp"]


def test_the_recorded_set():
    assert len(CASES) == 117
    assert len({c["transcript"] for c in CASES}) == 13
    kinds = {}
    for c in CASES:
        key = (tuple(c["vep"]["consequence_terms"]), c["vep"]["hgvsp"].split(":p.")[-1])
        kinds[key] = kinds.get(key, 0) + 1
    assert kinds == {
        (("start_lost",), "Met1?"): 91,
        (("stop_gained", "start_lost"), "Met1?"): 12,
        (("synonymous_variant",), "Met1="): 10,
        (("start_retained_variant",), "Met1="): 4,
    }


def _flat(path):
    return " ".join((Path(__file__).resolve().parents[1] / path).read_text().split())


def test_the_docs_give_veps_contrast_for_a_codon_one_change_that_keeps_met():
    formats = _flat("docs/formats.md")
    rule = formats.split("- **Codon 1.**", 1)[1][:1500]
    assert "VEP 116 calls a change that keeps Met at codon 1" in rule, rule
    assert "`synonymous_variant` and `p.Met1=`" in rule, rule
    changelog = _flat("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    assert "`synonymous_variant` and `p.Met1=`" in changelog
