"""A stop-loss name whose range begins at a residue the edited protein keeps has no HGVSp.

VEP 116 names an in-frame deletion over the stop from a residue that is still
there in the edited protein: DIO1 ``CAGTTAA>C``, ``p.Ser249_Ter250delextTer?``,
where Ser249 is kept and only the stop is lost. That name states a residue is
deleted that is not, as F3's does, so Allelix writes no HGVSp. The terms are
VEP's (``stop_lost``, ``inframe_deletion``). Each case is VEP's recorded answer
on its public transcript model, with VEP's own HGVSp kept beside the withheld
one: DIO1 (a selenoprotein), CECR2 and VPS13D on GRCh38, and six on GRCh37.
"""

from pathlib import Path

import pytest
from recorded_consequence_helpers import assert_recorded, cases
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call
from allelix.consequence.model import Exon, Transcript

CASES = cases("stop_range_names")


def _model(case):
    model = dict(case["model"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    return Transcript(**model), Genome(case["chrom"], case["windows"])


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_range_from_an_unchanged_residue_is_withheld_and_the_rest_is_veps(case, output):
    assert case["vep_hgvsp"]
    assert_recorded(case, output)
    t, genome = _model(case)
    (entry,) = call(case["pos"], case["ref"], case["alt"], [t], genome)
    assert entry.impact == case["expected"]["impact"]


def test_the_recorded_set_holds_the_named_witnesses_on_both_builds():
    by_build = {}
    for c in CASES:
        by_build.setdefault(c["build"], set()).add(c["label"].split()[2])
    assert by_build["GRCh38"] == {"DIO1", "CECR2", "VPS13D"}
    assert len(by_build["GRCh37"]) == 6
    assert any(c["model"]["selenocysteine"] for c in CASES if "DIO1" in c["label"])
    assert all(c["expected"]["hgvsp"] == "" and "delext" in c["vep_hgvsp"] for c in CASES)


def test_formats_md_lists_the_range_from_an_unchanged_residue_as_a_departure():
    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    line = text.split("(`p.Ser249_Ter250delextTer?` for DIO1", 1)[0].rsplit(
        "Departure from VEP 116:", 1
    )[-1]
    assert "begins at a residue the edited protein keeps gets no HGVSp" in line


def test_a_residue_after_an_earlier_new_stop_is_not_kept():
    # M A S *: Ala2 to a stop ends the protein at M*; Ser3 is not in it, though the
    # edited CDS read on past that stop has a Ser at 3
    from consequence_shape_helpers import Scene

    from allelix.consequence import hgvs
    from allelix.consequence.coding import Codons
    from allelix.consequence.model import Change

    scene = Scene([(101, "ATGGCTTCATAAGCCGCC")], [(101, 118)], (101, 112), 1)
    codons = Codons(Change(104, "GCT", "TAA"), scene.tx, scene)
    assert not hgvs._range_from_kept_residue(codons, "P:p.Ser3_Ter4delextTer?")


def test_a_range_from_residue_zero_is_not_kept():
    # M S *, the stop to CAG TAA: M S Q *; a range named from residue 0 is no residue
    from consequence_shape_helpers import Scene

    from allelix.consequence import hgvs
    from allelix.consequence.coding import Codons
    from allelix.consequence.model import Change

    # no 3' UTR: both proteins end on a stop
    scene = Scene([(101, "ATGTCATAA")], [(101, 109)], (101, 109), 1)
    codons = Codons(Change(107, "TAA", "CAGTAA"), scene.tx, scene)
    assert not hgvs._range_from_kept_residue(codons, "P:p.Ser0_Ter3delextTer2")


def test_a_range_from_a_sec_codon_the_edit_keeps_keeps_vep_name():
    # SELENON CTGAG>TTGAA keeps the Sec codon TGA at 428. VEP 116 reads a Sec codon inside
    # the edited window as a stop, as 2.8 does: Sec428 is no kept residue, and VEP's
    # p.Sec428_Gly429delinsTer is written
    from test_recorded_sec_names import CASES as SEC
    from test_recorded_sec_names import _model as sec_model

    from allelix.consequence import hgvs
    from allelix.consequence.caller import trim
    from allelix.consequence.coding import Codons

    (case,) = [c for c in SEC if c["label"] == "SELENON 25812788 CTGAG>TTGAA"]
    t, genome = sec_model(case)
    (entry,) = call(case["pos"], case["ref"], case["alt"], [t], genome)
    assert entry.hgvsp == case["expected"]["hgvsp"]
    assert entry.hgvsp.endswith(":p.Sec428_Gly429delinsTer")
    codons = Codons(trim(case["pos"], case["ref"], case["alt"]), t, genome)
    assert not hgvs._range_from_kept_residue(codons, entry.hgvsp)
