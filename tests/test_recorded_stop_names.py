"""VEP 116's recorded names for changes over the stop codon, replayed as they are.

- A frameshift whose first changed residue is the stop is named as VEP 116 names
  a stop loss, an extension from the stop: ``p.Ter135ProextTer20`` (RBP7
  ``c.402_405del``), its new stop counted from the extension, or ``Ter?`` where
  none is found (``p.Ter137LysextTer?``).
- On a selenoprotein transcript, VEP 116 writes the new stop's distance of an
  extension or a frameshift as ``Ter?``, every time
  (``p.Ter557GlnextTer?`` for SELENON ``c.1668_1669delinsAC``): a name that is
  true but incomplete, which Allelix keeps.
- A frameshift that deletes the stop of a transcript with no 3' UTR runs off
  the transcript's end: VEP 116 names it a deletion through the stop with an
  extension of unknown length (``p.Ser312_Ter313delextTer?`` for OR4F29
  ``c.934_939delinsGC``), true if incomplete.
- On a transcript whose codon 1 is not ATG but read as Met (``initial_met``), a
  deletion of codon 1 deletes that Met, as VEP 116 compares the reference
  peptide with the translation's edit: ``p.Met1del`` (POLGARF ``c.1_3del``).
- On a nuclear CDS with no stop (``cds_end_NF``, TMEM247), a change reaching its
  partial last codon is named from its whole codons, as VEP 116 names it:
  ``p.Ser219Ala``, and ``p.Ser219delextTer?`` for a deletion through the open
  end.

Each case is VEP's recorded answer on its public transcript model: terms, impact,
HGVSc and HGVSp, in the caller, the JSON and CSQ.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call
from allelix.consequence.model import Exon, Transcript

CASES = cases("stop_names")


def _model(case):
    model = dict(case["model"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    return Transcript(**model), Genome(case["chrom"], case["windows"])


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_stop_region_name_is_vep_116s_recorded_name(case, output):
    assert_recorded(case, output)
    t, genome = _model(case)
    (entry,) = call(case["pos"], case["ref"], case["alt"], [t], genome)
    assert entry.impact == case["expected"]["impact"]


def test_the_recorded_set_holds_each_rule_and_geometry():
    by_rule = {}
    for c in CASES:
        by_rule.setdefault(c["rule"], []).append(c)
    extensions = by_rule["T1"]
    assert len(extensions) == 6
    assert all("ext" in c["expected"]["hgvsp"] for c in extensions)
    assert sum(c["expected"]["hgvsp"].endswith("Ter?") for c in extensions) == 3
    selenoproteins = by_rule["T2"]
    assert all(c["model"]["selenocysteine"] for c in selenoproteins)
    assert all(c["expected"]["hgvsp"].endswith("Ter?") for c in selenoproteins)
    geometries = {(len(c["ref"]), len(c["alt"])) for c in selenoproteins}
    assert geometries == {(2, 2), (4, 1), (4, 4), (6, 2), (7, 1)}
    assert {c["build"] for c in selenoproteins} == {"GRCh38", "GRCh37"}
    off_the_end = by_rule["T3"]
    assert {c["build"] for c in off_the_end} == {"GRCh38", "GRCh37"} and len(off_the_end) == 6
    assert all(c["expected"]["hgvsp"].endswith("delextTer?") for c in off_the_end)
    (initial_met,) = by_rule["T4"]
    assert "initial_met" in initial_met["model"]["flags"]
    assert initial_met["expected"]["hgvsp"].endswith(":p.Met1del")
    open_end = by_rule["T5"]
    assert len(open_end) == 4 and all("cds_end_NF" in c["model"]["flags"] for c in open_end)
    assert {c["expected"]["hgvsp"].split(":p.")[1] for c in open_end} == {
        "Ser219Ala",
        "Ser219delextTer?",
        "Trp218_Ser219delextTer?",
    }


# ----- the off-the-end name holds only in its proved context -----

from consequence_shape_helpers import Scene  # noqa: E402

_NO_UTR = "ATGGCTAAATCATAA"  # M A K S *, the CDS ending the transcript (no 3' UTR)


def _scene(sequence, cds_end):
    return Scene([(101, sequence)], [(101, 100 + len(sequence))], (101, cds_end), 1)


def test_the_last_two_codons_replaced_by_two_bases_on_a_transcript_with_no_3_utr_is_delext():
    scene = _scene(_NO_UTR, 115)
    entry = scene.entry(110, "TCATAA", "GC")  # Ser4 and the stop to GC, off the end
    assert entry.hgvsp.endswith(":p.Ser4_Ter5delextTer?"), entry.hgvsp


def test_the_same_edit_with_a_3_utr_is_not_named_by_the_off_the_end_rule():
    scene = _scene(_NO_UTR + "GCCGCCGCCGCC", 115)
    entry = scene.entry(110, "TCATAA", "GC")
    assert "delextTer?" not in entry.hgvsp, entry.hgvsp


def test_another_geometry_off_the_end_is_not_named_by_the_off_the_end_rule():
    scene = _scene(_NO_UTR, 115)
    entry = scene.entry(109, "ATCATA", "A")  # c.10_14del: Ser4 and the stop to one base
    assert "delextTer?" not in entry.hgvsp, entry.hgvsp


def test_the_same_two_codons_replaced_by_two_bases_sharing_one_is_delext():
    scene = _scene(_NO_UTR, 115)
    entry = scene.entry(110, "TCATAA", "TG")  # the shared T trimmed: c.11_15delinsG
    assert entry.hgvsp.endswith(":p.Ser4_Ter5delextTer?"), entry.hgvsp


def test_the_same_two_codons_replaced_by_two_bases_sharing_both_is_delext():
    scene = _scene(_NO_UTR, 115)
    entry = scene.entry(110, "TCATAA", "TC")  # both shared bases trimmed: c.12_15del
    assert entry.hgvsp.endswith(":p.Ser4_Ter5delextTer?"), entry.hgvsp
