"""VEP 116's recorded answers beside a selenocysteine codon, replayed as they are.

Allelix follows VEP 116 at selenocysteine (Sec) codons. VEP retranslates the
codons a change spans (after its 3' shift for an insertion) and reads every TGA
there as a stop, a Sec codon the edit leaves unchanged included
(``p.Sec428delinsPheTer`` for an insertion before SELENON's Sec428). A Sec codon
outside those codons moves with the protein and stays Sec
(``p.Cys427_Sec428insGly``). VEP 116 does not minimise a same-length allele, so
a padded spelling and its minimal form can have different answers with one
HGVSc (``CTGAG>CTGAA`` is ``stop_gained``, ``p.Sec428_Gly429delinsTer``; ``G>A``
is a missense, ``p.Gly429Ser``).

Each case is VEP's recorded answer on its public transcript model: its terms,
impact, HGVSc and HGVSp are the expectation, in the caller, the JSON and CSQ.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call
from allelix.consequence.model import Exon, Transcript

CASES = cases("sec_name")
_BY_LABEL = {c["label"]: c for c in CASES}


def _model(case):
    model = dict(case["model"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    return Transcript(**model), Genome(case["chrom"], case["windows"])


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_sec_answer_is_vep_116s_recorded_answer(case, output):
    assert_recorded(case, output)
    t, genome = _model(case)
    (entry,) = call(case["pos"], case["ref"], case["alt"], [t], genome)
    assert entry.impact == case["expected"]["impact"]


def test_the_recorded_set_holds_both_readings_and_both_spellings():
    """Sec read as Ter inside VEP's codons and as Sec outside them; insertions, deletions
    and MNVs on both strands; and two edits written padded and minimal, which VEP answers
    differently with one HGVSc.
    """
    assert len(CASES) == 20
    names = [c["expected"]["hgvsp"].split(":p.")[-1] for c in CASES]
    assert sum("Ter" in n for n in names) == 14
    assert any("Sec" in n and "Ter" not in n for n in names)  # a Sec outside the window
    assert {c["model"]["strand"] for c in CASES} == {1, -1}
    shapes = {
        "mnv"
        if len(c["ref"]) == len(c["alt"])
        else "ins"
        if len(c["alt"]) > len(c["ref"])
        else "del"
        for c in CASES
    }
    assert shapes == {"mnv", "ins", "del"}
    # a Ter in VEP's name does not make the change stop_gained
    assert any(
        "Ter" in c["expected"]["hgvsp"] and "stop_gained" not in c["expected"]["consequence_terms"]
        for c in CASES
    )
    padded = [c for c in CASES if "same_edit_as" in c]
    assert len(padded) == 2
    for c in padded:
        minimal = _BY_LABEL[c["same_edit_as"]]
        assert len(minimal["ref"]) == len(minimal["alt"]) == 1 < len(c["ref"]) == len(c["alt"])
        assert minimal["expected"]["hgvsc"] == c["expected"]["hgvsc"]
        assert minimal["expected"]["hgvsp"] != c["expected"]["hgvsp"]
        assert set(minimal["expected"]["consequence_terms"]) != set(
            c["expected"]["consequence_terms"]
        )
