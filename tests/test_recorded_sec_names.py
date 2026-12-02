"""VEP 116's recorded answers beside a selenocysteine codon, plus padded-vs-minimal parity.

Allelix follows VEP 116 at selenocysteine (Sec) codons for genuine edits spanning
a Sec codon. VEP retranslates the codons a change spans (after its 3' shift for
an insertion) and reads every TGA there as a stop, a Sec codon the edit leaves
unchanged included (``p.Sec428delinsPheTer`` for an insertion before SELENON's
Sec428). A Sec codon outside those codons moves with the protein and stays Sec
(``p.Cys427_Sec428insGly``).

Departure from VEP 116: when a same-length allele is padded with unchanged
flanking bases that span a Sec codon, Allelix evaluates coding terms and HGVSp
from the trimmed change so padded and minimal spellings agree (``CTGAG>CTGAA``
matches ``G>A`` as ``missense_variant`` / ``p.Gly429Ser``; ``TTCAT>GTCAT``
matches ``T>G`` as ``missense_variant`` / ``p.Lys97Gln``).

Each unpadded recorded case is VEP 116's answer verbatim; each padded recorded
case matches its minimal sibling in terms, impact, HGVSc, and HGVSp across the
caller, JSON, and CSQ.
"""

import pytest
from consequence_shape_helpers import PROTEIN, Scene
from recorded_consequence_helpers import assert_recorded, cases
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call, call_record
from allelix.consequence.model import Exon, Transcript

CASES = cases("sec_name")
_BY_LABEL = {c["label"]: c for c in CASES}
_UNPADDED = [c for c in CASES if "same_edit_as" not in c]
_PADDED = [c for c in CASES if "same_edit_as" in c]


def _model(case):
    model = dict(case["model"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    return Transcript(**model), Genome(case["chrom"], case["windows"])


@pytest.mark.parametrize("case", _UNPADDED, ids=[c["label"] for c in _UNPADDED])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_sec_answer_is_vep_116s_recorded_answer(case, output):
    assert_recorded(case, output)
    t, genome = _model(case)
    (entry,) = call(case["pos"], case["ref"], case["alt"], [t], genome)
    assert entry.impact == case["expected"]["impact"]


@pytest.mark.parametrize("case", _PADDED, ids=[c["label"] for c in _PADDED])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_padded_same_length_over_sec_matches_its_minimal_sibling(case, output):
    minimal = _BY_LABEL[case["same_edit_as"]]
    # Fixture holds raw VEP 116 reply showing VEP's padded-vs-minimal divergence.
    assert minimal["expected"]["hgvsp"] != case["expected"]["hgvsp"]
    assert set(minimal["expected"]["consequence_terms"]) != set(
        case["expected"]["consequence_terms"]
    )
    # Allelix evaluates coding terms and HGVSp from the trimmed change -> full parity.
    parity_case = {**case, "expected": minimal["expected"]}
    assert_recorded(parity_case, output)
    t, genome = _model(case)
    (entry,) = call(case["pos"], case["ref"], case["alt"], [t], genome)
    assert entry.impact == minimal["expected"]["impact"]


def test_multi_alt_padded_snv_alongside_deletion_over_sec_matches_minimal():
    """A minimal SNV padded only because a sibling ALT deletes across Sec keeps minimal terms."""
    padded = _BY_LABEL["SELENON 25812788 CTGAG>CTGAA"]
    minimal = _BY_LABEL[padded["same_edit_as"]]
    t, genome = _model(padded)
    # Record REF=CTGAG with ALT=[CTGAA, C] (4 bp deletion across Sec428 + SNV G>A at +4).
    entries_by_alt = call_record(padded["pos"], padded["ref"], [padded["alt"], "C"], [t], genome)
    (snv_entry,) = entries_by_alt[0]
    assert set(snv_entry.terms) == set(minimal["expected"]["consequence_terms"])
    assert snv_entry.impact == minimal["expected"]["impact"]
    assert snv_entry.hgvsc == minimal["expected"]["hgvsc"]
    assert snv_entry.hgvsp == minimal["expected"]["hgvsp"]


# Synthetic scene: ATG GCT CAG TGA GGG CCC TAA (M A Q U G P *, Sec at codon 4, CDS 101-121,
# exon 95-130 so 5' UTR is 95-100 and 3' UTR is 122-130).
_SYNTH_SEQ = "AAAAAAATGGCTCAGTGAGGGCCCTAAAAAAAAAAAA"  # 95..131 (37 bp), CDS 101..121


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    ("minimal_edit", "padded_edit", "expected_terms", "expected_impact", "expected_hgvsp"),
    [
        # Synonymous Gly5 (GGG>GGA) padded across untouched Sec4 (TGA): must NOT emit p.Sec4Ter!
        (
            (115, "G", "A"),
            (110, "TGAGGG", "TGAGGA"),
            {"synonymous_variant"},
            "LOW",
            f"{PROTEIN}:p.Gly5%3D",
        ),
        # Missense Gly5 (GGG>AGG, Gly5Arg) padded across untouched Sec4 (TGA).
        (
            (113, "G", "A"),
            (110, "TGAG", "TGAA"),
            {"missense_variant"},
            "MODERATE",
            f"{PROTEIN}:p.Gly5Arg",
        ),
        # Real stop_gained Gln3 (CAG>TAG) padded across untouched Sec4 (TGA).
        (
            (107, "C", "T"),
            (107, "CAGTGA", "TAGTGA"),
            {"stop_gained"},
            "HIGH",
            f"{PROTEIN}:p.Gln3Ter",
        ),
        # Direct edit inside Sec4 (TGA>TGG, Sec4Trp) padded on both flanks.
        (
            (112, "A", "G"),
            (109, "GTGAG", "GTGGG"),
            {"missense_variant"},
            "MODERATE",
            f"{PROTEIN}:p.Sec4Trp",
        ),
    ],
    ids=["synonymous_over_sec", "missense_over_sec", "real_stop_over_sec", "edit_inside_sec"],
)
def test_synthetic_padded_same_length_parity_over_sec(
    strand, minimal_edit, padded_edit, expected_terms, expected_impact, expected_hgvsp
):
    scene = Scene([(95, _SYNTH_SEQ)], [(95, 130)], (101, 121), strand, sec=(4,))
    minimal = scene.entry(*minimal_edit)
    padded = scene.entry(*padded_edit)
    assert set(minimal.terms) == expected_terms
    assert set(padded.terms) == expected_terms
    assert padded.impact == minimal.impact == expected_impact
    assert padded.hgvsc == minimal.hgvsc
    assert padded.hgvsp == minimal.hgvsp == expected_hgvsp


@pytest.mark.parametrize("strand", [1, -1])
def test_padded_utr_snv_spanning_untouched_sec_does_not_emit_stop_gained(strand):
    # Sec at last coding codon before stop: ATG GCT TGA TAA (CDS 101..112), 3' UTR 113..120.
    seq = "ATGGCTTGATAAAAAAAAA"  # 101..119
    scene = Scene([(101, seq)], [(101, 119)], (101, 112), strand, sec=(3,))
    minimal = scene.entry(114, "A", "G")
    padded = scene.entry(107, "TGATAAAA", "TGATAAAG")
    assert "stop_gained" not in padded.terms
    assert "3_prime_UTR_variant" in padded.terms
    assert set(minimal.terms) == {"3_prime_UTR_variant"}
    assert padded.impact == minimal.impact == "MODIFIER"
    assert padded.hgvsc == minimal.hgvsc
    assert padded.hgvsp == minimal.hgvsp == ""


def test_the_recorded_set_holds_both_readings_and_both_spellings():
    """Sec read as Ter inside VEP's codons and as Sec outside them; insertions, deletions
    and MNVs on both strands; and two edits written padded and minimal, whose raw VEP 116
    replies diverge while Allelix keeps them aligned.
    """
    assert len(CASES) == 20
    assert len(_UNPADDED) == 18
    assert len(_PADDED) == 2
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
    for c in _PADDED:
        minimal = _BY_LABEL[c["same_edit_as"]]
        assert len(minimal["ref"]) == len(minimal["alt"]) == 1 < len(c["ref"]) == len(c["alt"])
        assert minimal["expected"]["hgvsc"] == c["expected"]["hgvsc"]
        assert minimal["expected"]["hgvsp"] != c["expected"]["hgvsp"]
        assert set(minimal["expected"]["consequence_terms"]) != set(
            c["expected"]["consequence_terms"]
        )
