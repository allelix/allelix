"""An MT codon 1 is read as on the nuclear code, its start set table 2's.

Each case is VEP 116's reply for that MT record and the gene's own transcript.
An insertion that leaves the old start one codon later, its new codon 1 no
start of table 2, loses the start as a nuclear one does: start_lost +
start_retained_variant (HIGH), stop_gained beside them where a stop forms. VEP
116 gives start_retained_variant alone there (LOW), reading only table 2's
start set; that is a documented departure, and our reading of VEP's terms
still gives VEP's answer. Its name is VEP's or none: VEP writes residue 0
(p.Thr0_Thr1insLys), no valid name. A deletion of the whole codon 1 is read
the same way: where the codon it leaves first is no start of table 2, it is
what the nuclear code gives for c.1_3del, start_lost + inframe_deletion
(HIGH), with no name (VEP 116: inframe_deletion, p.Met1del, a documented
departure; the name is none because a deletion name would contradict the
start_lost reading); where that codon is a start, VEP's answer exactly.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call, vep_alleles, vep_minimised
from allelix.consequence.coding import Codons
from allelix.consequence.model import Exon, Transcript

CASES = cases("mt_codon_one_start")
NUCLEAR = list({c["transcript"]: c for c in cases("start_insertion_before_met1")}.values())
TABLE2_STARTS = {"ATT", "ATC", "ATA", "ATG", "GTG"}
NUCLEAR_C1_3DEL = {"start_lost", "inframe_deletion"}
CODING = {
    "stop_gained", "stop_lost", "stop_retained_variant", "missense_variant",
    "protein_altering_variant", "frameshift_variant", "inframe_insertion", "inframe_deletion",
    "synonymous_variant", "incomplete_terminal_codon_variant", "coding_sequence_variant",
    "start_lost", "start_retained_variant",
}  # fmt: skip


def _scene(case):
    model = dict(case["model"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    return Transcript(**model), Genome(case["chrom"], case["windows"])


def _ids(selected):
    return [c["label"] for c in selected]


def test_the_witnesses_and_their_classes():
    by_class = {}
    for c in CASES:
        stop = "stop_gained" in c["vep"]["consequence_terms"]
        by_class.setdefault((c["class"], stop), []).append(c)
    assert {k: len(v) for k, v in by_class.items()} == {
        ("a", False): 13,
        ("b", False): 120,
        ("b", True): 24,
    }
    assert len({c["transcript"] for c in CASES if c["class"] == "b"}) == 12
    for c in CASES:
        if c["class"] == "b":
            # VEP's codons: the edited first codon is no start of table 2
            assert c["codons"][4:7].upper() == c["edited_codon_one"] not in TABLE2_STARTS
            assert c["amino_acids"].startswith("M/") and c["amino_acids"].endswith("M")
            assert c["vep"]["impact"] == (
                "HIGH" if "stop_gained" in c["vep"]["consequence_terms"] else "LOW"
            )
            assert c["expected"]["impact"] == "HIGH" and c["expected"]["hgvsp"] == ""
        elif c["edited_codon_one"] in TABLE2_STARTS:
            assert c["expected"] == c["vep"]
        else:
            assert c["vep"]["consequence_terms"] == ["inframe_deletion"]
            assert c["expected"] == {
                "consequence_terms": sorted(NUCLEAR_C1_3DEL),
                "impact": "HIGH",
                "hgvsc": c["vep"]["hgvsc"],
                "hgvsp": "",
            }
    assert sum(c["class"] == "a" and c["edited_codon_one"] in TABLE2_STARTS for c in CASES) == 1


@pytest.mark.parametrize("case", CASES, ids=_ids(CASES))
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_the_product_reads_codon_one_as_on_the_nuclear_code(case, output):
    assert_recorded(case, output)


@pytest.mark.parametrize("case", CASES, ids=_ids(CASES))
def test_the_product_impact(case):
    tx, genome = _scene(case)
    (entry,) = call(case["pos"], case["ref"], case["alt"], [tx], genome)
    assert entry.impact == case["expected"]["impact"]


@pytest.mark.parametrize("case", CASES, ids=_ids(CASES))
def test_the_vep_reading_gives_vep_s_terms(case):
    tx, genome = _scene(case)
    start, vref, (valt,) = vep_alleles(case["pos"], case["ref"], [case["alt"]])
    change = vep_minimised(case["pos"], case["ref"], case["alt"], start, vref, valt)
    found = Codons(change, tx, genome).vep_terms() & CODING
    assert found == set(case["vep"]["consequence_terms"]), case["reply_id"]


@pytest.mark.parametrize("case", NUCLEAR, ids=[c["transcript"] for c in NUCLEAR])
def test_the_nuclear_code_reads_a_whole_codon_one_deletion_so(case):
    # The shape the MT deletions follow, on the recorded CFTR and HBB models
    tx, genome = _scene(case)
    pos = tx.cds_start - 1 if tx.strand > 0 else tx.cds_end - 3
    ref = genome.sequence(case["chrom"], pos, pos + 3)
    (entry,) = call(pos, ref, ref[0], [tx], genome)
    assert entry.hgvsc.endswith(":c.1_3del")
    assert set(entry.terms) == NUCLEAR_C1_3DEL
    assert entry.impact == "HIGH"
