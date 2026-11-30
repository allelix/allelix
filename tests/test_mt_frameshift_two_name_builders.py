"""An MT frameshift is named only where VEP's own name for it is true.

VEP 116 builds a frameshift's name from the transcript's reference peptide but
translates the edited sequence by the standard code. Where that reading differs
from the vertebrate mitochondrial code's (AGA and AGG are stops, ATA is Met and
TGA is Trp there), VEP's name is false, and the entry has none; its terms stay.
"""

from dataclasses import replace

import pytest
from consequence_shape_helpers import PROTEIN, Scene

CDS = "ATGAAAGCTGGTCAAATATGGCCTGCTGGTTAA"  # Met Lys Ala Gly Gln Met Trp Pro Ala Gly Ter
TRAP_UTR = "ACTGACTAAGCAGATGAAC" + "C" * 10  # TGA and AGA before TAA
CLEAN_UTR = "CCTAGCTAACC" + "C" * 10  # TAG and TAA only


def _scene(utr, strand, table=2):
    body = "C" * 20 + CDS + utr
    scene = Scene([(101, body)], [(101, 100 + len(body))], (121, 120 + len(CDS)), strand)
    scene.tx = replace(scene.tx, codon_table=table)
    return scene


def _entry(scene, index, gone, came):
    # ``index``: the 0-based CDS position the change starts at (an insertion goes before it)
    return scene.entry(121 + index, gone, came)


# (CDS index, gone, came, the table-2 name, VEP's standard-code name)
FALSE_NAMES = [
    (3, "", "A", "p.Ala3SerfsTer14", "p.Ala3SerfsTer11"),  # TerN: a TGA in the new frame
    (4, "", "G", "p.Lys2Ter", "p.Lys2ArgfsTer12"),  # AGA: an immediate stop in table 2
    (4, "", "T", "p.Lys2MetfsTer15", "p.Lys2IlefsTer12"),  # ATA: Met, not Ile
    (17, "", "A", "p.Trp7MetfsTer10", "p.Met6IlefsTer8"),  # VEP starts at an unchanged ATA
    (20, "", "A", "p.Pro8AlafsTer9", "p.Trp7Ter"),  # TGA read as a stop
]


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(("index", "gone", "came", "table2", "standard"), FALSE_NAMES)
def test_a_frameshift_whose_standard_code_name_is_false_is_unnamed(
    strand, index, gone, came, table2, standard
):
    entry = _entry(_scene(TRAP_UTR, strand), index, gone, came)
    assert "frameshift_variant" in entry.terms
    assert entry.hgvsp == ""
    assert entry.hgvsc  # the HGVSc is unchanged


def test_an_immediate_table_2_stop_keeps_stop_gained():
    entry = _entry(_scene(TRAP_UTR, 1), 4, "", "G")
    assert {"frameshift_variant", "stop_gained"} <= entry.terms
    assert entry.impact == "HIGH"


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    ("index", "gone", "came", "name"),
    [(3, "", "A", "p.Ala3SerfsTer11"), (4, "", "C", "p.Lys2ThrfsTer12")],
)
def test_a_frameshift_both_codes_name_alike_keeps_its_name(strand, index, gone, came, name):
    entry = _entry(_scene(CLEAN_UTR, strand), index, gone, came)
    assert entry.hgvsp == f"{PROTEIN}:{name}"


def test_a_standard_code_transcript_keeps_its_frameshift_name():
    entry = _entry(_scene(TRAP_UTR, 1, table=1), 4, "", "G")
    assert entry.hgvsp == f"{PROTEIN}:p.Lys2ArgfsTer12"


def test_an_in_frame_insertion_is_not_judged_by_the_frameshift_rule():
    entry = _entry(_scene(TRAP_UTR, 1), 3, "", "GGT")
    assert "frameshift_variant" not in entry.terms
    assert entry.hgvsp
