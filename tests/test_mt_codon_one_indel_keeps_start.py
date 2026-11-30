"""A change in an MT codon 1 that leaves a mitochondrial start codon keeps the start.

Substitution or indel, frameshift or in-frame: where codon 1 is still a start
codon of the vertebrate mitochondrial code (ATT, ATC, ATA, ATG, GTG) after the
change, it is start_retained_variant (its bases changed), never start_lost,
beside the ordinary terms for the rest of the change.
"""

from dataclasses import replace

import pytest
from consequence_shape_helpers import Scene
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call


def _nd3(pos, ref, alt):
    item = next(m for m in MODELS if m["model"]["symbol"] == "MT-ND3")
    tx, genome = model_reference(item)
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    return entry


@pytest.mark.parametrize(
    ("pos", "ref", "alt", "more"),
    [
        (10059, "A", "AT", {"frameshift_variant"}),  # codon 1 ATA > ATT, still a start
        # the TAA at residue 2 lies past the touched codons (ATA > ATCTA): VEP's stop_gained
        # reads only those, so the ordinary terms carry no stop_gained
        (10059, "A", "ATC", {"frameshift_variant"}),
        (
            10059,
            "A",
            "ATTA",
            set(),
        ),  # in frame: ATT ATA ... (the start term, as VEP's predicates give)
    ],
)
def test_an_nd3_codon_one_indel_that_leaves_a_start_keeps_it(pos, ref, alt, more):
    entry = _nd3(pos, ref, alt)
    assert "start_lost" not in entry.terms
    assert "start_retained_variant" in entry.terms
    assert more <= entry.terms


def test_an_nd3_codon_one_deletion_that_leaves_no_start_loses_it():
    entry = _nd3(10059, "AT", "A")  # ATA AAC > AAA AC...: no start
    assert "start_lost" in entry.terms
    assert entry.hgvsp.endswith(":p.Met1?")


def test_a_minus_strand_codon_one_insertion_that_leaves_a_start_keeps_it():
    cds = "ATAAAAGCTGGTCAAACCGGTCCTGCTTAA"
    body = "C" * 20 + cds + "CCTAACC" + "C" * 10
    # the transcript starts at the CDS, as the MT transcripts do: no 5' UTR
    scene = Scene([(101, body)], [(121, 100 + len(body))], (121, 120 + len(cds)), -1)
    scene.tx = replace(scene.tx, codon_table=2)
    entry = scene.entry(122, "", "T")  # ATA > ATT AAA ..., a frameshift after a kept start
    assert "start_lost" not in entry.terms
    assert {"start_retained_variant", "frameshift_variant"} <= entry.terms
