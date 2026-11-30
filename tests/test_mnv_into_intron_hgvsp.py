"""An MNV whose VEP alleles reach into an intron has no HGVSp, as VEP 116 writes it.

VEP names the protein from its own variant: a base of it outside every exon
leaves it no translation position, so none is written, even where trimming
leaves a coding SNV (ENST00000264613.11 TC>GC: ``c.3182A>C`` and no HGVSp).
"""

import pytest
from consequence_shape_helpers import Scene


@pytest.mark.parametrize("strand", [1, -1])
def test_an_mnv_reaching_into_the_intron_has_hgvsc_but_no_hgvsp(strand):
    scene = Scene(
        [(101, "ATGGCTCAAGGCCCCGACGTGATTGGACGTAGCTAGCTAG"), (141, "GTAAGT")],
        [(101, 140), (201, 240)],
        (101, 230),
        strand,
    )
    trimmed = scene.entry(140, "G", "T")
    assert trimmed.hgvsp
    entry = scene.entry(140, "GG", "TG")
    assert entry.hgvsc == trimmed.hgvsc
    assert entry.hgvsp == ""


@pytest.mark.parametrize("strand", [1, -1])
def test_a_delins_over_a_whole_intron_keeps_its_hgvsp(strand):
    # Both ends of VEP's variant are coding: VEP maps its CDS positions from
    # them (ENST00000373548.8: c.1087_1089delinsTAGGGT, p.Lys363delinsTer).
    first = "ATGGCTCAAGGCCCCGACGTGATTGGACGTAGCTAGCTAG"
    scene = Scene([(101, first), (141, "GTAAGT")], [(101, 140), (201, 240)], (101, 230), strand)
    gone = first[-1] + "GTAAGT" + "C" * 54 + "C"
    entry = scene.entry(140, gone, "TAA")
    assert entry.hgvsp
