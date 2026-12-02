"""A change over the stop that leaves the protein unchanged: synonymous and stop retained.

VEP 116 reads the partial codon such a change leaves as a stop and calls it a
protein-altering change (DHDDS ``c.999_1002del``, GCC TGA to GCA TGA:
``inframe_deletion`` and ``stop_retained_variant``, MODERATE). The translated
edited protein equals the reference protein, so Allelix writes
``synonymous_variant`` and ``stop_retained_variant``, impact LOW: its one
departure from VEP's terms. Any non-coding term VEP gives stays. The HGVSp
stays withheld. A change over the stop that alters the protein keeps VEP's terms.
"""

from pathlib import Path

import pytest
from consequence_shape_helpers import Scene


def _scene(cds, utr, strand):
    return Scene([(101, cds + utr)], [(101, 100 + len(cds + utr))], (101, 100 + len(cds)), strand)


@pytest.mark.parametrize("strand", [1, -1])
def test_an_unchanged_protein_over_the_stop_is_synonymous_and_stop_retained(strand):
    # GCC TGA to GC + the UTR's ATGA: GCA TGA, Ala2 and the stop kept
    entry = _scene("ATGGCCTGA", "ATGAGCCGCCGCC", strand).entry(104, "GCCTGA", "GC")
    assert entry.consequence == "stop_retained_variant&synonymous_variant"
    assert entry.impact == "LOW"
    assert entry.hgvsp == ""


@pytest.mark.parametrize("strand", [1, -1])
def test_a_changed_residue_with_the_stop_kept_keeps_vep_terms(strand):
    # TGT TGA to GC + the UTR's GTGA: GCG TGA, Cys2Ala, the stop kept (VEP's terms)
    entry = _scene("ATGTGTTGA", "GTGAGCCGCCGCC", strand).entry(104, "TGTTGA", "GC")
    assert entry.consequence == "protein_altering_variant&stop_retained_variant"
    assert entry.impact == "MODERATE"


@pytest.mark.parametrize("strand", [1, -1])
def test_a_lost_stop_keeps_vep_terms(strand):
    # TAA to T: the protein runs on into the UTR
    entry = _scene("ATGGCTTAA", "GCCGCCGCCTGA", strand).entry(107, "TAA", "T")
    assert "synonymous_variant" not in entry.consequence


@pytest.mark.parametrize("strand", [1, -1])
def test_same_length_change_over_sec_keeps_stop_gained_high_impact(strand):
    # Codon 2 is Ala (GCC -> GCA), codon 3 is Sec (TGA), codon 4 is Ala (GCC -> GCA):
    # a genuine same-length edit spanning the Sec TGA codon keeps VEP's stop_gained
    # (HIGH) and never downgrades to stop_retained_variant (LOW). By contrast, a padded
    # SNV whose unchanged flank merely touches the Sec codon evaluates from its trimmed
    # change (synonymous_variant, LOW).
    scene = Scene(
        [(101, "ATGGCCTGAGCCTAACCCCCCCCCC")],
        [(101, 125)],
        (101, 115),
        strand,
        sec=(3,),
    )
    entry = scene.entry(106, "CTGAGCC", "ATGAGCA")
    assert "stop_gained" in entry.terms
    assert "stop_retained_variant" not in entry.terms
    assert entry.impact == "HIGH"
    padded = scene.entry(109, "AGCC", "AGCA")
    assert padded.terms == frozenset({"synonymous_variant"})
    assert padded.impact == "LOW"


@pytest.mark.parametrize("strand", [1, -1])
def test_same_length_change_over_non_atg_start_keeps_start_lost_high_impact(strand):
    # Codon 1 is non-ATG start (CTG, initial_met), codon 2 is Ala (GCC -> GCA): same-length
    # edit away from the stop keeps CTG in the altered span; must keep VEP's start_lost
    # (HIGH), never downgrade to stop_retained_variant (LOW).
    from dataclasses import replace

    scene = Scene([(101, "CTGGCCTAACCCCCCCCCC")], [(101, 119)], (101, 109), strand)
    scene.tx = replace(scene.tx, flags=frozenset({"initial_met"}))
    entry = scene.entry(103, "GGCC", "GGCA")
    assert "start_lost" in entry.terms
    assert "stop_retained_variant" not in entry.terms
    assert entry.impact == "HIGH"


def test_formats_md_states_the_one_term_departure():
    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    assert (
        "Departure from VEP 116: such a change that leaves the protein unchanged gets the terms "
        "`synonymous_variant` and `stop_retained_variant`, impact LOW, and no HGVSp where VEP's "
        "name deletes a residue"
    ) in text
