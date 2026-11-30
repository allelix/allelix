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


def test_formats_md_states_the_one_term_departure():
    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    assert (
        "Departure from VEP 116: such a change that leaves the protein unchanged gets the terms "
        "`synonymous_variant` and `stop_retained_variant`, impact LOW, and no HGVSp where VEP's "
        "name deletes a residue"
    ) in text
