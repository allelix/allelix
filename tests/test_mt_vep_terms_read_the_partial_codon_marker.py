"""Our reading of VEP 116's terms on a polyadenylation-completed stop gives VEP's marker.

VEP reads incomplete_terminal_codon_variant from the real partial codon. The
product's own terms read the completed codon (a change that leaves the partial
bases as they were has no marker there), but the VEP reading must give VEP's
term set. Each case is VEP 116's reply for that MT record and the gene's own
transcript (the cand8 MT request, IDs as noted); the controls are records where
the two readings already agreed.
"""

import pytest
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import vep_alleles, vep_minimised
from allelix.consequence.coding import Codons

CODING = {
    "stop_gained", "stop_lost", "stop_retained_variant", "missense_variant",
    "protein_altering_variant", "frameshift_variant", "inframe_insertion", "inframe_deletion",
    "synonymous_variant", "incomplete_terminal_codon_variant", "coding_sequence_variant",
    "start_lost", "start_retained_variant",
}  # fmt: skip
MARKER = "incomplete_terminal_codon_variant"
CASES = [
    # (gene, pos, ref, alt, VEP 116's coding terms, reply ID)
    ("MT-CO3", 9990, "T", "A", {"coding_sequence_variant", MARKER}, "s343"),
    ("MT-CO3", 9989, "T", "TAA", {"coding_sequence_variant", "inframe_insertion", MARKER}, "s346"),
    ("MT-ND1", 4260, "CTA", "CAGG", {"coding_sequence_variant", "stop_gained", MARKER}, "s1074"),
    ("MT-CO3", 9989, "T", "TAGA", {"inframe_insertion", "stop_gained", MARKER}, "s348"),
    ("MT-CYB", 15886, "CT", "C", {"protein_altering_variant", MARKER}, "s710"),
]
CONTROLS = [
    ("MT-CO3", 9988, "CTT", "ACA", {"coding_sequence_variant", "missense_variant"}, "s205"),
    ("MT-CO3", 9986, "GTCTT", "GAAA", {"frameshift_variant"}, "s103"),
    ("MT-CO3", 9984, "GGGTC", "GAAA", {"frameshift_variant", "stop_lost"}, "s1"),
]


def _vep_reading(symbol, pos, ref, alt):
    tx, genome = model_reference(next(m for m in MODELS if m["model"]["symbol"] == symbol))
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    start, vref, (valt,) = vep_alleles(pos, ref, [alt])
    change = vep_minimised(pos, ref, alt, start, vref, valt)
    return Codons(change, tx, genome).vep_terms() & CODING


@pytest.mark.parametrize("symbol,pos,ref,alt,vep,reply", CASES + CONTROLS)
def test_the_vep_reading_gives_vep_s_terms(symbol, pos, ref, alt, vep, reply):
    assert _vep_reading(symbol, pos, ref, alt) == vep, reply
