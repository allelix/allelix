"""MT terms and names near a completed stop and at codon 1, read from the edited protein.

On the six genes whose stop is completed by polyadenylation, a change whose
codons reach the last three CDS bases takes the ordinary terms on the edited
sequence completed with As: a residue changed before a kept stop is
``missense_variant`` or ``protein_altering_variant``, and a premature stop is
``stop_gained``, never ``stop_retained_variant`` or ``stop_lost``. A padded
same-length change is read from its trimmed form only to find what it changes;
its positions, codons and name keep VEP's allele, as on every other gene. A
change that leaves codon 1 as it was gets neither start term, and no name
where VEP's would rest on a ``start_lost`` it replaces. The proteins were
worked by hand from the rCRS in the vertebrate mitochondrial code.
"""

import json
from pathlib import Path

import pytest
from test_partial_stop_crossing_gene_end import model_reference

from allelix.consequence.caller import call

FIXTURES = Path(__file__).parent / "fixtures"
MODELS = {
    m["model"]["symbol"]: m
    for f in ("mt_partial_stop_vep116.json", "mt_start_and_stop_models.json")
    for m in json.loads((FIXTURES / f).read_text())["models"].values()
}


def _entry(symbol, pos, ref, alt):
    tx, genome = model_reference(MODELS[symbol])
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    return entry


@pytest.mark.parametrize(
    ("symbol", "pos", "ref", "alt", "protein"),
    [
        ("MT-ND2", 5510, "AT", "CAG", "Leu347Phe"),  # TTA T > TTC AG(A): the stop kept
        ("MT-ND3", 10403, "AT", "CAG", "Glu115Asp"),  # GAA T > GAC AG(A)
        ("MT-ND1", 4258, "ACCT", "CAAAG", "Thr318Gln"),  # ACC TA > CAA AG(A)
        ("MT-ND1", 4259, "CCT", "GCAG", "Thr318Ser"),
    ],
)
def test_a_residue_changed_before_a_kept_completed_stop_is_moderate(
    symbol, pos, ref, alt, protein
):
    entry = _entry(symbol, pos, ref, alt)
    terms = set(entry.terms)
    assert terms & {"missense_variant", "protein_altering_variant"}, (protein, terms)
    assert "stop_retained_variant" in terms, (protein, terms)
    assert not terms & {"stop_lost", "stop_gained", "frameshift_variant"}, (protein, terms)
    assert entry.impact == "MODERATE", (protein, entry.impact)


@pytest.mark.parametrize(
    ("symbol", "pos", "ref", "alt"),
    [
        ("MT-ND2", 5506, "TCTT", "GAAAG"),  # ATC TTA T > AGA ...: Ile346Ter, two residues shorter
        ("MT-ND1", 4257, "AACC", "CAGAA"),  # a frameshift delins ending in a premature stop
    ],
)
def test_a_premature_stop_near_a_completed_stop_is_stop_gained(symbol, pos, ref, alt):
    entry = _entry(symbol, pos, ref, alt)
    terms = set(entry.terms)
    assert "stop_gained" in terms, terms
    assert not terms & {"stop_retained_variant", "stop_lost"}, terms
    assert entry.impact == "HIGH", entry.impact


@pytest.mark.parametrize(
    ("symbol", "pos", "ref", "alt"),
    [
        ("MT-CO1", 5906, "GT", "GC"),  # ATG kept (the G is padding); c.4T>C
        ("MT-CO1", 5906, "GTT", "GCT"),
        ("MT-ND1", 3309, "AC", "AT"),  # ATA kept; codon 2 changed
    ],
)
def test_a_padded_change_that_leaves_codon_one_gets_no_start_term_and_no_name(
    symbol, pos, ref, alt
):
    entry = _entry(symbol, pos, ref, alt)
    assert not set(entry.terms) & {"start_lost", "start_retained_variant"}, entry.terms
    assert entry.hgvsp == "", entry.hgvsp  # VEP's p.Met1? goes with the start_lost replaced


def test_a_padded_synonymous_change_on_a_partial_stop_gene_keeps_vep_s_allele():
    # CCC ATG > CCT ATG over codons 2 and 3 (the A unchanged), as MT-CO1's CG>TG is named
    entry = _entry("MT-ND1", 3312, "CA", "TA")
    assert (entry.protein_position, entry.amino_acids) == ("2-3", "PM"), (
        entry.protein_position,
        entry.amino_acids,
    )
    assert entry.hgvsp.replace("%3D", "=").endswith(":p.ProMet2="), entry.hgvsp
    control = _entry("MT-CO1", 5909, "CG", "TG")
    assert (control.protein_position, control.amino_acids) == ("2-3", "FA")
    assert control.hgvsp.replace("%3D", "=").endswith(":p.PheAla2="), control.hgvsp
