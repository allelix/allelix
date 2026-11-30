"""The closed list of consequence terms: 26 terms, and the code emits no other.

The table below is the term table of docs/formats.md (Sequence Ontology names, VEP's
impacts, VEP's rank order). The caller's declared terms must be exactly
these; each module may write only these as literals; and an entry with any
other term cannot be built.
"""

import ast
import inspect

import pytest

from allelix.consequence import caller, coding, hgvs, location, terms
from allelix.consequence.caller import Entry
from allelix.consequence.model import Exon, Transcript

TABLE = [
    ("splice_acceptor_variant", "HIGH"),
    ("splice_donor_variant", "HIGH"),
    ("stop_gained", "HIGH"),
    ("frameshift_variant", "HIGH"),
    ("stop_lost", "HIGH"),
    ("start_lost", "HIGH"),
    ("inframe_insertion", "MODERATE"),
    ("inframe_deletion", "MODERATE"),
    ("missense_variant", "MODERATE"),
    ("protein_altering_variant", "MODERATE"),
    ("splice_donor_5th_base_variant", "LOW"),
    ("splice_region_variant", "LOW"),
    ("splice_donor_region_variant", "LOW"),
    ("splice_polypyrimidine_tract_variant", "LOW"),
    ("incomplete_terminal_codon_variant", "LOW"),
    ("start_retained_variant", "LOW"),
    ("stop_retained_variant", "LOW"),
    ("synonymous_variant", "LOW"),
    ("coding_sequence_variant", "MODIFIER"),
    ("5_prime_UTR_variant", "MODIFIER"),
    ("3_prime_UTR_variant", "MODIFIER"),
    ("non_coding_transcript_exon_variant", "MODIFIER"),
    ("intron_variant", "MODIFIER"),
    ("non_coding_transcript_variant", "MODIFIER"),
    ("upstream_gene_variant", "MODIFIER"),
    ("downstream_gene_variant", "MODIFIER"),
]

# VEP terms Allelix does not emit in 2.8 (docs/formats.md): none may appear in the code.
NOT_EMITTED = {
    "transcript_ablation",
    "transcript_amplification",
    "feature_elongation",
    "feature_truncation",
    "mature_miRNA_variant",
    "NMD_transcript_variant",
    "TFBS_ablation",
    "TFBS_amplification",
    "TF_binding_site_variant",
    "regulatory_region_ablation",
    "regulatory_region_amplification",
    "regulatory_region_variant",
    "intergenic_variant",
    "coding_transcript_variant",
    "sequence_variant",
}


def _literals(module):
    tree = ast.parse(inspect.getsource(module))
    return {
        node.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
    }


def _term_like(strings):
    known = {name for name, _ in TABLE} | NOT_EMITTED
    return {s for s in strings if s in known}


def test_the_list_is_the_term_table_in_rank_order():
    assert list(terms.TERMS) == TABLE
    assert len(TABLE) == 26


def test_the_caller_declares_exactly_the_closed_list():
    assert {name for name, _ in TABLE} == caller.EMITTED
    assert not caller.LOCATION_TERMS & caller.CODING_TERMS


@pytest.mark.parametrize(
    "module,declared",
    [(location, "LOCATION_TERMS"), (coding, "CODING_TERMS")],
    ids=["location", "coding"],
)
def test_each_module_writes_the_terms_it_declares_and_no_other(module, declared):
    written = _term_like(_literals(module))
    assert written <= {name for name, _ in TABLE}, "A term outside the closed list"
    assert written == getattr(caller, declared)


def test_no_module_names_a_term_left_out_of_2_8():
    for module in (caller, coding, hgvs, location, terms):
        assert not _literals(module) & NOT_EMITTED, module.__name__


def test_join_orders_by_rank_and_takes_the_highest_impact():
    assert terms.join({"splice_region_variant", "missense_variant"}) == (
        "missense_variant&splice_region_variant",
        "MODERATE",
    )
    assert terms.join({"intron_variant", "splice_donor_variant"}) == (
        "splice_donor_variant&intron_variant",
        "HIGH",
    )


@pytest.mark.parametrize("bad", [set(), {"intergenic_variant"}, {"missense_variant", "made_up"}])
def test_join_refuses_an_empty_set_or_a_term_outside_the_list(bad):
    with pytest.raises(ValueError, match="closed consequence list"):
        terms.join(bad)


def test_an_entry_with_a_term_outside_the_list_cannot_be_built():
    t = Transcript("ENST00000000001.1", "ENSG00000000001.1", "G", "1", 1, (Exon(1, 10, 20),))
    with pytest.raises(ValueError, match="closed consequence list"):
        Entry("A", t, frozenset({"intergenic_variant"}))
