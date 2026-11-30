"""Every closed-list term on a synthetic genome, by VEP 116's rules.

Each expected value is worked by hand from Ensembl VEP 116's predicates
(``VariationEffect.pm``, ``BaseTranscriptVariationAllele::_intron_effects``,
VEP's VCF reading). They pin the rules where VEP's own choices are easy to
get wrong:

- no ``intron_variant`` at intron bases +1, +2, -1 and -2;
- no ``splice_region_variant`` beside a donor, acceptor, donor-region or
  fifth-base term;
- ``non_coding_transcript_variant`` only off a non-coding transcript's exons;
- an indel's codons and amino acids are read from VEP's alleles (only the
  shared first base dropped), so an insertion between codons is ``-/A``.

The genome is one chromosome ``1`` of ``C``s with four transcripts written
in: T1 (plus strand, coding, three exons), T2 (minus strand, coding, two
exons), T3 (plus strand, non-coding, two exons) and T4 (plus strand, one
exon, a CDS whose last codon is incomplete).
"""

import pytest

from allelix.consequence.caller import call, call_record, vep_alleles
from allelix.consequence.codons import complement
from allelix.consequence.model import Exon, Transcript

# T1's CDS: 17 codons, M K W A A A R Y G G G G Q L S E *.
T1_CDS = "ATG AAA TGG GCT GCT GCT CGT TAC GGA GGA GGA GGA CAG CTG TCA GAA TAA".replace(" ", "")
# T2's CDS (transcript orientation): M K W A R G Q *.
T2_CDS = "ATG AAA TGG GCT CGT GGA CAG TAA".replace(" ", "")
T4_CDS = "ATGAAAT"
# T5, on the vertebrate mitochondrial code: an ATT start and an incomplete stop.
T5_CDS = "ATTAAAT"


def _t1_genomic(p):
    """T1's CDS position p at its genomic position: 121-130, 201-230, 301-311."""
    if p <= 10:
        return 120 + p
    if p <= 40:
        return 190 + p
    return 260 + p


def _t2_genomic(p):
    """T2's CDS position p (transcript orientation) at its genomic position."""
    c = p + 10  # ten bases of 5' UTR: the CDS starts at cDNA 11
    return 1280 - (c - 1) if c <= 30 else 1180 - (c - 31)


class Genome:
    def __init__(self):
        bases = ["C"] * 1400
        for p, base in enumerate(T1_CDS, 1):
            bases[_t1_genomic(p) - 1] = base
        for p, base in enumerate(T2_CDS, 1):
            bases[_t2_genomic(p) - 1] = complement(base)
        for i, base in enumerate(T4_CDS):
            bases[611 + i - 1] = base
        for i, base in enumerate(T5_CDS):
            bases[711 + i - 1] = base
        self.seq = "".join(bases)

    def sequence(self, chrom, start, end):
        assert chrom == "1"
        return "".join(
            self.seq[p - 1] if 1 <= p <= len(self.seq) else "N" for p in range(start, end + 1)
        )


GENOME = Genome()

T1 = Transcript(
    "ENST00000000001.1",
    "ENSG00000000001.1",
    "GENE1",
    "1",
    1,
    (Exon(1, 101, 130), Exon(2, 201, 230), Exon(3, 301, 340)),
    cds_start=121,
    cds_end=311,
    protein="ENSP00000000001.1",
)
T2 = Transcript(
    "ENST00000000002.1",
    "ENSG00000000002.1",
    "GENE2",
    "1",
    -1,
    (Exon(1, 1251, 1280), Exon(2, 1151, 1180)),
    cds_start=_t2_genomic(len(T2_CDS)),
    cds_end=1270,
    protein="ENSP00000000002.1",
)
T3 = Transcript(
    "ENST00000000003.1",
    "ENSG00000000003.1",
    "GENE3",
    "1",
    1,
    (Exon(1, 401, 420), Exon(2, 451, 470)),
    biotype="lncRNA",
)
T4 = Transcript(
    "ENST00000000004.1",
    "ENSG00000000004.1",
    "GENE4",
    "1",
    1,
    (Exon(1, 601, 640),),
    cds_start=611,
    cds_end=617,
    protein="ENSP00000000004.1",
)


T5 = Transcript(
    "ENST00000000005.1",
    "ENSG00000000005.1",
    "GENE5",
    "1",
    1,
    (Exon(1, 701, 717),),
    cds_start=711,
    cds_end=717,
    protein="ENSP00000000005.1",
    codon_table=2,
    flags=frozenset({"incomplete_stop"}),
)


def _one(pos, ref, alt, t):
    entries = call(pos, ref, alt, [t], GENOME)
    assert len(entries) == 1
    return entries[0]


def _ref(pos, length=1):
    return GENOME.sequence("1", pos, pos + length - 1)


def test_the_fixture_is_what_the_cases_assume():
    assert T1.cds(GENOME) == T1_CDS
    assert T2.cds(GENOME) == T2_CDS
    assert T4.cds(GENOME) == T4_CDS
    assert T2.cds_start == 1177


# (case, transcript, pos, ALT or (REF, ALT), expected terms)
CASES = [
    # Location only.
    ("upstream_plus", T1, 50, "A", {"upstream_gene_variant"}),
    ("downstream_plus", T1, 400, "A", {"downstream_gene_variant"}),
    ("upstream_minus", T2, 1300, "A", {"upstream_gene_variant"}),
    ("downstream_minus", T2, 1100, "A", {"downstream_gene_variant"}),
    ("five_prime_utr", T1, 110, "A", {"5_prime_UTR_variant"}),
    ("three_prime_utr", T1, 330, "A", {"3_prime_UTR_variant"}),
    ("deep_intron", T1, 160, "A", {"intron_variant"}),
    # The splice bases (T1's intron 1 is 131-200).
    ("donor_plus_1", T1, 131, "A", {"splice_donor_variant"}),
    ("acceptor_minus_1", T1, 200, "A", {"splice_acceptor_variant"}),
    ("donor_region_plus_3", T1, 133, "A", {"splice_donor_region_variant", "intron_variant"}),
    ("fifth_base", T1, 135, "A", {"splice_donor_5th_base_variant", "intron_variant"}),
    ("region_plus_7", T1, 137, "A", {"splice_region_variant", "intron_variant"}),
    ("ppt_minus_11", T1, 190, "A", {"splice_polypyrimidine_tract_variant", "intron_variant"}),
    (
        "ppt_and_region_minus_6",
        T1,
        195,
        "A",
        {"splice_polypyrimidine_tract_variant", "splice_region_variant", "intron_variant"},
    ),
    # The same on the minus strand (T2's intron is 1181-1250; its donor side is 1250).
    ("donor_minus_strand", T2, 1250, "A", {"splice_donor_variant"}),
    ("acceptor_minus_strand", T2, 1181, "A", {"splice_acceptor_variant"}),
    (
        "fifth_base_minus_strand",
        T2,
        1246,
        "A",
        {"splice_donor_5th_base_variant", "intron_variant"},
    ),
    ("ppt_minus_strand", T2, 1190, "A", {"splice_polypyrimidine_tract_variant", "intron_variant"}),
    # Coding SNVs on T1.
    ("missense", T1, _t1_genomic(5), "G", {"missense_variant"}),
    ("synonymous", T1, _t1_genomic(18), "C", {"synonymous_variant"}),
    ("stop_gained", T1, _t1_genomic(24), "A", {"stop_gained"}),
    ("stop_lost", T1, _t1_genomic(49), "C", {"stop_lost"}),
    ("stop_retained", T1, _t1_genomic(51), "G", {"stop_retained_variant"}),
    ("start_lost", T1, _t1_genomic(1), "C", {"start_lost"}),
    ("exonic_splice_region", T1, 203, "A", {"missense_variant", "splice_region_variant"}),
    ("unknown_base", T1, _t1_genomic(5), "N", {"coding_sequence_variant"}),
    # Coding SNVs on T2 (minus strand): ALT given forward strand.
    ("missense_minus_strand", T2, _t2_genomic(5), "C", {"missense_variant"}),
    ("stop_gained_minus_strand", T2, _t2_genomic(9), "T", {"stop_gained"}),
    # Indels and a delins on T1, as VCF writes them (padding base first).
    ("frameshift", T1, _t1_genomic(24), ("CG", "C"), {"frameshift_variant"}),
    ("inframe_deletion", T1, _t1_genomic(27), ("AGGA", "A"), {"inframe_deletion"}),
    ("inframe_insertion", T1, _t1_genomic(15), ("T", "TGCT"), {"inframe_insertion"}),
    ("protein_altering", T1, _t1_genomic(4), ("AAA", "CCCCCC"), {"protein_altering_variant"}),
    ("start_retained", T1, _t1_genomic(2), ("T", "TGAT"), {"start_retained_variant"}),
    # A non-coding transcript.
    ("non_coding_exon", T3, 410, "A", {"non_coding_transcript_exon_variant"}),
    ("non_coding_intron", T3, 430, "A", {"intron_variant", "non_coding_transcript_variant"}),
    (
        "non_coding_exon_splice_region",
        T3,
        419,
        "A",
        {"splice_region_variant", "non_coding_transcript_exon_variant"},
    ),
    # An incomplete last codon.
    (
        "incomplete_terminal_codon",
        T4,
        617,
        "C",
        {"incomplete_terminal_codon_variant", "coding_sequence_variant"},
    ),
]


@pytest.mark.parametrize(
    "transcript,pos,alleles,expected",
    [case[1:] for case in CASES],
    ids=[case[0] for case in CASES],
)
def test_each_case_gets_vep_s_terms(transcript, pos, alleles, expected):
    ref, alt = alleles if isinstance(alleles, tuple) else (_ref(pos), alleles)
    assert _ref(pos, len(ref)) == ref, "The case's REF must match the genome"
    assert set(_one(pos, ref, alt, transcript).terms) == expected


def test_every_closed_list_term_has_a_case():
    from allelix.consequence.terms import TERMS

    covered = set().union(*(case[4] for case in CASES))
    assert covered == {term for term, _impact in TERMS}


def test_the_missense_entry_has_vep_s_fields():
    e = _one(_t1_genomic(5), "A", "G", T1)
    assert (e.consequence, e.impact) == ("missense_variant", "MODERATE")
    assert (e.exon, e.intron) == ("1/3", "")
    assert (e.cdna_position, e.cds_position, e.protein_position) == ("25", "5", "2")
    assert (e.amino_acids, e.codons) == ("K/R", "aAa/aGa")
    assert e.hgvsc == "ENST00000000001.1:c.5A>G"
    assert e.hgvsp == "ENSP00000000001.1:p.Lys2Arg"


def test_a_synonymous_entry_is_written_with_an_escaped_equals_sign():
    e = _one(_t1_genomic(18), "T", "C", T1)
    assert (e.amino_acids, e.codons) == ("A", "gcT/gcC")
    assert e.hgvsp == "ENSP00000000001.1:p.Ala6%3D"


def test_a_change_in_an_incomplete_last_codon_has_its_cds_position_but_no_hgvsp():
    e = _one(617, "T", "C", T4)
    assert e.cds_position == "7" and e.hgvsc == "ENST00000000004.1:c.7T>C"
    assert e.hgvsp == "", "No whole codon to name"


def test_the_minus_strand_missense_is_read_in_transcript_orientation():
    e = _one(_t2_genomic(5), "T", "C", T2)
    assert (e.cds_position, e.protein_position) == ("5", "2")
    assert (e.amino_acids, e.codons) == ("K/R", "aAa/aGa")
    assert e.hgvsc == "ENST00000000002.1:c.5A>G"


def test_an_insertion_between_codons_is_shown_as_vep_shows_it():
    e = _one(_t1_genomic(15), "T", "TGCT", T1)
    assert e.allele == "GCT"
    assert (e.cds_position, e.protein_position) == ("15-16", "5-6")
    assert (e.amino_acids, e.codons) == ("-/A", "-/GCT")


def test_an_inframe_deletion_is_shown_as_vep_shows_it():
    e = _one(_t1_genomic(27), "AGGA", "A", T1)
    assert e.allele == "-"
    assert (e.cds_position, e.protein_position) == ("28-30", "10")
    assert (e.amino_acids, e.codons) == ("G/-", "GGA/-")


def test_upstream_and_downstream_entries_carry_vep_s_distance():
    assert _one(50, "C", "A", T1).distance == 51
    assert _one(400, "C", "A", T1).distance == 60
    assert _one(1300, "C", "A", T2).distance == 20
    assert _one(1100, "C", "A", T2).distance == 51


def test_a_change_beyond_5000_bases_gets_no_entry():
    far = Transcript("ENST00000000009.1", "G9", "G9", "1", 1, (Exon(1, 6000, 6100),))
    assert call(999, "C", "A", [far], GENOME) == []
    assert len(call(1000, "C", "A", [far], GENOME)) == 1


@pytest.mark.parametrize(
    "ref,alts,expected",
    [
        ("A", ["G"], (100, "A", ["G"])),  # SNV: nothing dropped
        ("CAT", ["CGT"], (100, "CAT", ["CGT"])),  # MNV: nothing dropped, nothing trimmed
        ("T", ["TGCT"], (101, "", ["GCT"])),  # insertion: the padding base dropped
        ("AGGA", ["A"], (101, "GGA", [""])),  # deletion
        ("A", ["AT", "C"], (100, "A", ["AT", "C"])),  # first bases differ: nothing dropped
        ("A", ["AT", "AC"], (101, "", ["T", "C"])),  # all share A
        ("A", ["AT", "*"], (101, "", ["T", "*"])),  # ``*`` aside
    ],
)
def test_alleles_are_read_as_vep_reads_a_vcf_line(ref, alts, expected):
    assert vep_alleles(100, ref, alts) == expected


def test_a_merged_record_gets_entries_per_alt_and_none_for_a_star():
    pos = _t1_genomic(5)
    per_alt = call_record(pos, "A", ["G", "*", "T"], [T1], GENOME)
    assert [len(entries) for entries in per_alt] == [1, 0, 1]
    assert per_alt[0][0].allele == "G" and per_alt[2][0].allele == "T"
    assert set(per_alt[2][0].terms) == {"missense_variant"}  # AAA > ATA, K > I


# The two table-2 rules where Allelix keeps its own reading and VEP differs
# (docs/formats.md): any table-2 start codon keeps the start, and an
# incomplete stop is completed with As before it is read.
MT_CASES = [
    ("att_to_atc_keeps_the_start", 713, "C", {"start_retained_variant"}),
    ("att_to_ata_keeps_the_start", 713, "A", {"start_retained_variant"}),
    ("att_to_gtt_loses_it", 711, "G", {"start_lost"}),
    ("att_to_act_loses_it", 712, "C", {"start_lost"}),
    ("aga_is_a_stop", 715, "G", {"stop_gained"}),
    ("aaa_to_gaa", 714, "G", {"missense_variant"}),
    (
        # T>C completes with As to CAA: no stop once polyadenylated
        "the_partial_stop_is_read_after_polyadenylation",
        717,
        "C",
        {"incomplete_terminal_codon_variant", "stop_lost"},
    ),
]


@pytest.mark.parametrize(
    "pos,alt,expected", [case[1:] for case in MT_CASES], ids=[case[0] for case in MT_CASES]
)
def test_the_mitochondrial_code_rules(pos, alt, expected):
    assert T5.cds(GENOME) == T5_CDS
    assert set(_one(pos, _ref(pos), alt, T5).terms) == expected


def test_a_kept_start_shows_met_on_both_sides():
    e = _one(713, "T", "C", T5)
    assert (e.amino_acids, e.codons) == ("M", "atT/atC")
    # The mitochondrial initiator stays Met; VEP reads the changed codon as start lost.
    assert e.hgvsp == ""


def test_the_partial_stop_reads_as_vep_reads_it_with_no_hgvsp():
    # VEP reads the genome's partial codon (its peptide X); polyadenylation's
    # completed protein is not named.
    e = _one(717, "T", "C", T5)
    assert (e.amino_acids, e.codons) == ("X", "T/C")
    assert e.hgvsp == ""


def test_an_alt_equal_to_ref_gets_no_entry():
    pos = _t1_genomic(5)
    assert call(pos, "A", "A", [T1], GENOME) == []
    assert [len(e) for e in call_record(pos, "A", ["a", "G"], [T1], GENOME)] == [0, 1]
