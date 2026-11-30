"""The translation's own edits, read from MANE's protein, and the caller's reference peptide.

Ensembl's translations carry edits that MANE's GTF does not: an initial Met
where codon 1 is not ATG (MYC's CTG, EIF4G2's GTG), and selenocysteine
where a TGA is read as Sec (the GTF has no ``Selenocysteine`` rows). Both
are read from MANE's protein FASTA at build time. A CDS that runs to the
transcript's end with no stop (TMEM247) is kept, flagged ``cds_end_NF``.

VEP applies the edits to the reference peptide only, and still decides a
start codon by the literal ATG: a non-ATG start's change to another codon
is start_lost, and its change to ATG is start_retained_variant.
"""

import pytest

from allelix.consequence.caller import call
from allelix.consequence.mane_source import check_transcript, translation_edits
from allelix.consequence.model import Exon, Transcript

# chr1 of Cs, with a one-exon transcript at 101-130: a 10-base 5' UTR, the CDS
# at 111-122, an 8-base 3' UTR.
CTG_CDS = "CTGAAATGGTAA"  # L(M) K W *
SEC_CDS = "ATGTGAAAATAA"  # M U K *
OPEN_CDS = "ATGAAAGG"  # M K, then two bases and no stop


def _genome(cds):
    seq = ["C"] * 200
    for i, base in enumerate(cds):
        seq[110 + i] = base
    return "".join(seq)


class _Ref:
    def __init__(self, cds):
        self.seq = _genome(cds)

    def sequence(self, chrom, start, end):
        assert chrom == "1"
        return "".join(
            self.seq[p - 1] if 1 <= p <= len(self.seq) else "N" for p in range(start, end + 1)
        )


def _transcript(cds, flags=frozenset(), exon_end=130):
    return Transcript(
        "ENST00000000006.1",
        "ENSG00000000006.1",
        "GENE6",
        "1",
        1,
        (Exon(1, 101, exon_end),),
        cds_start=111,
        cds_end=110 + len(cds),
        protein="ENSP00000000006.1",
        flags=frozenset(flags),
    )


def _spliced(ref, t):
    return {t.transcript: t.spliced(ref)}


# The build: MANE's protein gives the edits ---------------------------------


def test_a_non_atg_start_read_as_met_by_the_protein_is_flagged_initial_met():
    ref, t = _Ref(CTG_CDS), _transcript(CTG_CDS)
    protein = {t.protein: "MKW"}
    assert check_transcript(t, ref, _spliced(ref, t), protein) == "protein_differs"
    edited = translation_edits(t, ref, protein)
    assert "initial_met" in edited.flags
    assert check_transcript(edited, ref, _spliced(ref, t), protein) is None


def test_a_non_atg_start_the_protein_reads_as_itself_is_not_edited():
    ref, t = _Ref(CTG_CDS), _transcript(CTG_CDS)
    edited = translation_edits(t, ref, {t.protein: "LKW"})
    assert "initial_met" not in edited.flags
    assert check_transcript(edited, ref, _spliced(ref, t), {t.protein: "LKW"}) is None


def test_selenocysteine_is_read_from_the_protein_where_the_codon_is_tga():
    ref, t = _Ref(SEC_CDS), _transcript(SEC_CDS)
    protein = {t.protein: "MUK"}
    assert check_transcript(t, ref, _spliced(ref, t), protein) == "stop_misplaced"
    edited = translation_edits(t, ref, protein)
    assert edited.selenocysteine == {2} and "selenocysteine" in edited.flags
    assert check_transcript(edited, ref, _spliced(ref, t), protein) is None


def test_a_u_in_the_protein_at_a_codon_other_than_tga_is_not_an_edit():
    ref, t = _Ref(SEC_CDS), _transcript(SEC_CDS)
    edited = translation_edits(t, ref, {t.protein: "MUU"})
    assert edited.selenocysteine == {2}, "codon 3 is AAA"
    assert check_transcript(edited, ref, _spliced(ref, t), {t.protein: "MUU"}) == (
        "protein_differs"
    )


def test_a_cds_with_no_stop_at_the_transcript_end_is_kept_flagged_cds_end_nf():
    ref = _Ref(OPEN_CDS)
    t = _transcript(OPEN_CDS, exon_end=118)  # the CDS ends with the transcript
    protein = {t.protein: "MK"}
    assert check_transcript(t, ref, _spliced(ref, t), protein) == "cds_not_whole_codons"
    edited = translation_edits(t, ref, protein)
    assert "cds_end_NF" in edited.flags
    assert check_transcript(edited, ref, _spliced(ref, t), protein) is None


def test_an_open_cds_before_a_3_utr_is_not_cds_end_nf():
    ref = _Ref(OPEN_CDS)
    t = _transcript(OPEN_CDS)  # eight bases of transcript after the CDS
    edited = translation_edits(t, ref, {t.protein: "MK"})
    assert "cds_end_NF" not in edited.flags
    assert check_transcript(edited, ref, _spliced(ref, t), {t.protein: "MK"}) == (
        "cds_not_whole_codons"
    )


def test_an_unedited_transcript_is_returned_as_it_was():
    ref, t = _Ref(SEC_CDS.replace("TGA", "TGG")), _transcript(SEC_CDS)
    assert translation_edits(t, ref, {t.protein: "MWK"}) == t
    assert translation_edits(t, ref, {}) == t, "no protein: nothing to read"


# The caller: VEP's reference peptide ---------------------------------------

CTG = _transcript(CTG_CDS, flags={"initial_met"})
CTG_REF = _Ref(CTG_CDS)


def _one(pos, alt):
    (entry,) = call(pos, CTG_REF.sequence("1", pos, pos), alt, [CTG], CTG_REF)
    return entry


@pytest.mark.parametrize(
    "pos,alt,terms,amino_acids,hgvsp",
    [
        (113, "A", {"start_lost"}, "M/L", "ENSP00000000006.1:p.Met1?"),
        (111, "A", {"start_retained_variant"}, "M", "ENSP00000000006.1:p.Met1%3D"),
        (111, "G", {"start_lost"}, "M/V", "ENSP00000000006.1:p.Met1?"),
        (115, "G", {"missense_variant"}, "K/R", "ENSP00000000006.1:p.Lys2Arg"),
    ],
    ids=["ctg_to_cta", "ctg_to_atg", "ctg_to_gtg", "codon_2"],
)
def test_a_non_atg_start_reads_met_on_the_reference_side_only(pos, alt, terms, amino_acids, hgvsp):
    e = _one(pos, alt)
    assert set(e.terms) == terms
    assert e.amino_acids == amino_acids
    assert e.hgvsp == hgvsp


def test_without_the_edit_a_ctg_codon_1_reads_as_leucine():
    t = _transcript(CTG_CDS)
    (e,) = call(113, "G", "A", [t], CTG_REF)
    assert e.amino_acids == "L", "both sides Leu: the edit is what makes the reference Met"
