"""The docs state the end-padding, stop-span, stop-reaching, Sec and rebuilt-stop names as the
caller gives them."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

FORMATS = [
    "The inserted bases are before the ATG, which stays intact, so the protein is unchanged; "
    "the entry's term is VEP's `5_prime_UTR_variant`, which is why its HGVSp is empty. Where "
    "the CDS starts an exon, the insertion's other flank is intronic and VEP 116 adds "
    "`splice_region_variant` (LOW): `c.1dup` for SGCG `G>GA`, where VEP writes "
    "`p.Met1AsnfsTer?`. It is the mirror of an insertion after the stop's last base where the"
    " stop ends an exon.",
    "An in-frame deletion or delins that loses the start over more than one residue, which "
    "VEP 116 writes in a range form too (`p.MetAlaSer1_?3` for TLNRD1 `c.3_8del`), has no "
    "HGVSp either.",
    "Neither is an HGVS position; the terms are VEP's. The rule reads the positions the name "
    "writes: a deletion's or a duplication's two ends, an insertion's two flanks. A "
    "duplication whose end is such a base gets no HGVSc (LPL `A>AGA`, where VEP 116 writes "
    "`c.*-1_1428dup`); a deletion from the CDS across that intron into the 3' UTR exon, or "
    "into the intron's far half, keeps VEP's name (`c.876_*3del` and `c.876_*1-3del` for "
    "DECR2), and so does a duplication of the stop's last bases inserted after it, whose two "
    "ends are CDS bases (`c.877_879dup` for DECR2 `G>GTAG`). Such an insertion after the "
    "stop's last base, where the stop ends an exon, leaves the protein unchanged: its terms "
    "are VEP's `3_prime_UTR_variant` and `splice_region_variant`, impact LOW; so does one "
    "before the CDS's first base where the CDS starts an exon (`5_prime_UTR_variant` and "
    "`splice_region_variant`, below).",
    "A trimmed change that is an inversion is written `inv`, as its minimal record is "
    "(`c.-299_-298inv` for MYOCD `CAAT>CTTT`, where VEP writes `c.-299_-298delinsCTT`). Away "
    "from an end, a padded inversion keeps VEP's `delins` (`c.19_21delinsCTC` for HBB "
    "`CCTCA>CGAGA`; its minimal `CTC>GAG` is `c.19_21inv`).",
    "Departure from VEP 116: such a change that leaves the protein unchanged gets the terms "
    "`synonymous_variant` and `stop_retained_variant`, impact LOW, and no HGVSp where VEP's "
    "name deletes a residue.",
    "A stop rebuilt in place gets these terms and `p.TerN=`, whether VEP 116 calls the change"
    " a frameshift or not: `p.Ter219=` for GSTM2 `c.653_656dup`, where VEP writes "
    "`frameshift_variant` (HIGH), and `p.Ter65=` for TMA7 `c.194_195insGTCA`, TAA to TAGTCAA,"
    " where VEP writes `inframe_insertion` (MODERATE) and `p.Ter65delinsTer`. The rule holds "
    "in a merged record too, where VEP's allele covers the stop and the ALT, trimmed, is an "
    "insertion past a transcript end without a 3' UTR (`T>CGGGT` beside `T>C`, codons "
    "`tgA/tgACCCG`): that ALT has no HGVSc or HGVSp.",
    "The name says a residue is deleted that is not, as DHDDS's does; the terms are VEP's "
    "(`stop_lost`, `inframe_deletion`). The rule holds only for a range that reaches the "
    "stop: an in-frame deletion ending before it keeps VEP's name, true though not shifted "
    "onto the last residue (`p.Asp391_Ser392del` for TP53 `TGAGTCA>T`).",
    "and on a selenoprotein transcript it writes the new stop of an extension, or of a "
    "frameshift whose first changed residue is after the first Sec, as `Ter?`; a frameshift "
    "whose first changed residue is the first Sec or before it gets its counted stop, the "
    "first stop of the new frame with every TGA there read as a stop (`p.Phe12SerfsTer56` for"
    " MSRB1 `c.35del`, `p.Sec96GlufsTer36` for SELENOF `c.285del`, `p.Val67TrpfsTer7` for "
    "GPX3 `c.199_205del`, whose new frame has a TGA at the codon number of Sec73).",
    "a Sec codon outside those codons moves with the protein and stays Sec "
    "(`p.Cys427_Sec428insGly`), except after a frameshift, where every TGA of the new frame "
    "is a stop.",
    "A substitution or delins whose changed bases lie inside the transcript, though its "
    "unchanged padding crosses an end, is named by its trimmed change, the name VEP 116 gives"
    " the minimal record: `c.*1557A>C` for CFTR `AC>CC`, where VEP writes `c.*1557delinsCC`; "
    "`c.1A>T` for OR4F29 `TT>AT` on a transcript with no 5' UTR, beside VEP's terms for the "
    "padded allele (`5_prime_UTR_variant` and `coding_sequence_variant`, MODIFIER). A trimmed"
    " change that is an inversion is written `inv`, as its minimal record is "
    "(`c.-299_-298inv` for MYOCD `CAAT>CTTT`, where VEP writes `c.-299_-298delinsCTT`). Away "
    "from an end, a padded inversion keeps VEP's `delins` (`c.19_21delinsCTC` for HBB "
    "`CCTCA>CGAGA`; its minimal `CTC>GAG` is `c.19_21inv`). One whose changed bases lie "
    "outside the transcript gets no HGVSc or HGVSp (VEP writes `c.-26-1_-26insC` for FNDC7 "
    "`TGC>CGC`). Any other record whose changed bases lie inside the transcript is named as "
    "usual;",
    "An insertion inside a stop codon split across an intron changes the stop, and the "
    "protein runs on: its terms are VEP 116's `stop_lost` and `splice_region_variant` (HIGH),"
    " with no `frameshift_variant` (ADAM7 `c.2264+1dup`). Departure from VEP 116: it has no "
    "HGVSp where VEP's name ends the protein at its old stop (NUDT10 `c.494_494+1insC`, where"
    " VEP writes `p.Ter165delinsTyrTer` and the protein runs on to a stop at 194).",
]
FORMATS_GONE = [
    "The rule covers every base the name spans",
    "or of a frameshift from the first Sec on, as `Ter?`",
    "as F3's does",
    "writes an extension's or a frameshift's new stop as `Ter?`",
    "a deletion's or a duplication's two ends. A duplication",
    "gets its counted stop (`p.Phe12SerfsTer56`",
    "A frameshift-length change that rebuilds the stop in place is named as the stop kept, as"
    " VEP 116 writes it (`p.Ter219=` for GSTM2 `c.653_656dup`), with VEP's frameshift terms "
    "(HIGH) though the protein is unchanged. This is a known limitation.",
]
CHANGELOG = [
    "A substitution or delins whose changed bases lie inside the transcript, though its "
    "unchanged padding crosses an end, is named by its trimmed change, as VEP 116 names the "
    "minimal record (`c.*1557A>C` for CFTR `AC>CC`, where VEP writes `c.*1557delinsCC`), an "
    "inversion as `inv` (MYOCD `c.-299_-298inv`); one whose changed bases lie outside the "
    "transcript gets no HGVSc or HGVSp.",
    "So does a deletion or duplication whose written end, or an insertion whose flank, is "
    "such a base (LPL `A>AGA`, where VEP 116 writes `c.*-1_1428dup`); a deletion or "
    "duplication whose two ends are HGVS positions keeps VEP's name (DECR2 `c.876_*1-3del`, "
    "`c.877_879dup`). An insertion after the stop's last base, where the stop ends an exon, "
    "is `3_prime_UTR_variant` and `splice_region_variant` (LOW), as VEP 116 gives it: the "
    "protein is unchanged. An insertion before the CDS's first base, where the CDS starts an "
    "exon, is `5_prime_UTR_variant` and `splice_region_variant` (LOW), with no HGVSp (SGCG "
    "`c.1dup`, where VEP 116 writes `p.Met1AsnfsTer?`).",
    "where VEP writes `c.*1557delinsCC`), an inversion as `inv` (MYOCD `c.-299_-298inv`);",
    "So is a stop rebuilt in place, named `p.TerN=`, whether VEP 116 calls the change a "
    "frameshift (GSTM2 `c.653_656dup`, `p.Ter219=`) or `inframe_insertion` with "
    "`p.TerNdelinsTer` (TMA7 `c.194_195insGTCA`, `p.Ter65=`), and a merged record's ALT that,"
    " trimmed, is inserted past the end of a transcript without a 3' UTR.",
    "An in-frame deletion ending before the stop keeps VEP's name.",
    "A frameshift's new stop is written `Ter?` where its first changed residue is after the "
    "first Sec, as VEP writes it; one from the first Sec or before it keeps its counted stop,"
    " the new frame's first stop with every TGA read as a stop (`p.Phe12SerfsTer56` for MSRB1"
    " `c.35del`, `p.Sec96GlufsTer36` for SELENOF `c.285del`, `p.Val67TrpfsTer7` for GPX3 "
    "`c.199_205del`).",
    "An insertion inside a stop codon split across an intron keeps VEP 116's `stop_lost` and "
    "`splice_region_variant` (HIGH), and has no HGVSp where VEP's name ends a protein that "
    "runs on (NUDT10 `c.494_494+1insC`, where VEP writes `p.Ter165delinsTyrTer`).",
]


CHANGELOG_GONE = [
    "A frameshift-length change that rebuilds the stop in place is named as the stop kept "
    "(`p.Ter219=` for GSTM2 `c.653_656dup`), as VEP 116 writes it, with VEP's frameshift "
    "terms and HIGH impact, though the protein is unchanged.",
    "A stop rebuilt by a change VEP does not call a frameshift has the unchanged-stop terms "
    "instead (above).",
]


def _flat(path):
    return " ".join((ROOT / path).read_text().split())


def test_formats_md_states_the_names():
    text = _flat("docs/formats.md")
    for sentence in FORMATS:
        assert sentence in text, sentence
    for gone in FORMATS_GONE:
        assert gone not in text, gone


def test_the_changelog_states_the_names():
    text = _flat("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    for sentence in CHANGELOG:
        assert sentence in text, sentence
    for gone in CHANGELOG_GONE:
        assert gone not in text, gone
