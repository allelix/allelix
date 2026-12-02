# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""An ALT's consequence on each transcript near it, as VEP gives it (2.8).

``call`` takes one record's REF and one ALT, and the transcripts within
``DISTANCE`` of it, and gives one ``Entry`` per transcript: the terms (from
the closed list), the positions, codons, amino acids and HGVS. It describes
the ALT, not the person's genotype, as VEP's CSQ does.

Alleles are read the way VEP reads a VCF line (``vep_alleles``): an indel
record's shared first base is dropped, and an empty allele is ``-`` (the
entry's ``allele``). A one-ALT record whose REF and ALT differ in length is
then minimised, as VEP 116 minimises it (``vep_minimised``). The terms
follow VEP 116's rules on those alleles
(``location`` and ``coding``). HGVSc is written from the fully trimmed
change, 3'-shifted in the transcript's orientation, as VEP's default
(``hgvs``).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

from allelix.consequence.coding import Codons
from allelix.consequence.hgvs import (
    PROTEIN_ALTERING,
    WindowEdgeError,
    boundary_insertion_hgvsp,
    crosses_end,
    hgvsc,
    hgvsp,
    is_inversion,
    no_shifted_hgvs,
    shift_3prime,
    unchanged_protein_over_stop,
)
from allelix.consequence.location import DISTANCE, Location, locate
from allelix.consequence.model import Change, Reference, Transcript
from allelix.consequence.terms import join

__all__ = [
    "DISTANCE",
    "EMITTED",
    "Change",
    "Entry",
    "call",
    "call_record",
    "trim",
    "vep_alleles",
]

_BASES = frozenset("ACGTN")

# Every term this caller can give, by the code that gives it. The closed-list
# test compares this with ``terms.TERMS`` and the table in docs/formats.md,
# and ``Entry`` refuses any other term (``terms.join``).
LOCATION_TERMS = frozenset(
    {
        "splice_acceptor_variant",
        "splice_donor_variant",
        "splice_donor_5th_base_variant",
        "splice_region_variant",
        "splice_donor_region_variant",
        "splice_polypyrimidine_tract_variant",
        "5_prime_UTR_variant",
        "3_prime_UTR_variant",
        "non_coding_transcript_exon_variant",
        "intron_variant",
        "non_coding_transcript_variant",
        "upstream_gene_variant",
        "downstream_gene_variant",
    }
)
CODING_TERMS = frozenset(
    {
        "stop_gained",
        "frameshift_variant",
        "stop_lost",
        "start_lost",
        "inframe_insertion",
        "inframe_deletion",
        "missense_variant",
        "protein_altering_variant",
        "incomplete_terminal_codon_variant",
        "start_retained_variant",
        "stop_retained_variant",
        "synonymous_variant",
        "coding_sequence_variant",
    }
)
EMITTED = LOCATION_TERMS | CODING_TERMS


@dataclass(frozen=True)
class Entry:
    """One CSQ entry: an ALT on one transcript."""

    allele: str
    transcript: Transcript
    terms: frozenset[str]
    distance: int | None = None
    exon: str = ""
    intron: str = ""
    cdna_position: str = ""
    cds_position: str = ""
    protein_position: str = ""
    amino_acids: str = ""
    codons: str = ""
    hgvsc: str = ""
    hgvsp: str = ""
    # VEP's FLAGS values this entry carries beyond its transcript's own:
    # ``hgvs_window`` where the windows cannot support an HGVS (none written).
    flags: frozenset[str] = frozenset()

    def __post_init__(self) -> None:
        """Refuse an entry whose terms are not all in the closed list."""
        join(self.terms)  # refuses a term outside the closed list, or none

    @property
    def consequence(self) -> str:
        """The terms joined with ``&``, in VEP's rank order."""
        return join(self.terms)[0]

    @property
    def impact(self) -> str:
        """The highest impact among the terms."""
        return join(self.terms)[1]


def vep_alleles(pos: int, ref: str, alts: list[str]) -> tuple[int, str, list[str]]:
    """A record's start and alleles as VEP reads a VCF line (``Parser::VCF``).

    Only when some ALT changes the length (an indel) is the first base
    dropped, and then only if REF and every ALT (``*`` aside) share it; the
    start moves one base on. Nothing is trimmed from the end. An empty
    allele is "" here; VEP shows it as ``-``.
    """
    ref = ref.upper()
    alts = [a.upper() for a in alts]
    if not any(len(a) != len(ref) for a in alts):
        return pos, ref, alts
    firsts = {x[:1] for x in [ref, *alts] if x != "*"}
    if len(firsts) != 1:
        return pos, ref, alts
    return pos + 1, ref[1:], [a if a == "*" else a[1:] for a in alts]


def vep_minimised(pos: int, ref: str, alt: str, start: int, vref: str, valt: str) -> Change:
    """VEP's allele for a one-ALT record (``Parser::post_process_vfs``).

    VEP 116 minimises a "non-minimised indel", a VCF REF and ALT of different
    lengths, with or without ``--minimal``: ``trim_sequences`` drops the
    shared leading bases, then the shared trailing ones, from the alleles
    ``Parser::VCF`` gave (``ACA>CA`` is ``A/-``; ``GAA>ACCCTA`` is
    ``GA/ACCCT``). Its output names the minimised allele. A record with
    several ALTs is not minimised there.
    """
    if len(ref) == len(alt):
        return Change(start, vref, valt)
    while vref and valt and vref[0] == valt[0]:
        vref, valt, start = vref[1:], valt[1:], start + 1
    while vref and valt and vref[-1] == valt[-1]:
        vref, valt = vref[:-1], valt[:-1]
    return Change(start, vref, valt)


def trim(pos: int, ref: str, alt: str) -> Change:
    """The change with every shared leading and trailing base removed (for HGVS)."""
    ref, alt = ref.upper(), alt.upper()
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return Change(pos, ref, alt)


def call(
    pos: int,
    ref: str,
    alt: str,
    transcripts: list[Transcript],
    reference: Reference,
) -> list[Entry]:
    """Each transcript's entry for a one-ALT record, in the order given."""
    return call_record(pos, ref, [alt], transcripts, reference)[0]


def call_record(
    pos: int,
    ref: str,
    alts: list[str],
    transcripts: list[Transcript],
    reference: Reference,
) -> list[list[Entry]]:
    """Each ALT's entries (in ALT order), one per transcript within ``DISTANCE``.

    A ``*`` or symbolic ALT, or one equal to REF, gets none.
    """
    start, vref, valts = vep_alleles(pos, ref, alts)
    out: list[list[Entry]] = []
    for raw, valt in zip(alts, valts, strict=True):
        if (
            raw == "*"
            or raw.startswith("<")
            or not set(raw.upper()) <= _BASES
            or raw.upper() == ref.upper()
        ):
            out.append([])
            continue
        # The ALT written alone, as VEP reads it: its HGVS is that form's.
        one_start, one_ref, (one_alt,) = vep_alleles(pos, ref, [raw])
        alone = vep_minimised(pos, ref, raw, one_start, one_ref, one_alt)
        change = alone if len(alts) == 1 else Change(start, vref, valt)
        named = trim(pos, ref, raw)
        entries = []
        for transcript in transcripts:
            entry = _entry(change, named, change.alt or "-", transcript, reference, alone)
            if entry is not None:
                entries.append(entry)
        out.append(entries)
    return out


def _entry(
    change: Change,
    named: Change,
    allele: str,
    t: Transcript,
    reference: Reference,
    alone: Change | None = None,
) -> Entry | None:
    """``change`` (VEP's alleles) on ``t``; ``named`` (fully trimmed) gives the HGVSc.

    ``alone`` is VEP's allele for the ALT written alone (``change`` by default):
    a merged record's ALT has the HGVS of its single-ALT form, so VEP's HGVS
    rules on its own variant (the genomic shift, its ends) are read from it.
    """
    alone = alone or change
    if alone != change:
        # A merged ALT's HGVS is its single-ALT entry's, by construction; the
        # other fields describe the merged record's alleles.
        merged = _entry(change, named, allele, t, reference)
        single = _entry(alone, named, alone.alt or "-", t, reference)
        if merged is None:
            return None
        if single is None:
            return replace(merged, hgvsc="", hgvsp="", flags=frozenset())
        return replace(merged, hgvsc=single.hgvsc, hgvsp=single.hgvsp, flags=single.flags)
    # On the mitochondrial code, unchanged bases around a same-length change are
    # padding for its terms: whether it alters a polyadenylation-completed stop,
    # and whether codon 1 is left as it was, are read from its trimmed form. On
    # a selenoprotein transcript, the same trimming applies when the padded span
    # reaches a selenocysteine codon so unchanged padding bases never turn an
    # intact Sec codon into a spurious stop_gained. Its positions and codons
    # keep VEP's allele, as on every other transcript.
    same_len_padded = (
        change != named and len(change.ref) == len(change.alt) and len(named.ref) == len(named.alt)
    )
    loc = locate(change, t)
    if loc is None:
        return None
    if not loc.within:
        return Entry(allele, t, frozenset(loc.terms), distance=loc.distance)
    terms = set(loc.terms)
    codons = Codons(change, t, reference) if loc.coding else None
    if codons is not None:
        sec_padded = same_len_padded and _spans_sec(codons)
        trimmed = (
            Codons(named, t, reference)
            if (same_len_padded and t.codon_table != 1) or sec_padded
            else None
        )
        if trimmed is not None and trimmed.cds_start is not None and trimmed.cds_end is not None:
            terms |= trimmed.terms()
        elif not sec_padded:
            terms |= codons.terms()
    if not terms:
        # VEP's fallback here is intergenic_variant, which is not in the
        # closed list: such a change gets no entry.
        return None
    try:
        # A deletion crossing a transcript end is clipped from VEP's own allele
        # (its trimmed form may sit one repeat unit further 5').
        # A pure indel is named from VEP's own allele, which VEP shifts: the
        # trimmed form may start on a padding base outside the transcript
        # (AGTA>A at a transcript's first base). A substitution or delins is
        # named from the trimmed form, so its unchanged bases are not named.
        indel = bool(alone.ref) != bool(alone.alt)
        # (a pure indel by VEP's own allele: its trimmed form may sit a repeat unit 5', on a
        # padding base; a substitution or delins by its trimmed form, its changed bases)
        if crosses_end(alone, t) if indel else crosses_end(named, t):
            # A deletion or delins crossing the transcript's 5' or 3' end: VEP 116
            # names its part inside (HEXA c.-42_253+5128delinsG), a truncated name
            # that does not describe the change. No HGVSc and no HGVSp; the terms
            # are VEP's.
            return _named_entry(allele, t, terms, loc, codons, change, "", "", frozenset())
        flags: frozenset[str] = frozenset()
        if not indel and (named.end < t.tx_start or named.start > t.tx_end):
            # Only unchanged padding bases overlap the transcript; the change is
            # outside it, so no name of it holds (VEP 116 writes an insertion
            # inside, c.-26-1_-26insC). No HGVSc and no HGVSp; the terms are VEP's,
            # but for the unchanged-stop rule below.
            named_c, named_p = "", ""
        else:
            named_c = hgvsc(
                # a substitution or delins by its trimmed change, even where its padding
                # crosses an end: one change, one name (VEP 116 names the padded
                # record's part inside, CFTR c.*1557delinsCC for c.*1557A>C), and an
                # inversion there by the trimmed change too (c.-299_-298inv). Away from
                # an end VEP 116 reads inv from its own allele (HBB CCTCA>CGAGA is
                # c.19_21delinsCTC, its minimal CTC>GAG c.19_21inv).
                alone if indel else named,
                t,
                reference,
                inverted=is_inversion(named if not indel and crosses_end(alone, t) else alone),
                vep=alone,
            )
            named_p = _hgvsp(alone, named, codons, terms, reference)
    except WindowEdgeError:
        named_c, named_p, flags = "", "", frozenset({"hgvs_window"})
    altering = PROTEIN_ALTERING | {"frameshift_variant"}
    if codons is not None and terms & altering and unchanged_protein_over_stop(codons, terms):
        # The one departure from VEP 116's terms: VEP calls the change protein-altering,
        # a frameshift included (a stop rebuilt in place), but the protein is unchanged;
        # a non-coding term VEP gives stays. Where VEP's terms are already true
        # (stop_retained_variant alone), they stay.
        terms = (terms - altering) | {"synonymous_variant", "stop_retained_variant"}
    return _named_entry(allele, t, terms, loc, codons, change, named_c, named_p, flags)


def _named_entry(
    allele: str,
    t: Transcript,
    terms: set[str],
    loc: Location,
    codons: Codons | None,
    change: Change,
    named_c: str,
    named_p: str,
    flags: frozenset[str],
) -> Entry:
    return Entry(
        allele,
        t,
        frozenset(terms),
        exon=_numbered(loc.exon_numbers, len(t.exons)),
        intron=_numbered(loc.intron_numbers, len(t.exons) - 1),
        cdna_position=_coords(codons.cdna_start, codons.cdna_end) if codons else _cdna(change, t),
        cds_position=_coords(codons.cds_start, codons.cds_end) if codons else "",
        protein_position=(
            _coords(codons.translation_start, codons.translation_end) if codons else ""
        ),
        amino_acids=codons.amino_acids() if codons else "",
        codons=codons.codons() if codons else "",
        hgvsc=named_c,
        hgvsp=named_p,
        flags=flags,
    )


def _hgvsp(
    change: Change, named: Change, codons: Codons | None, terms: set[str], reference: Reference
) -> str:
    """HGVSp from the fully trimmed change, so unchanged bases of an MNV are not named.

    VEP 116 derives an indel's HGVSp from its 3'-shifted allele, so it is
    computed from that allele here, and the entry's terms stay those of the
    unshifted one:

    - an insertion whose shifted flanks include a UTR base, or are both
      intronic, has none (``c.*4dup``, ``c.11+7_11+16dup``); one at a coding
      exon's edge, one flank coding and one intronic, has one
      (``c.1585-1_1585insC``, ``p.Asp529ArgfsTer39``);
    - a deletion whose shifted bases are not all coding has none
      (``c.905_*1del``); one whose trimmed form sits in the intron but whose
      shifted form is coding has one.
    """
    if codons is None:
        return ""
    if codons.table != 1 and "start_lost" in terms and not codons.vep_start_lost():
        # The start is lost by the mitochondrial reading only (codon 1 left no
        # start of table 2, which VEP 116 does not check without a 5' UTR): VEP
        # names the change otherwise (p.Met1del), so no name is both readings'.
        # VEP reads its terms from this, its own unshifted allele.
        return ""
    if codons.boundary_insertion():
        return boundary_insertion_hgvsp(codons, terms)
    if codons.last_codon_indel():
        # An indel within the last whole codon before a partial stop: its terms
        # are the poly-A view's, but its name is VEP's, built from VEP's own
        # reading, and kept only where that is a frameshift's name (an
        # in-frame-style name for a frameshift would be false; an in-frame indel
        # gets none, by the last-whole-codon rule).
        own = codons.vep_terms()
        if "frameshift_variant" not in own:
            return ""
        name = _shifted_hgvsp(change, named, codons, own, reference)
        return name if "fs" in name else ""
    return _shifted_hgvsp(change, named, codons, terms, reference)


def _shifted_hgvsp(
    change: Change, named: Change, codons: Codons, terms: set[str], reference: Reference
) -> str:
    """The HGVSp of ``_hgvsp``'s ordinary path: VEP's 3'-shifted allele for an indel."""
    t = codons.t
    if no_shifted_hgvs(change, t, reference):
        return ""
    ends = {_base_kind(t, change.start), _base_kind(t, change.end)}
    if change.ref and change.alt and "intron" in ends:
        # VEP names the protein from its own variant and maps its CDS positions
        # from the variant's ends: an end outside every exon leaves it no
        # translation position (TC>GC over an exon's edge). A variant over a
        # whole intron, coding at both ends, keeps one.
        return ""
    if named.insertion or not named.alt:
        shifted = shift_3prime(named, t, reference)
        if named.insertion:
            kinds = {_base_kind(t, g) for g in (shifted.start - 1, shifted.start)}
            if "utr" in kinds or kinds == {"intron"}:
                return ""
        elif any(t.cds_position(g) is None for g in range(shifted.start, shifted.end + 1)):
            return ""
        own = Codons(change, t, reference) if named.insertion and t.codon_table != 1 else None
        if shifted != named:
            moved = Codons(shifted, t, reference)
            if moved.cds_start is not None and moved.cds_end is not None:
                return hgvsp(moved, terms, own=own)
        if named != change:
            return hgvsp(Codons(named, t, reference), terms, own=own)
    if named != change:
        own = codons if t.codon_table != 1 else None
        name = hgvsp(Codons(named, t, reference), terms, own=own)
        if (
            name.endswith("%3D")
            and len(change.ref) == len(change.alt) > 1
            and not _spans_sec(codons)
        ):
            # VEP 116 names an unchanged peptide over its own allele's codons,
            # unchanged bases included (p.AlaSer2=); skip when padding spans a
            # Sec codon so an untouched Sec is not re-read as Ter.
            return hgvsp(codons, terms)
        return name
    return hgvsp(codons, terms)


def _spans_sec(codons: Codons) -> bool:
    """Whether the codons ``codons`` spans hold one of its transcript's Sec codons."""
    s, e = codons.cds_start, codons.cds_end
    if not codons.t.selenocysteine or s is None or e is None:
        return False
    first, last = (s - 1) // 3, (max(e, s) - 1) // 3
    return any(first <= p - 1 <= last for p in codons.t.selenocysteine)


def _base_kind(t: Transcript, g: int) -> str:
    """``cds``, ``utr`` (another exonic base) or ``intron`` (in no exon) for a genomic base."""
    if t.cds_position(g) is not None:
        return "cds"
    if any(e.start <= g <= e.end for e in t.exons):
        return "utr"
    return "intron"


def _numbered(numbers: list[int], total: int) -> str:
    if not numbers:
        return ""
    if numbers[0] == numbers[-1]:
        return f"{numbers[0]}/{total}"
    return f"{numbers[0]}-{numbers[-1]}/{total}"


def _coords(start: int | None, end: int | None) -> str:
    """VEP's ``format_coords``: ``n``, ``a-b`` (ordered), ``a-?`` or ``?-b``; ``-`` for neither."""
    if start is not None:
        if end is None:
            return f"{start}-?"
        if start == end:
            return f"{start}"
        return f"{min(start, end)}-{max(start, end)}"
    if end is not None:
        return f"?-{end}"
    return "-"


def _cdna(change: Change, t: Transcript) -> str:
    """The cDNA position of a change off the CDS (UTR or non-coding exon), or "" off the exons."""
    if not any(t.cdna(g) is not None for g in range(change.low, change.high + 1)):
        return ""
    if change.insertion:
        # VEP's flank rule, as on the CDS: an insertion at an exon's edge
        # takes the next transcript position for its intronic flank.
        start, end = Codons._ends(change, t, t.cdna)
        if start is None or end is None:
            return "-"
        return _coords(start, end)
    five, three = (change.low, change.high) if t.strand > 0 else (change.high, change.low)
    return _coords(t.cdna(five), t.cdna(three))
