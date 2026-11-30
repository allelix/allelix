# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Where a change falls on a transcript: VEP's location and splice terms.

These follow Ensembl VEP 116 (``Bio::EnsEMBL::Variation::Utils::VariationEffect``
and ``BaseTranscriptVariationAllele::_intron_effects``) rule by rule, so the
comparison with VEP checks our code rather than a paraphrase of it:

- the splice terms are set per intron from fixed offsets, and
  ``splice_region_variant`` is dropped where a donor, acceptor, donor-region
  or fifth-base term applies;
- ``intron_variant`` needs intron bases +3 to -3; the four splice-site bases
  alone are not intronic;
- the UTR terms need the change to touch the cDNA and lie (in part) outside
  the CDS's genomic span;
- ``non_coding_transcript_variant`` is given only off the exons.

Spans are VEP's: an insertion's ``end`` is ``start - 1`` (``model.Change``).
"""

from __future__ import annotations

from dataclasses import dataclass, field

from allelix.consequence.model import Change, Transcript, overlap

# VEP's default --distance for upstream and downstream entries.
DISTANCE = 5000

# An intron this short (VEP: end - start <= 12) is a frameshift intron, a gap
# in the alignment rather than a real intron; VEP reads it as exon.
_FRAMESHIFT_INTRON = 12


@dataclass
class Location:
    """The pre-checks VEP gates its terms on, and the location terms found."""

    within: bool = False
    exon: bool = False  # touches an exon
    intron: bool = False  # touches an intron or its three flanking exon bases
    coding: bool = False  # touches the CDS (coding transcripts)
    utr: bool = False  # lies outside the CDS's genomic span, in whole or part
    terms: set[str] = field(default_factory=set)
    distance: int | None = None
    exon_numbers: list[int] = field(default_factory=list)
    intron_numbers: list[int] = field(default_factory=list)
    frameshift_intron: bool = False


def locate(change: Change, t: Transcript) -> Location | None:
    """The change's location terms on ``t``, or None beyond ``DISTANCE`` of it."""
    vs, ve = change.start, change.end
    lo, hi = change.low, change.high
    if not overlap(vs, ve, t.tx_start, t.tx_end):
        return _flanking(change, t)
    loc = Location(within=True)
    exons_hit = [e for e in t.exons if overlap(lo, hi, e.start, e.end)]
    loc.exon = bool(exons_hit)
    loc.exon_numbers = sorted(e.number for e in t.exons if overlap(vs, ve, e.start, e.end))
    introns = t.introns()
    loc.intron = any(overlap(lo, hi, s - 3, e + 3) for s, e, _n in introns)
    loc.intron_numbers = sorted(n for s, e, n in introns if overlap(vs, ve, s, e))
    effects = _intron_effects(change, introns)
    loc.frameshift_intron = "within_frameshift_intron" in effects
    if t.coding:
        _coding_preds(change, t, loc)
    terms = loc.terms
    if any(overlap(lo, hi, s - 3, s + 7) or overlap(lo, hi, e - 7, e + 3) for s, e, _n in introns):
        terms |= _splice_terms(effects, t.strand)
    ppt = "ppt" if t.strand > 0 else "ppt_reverse"
    if loc.intron and not loc.exon and ppt in effects:
        terms.add("splice_polypyrimidine_tract_variant")
    if loc.intron and "intronic" in effects:
        terms.add("intron_variant")
    if t.coding and loc.exon and loc.utr and _within_cdna(change, t):
        five = _before_coding(change, t) if t.strand > 0 else _after_coding(change, t)
        three = _after_coding(change, t) if t.strand > 0 else _before_coding(change, t)
        if five:
            terms.add("5_prime_UTR_variant")
        if three:
            terms.add("3_prime_UTR_variant")
    if not t.coding:
        exonic = loc.exon and any(overlap(vs, ve, e.start, e.end) for e in t.exons)
        if exonic:
            terms.add("non_coding_transcript_exon_variant")
        else:
            terms.add("non_coding_transcript_variant")
    return loc


def intron_offsets(t: Transcript, g: int) -> tuple[int, int, int] | None:
    """For an intronic position: the exon before it (transcript order), and its offsets.

    ``d5`` counts bases from the end of that exon (+1 is the first intron
    base), ``d3`` bases to the start of the next exon (-1 is the last).
    """
    for before, after in zip(t.exons, t.exons[1:], strict=False):
        if t.strand > 0 and before.end < g < after.start:
            return before.number, g - before.end, after.start - g
        if t.strand < 0 and after.end < g < before.start:
            return before.number, before.start - g, g - after.end
    return None


def _flanking(change: Change, t: Transcript) -> Location | None:
    """VEP's upstream_gene_variant and downstream_gene_variant, with its DISTANCE."""
    vs, ve = change.start, change.end
    before = t.tx_start - DISTANCE <= ve < t.tx_start
    after = t.tx_end < vs <= t.tx_end + DISTANCE
    if not before and not after:
        return None
    upstream = before if t.strand > 0 else after
    distance = min(abs(p - q) for p in (vs, ve) for q in (t.tx_start, t.tx_end))
    term = "upstream_gene_variant" if upstream else "downstream_gene_variant"
    return Location(terms={term}, distance=distance)


def _intron_effects(change: Change, introns: list[tuple[int, int, int]]) -> set[str]:
    """VEP's ``_intron_effects`` flags, from each intron's fixed offsets.

    The flags are genomic (``*_reverse`` are the minus-strand forms); the
    caller reads them for the transcript's strand. ``splice_region`` is set
    from the last boundary intron VEP looks at, as VEP assigns it per intron
    and region.
    """
    # VEP picks the introns from the whole span, then tests each differing region.
    lo, hi = change.low, change.high
    near = [i for i in introns if overlap(lo, hi, i[0] - 3, i[1] + 3)]
    boundary = [
        i
        for i in introns
        if overlap(lo, hi, i[0] - 3, i[0] + 7) or overlap(lo, hi, i[1] - 7, i[1] + 3)
    ]
    out: set[str] = set()
    splice_region: bool | None = None
    for vs, ve in change.regions():
        splice_region = _region_effects(vs, ve, near, boundary, out, splice_region)
    if splice_region:
        out.add("splice_region")
    return out


def _region_effects(
    vs: int,
    ve: int,
    near: list[tuple[int, int, int]],
    boundary: list[tuple[int, int, int]],
    out: set[str],
    splice_region: bool | None,
) -> bool | None:
    """One differing region's flags, added to ``out``; the running ``splice_region`` value."""
    ins = vs == ve + 1
    lo, hi = min(vs, ve), max(vs, ve)
    for s, e, _n in near:
        if e - s <= _FRAMESHIFT_INTRON and overlap(vs, ve, s, e):
            out.add("within_frameshift_intron")
            continue
        if overlap(vs, ve, s + 2, e - 2) or (ins and (vs == s + 2 or ve == e - 2)):
            out.add("intronic")
        if overlap(lo, hi, e - 16, e - 2):
            out.add("ppt")
        if overlap(lo, hi, s + 2, s + 16):
            out.add("ppt_reverse")
    for s, e, _n in boundary:
        if e - s <= _FRAMESHIFT_INTRON and overlap(vs, ve, s, e):
            out.add("within_frameshift_intron")
            continue
        flags = {
            "start_splice_site": overlap(vs, ve, s, s + 1),
            "end_splice_site": overlap(vs, ve, e - 1, e),
            "fifth_base": overlap(vs, ve, s + 4, s + 4),
            "donor_region": overlap(vs, ve, s + 2, s + 5),
            "ppt": overlap(vs, ve, e - 16, e - 2),
            "fifth_base_reverse": overlap(vs, ve, e - 4, e - 4),
            "donor_region_reverse": overlap(vs, ve, e - 5, e - 2),
            "ppt_reverse": overlap(vs, ve, s + 2, s + 16),
        }
        out |= {name for name, hit in flags.items() if hit}
        if not ({"start_splice_site", "end_splice_site"} & out):
            splice_region = _splice_region(vs, ve, s, e, ins)
    return splice_region


def _splice_region(vs: int, ve: int, s: int, e: int, insertion: bool) -> bool:
    """SO's splice region: exon bases 1-3 or intron bases 3-8 from a boundary (VEP)."""
    return (
        overlap(vs, ve, s + 2, s + 7)
        or overlap(vs, ve, e - 7, e - 2)
        or overlap(vs, ve, s - 3, s - 1)
        or overlap(vs, ve, e + 1, e + 3)
        or (insertion and (vs == s or ve == e or vs == s + 2 or ve == e - 2))
    )


def _splice_terms(effects: set[str], strand: int) -> set[str]:
    """The boundary terms for the transcript's strand, with VEP's exclusions."""
    plus = strand > 0
    donor = "start_splice_site" if plus else "end_splice_site"
    acceptor = "end_splice_site" if plus else "start_splice_site"
    fifth = "fifth_base" if plus else "fifth_base_reverse"
    region = "donor_region" if plus else "donor_region_reverse"
    out = set()
    if donor in effects:
        out.add("splice_donor_variant")
    if acceptor in effects:
        out.add("splice_acceptor_variant")
    if fifth in effects:
        out.add("splice_donor_5th_base_variant")
    elif region in effects:
        out.add("splice_donor_region_variant")
    if "splice_region" in effects and not out:
        out.add("splice_region_variant")
    return out


def _coding_preds(change: Change, t: Transcript, loc: Location) -> None:
    """VEP's ``utr`` and ``coding`` pre-checks for a coding transcript."""
    lo, hi = change.low, change.high
    cs, ce = t.cds_start, t.cds_end
    assert cs is not None and ce is not None
    if not overlap(lo, hi, cs, ce):
        loc.utr = True
        return
    if lo < cs or hi > ce:
        loc.utr = True
    if not loc.exon:
        return
    if change.insertion:
        a, b = t.cds_position(lo), t.cds_position(hi)
        # VEP counts an insertion at a coding exon's edge (one flank coding,
        # the other intronic) as coding: its bases enter the coding sequence.
        loc.coding = (a is not None and b is not None) or _coding_edge(t, lo, hi, a, b)
    else:
        loc.coding = any(t.cds_position(g) is not None for g in range(lo, hi + 1))


def _coding_edge(t: Transcript, lo: int, hi: int, a: int | None, b: int | None) -> bool:
    """Whether an insertion between ``lo`` and ``hi`` sits at a coding exon's edge.

    One flank is a CDS base and the other is outside every exon (the intron
    beside it), as VEP reads an insertion at an exon boundary, unless the CDS
    flank is the CDS's first or last base.
    """
    if (a is None) == (b is None):
        return False
    other = hi if a is not None else lo
    if (t.strand > 0 and lo == t.cds_end) or (t.strand < 0 and hi == t.cds_start):
        # the coding flank is the stop's last base and the other flank lies past it: the
        # bases are inserted after the stop, so the protein is unchanged (VEP 116:
        # 3_prime_UTR_variant for DECR2 c.877_879dup)
        return False
    if (t.strand > 0 and hi == t.cds_start) or (t.strand < 0 and lo == t.cds_end):
        # the coding flank is the CDS's first base and the other flank lies before it: the
        # bases are inserted before the ATG, so the protein is unchanged (VEP 116:
        # 5_prime_UTR_variant for SGCG c.1dup)
        return False
    return not any(e.start <= other <= e.end for e in t.exons)


def _within_cdna(change: Change, t: Transcript) -> bool:
    return any(t.cdna(g) is not None for g in range(change.low, change.high + 1))


def _before_coding(change: Change, t: Transcript) -> bool:
    cs = t.cds_start
    assert cs is not None
    if change.insertion and change.start == cs:
        return True
    return overlap(change.start, change.end, t.tx_start, cs - 1)


def _after_coding(change: Change, t: Transcript) -> bool:
    ce = t.cds_end
    assert ce is not None
    if change.insertion and change.end == ce:
        return True
    return overlap(change.start, change.end, ce + 1, t.tx_end)
