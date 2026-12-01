# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""HGVS notation as VEP writes it: HGVSc 3'-shifted, HGVSp with three-letter codes.

HGVSc is ``ENST…:c.`` (``n.`` for a non-coding transcript), with intron
offsets (``c.123+5G>A``), UTR signs (``c.-12``, ``c.*30``) and ``dup`` where
an insertion repeats the bases 5' of it, all in the transcript's orientation
after VEP's 3' shift. HGVSp is ``ENSP…:p.`` with ``Ter`` for a stop, ``fs``
with the new stop's distance, ``Met1?`` for a lost start, and ``%3D`` (``=``
escaped for INFO) for an unchanged amino acid.
"""

from __future__ import annotations

import re
from typing import TYPE_CHECKING

from allelix.consequence.codons import (
    START_CODONS,
    STOP,
    THREE_LETTER,
    complement,
    translate_codon,
)
from allelix.consequence.location import intron_offsets
from allelix.consequence.model import Change, Reference, Transcript

if TYPE_CHECKING:
    from allelix.consequence.coding import Codons


def hgvsp(
    codons: Codons, terms: set[str], real: Codons | None = None, own: Codons | None = None
) -> str:
    """The entry's HGVSp, or "" where the change does not map onto whole codons.

    ``real``: the change on the real sequence where ``codons`` is the poly-A
    view; VEP reads the real one. ``own``: the change as VEP holds it before
    its 3' shift, where ``codons`` is the shifted one.
    """
    if _inframe_indel_at_partial_stop(codons):
        return ""
    name = _hgvsp(codons, terms, real, own)
    if name and codons.t.codon_table == 1 and _vep_misstates_the_stop(codons, terms):
        # VEP 116's name for a change over the stop would state something false about
        # the protein: no HGVSp (docs/formats.md lists each shape)
        return ""
    if name and _reaches_the_stop(name, terms) and _range_from_kept_residue(codons, name):
        # VEP 116 names a deletion over the stop from a residue the edited protein
        # still has (DIO1 p.Ser249_Ter250delextTer?): a residue named deleted that is
        # not. Only a range that reaches the stop: before it, VEP's unshifted name is
        # true and kept (TP53 p.Asp391_Ser392del)
        return ""
    if (
        codons.t.selenocysteine
        and re.search(r"(ext|fs)Ter\d+$", name)
        and not _before_every_sec(codons, name)
    ):
        # VEP 116 writes the new stop's distance of an extension or a frameshift on a
        # selenoprotein transcript as unknown (p.Ter557GlnextTer?): true, if incomplete.
        # From a first changed residue upstream of every Sec, or at the first Sec, it
        # counts the new stop (MSRB1 p.Phe12SerfsTer56, SELENOF p.Sec96GlufsTer36), kept.
        name = re.sub(r"Ter\d+$", "Ter?", name)
    if {"start_lost", "frameshift_variant"} <= terms and (
        not name.endswith(":p.Met1?") or codons.translation_start != codons.translation_end
    ):
        # A frameshift that loses the start is named p.Met1? or not at all: VEP
        # 116 names some others by their first changed residue (PANK2 p.Gly3?)
        # and some by one it cannot read (DDX3X p.His3_?2), and nothing in the
        # change tells those apart. One whose change spans more than one residue
        # VEP writes in a range form that is no valid name (p.Met1_?2), so only
        # a change of the start residue alone keeps p.Met1?.
        return ""
    if name and _starts_at_partial_stop(codons, name):
        return ""
    if (
        "start_lost" in terms
        and "frameshift_variant" not in terms
        and _inserted_before_met1(codons)
    ):
        # VEP 116 reads this as a protein insertion before residue 1 and writes it
        # in a range form that is no valid name (p.Leu1_?0): name it not at all
        return ""
    return name


def _before_every_sec(codons: Codons, name: str) -> bool:
    """Whether a name's first changed residue is the transcript's first Sec or lies before it."""
    found = re.search(r":p\.[A-Z][a-z]{2}(\d+)", name)
    return found is not None and int(found.group(1)) <= min(codons.t.selenocysteine)


def _inserted_before_met1(codons: Codons) -> bool:
    """Whether the change at residue 1 alone is, peptide by peptide, a pure insertion.

    VEP clips the peptides' shared ends (``M/KM`` to ``-/K``); an empty
    reference left is its protein insertion, placed before residue 1.
    """
    peptides = codons.peptides
    if peptides is None or codons.translation_start != 1 or codons.translation_end != 1:
        return False
    ref, alt = peptides
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    return not ref and bool(alt)


def boundary_insertion_hgvsp(codons: Codons, terms: set[str]) -> str:
    """The HGVSp of an insertion just before a mitochondrial partial stop.

    It is the ordinary name on the poly-A view (``Codons.polya``), the
    insertion 3'-shifted along that view's coding sequence; one shifted past
    the completed stop has none. On the mitochondrial code it is kept only
    where VEP 116's reading of the real sequence gives the same name, which
    for an insertion past the last whole residue is only a duplication
    (``p.Thr318dup``).
    """
    view = codons.polya()
    if view is None or view.cds_start is None:
        return ""
    seq = view.cds + view.utr3
    start, inserted = view.cds_start, view.new
    while start - 1 < len(seq) and inserted and seq[start - 1] == inserted[0]:
        inserted = inserted[1:] + inserted[0]
        start += 1
    if start - 1 >= view.cds_length:
        return ""
    return hgvsp(view.moved_insertion(start, inserted), terms, real=codons)


def _inframe_indel_at_partial_stop(codons: Codons) -> bool:
    """Whether an in-frame indel reaches the last whole codon before a mitochondrial partial stop.

    Its protein name would run through the partial codon, which VEP 116
    builds from the partial peptide X, so Allelix writes none. A substitution
    confined to that codon keeps its name; a frameshift is judged by where
    its name starts (``_starts_at_partial_stop``).
    """
    t = codons.t
    if "incomplete_stop" not in t.flags or codons.cds_length % 3 == 0:
        return False
    delta = codons.alt_length - codons.ref_length
    if delta == 0 or delta % 3:
        return False
    return (codons.translation_end or 0) >= codons.cds_length // 3


def _hgvsp(
    codons: Codons, terms: set[str], real: Codons | None = None, own: Codons | None = None
) -> str:
    """The protein name; on the mitochondrial code, only where both codes give it.

    VEP 116 reads a frameshift's edited sequence by the standard code, whatever
    the transcript's code: where that gives another name than the vertebrate
    mitochondrial code does (AGA, AGG as Arg, ATA as Ile, TGA as a stop), VEP's
    name is false here, and there is none (``_two_codes``). A changed codon 1 it
    reads by the transcript's code: a new codon 1 that is not Met there (ATT,
    ATC) is a lost start, ``p.Met1?``, and ATA keeps Met (``p.Met1=``).
    """
    name = _table2_hgvsp(codons, terms)
    t = codons.t
    if t.codon_table == 1 or not t.protein:
        return name
    if _codon_one_class(codons, terms):
        # An insertion that leaves the old start whole one codon later, or a
        # deletion of the whole codon 1, that this code's reading calls
        # start_lost: no name, on every gene and in either spelling, whatever
        # VEP 116's own reading of the start
        return ""
    if real is not None:
        return _two_codes(name, _vep_reading(real, real.vep_terms(), name, whole=True))
    return _two_codes(name, _vep_reading(codons, terms, name, own=own))


def _codon_one_class(codons: Codons, terms: set[str]) -> bool:
    """Whether a start_lost change is one of the two codon-1 classes that have no name.

    An in-frame insertion that keeps the old start whole (``start_retained_variant``),
    or an in-frame deletion of whole codons from codon 1: the edited CDS is the
    reference CDS less its first codons (``inframe_deletion``), in either
    spelling. A deletion that joins codon 1's first base to later bases
    (``c.2_4del`` where ``c.4`` is not ``c.1``) is not, nor is a frameshift at
    codon 1: each keeps its ``p.Met1?``.
    """
    if "start_lost" not in terms:
        return False
    delta = codons.alt_length - codons.ref_length
    if delta == 0 or delta % 3:
        return False
    if delta > 0:
        return "start_retained_variant" in terms
    s, e = codons.cds_start, codons.cds_end
    if "inframe_deletion" not in terms or s is None or e is None:
        return False
    edited = codons.cds[: s - 1] + codons.new + codons.cds[e:]
    return edited == codons.cds[-delta:]


def _two_codes(table2: str, vep: str) -> str:
    """A name both readings give, else none."""
    return table2 if table2 == vep else ""


def _vep_reading(
    codons: Codons, terms: set[str], table2: str, whole: bool = False, own: Codons | None = None
) -> str:
    """The name VEP 116 writes for a mitochondrial transcript.

    ``terms`` are VEP's own: a change it reads as a frameshift is named by the
    standard code over the edited sequence (``_vep_frameshift``); any other
    out-of-frame change, and with ``whole`` every change, from its codon
    peptides (``_vep_codon_reading``); an in-frame change otherwise as the
    table-2 builder names it.
    """
    s, e = codons.cds_start, codons.cds_end
    if s is None or e is None or not table2:
        return table2
    p = table2.split(":p.", 1)[0] + ":p."
    codon = codons.edited_codon_one()
    changed = codon is not None and codons._overlaps_start_codon() and codon != codons.cds[:3]
    if changed and translate_codon(codon or "", codons.t.codon_table) != "M":
        return p + "Met1?"
    delta = len(codons.new) - (e - s + 1)
    if _shifted_into_partial_stop(codons, own) or (whole and _shifts_into_partial_stop(codons)):
        return _UNREAD
    if "frameshift_variant" not in terms:
        if "start_lost" not in terms and (own or codons).vep_start_lost():
            # VEP names this change beside its start_lost (p.Met1?), which Allelix
            # replaces where codon 1 is still a start of this code or left as it was
            return _UNREAD
        if delta % 3 == 0 and not whole:
            # VEP reads an in-frame change's peptides by the transcript's code; an
            # insertion it names by its own insertion rules
            named = _vep_codon_reading(codons, terms, p, inframe=delta > 0) if delta > 0 else None
            return table2 if named is None else named
        return _vep_codon_reading(codons, terms, p) or ""
    t = codons.t
    new = _vep_inserted_bases(codons, own)
    if new is None:
        return _UNREAD
    alt_cds = codons.cds[: s - 1] + new + codons.cds[e:]
    ref_p = _translate(codons.cds, t)
    standard = _translate_standard(alt_cds + codons.utr3)
    name = _vep_frameshift(ref_p, standard, (s - 1) // 3)
    if (own or codons).vep_start_lost():
        # VEP's start_lost writes its first changed residue with "?" (p.Phe2?)
        found = re.match(r"([A-Z][a-z]{2})(\d+)", name)
        return p + f"{found.group(1)}{found.group(2)}?" if found else _UNREAD
    return p + name


def _shifted_into_partial_stop(codons: Codons, own: Codons | None) -> bool:
    """Whether VEP's 3' shift moves an insertion into a partial stop codon.

    VEP 116 names some such insertions and not others (``p.Glu115dup`` for
    ``m.10400C>CGAA``; none for ``m.12136T>TTCA``), so the reading is not
    modelled there.
    """
    t = codons.t
    if own is None or "incomplete_stop" not in t.flags or codons.cds_length % 3 == 0:
        return False
    if own.cds_end is None or codons.cds_end is None or own.cds_end == codons.cds_end:
        return False
    return (codons.translation_start or 0) > codons.cds_length // 3


def _shifts_into_partial_stop(codons: Codons) -> bool:
    """Whether an insertion just before a partial stop codon can shift 3' into it.

    Its bases move along the sequence after it while the next base repeats
    the first inserted one (``m.12136T>TTCA`` in MT-ND4); ``m.4260CT>CACCT``,
    before ``TA``, cannot, and keeps VEP's ``p.Thr318dup``.
    """
    t = codons.t
    if not codons.insertion or "incomplete_stop" not in t.flags or codons.cds_length % 3 == 0:
        return False
    s = codons.cds_start
    after = codons.cds + codons.utr3
    return (
        bool(codons.new) and s is not None and s - 1 < len(after) and after[s - 1] == codons.new[0]
    )


def _vep_inserted_bases(codons: Codons, own: Codons | None) -> str | None:
    """The bases VEP 116 reads at a shifted insertion's place; None where that is not modelled.

    On the plus strand, and where VEP's own bases (``own``, before its shift)
    are the shifted ones, they are the shifted change's. On the minus strand a
    two-base insertion shifted by one base carries its bases rotated as the
    shift moves them; one shifted further keeps VEP's own bases unrotated
    (``m.14331C>CAC`` in MT-ND6: ``GT`` after ``c.345``, ``p.Asn117Ter``). A
    longer minus-strand insertion whose two differ is not modelled.
    """
    if (
        own is None
        or codons.t.strand > 0
        or not codons.insertion
        or own.cds_end is None
        or codons.cds_end is None
        or own.new == codons.new
    ):
        return codons.new
    if len(own.new) != 2:
        return None
    return codons.new if codons.cds_end - own.cds_end < len(own.new) else own.new


# A VEP name the codon reading does not model: no table-2 name equals it.
_UNREAD = "(a VEP name not modelled)"


def _vep_codon_reading(
    codons: Codons, terms: set[str], p: str, inframe: bool = False
) -> str | None:
    """VEP 116's name for a change it does not read as a frameshift, from its codon peptides.

    As ``hgvs_protein`` builds it: the reference and new codons' peptides by
    the transcript's code, a partial codon read as X (``Codons.peptides``),
    clipped (``_clip_alleles``), typed with a stop read as X
    (``_get_hgvs_protein_type``) and written (``_get_hgvs_protein_format``).
    It gives an unchanged residue (``Ter99=``, where a stop codon becomes a
    partial one), a substitution, a lost stop's extension, and an insertion
    (``_vep_insertion``); any other shape gives ``_UNREAD``. With ``inframe``,
    only an insertion is read, and None stands for any other shape.
    """
    ref, alt = codons.ref_peptide, codons.alt_peptide
    start, end = codons.translation_start, codons.translation_end
    if not ref or alt is None or start is None or end is None:
        return ""
    original = ref
    preseq = ""
    if alt != ref:
        ref, alt, start, end, preseq = _vep_clip(ref, alt, start, end)
    ref, alt = ref.replace(STOP, "X", 1), alt.replace(STOP, "X", 1)
    if ref in ("-", ""):
        kind = "ins"
    elif alt in ("", "-"):
        kind = "del"
    elif len(ref) == 1 and len(alt) == 1:
        kind = ">"
    elif len(ref) != len(alt) or (len(ref) > 1 and len(alt) > 1):
        kind = "delins"
    else:
        kind = ">"
    if inframe and kind != "ins":
        return None
    own = _translate(codons.cds, codons.t).rstrip(STOP)  # VEP's _peptide: no stop
    if kind == "ins":
        return _vep_insertion(codons, terms, p, own, original, alt, start, end, preseq)
    if kind == "del" or "start_lost" in terms or codons.vep_start_lost():
        return _UNREAD
    ref3 = "".join(_aa3(a) for a in ref).replace("Xaa", "Ter")
    alt3 = "".join(_aa3(a) for a in alt).replace("Xaa", "Ter")
    if ref3 == alt3:
        return f"{p}{ref3}{start}%3D"
    if kind == ">" and "stop_lost" in terms:
        s, e = codons.cds_start, codons.cds_end
        assert s is not None and e is not None
        edited = codons.cds[: s - 1] + codons.new + codons.cds[e:] + codons.utr3
        found = _translate_standard(edited).find(STOP)
        extra = found - len(own) if found >= 0 and start > 1 else 0
        return f"{p}{ref3}{start}{alt3[:3]}extTer{extra if extra > 0 else '?'}"
    if kind == ">":
        return f"{p}{ref3}{start}{alt3}"
    return _UNREAD


def _vep_insertion(
    codons: Codons,
    terms: set[str],
    p: str,
    own: str,
    original: str,
    alt: str,
    start: int,
    end: int,
    preseq: str,
) -> str:
    """VEP 116's name for a peptide insertion (``_get_hgvs_peptides``, its ``ins`` path).

    It moves 3' along the residues after it (``_check_peptides_post_var``,
    ``_shift_3prime``), is a duplication where the residues before it read by
    the standard code repeat it (``_check_for_peptide_duplication``: an
    inserted Met read as Ile there is not one), else an insertion between the
    two residues around it, and none where VEP has no residues there
    (``_get_surrounding_peptides``).
    """
    around = own + original if original.startswith(STOP) else own
    if len(around) > end + 1:  # the residues after it, from end + 1
        after = around[end:]
        for n in range(len(after) - len(alt) + 1):
            if alt[:1] != after[n : n + 1]:
                break
            start, end, alt = start + 1, end + 1, alt[1:] + alt[:1]
    if STOP not in alt:
        upstream = _translate_standard(codons.cds)[: start - 1] + preseq
        at = start - len(alt) - 1
        if at >= 0 and len(upstream) >= at + len(alt) and upstream[at : at + len(alt)] == alt:
            first, last = start - len(alt), start - 1
            three = "".join(_aa3(a) for a in alt)
            if first < last:
                return f"{p}{three[:3]}{first}_{three[-3:]}{last}dup"
            return f"{p}{three}{first}dup"
    at = min(start, end)
    if len(around) <= at:
        return ""  # no residues around it for VEP to name
    pair = around[at - 1 : at + 1]
    if pair.endswith("X") or "start_lost" in terms or codons.vep_start_lost():
        return _UNREAD
    came = re.sub(r"Ter\w+", "Ter", "".join(_aa3(a) for a in alt).replace("Xaa", "Ter"))
    lo, hi = sorted((start, end))
    return f"{p}{_aa3(pair[0])}{lo}_{_aa3(pair[-1])}{hi}ins{came}"


def _vep_clip(ref: str, alt: str, start: int, end: int) -> tuple[str, str, int, int, str]:
    """VEP 116's ``_clip_alleles`` on peptides: (ref, alt, start, end, preseq).

    Two leading stops end it with nothing clipped (VEP's ``=``).
    """
    r, a, preseq = ref, alt, ""
    for _ in range(len(ref)):
        if r[:1] == STOP and a[:1] == STOP:
            return ref, alt, start, end, ""
        if r[:1] != a[:1]:
            break
        start += 1
        preseq += r[:1]
        r, a = r[1:], a[1:]
    for _ in range(len(r)):
        if r[-1:] != a[-1:]:
            break
        r, a = r[:-1], a[:-1]
        end -= 1
    return r, a, start, end, preseq


def _start_lost_range(codons: Codons) -> bool:
    """Whether VEP 116 writes a start loss in a range form that is no valid name.

    Its peptides clipped of the residues they share leave more than one reference
    residue (``p.MetAlaSer1_?3`` for TLNRD1 ``c.3_8del``).
    """
    ref, alt = (
        (codons.ref_peptide or "").replace("-", ""),
        (codons.alt_peptide or "").replace("-", ""),
    )
    if not ref or len(ref) == len(alt):
        return False
    i = 0
    while i < min(len(ref), len(alt)) and ref[i] == alt[i]:
        i += 1
    j = 0
    while j < min(len(ref), len(alt)) - i and ref[-1 - j] == alt[-1 - j]:
        j += 1
    return len(ref) - i - j > 1


def _open_end_name(codons: Codons) -> str:
    """VEP 116's name for a change reaching the partial last codon of a CDS with no stop, else "".

    The partial codon's ``X`` is dropped from both peptides and the residues they share are
    clipped: a changed residue is a substitution (TMEM247 ``c.655_658delinsGCAA``,
    ``p.Ser219Ala``); residues deleted through the open end are a deletion with an extension
    of unknown length (``p.Ser219delextTer?``, ``p.Trp218_Ser219delextTer?``).
    """
    ts = codons.translation_start
    ref = (codons.ref_peptide or "").replace("-", "").rstrip("X")
    alt = (codons.alt_peptide or "").replace("-", "").rstrip("X")
    if ts is None or not ref or "X" in ref or "X" in alt or STOP in ref + alt:
        return ""
    i = 0
    while i < min(len(ref), len(alt)) and ref[i] == alt[i]:
        i += 1
    if i == len(alt) and i < len(ref):
        gone = ref[i:]
        first = f"{_aa3(gone[0])}{ts + i}"
        span = first if len(gone) == 1 else f"{first}_{_aa3(gone[-1])}{ts + len(ref) - 1}"
        return f"{span}delextTer?"
    if len(ref) == len(alt) and len(ref) - i == 1:
        return f"{_aa3(ref[i])}{ts + i}{_aa3(alt[i])}"
    return ""


def _start_lost_residue(codons: Codons) -> str:
    """A lost start's name after ``p.``: VEP 116's first changed residue with ``?``.

    VEP clips the residues its two peptides share at the start, so a
    same-length change written with an unchanged codon-1 base as padding is
    named from the residue it changes (``p.Gln2?`` for CFTR ``GC>GA``, codons
    ``atGCag/atGAag``); a changed initiator is ``p.Met1?``. On the
    mitochondrial code the name stays ``p.Met1?``: there codon 1 is read after
    trimming, and a name is kept only where both codes give it.
    """
    ref, alt, start = codons.ref_peptide, codons.alt_peptide, codons.translation_start
    if codons.t.codon_table != 1 or not ref or not alt or start is None or len(ref) != len(alt):
        return "Met1?"
    shared = 0
    while shared < len(ref) - 1 and ref[shared] == alt[shared]:
        shared += 1
    if ref[shared] == alt[shared]:
        return "Met1?"
    return f"{_aa3(ref[shared]).replace('Xaa', 'Ter')}{start + shared}?"


def _table2_hgvsp(codons: Codons, terms: set[str]) -> str:
    t = codons.t
    s, e = codons.cds_start, codons.cds_end
    if not t.protein or s is None or e is None:
        return ""
    p = f"{t.protein}:p."
    if codons.alters_partial_codon():
        # A change that alters an incomplete last codon: VEP's partial peptide
        # (X, written Ter) cannot name the protein polyadenylation completes.
        return ""
    if "start_lost" in terms:
        if (
            codons.t.codon_table == 1
            and "frameshift_variant" not in terms
            and _start_lost_range(codons)
        ):
            # VEP 116 writes a nuclear in-frame start loss over more than one residue in a
            # range form that is no valid name (p.MetAlaSer1_?3): none; on the
            # mitochondrial code it names p.Met1? (MT-ND4L c.2_4del), which stays
            return ""
        return p + _start_lost_residue(codons)
    alt_cds = codons.cds[: s - 1] + codons.new + codons.cds[e:]
    ref_p = _translate(codons.cds, t)
    if t.codon_table == 1 and "cds_end_NF" in t.flags and (max(e, s) - 1) // 3 >= len(ref_p):
        # a nuclear CDS with no stop, the change reaching its partial last codon: named
        # from its whole codons, as VEP 116 names it
        open_end = _open_end_name(codons)
        return p + open_end if open_end else ""
    first, last = (s - 1) // 3, (max(e, s) - 1) // 3
    delta = len(codons.new) - (e - s + 1)
    vep_sec = None
    if t.selenocysteine and delta % 3 == 0:
        # VEP 116's reading: each Sec codon outside the changed codons moves
        # with the protein; one inside them is retranslated, so its TGA reads
        # as a stop even where the edit leaves it unchanged (CTGAG>TTGAA over
        # SELENON's Sec428 is p.Sec428_Gly429delinsTer). An insertion on a
        # codon boundary (``s`` starts a codon) changes no codon: every codon
        # from ``first`` on moves.
        lo, hi = first, last
        if e < s and (s - 1) % 3 == 0:
            lo, hi = first, first - 1
        vep_sec = frozenset(
            p if p - 1 < lo else p + delta // 3
            for p in t.selenocysteine
            if p - 1 < lo or p - 1 > hi
        )
    elif t.selenocysteine and delta % 3:
        # A frameshift: VEP 116 reads every TGA of the edited sequence from the change on
        # as a stop (``_vep_frameshift``). A Sec codon past the change is no longer read in
        # its frame, so a TGA landing on its number is the new frame's stop (GPX3
        # c.199_205del is p.Val67TrpfsTer7); a Sec before the change stays Sec.
        vep_sec = frozenset(p for p in t.selenocysteine if p - 1 < first)

    def named(reading: frozenset[int] | None) -> str:
        alt_p = _translate(alt_cds + codons.utr3, t, reading, reference=codons.cds)
        if last >= len(ref_p):
            return ""  # an incomplete last codon, not completed: no whole codon
        if (
            "stop_retained_variant" in terms
            and ref_p.endswith(STOP)
            and _to_stop(alt_p, 1) == ref_p
        ):
            # The stop is kept and the protein is unchanged (VEP 116: a one-base
            # deletion inside TAG that recreates it is ``p.Ter1481=``).
            return p + f"Ter{len(ref_p)}%3D"
        if delta % 3:
            # the proved off-the-end context: no 3' UTR, and the last two codons (the
            # last sense codon and the stop) replaced by two bases; bases shared with
            # them are trimmed, leaving five replaced by one or four deleted
            n = len(codons.cds)
            off_the_end = (
                not codons.utr3
                and e == n
                and (s, len(codons.new)) in ((n - 5, 2), (n - 4, 1), (n - 3, 0))
            )
            return p + _frameshift(ref_p, alt_p, first, off_the_end)
        if delta < 0 and "stop_lost" in terms and ref_p.endswith(STOP):
            named = _stop_loss_deletion(codons, ref_p, alt_p)
            return p + named if named else ""
        if delta == 0:
            ref_aa, alt_aa = ref_p[first : last + 1], alt_p[first : last + 1]
            if ref_aa == alt_aa:
                # VEP 116 writes every residue of an unchanged peptide (p.PheSer457=)
                return p + "".join(_aa3(a) for a in ref_aa) + f"{first + 1}%3D"
            if "stop_lost" in terms:
                # VEP clips the residues the change leaves alone. Only the stop
                # left: an extension from the stop (``p.Ter1481LysextTer4``); a
                # changed sense residue too: a delins of what is left
                # (``p.His147_Ter148delinsGlnGln``).
                i, j = 0, len(ref_aa)
                while i < j and ref_aa[i] == alt_aa[i]:
                    i += 1
                while j > i and ref_aa[j - 1] == alt_aa[j - 1]:
                    j -= 1
                if j - i == 1 and ref_aa[i] == STOP:
                    return p + _extension(alt_p, first + i)
                gone, came = ref_aa[i:j], alt_aa[i:j]
                head = f"{_aa3(gone[0])}{first + i + 1}"
                if len(gone) > 1:
                    head += f"_{_aa3(gone[-1])}{first + j}"
                return p + head + "delins" + _vep_inserted(came)
            # VEP 116 clips the residues a same-length change leaves alone before
            # naming it (HBB TCA>ACG: PE/PV is p.Glu7Val, not
            # p.Pro6_Glu7delinsProVal).
            i, j = 0, len(ref_aa)
            while i < j and ref_aa[i] == alt_aa[i]:
                i += 1
            while j > i and ref_aa[j - 1] == alt_aa[j - 1]:
                j -= 1
            gone, came = ref_aa[i:j], alt_aa[i:j]
            at = first + i + 1
            if len(gone) == 1:
                return p + f"{_aa3(gone)}{at}{_aa3(came)}"
            return (
                p + f"{_aa3(gone[0])}{at}_{_aa3(gone[-1])}{first + j}delins" + _vep_inserted(came)
            )
        if delta < 0:
            held = _deletion_before_last_residue(codons, ref_p)
            if held:
                return p + held
        return p + _inframe_hgvsp(ref_p, _to_stop(alt_p, len(ref_p) + delta // 3), first)

    return named(vep_sec)


def _vep_inserted(came: str) -> str:
    """An inserted peptide as VEP 116 writes it: three-letter, ended at its first stop.

    ``_get_hgvs_protein_format`` drops what follows the first Ter of an
    insertion or delins (``p.Trp113_Thr114delinsTer``, not ``...delinsTerPro``).
    """
    return re.sub(r"Ter\w+", "Ter", "".join(_aa3(a) for a in came))


def _deletion_before_last_residue(codons: Codons, ref_p: str) -> str:
    """VEP 116's HGVSp of an in-frame deletion just before the protein's last residue, else "".

    VEP shifts a deleted peptide 3' only along the residues after it that
    its translation still has: when the deletion ends on the residue before
    the last (``length(translation) <= post_pos``), it is not shifted, so a
    repeated residue there is named at the codon it was deleted from
    (``p.Ser197del``, not ``p.Ser198del``).
    """
    ref_pep, alt_pep = codons.ref_peptide or "", codons.alt_peptide or ""
    ref_pep, alt_pep = ref_pep.replace("-", ""), alt_pep.replace("-", "")
    ts = codons.translation_start
    if ts is None or not ref_pep:
        return ""
    i = 0
    while i < min(len(ref_pep), len(alt_pep)) and ref_pep[i] == alt_pep[i]:
        i += 1
    j = 0
    while j < min(len(ref_pep), len(alt_pep)) - i and ref_pep[-1 - j] == alt_pep[-1 - j]:
        j += 1
    gone, came = ref_pep[i : len(ref_pep) - j], alt_pep[i : len(alt_pep) - j]
    if not gone or came or STOP in gone:
        return ""
    start = ts + i
    end = start + len(gone) - 1
    translation = len(ref_p) - 1 if ref_p.endswith(STOP) else len(ref_p)
    if translation > end + 1:
        return ""
    if start == end:
        return f"{_aa3(gone)}{start}del"
    return f"{_aa3(gone[0])}{start}_{_aa3(gone[-1])}{end}del"


def _translate(
    cds: str, t: Transcript, sec: frozenset[int] | None = None, reference: str | None = None
) -> str:
    """Whole codons translated: MT incomplete stops completed with As, Sec as U, a start as M.

    ``sec``: the protein positions read as selenocysteine, where they are not
    the transcript's own (an alt protein after an in-frame edit). ``reference``:
    the reference CDS, where ``cds`` is an edited one; a translation's edit
    (``initial_met``) applies to the reference side, so an edited codon 1 reads
    Met only where it is a start codon or is codon 1 as it was (VEP 116:
    POLGARF ``c.1_3del`` deletes the Met its CTG is read as, ``p.Met1del``).
    """
    selenocysteine = t.selenocysteine if sec is None else sec
    if len(cds) % 3 and "incomplete_stop" in t.flags:
        cds = cds + "A" * (3 - len(cds) % 3)
    protein = []
    for i in range(0, len(cds) - len(cds) % 3, 3):
        amino = translate_codon(cds[i : i + 3], t.codon_table) or "X"
        if amino == STOP and (i // 3 + 1) in selenocysteine and cds[i : i + 3] == "TGA":
            amino = "U"
        protein.append(amino)
    kept = reference is None or cds[:3] == reference[:3]
    if protein and (cds[:3] in START_CODONS[t.codon_table] or ("initial_met" in t.flags and kept)):
        protein[0] = "M"  # codon 1 is read as Met whatever its spelling
    return "".join(protein)


def _reaches_the_stop(name: str, terms: set[str]) -> bool:
    """Whether a range name reaches the stop: a ``Ter`` in the range, or a stop loss."""
    return "stop_lost" in terms or re.search(r":p\.[A-Z][a-z]{2}\d+_Ter\d+", name) is not None


def _range_from_kept_residue(codons: Codons, name: str) -> bool:
    """Whether ``name`` deletes a range whose first residue the edited protein keeps.

    The range is a ``del``, ``delins`` or ``delext``; the edited protein is the edited
    CDS read on through the 3' UTR, compared at the same position.
    """
    m = re.search(r":p\.[A-Z][a-z]{2}(\d+)_[A-Z][a-z]{2}\d+(?:delins|delext|del)", name)
    s, e = codons.cds_start, codons.cds_end
    if m is None or s is None or e is None:
        return False
    t = codons.t
    # a Sec codon inside the edited window is read as VEP 116 reads it, a stop; elsewhere
    # as selenocysteine, moved past the window by the edit's length change
    lo, hi = (min(s, e) - 1) // 3, (max(s, e) - 1) // 3
    delta = len(codons.new) - (e - s + 1)
    ref_sec = frozenset(p for p in t.selenocysteine if not lo <= p - 1 <= hi)
    alt_sec = frozenset(p if p - 1 < lo else p + delta // 3 for p in ref_sec)
    ref_p = _translate(codons.cds, t, ref_sec)
    alt_p = _translate(
        codons.cds[: s - 1] + codons.new + codons.cds[e:] + codons.utr3, t, alt_sec, codons.cds
    )
    n = int(m.group(1))
    # each protein ends at its first stop (or the open end): a residue past it is not there
    ref_end = ref_p.find(STOP) if STOP in ref_p else len(ref_p)
    alt_end = alt_p.find(STOP) if STOP in alt_p else len(alt_p)
    return 1 <= n <= min(ref_end, alt_end) and ref_p[n - 1] == alt_p[n - 1]


def _vep_misstates_the_stop(codons: Codons, terms: set[str]) -> bool:
    """Whether VEP 116's name for a change over the stop codon misstates the protein.

    The edited protein is the edited CDS read on through the 3' UTR to its first
    stop. VEP reads its window's peptides instead:

    - a change it does not call a frameshift, whose new codons end in a partial
      codon (``X``): VEP reads that ``X`` as a stop and clips no residue after
      the change, so its name describes the reference protein up to the window
      and the new peptide ended there (``p.Ter612=`` where TGA becomes TT and
      the protein runs on; ``p.Cys1210_Ter1211delinsTer`` where the protein keeps
      Ala1210 and its stop at 1211; ``p.Ala333_Ter334delinsTer`` where it is
      unchanged). That name is false wherever that protein is not the edited one.
    """
    s, e, ts = codons.cds_start, codons.cds_end, codons.translation_start
    ref_pep, alt_pep = codons.ref_peptide, codons.alt_peptide
    if s is None or e is None or ts is None or not ref_pep or not alt_pep or STOP not in ref_pep:
        return False
    t = codons.t
    ref_p = _translate(codons.cds, t)
    edited = _to_stop(
        _translate(
            codons.cds[: s - 1] + codons.new + codons.cds[e:] + codons.utr3,
            t,
            reference=codons.cds,
        ),
        1,
    )
    if "frameshift_variant" in terms or not alt_pep.endswith("X"):
        return False
    read = _to_stop(ref_p[: ts - 1] + alt_pep[:-1] + STOP, 1)
    return read != edited


# VEP 116's protein-altering terms, which a change leaving the protein unchanged does not have
PROTEIN_ALTERING = frozenset(
    {
        "inframe_deletion",
        "inframe_insertion",
        "protein_altering_variant",
        "missense_variant",
        "stop_gained",
        "stop_lost",
        "start_lost",
    }
)


def unchanged_protein_over_stop(codons: Codons, terms: set[str]) -> bool:
    """Whether a change at the stop keeps the protein, whatever VEP's terms say.

    The edited CDS read on through the 3' UTR to its first stop translates to the
    reference protein, ending where it did: VEP 116 calls such a change
    protein-altering (DHDDS ``c.999_1002del``, GCC TGA to GCA TGA:
    ``inframe_deletion``; GSTM2 ``c.653_656dup``, the stop rebuilt in place:
    ``frameshift_variant``). A change of the protein's length elsewhere changes it,
    so only a change at the stop can keep it.
    """
    s, e = codons.cds_start, codons.cds_end
    if s is None or e is None or codons.t.codon_table != 1:
        return False
    # Same-length substitutions never trigger VEP's partial-codon/rebuilt-stop
    # indel artifacts; guarding them out prevents downgrading VEP's stop_gained
    # (selenocysteine) or start_lost (initial_met) to stop_retained_variant (LOW).
    if not codons.insertion and len(codons.new) == e - s + 1:
        return False
    t = codons.t
    reference = _to_stop(_translate(codons.cds, t), 1)
    edited = _to_stop(
        _translate(
            codons.cds[: s - 1] + codons.new + codons.cds[e:] + codons.utr3,
            t,
            reference=codons.cds,
        ),
        1,
    )
    return reference.endswith(STOP) and edited == reference


def _to_stop(protein: str, at_least: int) -> str:
    """The protein up to its first stop at or after ``at_least - 1`` (UTR codons dropped)."""
    stop = protein.find(STOP, max(at_least - 1, 0))
    return protein if stop < 0 else protein[: stop + 1]


def _extension(alt_p: str, at: int) -> str:
    tail = alt_p[at + 1 :].find(STOP)
    ext = f"extTer{tail + 1}" if tail >= 0 else "extTer?"
    return f"Ter{at + 1}{_aa3(alt_p[at])}{ext}"


def _starts_at_partial_stop(codons: Codons, name: str) -> bool:
    """Whether an HGVSp names its first residue at a mitochondrial partial stop codon.

    VEP 116 builds such a name from the partial peptide X (``p.Ser262SerfsTer?``,
    ``p.Ter262del``, ``p.116=``), which can misstate the protein
    polyadenylation completes, so Allelix writes none. A name starting at an
    earlier residue (``p.Leu347TyrfsTer?``) is VEP's and is kept.
    """
    t = codons.t
    if "incomplete_stop" not in t.flags or codons.cds_length % 3 == 0:
        return False
    if name.endswith(":p.?"):
        # a frameshift whose first difference is past the last whole codon
        return True
    found = re.search(r":p\.(?:[A-Z][a-z]{2})?(\d+)", name)
    return found is not None and int(found.group(1)) > codons.cds_length // 3


def _stop_loss_deletion(codons: Codons, ref_p: str, alt_p: str) -> str:
    """VEP 116's HGVSp of an in-frame deletion that removes the stop.

    VEP reads the peptides of the codons the deletion touches (its
    ``Amino_acids``) less the residues they share at the start. Where no new
    residue remains, the range from the first residue changed to the old stop
    is deleted and the protein extended to its next stop, counted from the old
    stop's place (``p.Ter1481delextTer3``, ``p.Leu1480_Ter1481delextTer2``);
    where new residues remain, the range is replaced by them
    (``p.Leu1480_Ter1481delinsGln``).
    """
    n = len(ref_p) - 1
    ref_pep, alt_pep = codons.ref_peptide or "", codons.alt_peptide or ""
    alt_pep = "" if alt_pep == "-" else alt_pep
    start = (codons.translation_start or n + 1) - 1
    shared = 0
    while shared < min(len(ref_pep), len(alt_pep)) and ref_pep[shared] == alt_pep[shared]:
        shared += 1
    i = min(start + shared, n)
    head = f"Ter{n + 1}" if i == n else f"{_aa3(ref_p[i])}{i + 1}_Ter{n + 1}"
    new = alt_pep[shared:].split(STOP)[0]
    if new:
        return f"{head}delins" + "".join(_aa3(a) for a in new)
    j = alt_p.find(STOP, i)
    if j < 0:
        return f"{head}delextTer?"
    if j <= n:
        # The 3' UTR restores a stop at or before the old one, so the protein
        # does not extend: VEP 116's ``delextTer?`` would misstate it, and
        # none is written (a departure, docs/formats.md).
        return ""
    return f"{head}delextTer{j - n}"


def _frameshift(ref_p: str, alt_p: str, first: int, off_the_end: bool = False) -> str:
    i = first
    while i < min(len(ref_p), len(alt_p)) and ref_p[i] == alt_p[i]:
        i += 1
    if (
        off_the_end
        and i == len(alt_p)
        and i < len(ref_p)
        and ref_p.endswith(STOP)
        and STOP not in alt_p
    ):
        # the last sense codon and the stop of a transcript with no 3' UTR replaced by two
        # bases, the edited CDS running off its end: VEP 116 names a deletion through the
        # old stop with an extension of unknown length (p.Ser312_Ter313delextTer?), true
        # if incomplete; only in that proved context
        if ref_p[i] == STOP:
            return f"Ter{i + 1}delextTer?"
        return f"{_aa3(ref_p[i])}{i + 1}_Ter{len(ref_p)}delextTer?"
    if i == len(ref_p) <= len(alt_p) and ref_p.endswith(STOP):
        # the edited protein equals the reference through its stop: a frameshift-length
        # change that rebuilds the stop in place; VEP 116 writes the stop kept
        # (p.Ter219= for GSTM2 c.653_656dup), a true name
        return f"Ter{len(ref_p)}%3D"
    if i >= len(ref_p) or i >= len(alt_p):
        return "?"
    if alt_p[i] == STOP:
        return f"{_aa3(ref_p[i])}{i + 1}Ter"
    stop = alt_p[i:].find(STOP)
    if ref_p[i] == STOP:
        # the stop is the first residue it changes: VEP 116 names a stop loss, an
        # extension from the stop, its new stop counted from the extension
        # (p.Ter135ProextTer20 for RBP7 c.402_405del)
        return f"Ter{i + 1}{_aa3(alt_p[i])}ext" + (f"Ter{stop}" if stop >= 0 else "Ter?")
    ter = f"Ter{stop + 1}" if stop >= 0 else "Ter?"
    return f"{_aa3(ref_p[i])}{i + 1}{_aa3(alt_p[i])}fs{ter}"


def _translate_standard(seq: str) -> str:
    """``seq``'s whole codons by the standard code, as written (VEP's default translation)."""
    return "".join(translate_codon(seq[i : i + 3], 1) or "X" for i in range(0, len(seq) - 2, 3))


def _vep_frameshift(ref_p: str, alt_p: str, first: int) -> str:
    """VEP 116's frameshift name (``_get_fs_peptides``, ``_stop_loss_extra_AA``).

    From the variant's first codon, the reference peptide (the transcript's
    own) and ``alt_p`` are compared to their first difference; both stops
    there is ``Ter{n}=``. A stop in ``alt_p`` there is ``{Ref}{n}Ter``; else
    the new stop is the first one anywhere in ``alt_p``, counted from the
    residue before the first difference, ``?`` where there is none, where that
    count is not positive, or where the first difference is residue 1; a
    reference stop there gives an extension, ``Ter{n}{Alt}extTer{N - 1}``.
    """
    ref = ref_p if ref_p.endswith(STOP) else ref_p + STOP
    start = first + 1
    if start > len(alt_p):
        return "?"
    while start <= len(alt_p):
        r = ref[start - 1] if start - 1 < len(ref) else ""
        a = alt_p[start - 1]
        if r == STOP and a == STOP:
            return f"Ter{start}%3D"
        if r != a:
            break
        start += 1
    if start > len(alt_p):
        return "?"
    r, a = (ref[start - 1] if start - 1 < len(ref) else ""), alt_p[start - 1]
    if a == STOP:
        return f"{_aa3(r)}{start}Ter"
    first_stop = alt_p.find(STOP)
    count = (first_stop + 1) - (start - 1)
    ter = "?" if start - 1 == 0 or first_stop < 0 or count <= 0 else str(count)
    if r == STOP:
        return f"Ter{start}{_aa3(a)}extTer{ter if ter == '?' else int(ter) - 1}"
    return f"{_aa3(r)}{start}{_aa3(a)}fsTer{ter}"


def _aa3(aa: str) -> str:
    return THREE_LETTER.get(aa, "Xaa")


def _inframe_hgvsp(ref_p: str, alt_p: str, first: int) -> str:
    """An inframe insertion or deletion at the protein level, 3'-shifted (HGVS)."""
    lead = 0
    while lead < min(len(ref_p), len(alt_p)) and ref_p[lead] == alt_p[lead]:
        lead += 1
    trail = 0
    while trail < min(len(ref_p), len(alt_p)) - lead and ref_p[-1 - trail] == alt_p[-1 - trail]:
        trail += 1
    gone = ref_p[lead : len(ref_p) - trail]
    came = alt_p[lead : len(alt_p) - trail]
    if STOP in came:
        # VEP 116 names new residues up to the first new stop, none after it
        # (``p.Ile507_Phe508insTer``).
        came = came[: came.index(STOP) + 1]
    # lead is already the 3'-most start: the common prefix runs as far 3' as it can.
    if gone and not came:
        start, end = lead, lead + len(gone) - 1
        if start == end:
            return f"{_aa3(ref_p[start])}{start + 1}del"
        return f"{_aa3(ref_p[start])}{start + 1}_{_aa3(ref_p[end])}{end + 1}del"
    if came and not gone:
        n = len(came)
        if lead >= n and ref_p[lead - n : lead] == came:
            if n == 1:
                return f"{_aa3(came)}{lead}dup"
            return f"{_aa3(came[0])}{lead - n + 1}_{_aa3(came[-1])}{lead}dup"
        if lead == 0 or lead >= len(ref_p):
            return "?"
        return f"{_aa3(ref_p[lead - 1])}{lead}_{_aa3(ref_p[lead])}{lead + 1}ins" + "".join(
            _aa3(a) for a in came
        )
    end = lead + len(gone) - 1
    head = f"{_aa3(ref_p[lead])}{lead + 1}"
    if end > lead:
        head += f"_{_aa3(ref_p[end])}{end + 1}"
    return head + "delins" + "".join(_aa3(a) for a in came)


class WindowEdgeError(Exception):
    """An indel's 3' shift reached the edge of the reference windows the cache holds.

    The HGVS the shift would give cannot be known from the windows, so none
    is written (``FLAGS=hgvs_window``).
    """


def _held(reference: Reference, chrom: str, position: int) -> None:
    """Raise ``WindowEdgeError`` when ``reference`` is windowed and does not hold ``position``."""
    covers = getattr(reference, "covers", None)
    if covers is not None and not covers(chrom, position):
        raise WindowEdgeError(f"{chrom}:{position}")


def hgvsc(
    change: Change,
    t: Transcript,
    reference: Reference,
    inverted: bool = False,
    vep: Change | None = None,
) -> str:
    """VEP's HGVSc: ``ENST…:c.`` (or ``n.``), 3'-shifted in transcript orientation.

    Raises ``WindowEdgeError`` when the shift or the duplication check needs a
    base outside the windows. ``inverted``: VEP's own alleles are of one
    length (over one) and each is the other's reverse complement, which VEP
    writes ``inv``. ``vep``: VEP's own alleles for ``change`` (by default
    ``change``), from which VEP shifts.
    """
    # VEP 116 at the transcript's ends: a deletion crossing an end is named by
    # its bases inside the transcript, moved by as far as the whole deletion
    # shifts 3' (TYMS's 28-base repeat: cDNA 1-21 moved 39, c.-51_-31del); an
    # indel whose genomic 3' shift would carry it past the transcript's 3' end
    # gets no HGVSc (``no_shifted_hgvs``); and a duplication whose
    # copy would reach outside the transcript is an insertion between its
    # flanks. A substitution or delins crossing an end is named as VEP clips
    # it: see ``_crossing``.
    kind = "c" if t.coding else "n"
    head = f"{t.transcript}:{kind}."
    if change.ref and change.alt and crosses_end(change, t):
        named = _crossing(change, t, reference)
        return head + named if named else ""
    if no_shifted_hgvs(vep or change, t, reference):
        return ""
    clipped = _clipped(change, t)
    if clipped != change:
        moved = shift_3prime(change, t, reference).start - change.start
        shifted = Change(clipped.start + moved, clipped.ref, "")
    else:
        shifted = shift_3prime(change, t, reference)
    if t.strand > 0:
        ref, alt = shifted.ref, shifted.alt
    else:
        ref, alt = complement(shifted.ref), complement(shifted.alt)
    first, last = _span(shifted)
    if not shifted.insertion and _stop_anchored_span(t, first, last):
        # VEP 116 numbers an intronic base beside the stop's last base from the CDS end
        # (c.*3G>A, c.*-2A>G), no HGVS position and a 3' UTR base's name: none where
        # the name writes one (an insertion's flanks or a duplication's ends, below)
        return ""
    if shifted.insertion:
        if not (t.tx_start <= first and last <= t.tx_end):
            # Both flanks must be transcript bases: an insertion that trimming
            # leaves beyond the transcript's end is outside the RNA (VEP 116).
            return ""
        left, right = (first, last) if t.strand > 0 else (last, first)
        dup = _duplicated(shifted, t, reference)
        if dup is not None and all(t.tx_start <= g <= t.tx_end for g in dup):
            a, b = dup
            if _stop_anchored_span(t, min(a, b), max(a, b)):
                # the duplication's written end is such a base (c.*-1_1428dup): none
                return ""
            return head + (f"{_cpos(t, a)}dup" if a == b else f"{_cpos(t, a)}_{_cpos(t, b)}dup")
        if _stop_anchored_span(t, first, last):
            # a flank of the insertion is such a base: none
            return ""
        return head + f"{_cpos(t, left)}_{_cpos(t, right)}ins{alt}"
    a, b = (first, last) if t.strand > 0 else (last, first)
    where = _cpos(t, a) if a == b else f"{_cpos(t, a)}_{_cpos(t, b)}"
    if not alt:
        return head + f"{where}del"
    if len(ref) == len(alt) == 1:
        return head + f"{where}{ref}>{alt}"
    if inverted:
        return head + f"{where}inv"
    return head + f"{where}delins{alt}"


def crosses_end(change: Change, t: Transcript) -> bool:
    """Whether a deletion's, substitution's or delins's bases extend past either end of ``t``."""
    return bool(change.ref) and (
        change.start < t.tx_start <= change.end or change.start <= t.tx_end < change.end
    )


def is_inversion(change: Change) -> bool:
    """VEP's ``inv``: REF and ALT of one length over one, each the other's reverse complement."""
    return len(change.ref) == len(change.alt) > 1 and change.alt.upper() == complement(change.ref)


def _crossing(change: Change, t: Transcript, reference: Reference) -> str:
    """HGVSc text (after ``c.``) of a substitution or delins crossing an end of ``t``, as VEP 116.

    VEP takes the REF bases inside the transcript and the whole ALT, in
    transcript orientation; calls them ``inv`` when they are of one length
    over one and reverse complements; then strips the bases they share at
    the 5' end and then the 3' end (HBB ``c.-49C>A``, ``c.*133_*134delinsC``,
    ``c.-50delinsGC``; a REF left empty is an insertion or a duplication,
    ``c.-509_-508insC``).
    """
    lo, hi = max(change.start, t.tx_start), min(change.end, t.tx_end)
    inside = change.ref[lo - change.start : hi - change.start + 1].upper()
    order = list(range(lo, hi + 1))
    if t.strand > 0:
        ref, alt = inside, change.alt.upper()
    else:
        ref, alt, order = complement(inside), complement(change.alt), order[::-1]
    if ref == alt:
        # The transcript's bases are unchanged: VEP writes nothing.
        return ""
    inverted = len(ref) == len(alt) > 1 and alt == complement(ref)
    if len(alt) > len(ref) and len(alt) % len(ref) == 0 and alt == ref * (len(alt) // len(ref)):
        # VEP: an ALT that repeats the transcript's REF bases, unclipped; twice
        # is a duplication, more a repeat count VEP writes as ``[n]``, which
        # Allelix does not write.
        if len(alt) // len(ref) > 2:
            return ""
        first, last = _cpos(t, order[0]), _cpos(t, order[-1])
        return f"{first}dup" if len(order) == 1 else f"{first}_{last}dup"
    i = 0
    while i < len(ref) and i < len(alt) and ref[i] == alt[i]:
        i += 1
    shared, ref, alt, order = ref[:i], ref[i:], alt[i:], order[i:]
    j = 0
    while j < len(ref) and j < len(alt) and ref[-1 - j] == alt[-1 - j]:
        j += 1
    ref, alt, order = ref[: len(ref) - j], alt[: len(alt) - j], order[: len(order) - j]
    if not ref:
        # VEP's clipped insertion: ``start`` the base after it, ``end`` the
        # base before, in transcript order; swapped back unless the end is
        # in the 3' UTR (``c.*4932_*4931insT``).
        full = list(range(lo, hi + 1)) if t.strand > 0 else list(range(hi, lo - 1, -1))
        after = full[i] if i < len(full) else full[-1] + t.strand
        before = full[i - 1] if i > 0 else full[0] - t.strand
        if shared.endswith(alt):
            first_dup = full[i - len(alt)]
            name_a, name_b = _vep_cpos(t, first_dup), _vep_cpos(t, before)
            if name_a is None or name_b is None:
                return ""
            return f"{name_a}dup" if first_dup == before else f"{name_a}_{name_b}dup"
        start, end = _vep_cpos(t, after), _vep_cpos(t, before)
        if start is None or end is None:
            return ""
        if "*" not in end and _cpos_key(start) > _cpos_key(end):
            start, end = end, start
        return f"{start}_{end}ins{alt}"
    where = (
        _cpos(t, order[0]) if len(order) == 1 else f"{_cpos(t, order[0])}_{_cpos(t, order[-1])}"
    )
    if not alt:
        return f"{where}del"
    if len(ref) == len(alt) == 1:
        return f"{where}{ref}>{alt}"
    return f"{where}inv" if inverted else f"{where}delins{alt}"


def no_shifted_hgvs(change: Change, t: Transcript, reference: Reference) -> bool:
    """Whether VEP 116 writes no HGVS for an indel, as its own 3' shift of it leaves ``t``.

    ``change`` is VEP's allele (its VCF bases less a shared first one).
    """
    if bool(change.ref) == bool(change.alt):
        return False
    shifted = shift_3prime(change, t, reference)
    return _shift_passes_end(change, shifted, t, reference) or _vep_shift_misread(
        change, t, reference
    )


def _vep_cpos(t: Transcript, g: int) -> str | None:
    """VEP 116's c./n. position of a genomic base, also just outside the transcript.

    Below the transcript's lowest exon VEP numbers a base from that exon's
    cDNA edge (``c.-124-1``; ``c.*4932+1`` on the minus strand); above its
    highest it has no number (None).
    """
    if t.tx_start <= g <= t.tx_end:
        return _cpos(t, g)
    if g > t.tx_end:
        return None
    d = t.tx_start - g
    return f"{_cpos(t, t.tx_start)}{'-' if t.strand > 0 else '+'}{d}"


def _cpos_key(name: str) -> tuple[int, int]:
    """VEP's sort key for a position: its number and its offset."""
    found = re.match(r"\*?(-?[0-9]+)\+?(-?[0-9]+)?", name)
    assert found is not None
    return int(found.group(1)), int(found.group(2) or 0)


def _shift_passes_end(
    change: Change, shifted: Change, t: Transcript, reference: Reference
) -> bool:
    """Whether VEP's 3' shift, which runs on the genome, would carry the indel past ``t``'s 3' end.

    VEP 116 writes no HGVS for such an indel (its shifted end is past the
    transcript). ``shifted`` is the shift as far as the transcript allows.
    """
    if shifted.ref and shifted.alt:
        return False
    if shifted.insertion:
        # between ``start - 1`` and ``start``: its 3' flank is outside the transcript
        return shifted != change and (
            shifted.start > t.tx_end if t.strand > 0 else shifted.start - 1 < t.tx_start
        )
    # A deletion: VEP's test is the clamped end plus its genomic shift past the
    # transcript's length (``_slice_end + offset``), so one crossing the 3'
    # end has none once it shifts at all (DNALI1 c.*1795_*1796del).
    unit = change.ref.upper()
    if t.strand > 0:
        margin = t.tx_end - min(change.end, t.tx_end)
        flank = range(change.end + 1, change.end + margin + 2)
    else:
        margin = max(change.start, t.tx_start) - t.tx_start
        flank = range(change.start - 1, change.start - margin - 2, -1)
    return _shift_length(unit, flank, t, reference) > margin


#: VEP reads its 3' shift's flank from a window of this many bases either side.
_VEP_SHIFT_AREA = 1000
#: The sequence lengths Allelix knows: VEP's window is cut at their ends.
_SEQUENCE_LENGTHS = {"MT": 16569}


def _vep_shift_misread(change: Change, t: Transcript, reference: Reference) -> bool:
    """Whether VEP 116's 3' shift of this indel reads the wrong flank, so its HGVS is not written.

    VEP shifts against the last 1000 bases of a window reaching 1000 bases
    either side of the indel, cut at the sequence's end. Within 1000 bases of
    that end (on the mitochondrion), the "next" bases are the sequence's last
    1000, not those after the indel. Allelix's policy: wherever that gives
    another shift than the true one, no HGVS is written. VEP itself then
    writes none where its shift leaves the transcript (MT-CYB m.15887del),
    and otherwise a name for bases the change does not touch.
    """
    if bool(change.ref) == bool(change.alt):
        return False
    length = _SEQUENCE_LENGTHS.get(t.chrom)
    if length is None:
        return False
    unit = (change.ref or change.alt).upper()
    if t.strand > 0:
        if change.end + _VEP_SHIFT_AREA <= length:
            return False
        flank = range(length - _VEP_SHIFT_AREA + 1, length + 1)
        true_flank = range(change.end + 1, length + 1)
    else:
        if change.start - _VEP_SHIFT_AREA >= 1:
            return False
        flank = range(_VEP_SHIFT_AREA, 0, -1)
        true_flank = range(change.start - 1, 0, -1)
    return _shift_length(unit, flank, t, reference) != _shift_length(
        unit, true_flank, t, reference
    )


def _shift_length(unit: str, flank: range, t: Transcript, reference: Reference) -> int:
    """How far ``unit`` rotates along ``flank`` (VEP's ``perform_shift``)."""
    n = 0
    for g in flank:
        _held(reference, t.chrom, g)
        lead = unit[0] if t.strand > 0 else unit[-1]
        if reference.sequence(t.chrom, g, g).upper() != lead:
            break
        unit = unit[1:] + lead if t.strand > 0 else lead + unit[:-1]
        n += 1
    return n


def _clipped(change: Change, t: Transcript) -> Change:
    """A deletion's bases inside ``t``'s span; any other change as it is."""
    if change.alt or not change.ref:
        return change
    lo, hi = max(change.start, t.tx_start), min(change.end, t.tx_end)
    if (lo, hi) == (change.start, change.end) or lo > hi:
        return change
    return Change(lo, change.ref[lo - change.start : hi - change.start + 1], "")


def _span(change: Change) -> tuple[int, int]:
    """The genomic bases the change touches; an insertion touches its two flanks."""
    if change.insertion:
        return change.start - 1, change.start
    return change.start, change.end


def _cpos(t: Transcript, g: int) -> str:
    """A genomic position in HGVS c./n. notation, with intron offsets and UTR signs."""
    found = intron_offsets(t, g)
    if found is not None:
        number, d5, d3 = found
        before, after = t.exons[number - 1], t.exons[number]
        if d5 <= d3:
            edge = before.end if t.strand > 0 else before.start
            # VEP 116 writes an anchor on the CDS's last base (the stop codon's
            # last base) as "*": a + offset as c.*3, a - offset as c.*-3.
            return f"*{d5}" if _stop_anchor(t, edge) else f"{_cpos(t, edge)}+{d5}"
        edge = after.start if t.strand > 0 else after.end
        return f"*-{d3}" if _stop_anchor(t, edge) else f"{_cpos(t, edge)}-{d3}"
    c = t.cdna(g)
    if c is None:
        return "?"
    if not t.coding:
        return str(c)
    start, end = t.cds_cdna_start, t.cds_cdna_end
    assert start is not None and end is not None
    if c < start:
        return f"-{start - c}"
    if c > end:
        return f"*{c - end}"
    return str(c - start + 1)


def _stop_anchored_span(t: Transcript, lo: int, hi: int) -> bool:
    """Whether a written end, ``lo`` or ``hi``, is an intronic base next to the stop-codon exon."""
    return _stop_anchored_intron(t, lo) or _stop_anchored_intron(t, hi)


def _stop_anchored_intron(t: Transcript, g: int) -> bool:
    """Whether ``g`` is an intronic base whose nearer exon edge is the last base of ``t``'s CDS."""
    found = intron_offsets(t, g)
    if found is None:
        return False
    number, d5, d3 = found
    before, after = t.exons[number - 1], t.exons[number]
    if d5 <= d3:
        return _stop_anchor(t, before.end if t.strand > 0 else before.start)
    return _stop_anchor(t, after.start if t.strand > 0 else after.end)


def _stop_anchor(t: Transcript, g: int) -> bool:
    """Whether exon base ``g`` is the last base of ``t``'s CDS."""
    return t.coding and t.cds_cdna_end is not None and t.cdna(g) == t.cds_cdna_end


def shift_3prime(change: Change, t: Transcript, reference: Reference) -> Change:
    """An insertion or deletion moved as far 3' (transcript orientation) as its repeat allows."""
    if change.ref and change.alt:
        return change
    unit = change.ref or change.alt
    start = change.start
    step = 1 if t.strand > 0 else -1
    lo, hi = t.tx_start, t.tx_end
    while True:
        if change.ref:
            nxt = start + len(unit) if step > 0 else start - 1
            if not lo <= nxt <= hi:
                break
            _held(reference, t.chrom, nxt)
            base = reference.sequence(t.chrom, nxt, nxt)
            lead = unit[0] if step > 0 else unit[-1]
            if base != lead:
                break
            unit = unit[1:] + base if step > 0 else base + unit[:-1]
        else:
            nxt = start if step > 0 else start - 1
            if not lo <= nxt <= hi:
                break
            _held(reference, t.chrom, nxt)
            base = reference.sequence(t.chrom, nxt, nxt)
            lead = unit[0] if step > 0 else unit[-1]
            if base != lead:
                break
            unit = unit[1:] + base if step > 0 else base + unit[:-1]
        start += step
    if change.ref:
        return Change(start, unit, "")
    return Change(start, "", unit)


def _duplicated(change: Change, t: Transcript, reference: Reference) -> tuple[int, int] | None:
    """For a 3'-shifted insertion: the duplicated bases' span, if the insertion repeats them."""
    n = len(change.alt)
    if t.strand > 0:
        a, b = change.start - n, change.start - 1
    else:
        a, b = change.start, change.start + n - 1
    for position in range(a, b + 1):
        _held(reference, t.chrom, position)
    if reference.sequence(t.chrom, a, b) != change.alt:
        return None
    return (a, b) if t.strand > 0 else (b, a)
