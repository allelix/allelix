# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A change's coding terms, by VEP's own rules (Ensembl VEP 116).

VEP decides the coding terms from the touched codons alone: the reference
and the new codons (``codon``) and their peptides (``peptide``), not from a
translation of the whole new protein. Its predicates, in
``Bio::EnsEMBL::Variation::Utils::VariationEffect``, call one another and
cache their answers in a set order; ``Codons`` keeps that order (see
``start_lost``), so on the standard code a term here is the term VEP gives.

Two rules differ from VEP on purpose, for the vertebrate mitochondrial code
(NCBI table 2), and docs/formats.md says so:

- **The start codon.** Codon 1 is read as Met whatever its spelling, and
  a change there is start_retained_variant if the new codon is still a
  table-2 start (ATT, ATC, ATA, ATG, GTG), start_lost otherwise. VEP keeps
  only ATG, so it calls MT-ND2's ATT>ATC start_lost.
- **The incomplete stops.** In the six mitochondrial genes whose stop is
  completed by polyadenylation (``incomplete_stop``), a change that alters a
  base of the partial last codon, and an insertion just before it, are read on
  the edited sequence with a poly-A tail after the CDS (``polya``): the edited
  sequence's own last codon is completed with As, and the ordinary predicates
  give stop_gained, stop_retained_variant or stop_lost and the coding terms
  (``TA`` > ``TG`` gives ``TGA``, Trp in this code: stop_lost). A change that
  alters the partial codon also gets incomplete_terminal_codon_variant and no
  HGVSp (``hgvs``). VEP reads only the partial codon and so understates a
  real stop loss.

On the standard code the start set is ATG alone and no transcript is flagged
``incomplete_stop``, so both rules are VEP's there. A selenocysteine (Sec)
codon is read as VEP 116 reads it: Sec on the reference side, and a stop where
the new codons hold its TGA. A standard-code transcript flagged
``initial_met`` (codon 1 is not ATG; Ensembl's translation reads Met there)
reads Met at codon 1 on the reference side only, as VEP applies a
translation's edits to the reference peptide alone; its start is still
decided by ATG.

Coordinates are in the transcript's orientation, 1-based in the CDS (stop
codon included). An insertion's ``cds_start`` is ``cds_end + 1``, as VEP has
it. The HGVS protein notation is computed separately (``hgvs``).
"""

from __future__ import annotations

import copy
import re
from functools import cached_property
from typing import TYPE_CHECKING

from allelix.consequence.codons import START_CODONS, STOP, complement, translate_codon
from allelix.consequence.model import Change, Reference, Transcript, overlap

if TYPE_CHECKING:
    from collections.abc import Callable

_DNA = frozenset("ACGT")


def _intronic(t: Transcript, g: int) -> bool:
    """Whether ``g`` is inside ``t``'s span but in none of its exons."""
    return t.tx_start <= g <= t.tx_end and not any(e.start <= g <= e.end for e in t.exons)


def _peptide(codon: str, table: int) -> str:
    """VEP's ``peptide`` of a codon string: whole codons, then ``X`` for a partial one."""
    whole = len(codon) // 3 * 3
    pep = "".join(translate_codon(codon[i : i + 3], table) or "X" for i in range(0, whole, 3))
    if codon[whole:] and pep != STOP:
        pep += "X"
    return pep or "-"


def _whole_residues_only(ref: str, alt: str) -> bool:
    """Whether ``alt`` is ``ref`` with only one run of whole residues deleted or inserted."""
    if ref == alt:
        return True
    short, long = sorted((ref, alt), key=len)
    k = len(long) - len(short)
    return k > 0 and any(long[:i] + long[i + k :] == short for i in range(len(short) + 1))


def _poly_a_protein(cds: str, table: int, tail: int = 40) -> str:
    """``cds`` completed with As at its remainder, then a poly-A tail, read to its first stop."""
    seq = cds + "A" * ((3 - len(cds) % 3) % 3) + "AAA" * tail
    out = []
    for i in range(0, len(seq) - 2, 3):
        amino = translate_codon(seq[i : i + 3], table) or "X"
        out.append(amino)
        if amino == STOP:
            break
    return "".join(out)


def _inframe_term(ref_p: str, alt_p: str, s: int, e: int, delta: int) -> str:
    """An in-frame indel's term from its touched residues, as VEP's peptide rule reads them.

    The residues from the first touched codon to the last (``ref``) and their
    edited counterpart (``alt``, ``delta // 3`` longer): an insertion where
    ``alt`` begins or ends with ``ref``, a deletion where ``ref`` begins or ends
    with ``alt``, else the change replaces residues: protein_altering_variant.
    """
    first, last = (s - 1) // 3, (max(s, e) - 1) // 3
    if e < s:  # an insertion between e and s: the codon it falls in
        last = first
    ref = ref_p[first : last + 1]
    alt = alt_p[first : last + 1 + delta // 3]
    if delta > 0 and (alt.startswith(ref) or alt.endswith(ref)):
        return "inframe_insertion"
    if delta < 0 and (ref.startswith(alt) or ref.endswith(alt)):
        return "inframe_deletion"
    return "protein_altering_variant"


class Codons:
    """VEP's codon-level view of one change on one coding transcript."""

    def __init__(self, change: Change, t: Transcript, reference: Reference) -> None:
        """Map ``change`` onto ``t``'s CDS and cDNA, as VEP's TranscriptVariation does."""
        self.t = t
        self.table = t.codon_table
        spliced = t.spliced(reference)
        first, last = t.cds_cdna_start, t.cds_cdna_end
        assert first is not None and last is not None
        self.cds = spliced[first - 1 : last]
        self.cds_length = len(self.cds)
        self.starts = START_CODONS[t.codon_table]
        self.utr5 = spliced[: first - 1]
        self.utr3 = spliced[last:]
        self.cds_cdna_start = first
        self.insertion = change.insertion
        plus = t.strand > 0
        self.new = change.alt if plus else complement(change.alt)
        self.old = change.ref if plus else complement(change.ref)
        self.ref_length, self.alt_length = len(change.ref), len(change.alt)
        self.unambiguous = set(self.new) <= _DNA
        self.cdna_start, self.cdna_end = self._ends(change, t, t.cdna)
        self.cds_start, self.cds_end = self._ends(change, t, t.cds_position)
        self.translation_start = (self.cds_start + 2) // 3 if self.cds_start else None
        self.translation_end = (self.cds_end + 2) // 3 if self.cds_end else None
        self._genomic = (change.start, change.end)
        self._cache: dict[str, bool] = {}
        # VEP 116's own reading (``vep_view``): its predicates as VEP has them,
        # without the mitochondrial start rules the product reads by
        self.vep = False
        # the poly-A view of a partial stop (``polya``), its stop completed
        self.completed = False

    @staticmethod
    def _ends(
        change: Change, t: Transcript, to: Callable[[int], int | None]
    ) -> tuple[int | None, int | None]:
        """The change's (5', 3') ends in a transcript coordinate, VEP's way; None where off it.

        An insertion maps when both flanks do and are adjacent; its start is
        then its 3' flank (``start == end + 1``). At an exon's edge, one flank
        maps and the other is in the intron beside it: VEP gives that flank
        the next transcript position, so the insertion still maps
        (``c.10_10+1insGT`` is at CDS 10-11).
        """
        five, three = (change.low, change.high) if t.strand > 0 else (change.high, change.low)
        a, b = to(five), to(three)
        if change.insertion:
            if a is not None and b is None and _intronic(t, three):
                b = a + 1
            elif b is not None and a is None and _intronic(t, five):
                a = b - 1
            if a is None or b is None or b != a + 1:
                return None, None
            return b, a
        return a, b

    # The codons and peptides -------------------------------------------

    @cached_property
    def _codon_pair(self) -> tuple[str, str] | None:
        """VEP's reference and new ``codon`` strings (``-`` for none); None off the CDS."""
        s, e = self.cds_start, self.cds_end
        ts, te = self.translation_start, self.translation_end
        if s is None or e is None or ts is None or te is None:
            return None
        start = ts * 3 - 2
        length = te * 3 - start + 1
        vf_len = e - s + 1
        alt_cds = self.cds[: s - 1] + self.new + self.cds[e:] + self.utr3
        ref = self.cds[start - 1 : start - 1 + length] or "-"
        alt = alt_cds[start - 1 : start - 1 + length + len(self.new) - vf_len] or "-"
        return ref, alt

    @cached_property
    def ref_peptide(self) -> str | None:
        """The reference codons' peptide, with the translation's selenocysteine edits."""
        pair = self._codon_pair
        if pair is None:
            return None
        ref = pair[0]
        if ref == "-":
            return "-"
        pep = self._initial_met(ref, _peptide(ref, self.table))
        ts = self.translation_start
        assert ts is not None
        # The translation's sequence edits, on the reference side only as in
        # VEP: selenocysteine at its flagged positions, and an initial Met.
        chars = list(pep)
        for i in range(len(chars)):
            if ts + i in self.t.selenocysteine and chars[i] == STOP:
                chars[i] = "U"
        if ts == 1 and chars and "initial_met" in self.t.flags:
            chars[0] = "M"
        return "".join(chars)

    @cached_property
    def alt_peptide(self) -> str | None:
        """The new codons' peptide; None for an ALT with a base other than ACGT.

        As in VEP 116, every TGA in the new codons reads as a stop, a Sec codon the
        edit leaves unchanged included: a translation's selenocysteine edits apply
        to the reference peptide alone (``ref_peptide``).
        """
        pair = self._codon_pair
        if pair is None or not self.unambiguous:
            return None
        if pair[1] == "-":
            return "-"
        return self._initial_met(pair[1], _peptide(pair[1], self.table))

    def _initial_met(self, codon: str, pep: str) -> str:
        """Codon 1 read as Met when it is a start codon of the transcript's table."""
        if self.translation_start == 1 and pep and codon[:3] in self.starts:
            return "M" + pep[1:]
        return pep

    @cached_property
    def peptides(self) -> tuple[str, str] | None:
        """VEP's ``_get_peptide_alleles``: (reference, new), ``-`` read as empty."""
        ref, alt = self.ref_peptide, self.alt_peptide
        if not ref or not alt:
            return None
        return ("" if ref == "-" else ref), ("" if alt == "-" else alt)

    def codon_alleles(self) -> tuple[str, str] | None:
        """VEP's ``_get_codon_alleles``: none for a frameshift."""
        if self.frameshift():
            return None
        pair = self._codon_pair
        if pair is None:
            return None
        ref, alt = pair
        return ("" if ref == "-" else ref), ("" if alt == "-" else alt)

    @property
    def snp(self) -> bool:
        """VEP's ``snp``: REF and ALT of one length (an MNV counts)."""
        return self.ref_length == self.alt_length

    @property
    def length_changed(self) -> bool:
        """VEP's ``increase_length`` or ``decrease_length``."""
        return self.ref_length != self.alt_length

    # Start codon --------------------------------------------------------

    def _overlaps_start_codon(self) -> bool:
        s, e = self.cdna_start, self.cdna_end
        if not s or not e:
            return False
        a = self.cds_cdna_start
        return overlap(s, e, a, a + 2)

    def _edited_head(self) -> str | None:
        """The 5' UTR and CDS with the change applied at its cDNA position."""
        s, e = self.cdna_start, self.cdna_end
        if not s or not e:
            return None
        seq = self.utr5 + self.cds
        return seq[: s - 1] + self.new + seq[e:]

    def _snp_start_altered(self) -> bool:
        if not self.unambiguous:
            return False
        head = self._edited_head()
        if head is None:
            return False
        return head[len(head) - len(self.cds) :][:3] not in self.starts

    def _ins_del_start_altered(self) -> bool:
        if not self.unambiguous or not self._overlaps_start_codon() or not self.length_changed:
            return False
        head = self._edited_head()
        if head is None:
            return False
        if self.utr5:
            at = len(self.utr5)
            if head[:at] == self.utr5 and head[at : at + 3] in self.starts:
                return False
        if len(head) < len(self.cds):
            return True
        return self.cds != head[len(head) - len(self.cds) :]

    def _inv_start_altered(self) -> bool:
        if not self.unambiguous or not self._overlaps_start_codon():
            return False
        if not self.utr5 and (self.vep or self.table == 1):
            # VEP checks codon 1 only behind a 5' UTR. An MT transcript has none;
            # the product checks it there too, as the nuclear code is read: codon
            # 1 left no start of the code (an insertion before the old start, or
            # its deletion) has lost the start.
            return False
        s, e = self.cdna_start, self.cdna_end
        assert s and e
        if e > len(self.utr5) + len(self.cds):
            return False
        head = self._edited_head()
        assert head is not None
        at = len(self.utr5)
        return head[at : at + 3] not in self.starts

    def edited_codon_one(self) -> str | None:
        """Codon 1 as the change leaves it (the 5' UTR kept), or None where it is not mapped."""
        head = self._edited_head()
        if head is None:
            return None
        at = len(self.utr5)
        return head[at : at + 3]

    def _mt_start_kept(self) -> bool:
        """On the mitochondrial code: codon 1 is still a start codon after the change."""
        if self.table == 1 or not self._overlaps_start_codon() or not self.unambiguous:
            return False
        return self.edited_codon_one() in self.starts

    def start_lost(self) -> bool:
        """VEP's ``start_lost``; on the mitochondrial code, not where codon 1 is still a start."""
        # VEP sets this cache to 0 before deciding, so the inframe checks it
        # calls see "not start_lost" while it is being decided.
        if "start_lost" in self._cache:
            return self._cache["start_lost"]
        self._cache["start_lost"] = False
        if not self._overlaps_start_codon():
            return False
        if self._mt_start_kept() and not self.vep:
            return False
        lost = self._start_codon_lost()
        self._cache["start_lost"] = lost
        return lost

    def vep_view(self) -> Codons:
        """This change as VEP 116 reads it: its own predicates, none of the MT start rules."""
        if self.vep or self.table == 1:
            return self
        if "_vep_view" not in self.__dict__:
            view = copy.copy(self)
            view._cache = {}
            view.vep = True
            self.__dict__["_vep_view"] = view
        return self.__dict__["_vep_view"]

    def vep_start_lost(self) -> bool:
        """VEP 116's own ``start_lost``, without the mitochondrial start rules."""
        return self.vep_view().start_lost()

    def _start_codon_lost(self) -> bool:
        """VEP's start_lost tests, once the start codon is overlapped."""
        if self._ins_del_start_altered() and not (
            self.inframe_insertion() or self.inframe_deletion()
        ):
            return True
        if self._inv_start_altered():
            return True
        peps = self.peptides
        if peps is None:
            return False
        ref, alt = peps
        if not ref or not alt or alt == "X":
            return False
        return self.translation_start == 1 and not alt.endswith(ref) and not alt.startswith(ref)

    def start_retained(self) -> bool:
        """VEP's ``start_retained_variant``: the start codon is touched and still ATG.

        On the mitochondrial code: codon 1's bases changed and it is still a
        start codon of that code (an indel too); a change that leaves codon 1
        as it was gets neither start term.
        """
        if not self._overlaps_start_codon():
            return False
        if self.table != 1 and not self.vep and self.unambiguous and not self.snp:
            # Codon 1 changed and still a start of the code, or, as on the
            # nuclear code, the old start kept whole (an insertion before it)
            codon = self.edited_codon_one()
            if codon is None or codon == self.cds[:3]:
                return False
            return codon in self.starts or not self._ins_del_start_altered()
        if self.snp:
            return not self._snp_start_altered()
        return not self._ins_del_start_altered()

    # Stop codon ---------------------------------------------------------

    def partial_codon(self) -> bool:
        """VEP's ``partial_codon``: the change is in an incomplete last codon."""
        ts = self.translation_start
        if ts is None:
            return False
        last = self.cds_length - (ts * 3 - 3)
        return 0 < last < 3

    def _partial(self) -> bool:
        """``partial_codon`` where VEP uses it to stop reading."""
        return self.partial_codon()

    def _overlaps_stop_codon(self) -> bool:
        s, e = self.cdna_start, self.cdna_end
        if not s or not e:
            return False
        end = self.cds_cdna_start + len(self.cds) - 1
        return overlap(s, e, end - 2, end)

    def _overlaps_stop_codon_cil(self) -> bool:
        """The stop-codon overlap with an insertion's length counted (VEP's ``_cil``).

        On the poly-A view (``polya``) the stop codon is the completed one, the
        view's last three CDS bases, measured in CDS positions as on a complete
        stop codon: the real CDS's last three bases there include the last whole
        codon's own, which are not the stop's.
        """
        if self.completed:
            s, e = self.cds_start, self.cds_end
            if s is None or e is None:
                return False
            if self.insertion and self.new and set(self.new) <= _DNA | {"N"}:
                s += len(self.new)
            return overlap(s, e, self.cds_length - 2, self.cds_length)
        t = self.t
        v_start, v_end = self._genomic
        if self.insertion and self.new and set(self.new) <= _DNA | {"N"}:
            v_start = v_start + len(self.new) if t.strand > 0 else v_start - len(self.new)
        cs, ce = t.cds_start, t.cds_end
        assert cs is not None and ce is not None
        if t.strand > 0:
            return overlap(v_start, v_end, ce - 2, ce)
        return overlap(v_start, v_end, cs, cs + 2)

    def _stop_altered(self, overlaps: bool) -> bool:
        if not self.unambiguous or not overlaps or not self.length_changed:
            return False
        s, e, c = self.cdna_start, self.cdna_end, self.cds_start
        if not s or not e or not c:
            return False
        seq = self.cds + self.utr3
        seq = seq[: c - 1] + self.new + seq[c - 1 + (e - s + 1) :]
        if len(seq) < len(self.cds):
            return True
        codon = seq[len(self.cds) - 3 : len(self.cds)]
        return translate_codon(codon, self.table) != STOP

    def stop_lost(self) -> bool:
        """VEP's ``stop_lost``."""
        if self._partial():
            return False
        if "stop_lost" not in self._cache:
            peps = self.peptides
            if peps is not None and "X" not in peps[1]:
                ref, alt = peps
                self._cache["stop_lost"] = STOP not in alt and STOP in ref
            else:
                self._cache["stop_lost"] = self._stop_altered(self._overlaps_stop_codon())
        return self._cache["stop_lost"]

    def stop_retained(self) -> bool:
        """VEP's ``stop_retained``."""
        if self._partial() or self.stop_lost():
            return False
        if "stop_retained" not in self._cache:
            self._cache["stop_retained"] = False
            alt = self.peptides[1] if self.peptides is not None else None
            if alt and "X" not in alt:
                self._cache["stop_retained"] = self._ref_eq_alt_sequence()
            else:
                self._cache["stop_retained"] = (
                    self.length_changed
                    and self._overlaps_stop_codon_cil()
                    and not self._stop_altered(self._overlaps_stop_codon_cil())
                )
        return self._cache["stop_retained"]

    def _ref_eq_alt_sequence(self) -> bool:
        peps = self.peptides
        if peps is None:
            return False
        ref_pep, alt_pep = peps
        if ref_pep == "X" and alt_pep == "X":
            return False
        ref_seq = self.reference_protein
        ts, te = self.translation_start, self.translation_end
        assert ts is not None and te is not None
        if ts > len(ref_seq) and alt_pep.startswith(STOP):
            return True
        mut = ref_seq[: ts - 1] + alt_pep + ref_seq[ts - 1 + max(te - ts + 1, 0) :]
        head = mut[: len(ref_seq)]
        tail = mut[len(ref_seq) :] if len(ref_seq) < len(mut) else None
        if ref_seq == head and tail is not None and tail.startswith(STOP):
            return True
        return STOP in ref_pep and ref_pep.find(STOP) == alt_pep.find(STOP)

    @cached_property
    def reference_protein(self) -> str:
        """The translation without its stop, as Ensembl's ``translate`` gives it."""
        whole = len(self.cds) // 3 * 3
        out = []
        for i in range(0, whole, 3):
            aa = translate_codon(self.cds[i : i + 3], self.table) or "X"
            if aa == STOP and (i // 3 + 1) in self.t.selenocysteine:
                aa = "U"
            out.append(aa)
        protein = "".join(out)
        return protein[:-1] if protein.endswith(STOP) else protein

    def stop_gained(self) -> bool:
        """VEP's ``stop_gained``."""
        if "stop_gained" not in self._cache:
            self._cache["stop_gained"] = False
            if self.stop_retained() or self.stop_lost():
                return False
            peps = self.peptides
            if peps is None:
                return False
            ref, alt = peps
            self._cache["stop_gained"] = STOP in alt and STOP not in ref
        return self._cache["stop_gained"]

    # Length and content -------------------------------------------------

    def frameshift(self) -> bool:
        """VEP's ``frameshift``."""
        if self._partial() or self.stop_retained():
            return False
        if self.cds_start is None or self.cds_end is None:
            return False
        peps = self.peptides
        if peps is not None and peps[0].startswith(STOP):
            return False
        var_len = self.cds_end - self.cds_start + 1
        return abs(len(self.new) - var_len) % 3 != 0

    def inframe_insertion(self) -> bool:
        """VEP's ``inframe_insertion``."""
        if not self.alt_length > self.ref_length:
            return False
        codons = self.codon_alleles()
        if self.start_lost() or codons is None:
            return False
        ref_codon, alt_codon = codons
        if not len(alt_codon) > len(ref_codon):
            return False
        peps = self.peptides
        if peps is None:
            return False
        ref, alt = peps
        if self.start_retained() and alt.endswith(ref):
            return False
        if ref == STOP and alt == STOP:
            return False
        alt = re.sub(r"\*.+", "*", alt, count=1)
        return alt.startswith(ref) or alt.endswith(ref)

    def inframe_deletion(self) -> bool:
        """VEP's ``inframe_deletion``."""
        if not self.ref_length > self.alt_length or self._partial():
            return False
        codons = self.codon_alleles()
        if codons is None:
            return False
        ref_codon, alt_codon = codons
        if not len(alt_codon) < len(ref_codon):
            return False
        if self.peptides is not None and self.peptides[0] == STOP:
            return False
        if ref_codon.startswith(alt_codon) or ref_codon.endswith(alt_codon):
            return True
        while ref_codon and alt_codon and ref_codon[0] == alt_codon[0]:
            ref_codon, alt_codon = ref_codon[1:], alt_codon[1:]
        while ref_codon and alt_codon and ref_codon[-1] == alt_codon[-1]:
            ref_codon, alt_codon = ref_codon[:-1], alt_codon[:-1]
        return not alt_codon and len(ref_codon) % 3 == 0

    def missense(self) -> bool:
        """VEP's ``missense_variant``."""
        if self.length_changed:
            return False
        peps = self.peptides
        if peps is None:
            return False
        if (
            self.start_lost()
            or self.stop_lost()
            or self.stop_gained()
            or self._partial()
            or self.stop_retained()
        ):
            return False
        ref, alt = peps
        return ref != alt and len(ref) == len(alt)

    def protein_altering(self) -> bool:
        """VEP's ``protein_altering_variant``."""
        peps = self.peptides
        if peps is None:
            return False
        ref, alt = peps
        if len(alt) == len(ref):
            return False
        if ref.startswith(STOP) or alt.startswith(STOP):
            return False
        if alt.startswith(ref) or alt.endswith(ref):
            return False
        return not (self.inframe_deletion() or self.start_lost() or self.frameshift())

    def synonymous(self) -> bool:
        """VEP's ``synonymous_variant``."""
        peps = self.peptides
        if peps is None or not peps[0]:
            return False
        ref, alt = peps
        return (
            alt == ref
            and not self.stop_retained()
            and not self.start_retained()
            and "X" not in alt
            and "X" not in ref
        )

    def coding_unknown(self) -> bool:
        """VEP's ``coding_unknown`` (coding_sequence_variant): no better coding term."""
        peps = self.peptides
        unknown = (
            not self.alt_peptide
            or peps is None
            or "X" in (self.alt_peptide or "")
            or "X" in peps[0]
        )
        return unknown and not (
            self.frameshift()
            or self.inframe_deletion()
            or self.protein_altering()
            or self.start_retained()
            or self.start_lost()
            or self.stop_retained()
            or self.stop_lost()
        )

    # The mitochondrial partial stops -------------------------------------

    def _partial_codon_unless_completed(self) -> bool:
        return self.partial_codon() and not self._partial_stop()

    def _partial_stop(self) -> bool:
        return "incomplete_stop" in self.t.flags and self.cds_length % 3 != 0

    def alters_partial_codon(self) -> bool:
        """Whether the change alters a base of a polyadenylation-completed partial stop.

        It does when it substitutes or deletes one of the partial codon's bases,
        or inserts between two of them; an unchanged base it spans (padding)
        does not count. A change whose CDS end is not mapped (it runs past the
        gene) never does.
        """
        if not self._partial_stop():
            return False
        s, e = self.cds_start, self.cds_end
        if s is None or e is None:
            return False
        first = self.cds_length // 3 * 3 + 1  # the partial codon's first base
        if self.insertion:  # inserted between e and s == e + 1
            return first <= e and s <= self.cds_length
        if self.ref_length == self.alt_length:
            changed = [s + k for k in range(e - s + 1) if self.old[k] != self.new[k]]
        else:
            changed = list(range(s, e + 1))
        return any(x >= first for x in changed)

    def boundary_insertion(self) -> bool:
        """Whether the change inserts between the last whole codon and a partial stop."""
        if not self._partial_stop() or not self.insertion:
            return False
        return self.cds_end == self.cds_length // 3 * 3

    def last_codon_indel(self) -> bool:
        """Whether an indel lies in the last whole codon before a partial stop, altering none.

        Its own reading runs into the partial codon, which VEP reads as a
        partial peptide; its terms are read on the poly-A view (``polya``).
        """
        if not self._partial_stop() or self.ref_length == self.alt_length:
            return False
        s, e = self.cds_start, self.cds_end
        if s is None or e is None or self.alters_partial_codon() or self.boundary_insertion():
            return False
        last = self.cds_length // 3 * 3  # the last whole codon is last - 2 .. last
        if self.insertion:
            return last - 2 <= e < last
        return last - 2 <= s and e <= last

    def polya(self) -> Codons | None:
        """The coding view with the partial stop completed by a poly-A tail, where it applies.

        It applies to any change whose codons reach the CDS's last three bases
        (the partial codon and the base before it, which VEP reads as the stop
        codon): one that alters the partial codon, an insertion before it, an
        indel within the last whole codon, and any other change whose last
        changed codon is the last whole one. The CDS is completed with As and
        followed by As,
        so the ordinary predicates read the edited sequence's own last codon.
        Only the coding terms (and a boundary insertion's HGVSp) read it: the
        transcript, positions, HGVSc, shift and windows keep the real sequence.
        """
        if not (
            self.alters_partial_codon()
            or self.boundary_insertion()
            or self.last_codon_indel()
            or self._reaches_completed_stop()
        ):
            return None
        view = copy.copy(self)
        for name, value in type(self).__dict__.items():
            if isinstance(value, cached_property):
                view.__dict__.pop(name, None)
        view.cds = self.cds + "A" * (3 - self.cds_length % 3)
        view.cds_length = len(view.cds)
        view.utr3 = "A" * 60
        view.completed = True
        view._cache = {}
        return view

    def _reaches_completed_stop(self) -> bool:
        """Whether a change's codons reach a polyadenylation-completed CDS's last three bases."""
        if not self._partial_stop():
            return False
        s, e = self.cds_start, self.cds_end
        if s is None or e is None:
            return False
        last = max(s, e)  # an insertion goes between e and s
        return (last - 1) // 3 * 3 + 3 >= self.cds_length - 2

    def moved_insertion(self, start: int, inserted: str) -> Codons:
        """This insertion placed before CDS position ``start`` with ``inserted`` (a 3' shift)."""
        view = copy.copy(self)
        for name, value in type(self).__dict__.items():
            if isinstance(value, cached_property):
                view.__dict__.pop(name, None)
        view.cds_start, view.cds_end, view.new = start, start - 1, inserted
        view.translation_start = (start + 2) // 3
        view.translation_end = (start + 1) // 3
        view._cache = {}
        return view

    def terms(self) -> set[str]:
        """The coding terms, each by its VEP predicate and VEP's per-type gates.

        At a mitochondrial partial stop (``polya``) they are read on the
        poly-A view; a change that alters the partial codon also gets
        incomplete_terminal_codon_variant.
        """
        if self.alters_partial_codon():
            return self._completed_terms()
        view = self.polya()
        if view is not None:
            # an insertion just before the partial stop, or an indel within the
            # last whole codon: the ordinary terms on the poly-A view, no marker
            return view._ordinary_terms()
        return self._ordinary_terms()

    def completed_stop_terms(self) -> set[str] | None:
        """The terms of a change that alters a partial stop (``_completed_terms``), else None."""
        return self._completed_terms() if self.alters_partial_codon() else None

    def _completed_terms(self) -> set[str]:
        """The terms of a change that alters a partial stop, read on the edited sequence.

        Both the reference and the edited CDS are completed at their own
        remainders with As and followed by a poly-A tail, then translated: the
        stop is gained (a stop before the old stop's place, moved by an
        in-frame length change), retained (at that place) or lost (none). A
        frameshift is frameshift_variant unless the stop is retained or the
        changed reference peptide starts at the stop codon; an in-frame length
        change is inframe_deletion or inframe_insertion; a same-length change of
        a residue before a kept stop is missense_variant, and a length change
        that keeps the stop but replaces residues protein_altering_variant (one
        that only deletes or inserts whole residues is not). A frameshift whose
        protein stops before the old stop is stop_gained. Each is beside
        incomplete_terminal_codon_variant.
        """
        s, e = self.cds_start, self.cds_end
        assert s is not None and e is not None
        edited = self.cds[: s - 1] + self.new + self.cds[e:]
        ref_p, alt_p = _poly_a_protein(self.cds, self.table), _poly_a_protein(edited, self.table)
        delta = len(edited) - self.cds_length
        frameshift = delta % 3 != 0
        ref_stop = ref_p.index(STOP)
        if STOP not in alt_p:
            stop = "lost"
        elif alt_p == ref_p:
            stop = "retained"  # the same protein: a stop re-formed at the old stop's place
        elif alt_p.index(STOP) == ref_stop + (0 if frameshift else delta // 3):
            stop = "retained"
        elif frameshift and alt_p.index(STOP) > ref_stop:
            # A frameshift whose protein stops after the old stop: the ordinary
            # terms on the completed sequence, as on a complete stop codon of
            # this code (stop_lost, beside inframe_insertion where VEP's
            # predicate reads one), with the marker.
            view = self.polya()
            assert view is not None
            return view._ordinary_terms() | {"incomplete_terminal_codon_variant"}
        elif frameshift:
            # a frameshift whose protein stops before the old stop gains a stop
            stop = "gained"
        else:
            stop = "gained" if alt_p.index(STOP) < ref_stop + delta // 3 else "lost"
        found = {"incomplete_terminal_codon_variant"}
        if stop:
            found.add(
                {
                    "lost": "stop_lost",
                    "gained": "stop_gained",
                    "retained": "stop_retained_variant",
                }[stop]
            )
        partial_first = self.cds_length // 3 * 3
        if (
            stop == "retained"
            and delta
            and not _whole_residues_only(ref_p[:ref_stop], alt_p[: alt_p.index(STOP)])
        ):
            # a length change before a kept stop that replaces residues; deleting or
            # inserting whole residues alone is inframe_deletion or inframe_insertion
            found.add("protein_altering_variant")
        if frameshift:
            if stop != "retained" and (s - 1) // 3 * 3 < partial_first:
                found.add("frameshift_variant")
        elif delta:
            found.add(_inframe_term(ref_p, alt_p, s, e, delta))
        elif stop != "lost" and alt_p[:-1] != ref_p[: len(alt_p) - 1]:
            found.add("missense_variant")
        return found

    def vep_terms(self) -> set[str]:
        """The terms VEP's own predicates give on the real sequence (no poly-A view).

        VEP reads incomplete_terminal_codon_variant from the real partial codon,
        so here the marker is VEP's own predicate, not the completed-stop form
        the product's terms use.
        """
        return self.vep_view()._ordinary_terms(vep_marker=True)

    def _ordinary_terms(self, vep_marker: bool = False) -> set[str]:
        found = set()
        checks = [
            ("stop_gained", self.stop_gained),
            ("stop_lost", self.stop_lost),
            ("start_lost", self.start_lost),
            ("missense_variant", self.missense),
            ("protein_altering_variant", self.protein_altering),
            # At a polyadenylation-completed stop the marker is given only where a
            # partial-codon base is altered (``_completed_terms``), never for padding.
            (
                "incomplete_terminal_codon_variant",
                self.partial_codon if vep_marker else self._partial_codon_unless_completed,
            ),
            ("start_retained_variant", self.start_retained),
            ("stop_retained_variant", self.stop_retained),
            ("synonymous_variant", self.synonymous),
            ("coding_sequence_variant", self.coding_unknown),
        ]
        if not self.snp:
            checks.insert(1, ("frameshift_variant", self.frameshift))
        if self.alt_length > self.ref_length:
            checks.append(("inframe_insertion", self.inframe_insertion))
        if self.ref_length > self.alt_length:
            checks.append(("inframe_deletion", self.inframe_deletion))
        for term, predicate in checks:
            if predicate():
                found.add(term)
        return found

    # Display ------------------------------------------------------------

    def amino_acids(self) -> str:
        """VEP's ``Amino_acids`` (``pep_allele_string``)."""
        ref, alt = self.ref_peptide, self.alt_peptide
        if not ref or not alt:
            return ""
        return f"{ref}/{alt}" if ref != alt else alt

    def codons(self) -> str:
        """VEP's ``Codons``: lower case, the changed bases upper case; an empty allele is ``-``."""
        pair = self._codon_pair
        if pair is None:
            return ""
        s = self.cds_start
        assert s is not None
        position = (s - 1) % 3

        def shown(codon: str, allele: str) -> str:
            out = codon.lower()
            if allele and codon != "-":
                out = (
                    out[:position]
                    + out[position : position + len(allele)].upper()
                    + out[position + len(allele) :]
                )
            return out

        return f"{shown(pair[0], self.old)}/{shown(pair[1], self.new)}"
