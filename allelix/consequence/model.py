# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The transcript model the consequence caller reads.

Coordinates are 1-based and inclusive, on the forward strand, as in VCF and
GTF. Exons are held in transcript order: exon 1 is the 5'-most in the
transcript's own orientation, so on the minus strand it is the one with the
highest coordinates. Positions within a transcript (cDNA, CDS, intron
offsets) are counted in its orientation, as HGVS and VEP count them.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Protocol

from allelix.consequence.codons import STANDARD, complement


@dataclass(frozen=True)
class Change:
    """One ALT as VEP holds it: ``ref`` replaced by ``alt`` from ``start`` (forward strand).

    The span is VEP's: ``start`` to ``end`` inclusive, and an insertion
    (``ref`` empty) goes between ``end`` and ``start``, so ``end ==
    start - 1``. A deletion has ``alt`` empty. The alleles are VEP's, from
    its VCF reading (``caller.vep_alleles``): only a shared first base is
    dropped, so an MNV keeps its unchanged bases; a one-ALT record whose REF
    and ALT differ in length is minimised (``caller.vep_minimised``).
    """

    start: int
    ref: str
    alt: str

    @property
    def end(self) -> int:
        """The last REF base; ``start - 1`` for an insertion."""
        return self.start + len(self.ref) - 1

    @property
    def insertion(self) -> bool:
        """Whether nothing is replaced (REF empty)."""
        return not self.ref

    @property
    def low(self) -> int:
        """The lower of ``start`` and ``end`` (an insertion's left flank)."""
        return min(self.start, self.end)

    @property
    def high(self) -> int:
        """The higher of ``start`` and ``end`` (an insertion's right flank)."""
        return max(self.start, self.end)

    def regions(self) -> list[tuple[int, int]]:
        """VEP's ``_get_differing_regions``: the spans where REF and ALT differ.

        Where both alleles are longer than one base, the differing positions
        (the shorter allele padded at its end) joined into runs; otherwise
        the whole REF span.
        """
        if len(self.ref) > 1 and len(self.alt) > 1:
            width = max(len(self.ref), len(self.alt))
            ref, alt = self.ref.ljust(width, "\0"), self.alt.ljust(width, "\0")
            out: list[tuple[int, int]] = []
            for i in (i for i in range(width) if ref[i] != alt[i]):
                if out and out[-1][1] == self.start + i - 1:
                    out[-1] = (out[-1][0], self.start + i)
                else:
                    out.append((self.start + i, self.start + i))
            return out
        return [(self.start, self.end)]


def overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    """VEP's overlap test, inclusive; an insertion's span overlaps only where both flanks do."""
    return a_end >= b_start and a_start <= b_end


class Reference(Protocol):
    """The forward-strand reference sequence the caller may read."""

    def sequence(self, chrom: str, start: int, end: int) -> str:
        """Bases ``start``..``end`` (inclusive, upper case); ``N`` where none is held."""
        ...


@dataclass(frozen=True)
class Exon:
    """One exon: its number in transcript order and its genomic span."""

    number: int
    start: int
    end: int

    @property
    def length(self) -> int:
        """The exon's length in bases."""
        return self.end - self.start + 1


@dataclass(frozen=True)
class Transcript:
    """One MANE (or Ensembl MT) transcript."""

    transcript: str  # ENST with version
    gene_id: str
    symbol: str
    chrom: str
    strand: int  # +1 or -1
    exons: tuple[Exon, ...]  # transcript order
    # Genomic span of the CDS (inclusive), including the stop codon; None for
    # a non-coding transcript.
    cds_start: int | None = None
    cds_end: int | None = None
    refseq: str = ""
    hgnc_id: str = ""
    protein: str = ""  # ENSP with version, "" for non-coding
    mane_status: str = "MANE_Select"  # MANE_Select, MANE_Plus_Clinical, or none (MT)
    transcript_set: str = "MANE v1.5"
    biotype: str = "protein_coding"
    codon_table: int = STANDARD
    flags: frozenset[str] = frozenset()
    # Protein positions read as selenocysteine (a TGA there is Sec, not a stop).
    selenocysteine: frozenset[int] = field(default_factory=frozenset)

    @property
    def tx_start(self) -> int:
        """The transcript's lowest genomic position."""
        return min(e.start for e in self.exons)

    @property
    def tx_end(self) -> int:
        """The transcript's highest genomic position."""
        return max(e.end for e in self.exons)

    @property
    def coding(self) -> bool:
        """Whether the transcript has a CDS."""
        return self.cds_start is not None and self.cds_end is not None

    def exon_number(self, position: int) -> int | None:
        """The exon holding a genomic position, or None."""
        for exon in self.exons:
            if exon.start <= position <= exon.end:
                return exon.number
        return None

    def cdna(self, position: int) -> int | None:
        """A genomic position's cDNA position (1-based, transcript order); None off the exons."""
        done = 0
        for exon in self.exons:
            if exon.start <= position <= exon.end:
                inside = position - exon.start if self.strand > 0 else exon.end - position
                return done + inside + 1
            done += exon.length
        return None

    def genomic(self, cdna: int) -> int | None:
        """The genomic position of a cDNA position, or None outside the transcript."""
        done = 0
        for exon in self.exons:
            if done < cdna <= done + exon.length:
                inside = cdna - done - 1
                return exon.start + inside if self.strand > 0 else exon.end - inside
            done += exon.length
        return None

    def introns(self) -> list[tuple[int, int, int]]:
        """Each intron as (genomic start, genomic end, number in transcript order), by position."""
        ordered = sorted(self.exons, key=lambda e: e.start)
        return [
            (left.end + 1, right.start - 1, min(left.number, right.number))
            for left, right in itertools.pairwise(ordered)
            if left.end + 1 <= right.start - 1
        ]

    def cds_position(self, position: int) -> int | None:
        """A genomic position's CDS position (1-based, stop included), or None outside the CDS."""
        c, start, end = self.cdna(position), self.cds_cdna_start, self.cds_cdna_end
        if c is None or start is None or end is None or not start <= c <= end:
            return None
        return c - start + 1

    @property
    def cdna_length(self) -> int:
        """The spliced transcript's length."""
        return sum(e.length for e in self.exons)

    @property
    def cds_cdna_start(self) -> int | None:
        """The cDNA position of the CDS's first base (its 5' end in transcript orientation)."""
        if not self.coding:
            return None
        first = self.cds_start if self.strand > 0 else self.cds_end
        return self.cdna(first)  # type: ignore[arg-type]

    @property
    def cds_cdna_end(self) -> int | None:
        """The cDNA position of the CDS's last base."""
        if not self.coding:
            return None
        last = self.cds_end if self.strand > 0 else self.cds_start
        return self.cdna(last)  # type: ignore[arg-type]

    def spliced(self, reference: Reference) -> str:
        """The transcript's spliced sequence in its own orientation."""
        parts = [reference.sequence(self.chrom, e.start, e.end) for e in self.exons]
        if self.strand > 0:
            return "".join(parts)
        return "".join(complement(p) for p in parts)

    def cds(self, reference: Reference) -> str:
        """The CDS, stop codon included, in transcript orientation; "" if non-coding."""
        start, end = self.cds_cdna_start, self.cds_cdna_end
        if start is None or end is None:
            return ""
        return self.spliced(reference)[start - 1 : end]
