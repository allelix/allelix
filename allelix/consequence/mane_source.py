# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The MANE v1.5 transcripts, read from MANE's files and checked (build time).

MANE's ``ensembl_genomic.gtf`` gives each transcript's exons, CDS, stop
codon and selenocysteine positions on GRCh38; its ``summary.txt`` gives the
RefSeq accession, the ENSP, the HGNC ID and the MANE status. ``mane_transcripts``
joins them into ``model.Transcript`` rows, leaving out the transcripts that
sit only on alt or patch scaffolds (a VCF on the primary assembly has no such
contig). ``translation_edits`` reads the edits Ensembl's translation makes
from MANE's protein FASTA, which the GTF does not carry: an initial Met at a
codon 1 other than ATG, selenocysteine at a TGA, and a CDS that ends with
the transcript and no stop (``cds_end_NF``). ``check_transcript`` compares
each one's spliced sequence and translation, cut from the reference, with
MANE's own RNA and protein FASTA: a transcript that fails is dropped and
counted.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

from allelix.consequence.codons import STANDARD, STOP, translate
from allelix.consequence.model import Exon, Reference, Transcript

if TYPE_CHECKING:
    from collections.abc import Iterable

TRANSCRIPT_SET = "MANE v1.5"
_STATUS = {"MANE Select": "MANE_Select", "MANE Plus Clinical": "MANE_Plus_Clinical"}


def chromosome(name: str) -> str:
    """A GTF or summary chromosome as Allelix names it: ``chr1`` is ``1``, ``chrM`` ``MT``."""
    name = name.removeprefix("chr")
    return "MT" if name in ("M", "MT") else name


def gtf_attributes(column: str) -> dict[str, list[str]]:
    """A GTF attribute column: each key's values, in order (``tag`` repeats)."""
    out: dict[str, list[str]] = {}
    for item in column.strip().rstrip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        key, _, value = item.partition(" ")
        out.setdefault(key, []).append(value.strip().strip('"'))
    return out


@dataclass
class _Parts:
    chrom: str = ""
    strand: int = 0
    gene_id: str = ""
    symbol: str = ""
    biotype: str = ""
    tags: set[str] = field(default_factory=set)
    # GENCODE lift37 only: how the transcript mapped from GRCh38 (``full_contig``, ...).
    remap_status: str = ""
    exons: list[tuple[int, int, int]] = field(default_factory=list)
    coding: list[tuple[int, int]] = field(default_factory=list)
    selenocysteine: list[int] = field(default_factory=list)


def read_gtf(lines: Iterable[str]) -> dict[str, _Parts]:
    """Each transcript of a GTF (versioned ENST) with its exons, CDS and stop codon spans."""
    parts: dict[str, _Parts] = {}
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) != 9:
            raise ValueError(f"not a GTF feature line: {line[:60]!r}")
        seqname, _source, kind, start, end, _score, strand, _frame, column = cols
        attrs = gtf_attributes(column)
        tid = attrs.get("transcript_id", [""])[0]
        if not tid:
            continue
        p = parts.setdefault(tid, _Parts())
        lo, hi = int(start), int(end)
        if kind == "transcript":
            p.chrom = chromosome(seqname)
            p.strand = 1 if strand == "+" else -1
            p.gene_id = attrs.get("gene_id", [""])[0]
            p.symbol = attrs.get("gene_name", [""])[0]
            biotype = attrs.get("transcript_type") or attrs.get("transcript_biotype") or [""]
            p.biotype = biotype[0]
            p.tags |= set(attrs.get("tag", []))
            p.remap_status = attrs.get("remap_status", [""])[0]
        elif kind == "exon":
            p.exons.append((int(attrs.get("exon_number", ["0"])[0]), lo, hi))
        elif kind in ("CDS", "stop_codon"):
            p.coding.append((lo, hi))
        elif kind == "Selenocysteine":
            p.selenocysteine.append(lo)
    return parts


@dataclass(frozen=True)
class SummaryRow:
    """One row of MANE's summary: the IDs MANE pairs, and where."""

    gene_id: str
    hgnc_id: str
    symbol: str
    refseq: str
    refseq_protein: str
    transcript: str
    protein: str
    status: str
    chrom: str


def read_summary(lines: Iterable[str]) -> dict[str, SummaryRow]:
    """MANE's summary by versioned ENST."""
    out: dict[str, SummaryRow] = {}
    header: list[str] = []
    for line in lines:
        cols = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            header = [c.lstrip("#") for c in cols]
            continue
        if not header or not line.strip():
            continue
        row = dict(zip(header, cols, strict=False))
        out[row["Ensembl_nuc"]] = SummaryRow(
            gene_id=row["Ensembl_Gene"],
            hgnc_id=row["HGNC_ID"],
            symbol=row["symbol"],
            refseq=row["RefSeq_nuc"],
            refseq_protein=row["RefSeq_prot"],
            transcript=row["Ensembl_nuc"],
            protein=row["Ensembl_prot"],
            status=row["MANE_status"],
            chrom=row["GRCh38_chr"],
        )
    return out


def read_fasta(lines: Iterable[str]) -> dict[str, str]:
    """A FASTA's sequences by the first word of each header (a versioned ENST or ENSP)."""
    out: dict[str, list[str]] = {}
    current: list[str] | None = None
    for line in lines:
        if line.startswith(">"):
            current = out.setdefault(line[1:].split()[0], [])
        elif current is not None:
            current.append(line.strip().upper())
    return {k: "".join(v) for k, v in out.items()}


def mane_transcripts(
    gtf: dict[str, _Parts], summary: dict[str, SummaryRow]
) -> tuple[list[Transcript], Counter[str]]:
    """The MANE transcripts on the primary assembly, and the counts of those left out.

    Left out: a transcript only on an alt or patch scaffold (its summary
    chromosome is not an ``NC_`` accession), and one the GTF and the summary
    do not both hold.
    """
    checks: Counter[str] = Counter()
    out = []
    for tid, row in summary.items():
        status = _STATUS.get(row.status)
        if status is None:
            checks["status_unknown"] += 1
            continue
        if not row.chrom.startswith("NC_"):
            checks["alt_scaffold_only"] += 1
            continue
        p = gtf.get(tid)
        if p is None or not p.exons:
            checks["not_in_gtf"] += 1
            continue
        exons = tuple(Exon(n, lo, hi) for n, lo, hi in sorted(p.exons))
        cds = (min(lo for lo, _ in p.coding), max(hi for _, hi in p.coding)) if p.coding else None
        t = Transcript(
            transcript=tid,
            gene_id=row.gene_id,
            symbol=row.symbol or p.symbol,
            chrom=p.chrom,
            strand=p.strand,
            exons=exons,
            cds_start=cds[0] if cds else None,
            cds_end=cds[1] if cds else None,
            refseq=row.refseq,
            hgnc_id=row.hgnc_id,
            protein=row.protein if cds else "",
            mane_status=status,
            transcript_set=TRANSCRIPT_SET,
            biotype=p.biotype or ("protein_coding" if cds else "non_coding"),
            codon_table=STANDARD,
        )
        if p.selenocysteine:
            t = replace(
                t,
                flags=t.flags | {"selenocysteine"},
                selenocysteine=frozenset(_protein_position(t, g) for g in p.selenocysteine),
            )
        out.append(t)
        checks["kept_" + status] += 1
    return out, checks


def _protein_position(t: Transcript, g: int) -> int:
    """The protein position of a codon's first genomic base (in transcript orientation)."""
    position = t.cds_position(g)
    if position is None:
        raise ValueError(f"{t.transcript}: selenocysteine at {g} is outside the CDS")
    return (position + 2) // 3


def _ends_open(t: Transcript, cds: str) -> bool:
    """Whether the CDS is not whole codons and ends where the transcript does (3')."""
    end = t.cds_end == t.tx_end if t.strand > 0 else t.cds_start == t.tx_start
    return bool(len(cds) % 3) and end


def translation_edits(t: Transcript, reference: Reference, protein: dict[str, str]) -> Transcript:
    """``t`` with the edits its translation makes, read from MANE's protein for its ENSP.

    - ``initial_met``: on the standard code, codon 1 is not ATG and the
      protein reads Met there (Ensembl's initial-Met edit; MYC's CTG).
    - ``selenocysteine``: each protein position the protein reads as ``U``
      whose codon is TGA (MANE's GTF has no ``Selenocysteine`` rows).
    - ``cds_end_NF``: the CDS is not whole codons and ends with the
      transcript, so it has no stop to read.

    A transcript with no CDS, or no protein in ``protein``, is returned as
    it was; ``check_transcript`` then decides it.
    """
    seq = protein.get(t.protein)
    if not t.coding or not seq:
        return t
    cds = t.cds(reference)
    flags, sec = set(t.flags), set(t.selenocysteine)
    if t.codon_table == STANDARD and seq[0] == "M" and cds[:3] != "ATG":
        flags.add("initial_met")
    for i, amino in enumerate(seq):
        if amino == "U" and cds[3 * i : 3 * i + 3] == "TGA":
            sec.add(i + 1)
    if sec:
        flags.add("selenocysteine")
    if _ends_open(t, cds):
        flags.add("cds_end_NF")
    if flags == t.flags and sec == t.selenocysteine:
        return t
    return replace(t, flags=frozenset(flags), selenocysteine=frozenset(sec))


def check_transcript(
    t: Transcript, reference: Reference, rna: dict[str, str], protein: dict[str, str]
) -> str | None:
    """Why ``t`` fails its checks against MANE's own sequences, or None.

    Its spliced sequence must equal MANE's RNA for the ENST, and its CDS,
    translated, MANE's protein for the ENSP (stop excluded; ``U`` where the
    transcript reads selenocysteine, ``M`` at codon 1 where it is flagged
    ``initial_met``). A CDS flagged ``cds_end_NF`` has no stop: its whole
    codons are the protein.
    """
    expected = rna.get(t.transcript)
    if expected is None:
        return "no_rna"
    if t.spliced(reference) != expected:
        return "rna_differs"
    if not t.coding:
        return None
    cds = t.cds(reference)
    open_end = "cds_end_NF" in t.flags and _ends_open(t, cds)
    if len(cds) % 3 and not open_end:
        return "cds_not_whole_codons"
    amino = translate(cds[: len(cds) - len(cds) % 3], t.codon_table)
    if amino is None:
        return "cds_unreadable"
    chars = list(amino)
    for p in t.selenocysteine:
        if 0 < p <= len(chars) and chars[p - 1] == STOP:
            chars[p - 1] = "U"
    if chars and "initial_met" in t.flags:
        chars[0] = "M"
    amino = "".join(chars) + (STOP if open_end else "")
    if not amino.endswith(STOP) or STOP in amino[:-1]:
        return "stop_misplaced"
    if amino[:-1] != protein.get(t.protein):
        return "protein_differs"
    return None
