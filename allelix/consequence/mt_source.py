# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The mitochondrial transcripts, read from Ensembl 116's MT GFF3 (build time).

Ensembl's ``Homo_sapiens.GRCh38.116.chromosome.MT.gff3.gz`` holds the
rCRS's 37 genes, one transcript each: 13 protein-coding (``mRNA`` with one
``CDS``), 22 tRNA and 2 rRNA. ``read_mt_gff3`` turns them into
``model.Transcript`` rows on the vertebrate mitochondrial code, and
``check_mt`` checks them against the MT sequence before a cache is written:

- the sequence is the rCRS's 16,569 bases;
- each CDS starts with a table-2 start codon, has no stop before its last
  codon, and ends in a stop, whole or completed with As by
  polyadenylation. A CDS whose length is not a whole number of codons is
  flagged ``incomplete_stop``.

The genes overlap: MT-ATP8 with MT-ATP6, MT-ND4L with MT-ND4 (each in its
own frame), and MT-ATP6 with MT-CO3 by one base. Each is its own
transcript, so a change there gets one entry per gene. MT-ND6 and eight of
the tRNAs are on the minus strand.
"""

from __future__ import annotations

import re
import urllib.parse
from dataclasses import replace

from allelix.consequence.codons import START_CODONS, STOP, VERTEBRATE_MITOCHONDRIAL, translate
from allelix.consequence.model import Exon, Transcript

RCRS_LENGTH = 16569
TRANSCRIPT_SET = "Ensembl 116 MT"
GFF3_NAME = "Homo_sapiens.GRCh38.116.chromosome.MT.gff3.gz"
GFF3_URL = "https://ftp.ensembl.org/pub/release-116/gff3/homo_sapiens/" + GFF3_NAME
# Pinned on 2026-11-19: Ensembl's CHECKSUMS line (BSD sum) and the file's SHA-256.
GFF3_BSD_SUM = "10504 4"
GFF3_SHA256 = "483cb47af5b9ee945b29c6ed2f794cc3625b87a125f73fdf0fdd1b9e47d663f3"

_TRANSCRIPT_TYPES = {"mRNA", "tRNA", "rRNA"}
_HGNC = re.compile(r"Acc:(HGNC:\d+)")


class MtSourceError(ValueError):
    """The MT annotation or sequence is not what the cache needs."""


def _attributes(column: str) -> dict[str, str]:
    out = {}
    for item in column.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            out[key] = urllib.parse.unquote(value)
    return out


def _versioned(stable_id: str, attrs: dict[str, str]) -> str:
    version = attrs.get("version", "")
    return f"{stable_id}.{version}" if version else stable_id


def read_mt_gff3(lines: list[str]) -> list[Transcript]:
    """The MT transcripts of an Ensembl GFF3, by position, before the sequence checks.

    Raises MtSourceError for a feature on another sequence, a transcript
    without exons, or a protein-coding transcript without exactly one CDS.
    """
    genes: dict[str, dict[str, str]] = {}
    transcripts: dict[str, tuple[str, int, int, str, dict[str, str]]] = {}
    exons: dict[str, list[tuple[int, int, int]]] = {}
    cds: dict[str, list[tuple[int, int, dict[str, str]]]] = {}
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) != 9:
            raise MtSourceError(f"not a GFF3 feature line: {line[:60]!r}")
        seqid, _source, kind, start, end, _score, strand, _phase, column = cols
        if kind in {"chromosome", "biological_region"}:
            continue
        if seqid != "MT":
            raise MtSourceError(f"a feature on {seqid!r}, not MT")
        attrs = _attributes(column)
        lo, hi = int(start), int(end)
        if kind in {"gene", "ncRNA_gene"}:
            genes[attrs["ID"]] = attrs
        elif kind in _TRANSCRIPT_TYPES:
            transcripts[attrs["ID"]] = (kind, lo, hi, strand, attrs)
        elif kind == "exon":
            rank = int(attrs.get("rank", "0"))
            exons.setdefault(attrs["Parent"], []).append((rank, lo, hi))
        elif kind == "CDS":
            cds.setdefault(attrs["Parent"], []).append((lo, hi, attrs))
    out = []
    for tid, (kind, _lo, _hi, strand, attrs) in transcripts.items():
        gene = genes.get(attrs.get("Parent", ""))
        if gene is None:
            raise MtSourceError(f"{tid}: no gene")
        rows = sorted(exons.get(tid, []))
        if not rows:
            raise MtSourceError(f"{tid}: no exons")
        coding = kind == "mRNA"
        parts = cds.get(tid, [])
        if coding != bool(parts) or len(parts) > 1:
            raise MtSourceError(f"{tid}: {len(parts)} CDS features for a {kind}")
        hgnc = _HGNC.search(gene.get("description", ""))
        transcript = Transcript(
            transcript=_versioned(attrs["transcript_id"], attrs),
            gene_id=_versioned(gene["gene_id"], gene),
            symbol=gene.get("Name", ""),
            chrom="MT",
            strand=1 if strand == "+" else -1,
            exons=tuple(Exon(i, lo, hi) for i, (_rank, lo, hi) in enumerate(rows, 1)),
            cds_start=parts[0][0] if parts else None,
            cds_end=parts[0][1] if parts else None,
            hgnc_id=hgnc.group(1) if hgnc else "",
            protein=_versioned(parts[0][2]["protein_id"], parts[0][2]) if parts else "",
            mane_status="none",
            transcript_set=TRANSCRIPT_SET,
            biotype=attrs.get("biotype", ""),
            codon_table=VERTEBRATE_MITOCHONDRIAL,
        )
        out.append(transcript)
    return sorted(out, key=lambda t: (t.tx_start, t.transcript))


class _Sequence:
    def __init__(self, seq: str) -> None:
        self.seq = seq

    def sequence(self, chrom: str, start: int, end: int) -> str:
        return self.seq[start - 1 : end]


def check_mt(transcripts: list[Transcript], sequence: str) -> list[Transcript]:
    """The transcripts checked against the MT sequence, incomplete stops flagged.

    Raises MtSourceError when the sequence is not 16,569 bases, or a CDS
    lacks a table-2 start, holds an early stop or does not end in a stop.
    """
    sequence = sequence.upper()
    if len(sequence) != RCRS_LENGTH:
        raise MtSourceError(f"MT is {len(sequence)} bases, not the rCRS's {RCRS_LENGTH}")
    reference = _Sequence(sequence)
    out = []
    for t in transcripts:
        if not t.coding:
            out.append(t)
            continue
        cds = t.cds(reference)
        incomplete = len(cds) % 3 != 0
        whole = cds + "A" * (-len(cds) % 3)
        protein = translate(whole, VERTEBRATE_MITOCHONDRIAL)
        name = f"{t.symbol} ({t.transcript})"
        if cds[:3] not in START_CODONS[VERTEBRATE_MITOCHONDRIAL]:
            raise MtSourceError(f"{name}: codon 1 is {cds[:3]}, not a table-2 start")
        if protein is None or not protein.endswith(STOP) or STOP in protein[:-1]:
            raise MtSourceError(f"{name}: the CDS does not end in its only stop")
        if incomplete:
            t = replace(t, flags=t.flags | {"incomplete_stop"})
        out.append(t)
    return out
