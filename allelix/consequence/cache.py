# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The transcript cache and the reference-sequence cache, written and read.

Two SQLite files per build (``databases.schema``): ``transcripts.<build>``
holds each transcript with its exons and the gene spans; ``transcript_windows
.<build>`` holds the reference sequence around each transcript's exons, 2-bit
packed. ``write_transcripts`` and ``write_windows`` fill them at build time
(``scripts/build_transcript_cache.py``), in a fixed order so the same inputs
give the same bytes. ``TranscriptCache`` reads them at run time: the
transcripts near a position, and a ``Reference`` over their windows.
"""

from __future__ import annotations

import bisect
import contextlib
import sqlite3
from typing import TYPE_CHECKING

from allelix.consequence.location import DISTANCE
from allelix.consequence.model import Exon, Transcript
from allelix.consequence.mt_source import RCRS_LENGTH

if TYPE_CHECKING:
    from collections.abc import Iterable
    from pathlib import Path

_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
_BASE = "ACGT"

# Allelix's chromosome order, for the fixed row order.
_CHROM_ORDER = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24, "MT": 25}


def pack(seq: str) -> tuple[bytes, str]:
    """Upper-case bases as 2 bits each (four a byte), with the runs of N listed apart.

    Returns the packed bytes and the N runs as ``start:length`` pairs
    (0-based), comma-separated; an N packs as A. Raises ValueError for any
    base other than A, C, G, T and N.
    """
    seq = seq.upper()
    out = bytearray((len(seq) + 3) // 4)
    runs: list[str] = []
    run_start = -1
    for i, base in enumerate(seq):
        if base == "N":
            if run_start < 0:
                run_start = i
            continue
        if run_start >= 0:
            runs.append(f"{run_start}:{i - run_start}")
            run_start = -1
        code = _CODE.get(base)
        if code is None:
            raise ValueError(f"not a base: {base!r} at {i}")
        out[i // 4] |= code << (6 - 2 * (i % 4))
    if run_start >= 0:
        runs.append(f"{run_start}:{len(seq) - run_start}")
    return bytes(out), ",".join(runs)


def unpack(data: bytes, length: int, n_runs: str) -> str:
    """The bases ``pack`` packed."""
    bases = [_BASE[(data[i // 4] >> (6 - 2 * (i % 4))) & 3] for i in range(length)]
    for run in filter(None, n_runs.split(",")):
        start, count = (int(x) for x in run.split(":"))
        bases[start : start + count] = ["N"] * count
    return "".join(bases)


def _order(t: Transcript) -> tuple[int, int, str]:
    return (_CHROM_ORDER.get(t.chrom, 99), t.tx_start, t.transcript)


def write_transcripts(conn: sqlite3.Connection, transcripts: Iterable[Transcript]) -> int:
    """Each transcript and its exons, in Allelix's chromosome order, then start, then ID."""
    count = 0
    for i, t in enumerate(sorted(transcripts, key=_order), 1):
        conn.execute(
            "INSERT INTO transcripts (id, transcript, refseq, gene_id, symbol, hgnc_id, chrom,"
            " strand, tx_start, tx_end, cds_start, cds_end, mane_status, transcript_set,"
            " biotype, codon_table, protein, flags, sec_positions)"
            " VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (
                i,
                t.transcript,
                t.refseq,
                t.gene_id,
                t.symbol,
                t.hgnc_id,
                t.chrom,
                t.strand,
                t.tx_start,
                t.tx_end,
                t.cds_start,
                t.cds_end,
                t.mane_status,
                t.transcript_set,
                t.biotype,
                t.codon_table if t.coding else None,
                t.protein or None,
                ",".join(sorted(t.flags)),
                ",".join(str(p) for p in sorted(t.selenocysteine)),
            ),
        )
        for exon in t.exons:
            cds = _exon_cds(t, exon)
            conn.execute(
                "INSERT INTO exons (transcript_id, number, start, end, cds_start, cds_end, phase)"
                " VALUES (?, ?, ?, ?, ?, ?, NULL)",
                (i, exon.number, exon.start, exon.end, *cds),
            )
        count += 1
    return count


def _exon_cds(t: Transcript, exon: Exon) -> tuple[int | None, int | None]:
    if not t.coding:
        return None, None
    assert t.cds_start is not None and t.cds_end is not None
    lo, hi = max(exon.start, t.cds_start), min(exon.end, t.cds_end)
    return (lo, hi) if lo <= hi else (None, None)


def write_dropped(conn: sqlite3.Connection, dropped: Iterable[tuple[str, str, str]]) -> int:
    """Write the left-out transcripts (transcript, symbol, reason), sorted; their number."""
    rows = sorted(dropped)
    conn.executemany(
        "INSERT INTO dropped_transcripts (transcript, symbol, reason) VALUES (?, ?, ?)", rows
    )
    return len(rows)


def write_windows(
    conn: sqlite3.Connection, transcripts: Iterable[Transcript], reference: object, flank: int
) -> int:
    """Each exon of each transcript plus ``flank`` bases each side, from ``reference``.

    ``reference`` has the ``model.Reference`` ``sequence`` method. An MT
    transcript's window is the whole chromosome, written once under each
    MT transcript's ID (its genes are packed, with no introns to skip).
    """
    count = 0
    for t in sorted(transcripts, key=_order):
        spans = sorted((e.start - flank, e.end + flank) for e in t.exons)
        merged: list[list[int]] = []
        for start, end in spans:
            start = max(start, 1)
            if merged and start <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        if t.chrom == "MT":
            # The rCRS whole: it is small, and its genes are packed tight.
            merged = [[1, RCRS_LENGTH]]
        for start, end in merged:
            seq = reference.sequence(t.chrom, start, end)  # type: ignore[attr-defined]
            data, runs = pack(seq)
            conn.execute(
                "INSERT INTO windows (transcript, start, end, seq, n_runs) VALUES (?, ?, ?, ?, ?)",
                (t.transcript, start, end, data, runs),
            )
            count += 1
    return count


class TranscriptCache:
    """The transcripts of one build, held in memory; their windows read on demand."""

    def __init__(self, transcripts_path: Path, windows_path: Path) -> None:
        """Load every transcript of ``transcripts_path``; ``windows_path`` is read later."""
        self._windows_path = windows_path
        self._by_chrom: dict[str, list[Transcript]] = {}
        self._starts: dict[str, list[int]] = {}
        self._longest: dict[str, int] = {}
        uri = f"file:{transcripts_path}?mode=ro"
        with contextlib.closing(sqlite3.connect(uri, uri=True)) as conn:
            exons: dict[int, list[Exon]] = {}
            for tid, number, start, end in conn.execute(
                "SELECT transcript_id, number, start, end FROM exons"
                " ORDER BY transcript_id, number"
            ):
                exons.setdefault(tid, []).append(Exon(number, start, end))
            for row in conn.execute(
                "SELECT id, transcript, refseq, gene_id, symbol, hgnc_id, chrom, strand,"
                " cds_start, cds_end, mane_status, transcript_set, biotype, codon_table,"
                " protein, flags, sec_positions FROM transcripts ORDER BY id"
            ):
                t = _transcript(row, tuple(exons.get(row[0], ())))
                self._by_chrom.setdefault(t.chrom, []).append(t)
        for chrom, items in self._by_chrom.items():
            items.sort(key=lambda t: (t.tx_start, t.transcript))
            self._starts[chrom] = [t.tx_start for t in items]
            self._longest[chrom] = max(t.tx_end - t.tx_start for t in items)
        self._windows: dict[str, list[tuple[int, int, str]]] = {}
        self._transcripts_path = transcripts_path
        # Each chromosome's gene spans, sorted by start, read on first use.
        self._genes: dict[str, tuple[list[int], list[int], int]] = {}

    def in_gene(self, chrom: str, start: int, end: int) -> bool:
        """Whether ``start``..``end`` overlaps a gene the cache spans (any biotype).

        Tells "no MANE transcript here" apart from "no gene here".
        """
        if chrom not in self._genes:
            uri = f"file:{self._transcripts_path}?mode=ro"
            with contextlib.closing(sqlite3.connect(uri, uri=True)) as conn:
                rows = conn.execute(
                    "SELECT start, end FROM gene_spans WHERE chrom = ? ORDER BY start, end",
                    (chrom,),
                ).fetchall()
            longest = max((e - s for s, e in rows), default=0)
            self._genes[chrom] = ([s for s, _ in rows], [e for _, e in rows], longest)
        starts, ends, longest = self._genes[chrom]
        first = bisect.bisect_left(starts, start - longest)
        last = bisect.bisect_right(starts, end)
        return any(ends[i] >= start for i in range(first, last))

    def near(self, chrom: str, start: int, end: int) -> list[Transcript]:
        """The transcripts within ``DISTANCE`` of ``start``..``end``, by position."""
        items = self._by_chrom.get(chrom)
        if not items:
            return []
        lo = start - DISTANCE - self._longest[chrom]
        first = bisect.bisect_left(self._starts[chrom], lo)
        last = bisect.bisect_right(self._starts[chrom], end + DISTANCE)
        return [
            t
            for t in items[first:last]
            if t.tx_start - DISTANCE <= end and t.tx_end + DISTANCE >= start
        ]

    def reference(self, transcripts: Iterable[Transcript]) -> _WindowReference:
        """A ``Reference`` over these transcripts' windows (``N`` where none is held)."""
        transcripts = list(transcripts)  # read twice below
        wanted = [t.transcript for t in transcripts if t.transcript not in self._windows]
        if wanted:
            uri = f"file:{self._windows_path}?mode=ro"
            with contextlib.closing(sqlite3.connect(uri, uri=True)) as conn:
                for tid in wanted:
                    self._windows[tid] = [
                        (start, end, unpack(seq, end - start + 1, runs))
                        for start, end, seq, runs in conn.execute(
                            "SELECT start, end, seq, n_runs FROM windows WHERE transcript = ?"
                            " ORDER BY start",
                            (tid,),
                        )
                    ]
        spans: dict[str, list[tuple[int, int, str]]] = {}
        for t in transcripts:
            spans.setdefault(t.chrom, []).extend(self._windows.get(t.transcript, ()))
        return _WindowReference(spans)


class _WindowReference:
    """The forward-strand bases the loaded windows hold, ``N`` elsewhere."""

    def __init__(self, spans: dict[str, list[tuple[int, int, str]]]) -> None:
        self._spans = {chrom: sorted(set(items)) for chrom, items in spans.items()}

    def covers(self, chrom: str, position: int) -> bool:
        """Whether a loaded window holds ``position`` (``N`` there is the genome's own)."""
        return any(lo <= position <= hi for lo, hi, _ in self._spans.get(chrom, ()))

    def sequence(self, chrom: str, start: int, end: int) -> str:
        out = []
        for p in range(start, end + 1):
            base = "N"
            for lo, hi, seq in self._spans.get(chrom, ()):
                if lo <= p <= hi:
                    base = seq[p - lo]
                    break
            out.append(base)
        return "".join(out)


def _transcript(row: tuple, exons: tuple[Exon, ...]) -> Transcript:
    (
        _id,
        transcript,
        refseq,
        gene_id,
        symbol,
        hgnc_id,
        chrom,
        strand,
        cds_start,
        cds_end,
        mane_status,
        transcript_set,
        biotype,
        codon_table,
        protein,
        flags,
        sec_positions,
    ) = row
    return Transcript(
        transcript=transcript,
        gene_id=gene_id,
        symbol=symbol,
        chrom=chrom,
        strand=strand,
        exons=exons,
        cds_start=cds_start,
        cds_end=cds_end,
        refseq=refseq,
        hgnc_id=hgnc_id,
        protein=protein or "",
        mane_status=mane_status,
        transcript_set=transcript_set,
        biotype=biotype,
        codon_table=codon_table or 1,
        flags=frozenset(filter(None, flags.split(","))),
        selenocysteine=frozenset(int(p) for p in filter(None, sec_positions.split(","))),
    )
