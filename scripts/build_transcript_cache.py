#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Build the transcript cache and the reference-sequence cache for one build (2.8).

GRCh38, from MANE v1.5 and Ensembl 116's MT annotation:

1. Read MANE's ``ensembl_genomic.gtf.gz`` and ``summary.txt.gz``
   (``consequence.mane_source``); leave out transcripts only on alt or
   patch scaffolds.
2. Read the MT GFF3 (``consequence.mt_source``), checked against the 2bit's
   ``chrM``, which must be the rCRS's 16,569 bases.
3. Check every transcript against MANE's ``ensembl_rna.fna.gz`` and
   ``ensembl_protein.faa.gz``: a transcript whose spliced sequence or
   translation differs is dropped and counted. Any drop fails the build
   unless ``--allow-drops N`` allows it.
4. Read every gene's span from GENCODE's basic GTF.
5. Write ``transcripts.GRCh38.sqlite`` and ``transcript_windows.GRCh38.sqlite``
   (each exon plus ``--flank`` bases) in a fixed order, ``VACUUM`` them with
   a fixed page size and, with ``--gzip``, write ``gzip -n`` copies and their
   SHA-256. Each file is dated ``--source-date``, not by the clock, so the
   same inputs and date give the same bytes.

The 2bit file is read here with a small reader of its own; it is a build
input, never a run-time one.

Usage (one command line):
    python scripts/build_transcript_cache.py --build GRCh38 --mane-dir DIR
        --reference hg38.2bit --mt-gff3 Homo_sapiens.GRCh38.116.chromosome.MT.gff3.gz
        --gencode-gtf gencode.v50.basic.annotation.gtf.gz --output-dir OUT
        --source-date YYYY-MM-DD [--flank 50] [--allow-drops 0] [--gzip]
"""

from __future__ import annotations

import argparse
import contextlib
import datetime as _dt
import gzip
import hashlib
import logging
import re
import sqlite3
import struct
import sys
from collections import Counter
from pathlib import Path
from typing import TYPE_CHECKING

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from allelix.consequence.cache import write_dropped, write_transcripts, write_windows
from allelix.consequence.lift37_source import TRANSCRIPT_SET as LIFT37_SET
from allelix.consequence.lift37_source import lift37_transcripts, mane_lines
from allelix.consequence.mane_source import (
    check_transcript,
    chromosome,
    gtf_attributes,
    mane_transcripts,
    read_fasta,
    read_gtf,
    read_summary,
    translation_edits,
)
from allelix.consequence.mt_source import GFF3_SHA256, check_mt, read_mt_gff3
from allelix.databases._versions import TRANSCRIPT_SCHEMA_VERSION
from allelix.databases.schema import TRANSCRIPT_SCHEMA, TRANSCRIPT_WINDOWS_SCHEMA

if TYPE_CHECKING:
    from collections.abc import Iterator

    from allelix.consequence.model import Transcript

logger = logging.getLogger("build_transcript_cache")

MANE_FILES = {
    "gtf": "MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz",
    "summary": "MANE.GRCh38.v1.5.summary.txt.gz",
    "rna": "MANE.GRCh38.v1.5.ensembl_rna.fna.gz",
    "protein": "MANE.GRCh38.v1.5.ensembl_protein.faa.gz",
}
MANE_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/"
_PAGE_SIZE = 4096
_TWOBIT_SIGNATURE = 0x1A412743
_TWOBIT_BASES = "TCAG"


class TwoBit:
    """A UCSC 2bit file, read by region (version 0 and 1 indexes)."""

    def __init__(self, path: Path) -> None:
        """Open ``path`` and read its index."""
        self._fh = path.open("rb")
        head = self._fh.read(16)
        for order in ("<", ">"):
            signature, version, count, _reserved = struct.unpack(order + "IIII", head)
            if signature == _TWOBIT_SIGNATURE:
                break
        else:
            raise ValueError(f"{path}: not a 2bit file")
        self._order = order
        offset_size = 8 if version == 1 else 4
        self._offsets: dict[str, int] = {}
        for _ in range(count):
            (size,) = struct.unpack("B", self._fh.read(1))
            name = self._fh.read(size).decode()
            (offset,) = struct.unpack(
                order + ("Q" if offset_size == 8 else "I"), self._fh.read(offset_size)
            )
            self._offsets[name] = offset
        self._records: dict[str, tuple[int, list[tuple[int, int]], int]] = {}

    def close(self) -> None:
        """Close the file."""
        self._fh.close()

    def _record(self, name: str) -> tuple[int, list[tuple[int, int]], int]:
        if name not in self._records:
            o = self._order
            self._fh.seek(self._offsets[name])
            size, n_count = struct.unpack(o + "II", self._fh.read(8))
            starts = struct.unpack(o + f"{n_count}I", self._fh.read(4 * n_count))
            sizes = struct.unpack(o + f"{n_count}I", self._fh.read(4 * n_count))
            (mask_count,) = struct.unpack(o + "I", self._fh.read(4))
            self._fh.seek(8 * mask_count + 4, 1)  # mask blocks (soft-masking), reserved
            self._records[name] = (size, list(zip(starts, sizes, strict=True)), self._fh.tell())
        return self._records[name]

    def length(self, name: str) -> int:
        """A sequence's length in bases."""
        return self._record(name)[0]

    def sequence(self, chrom: str, start: int, end: int) -> str:
        """Bases ``start``..``end`` (1-based, inclusive, upper case); ``N`` off the sequence."""
        name = _ucsc_name(chrom)
        size, n_blocks, dna = self._record(name)
        lo, hi = max(start, 1), min(end, size)
        if lo > hi:
            return "N" * (end - start + 1)
        first, last = lo - 1, hi - 1  # 0-based
        self._fh.seek(dna + first // 4)
        data = self._fh.read(last // 4 - first // 4 + 1)
        bases = []
        for i in range(first, last + 1):
            byte = data[i // 4 - first // 4]
            bases.append(_TWOBIT_BASES[(byte >> (6 - 2 * (i % 4))) & 3])
        for n_start, n_size in n_blocks:
            for i in range(max(n_start, first), min(n_start + n_size, last + 1)):
                bases[i - first] = "N"
        return "N" * (lo - start) + "".join(bases) + "N" * (end - hi)


def _ucsc_name(chrom: str) -> str:
    return "chrM" if chrom == "MT" else f"chr{chrom}"


def _lines(path: Path) -> Iterator[str]:
    with gzip.open(path, "rt") as fh:
        yield from fh


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def gene_spans(lines: Iterator[str]) -> list[tuple[str, int, int, str, str]]:
    """Every gene of a GENCODE GTF: (chrom, start, end, versioned ENSG, gene type)."""
    out = []
    for line in lines:
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) != 9 or cols[2] != "gene":
            continue
        attrs = gtf_attributes(cols[8])
        out.append(
            (
                chromosome(cols[0]),
                int(cols[3]),
                int(cols[4]),
                attrs.get("gene_id", [""])[0],
                attrs.get("gene_type", [""])[0],
            )
        )
    return sorted(out)


def _stamp(
    conn: sqlite3.Connection, name: str, version: str, count: int, source: str, date: str
) -> None:
    """The file's version row, dated ``date`` (``--source-date``), never by the clock."""
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", date):
        raise ValueError(f"not a YYYY-MM-DD date: {date!r}")
    _dt.date.fromisoformat(date)  # and a real day
    conn.execute(
        "INSERT INTO database_versions (name, source_url, version, downloaded_at, record_count,"
        " remote_signal, local_version_tag) VALUES (?, ?, ?, ?, ?, NULL, ?)",
        (
            name,
            source,
            version,
            date,
            count,
            f"sv:{TRANSCRIPT_SCHEMA_VERSION}",
        ),
    )


_SOURCE_ROW = "INSERT INTO source_files (name, url, sha256, size, release) VALUES (?, ?, ?, ?, ?)"


def _finish(path: Path, gz: bool) -> str | None:
    with contextlib.closing(sqlite3.connect(path)) as conn:
        conn.execute(f"PRAGMA page_size = {_PAGE_SIZE}")
        conn.execute("VACUUM")
    if not gz:
        return None
    out = path.with_name(path.name + ".gz")
    # mtime 0 and no file name: gzip -n, so the bytes depend on the content only.
    with (
        path.open("rb") as src,
        out.open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as dst,
    ):
        for chunk in iter(lambda: src.read(1 << 20), b""):
            dst.write(chunk)
    digest = _sha256(out)
    logger.info("%s  %s (%d bytes)", digest, out.name, out.stat().st_size)
    return digest


class _SplitReference:
    """The build's 2bit for the nuclear chromosomes, the rCRS (hg38's chrM) for MT."""

    def __init__(self, nuclear: TwoBit, mt: TwoBit) -> None:
        """Read nuclear bases from ``nuclear`` and MT from ``mt``."""
        self._nuclear, self._mt = nuclear, mt

    def sequence(self, chrom: str, start: int, end: int) -> str:
        """Bases ``start``..``end`` of ``chrom``."""
        return (self._mt if chrom == "MT" else self._nuclear).sequence(chrom, start, end)


def _checked(
    transcripts: list[Transcript],
    reference: TwoBit | _SplitReference,
    rna: dict[str, str],
    protein: dict[str, str],
) -> tuple[list[Transcript], Counter[str], list[tuple[str, str, str]]]:
    """The transcripts whose sequences match MANE's, with the translation's edits read."""
    kept: list[Transcript] = []
    drops: Counter[str] = Counter()
    dropped: list[tuple[str, str, str]] = []
    for read in transcripts:
        t = translation_edits(read, reference, protein)
        reason = check_transcript(t, reference, rna, protein)
        if reason is None:
            kept.append(t)
        else:
            drops[reason] += 1
            dropped.append((t.transcript, t.symbol, reason))
            logger.warning("dropped %s %s: %s", t.transcript, t.symbol, reason)
    return kept, drops, dropped


def _mt(args: argparse.Namespace, rcrs: TwoBit) -> list[Transcript]:
    if _sha256(args.mt_gff3) != GFF3_SHA256:
        raise SystemExit(f"{args.mt_gff3}: SHA-256 is not the pinned Ensembl 116 file's")
    return check_mt(
        read_mt_gff3(list(_lines(args.mt_gff3))), rcrs.sequence("MT", 1, rcrs.length("chrM"))
    )


def _write_pair(
    args: argparse.Namespace,
    build: str,
    everything: list[Transcript],
    checks: Counter[str],
    spans: list[tuple[str, int, int, str, str]],
    sources: list[tuple[str, str, Path]],
    reference: TwoBit | _SplitReference,
    references: list[tuple[Path, str]],
    version: str,
    dropped: list[tuple[str, str, str]],
) -> int:
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    tx_path = out / f"transcripts.{build}.sqlite"
    win_path = out / f"transcript_windows.{build}.sqlite"
    for path in (tx_path, win_path):
        path.unlink(missing_ok=True)
    with contextlib.closing(sqlite3.connect(tx_path)) as conn, conn:
        conn.executescript(TRANSCRIPT_SCHEMA)
        count = write_transcripts(conn, everything)
        conn.executemany(
            "INSERT INTO gene_spans (chrom, start, end, gene_id, biotype) VALUES (?, ?, ?, ?, ?)",
            spans,
        )
        for name, url, path in sources:
            conn.execute(_SOURCE_ROW, (name, url, _sha256(path), path.stat().st_size, build))
        conn.executemany(
            'INSERT INTO build_checks ("check", count) VALUES (?, ?)', sorted(checks.items())
        )
        write_dropped(conn, dropped)
        _stamp(conn, "transcripts", version, count, MANE_URL, args.source_date)
    tx_digest = _finish(tx_path, args.gzip)
    with contextlib.closing(sqlite3.connect(win_path)) as conn, conn:
        conn.executescript(TRANSCRIPT_WINDOWS_SCHEMA)
        windows = write_windows(conn, everything, reference, args.flank)
        for path, label in references:
            conn.execute(
                _SOURCE_ROW, (path.name, label, _sha256(path), path.stat().st_size, build)
            )
        conn.execute(
            _SOURCE_ROW, (tx_path.name + ".gz", "", tx_digest or _sha256(tx_path), 0, build)
        )
        label = " + ".join(label for _, label in references)
        _stamp(conn, "transcript_windows", f"flank {args.flank}", windows, label, args.source_date)
    _finish(win_path, args.gzip)
    return count


def build_grch38(args: argparse.Namespace) -> int:
    """Build the GRCh38 pair; the number of transcripts written."""
    mane = {key: args.mane_dir / name for key, name in MANE_FILES.items()}
    transcripts, checks = mane_transcripts(
        read_gtf(_lines(mane["gtf"])), read_summary(_lines(mane["summary"]))
    )
    reference = TwoBit(args.reference)
    try:
        mt = _mt(args, reference)
        rna, protein = read_fasta(_lines(mane["rna"])), read_fasta(_lines(mane["protein"]))
        kept, drops, dropped = _checked(transcripts, reference, rna, protein)
        if sum(drops.values()) > args.allow_drops:
            raise SystemExit(f"{sum(drops.values())} transcripts fail their checks: {dict(drops)}")
        checks.update({f"dropped_{k}": v for k, v in drops.items()})
        checks["kept_mt"] = len(mt)
        sources = [
            *((n, MANE_URL + n, args.mane_dir / n) for n in MANE_FILES.values()),
            (args.mt_gff3.name, "ensembl release-116", args.mt_gff3),
            (args.gencode_gtf.name, "gencode release 50", args.gencode_gtf),
        ]
        count = _write_pair(
            args,
            "GRCh38",
            kept + mt,
            checks,
            gene_spans(_lines(args.gencode_gtf)),
            sources,
            reference,
            [(args.reference, "ucsc hg38.2bit")],
            "MANE v1.5 / Ensembl 116 MT",
            dropped,
        )
    finally:
        reference.close()
    logger.info("build checks: %s", dict(sorted(checks.items())))
    return count


def build_grch37(args: argparse.Namespace) -> int:
    """Build the GRCh37 pair from GENCODE 50 lift37, checked on hg19; MT from the rCRS."""
    if args.mt_reference is None:
        raise SystemExit("--mt-reference (hg38.2bit, whose chrM is the rCRS) is needed for GRCh37")
    mane = {key: args.mane_dir / name for key, name in MANE_FILES.items()}
    grch38, checks = mane_transcripts(
        read_gtf(_lines(mane["gtf"])), read_summary(_lines(mane["summary"]))
    )
    # The GRCh38 counts of what was kept do not describe this build.
    checks = Counter({k: v for k, v in checks.items() if not k.startswith("kept_")})
    lifted, lift_checks, dropped = lift37_transcripts(
        read_gtf(mane_lines(_lines(args.gencode_gtf), grch38)), grch38
    )
    checks.update({k: v for k, v in lift_checks.items() if k.startswith("dropped_")})
    nuclear, rcrs = TwoBit(args.reference), TwoBit(args.mt_reference)
    reference = _SplitReference(nuclear, rcrs)
    try:
        mt = _mt(args, rcrs)
        rna, protein = read_fasta(_lines(mane["rna"])), read_fasta(_lines(mane["protein"]))
        kept, drops, seq_dropped = _checked(lifted, reference, rna, protein)
        dropped += seq_dropped
        if len(dropped) > args.allow_drops:
            raise SystemExit(f"{len(dropped)} transcripts dropped: {dict(sorted(checks.items()))}")
        checks.update({f"dropped_{k}": v for k, v in drops.items()})
        for t in kept:
            checks[f"kept_{t.mane_status}"] += 1
        checks["kept_mt"] = len(mt)
        spans = sorted(
            [s for s in gene_spans(_lines(args.gencode_gtf)) if s[0] != "MT"]
            + [(t.chrom, t.tx_start, t.tx_end, t.gene_id, t.biotype) for t in mt]
        )
        sources = [
            *((n, MANE_URL + n, args.mane_dir / n) for n in MANE_FILES.values()),
            (args.mt_gff3.name, "ensembl release-116", args.mt_gff3),
            (args.gencode_gtf.name, "gencode release 50 GRCh37_mapping", args.gencode_gtf),
        ]
        count = _write_pair(
            args,
            "GRCh37",
            kept + mt,
            checks,
            spans,
            sources,
            reference,
            [(args.reference, "ucsc hg19.2bit"), (args.mt_reference, "ucsc hg38.2bit chrM")],
            f"{LIFT37_SET} / Ensembl 116 MT",
            dropped,
        )
    finally:
        nuclear.close()
        rcrs.close()
    tsv = args.output_dir / "transcripts.GRCh37.dropped.tsv"
    tsv.write_text(
        "transcript\tsymbol\treason\n" + "".join(f"{t}\t{s}\t{r}\n" for t, s, r in sorted(dropped))
    )
    logger.info("build checks: %s", dict(sorted(checks.items())))
    logger.info("%s  %s (%d bytes)", _sha256(tsv), tsv.name, tsv.stat().st_size)
    return count


def main() -> None:
    """Build the caches for one build."""
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--build", choices=["GRCh38", "GRCh37"], required=True)
    ap.add_argument("--mane-dir", type=Path, required=True)
    ap.add_argument("--reference", type=Path, required=True, help="the build's 2bit file")
    ap.add_argument("--mt-gff3", type=Path, required=True)
    ap.add_argument(
        "--mt-reference",
        type=Path,
        help="GRCh37 only: hg38.2bit, whose chrM is the rCRS (hg19's chrM is not)",
    )
    ap.add_argument(
        "--gencode-gtf",
        type=Path,
        required=True,
        help="GENCODE basic GTF (GRCh37: the lift37 basic GTF)",
    )
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--flank", type=int, default=50)
    ap.add_argument(
        "--source-date",
        required=True,
        help="YYYY-MM-DD written as each file's date, so a rebuild gives the same bytes",
    )
    ap.add_argument("--allow-drops", type=int, default=0)
    ap.add_argument("--gzip", action="store_true")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    build = build_grch38 if args.build == "GRCh38" else build_grch37
    logger.info("%d transcripts written", build(args))


if __name__ == "__main__":
    main()
