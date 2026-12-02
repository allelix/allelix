#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Build the gnomAD population frequency SQLite cache.

Extracts rsID and allele frequencies from gnomAD v4.1 exome VCFs and
inserts into SQLite. Two data sources:

  --local-dir   Read pre-downloaded VCF files from a local directory.
                Expects gnomad.exomes.v4.1.sites.chr{N}.vcf.bgz files.

  (default)     Stream VCFs over HTTPS from Google Cloud Storage.
                Never saves VCFs to disk.

Two filtering modes:

  --full        Process all records from all 24 chromosomes.
                ~16M rsIDs, ~6GB output.

  (default)     Array-only: filter to rsIDs listed in a manifest file
                (--manifest). ~1M rsIDs covering common genotyping
                arrays.

Usage:
    python scripts/build_gnomad_cache.py --full
    python scripts/build_gnomad_cache.py --full --local-dir /data/gnomad/
    python scripts/build_gnomad_cache.py --manifest data/array_rsid_manifest.txt
    python scripts/build_gnomad_cache.py --full --chromosomes 22,X

The output file is written to the default data directory
(~/.local/share/allelix/gnomad.sqlite) or the path given by --output.

License: gnomAD data is ODbL v1.0. We extract only rsID + allele
frequencies (no SpliceAI or other restrictively licensed fields).
"""

from __future__ import annotations

import argparse
import contextlib
import gzip
import io
import logging
import multiprocessing
import re
import sqlite3
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Iterator

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from allelix.databases import manager
from allelix.databases._versions import GNOMAD_SCHEMA_VERSION
from allelix.databases.loader_utils import publish_cache
from allelix.databases.schema import GNOMAD_SCHEMA
from allelix.databases.staging import owned_staging

logger = logging.getLogger(__name__)

GNOMAD_BASE_URL = (
    "https://storage.googleapis.com/gcp-public-data--gnomad"
    "/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr{chrom}.vcf.bgz"
)
GNOMAD_FILENAME = "gnomad.exomes.v4.1.sites.chr{chrom}.vcf.bgz"

ALL_CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X", "Y"]

_BATCH_SIZE = 50_000
_MAX_RETRIES = 3
_INSERT_SQL = (
    "INSERT OR REPLACE INTO gnomad_frequencies "
    "(chrom, pos, ref, alt, rsid, af, af_popmax, popmax, "
    "af_afr, af_amr, af_asj, af_eas, af_fin, af_nfe, af_sas, faf95_max) "
    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)"
)
_NEEDED_INFO_RE = re.compile(
    r"(?:^|;)(AF|AF_grpmax|grpmax|AF_afr|AF_amr|AF_asj|AF_eas|AF_fin|AF_nfe|AF_sas|"
    r"fafmax_faf95_max)=([^;\r\n]*)"
)


def _parse_info_field(info: str) -> dict[str, str]:
    """Parse a VCF INFO field into a dict of key=value pairs."""
    result: dict[str, str] = {}
    for part in info.split(";"):
        if "=" in part:
            key, value = part.split("=", 1)
            result[key] = value
        else:
            result[part] = ""
    return result


def _safe_float(value: str | None) -> float | None:
    """Convert a string to float, returning None on failure."""
    if value is None or value == "" or value == ".":
        return None
    try:
        return float(value)
    except ValueError:
        return None


_FreqRow = tuple[
    str,  # chrom
    int,  # pos
    str,  # ref
    str,  # alt
    str,  # rsid
    float | None,  # af
    float | None,  # af_popmax
    str | None,  # popmax
    float | None,  # af_afr
    float | None,  # af_amr
    float | None,  # af_asj
    float | None,  # af_eas
    float | None,  # af_fin
    float | None,  # af_nfe
    float | None,  # af_sas
    float | None,  # faf95_max (fafmax_faf95_max; NULL when omitted, e.g. singletons)
]


def _iter_vcf_records(
    fileobj: io.IOBase,
    rsid_filter: set[str] | None = None,
) -> Iterator[_FreqRow]:
    """Yield frequency records from a decompressed VCF text stream."""
    find_needed = _NEEDED_INFO_RE.findall
    for line in fileobj:
        if line.startswith("#"):
            continue
        # Fast pre-filter on column 2 (ID) before allocating the multi-KB INFO string.
        t1 = line.find("\t")
        if t1 < 0:
            continue
        t2 = line.find("\t", t1 + 1)
        if t2 < 0:
            continue
        t3 = line.find("\t", t2 + 1)
        if t3 < 0:
            continue
        rsid = line[t2 + 1 : t3]
        if rsid == "." or not rsid.startswith("rs"):
            continue
        if rsid_filter is not None and rsid not in rsid_filter:
            continue

        fields = line.split("\t", 8)
        if len(fields) < 8:
            continue
        # Strip "chr" prefix — gnomAD VCFs use "chr1", we store "1".
        chrom = fields[0].removeprefix("chr")
        try:
            pos = int(fields[1])
        except ValueError:
            continue
        ref = fields[3]
        alt = fields[4]
        info = dict(find_needed(fields[7]))

        yield (
            chrom,
            pos,
            ref,
            alt,
            rsid,
            _safe_float(info.get("AF")),
            _safe_float(info.get("AF_grpmax")),
            info.get("grpmax") or None,
            _safe_float(info.get("AF_afr")),
            _safe_float(info.get("AF_amr")),
            _safe_float(info.get("AF_asj")),
            _safe_float(info.get("AF_eas")),
            _safe_float(info.get("AF_fin")),
            _safe_float(info.get("AF_nfe")),
            _safe_float(info.get("AF_sas")),
            _safe_float(info.get("fafmax_faf95_max")),
        )


def _stream_vcf_gz_filtered(
    url: str,
    rsid_filter: set[str] | None = None,
) -> Iterator[_FreqRow]:
    """Stream a bgzipped VCF and yield filtered frequency records."""
    logger.info("Streaming %s", url)
    req = urllib.request.Request(url)
    # Allelix's own opener: a redirect to anything but HTTPS is refused.
    with manager.open_url(req, timeout=600) as resp:
        buffered_net = io.BufferedReader(resp, buffer_size=1024 * 1024)
        decompressor = gzip.GzipFile(fileobj=buffered_net)
        buffered_dec = io.BufferedReader(decompressor, buffer_size=1024 * 1024)
        text_stream = io.TextIOWrapper(buffered_dec, encoding="utf-8")
        yield from _iter_vcf_records(text_stream, rsid_filter=rsid_filter)


def _read_local_vcf_gz(
    path: Path,
    rsid_filter: set[str] | None = None,
) -> Iterator[_FreqRow]:
    """Read a local bgzipped VCF and yield filtered frequency records."""
    logger.info("Reading %s", path)
    with path.open("rb") as fh:
        decompressor = gzip.GzipFile(fileobj=fh)
        text_stream = io.TextIOWrapper(decompressor, encoding="utf-8")
        yield from _iter_vcf_records(text_stream, rsid_filter=rsid_filter)


def _load_manifest(path: Path) -> set[str]:
    """Load a newline-delimited rsID manifest file."""
    rsids: set[str] = set()
    with path.open() as f:
        for line in f:
            line = line.strip()
            if line and line.startswith("rs"):
                rsids.add(line)
    logger.info("Loaded %d rsIDs from manifest %s", len(rsids), path)
    return rsids


def _iter_chrom_with_retries(
    chrom: str,
    *,
    local_dir: Path | None,
    rsid_filter: set[str] | None,
    strict: bool,
) -> Iterator[list[_FreqRow]]:
    """Yield batches of frequency rows for one chromosome, retrying transient stream errors."""
    attempts = _MAX_RETRIES if (local_dir is None and strict) else 1
    for attempt in range(1, attempts + 1):
        try:
            if local_dir is not None:
                vcf_path = local_dir / GNOMAD_FILENAME.format(chrom=chrom)
                records = _read_local_vcf_gz(vcf_path, rsid_filter)
            else:
                url = GNOMAD_BASE_URL.format(chrom=chrom)
                records = _stream_vcf_gz_filtered(url, rsid_filter)

            batch: list[_FreqRow] = []
            for record in records:
                batch.append(record)
                if len(batch) >= _BATCH_SIZE:
                    yield batch
                    batch = []
            if batch:
                yield batch
            return
        except (urllib.error.URLError, FileNotFoundError, OSError, EOFError) as exc:
            if attempt < attempts:
                wait_s = 5 * attempt
                print(
                    f"  RETRY chr{chrom} ({attempt}/{attempts}) after error: {exc} "
                    f"(sleeping {wait_s}s)",
                    file=sys.stderr,
                    flush=True,
                )
                time.sleep(wait_s)
                continue
            raise


def _mp_worker_loop(
    task_queue: multiprocessing.Queue[str | None],
    result_queue: multiprocessing.Queue[tuple[str, list[_FreqRow] | None, str | None, float]],
    local_dir: Path | None,
    rsid_filter: set[str] | None,
    strict: bool,
) -> None:
    """Worker process that streams assigned chromosomes and pushes row batches."""
    while True:
        chrom = task_queue.get()
        if chrom is None:
            return
        chrom_t0 = time.monotonic()
        print(f"Processing chr{chrom} (streaming, proc)...", flush=True)
        try:
            for batch in _iter_chrom_with_retries(
                chrom,
                local_dir=local_dir,
                rsid_filter=rsid_filter,
                strict=strict,
            ):
                result_queue.put((chrom, batch, None, 0.0))
            result_queue.put((chrom, None, None, time.monotonic() - chrom_t0))
        except Exception as exc:
            result_queue.put(
                (chrom, None, f"{type(exc).__name__}: {exc}", time.monotonic() - chrom_t0)
            )


def build_cache(
    output_path: Path,
    *,
    full: bool = False,
    manifest_path: Path | None = None,
    chromosomes: list[str] | None = None,
    local_dir: Path | None = None,
    workers: int = 1,
    strict: bool = False,
) -> None:
    """Build the gnomAD SQLite cache from local files or HTTPS streams."""
    chroms = chromosomes or ALL_CHROMOSOMES
    rsid_filter: set[str] | None = None

    if not full:
        if manifest_path is None:
            print(
                "Error: either --full or --manifest is required.",
                file=sys.stderr,
            )
            sys.exit(1)
        rsid_filter = _load_manifest(manifest_path)
        if not rsid_filter:
            print(
                f"Error: manifest {manifest_path} is empty.",
                file=sys.stderr,
            )
            sys.exit(1)

    worker_count = max(1, min(workers, 4, len(chroms)))
    schema_stmts = [s.strip() for s in GNOMAD_SCHEMA.split(";") if s.strip()]
    table_stmts = [s for s in schema_stmts if not s.upper().startswith("CREATE INDEX")]
    index_stmts = [s for s in schema_stmts if s.upper().startswith("CREATE INDEX")]

    # A staging file of this build's own: another build of the same output can
    # neither publish nor remove it, and a failed build leaves none behind.
    with owned_staging(output_path) as tmp_path:
        with contextlib.closing(sqlite3.connect(tmp_path)) as conn:
            conn.execute("PRAGMA journal_mode = WAL")
            conn.execute("PRAGMA synchronous = NORMAL")
            for stmt in table_stmts:
                conn.execute(stmt)
            conn.commit()

            total_records = 0
            t0 = time.monotonic()

            if worker_count == 1:
                for chrom in chroms:
                    chrom_t0 = time.monotonic()
                    if local_dir is not None:
                        vcf_path = local_dir / GNOMAD_FILENAME.format(chrom=chrom)
                        print(f"Processing {vcf_path}...", flush=True)
                    else:
                        print(f"Processing chr{chrom} (streaming)...", flush=True)
                    try:
                        chrom_count = 0
                        for batch in _iter_chrom_with_retries(
                            chrom,
                            local_dir=local_dir,
                            rsid_filter=rsid_filter,
                            strict=strict,
                        ):
                            conn.executemany(_INSERT_SQL, batch)
                            chrom_count += len(batch)
                        conn.commit()
                        total_records += chrom_count
                        elapsed = time.monotonic() - chrom_t0
                        print(
                            f"  chr{chrom}: {chrom_count:,} records ({elapsed:.1f}s)", flush=True
                        )
                    except (urllib.error.URLError, FileNotFoundError, OSError, EOFError) as exc:
                        print(f"  ERROR processing chr{chrom}: {exc}", file=sys.stderr, flush=True)
                        if strict:
                            raise
                        continue
            else:
                ctx = multiprocessing.get_context("spawn")
                task_queue: multiprocessing.Queue[str | None] = ctx.Queue()
                result_queue: multiprocessing.Queue[
                    tuple[str, list[_FreqRow] | None, str | None, float]
                ] = ctx.Queue(maxsize=worker_count * 4)
                for c in chroms:
                    task_queue.put(c)
                for _ in range(worker_count):
                    task_queue.put(None)

                procs = [
                    ctx.Process(
                        target=_mp_worker_loop,
                        args=(task_queue, result_queue, local_dir, rsid_filter, strict),
                    )
                    for _ in range(worker_count)
                ]
                for p in procs:
                    p.start()

                chrom_counts: dict[str, int] = dict.fromkeys(chroms, 0)
                pending_since_commit = 0
                finished = 0
                errors: list[tuple[str, str]] = []
                try:
                    while finished < len(chroms):
                        chrom, batch, err_msg, elapsed = result_queue.get()
                        if batch is not None:
                            conn.executemany(_INSERT_SQL, batch)
                            chrom_counts[chrom] += len(batch)
                            pending_since_commit += len(batch)
                            if pending_since_commit >= 250_000:
                                conn.commit()
                                pending_since_commit = 0
                            continue
                        finished += 1
                        if err_msg is not None:
                            print(
                                f"  ERROR processing chr{chrom}: {err_msg}",
                                file=sys.stderr,
                                flush=True,
                            )
                            errors.append((chrom, err_msg))
                            if strict:
                                break
                        else:
                            total_records += chrom_counts[chrom]
                            print(
                                f"  chr{chrom}: {chrom_counts[chrom]:,} records ({elapsed:.1f}s)",
                                flush=True,
                            )
                finally:
                    for p in procs:
                        if errors and strict and p.is_alive():
                            p.terminate()
                        p.join(timeout=10)
                conn.commit()
                if errors and strict:
                    failed = ", ".join(f"{c} ({m})" for c, m in errors)
                    msg = f"Strict build failed on chromosomes: {failed}"
                    raise RuntimeError(msg)

            print("Building indexes...", flush=True)
            idx_t0 = time.monotonic()
            for stmt in index_stmts:
                conn.execute(stmt)
            conn.commit()
            print(f"  Indexes built ({time.monotonic() - idx_t0:.1f}s)", flush=True)

            total_records = int(
                conn.execute("SELECT COUNT(*) FROM gnomad_frequencies").fetchone()[0]
            )
            if local_dir is not None:
                source_url = str(local_dir)
            else:
                source_url = GNOMAD_BASE_URL.replace("{chrom}", "*")
            conn.execute(
                "INSERT OR REPLACE INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
                "VALUES (?, ?, ?, datetime('now'), ?, ?)",
                ("gnomad", source_url, "4.1", total_records, f"sv:{GNOMAD_SCHEMA_VERSION}"),
            )
            conn.commit()

            # Switch out of WAL before publishing so the SQLite file is a clean
            # single-file rollback-journal database (ADR-0048).
            conn.execute("PRAGMA journal_mode = DELETE")
            conn.commit()

        publish_cache(tmp_path, output_path)

    elapsed_total = time.monotonic() - t0
    mode = "--full" if full else "--manifest"
    source = "local" if local_dir else "streamed"
    print(
        f"\nDone. {total_records:,} records written to {output_path} "
        f"({mode}, {source}, {elapsed_total:.0f}s)"
    )


def main() -> None:
    """CLI entry point."""
    parser = argparse.ArgumentParser(
        description="Build gnomAD population frequency cache.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="Build full cache from all gnomAD exome VCFs (~185GB download).",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="Path to a newline-delimited rsID manifest for filtered mode.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Output SQLite path. Default: ~/.local/share/allelix/gnomad.sqlite",
    )
    parser.add_argument(
        "--local-dir",
        type=Path,
        default=None,
        help="Read VCFs from a local directory instead of streaming over HTTPS.",
    )
    parser.add_argument(
        "--chromosomes",
        type=str,
        default=None,
        help="Comma-separated list of chromosomes to process (e.g., '22,X').",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Concurrent chromosome streams (1-4; default: 1).",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Retry transient stream errors and fail closed if any chromosome fails.",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Enable verbose logging.",
    )
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    output = args.output
    if output is None:
        data_dir = Path.home() / ".local" / "share" / "allelix"
        data_dir.mkdir(parents=True, exist_ok=True)
        output = data_dir / "gnomad.sqlite"

    chroms = None
    if args.chromosomes:
        chroms = [c.strip() for c in args.chromosomes.split(",")]
        for c in chroms:
            if c not in ALL_CHROMOSOMES:
                print(f"Error: unknown chromosome '{c}'", file=sys.stderr)
                sys.exit(1)

    build_cache(
        output,
        full=args.full,
        manifest_path=args.manifest,
        chromosomes=chroms,
        local_dir=args.local_dir,
        workers=args.workers,
        strict=args.strict,
    )


if __name__ == "__main__":
    main()
