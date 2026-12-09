#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Build the GWAS whole-genome gnomAD v4.1 companion cache (ADR-0074).

Computes the GRCh38 SNV locus universe from the installed ``gwas.sqlite``,
``rsid_identity.sqlite``, ``pharmgkb.sqlite``, and ``snpedia.sqlite`` caches
(all GWAS Catalog GRCh38 SNV loci plus additional multi-allelic non-coding
``rsid_identity`` SNVs across ClinPGx and SNPedia), then extracts whole-genome
allele frequencies and site allele numbers from gnomAD v4.1 genomes sites VCFs
(``gnomad.genomes.v4.1.sites.chr{chrom}.vcf.bgz``) into a compact
``WITHOUT ROWID`` SQLite cache (``gwas_genome_af.sqlite``).

Two input modes:
  --local-dir DIR   Read pre-downloaded ``gnomad.genomes.v4.1.sites.chr{N}.vcf.bgz``
                    files from disk (no network).
  (default)         Stream VCFs over HTTPS from Google Cloud Storage using direct
                    argv ``curl --proto =https --proto-redir =https`` piped to
                    ``pigz -dc`` (or ``gzip -dc``). Never uses a shell.

Usage:
    python scripts/build_gwas_genome_af_cache.py --data-dir ~/.local/share/allelix
        --output /tmp/gwas_genome_af.sqlite --workers 6 --gzip

License: gnomAD data is ODbL v1.0. Only allele frequencies and site AN are
extracted (no SpliceAI or other restrictively licensed fields).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import datetime as _dt
import gzip
import hashlib
import json
import logging
import math
import os
import shutil
import sqlite3
import subprocess
import sys
import time
from pathlib import Path
from typing import TYPE_CHECKING

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from allelix.databases.gwas_genome_af_loader import (
    GWAS_GENOME_AF_DB_FILENAME,
    write_gwas_genome_af_db,
)

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator

logger = logging.getLogger("build_gwas_genome_af_cache")

GNOMAD_GENOMES_BASE_URL = (
    "https://storage.googleapis.com/gcp-public-data--gnomad"
    "/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr{chrom}.vcf.bgz"
)
GNOMAD_GENOMES_FILENAME = "gnomad.genomes.v4.1.sites.chr{chrom}.vcf.bgz"

# Largest chromosomes first so parallel worker pools finish with minimal tail.
ALL_CHROMOSOMES: tuple[str, ...] = (
    "2",
    "1",
    "3",
    "4",
    "5",
    "6",
    "7",
    "8",
    "X",
    "10",
    "11",
    "9",
    "12",
    "13",
    "14",
    "15",
    "16",
    "17",
    "18",
    "20",
    "19",
    "22",
    "21",
    "Y",
)
_SUPPORTED_CHROMS: frozenset[str] = frozenset(ALL_CHROMOSOMES)
_BASES: frozenset[str] = frozenset({"A", "C", "G", "T"})

# Group AF keys feeding ``max_group_af`` per ADR-0074 section 1.
_GROUP_AF_KEYS: frozenset[bytes] = frozenset(
    {
        b"AF_grpmax",
        b"AF_afr",
        b"AF_amr",
        b"AF_ami",
        b"AF_asj",
        b"AF_eas",
        b"AF_fin",
        b"AF_mid",
        b"AF_nfe",
        b"AF_sas",
    }
)
_MAX_RETRIES = 3
_BUILDER_WORK_SUBDIR = ".gwas_genome_af_build"
_MANIFEST_FILENAME = "manifest.json"
_OWNERSHIP_MARKER = ".allelix-build-work"
_LOCK_FILENAME = ".gwas_genome_af.lock"
_EXTRACTOR_VERSION = 3

AfRow = tuple[str, int, str, str, float | None, float | None, float | None]
AnRow = tuple[str, int, str, int]


def collect_locus_universe(data_dir: Path) -> dict[str, dict[int, set[str]]]:
    """Compute GRCh38 SNV target loci ``{chrom: {pos38: {ref38, ...}}}``.

    Union of:
    1. All GWAS Catalog GRCh38 SNV loci (from ``gwas.sqlite`` joined to
       ``rsid_identity.sqlite``).
    2. Additional multi-allelic (``>= 2`` single-base ALTs at one GRCh38 site)
       ``rsid_identity`` SNVs across ClinPGx (``pharmgkb.sqlite``) and SNPedia
       (``snpedia.sqlite``).
    Excludes contigs absent from gnomAD v4.1 genomes (such as ``MT``).
    """
    required = (
        ("gwas.sqlite", "gwas_associations"),
        ("rsid_identity.sqlite", "rsid_identity"),
        ("pharmgkb.sqlite", "pharmgkb_annotations"),
        ("snpedia.sqlite", "snpedia_genotypes"),
    )
    for filename, _table in required:
        path = data_dir / filename
        if not path.exists():
            raise SystemExit(f"missing {path}; run `allelix db update --data-dir {data_dir}`")

    def _read_rsids(filename: str, table: str) -> set[str]:
        path = data_dir / filename
        with contextlib.closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as conn:
            return {
                r
                for (r,) in conn.execute(f"SELECT DISTINCT rsid FROM {table}")
                if isinstance(r, str) and r
            }

    gwas_rsids = _read_rsids("gwas.sqlite", "gwas_associations")
    other_rsids = _read_rsids("pharmgkb.sqlite", "pharmgkb_annotations") | _read_rsids(
        "snpedia.sqlite", "snpedia_genotypes"
    )

    gwas_loci: set[tuple[str, int, str]] = set()
    other_by_rsid: dict[str, set[tuple[str, int, str, str]]] = {}

    id_path = data_dir / "rsid_identity.sqlite"
    with contextlib.closing(sqlite3.connect(f"file:{id_path}?mode=ro", uri=True)) as conn:
        for rsid, chrom, pos38, ref38, alt38 in conn.execute(
            "SELECT rsid, chrom, pos38, ref38, alt38 FROM rsid_identity WHERE pos38 > 0"
        ):
            if (
                chrom not in _SUPPORTED_CHROMS
                or not isinstance(ref38, str)
                or not isinstance(alt38, str)
                or len(ref38) != 1
                or len(alt38) != 1
                or ref38 not in _BASES
                or alt38 not in _BASES
                or ref38 == alt38
            ):
                continue
            if rsid in gwas_rsids:
                gwas_loci.add((chrom, int(pos38), ref38))
            if rsid in other_rsids:
                other_by_rsid.setdefault(rsid, set()).add((chrom, int(pos38), ref38, alt38))

    extra_loci: set[tuple[str, int, str]] = set()
    for rows in other_by_rsid.values():
        sites = {(c, p, r) for c, p, r, _a in rows}
        if len(sites) == 1:
            alts = {a for _c, _p, _r, a in rows}
            if len(alts) >= 2:
                site = next(iter(sites))
                if site not in gwas_loci:
                    extra_loci.add(site)

    universe: dict[str, dict[int, set[str]]] = {}
    for chrom, pos, ref in gwas_loci | extra_loci:
        universe.setdefault(chrom, {}).setdefault(pos, set()).add(ref)

    logger.info(
        "GRCh38 SNV universe: %d GWAS + %d extra multi-allelic = %d loci across %d chroms",
        len(gwas_loci),
        len(extra_loci),
        len(gwas_loci) + len(extra_loci),
        len(universe),
    )
    return universe


def _parse_freq_checked(raw: bytes | None) -> tuple[float | None, bool]:
    """Parse a finite frequency in ``[0.0, 1.0]``, returning ``(value, is_malformed)``.

    Empty and ``"."`` values represent missing frequencies (``(None, False)``).
    Non-numeric, non-finite, or out-of-range values return ``(None, True)`` so
    callers never silently ignore a malformed group AF and fall back to a
    lower-frequency field.
    """
    if not raw or raw == b".":
        return None, False
    try:
        val = float(raw)
    except ValueError:
        return None, True
    if not math.isfinite(val) or not 0.0 <= val <= 1.0:
        return None, True
    return val, False


def _parse_freq(raw: bytes | None) -> float | None:
    """Parse a finite frequency in ``[0.0, 1.0]``, or None."""
    val, _ = _parse_freq_checked(raw)
    return val


def _parse_an(raw: bytes | None) -> int | None:
    """Parse a non-negative integer allele number, or None."""
    if not raw or raw == b"." or not raw.isdigit():
        return None
    return int(raw)


def _parse_gnomad_genome_line_detail(
    line: bytes,
    chrom: str,
    target_positions: dict[int, set[str]],
    pos_bytes_set: frozenset[bytes] | set[bytes],
) -> tuple[AfRow | None, AnRow | None, bool]:
    """Parse one gnomAD genomes VCF line, returning ``(af_row, an_row, max_group_poisoned)``.

    Raises ``ValueError`` on unsplit multi-ALT VCF records (``","`` in ``ALT``) so
    an incomplete shard is never published.
    """
    if not line or line[:1] == b"#":
        return None, None, False
    t1 = line.find(b"\t")
    if t1 < 0:
        return None, None, False
    t2 = line.find(b"\t", t1 + 1)
    if t2 < 0:
        return None, None, False
    pos_raw = line[t1 + 1 : t2]
    if pos_raw not in pos_bytes_set:
        return None, None, False

    fields = line.split(b"\t", 8)
    if len(fields) < 8:
        return None, None, False
    row_chrom = fields[0].decode("ascii", "replace").removeprefix("chr")
    if row_chrom != chrom:
        return None, None, False
    pos = int(pos_raw)
    ref_b = fields[3].upper()
    if len(ref_b) != 1:
        return None, None, False
    ref = ref_b.decode("ascii", "replace")
    refs_here = target_positions.get(pos)
    if refs_here is None or ref not in refs_here:
        return None, None, False

    alt_b = fields[4].upper()
    # Fail closed on unsplit multi-ALT VCF records so observed alleles can never
    # be omitted while a co-located record publishes an above-floor site_an.
    if b"," in alt_b:
        alt_text = alt_b.decode("ascii", "replace")
        msg = (
            f"Unsplit multi-ALT VCF record at chr{chrom}:{pos} ({alt_text}); "
            "split multi-allelic sites before building gwas_genome_af.sqlite."
        )
        raise ValueError(msg)

    info_b = fields[7].rstrip(b"\r\n")
    af: float | None = None
    af_malformed = False
    af_grpmax: float | None = None
    group_afs: list[float] = []
    group_malformed = False
    an: int | None = None

    for part in info_b.split(b";"):
        eq = part.find(b"=")
        if eq <= 0:
            continue
        key = part[:eq]
        val_b = part[eq + 1 :]
        if key == b"AN":
            an = _parse_an(val_b)
        elif key == b"AF":
            af_val, bad = _parse_freq_checked(val_b)
            if bad:
                af_malformed = True
                af = None
            else:
                af = af_val
        elif key in _GROUP_AF_KEYS:
            freq, bad = _parse_freq_checked(val_b)
            if bad:
                group_malformed = True
                if key == b"AF_grpmax":
                    af_grpmax = None
            elif freq is not None:
                group_afs.append(freq)
                if key == b"AF_grpmax":
                    af_grpmax = freq

    an_row: AnRow | None = (chrom, pos, ref, an) if an is not None else None
    if len(alt_b) != 1:
        return None, an_row, False
    alt = alt_b.decode("ascii", "replace")
    if alt not in _BASES or alt == ref:
        return None, an_row, False

    max_group_af: float | None
    max_group_poisoned = False
    if group_malformed:
        max_group_af = None
        max_group_poisoned = True
    elif group_afs:
        max_group_af = max(group_afs)
    elif af_malformed:
        max_group_af = None
        max_group_poisoned = True
    else:
        max_group_af = af
    af_row: AfRow = (chrom, pos, ref, alt, af, af_grpmax, max_group_af)
    return af_row, an_row, max_group_poisoned


def parse_gnomad_genome_line(
    line: bytes,
    chrom: str,
    target_positions: dict[int, set[str]],
    pos_bytes_set: frozenset[bytes] | set[bytes],
) -> tuple[AfRow | None, AnRow | None]:
    """Parse one raw gnomAD v4.1 genomes VCF line against target positions.

    Returns ``(af_row, an_row)``; either or both may be None when the line does
    not match a target ``(pos, ref)`` or is a non-SNV ALT. Raises ``ValueError``
    on unsplit multi-ALT VCF records.
    """
    af_row, an_row, _ = _parse_gnomad_genome_line_detail(
        line, chrom, target_positions, pos_bytes_set
    )
    return af_row, an_row


def _decompressor_cmd(path_or_none: Path | None) -> list[str]:
    """Build direct-argv decompressor command preferring ``pigz -dc`` over ``gzip -dc``."""
    binary = shutil.which("pigz") or shutil.which("gzip")
    if binary is None:
        raise SystemExit("pigz or gzip is required on PATH; install gzip and retry.")
    if path_or_none is not None:
        return [binary, "-dc", "--", str(path_or_none)]
    return [binary, "-dc"]


def _validate_https_url(url: str) -> None:
    """Refuse any non-HTTPS URL (ADR-0029)."""
    if not url.startswith("https://"):
        raise SystemExit(f"Refusing non-HTTPS URL {url!r}; only https:// is permitted.")


def _curl_command(curl_bin: str, url: str) -> list[str]:
    """Construct direct-argv HTTPS-only ``curl`` command (no shell)."""
    _validate_https_url(url)
    return [
        curl_bin,
        "-sSfL",
        "--proto",
        "=https",
        "--proto-redir",
        "=https",
        "--retry",
        "5",
        "--retry-all-errors",
        "--",
        url,
    ]


def _write_tsv_stream(
    stream: Iterable[bytes],
    chrom: str,
    target_positions: dict[int, set[str]],
    out_handle: object,
) -> tuple[int, int]:
    """Filter ``stream`` into tab-separated ``AF`` / ``AN`` records; return ``(af_n, an_n)``.

    Multiple VCF records at the same ``(chrom, pos, ref)`` reduce ``site_an`` via
    ``MAX``, so any single above-floor record qualifies the site for absence pruning.
    """
    pos_bytes_set = frozenset(str(p).encode("ascii") for p in target_positions)
    af_n = 0
    an_n = 0
    best_an: dict[tuple[int, str], int] = {}
    write = out_handle.write  # type: ignore[attr-defined]

    def _fmt(val: float | None) -> str:
        return "" if val is None else repr(val)

    for line in stream:
        af_row, an_row, max_poisoned = _parse_gnomad_genome_line_detail(
            line, chrom, target_positions, pos_bytes_set
        )
        if af_row is not None:
            c, p, r, a, af, grp, max_g = af_row
            max_cell = "!" if max_poisoned else _fmt(max_g)
            write(f"AF\t{c}\t{p}\t{r}\t{a}\t{_fmt(af)}\t{_fmt(grp)}\t{max_cell}\n")
            af_n += 1
        if an_row is not None:
            _, p, r, an = an_row
            prev = best_an.get((p, r))
            if prev is None or an > prev:
                best_an[(p, r)] = an

    for (p, r), an in sorted(best_an.items()):
        write(f"AN\t{chrom}\t{p}\t{r}\t{an}\n")
        an_n += 1
    return af_n, an_n


def extract_chrom_to_tsv(
    chrom: str,
    target_positions: dict[int, set[str]],
    out_tsv: Path,
    *,
    local_dir: Path | None,
    base_url: str,
) -> tuple[str, int, int, float]:
    """Stream one chromosome VCF (local or HTTPS) and write filtered TSV atomically."""
    t0 = time.monotonic()
    if not target_positions:
        tmp_path = out_tsv.with_name(f"{out_tsv.name}.tmp")
        tmp_path.write_text("", encoding="utf-8")
        tmp_path.replace(out_tsv)
        return chrom, 0, 0, 0.0

    tmp_path = out_tsv.with_name(f"{out_tsv.name}.tmp")
    attempts = 1 if local_dir is not None else _MAX_RETRIES
    last_err: Exception | None = None

    for attempt in range(1, attempts + 1):
        try:
            tmp_path.unlink(missing_ok=True)
            if local_dir is not None:
                vcf_path = local_dir / GNOMAD_GENOMES_FILENAME.format(chrom=chrom)
                if not vcf_path.exists():
                    plain = vcf_path.with_suffix("")
                    if plain.exists():
                        vcf_path = plain
                    else:
                        raise FileNotFoundError(f"Missing local gnomAD VCF: {vcf_path}")
                if vcf_path.suffix in (".gz", ".bgz"):
                    dec_cmd = _decompressor_cmd(vcf_path)
                    with (
                        subprocess.Popen(
                            dec_cmd, stdout=subprocess.PIPE, bufsize=1 << 20
                        ) as dec_proc,
                        tmp_path.open("w", encoding="utf-8", buffering=1 << 20) as out_fh,
                    ):
                        assert dec_proc.stdout is not None
                        af_n, an_n = _write_tsv_stream(
                            dec_proc.stdout, chrom, target_positions, out_fh
                        )
                    if dec_proc.returncode != 0:
                        raise OSError(
                            f"decompression failed for {vcf_path} (exit {dec_proc.returncode})"
                        )
                else:
                    with (
                        vcf_path.open("rb", buffering=1 << 20) as in_fh,
                        tmp_path.open("w", encoding="utf-8", buffering=1 << 20) as out_fh,
                    ):
                        af_n, an_n = _write_tsv_stream(in_fh, chrom, target_positions, out_fh)
            else:
                url = base_url.format(chrom=chrom)
                _validate_https_url(url)
                curl_bin = shutil.which("curl")
                if curl_bin is None:
                    raise SystemExit("curl is required on PATH to stream gnomAD URLs.")
                curl_cmd = _curl_command(curl_bin, url)
                dec_cmd = _decompressor_cmd(None)
                with (
                    subprocess.Popen(curl_cmd, stdout=subprocess.PIPE) as curl_proc,
                    subprocess.Popen(
                        dec_cmd,
                        stdin=curl_proc.stdout,
                        stdout=subprocess.PIPE,
                        bufsize=1 << 20,
                    ) as dec_proc,
                    tmp_path.open("w", encoding="utf-8", buffering=1 << 20) as out_fh,
                ):
                    if curl_proc.stdout is not None:
                        curl_proc.stdout.close()
                    assert dec_proc.stdout is not None
                    af_n, an_n = _write_tsv_stream(
                        dec_proc.stdout, chrom, target_positions, out_fh
                    )
                if curl_proc.returncode != 0 or dec_proc.returncode != 0:
                    code = (
                        curl_proc.returncode if curl_proc.returncode != 0 else dec_proc.returncode
                    )
                    raise OSError(f"streaming {url} failed with exit code {code}")

            tmp_path.replace(out_tsv)
            elapsed = time.monotonic() - t0
            logger.info("chr%s: %d AF rows, %d AN sites (%.1fs)", chrom, af_n, an_n, elapsed)
            return chrom, af_n, an_n, elapsed
        except (SystemExit, ValueError):
            tmp_path.unlink(missing_ok=True)
            raise
        except Exception as exc:
            tmp_path.unlink(missing_ok=True)
            last_err = exc
            if attempt < attempts:
                logger.warning(
                    "chr%s attempt %d/%d failed (%s); retrying...", chrom, attempt, attempts, exc
                )
                time.sleep(5 * attempt)
            else:
                raise RuntimeError(
                    f"chr{chrom} extraction failed after {attempts} attempts"
                ) from last_err

    raise AssertionError("unreachable")  # pragma: no cover


def _iter_tsv_rows(tsv_paths: list[Path]) -> tuple[Iterator[AfRow], Iterator[AnRow]]:
    """Create lazy AF and AN row iterators over per-chromosome TSV shards."""

    def _opt_float(s: str) -> float | None:
        if not s:
            return None
        if s == "!":
            return math.nan
        return float(s)

    def _af_iter() -> Iterator[AfRow]:
        for path in tsv_paths:
            with path.open("r", encoding="utf-8") as fh:
                for line in fh:
                    if not line.startswith("AF\t"):
                        continue
                    _, chrom, pos_s, ref, alt, af_s, grp_s, max_s = line.rstrip("\n").split("\t")
                    yield (
                        chrom,
                        int(pos_s),
                        ref,
                        alt,
                        _opt_float(af_s),
                        _opt_float(grp_s),
                        _opt_float(max_s),
                    )

    def _an_iter() -> Iterator[AnRow]:
        for path in tsv_paths:
            with path.open("r", encoding="utf-8") as fh:
                for line in fh:
                    if not line.startswith("AN\t"):
                        continue
                    _, chrom, pos_s, ref, an_s = line.rstrip("\n").split("\t")
                    yield (chrom, int(pos_s), ref, int(an_s))

    return _af_iter(), _an_iter()


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _gzip_atomic(src: Path, dst: Path) -> str:
    """Compress ``src`` to ``dst`` deterministically via ``.tmp`` + ``replace()``."""
    tmp = dst.with_name(f"{dst.name}.tmp")
    try:
        with (
            src.open("rb") as f_in,
            tmp.open("wb") as raw_out,
            gzip.GzipFile(
                filename="", mode="wb", fileobj=raw_out, compresslevel=9, mtime=0
            ) as f_out,
        ):
            shutil.copyfileobj(f_in, f_out, length=1 << 20)
        tmp.replace(dst)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    return _sha256(dst)


def _universe_digest(universe: dict[str, dict[int, set[str]]]) -> str:
    """Deterministic SHA-256 digest of the target GRCh38 locus universe."""
    digest = hashlib.sha256()
    for chrom in sorted(universe):
        for pos in sorted(universe[chrom]):
            refs = ",".join(sorted(universe[chrom][pos]))
            digest.update(f"{chrom}\t{pos}\t{refs}\n".encode("ascii"))
    return digest.hexdigest()


def _load_manifest(path: Path) -> dict[str, object] | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def _write_manifest(path: Path, payload: dict[str, object]) -> None:
    tmp = path.with_name(f"{path.name}.tmp")
    tmp.write_text(json.dumps(payload, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(path)


def _resolve_local_vcf(local_dir: Path, chrom: str) -> Path | None:
    """Resolve local chromosome VCF path (``.vcf.bgz`` or uncompressed ``.vcf``)."""
    vcf_path = local_dir / GNOMAD_GENOMES_FILENAME.format(chrom=chrom)
    if vcf_path.exists():
        return vcf_path
    plain = vcf_path.with_suffix("")
    return plain if plain.exists() else None


def _local_input_fingerprint(local_dir: Path, chromosomes: list[str]) -> dict[str, list[object]]:
    """Per-chromosome local file metadata ``(name, size, mtime_ns)`` for manifest invalidation."""
    fp: dict[str, list[object]] = {}
    for chrom in sorted(chromosomes):
        vcf_path = _resolve_local_vcf(local_dir, chrom)
        if vcf_path is not None:
            st = vcf_path.stat()
            fp[chrom] = [vcf_path.name, st.st_size, st.st_mtime_ns]
        else:
            fp[chrom] = []
    return fp


@contextlib.contextmanager
def _builder_lock(lock_path: Path) -> Iterator[None]:
    """Acquire an exclusive OS file lock on ``lock_path`` through shard consumption."""
    fh = lock_path.open("a+b")
    try:
        if os.name == "nt":  # pragma: no cover - Windows-only locking path
            import msvcrt

            fh.seek(0)
            msvcrt.locking(fh.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl

            fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
        yield
    finally:
        with contextlib.suppress(OSError):
            if os.name == "nt":  # pragma: no cover - Windows-only unlocking path
                import msvcrt

                fh.seek(0)
                msvcrt.locking(fh.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl

                fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
        fh.close()


def _cleanup_owned_work(owned_work: Path) -> None:
    """Remove only verified builder-owned files inside ``owned_work``; never rmtree blindly.

    The persistent lock file lives outside ``owned_work`` and is never unlinked.
    """
    marker = owned_work / _OWNERSHIP_MARKER
    if not marker.exists():
        return
    for pattern in ("chr*.tsv", "chr*.tsv.tmp"):
        for path in owned_work.glob(pattern):
            path.unlink(missing_ok=True)
    for name in (
        _MANIFEST_FILENAME,
        f"{_MANIFEST_FILENAME}.tmp",
        ".build.lock",
    ):
        (owned_work / name).unlink(missing_ok=True)
    if not any(p != marker for p in owned_work.iterdir()):
        marker.unlink(missing_ok=True)
        with contextlib.suppress(OSError):
            owned_work.rmdir()


def build_cache(
    *,
    data_dir: Path,
    output_path: Path,
    local_dir: Path | None = None,
    base_url: str = GNOMAD_GENOMES_BASE_URL,
    chromosomes: list[str] | None = None,
    workers: int = 6,
    work_dir: Path | None = None,
    write_gzip: bool = False,
    keep_work: bool = False,
    version: str = "gnomAD v4.1 genomes",
    downloaded_at: str | None = None,
) -> tuple[int, int, str | None]:
    """End-to-end cache builder returning ``(af_rows, an_sites, gz_sha256_or_None)``."""
    if local_dir is None:
        if "{chrom}" not in base_url:
            raise SystemExit(f"--base-url must contain '{{chrom}}' placeholder: {base_url!r}")
        _validate_https_url(base_url.format(chrom="1"))

    selected = list(ALL_CHROMOSOMES) if chromosomes is None else list(chromosomes)
    unknown = [c for c in selected if c not in _SUPPORTED_CHROMS]
    if unknown:
        raise SystemExit(f"Unsupported chromosome(s): {', '.join(unknown)}")

    universe = collect_locus_universe(data_dir)
    parent_work = work_dir or output_path.parent / "gwas_genome_af_work"
    parent_work.mkdir(parents=True, exist_ok=True)
    owned_work = parent_work / _BUILDER_WORK_SUBDIR
    lock_path = parent_work / _LOCK_FILENAME

    # Hold one persistent lock outside the removable child dir across ownership
    # checks, extraction, SQLite consumption, and cleanup; never unlink lock_path.
    with _builder_lock(lock_path):
        marker = owned_work / _OWNERSHIP_MARKER
        if owned_work.exists():
            if not owned_work.is_dir():
                raise SystemExit(f"Refusing to adopt non-directory scratch path {owned_work}")
            if not marker.exists() and any(owned_work.iterdir()):
                raise SystemExit(
                    f"Refusing to adopt pre-existing non-builder directory {owned_work}; "
                    "remove it or choose another --work-dir."
                )
        else:
            owned_work.mkdir(parents=True, exist_ok=True)
        marker.write_text("allelix-gwas-genome-af-builder\n", encoding="utf-8")

        manifest_path = owned_work / _MANIFEST_FILENAME
        source_id = str(local_dir.resolve()) if local_dir is not None else base_url
        expected_manifest: dict[str, object] = {
            "extractor_version": _EXTRACTOR_VERSION,
            "source": source_id,
            "universe_sha256": _universe_digest(universe),
            "version": version,
        }
        if local_dir is not None:
            expected_manifest["local_inputs"] = _local_input_fingerprint(local_dir, selected)

        try:
            can_reuse = keep_work and _load_manifest(manifest_path) == expected_manifest
            if not can_reuse:
                for stale in owned_work.glob("chr*.tsv*"):
                    stale.unlink(missing_ok=True)
                _write_manifest(manifest_path, expected_manifest)

            to_run: list[tuple[str, Path]] = []
            tsv_paths: list[Path] = []
            for chrom in selected:
                tsv = owned_work / f"chr{chrom}.tsv"
                tsv_paths.append(tsv)
                if can_reuse and tsv.exists():
                    logger.info("chr%s: reusing %s", chrom, tsv)
                else:
                    to_run.append((chrom, tsv))

            if to_run:
                max_workers = max(1, min(workers, len(to_run)))
                if max_workers == 1:
                    for chrom, tsv in to_run:
                        extract_chrom_to_tsv(
                            chrom,
                            universe.get(chrom, {}),
                            tsv,
                            local_dir=local_dir,
                            base_url=base_url,
                        )
                else:
                    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as pool:
                        futures = {
                            pool.submit(
                                extract_chrom_to_tsv,
                                chrom,
                                universe.get(chrom, {}),
                                tsv,
                                local_dir=local_dir,
                                base_url=base_url,
                            ): chrom
                            for chrom, tsv in to_run
                        }
                        for fut in concurrent.futures.as_completed(futures):
                            fut.result()

            af_iter, an_iter = _iter_tsv_rows(tsv_paths)
            source_url = str(local_dir) if local_dir is not None else base_url
            stamp = downloaded_at or _dt.datetime.now(_dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
            af_count, an_count = write_gwas_genome_af_db(
                af_iter,
                an_iter,
                output_path,
                version=version,
                source_url=source_url,
                downloaded_at=stamp,
            )
            logger.info(
                "wrote %s: %d AF rows, %d AN sites (%.2f MB)",
                output_path,
                af_count,
                an_count,
                output_path.stat().st_size / (1024 * 1024),
            )

            gz_sha: str | None = None
            if write_gzip:
                gz_path = output_path.with_name(f"{output_path.name}.gz")
                gz_sha = _gzip_atomic(output_path, gz_path)
                logger.info(
                    "wrote %s: %.2f MB sha256=%s",
                    gz_path,
                    gz_path.stat().st_size / (1024 * 1024),
                    gz_sha,
                )
            return af_count, an_count, gz_sha
        finally:
            if not keep_work:
                _cleanup_owned_work(owned_work)


def main() -> None:
    """CLI entrypoint."""
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--data-dir", type=Path, required=True, help="annotator cache directory")
    ap.add_argument(
        "--output",
        type=Path,
        default=Path(GWAS_GENOME_AF_DB_FILENAME),
        help="output SQLite cache path",
    )
    ap.add_argument(
        "--local-dir",
        type=Path,
        default=None,
        help="directory of local gnomad.genomes.v4.1.sites.chr*.vcf.bgz files",
    )
    ap.add_argument(
        "--base-url",
        default=GNOMAD_GENOMES_BASE_URL,
        help="HTTPS URL template containing {chrom}",
    )
    ap.add_argument(
        "--chromosomes",
        default=None,
        help="comma-separated subset of chromosomes (default: all 24)",
    )
    ap.add_argument("--workers", type=int, default=6, help="parallel chromosome streams")
    ap.add_argument("--work-dir", type=Path, default=None, help="scratch directory")
    ap.add_argument("--gzip", action="store_true", help="also write OUTPUT.gz and log SHA-256")
    ap.add_argument(
        "--keep-work", action="store_true", help="keep scratch TSVs for resumable retry"
    )
    ap.add_argument(
        "--downloaded-at",
        default=None,
        help="fixed UTC ISO-8601 timestamp for reproducible SQLite/gzip builds",
    )
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")

    chroms = (
        [c.strip().removeprefix("chr") for c in args.chromosomes.split(",") if c.strip()]
        if args.chromosomes
        else None
    )
    build_cache(
        data_dir=args.data_dir,
        output_path=args.output,
        local_dir=args.local_dir,
        base_url=args.base_url,
        chromosomes=chroms,
        workers=args.workers,
        work_dir=args.work_dir,
        write_gzip=args.gzip,
        keep_work=args.keep_work,
        downloaded_at=args.downloaded_at,
    )


if __name__ == "__main__":
    main()
