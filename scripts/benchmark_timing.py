#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Single-run timing and RSS benchmark harness for Allelix.

Runs selected Allelix CLI commands once (either on a fast N-variant VCF slice
for relative ratios or on a full genome input), captures wall time and peak
RSS, enforces host disk-space and CPU limits, and compares results against a
recorded ``baselines.json`` or ``baselines.tsv`` reference file.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import json
import os
import platform
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import TextIO

DEFAULT_SLICE_VARIANTS = 500_000
DEFAULT_MIN_FREE_GIB = 15.0
DEFAULT_MAX_CPUS = 4
DEFAULT_WARN_WALL_RATIO = 1.15
DEFAULT_WARN_RSS_RATIO = 1.20
DEFAULT_CELLS = ("stats", "analyze", "analyze_vcf_out")
SUPPORTED_CELLS = (
    "stats",
    "analyze",
    "analyze_vcf_out",
    "extract",
    "export_plink",
    "analyze_small",
)


@dataclass(frozen=True)
class BaselineCell:
    """One recorded baseline cell from ``baselines.json`` or ``baselines.tsv``."""

    cell: str
    version: str
    median_wall_s: float
    median_max_rss_kib: int
    min_wall_s: float | None = None
    max_wall_s: float | None = None
    n: int = 1
    commit: str = ""
    input_label: str = ""
    input_sha256: str = ""


@dataclass(frozen=True)
class MeasuredCell:
    """One single-run measurement captured by this harness."""

    cell: str
    wall_s: float
    max_rss_kib: int
    exit_code: int
    command: list[str]
    sliced_variants: int | None = None


@dataclass(frozen=True)
class CellComparison:
    """Comparison of a measured cell against its recorded baseline cell."""

    cell: str
    wall_s: float
    baseline_wall_s: float | None
    wall_ratio: float | None
    max_rss_kib: int
    baseline_rss_kib: int | None
    rss_ratio: float | None
    status: str


def check_disk_floor(path: Path, min_free_gib: float = DEFAULT_MIN_FREE_GIB) -> float:
    """Return available GiB on ``path``'s filesystem or raise ``RuntimeError`` below floor."""
    probe = path if path.exists() else path.parent
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    usage = shutil.disk_usage(probe)
    free_gib = usage.free / (1024**3)
    if free_gib < min_free_gib:
        msg = (
            f"Refusing benchmark run: {free_gib:.2f} GiB free at {probe}, "
            f"below required {min_free_gib:.1f} GiB floor."
        )
        raise RuntimeError(msg)
    return free_gib


def load_baselines(path: Path, *, version: str = "head") -> dict[str, BaselineCell]:
    """Load recorded timing baselines for ``version`` from JSON or TSV."""
    if path.suffix.lower() == ".tsv":
        return _load_baselines_tsv(path, version=version)
    return _load_baselines_json(path, version=version)


def _load_baselines_json(path: Path, *, version: str) -> dict[str, BaselineCell]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    raw_cells = payload.get("cells") if isinstance(payload, dict) else None
    if not isinstance(raw_cells, list):
        msg = f"{path}: expected top-level object with 'cells' list"
        raise ValueError(msg)
    out: dict[str, BaselineCell] = {}
    for row in raw_cells:
        if not isinstance(row, dict) or row.get("version") != version:
            continue
        cell_name = str(row["cell"])
        out[cell_name] = BaselineCell(
            cell=cell_name,
            version=str(row["version"]),
            median_wall_s=float(row["median_wall_s"]),
            median_max_rss_kib=int(row["median_max_rss_kib"]),
            min_wall_s=float(row["min_wall_s"]) if row.get("min_wall_s") is not None else None,
            max_wall_s=float(row["max_wall_s"]) if row.get("max_wall_s") is not None else None,
            n=int(row.get("n", 1)),
            commit=str(row.get("commit", "")),
            input_label=str(row.get("input", "")),
            input_sha256=str(row.get("input_sha256", "")),
        )
    return out


def _load_baselines_tsv(path: Path, *, version: str) -> dict[str, BaselineCell]:
    out: dict[str, BaselineCell] = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row.get("version") != version:
                continue
            cell_name = row["cell"]
            out[cell_name] = BaselineCell(
                cell=cell_name,
                version=row["version"],
                median_wall_s=float(row["median_wall_s"]),
                median_max_rss_kib=int(row["median_max_rss_kib"]),
                min_wall_s=float(row["min_wall_s"]) if row.get("min_wall_s") else None,
                max_wall_s=float(row["max_wall_s"]) if row.get("max_wall_s") else None,
                n=int(row.get("n") or 1),
                commit=row.get("commit", ""),
                input_label=row.get("input", ""),
                input_sha256=row.get("input_sha256", ""),
            )
    return out


def _open_text_read(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def slice_vcf(source: Path, dest: Path, max_variants: int) -> int:
    """Copy all VCF headers and up to ``max_variants`` data records into ``dest``.

    Returns the number of data records written. Streams line-by-line so
    multi-gigabyte inputs keep constant memory.
    """
    if max_variants <= 0:
        msg = f"max_variants must be positive, got {max_variants}"
        raise ValueError(msg)
    written = 0
    with _open_text_read(source) as src, dest.open("w", encoding="utf-8", newline="\n") as out:
        for line in src:
            if line.startswith("#"):
                out.write(line)
                continue
            if written >= max_variants:
                break
            out.write(line)
            written += 1
    return written


def sha256_file(path: Path) -> str:
    """Return the hex SHA-256 digest of ``path`` using 1 MiB streaming reads."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _capped_env(max_cpus: int) -> dict[str, str]:
    """Build subprocess environment capping thread pools to ``max_cpus``."""
    cap = str(max(1, max_cpus))
    env = os.environ.copy()
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        env[var] = cap
    return env


def measure_command(
    cmd: list[str],
    *,
    cell: str,
    cwd: Path | None = None,
    max_cpus: int = DEFAULT_MAX_CPUS,
    sliced_variants: int | None = None,
) -> MeasuredCell:
    """Execute ``cmd`` once and capture wall time (seconds) and peak RSS (KiB)."""
    env = _capped_env(max_cpus)
    gnu_time = shutil.which("/usr/bin/time") or shutil.which("gtime")
    if gnu_time is not None:
        with tempfile.NamedTemporaryFile(mode="r", encoding="utf-8", delete=False) as tmp:
            metrics_path = Path(tmp.name)
        try:
            wrapped = [gnu_time, "-f", "%e\t%M", "-o", str(metrics_path), *cmd]
            start = time.perf_counter()
            proc = subprocess.run(
                wrapped,
                cwd=cwd,
                env=env,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            fallback_wall = time.perf_counter() - start
            raw = metrics_path.read_text(encoding="utf-8").strip().splitlines()
            wall_s = fallback_wall
            rss_kib = 0
            if raw:
                parts = raw[-1].split("\t")
                if len(parts) == 2:
                    wall_s = float(parts[0])
                    rss_kib = int(parts[1])
            return MeasuredCell(
                cell=cell,
                wall_s=round(wall_s, 3),
                max_rss_kib=rss_kib,
                exit_code=proc.returncode,
                command=list(cmd),
                sliced_variants=sliced_variants,
            )
        finally:
            metrics_path.unlink(missing_ok=True)

    start = time.perf_counter()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    wall_s = time.perf_counter() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    # Linux reports ru_maxrss in KiB; macOS reports bytes.
    raw_rss = max(0, after.ru_maxrss - before.ru_maxrss) or after.ru_maxrss
    rss_kib = raw_rss // 1024 if sys.platform == "darwin" else raw_rss
    return MeasuredCell(
        cell=cell,
        wall_s=round(wall_s, 3),
        max_rss_kib=int(rss_kib),
        exit_code=proc.returncode,
        command=list(cmd),
        sliced_variants=sliced_variants,
    )


def build_cell_command(
    cell: str,
    *,
    allelix_bin: str,
    input_path: Path,
    data_dir: Path,
    work_dir: Path,
    build: str,
    extract_rsids: str = "rs1801133,rs429358",
) -> list[str]:
    """Construct the Allelix CLI invocation for a single benchmark ``cell``."""
    base_data = ["--data-dir", str(data_dir)]
    if cell == "stats":
        return [allelix_bin, "stats", str(input_path)]
    if cell in ("analyze", "analyze_small"):
        out_json = work_dir / f"{cell}.json"
        return [
            allelix_bin,
            "analyze",
            str(input_path),
            *base_data,
            "--no-update",
            "--build",
            build,
            "--output",
            str(out_json),
        ]
    if cell == "analyze_vcf_out":
        out_json = work_dir / "analyze_vcf_out.json"
        out_vcf = work_dir / "analyze_vcf_out.vcf"
        return [
            allelix_bin,
            "analyze",
            str(input_path),
            *base_data,
            "--no-update",
            "--build",
            build,
            "--output",
            str(out_json),
            "--vcf-out",
            str(out_vcf),
        ]
    if cell == "extract":
        return [
            allelix_bin,
            "extract",
            str(input_path),
            "--rsids",
            extract_rsids,
            *base_data,
            "--no-update",
            "--build",
            build,
        ]
    if cell == "export_plink":
        prefix = work_dir / "export_plink"
        return [
            allelix_bin,
            "export",
            "plink",
            str(input_path),
            "--output-prefix",
            str(prefix),
            "--build",
            build,
        ]
    msg = f"Unsupported benchmark cell {cell!r}; expected one of {SUPPORTED_CELLS}"
    raise ValueError(msg)


def compare_results(
    measured: list[MeasuredCell],
    baselines: dict[str, BaselineCell],
    *,
    warn_wall_ratio: float = DEFAULT_WARN_WALL_RATIO,
    warn_rss_ratio: float = DEFAULT_WARN_RSS_RATIO,
) -> list[CellComparison]:
    """Compare measured single-run cells against loaded baseline cells."""
    comparisons: list[CellComparison] = []
    for item in measured:
        base = baselines.get(item.cell)
        if item.exit_code != 0:
            status = f"FAIL (exit {item.exit_code})"
            wall_ratio = None
            rss_ratio = None
        elif base is None:
            status = "NO_BASELINE"
            wall_ratio = None
            rss_ratio = None
        else:
            wall_ratio = item.wall_s / base.median_wall_s if base.median_wall_s > 0 else None
            rss_ratio = (
                item.max_rss_kib / base.median_max_rss_kib if base.median_max_rss_kib > 0 else None
            )
            flags: list[str] = []
            if wall_ratio is not None and wall_ratio > warn_wall_ratio:
                flags.append("SLOW")
            if rss_ratio is not None and rss_ratio > warn_rss_ratio:
                flags.append("HIGH_RSS")
            status = "WARN:" + ",".join(flags) if flags else "OK"
        comparisons.append(
            CellComparison(
                cell=item.cell,
                wall_s=item.wall_s,
                baseline_wall_s=base.median_wall_s if base else None,
                wall_ratio=round(wall_ratio, 3) if wall_ratio is not None else None,
                max_rss_kib=item.max_rss_kib,
                baseline_rss_kib=base.median_max_rss_kib if base else None,
                rss_ratio=round(rss_ratio, 3) if rss_ratio is not None else None,
                status=status,
            )
        )
    return comparisons


def format_markdown_table(comparisons: list[CellComparison]) -> str:
    """Format comparison rows as a concise GitHub-flavored Markdown table."""
    lines = [
        "| Cell | Wall (s) | Baseline (s) | Wall Ratio | RSS (MiB) "
        "| Baseline RSS (MiB) | RSS Ratio | Status |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in comparisons:
        base_wall = f"{row.baseline_wall_s:.2f}" if row.baseline_wall_s is not None else "—"
        wall_ratio = f"{row.wall_ratio:.2f}x" if row.wall_ratio is not None else "—"
        rss_mib = f"{row.max_rss_kib / 1024:.1f}"
        base_rss = (
            f"{row.baseline_rss_kib / 1024:.1f}" if row.baseline_rss_kib is not None else "—"
        )
        rss_ratio = f"{row.rss_ratio:.2f}x" if row.rss_ratio is not None else "—"
        lines.append(
            f"| `{row.cell}` | {row.wall_s:.2f} | {base_wall} | {wall_ratio} | "
            f"{rss_mib} | {base_rss} | {rss_ratio} | {row.status} |"
        )
    return "\n".join(lines)


def _host_metadata(max_cpus: int) -> dict[str, object]:
    commit = ""
    git_res = subprocess.run(
        ["git", "rev-parse", "--short", "HEAD"],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
        check=False,
    )
    if git_res.returncode == 0:
        commit = git_res.stdout.strip()
    return {
        "measured_at_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "commit": commit,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "host_cpus": os.cpu_count() or 1,
        "cpu_cap": max_cpus,
    }


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Single-run timing and peak-RSS harness comparing Allelix commands against "
            "a recorded baselines.json or baselines.tsv."
        )
    )
    parser.add_argument(
        "--baseline",
        type=Path,
        default=None,
        help="Path to recorded baselines.json or baselines.tsv.",
    )
    parser.add_argument(
        "--baseline-version",
        default="head",
        help="Version tag inside the baseline file to compare against (default: head).",
    )
    parser.add_argument(
        "--compare-only",
        type=Path,
        default=None,
        help="Compare a previously saved harness JSON file against --baseline without running.",
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=None,
        help="Input VCF/VCF.gz or genotype file to benchmark.",
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=None,
        help="Allelix reference data directory (for analyze/extract cells).",
    )
    parser.add_argument(
        "--build",
        default="GRCh38",
        choices=("GRCh37", "GRCh38"),
        help="Genome build passed to Allelix commands (default: GRCh38).",
    )
    parser.add_argument(
        "--cells",
        nargs="+",
        default=list(DEFAULT_CELLS),
        choices=SUPPORTED_CELLS,
        help=f"Cells to run once each (default: {' '.join(DEFAULT_CELLS)}).",
    )
    parser.add_argument(
        "--slice-variants",
        type=int,
        default=DEFAULT_SLICE_VARIANTS,
        help=(
            f"Slice VCF inputs to first N variants for fast ratio runs (default: "
            f"{DEFAULT_SLICE_VARIANTS}; pass 0 for full-genome single run)."
        ),
    )
    parser.add_argument(
        "--allelix-bin",
        default="allelix",
        help="Allelix executable name or path (default: allelix).",
    )
    parser.add_argument(
        "--max-cpus",
        type=int,
        default=DEFAULT_MAX_CPUS,
        help=f"Thread-pool CPU cap for benchmark subprocesses (default: {DEFAULT_MAX_CPUS}).",
    )
    parser.add_argument(
        "--min-free-gib",
        type=float,
        default=DEFAULT_MIN_FREE_GIB,
        help=f"Minimum free disk space floor in GiB (default: {DEFAULT_MIN_FREE_GIB}).",
    )
    parser.add_argument(
        "--skip-disk-check",
        action="store_true",
        help="Bypass the free-disk-space floor guard.",
    )
    parser.add_argument(
        "--warn-wall-ratio",
        type=float,
        default=DEFAULT_WARN_WALL_RATIO,
        help=f"Wall-time regression warning ratio (default: {DEFAULT_WARN_WALL_RATIO}).",
    )
    parser.add_argument(
        "--warn-rss-ratio",
        type=float,
        default=DEFAULT_WARN_RSS_RATIO,
        help=f"Peak-RSS regression warning ratio (default: {DEFAULT_WARN_RSS_RATIO}).",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional path to write full JSON timing report.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for the single-run timing harness."""
    args = _parse_args(argv)
    baselines = (
        load_baselines(args.baseline, version=args.baseline_version)
        if args.baseline is not None
        else {}
    )

    if args.compare_only is not None:
        saved = json.loads(args.compare_only.read_text(encoding="utf-8"))
        measured = [MeasuredCell(**row) for row in saved.get("measured", [])]
        comparisons = compare_results(
            measured,
            baselines,
            warn_wall_ratio=args.warn_wall_ratio,
            warn_rss_ratio=args.warn_rss_ratio,
        )
        print(format_markdown_table(comparisons))
        return 1 if any(c.status.startswith("FAIL") for c in comparisons) else 0

    if args.input is None or not args.input.is_file():
        print("Error: --input must name an existing file.", file=sys.stderr)
        return 2
    needs_data = any(
        c in ("analyze", "analyze_vcf_out", "analyze_small", "extract") for c in args.cells
    )
    if needs_data and (args.data_dir is None or not args.data_dir.is_dir()):
        print(
            "Error: --data-dir must name an existing directory for selected cells.",
            file=sys.stderr,
        )
        return 2

    with tempfile.TemporaryDirectory(prefix="allelix-bench-") as tmp_str:
        work_dir = Path(tmp_str)
        if not args.skip_disk_check:
            check_disk_floor(work_dir, min_free_gib=args.min_free_gib)
            if args.json_out is not None:
                check_disk_floor(args.json_out, min_free_gib=args.min_free_gib)

        run_input = args.input
        sliced: int | None = None
        if args.slice_variants > 0 and args.input.name.endswith((".vcf", ".vcf.gz")):
            sliced_path = work_dir / "slice.vcf"
            sliced = slice_vcf(args.input, sliced_path, args.slice_variants)
            run_input = sliced_path

        measured_rows: list[MeasuredCell] = []
        for cell in args.cells:
            cmd = build_cell_command(
                cell,
                allelix_bin=args.allelix_bin,
                input_path=run_input,
                data_dir=args.data_dir or work_dir,
                work_dir=work_dir,
                build=args.build,
            )
            measured_rows.append(
                measure_command(
                    cmd,
                    cell=cell,
                    max_cpus=args.max_cpus,
                    sliced_variants=sliced,
                )
            )

        comparisons = compare_results(
            measured_rows,
            baselines,
            warn_wall_ratio=args.warn_wall_ratio,
            warn_rss_ratio=args.warn_rss_ratio,
        )
        print(format_markdown_table(comparisons))

        if args.json_out is not None:
            payload = {
                "host": _host_metadata(args.max_cpus),
                "input": str(args.input),
                "sliced_variants": sliced,
                "baseline_version": args.baseline_version if args.baseline else None,
                "measured": [asdict(m) for m in measured_rows],
                "comparisons": [asdict(c) for c in comparisons],
            }
            args.json_out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

        return 1 if any(m.exit_code != 0 for m in measured_rows) else 0


if __name__ == "__main__":
    raise SystemExit(main())
