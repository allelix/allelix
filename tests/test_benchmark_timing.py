# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Offline unit tests for scripts/benchmark_timing.py."""

from __future__ import annotations

import gzip
import json
import sys
from typing import TYPE_CHECKING

import pytest

from scripts import benchmark_timing as bt

if TYPE_CHECKING:
    from pathlib import Path


def _write_baselines_json(path: Path) -> Path:
    payload = {
        "box": {"cpus": 2, "mem_kib": 4009852},
        "cells": [
            {
                "cell": "stats",
                "version": "head",
                "n": 3,
                "median_wall_s": 348.49,
                "min_wall_s": 348.32,
                "max_wall_s": 393.17,
                "median_max_rss_kib": 110336,
                "commit": "1d5fbe04",
            },
            {
                "cell": "analyze",
                "version": "head",
                "n": 3,
                "median_wall_s": 741.53,
                "median_max_rss_kib": 642848,
                "commit": "1d5fbe04",
            },
            {
                "cell": "stats",
                "version": "v271",
                "n": 3,
                "median_wall_s": 353.22,
                "median_max_rss_kib": 78632,
                "commit": "7e60c616",
            },
        ],
    }
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def _write_baselines_tsv(path: Path) -> Path:
    path.write_text(
        "cell\tversion\tn\tmedian_wall_s\tmin_wall_s\tmax_wall_s\tmedian_max_rss_kib\t"
        "input\tinput_sha256\tcommit\tallelix_tree\tdata\n"
        "stats\thead\t3\t348.49\t348.32\t393.17\t110336\tsynthetic\tdeadbeef\t1d5fbe04\taaa\tbbb\n"
        "stats\tv271\t3\t353.22\t345.38\t359.93\t78632\tsynthetic\tdeadbeef\t7e60c616\tccc\tddd\n",
        encoding="utf-8",
    )
    return path


@pytest.mark.parametrize("fmt", ["json", "tsv"])
def test_load_baselines_filters_by_version(tmp_path: Path, fmt: str) -> None:
    path = (
        _write_baselines_json(tmp_path / "baselines.json")
        if fmt == "json"
        else _write_baselines_tsv(tmp_path / "baselines.tsv")
    )
    head = bt.load_baselines(path, version="head")
    assert "stats" in head
    assert head["stats"].median_wall_s == pytest.approx(348.49)
    assert head["stats"].median_max_rss_kib == 110336

    v271 = bt.load_baselines(path, version="v271")
    assert v271["stats"].median_wall_s == pytest.approx(353.22)
    assert v271["stats"].median_max_rss_kib == 78632


@pytest.mark.parametrize("compressed", [False, True])
def test_slice_vcf_keeps_headers_and_exact_record_limit(tmp_path: Path, compressed: bool) -> None:
    content = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "".join(f"1\t{100 + i}\trs{i}\tA\tG\t50\tPASS\t.\tGT\t0/1\n" for i in range(10))
    )
    src = tmp_path / ("in.vcf.gz" if compressed else "in.vcf")
    if compressed:
        with gzip.open(src, "wt", encoding="utf-8") as handle:
            handle.write(content)
    else:
        src.write_text(content, encoding="utf-8")

    dst = tmp_path / "sliced.vcf"
    count = bt.slice_vcf(src, dst, max_variants=3)
    assert count == 3
    lines = dst.read_text(encoding="utf-8").splitlines()
    assert lines[:3] == [
        "##fileformat=VCFv4.2",
        "##contig=<ID=1,length=248956422>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    assert len(lines) == 6
    assert lines[-1].startswith("1\t102\trs2\t")


def test_check_disk_floor_enforces_minimum(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake_low = bt.shutil._ntuple_diskusage(
        total=100 * 1024**3, used=90 * 1024**3, free=10 * 1024**3
    )
    monkeypatch.setattr(bt.shutil, "disk_usage", lambda _p: fake_low)
    with pytest.raises(RuntimeError, match=r"below required 15\.0 GiB floor"):
        bt.check_disk_floor(tmp_path, min_free_gib=15.0)

    fake_ok = bt.shutil._ntuple_diskusage(
        total=100 * 1024**3, used=50 * 1024**3, free=50 * 1024**3
    )
    monkeypatch.setattr(bt.shutil, "disk_usage", lambda _p: fake_ok)
    assert bt.check_disk_floor(tmp_path, min_free_gib=15.0) == pytest.approx(50.0)


def test_compare_results_and_markdown_table(tmp_path: Path) -> None:
    baselines = bt.load_baselines(
        _write_baselines_json(tmp_path / "baselines.json"), version="head"
    )
    measured = [
        bt.MeasuredCell("stats", wall_s=310.0, max_rss_kib=102400, exit_code=0, command=["stats"]),
        bt.MeasuredCell(
            "analyze", wall_s=900.0, max_rss_kib=900000, exit_code=0, command=["analyze"]
        ),
        bt.MeasuredCell(
            "extract", wall_s=12.5, max_rss_kib=51200, exit_code=0, command=["extract"]
        ),
        bt.MeasuredCell(
            "export_plink", wall_s=1.0, max_rss_kib=1024, exit_code=2, command=["export"]
        ),
    ]
    rows = bt.compare_results(measured, baselines)
    by_cell = {r.cell: r for r in rows}
    assert by_cell["stats"].status == "OK"
    assert by_cell["stats"].wall_ratio == pytest.approx(310.0 / 348.49, abs=0.002)
    assert by_cell["analyze"].status == "WARN:SLOW,HIGH_RSS"
    assert by_cell["extract"].status == "NO_BASELINE"
    assert by_cell["export_plink"].status == "FAIL (exit 2)"

    table = bt.format_markdown_table(rows)
    assert "| `stats` |" in table
    assert "WARN:SLOW,HIGH_RSS" in table
    assert "NO_BASELINE" in table


def test_measure_command_captures_wall_and_exit_code() -> None:
    result = bt.measure_command(
        [sys.executable, "-c", "sum(range(10000))"],
        cell="stats",
        max_cpus=2,
    )
    assert result.exit_code == 0
    assert result.wall_s >= 0.0
    assert result.max_rss_kib > 0


def test_cli_compare_only_mode(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    baseline_path = _write_baselines_json(tmp_path / "baselines.json")
    saved = tmp_path / "run.json"
    saved.write_text(
        json.dumps(
            {
                "measured": [
                    {
                        "cell": "stats",
                        "wall_s": 300.0,
                        "max_rss_kib": 100000,
                        "exit_code": 0,
                        "command": ["allelix", "stats"],
                        "sliced_variants": 500000,
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    code = bt.main(["--compare-only", str(saved), "--baseline", str(baseline_path)])
    assert code == 0
    out = capsys.readouterr().out
    assert "| `stats` |" in out
    assert "| OK |" in out
