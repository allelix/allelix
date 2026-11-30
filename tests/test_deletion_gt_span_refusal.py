# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Deletion-span inspection refuses unreadable GT indices without changing parser policy."""

from __future__ import annotations

import sys
from dataclasses import asdict
from typing import TYPE_CHECKING

import pytest

from allelix.parsers import vcf

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path


@pytest.fixture(params=["superscript", "overlong"])
def refused_index(request: pytest.FixtureRequest) -> Iterator[str]:
    """Exercise integer refusals independently of the process's digit-limit setting."""
    previous = sys.get_int_max_str_digits()
    sys.set_int_max_str_digits(640)
    cache = getattr(vcf, "_GT_SHAPES", {})
    cache.clear()
    try:
        yield "²" if request.param == "superscript" else "9" * 641
    finally:
        sys.set_int_max_str_digits(previous)
        cache.clear()


@pytest.mark.parametrize("info", [".", "END=150", "SVLEN=-50"])
@pytest.mark.parametrize("template", ["x/{bad}", "{bad}/x", "1|{bad}", "{bad}"])
def test_deletion_span_refuses_an_index_that_cannot_be_read(
    refused_index: str, info: str, template: str
) -> None:
    """Unreadable indices are skipped; a readable deletion copy still gives its span."""
    cols = [
        "1",
        "100",
        ".",
        "G",
        "<DEL>",
        ".",
        "PASS",
        info,
        "GT",
        template.format(bad=refused_index),
    ]
    stats = vcf.VcfQualityStats()
    before = asdict(stats)
    expected = (101, 150) if template == "1|{bad}" and info != "." else None
    assert vcf._deletion_span_for(cols, 100, 0, stats) == expected
    assert asdict(stats) == before


def _parse(path: Path, info: str, gt: str, quality: str) -> tuple[list, dict]:
    filt = "LowQual" if quality == "filter" else "PASS"
    ft = "LowQual" if quality == "sample_filter" else "PASS"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"1\t100\t.\tG\t<DEL>\t.\t{filt}\t{info}\tGT:FT\t{gt}:{ft}\n"
        "1\t200\trs1\tG\tA\t.\tPASS\t.\tGT:FT\t0/1:PASS\n"
    )
    parser = vcf.VcfParser()
    parser.watch({("1", 100)}, set())
    parser.watch_reference_targets({"1": [150]})
    calls = [(v.position, v.allele1, v.allele2) for v in parser.parse(path)]
    return calls, asdict(parser.quality_stats)


@pytest.mark.parametrize("info", ["END=150", "SVLEN=-50"])
@pytest.mark.parametrize("quality", ["pass", "filter", "sample_filter"])
def test_symbolic_early_return_keeps_its_calls_and_counters_with_a_span(
    tmp_path: Path, refused_index: str, info: str, quality: str
) -> None:
    """Span inspection must not override a symbolic or filtered record's earlier outcome."""
    expected_calls, expected_stats = _parse(tmp_path / "control.vcf", ".", "x/x", quality)
    assert expected_calls == [(200, "G", "A")]
    assert expected_stats["genotype_records"] == 1
    assert expected_stats["non_reference_calls"] == 1
    assert expected_stats["symbolic_rows"] == 1
    assert expected_stats["filtered_rows"] == int(quality != "pass")
    assert expected_stats["unusable_genotype_calls"] == 0
    # The leading x makes the original validity check short-circuit. A refused index
    # reached by the general parser is a separate policy, outside this span repair.
    for attempt in range(2):
        calls, stats = _parse(
            tmp_path / f"input-{attempt}.vcf", info, "x/" + refused_index, quality
        )
        assert calls == expected_calls
        assert stats == expected_stats
