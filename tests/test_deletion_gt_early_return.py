# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A symbolic deletion without a usable span keeps the early return before GT conversion."""

from __future__ import annotations

from typing import TYPE_CHECKING

import pytest

from allelix.parsers import vcf

if TYPE_CHECKING:
    from pathlib import Path


@pytest.mark.parametrize("info", [".", "END=bad", "END=100", "END=99", "SVLEN=--5"])
@pytest.mark.parametrize("index", ["²", "9" * 4301], ids=["superscript", "overlong"])
def test_no_deletion_span_does_not_convert_an_unusable_gt(
    tmp_path: Path, info: str, index: str
) -> None:
    """Reference watching must read through a row with no deletion interval."""
    path = tmp_path / "synthetic.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"1\t100\t.\tG\t<DEL>\t.\tPASS\t{info}\tGT\tx/{index}\n"
        "1\t200\trs1\tG\tA\t.\tPASS\t.\tGT\t0/1\n"
    )
    parser = vcf.VcfParser()
    parser.watch_reference_targets({"1": [150]})
    calls = list(parser.parse(path))
    assert [(v.position, v.allele1, v.allele2) for v in calls] == [(200, "G", "A")]


@pytest.mark.parametrize(
    ("gt", "expected"),
    [("0/1", (101, 150)), ("1/0", (101, 150)), ("0/0", None), ("./.", (101, 150))],
)
def test_a_usable_deletion_span_keeps_the_selected_genotype_rule(
    gt: str, expected: tuple[int, int] | None
) -> None:
    """Carried or unknown deletion alleles still block a valid interval."""
    cols = ["1", "100", ".", "G", "<DEL>", ".", "PASS", "END=150", "GT", gt]
    gate = vcf.VcfQualityStats(kept_filtered=False, min_gq=20)
    assert vcf._deletion_span_for(cols, 100, 0, gate) == expected
