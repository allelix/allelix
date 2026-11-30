# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A deletion's SVLEN that is not a plain number gives no span, and never stops the read.

A ``<DEL>`` without INFO ``END`` spans POS plus its ALT's absolute ``SVLEN``. A value that is not
ASCII digits after an optional sign (a superscript or Arabic-Indic digit), or one too long for
``int``, is no length: the record spans its REF alone, as it does without ``SVLEN``, in the
watcher's span, the deletion span and a whole parse.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import pytest

from allelix.parsers import vcf

if TYPE_CHECKING:
    from pathlib import Path

BAD = ["-" + chr(0xB2), "-" + chr(0x663), "-" + "9" * 4301, "9" * 5000, "--5", "-5-", "5x", ""]


def _cols(svlen: str) -> list[str]:
    return ["1", "100", ".", "A", "<DEL>", ".", "PASS", f"SVTYPE=DEL;SVLEN={svlen}", "GT", "0/1"]


@pytest.mark.parametrize("svlen", BAD)
def test_a_malformed_svlen_is_no_length(svlen: str):
    gate = vcf.VcfQualityStats(kept_filtered=False, min_gq=20)
    assert vcf._row_stop(_cols(svlen), 100) == 100
    assert vcf._deletion_span_for(_cols(svlen), 100, 0, gate) is None


@pytest.mark.parametrize(
    ("svlen", "stop"), [("-50", 150), ("50", 150), ("+7", 107), ("-3,-9", 103)]
)
def test_a_plain_svlen_still_gives_the_span(svlen: str, stop: int):
    gate = vcf.VcfQualityStats(kept_filtered=False, min_gq=20)
    assert vcf._row_stop(_cols(svlen), 100) == stop
    assert vcf._deletion_span_for(_cols(svlen), 100, 0, gate) == (101, stop)


def test_a_file_with_a_malformed_svlen_is_read_to_the_end(tmp_path: Path):
    path = tmp_path / "sv.vcf"
    rows = [
        ["1", "100", ".", "A", "<DEL>", ".", "PASS", f"SVTYPE=DEL;SVLEN={BAD[2]}", "GT", "0/1"],
        ["1", "200", "rs1", "G", "A", ".", "PASS", ".", "GT", "0/1"],
    ]
    header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    path.write_text(header + "".join("\t".join(r) + "\n" for r in rows))
    parser = vcf.VcfParser()
    parser.watch({("1", 100), ("1", 150), ("1", 200)}, set())
    calls = list(parser.parse(path))
    assert [(v.position, v.allele1, v.allele2) for v in calls] == [(200, "G", "A")]
