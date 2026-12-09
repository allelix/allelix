# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""extract shows a real ALT beside a spanning deletion's ``*`` as ``A/del``.

formats.md & ADR-0076: a record of a real ALT and ``*`` called ``1/2`` (either ALT
order, phased or not) is shown by extract as ``A/del``: the known allele first,
whichever GT slot holds it.

All rows, coordinates, identifiers and calls in this module are synthetic.
"""

from __future__ import annotations

import pysam
import pytest
from click.testing import CliRunner

from allelix.cli import main
from allelix.databases.rsid_identity_loader import RSID_IDENTITY_DB_FILENAME, write_identity_db

TARGET = "rs900261901"
P = 5000


def _data(tmp_path):
    data = tmp_path / "data"
    data.mkdir()
    write_identity_db(
        [(TARGET, "1", P - 100, "G", "A", P, "G", "A", 0)],
        data / RSID_IDENTITY_DB_FILENAME,
        version="synthetic",
        source_url="test://synthetic",
        downloaded_at="2001-01-01",
    )
    return data


def _vcf(tmp_path, record_id, alts, gt, *, indexed):
    source = tmp_path / "calls.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n"
        f"1\t{P}\t{record_id}\tG\t{alts}\t.\tPASS\t.\tGT\t{gt}\n"
    )
    compressed = tmp_path / "calls.vcf.gz"
    pysam.tabix_compress(str(source), str(compressed))
    if indexed:
        pysam.tabix_index(str(compressed), preset="vcf")
    return compressed


def _extract(path, data):
    result = CliRunner(env={"COLUMNS": "180", "TERM": "dumb"}).invoke(
        main,
        ["extract", str(path), "--snps", TARGET, "--data-dir", str(data), "--build", "grch38"],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    rows = [line for line in result.output.splitlines() if TARGET in line]
    assert len(rows) == 1, result.output
    return rows[0]


@pytest.mark.parametrize("indexed", [False, True], ids=["sequential", "index-present"])
@pytest.mark.parametrize("record_id", [TARGET, "."], ids=["written", "placed"])
@pytest.mark.parametrize("alts", ["A,*", "*,A"])
@pytest.mark.parametrize("gt", ["1/2", "2/1", "1|2", "2|1"])
def test_the_real_alt_is_shown_first_in_every_order(tmp_path, indexed, record_id, alts, gt):
    row = _extract(_vcf(tmp_path, record_id, alts, gt, indexed=indexed), _data(tmp_path))
    assert " A/del " in row, row
    assert "-/A" not in row, row
    assert "del/A" not in row, row


@pytest.mark.parametrize("indexed", [False, True], ids=["sequential", "index-present"])
def test_a_standalone_phased_half_call_keeps_its_phase_order(tmp_path, indexed):
    # Not a spanning deletion: `.|1` keeps its phase's order (formats.md, as in 2.7.1).
    row = _extract(_vcf(tmp_path, TARGET, "A", ".|1", indexed=indexed), _data(tmp_path))
    assert " -/A " in row, row
