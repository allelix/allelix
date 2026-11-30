# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""extract's loci for an rsID the identity table places: the table decides.

Every locus the table places the rsID at answers under it, its indel loci
included; a gnomAD locus the table does not place it at is dropped. An
rsID the table places only as indels keeps gnomAD's loci (identity
unavailable, ADR-0061).

All rows, coordinates, identifiers and calls in this module are synthetic.
"""

from __future__ import annotations

import contextlib
import sqlite3

import pysam
import pytest
from click.testing import CliRunner

from allelix.cli import main, utility
from allelix.databases._versions import GNOMAD_SCHEMA_VERSION
from allelix.databases.rsid_identity_loader import RSID_IDENTITY_DB_FILENAME, write_identity_db
from allelix.databases.schema import GNOMAD_SCHEMA

TARGET = "rs900261701"
ANCHOR = "rs900261702"
P = 5000

# dbSNP writes an rsID with a deletion and a substitution allele as one padded line, CG C,CA at
# P-1; the table keeps both rows, and the second reads as G>A at P once trimmed.
MIXED = [
    (TARGET, "1", P - 101, "CG", "C", P - 1, "CG", "C", 0),
    (TARGET, "1", P - 101, "CG", "CA", P - 1, "CG", "CA", 0),
]


def _data(tmp_path, identity, gnomad):
    data = tmp_path / "data"
    data.mkdir()
    write_identity_db(
        [(ANCHOR, "1", 100, "C", "T", 200, "C", "T", 0), *identity],
        data / RSID_IDENTITY_DB_FILENAME,
        version="synthetic",
        source_url="test://synthetic",
        downloaded_at="2001-01-01",
    )
    rows = [("1", 200, "C", "T", ANCHOR, 0.1), *gnomad]
    with contextlib.closing(sqlite3.connect(data / "gnomad.sqlite")) as conn:
        conn.executescript(GNOMAD_SCHEMA)
        conn.executemany(
            "INSERT INTO gnomad_frequencies (chrom,pos,ref,alt,rsid,af) VALUES (?,?,?,?,?,?)",
            rows,
        )
        conn.execute(
            "INSERT INTO database_versions "
            "(name,source_url,version,downloaded_at,record_count,local_version_tag) "
            "VALUES ('gnomad','test://synthetic','1','2001-01-01',?,?)",
            (len(rows), f"sv:{GNOMAD_SCHEMA_VERSION}"),
        )
        conn.commit()
    return data


def _vcf(tmp_path, rows, *, indexed):
    source = tmp_path / "calls.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "1\t200\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:20\n"
        + "".join(
            f"1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:GQ:DP\t{gt}:50:20\n"
            for pos, ref, alt, gt in rows
        )
    )
    compressed = tmp_path / "calls.vcf.gz"
    pysam.tabix_compress(str(source), str(compressed))
    if indexed:
        pysam.tabix_index(str(compressed), preset="vcf")
    return compressed


def _extract(monkeypatch, path, data):
    captured = []
    render = utility._render_extract_table

    def capture(source, wanted, found):
        captured.append(found)
        render(source, wanted, found)

    monkeypatch.setattr(utility, "_render_extract_table", capture)
    result = CliRunner(env={"COLUMNS": "180"}).invoke(
        main,
        ["extract", str(path), "--snps", TARGET, "--data-dir", str(data), "--build", "grch38"],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    assert len(captured) == 1
    return captured[0].get(TARGET)


PATHS = pytest.mark.parametrize("indexed", [False, True], ids=["sequential", "index-present"])


@PATHS
@pytest.mark.parametrize("gt,shown", [("0/0", "CG/CG"), ("./.", "-/-")])
def test_the_tables_own_indel_locus_answers_beside_its_single_base_locus(
    tmp_path, monkeypatch, indexed, gt, shown
):
    data = _data(
        tmp_path,
        MIXED,
        [("1", P - 1, "CG", "C", TARGET, 0.1), ("1", P, "G", "A", TARGET, 0.1)],
    )
    path = _vcf(tmp_path, [(P - 1, "CG", "C", gt)], indexed=indexed)
    found = _extract(monkeypatch, path, data)
    assert found is not None
    assert (found.position, found.genotype) == (P - 1, shown)


@PATHS
def test_the_tables_own_indel_locus_answers_without_gnomad_placing_it(
    tmp_path, monkeypatch, indexed
):
    data = _data(tmp_path, MIXED, [("1", P, "G", "A", TARGET, 0.1)])
    path = _vcf(tmp_path, [(P - 1, "CG", "C", "0/0")], indexed=indexed)
    found = _extract(monkeypatch, path, data)
    assert found is not None
    assert (found.position, found.genotype) == (P - 1, "CG/CG")


@PATHS
def test_a_gnomad_locus_the_table_does_not_place_it_at_answers_nothing(
    tmp_path, monkeypatch, indexed
):
    data = _data(
        tmp_path,
        MIXED,
        [("1", P, "G", "A", TARGET, 0.1), ("1", P + 300, "G", "A", TARGET, 0.1)],
    )
    path = _vcf(tmp_path, [(P + 300, "G", "A", "0/1")], indexed=indexed)
    assert _extract(monkeypatch, path, data) is None


@PATHS
def test_an_rsid_the_table_places_only_as_indels_keeps_gnomads_loci(
    tmp_path, monkeypatch, indexed
):
    data = _data(
        tmp_path,
        [(TARGET, "1", P - 101, "CG", "C", P - 1, "CG", "C", 0)],
        [("1", P + 300, "G", "A", TARGET, 0.1)],
    )
    path = _vcf(tmp_path, [(P + 300, "G", "A", "0/1")], indexed=indexed)
    found = _extract(monkeypatch, path, data)
    assert found is not None
    assert (found.position, found.genotype) == (P + 300, "G/A")
