# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The locus watcher holds no row that ends before the next watched position.

In a sorted file such a row can never cover a watched position, so holding it only costs the
hold bookkeeping. The watcher's answers are checked against every row's span on seeded random
streams of plain records, deletions, reference blocks and symbolic deletions, sharing starts and
crossing chromosomes, with the record number of every covering row.
"""

from __future__ import annotations

import random

import pytest

from allelix.parsers.vcf import _LocusWatcher, _row_stop


def _row(chrom: str, start: int, kind: str, length: int) -> list[str]:
    if kind == "block":
        return [chrom, str(start), ".", "A", "<NON_REF>", ".", "PASS", f"END={start + length}"]
    if kind == "sv":
        return [
            chrom,
            str(start),
            ".",
            "A",
            "<DEL>",
            ".",
            "PASS",
            f"SVTYPE=DEL;END={start + length}",
        ]
    return [chrom, str(start), ".", "A" * (length + 1), "A", ".", "PASS", "."]


def _stream(seed: int) -> tuple[list[list[str]], dict[str, list[int]]]:
    rng = random.Random(seed)
    rows: list[list[str]] = []
    loci: dict[str, list[int]] = {}
    for chrom in ("1", "2", "X"):
        pos = rng.randint(1, 20)
        for _ in range(rng.randint(5, 120)):
            pos += rng.choice([0, 0, 1, 1, 2, 3, 7, 25])
            kind = rng.choice(["snv", "snv", "snv", "del", "block", "sv"])
            length = 0 if kind == "snv" else rng.choice([1, 2, 5, 30, 200])
            rows.append(_row(f"chr{chrom}", pos, kind, length))
        top = pos + 250
        loci[chrom] = sorted(rng.sample(range(1, top), k=min(top - 1, rng.choice([1, 3, 10, 40]))))
    return rows, loci


def _brute(rows: list[list[str]], loci: dict[str, list[int]]) -> set[tuple[int, str, int]]:
    out = set()
    for number, cols in enumerate(rows):
        chrom, start = cols[0].removeprefix("chr"), int(cols[1])
        stop = _row_stop(cols, start)
        out |= {(number, chrom, p) for p in loci.get(chrom, []) if start <= p <= stop}
    return out


@pytest.mark.parametrize("seed", range(200))
def test_the_watcher_finds_every_covering_row_with_its_record_number(seed: int):
    rows, loci = _stream(seed)
    watcher = _LocusWatcher(loci)
    found = set()

    def take(covering):
        for row, positions in covering:
            number = watcher.record_number(row)
            assert rows[number] is row
            found.update((number, chrom, pos) for chrom, pos in positions)

    for number, cols in enumerate(rows):
        take(watcher.feed(cols, number))
    take(watcher.finish())
    assert found == _brute(rows, loci)


def test_a_row_that_ends_before_the_next_watched_position_is_not_held():
    watcher = _LocusWatcher({"1": [100, 500]})
    early = ["1", "10", ".", "A", "G", ".", "PASS", "."]
    reaching = ["1", "98", ".", "AAA", "A", ".", "PASS", "."]
    block = ["1", "120", ".", "A", "<NON_REF>", ".", "PASS", "END=499"]
    long_block = ["1", "130", ".", "A", "<NON_REF>", ".", "PASS", "END=600"]
    watcher.feed(early, 0)
    assert early not in [row for row, _ in watcher._held]
    assert watcher._last_start == 10
    watcher.feed(reaching, 1)
    assert [row for row, _ in watcher._held] == [reaching]
    covering = watcher.feed(block, 2)
    assert [(row, positions) for row, positions in covering] == [(reaching, [("1", 100)])]
    assert block not in [row for row, _ in watcher._held]
    watcher.feed(long_block, 3)
    assert long_block in [row for row, _ in watcher._held]
    assert watcher.finish() == [(long_block, [("1", 500)])]


def test_past_the_last_watched_position_no_row_is_held():
    watcher = _LocusWatcher({"1": [50]})
    at = ["1", "50", ".", "A", "G", ".", "PASS", "."]
    watcher.feed(at, 0)
    assert watcher.feed(["1", "60", ".", "A", "G", ".", "PASS", "."], 1) == [(at, [("1", 50)])]
    assert watcher.record_number(at) == 0
    assert watcher._held == []
    for n in range(2, 50):
        watcher.feed(["1", str(60 + n), ".", "A", "G", ".", "PASS", "."], n)
        assert watcher._held == []


@pytest.mark.parametrize("block_alt", ["<NON_REF>", "<*>", "."])
def test_gvcf_reference_block_fast_path_preserves_watcher_and_stats(tmp_path, block_alt: str):
    from allelix.parsers.vcf import REFERENCE, VcfParser

    vcf_path = tmp_path / "sample.g.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        f"chr1\t10\t.\tA\t{block_alt}\t.\tPASS\tEND=50\tGT:GQ:DP\t0/0:40:20\n"
        f"chr1\t51\t.\tC\t{block_alt}\t.\t.\tEND=120\tGT:GQ:DP\t0|0:40:20\n"
        "chr1\t121\t.\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:40:20\n"
        f"chr1\t122\t.\tT\t{block_alt}\t.\tLowQual\tEND=150\tGT:GQ:DP\t0/0:40:20\n"
        f"chr1\t151\t.\tA\t{block_alt}\t.\tPASS\tEND=200\tGT:FT:GQ:DP\t0/0:BadCall:40:20\n"
        f"chr1\t201\t.\tA\t{block_alt}\t.\tPASS\tEND={'9' * 5000}\tGT:GQ:DP\t0/0:40:20\n",
        encoding="utf-8",
    )
    parser = VcfParser()
    parser.combine_split_sites = True
    parser.watch({("1", 100)}, set())
    variants = list(parser.parse(vcf_path))
    assert len(variants) == 1
    assert (
        variants[0].chromosome,
        variants[0].position,
        variants[0].allele1,
        variants[0].allele2,
    ) == (
        "1",
        121,
        "G",
        "A",
    )
    stats = parser.quality_stats
    assert stats.is_gvcf is True
    assert stats.genotype_records == 5
    assert stats.hom_ref_calls == 4
    assert stats.non_reference_calls == 1
    assert stats.filtered_rows == 2
    assert stats.malformed_rows == 1
    assert stats.locus_states[("1", 100)] == (REFERENCE, "")
