"""The indexed extract answers each rsID at one locus from calls of its own.

Two rsIDs name the two ALTs of one position, neither written in the file. The
index is read at that position once (``raw_cache`` keeps the interval's
lines), and each query parses and resolves its own calls from them, so one
query's resolution cannot rename another's answer. Each answer is the call that
rsID names, the two answers are different objects, and what the table shows
equals the sequential path's, in either query order; the same on an annotated
file whose record carries ``ALLELIX_SOURCE_ID``. A wrapper that hands every
query the same parsed calls is caught.
"""

from __future__ import annotations

import gzip
from pathlib import Path
from types import SimpleNamespace

import pytest
from revision_contract_helpers import P38, R1, analyze, caches, vcf

from allelix.cli import utility
from allelix.parsers.vcf import VcfParser

R5 = "rs880271205"


class _Index:
    """A tabix double over the rows of one file, counting its reads."""

    def __init__(self, path):
        opener = gzip.open if Path(path).suffix == ".gz" else open
        with opener(path, "rt") as handle:
            self.rows = [line.rstrip("\n") for line in handle if not line.startswith("#")]
        self.contigs = tuple(dict.fromkeys(r.split("\t")[0] for r in self.rows))
        self.queries: list = []

    def fetch(self, chrom, start, stop):
        self.queries.append((chrom, start, stop))
        if chrom not in self.contigs:
            raise ValueError("contig absent from index")
        return [
            r
            for r in self.rows
            if r.split("\t")[0] == chrom
            and int(r.split("\t")[1]) - 1 < stop
            and int(r.split("\t")[1]) + len(r.split("\t")[3]) - 1 > start
        ]

    def close(self):
        pass


def _shown(found):
    """What the extract table shows of each answer, with the answer's rsID."""
    return {k: (v.rsid, v.chromosome, v.position, v.allele1, v.allele2) for k, v in found.items()}


def _indexed(path, wanted, data):
    opened: list = []

    def index(source):
        obj = _Index(source)
        opened.append(obj)
        return obj

    found = utility._execute_tabix_extract(
        path, set(wanted), None, data, SimpleNamespace(TabixFile=index), "GRCh38"
    )
    return found, opened


def _problems(path, order, data) -> list[str]:
    found, opened = _indexed(path, order, data)
    if found is None or set(found) != {R1, R5}:
        return [f"answered {sorted(found or ())}"]
    bad = []
    if found[R1] is found[R5]:
        bad.append("one object answers both")
    bad += [f"{k} answered by {v.rsid}" for k, v in found.items() if v.rsid != k]
    reads = sum(q[1] == P38 - 1 for q in opened[0].queries)
    if reads != 1:
        bad.append(f"the locus was read {reads} times")
    seq = utility._sequential_extract(VcfParser(), path, set(order), data, "GRCh38")
    if _shown(found) != _shown(seq):
        bad.append(f"indexed {_shown(found)} against sequential {_shown(seq)}")
    return bad


def _plain_site(tmp_path):
    data = caches(tmp_path / "data", gnomad=[(R1, "C", "G"), (R5, "C", "T")])
    path = vcf(tmp_path / "in.vcf", [(P38, ".", "C", "G", "0/1"), (P38, ".", "C", "T", "./.")])
    return path, data


@pytest.mark.parametrize("order", [(R1, R5), (R5, R1)])
def test_two_names_at_one_locus_each_get_their_own_call(tmp_path, order):
    path, data = _plain_site(tmp_path)
    assert _problems(path, order, data) == []


@pytest.mark.parametrize("order", [(R1, R5), (R5, R1)])
def test_on_an_annotated_file_with_a_source_id(tmp_path, order):
    # the first analysis writes C>G's name R1 into the ID column and the input's ID
    # into ALLELIX_SOURCE_ID
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "C", "G")],
        gnomad=[(R5, "C", "T")],
        clinvar=[("", P38, "C", "G")],
    )
    first = tmp_path / "o1.vcf"
    analyze(
        data,
        vcf(tmp_path / "in.vcf", [(P38, ".", "C", "G", "0/1"), (P38, ".", "C", "T", "./.")]),
        tmp_path / "o1.json",
        "--vcf-out",
        first,
    )
    rec = next(
        r.split("\t")
        for r in first.read_text().splitlines()
        if r.startswith(f"1\t{P38}\t") and r.split("\t")[4] == "G"
    )
    assert rec[2] == R1 and "ALLELIX_SOURCE_ID=" in rec[7], rec[:8]
    assert _problems(first, order, data) == []


def test_calls_shared_between_queries_are_caught(tmp_path, monkeypatch):
    # the control: every query at the locus gets the first query's parsed calls
    real = utility._indexed_candidates
    shared: dict = {}

    def sharing(tabix_file, rsid, chrom, pos, *args, **kwargs):
        if (chrom, pos) not in shared:
            shared[(chrom, pos)] = real(tabix_file, rsid, chrom, pos, *args, **kwargs)
        calls = shared[(chrom, pos)]
        resolve = args[2]
        resolve(calls)
        return [c for c in calls if c.rsid == rsid] or calls

    monkeypatch.setattr(utility, "_indexed_candidates", sharing)
    path, data = _plain_site(tmp_path)
    problems = _problems(path, (R1, R5), data)
    assert "one object answers both" in problems
    assert f"{R5} answered by {R1}" in problems
