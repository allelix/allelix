"""One decision per split site (2.8): ``parsers.split_site`` decides and counts each site once.

The parser, extract's indexed path and resolution all take the site from
``decide`` and ``bind_alleles``; every split-site count is the site's own,
kept by its ledger, so no reader adds to a count afterwards.
"""

import pytest

from allelix.models import Variant
from allelix.parsers import vcf
from allelix.parsers.split_site import (
    Outcome,
    SplitSiteLedger,
    bind_alleles,
    rsid_views,
    source_reads,
)
from allelix.parsers.vcf import VcfParser, VcfQualityStats, decide_split_site, split_site_calls

HEADER = (
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
)


def _row(alt, gt, rsid=".", ps="."):
    return f"1\t1000\t{rsid}\tG\t{alt}\t50\tPASS\t.\tGT:PS\t{gt}:{ps}"


def _parse(tmp_path, rows):
    path = tmp_path / "site.vcf"
    path.write_text(HEADER + "".join(f"{r}\n" for r in rows))
    parser = VcfParser()
    parser.combine_split_sites = True
    return parser, list(parser.parse(path))


def _site(rows):
    stats = VcfQualityStats()
    site = []
    for index, row in enumerate(rows):
        cols = row.split("\t")
        variant = vcf._parse_data_line(row, 0, stats)
        site.append((variant, index, cols))
    ledger = SplitSiteLedger(stats)
    return decide_split_site(site, 0, ledger), ledger, stats


@pytest.mark.parametrize(
    ("rows", "shape", "outcome", "counts"),
    [
        ([_row("A", "1/0"), _row("C", "0/1")], "exact_pair", Outcome.FULL, (0, 0)),
        ([_row("A", "0/1"), _row("C", "0/1")], "agree", Outcome.HALVES, (2, 2)),
        ([_row("A", "1/1"), _row("C", "0/1")], "contradict", Outcome.WITHHELD, (2, 0)),
        (
            [_row("A", "1/0", "rs1"), _row("C", "0/1", "rs2")],
            "exact_pair",
            Outcome.FULL,
            (0, 0),
        ),
    ],
    ids=["pair", "agree", "contradict", "two_rsids"],
)
def test_each_shape_is_decided_and_counted_once(tmp_path, rows, shape, outcome, counts):
    site, ledger, stats = _site(rows)
    assert (site.shape, site.outcome) == (shape, outcome)
    assert (ledger.records, stats.split_site_half_calls) == counts
    assert all(call.split_site is site for call in site.calls)
    parser, calls = _parse(tmp_path, rows)
    assert (parser.split_site_calls, parser.quality_stats.split_site_half_calls) == counts
    assert [(c.allele1, c.allele2) for c in calls] == [(c.allele1, c.allele2) for c in site.calls]
    assert (parser.split_site_withheld == [site.withheld]) is (outcome is Outcome.WITHHELD)


def test_records_that_are_no_split_site_are_not_decided():
    site, ledger, _stats = _site([_row("A", "0/1"), _row("A", "1/1")])
    assert site is None and not ledger.sites


def test_binding_two_rsids_by_position_keeps_the_full_call():
    site, ledger, stats = _site([_row("A", "1/0"), _row("C", "0/1")])
    (pair,) = site.calls
    names = {"A": "rs10", "C": "rs20"}

    def resolve(alone: list[Variant]) -> None:
        for half in alone:
            half.rsid = names[half.allele1]

    variants = [pair]
    bind_alleles(variants, resolve)
    assert variants == [pair] and (pair.allele1, pair.allele2) == ("A", "C")
    assert pair.rsid == "rs10" and site.outcome is Outcome.FULL and site.two_rsids
    assert [(b.rsid, b.source) for b in site.alleles] == [
        ("rs10", "position"),
        ("rs20", "position"),
    ]
    assert [v.rsid for v in rsid_views(pair)] == ["rs10", "rs20"]
    assert [source_reads(s, pair) for s in ("clinvar", "gwas", "pharmgkb", "snpedia")] == [
        True,
        False,
        False,
        False,
    ]
    assert all(
        source_reads("gwas", v) and not source_reads("clinvar", v) for v in rsid_views(pair)
    )
    assert (ledger.records, stats.split_site_half_calls) == (0, 0)


def test_binding_one_rsid_names_the_full_call():
    site, ledger, stats = _site([_row("A", "1/0"), _row("C", "0/1")])
    (pair,) = site.calls

    def resolve(alone: list[Variant]) -> None:
        alone[0].rsid = "rs10"

    variants = [pair]
    bind_alleles(variants, resolve)
    assert variants == [pair] and pair.rsid == "rs10" and site.outcome is Outcome.FULL
    assert not site.two_rsids and not rsid_views(pair)
    assert (ledger.records, stats.split_site_half_calls) == (0, 0)


def test_extract_indexed_decides_with_the_same_function_and_no_parser(monkeypatch):
    def refuse(*_args, **_kwargs):
        raise AssertionError("the indexed path must not build a parser to decide a site")

    monkeypatch.setattr(VcfParser, "__init__", refuse)
    stats = VcfQualityStats()
    rows = [_row("A", "0/1"), _row("C", "0/1")]
    site = [(vcf._parse_data_line(r, 0, stats), i, r.split("\t")) for i, r in enumerate(rows)]
    calls = split_site_calls(site, 0, stats)
    assert [(c.allele1, c.allele2) for c in calls] == [("A", "-"), ("C", "-")]
    assert stats.split_site_half_calls == 2
