"""Q3: keep a sole passing hom-ALT or haploid call, with no split-site count."""

import pytest
from split_site_contract_helpers import (
    BUILDS,
    SOURCES,
    by_source,
    data_dir,
    record,
    run,
    signature,
    write_vcf,
)

from allelix.parsers.vcf import VcfParser

BAD = [
    dict(filt="LowQual"),
    dict(ft="LowAD"),
    dict(gq=3),
    dict(dp=0),
    dict(gt="./."),
    dict(gt="BAD"),
]


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("gt", ["1/1", "1|1", "1"])
@pytest.mark.parametrize("bad", BAD)
def test_sole_passing_call_is_kept_and_rejection_counters_are_unchanged(tmp_path, build, gt, bad):
    source = write_vcf(
        tmp_path / "in.vcf", build, [dict(record("C", "1/1"), **bad), record("A", gt)]
    )
    raw = VcfParser()
    list(raw.parse(source))
    parser = VcfParser()
    parser.combine_split_sites = True
    calls = list(parser.parse(source))
    assert parser.split_site_calls == 0, "The kept full genotype is not an undecided split site"
    assert len(calls) == 1
    assert (calls[0].allele1, calls[0].allele2, calls[0].haploid) == ("A", "A", gt == "1")
    assert parser.quality_stats.half_calls == parser.quality_stats.split_site_half_calls == 0
    for field in ("filtered_rows", "low_quality_calls", "unusable_genotype_calls"):
        assert getattr(parser.quality_stats, field) == getattr(raw.quality_stats, field)


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("gt", ["1", "1|1"])
@pytest.mark.parametrize("reverse", [False, True])
def test_kept_call_reaches_all_four_sources_as_its_standalone_call(tmp_path, build, gt, reverse):
    data = data_dir(tmp_path / "data")
    alone, _ = run(
        data,
        write_vcf(tmp_path / "alone.vcf", build, [record("A", gt)]),
        tmp_path / "alone.json",
        build,
    )
    assert all(by_source(alone)[s] for s in SOURCES)
    rows = [record("C", "0/1", ft="LowAD"), record("A", gt), record("T", "1/1", dp=0)]
    report, _ = run(
        data,
        write_vcf(tmp_path / "in.vcf", build, rows[::-1] if reverse else rows),
        tmp_path / "out.json",
        build,
    )
    assert signature(report) == signature(alone)
    assert not any(w["code"] == "split_site_calls" for w in report["report_warnings"])
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0
