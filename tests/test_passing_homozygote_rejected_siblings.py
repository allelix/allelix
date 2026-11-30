"""A rejected sibling cannot erase the surviving homozygote's full genotype."""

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

REJECTIONS = {
    "FILTER": {"filt": "LowQual"},
    "FT": {"ft": "LowAD"},
    "GQ": {"gq": 3},
    "DP": {"dp": 0},
}


def _rows(gt, rejection, reverse):
    bad = dict(record("C", "1/1"), **REJECTIONS[rejection])
    rows = [record("A", gt), bad]
    return rows[::-1] if reverse else rows


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("rejection", REJECTIONS)
@pytest.mark.parametrize("reverse", [False, True])
def test_passing_homozygote_keeps_standalone_findings_from_all_four_sources(
    tmp_path, build, rejection, reverse
):
    data = data_dir(tmp_path / "data")
    alone, _ = run(
        data,
        write_vcf(tmp_path / "alone.vcf", build, [record("A", "1/1")]),
        tmp_path / "alone.json",
        build,
    )
    # Prove every source is live; missing genotype-source rows cannot pass vacuously.
    assert all(by_source(alone)[s] for s in SOURCES)
    assert all(a["genotype_match"] == "AA" for a in alone["annotations"])
    report, _ = run(
        data,
        write_vcf(tmp_path / "split.vcf", build, _rows("1/1", rejection, reverse)),
        tmp_path / "split.json",
        build,
    )
    assert signature(report) == signature(alone), (
        "Only A/A passes: retain its genotype and zygosity, not A/. or a rejected C finding"
    )
    quality = report["input"]["vcf_quality"]
    assert quality["half_calls"] == 0
    assert quality["split_site_half_calls"] == 0


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("rejection", REJECTIONS)
@pytest.mark.parametrize("reverse", [False, True])
def test_passing_heterozygote_still_gives_only_an_alt_half_call(
    tmp_path, build, rejection, reverse
):
    data = data_dir(tmp_path / "data")
    report, _ = run(
        data,
        write_vcf(tmp_path / "split.vcf", build, _rows("0/1", rejection, reverse)),
        tmp_path / "report.json",
        build,
    )
    groups = by_source(report)
    assert {a["alt"] for a in groups["clinvar"]} == {"A"}
    assert {a["alt"] for a in groups["gwas"]} == {"A"}
    assert not groups["pharmgkb"] and not groups["snpedia"]
    assert all(a["genotype_match"] == "A/." for a in report["annotations"])
    quality = report["input"]["vcf_quality"]
    assert quality["half_calls"] == 0 and quality["split_site_half_calls"] == 1


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("auto", [False, True])
def test_all_rejected_siblings_leave_one_full_homozygote_and_roundtrip(tmp_path, build, auto):
    data = data_dir(tmp_path / "data")
    alone, _ = run(
        data,
        write_vcf(tmp_path / "alone.vcf", build, [record("A", "1/1")]),
        tmp_path / "alone.json",
        build,
        auto=auto,
    )
    rows = [record("C", "0/1", ft="LowAD"), record("A", "1/1"), record("T", "1/1", dp=0)]
    annotated = tmp_path / "annotated.vcf"
    report, _ = run(
        data,
        write_vcf(tmp_path / "split.vcf", build, rows),
        tmp_path / "report.json",
        build,
        auto=auto,
        extra=("--vcf-out", str(annotated)),
    )
    assert report["input"]["build"] == build
    assert signature(report) == signature(alone)
    again, _ = run(data, annotated, tmp_path / "again.json", build, auto=auto)
    assert signature(again) == signature(report)
    assert again["input"]["vcf_quality"] == report["input"]["vcf_quality"]


@pytest.mark.parametrize("build", BUILDS)
def test_accepting_the_sibling_restores_contradiction_not_a_homozygote(tmp_path, build):
    data = data_dir(tmp_path / "data")
    report, _ = run(
        data,
        write_vcf(tmp_path / "split.vcf", build, _rows("1/1", "FILTER", False)),
        tmp_path / "report.json",
        build,
        extra=("--keep-filtered",),
    )
    assert not report["annotations"], "A/A plus C/C exceeds two passing ALT copies"
    assert any(
        w["code"] == "split_site_calls" and w["count"] == 2 for w in report["report_warnings"]
    )
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0
