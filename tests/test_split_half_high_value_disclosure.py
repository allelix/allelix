"""An assessed ALT/. does not supply the full genotype of a high-value site."""

import pytest
from synthetic_call_fixtures import OTHER, POS, analyze, caches, warning, write_vcf

HV = "rs4680"
BUILDS = ("GRCh37", "GRCh38")


def _data(tmp_path, *, two_ids=False):
    return caches(
        tmp_path / "data",
        [],
        [(HV, "A"), (OTHER if two_ids else HV, "C")],
        [],
        [(HV, "A")],
    )


def _rows(kind, rid):
    if kind == "rejected":
        return [dict(id=rid, alt="A", gt="1/0"), dict(id=rid, alt="C", gt="0/1", filter="LowQual")]
    if kind == "agreeing":
        return [dict(id=rid, alt="A", gt="0/1"), dict(id=rid, alt="C", gt="0/1")]
    return [
        dict(id=rid, alt="A", gt="1/0"),
        dict(id=OTHER if rid == HV else rid, alt="C", gt="0/1"),
    ]


def _named(report):
    return [r for r in report.get("high_value_no_calls", []) if r["rsid"] == HV]


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("rid", [HV, "."])
@pytest.mark.parametrize("kind,halves", [("rejected", 1), ("agreeing", 2)])
def test_split_halves_get_the_same_high_value_disclosure_as_a_standalone_half(
    tmp_path, build, rid, kind, halves
):
    data = _data(tmp_path, two_ids=kind == "two_ids")
    alone, _ = analyze(
        data,
        write_vcf(tmp_path / "alone.vcf", build, [dict(id=HV, alt="A", gt="./1")]),
        tmp_path / "alone.json",
        build,
    )
    (control,) = _named(alone)
    assert control["gene"] == "COMT" and control["reason"] == "no_call"
    report, _ = analyze(
        data,
        write_vcf(tmp_path / "split.vcf", build, _rows(kind, rid)),
        tmp_path / "split.json",
        build,
    )
    findings = [a for a in report["annotations"] if a["source"] == "gwas"]
    assert len(findings) == 1 and findings[0]["genotype_match"] == "A/."
    quality = report["input"]["vcf_quality"]
    assert quality["half_calls"] == 0 and quality["split_site_half_calls"] == halves
    assert warning(report, "split_site_calls")[0]["count"] == 2
    assert not report.get("high_value_unchecked"), (
        "An assessed half is not a withheld contradiction"
    )
    assert _named(report) == [dict(control, reason="split_site_half_call")], (
        "The assessed call is still partial; a raw 0/1 record cannot hide its high-value no-call"
    )


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("full_first", [False, True])
def test_an_independent_full_call_at_the_placement_still_wins(tmp_path, build, full_first):
    data = _data(tmp_path)
    half = _rows("agreeing", HV)
    full = [dict(id=HV, alt="A", gt="1/1")]
    boundary = [dict(id=".", alt="T", gt="0/1", pos=POS[build] + 100)]
    rows = full + boundary + half if full_first else half + boundary + full
    report, _ = analyze(
        data,
        write_vcf(tmp_path / "unsorted.vcf", build, rows),
        tmp_path / "report.json",
        build,
    )
    assert not _named(report), "Keep the existing full-call precedence at a valid placement"
    assert any(a["genotype_match"] == "AA" for a in report["annotations"])


@pytest.mark.parametrize("build", BUILDS)
def test_withheld_contradiction_is_named_once_in_the_unchecked_list(tmp_path, build):
    data = _data(tmp_path)
    report, _ = analyze(
        data,
        write_vcf(
            tmp_path / "input.vcf",
            build,
            [dict(id=HV, alt="A", gt="1/1"), dict(id=HV, alt="C", gt="0/1")],
        ),
        tmp_path / "report.json",
        build,
    )
    assert not _named(report)
    assert [r["rsid"] for r in report["high_value_unchecked"]] == [HV]
    assert report["high_value_unchecked"][0]["reason"] == "split_site"
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0


@pytest.mark.parametrize("build", BUILDS)
def test_a_complete_pair_is_not_a_high_value_no_call(tmp_path, build):
    data = _data(tmp_path)
    report, _ = analyze(
        data,
        write_vcf(
            tmp_path / "input.vcf",
            build,
            [dict(id=HV, alt="A", gt="1/0"), dict(id=HV, alt="C", gt="0/1")],
        ),
        tmp_path / "report.json",
        build,
    )
    assert not _named(report) and not report.get("high_value_unchecked")
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0
    assert not warning(report, "split_site_calls")
