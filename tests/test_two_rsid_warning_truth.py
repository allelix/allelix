"""Two known ALT copies routed by rsID do not make the genotype unknowable."""

import pytest
from synthetic_call_fixtures import OTHER, RS, analyze, caches, warning, write_vcf


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("written", [False, True])
@pytest.mark.parametrize("gts", [("1/0", "0/1"), ("1/.", "./1"), ("1|0", "0|1")])
def test_two_rsid_routing_warning_does_not_claim_the_genotype_is_unknown(
    tmp_path, build, written, gts
):
    pairs = [(RS, "A"), (OTHER, "T")]
    data = caches(tmp_path / "data", pairs, pairs, pairs, pairs)
    source = write_vcf(
        tmp_path / "input.vcf",
        build,
        [
            dict(id=RS if written else ".", alt="A", gt=gts[0], ps=7),
            dict(id=OTHER if written else ".", alt="T", gt=gts[1], ps=7),
        ],
    )
    report, console = analyze(data, source, tmp_path / "report.json", build)
    notices = warning(report, "split_site_calls")
    assert not notices, "643: a full pair is not a counted non-pair site"
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0
    assert report["input"]["vcf_quality"]["half_calls"] == 0
    assert report["input"]["total_variants"] == 3
    assert "genotype there cannot be told" not in console.lower()
    assert "alleles are assessed apart as half calls" not in console.lower()
    assert "not one exact pair" not in console.lower()


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_contradictory_site_remains_counted_and_disclosed(tmp_path, build):
    pairs = [(RS, "A"), (RS, "C")]
    data = caches(tmp_path / "data", pairs, pairs, pairs, [])
    source = write_vcf(
        tmp_path / "input.vcf", build, [dict(alt="A", gt="1/1"), dict(alt="C", gt="0/1")]
    )
    report, _ = analyze(data, source, tmp_path / "report.json", build)
    assert warning(report, "split_site_calls")[0]["count"] == 2
    assert not report["annotations"]
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0
