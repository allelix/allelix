"""Indel shapes obey the same gate, contradiction and count rules as base calls."""

import pytest
from indel_split_helpers import FAMILIES, POS, RS, analyze, data, findings, source


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize(
    "gts,ps",
    [
        (("1/1", "0/1"), (".", ".")),
        (("1", "0/1"), (".", ".")),
        (("0|1", "0|1"), ("7", "7")),
    ],
)
def test_contradicting_indel_site_is_withheld_counted_and_named(tmp_path, build, gts, ps):
    ref, alts = FAMILIES["insertions"]
    root = data(tmp_path / "data", ref, alts)
    path = source(tmp_path / "in.vcf", build, ref, alts, gts=gts, phase_sets=ps)
    report = analyze(root, path, tmp_path / "out.json", build)
    assert not report["annotations"], "The two flanks have no source rows"
    warn = [w for w in report["report_warnings"] if w["code"] == "split_site_calls"]
    assert len(warn) == 1 and warn[0]["count"] == 2
    assert report["input"]["total_variants"] == 2, "Only the flanks are assessed"
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0
    named = [x for x in report.get("high_value_unchecked", []) if x["reason"] == "split_site"]
    assert named, "A carried-ALT P/LP fixture row names the withheld site"


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize(
    "gts,ps",
    [
        (("0/1", "0/1"), (".", ".")),
        (("1|0", "0|1"), ("7", "8")),
        (("1|0", "0/1"), ("7", ".")),
        (("1/.", "0/1"), (".", ".")),
    ],
)
def test_agreeing_indel_nonpair_gives_only_half_calls(tmp_path, build, gts, ps):
    ref, alts = FAMILIES["insertions"]
    root = data(tmp_path / "data", ref, alts)
    path = source(tmp_path / "in.vcf", build, ref, alts, gts=gts, phase_sets=ps)
    report = analyze(root, path, tmp_path / "out.json", build)
    cv = findings(report, "clinvar")
    assert len(cv) == 2
    assert {a["genotype_match"] for a in cv} == {"GA/.", "GT/."}
    assert {a["zygosity"] for a in cv} == {"half_call"}
    quality = report["input"]["vcf_quality"]
    assert quality["half_calls"] == 0 and quality["split_site_half_calls"] == 2
    assert report["input"]["total_variants"] == 4
    warning = [w for w in report["report_warnings"] if w["code"] == "split_site_calls"]
    assert len(warning) == 1 and warning[0]["count"] == 2


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize(
    "gt,genotype,half,count",
    [
        ("1/1", "GA/GA", 0, 0),
        ("1|1", "GA/GA", 0, 0),
        ("1", "GA", 0, 0),
        ("0/1", "GA/.", 1, 2),
    ],
)
def test_rejected_indel_sibling_never_cancels_the_passing_call(
    tmp_path, build, gt, genotype, half, count
):
    ref, alts = FAMILIES["insertions"]
    root = data(tmp_path / "data", ref, alts)
    path = source(
        tmp_path / "in.vcf", build, ref, alts, gts=(gt, "0/1"), filters=("PASS", "LowQual")
    )
    report = analyze(root, path, tmp_path / "out.json", build)
    cv = findings(report, "clinvar")
    assert len(cv) == 1 and cv[0]["rsid"] == RS and cv[0]["genotype_match"] == genotype
    assert report["input"]["total_variants"] == 3
    quality = report["input"]["vcf_quality"]
    assert quality["split_site_half_calls"] == half and quality["half_calls"] == 0
    warning = [w for w in report["report_warnings"] if w["code"] == "split_site_calls"]
    assert sum(w["count"] for w in warning) == count


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_another_position_ends_the_indel_pair(tmp_path, build):
    ref, alts = FAMILIES["insertions"]
    root = data(tmp_path / "data", ref, alts)
    path = source(tmp_path / "in.vcf", build, ref, alts)
    text = path.read_text()
    rows = text.splitlines(keepends=True)
    at = [i for i, row in enumerate(rows) if row.startswith(f"1\t{POS[build]}\t")]
    rows.insert(at[1], f"1\t{POS[build] + 1}\t.\tG\tT\t99\tPASS\t.\tGT:GQ:PS\t0/1:99:.\n")
    path.write_text("".join(rows))
    report = analyze(root, path, tmp_path / "out.json", build)
    assert {a["genotype_match"] for a in findings(report, "clinvar")} == {"GA/G", "G/GT"}
    assert report["input"]["total_variants"] == 5
    assert not any(w["code"] == "split_site_calls" for w in report["report_warnings"])
