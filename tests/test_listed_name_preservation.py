"""A listed ID keeps a usable name unless identity evidence proves that name wrong."""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, extract, found, vcf

from allelix.reports import _pipeline


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("mode", ["both_placed", "identity_off", "no_placement", "first_wrong"])
def test_listed_single_alt_keeps_the_first_usable_name(tmp_path, build, pos, reverse, mode):
    names = [R2, R1] if reverse else [R1, R2]
    identity = [(r, P38, "G", "A") for r in names]
    if mode == "no_placement":
        identity = [("rs880271299", P38 + 50, "C", "T")]
    elif mode == "first_wrong":
        identity = [(names[0], P38 + 50, "C", "T"), (names[1], P38, "G", "A")]
    data = caches(
        tmp_path / "data",
        identity=identity,
        clinvar=[("rs880271299", P38 + 50, "C", "T")],
        gnomad=[("rs880271299", "C", "T")],
        gwas=[(r, "A") for r in names],
        pharmgkb=[(r, "AG") for r in names],
        snpedia=[(r, "A", "G") for r in names],
    )
    if mode == "identity_off":
        config = data / "config.toml"
        config.write_text(config.read_text().replace("rsid_identity=true", "rsid_identity=false"))
    source = vcf(tmp_path / "in.vcf", [(pos, ";".join(names), "G", "A", "0/1")])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    expected = names[1] if mode == "first_wrong" else names[0]
    assert found(report, "pharmgkb") == {(expected, "A", "heterozygous")}
    warnings = {w["code"]: w for w in report["report_warnings"]}
    assert warnings.get("listed_rsid_unnamed", {}).get("count", 0) == 0
    if mode == "both_placed":
        assert warnings.get("listed_rsid_unbound", {}).get("count", 0) == 0
        for name in ("gwas", "snpedia"):
            assert found(report, name) == {(expected, "A", "heterozygous")}
    if mode in ("identity_off", "no_placement"):
        assert warnings["listed_rsid_unbound"]["count"] == 2
        assert warnings["listed_rsid_unbound"]["message"] == (
            "2 listed rsID occurrences could not be bound to an ALT of their record."
        )
        assert not any(
            "called alleles were named by position" in w["message"]
            for w in report["report_warnings"]
        )
    text = extract(data, source, build, [expected])
    assert "not in file" not in text
    assert "G/A" in text or "A/G" in text


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
def test_listed_call_with_all_names_proved_wrong_is_the_conflict(tmp_path, build, pos):
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38 + 50, "G", "A"), (R2, P38 + 60, "G", "A")],
        pharmgkb=[(R1, "AG"), (R2, "AG")],
    )
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [(pos, f"{R1};{R2}", "G", "A", "0/1")]),
        tmp_path / "out.json",
        build=build,
    )
    assert not found(report, "pharmgkb")
    # every listed rsID placed elsewhere: the whole-call conflict, as in 2.7.1, which counts no
    # listed name
    warnings = {w["code"]: w for w in report["report_warnings"]}
    assert warnings["identity_locus_conflict"]["count"] == 1
    assert "listed_rsid_unnamed" not in warnings and "listed_rsid_unbound" not in warnings


@pytest.mark.parametrize("batch", [1, 5000])
# every listed rsID placed elsewhere: each called record is the conflict, counted once across
# batches, and counts no listed name; a no-call is in neither count
@pytest.mark.parametrize("gt,expected", [("1/2", 2), ("./.", 0)])
def test_unnamed_listed_records_are_counted_once_across_batches(
    tmp_path, monkeypatch, batch, gt, expected
):
    monkeypatch.setattr(_pipeline, "_BATCH_SIZE", batch)
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38 + 50, "G", "A"), (R2, P38 + 60, "G", "T")],
        pharmgkb=[(R1, "AT"), (R2, "AT")],
    )
    rows = [
        (P38, f"{R1};{R2}", "G", "A,T", gt),
        (P38 + 300, ".", "C", "T", "0/1"),
        (P38, f"{R1};{R2}", "G", "A,T", gt),
    ]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json", build="GRCh38")
    warnings = {w["code"]: w for w in report["report_warnings"]}
    assert warnings.get("identity_locus_conflict", {}).get("count", 0) == expected
    assert "listed_rsid_unnamed" not in warnings and "listed_rsid_unbound" not in warnings
    assert not found(report, "pharmgkb")
