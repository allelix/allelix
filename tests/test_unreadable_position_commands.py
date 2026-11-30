"""Grouped unreadable positions are malformed rows, never a command traceback."""

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, invoke, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("bad", ["1e3", "", "1,000", "0x10"])
@pytest.mark.parametrize("command", ["analyze", "extract", "methylation", "pharmacogenomics"])
def test_unreadable_group_keeps_valid_records(tmp_path, build, pos, bad, command):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")], identity=[(R1, P38, "G", "A")])
    valid = [(pos, R1, "G", "A", "0/1")]
    control = vcf(tmp_path / "control.vcf", valid)
    source = vcf(
        tmp_path / "input.vcf", [(bad, ".", "G", "A", "0/1"), (bad, ".", "G", "T", "1/0"), *valid]
    )
    args = [command, source, "--data-dir", data, "--build", build]
    if command == "extract":
        args += ["--snps", R1]
    else:
        args += ["--no-update"]
    if command == "analyze":
        args += ["--output", tmp_path / "cli.json"]
    healthy = invoke([control if str(x) == str(source) else x for x in args])
    assert healthy.exit_code == 0, (healthy.output, repr(healthy.exception))
    actual = invoke(args)
    assert actual.exit_code == 0, (actual.output, repr(actual.exception))
    if command == "extract":
        assert R1 in actual.output and "not in file" not in actual.output
    else:
        report = analyze(data, source, tmp_path / "verify.json", build=build)
        assert report["input"]["vcf_quality"]["malformed_rows"] == 2
        assert {(a["rsid"], a["alt"]) for a in report["annotations"]} == {(R1, "A")}
