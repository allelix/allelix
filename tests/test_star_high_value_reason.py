"""The assessed half beside a star retains its spanning-deletion disclosure."""

import pytest
from revision_contract_helpers import HV, P37, P38, analyze, caches, found, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("ids", [".", HV])
@pytest.mark.parametrize(
    "alts,gt,reason,half",
    [
        ("A,*", "1/2", "spanning_deletion", True),
        ("*,A", "2|1", "spanning_deletion", True),
        ("A,*", "2/2", "spanning_deletion", False),
        ("A", "./1", "no_call", True),
        ("A,*", "0/1", None, False),
    ],
)
def test_reason_describes_the_missing_copy(tmp_path, build, pos, ids, alts, gt, reason, half):
    data = caches(
        tmp_path / "data",
        clinvar=[(HV, "G", "A")],
        identity=[(HV, P38, "G", "A")],
        gwas=[(HV, "A")],
    )
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [(pos, ids, "G", alts, gt)]),
        tmp_path / "out.json",
        build=build,
    )
    reasons = {x["rsid"]: x["reason"] for x in report.get("high_value_no_calls", [])}
    assert reasons.get(HV) == reason
    if half:
        expected_zyg = "hemizygous_deletion" if reason == "spanning_deletion" else "half_call"
        assert (HV, "A", expected_zyg) in found(report, "clinvar")
        assert (HV, "A", expected_zyg) in found(report, "gwas")
    if gt == "2/2":
        assert not report["annotations"]
