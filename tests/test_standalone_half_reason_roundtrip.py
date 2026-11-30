"""A recovered high-value half call keeps its missing-copy reason on re-analysis."""

import pytest
from revision_contract_helpers import HV, P37, P38, analyze, caches, found, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("identity", [False, True])
@pytest.mark.parametrize("written", [".", HV])
def test_half_call_reason_is_stable_after_writing(tmp_path, build, pos, identity, written):
    data = caches(
        tmp_path / "data",
        clinvar=[(HV, "G", "A")],
        identity=[(HV, P38, "G", "A")] if identity else [],
    )
    source = vcf(tmp_path / "in.vcf", [(pos, written, "G", "A", "./1")])
    reasons = []
    for attempt in range(2):
        written_vcf = tmp_path / f"written-{attempt}.vcf"
        report = analyze(
            data,
            source,
            tmp_path / f"report-{attempt}.json",
            "--vcf-out",
            written_vcf,
            build=build,
        )
        assert found(report, "clinvar") == {(HV, "A", "half_call")}
        reasons.append({x["rsid"]: x["reason"] for x in report["high_value_no_calls"]}[HV])
        source = written_vcf
    assert reasons == ["no_call", "no_call"]
