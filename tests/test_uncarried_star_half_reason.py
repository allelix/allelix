"""An uncarried star ALT does not explain a missing copy in a known half call."""

import pytest
from revision_contract_helpers import HV, P37, P38, analyze, caches, found, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("alt,gt", [("A,*", "./1"), ("*,A", "./2")])
@pytest.mark.parametrize("name", [".", HV])
def test_uncarried_star_is_not_the_reason_for_missing_copy(tmp_path, build, pos, alt, gt, name):
    data = caches(tmp_path / "data", clinvar=[(HV, "G", "A")])
    source = vcf(tmp_path / "in.vcf", [(pos, name, "G", alt, gt)])
    report = analyze(data, source, tmp_path / "report.json", build=build)
    assert found(report, "clinvar") == {(HV, "A", "half_call")}
    reason = next(x["reason"] for x in report["high_value_no_calls"] if x["rsid"] == HV)
    assert reason == "no_call"
