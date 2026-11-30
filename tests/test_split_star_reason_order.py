"""A spanning-deletion no-call reason survives either order at one locus."""

import pytest
from revision_contract_helpers import HV, P37, P38, analyze, caches, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("star", [True, False])
def test_half_call_reason_is_order_independent_at_its_locus(
    tmp_path, build, pos, reverse, phased, star
):
    data = caches(
        tmp_path / "data",
        clinvar=[(HV, "G", "A")],
        identity=[(HV, P38, "G", "A")],
        gwas=[(HV, "A")],
    )
    gt1, gt2 = ("1|.", ".|1") if phased else ("1/.", "./1")
    rows = [(pos, ".", "G", "A", gt1)]
    if star:
        rows.append((pos, ".", "G", "*", gt2))
    else:
        # A star elsewhere must not upgrade this locus's ordinary no-call reason.
        rows.append((pos + 50, ".", "G", "*", gt2))
    if reverse:
        rows.reverse()
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json", build=build)
    reasons = {r["rsid"]: r["reason"] for r in report["high_value_no_calls"]}
    assert reasons[HV] == ("spanning_deletion" if star else "no_call")
