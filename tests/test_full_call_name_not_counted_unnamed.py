"""Each record of a full pair keeps its own ALT naming and listed-ID counts."""

import pytest
from revision_contract_helpers import (
    P37,
    P38,
    R1,
    R2,
    analyze,
    caches,
    found,
    records,
    vcf,
    warning,
)


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("gts", [("1/0", "0/1"), ("1/.", "./1")])
def test_full_pair_names_each_record_by_its_own_list(tmp_path, build, pos, reverse, gts):
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "G", "A")],
        clinvar=[("", "G", "T")],
    )
    rows = [(pos, f"{R1};{R2}", "G", "A", gts[0]), (pos, f"{R1};{R2}", "G", "T", gts[1])]
    if reverse:
        rows.reverse()
    output = tmp_path / "output.vcf"
    report = analyze(
        data,
        vcf(tmp_path / "input.vcf", rows),
        tmp_path / "report.json",
        "--vcf-out",
        output,
        build=build,
    )
    # R1 binds A only, so the site rejects it for T: T's record of one real ALT is named by the
    # next rsID its list gives, R2, as a list names a record read on its own
    assert {(rid, alt) for rid, alt, _ in found(report, "clinvar")} == {(R2, "T")}
    own = {r[4]: r[2] for r in records(output) if r[1] == str(pos)}
    assert own == {"A": f"{R1};{R2}", "T": f"{R1};{R2}"}
    assert warning(report, "listed_rsid_unnamed") == 0
    # unbound: R2 on A; R1 and R2 on T (R1 is placed on A only, and R2, named by the list
    # alone, binds nothing)
    assert warning(report, "listed_rsid_unbound") == 3
