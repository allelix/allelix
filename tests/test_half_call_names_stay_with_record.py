"""Resolving a listed sibling must not rename another record's half call."""

import pytest
from revision_contract_helpers import (
    P37,
    P38,
    R1,
    R2,
    analyze,
    caches,
    extract,
    found,
    records,
    vcf,
    warning,
)

R3 = "rs880271203"


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("gts", [("0/1", "0/1"), ("1/0", "./1"), ("1|0", "0/1")])
def test_half_keeps_its_own_name_when_a_listed_sibling_is_resolved(
    tmp_path, build, pos, reverse, gts
):
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T")],
        gwas=[(R1, "A"), (R3, "T")],
        clinvar=[("", "G", "T")],
    )
    rows = [(pos, f"{R1};{R2}", "G", "A", gts[0]), (pos, R3, "G", "T", gts[1])]
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "input.vcf", rows)
    output = tmp_path / "output.vcf"
    report = analyze(data, source, tmp_path / "report.json", "--vcf-out", output, build=build)
    assert {(rid, alt) for rid, alt, _ in found(report, "gwas")} == {(R1, "A"), (R3, "T")}
    assert {(rid, alt) for rid, alt, _ in found(report, "clinvar")} == {(R3, "T")}
    own = {r[4]: r for r in records(output) if r[1] == str(pos)}
    assert set(own) == {"A", "T"}
    assert own["A"][2] == f"{R1};{R2}"
    assert own["T"][2] == R3
    assert warning(report, "listed_rsid_unnamed") == 0
    assert warning(report, "listed_rsid_unbound") == 1
    assert "not in file" not in extract(data, source, build, [R1, R3])
    reread = analyze(data, output, tmp_path / "reread.json", build=build)
    for origin in ("clinvar", "gwas"):
        assert found(reread, origin) == found(report, origin)


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("bound_alt", ["A", "T"])
def test_half_does_not_take_a_listed_name_bound_only_to_the_other_alt(
    tmp_path, build, pos, reverse, bound_alt
):
    other = "T" if bound_alt == "A" else "A"
    data = caches(
        tmp_path / "data",
        identity=[(R2, P38, "G", bound_alt)],
        gwas=[(R2, bound_alt)],
        clinvar=[("", "G", other)],
    )
    rows = [(pos, f"{R1};{R2}", "G", a, "0/1") for a in ("A", "T")]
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
    # each record of one real ALT is named by its list's first rsID, R1, as it would be read on
    # its own (and as 2.7.1 named it): R2, placed on bound_alt, names neither ALT
    assert found(report, "gwas") == set()
    assert {(rid, alt) for rid, alt, _ in found(report, "clinvar")} == {(R1, other)}
    own = {r[4]: r for r in records(output) if r[1] == str(pos)}
    assert set(own) == {"A", "T"}
    assert own[bound_alt][2] == f"{R1};{R2}"
    assert own[other][2] == f"{R1};{R2}"
    assert warning(report, "listed_rsid_unnamed") == 0
    assert warning(report, "listed_rsid_unbound") == 3
