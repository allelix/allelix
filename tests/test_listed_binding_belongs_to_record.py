"""A name placed on one split ALT is not bound to a sibling record's ALT."""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, found, vcf, warning


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("identity_on", [False, True])
@pytest.mark.parametrize("listed", [f"{R1};{R2}", f"{R2};{R1}"])
def test_each_listed_occurrence_needs_a_binding_on_its_own_record(
    tmp_path, build, pos, reverse, identity_on, listed
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")] if identity_on else (),
    )
    rows = [(pos, listed, "G", "A", "1/0"), (pos, listed, "G", "T", "0/1")]
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    report = analyze(data, source, tmp_path / "out.json", build=build)
    assert {(r, a) for r, a, _z in found(report, "clinvar")} == {(R1, "A"), (R2, "T")}
    assert warning(report, "listed_rsid_unnamed") == 0
    # R1 is bound on the A record and R2 on the T record, by ClinVar's own exact rows (and the
    # identity table where it is on); R2 is unbound on A and R1 on T. Which listed rsID names
    # a record does not change which occurrences an independent source binds.
    assert warning(report, "listed_rsid_unbound") == 2
