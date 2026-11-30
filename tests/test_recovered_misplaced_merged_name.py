"""ClinVar's own rsID placed elsewhere makes its ALT of a merged call the conflict, read again too.

ADR-0063: ClinVar's own rsID that the identity table places at another locus makes its ALT the
conflict where no written or listed rsID names the call. A merged record is decided per ALT, as
its split form: that ALT has no finding, counted once with no dropped name, and the other ALT keeps
the rsID the table places on it and its findings; the ID column stays as written, and the same
holds on rereading the output.
"""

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
    signature,
    vcf,
    warning,
)


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("second_named", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_foreign_clinvar_rsid_makes_its_alt_of_the_merged_call_the_conflict(
    tmp_path, build, pos, second_named, reverse
):
    clinical = [(R1, "G", "A")] + ([(R2, "G", "T")] if second_named else [])
    data = caches(
        tmp_path / "data",
        clinvar=clinical,
        identity=[(R1, P38 + 500, "C", "A"), (R2, P38, "G", "T")],
        gwas=[(R1, "A"), (R2, "T")],
    )
    alts = "T,A" if reverse else "A,T"
    source = vcf(tmp_path / "in.vcf", [(pos, ".", "G", alts, "1/2")])
    written = tmp_path / "out.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", written, build=build)
    # A is the conflict alone; T keeps R2, the table's placement, for ClinVar and the GWAS Catalog
    assert {(r, a) for r, a, _z in found(report, "clinvar")} == (
        {(R2, "T")} if second_named else set()
    )
    assert {(r, a) for r, a, _z in found(report, "gwas")} == {(R2, "T")}
    assert warning(report, "position_found_rsid_dropped") == 0
    assert warning(report, "identity_locus_conflict") == 1
    (record,) = [r for r in records(written) if r[1] == str(pos)]
    assert record[2] == ".", "A rejected recovered identity must not be stamped onto the record"
    reread = analyze(data, written, tmp_path / "reread.json", build=build)
    assert signature(reread) == signature(report)
    assert warning(reread, "position_found_rsid_dropped") == 0
    assert warning(reread, "identity_locus_conflict") == 1
