"""Listed names are associated with alleles, independent of ID-column order."""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, found, signature, vcf

UNKNOWN = "rs880279999"


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize(
    "ids",
    [f"{R1};{R2}", f"{R2};{R1}", f"{R1};.", f"{R1};{UNKNOWN}", f"{UNKNOWN};{R1}", f"{R1};{R1}"],
)
def test_listed_identity_names_do_not_borrow_each_others_alt(tmp_path, build, pos, ids):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
        gwas=[(R1, "A"), (R2, "T"), (UNKNOWN, "T")],
    )
    source = vcf(tmp_path / "in.vcf", [(pos, ids, "G", "A,T", "1/2")])
    written = tmp_path / "out.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", written, build=build)
    expected = {(R1, "A", "heterozygous"), (R2, "T", "heterozygous")}
    assert found(report, "clinvar") == expected
    assert found(report, "gwas") == expected
    reread = analyze(data, written, tmp_path / "reread.json", build=build)
    assert signature(reread) == signature(report)
