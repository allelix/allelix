"""An unnamed call never replaces its record's ID with an empty field."""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("alt,gt", [("C", "0/1"), ("A", "0/1"), ("A,T", "./1")])
@pytest.mark.parametrize("written", [f"{R1};{R2}", ".", "local_name"])
def test_unnamed_record_keeps_its_original_id(tmp_path, build, pos, alt, gt, written):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", alt.split(",")[0])],
        identity=[(R1, P38 + 7, "G", "A"), (R2, P38 + 9, "G", "T")],
    )
    out = tmp_path / "out.vcf"
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [(pos, written, "G", alt, gt)]),
        tmp_path / "out.json",
        "--vcf-out",
        out,
        build=build,
    )
    (record,) = [r for r in records(out) if r[1] == str(pos)]
    assert record[2] == written
    assert "ALLELIX_ORIGINAL_ID=" not in record[7]
    assert all(r[2] for r in records(out))
    again = analyze(data, out, tmp_path / "again.json", build=build)

    def signature(r):
        return sorted(
            (a["source"], a["rsid"], a["alt"], a["genotype_match"]) for a in r["annotations"]
        )

    assert signature(report) == signature(again)
