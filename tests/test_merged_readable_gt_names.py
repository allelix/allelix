"""Readable non-ASCII genotype indexes retain per-allele names on merged calls."""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, _two_rsid_data, analyze, found, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("gt", ["1/2", "\u0661/\u0662"], ids=["ascii", "arabic-indic"])
def test_readable_merged_indexes_keep_both_alleles_names(tmp_path, build, pos, gt):
    data = _two_rsid_data(tmp_path / "data")
    source = vcf(tmp_path / "in.vcf", [(pos, ".", "G", "A,T", gt)])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    expected = {(R1, "A", "heterozygous"), (R2, "T", "heterozygous")}
    for name in ("clinvar", "gwas"):
        assert found(report, name) == expected
