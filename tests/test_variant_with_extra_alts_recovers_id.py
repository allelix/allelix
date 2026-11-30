"""Symbolic and uncalled alleles do not prevent one called ALT's name recovery."""

import pytest
from allele_naming_contract_helpers import at, info, names, stamp_names
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, analyze, caches, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("alts", ["T,<NON_REF>", "T,<*>", "T,*", "T,G"])
@pytest.mark.parametrize("gt", ["0/1", "1/1"])
def test_variant_record_keeps_its_position_recovered_name(
    tmp_path, monkeypatch, build, pos, alts, gt
):
    data = caches(tmp_path / "data", clinvar=[(R1, "C", "T")])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "CC")
    source = vcf(tmp_path / "input.vcf", [(pos, ".", "C", alts, gt)])
    for attempt in range(3):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        (row,) = at(output, pos)
        assert row[2] == R1
        if attempt == 0:
            assert info(row)["ALLELIX_ORIGINAL_ID"] == "."
        assert stamp_names(row)["T"] == R1
        assert names(output, row)[1] == R1
        assert [a["rsid"] for a in report["annotations"] if a["source"] == "clinvar"] == [R1]
        if alts == "T,G":
            assert names(output, row)[2] == ""
        source = output
