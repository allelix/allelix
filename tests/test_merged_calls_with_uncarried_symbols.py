"""Unused symbolic ALTs do not prevent per-allele naming of real calls."""

import pytest
from revision_contract_helpers import (
    P37,
    P38,
    R1,
    R2,
    _two_rsid_data,
    analyze,
    extract,
    found,
    vcf,
)


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("symbol", ["<NON_REF>", "*"])
@pytest.mark.parametrize("gt", ["1/2", "1/3", "2/3", "0/1", "2/2"])
@pytest.mark.parametrize("written", [False, True])
def test_real_called_alleles_keep_their_own_names(tmp_path, build, pos, symbol, gt, written):
    data = _two_rsid_data(tmp_path / "data")
    ids = f"{R1};{R2}" if written else "."
    source = vcf(tmp_path / "in.vcf", [(pos, ids, "G", f"A,T,{symbol}", gt)])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    if gt == "1/2":
        expected = {(R1, "A", "heterozygous"), (R2, "T", "heterozygous")}
    elif gt == "0/1":
        expected = {(R1, "A", "heterozygous")}
    elif gt == "2/2":
        expected = {(R2, "T", "homozygous")}
    elif symbol == "*":
        expected = (
            {(R1, "A", "hemizygous_deletion")}
            if gt == "1/3"
            else {(R2, "T", "hemizygous_deletion")}
        )
    else:
        expected = set()
    for source_name in ("clinvar", "gwas"):
        assert found(report, source_name) == expected, (source_name, report["annotations"])
    text = extract(data, source, build, [R1, R2])
    if gt == "1/2":
        assert _extract_genotypes(text) == {R1: "A/T", R2: "A/T"}, text
    else:
        # An uncarried ALT need not name a placed rsID. Keep the plain
        # record's extract behaviour, with the same known or missing copies.
        if gt in ("0/1", "2/2"):
            plain_gt = gt
        elif symbol == "*":
            known = "A" if gt == "1/3" else "T"
            plain_gt = "1/." if gt == "1/3" else "2/."
            plain = vcf(tmp_path / "plain.vcf", [(pos, ids, "G", "A,T", plain_gt)])
            control = extract(data, plain, build, [R1, R2])
            expected_extract = {
                k: f"{known}/del" if v in (f"{known}/-", f"-/{known}") else v
                for k, v in _extract_genotypes(control).items()
            }
            assert _extract_genotypes(text) == expected_extract, (text, control)
        else:
            plain_gt = "./."
            plain = vcf(tmp_path / "plain.vcf", [(pos, ids, "G", "A,T", plain_gt)])
            control = extract(data, plain, build, [R1, R2])
            assert _extract_genotypes(text) == _extract_genotypes(control), (text, control)
        if gt in ("0/1", "2/2"):
            plain = vcf(tmp_path / "plain.vcf", [(pos, ids, "G", "A,T", plain_gt)])
            control = extract(data, plain, build, [R1, R2])
            assert _extract_genotypes(text) == _extract_genotypes(control), (text, control)
    if gt == "1/2":
        assert "A/T" in text, text
    elif gt == "0/1":
        assert "A/G" in text or "G/A" in text, text
    elif gt == "2/2":
        assert "T/T" in text, text
    elif symbol == "*":
        known = "A" if gt == "1/3" else "T"
        assert f"{known}/del" in text, text
    else:
        assert "-/-" in text, text


def _extract_genotypes(text):
    rows = {}
    for line in text.splitlines():
        cells = [cell.strip() for cell in line.split("│")[1:-1]]
        if len(cells) >= 4 and cells[0] in (R1, R2):
            rows[cells[0]] = cells[3]
    assert set(rows) == {R1, R2}, text
    return rows


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("symbol", ["<NON_REF>", "*"])
@pytest.mark.parametrize("written", [False, True])
def test_two_called_bases_can_flank_an_unused_symbol(tmp_path, build, pos, symbol, written):
    data = _two_rsid_data(tmp_path / "data")
    ids = f"{R1};{R2}" if written else "."
    source = vcf(tmp_path / "middle.vcf", [(pos, ids, "G", f"A,{symbol},T", "1/3")])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    expected = {(R1, "A", "heterozygous"), (R2, "T", "heterozygous")}
    for source_name in ("clinvar", "gwas"):
        assert found(report, source_name) == expected, (source_name, report["annotations"])
    text = extract(data, source, build, [R1, R2])
    assert _extract_genotypes(text) == {R1: "A/T", R2: "A/T"}, text
