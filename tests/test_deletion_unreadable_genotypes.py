"""Unreadable GT indexes on deletion records never abort valid later calls."""

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, extract, found, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("gt", ["0/²", "1/²", "²", "./²", "0/" + "9" * 4301])
@pytest.mark.parametrize("span", ["END", "SVLEN", "none"])
@pytest.mark.parametrize("watched", [False, True])
def test_deletion_bad_index_does_not_abort(tmp_path, build, pos, gt, span, watched):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")], identity=[(R1, P38, "G", "A")])
    info = f"END={pos + 10}" if span == "END" else "SVLEN=-15" if span == "SVLEN" else "."
    source = vcf(
        tmp_path / "in.vcf", [(pos - 5, ".", "C", "<DEL>", gt, info), (pos, R1, "G", "A", "0/1")]
    )
    if watched:
        text = extract(data, source, build, [R1])
        assert R1 in text and "not in file" not in text
    else:
        report = analyze(data, source, tmp_path / "out.json", build=build)
        assert (R1, "A", "heterozygous") in found(report, "clinvar")


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("gt", ["0/²", "1/²", "²", "./²", "0/" + "9" * 4301])
@pytest.mark.parametrize("alt", ["A", "A,*", "A,<NON_REF>"])
def test_ordinary_unreadable_index_is_counted_without_stopping(tmp_path, build, pos, gt, alt):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")], identity=[(R1, P38, "G", "A")])
    source = vcf(
        tmp_path / "in.vcf",
        [
            (pos - 5, ".", "G", alt, gt),
            (pos, R1, "G", "A", "0/1"),
        ],
    )
    report = analyze(data, source, tmp_path / "out.json", build=build)
    assert found(report, "clinvar") == {(R1, "A", "heterozygous")}
    quality = report["input"]["vcf_quality"]
    assert quality["unusable_genotype_calls"] == 1
    assert quality["malformed_rows"] == 0
    text = extract(data, source, build, [R1])
    assert R1 in text and "not in file" not in text


@pytest.mark.parametrize("gt", ["0/1", "0/\u0661"])
def test_readable_integer_index_keeps_its_call(tmp_path, gt):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    source = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A", gt)])
    report = analyze(data, source, tmp_path / "out.json")
    assert found(report, "clinvar") == {(R1, "A", "heterozygous")}
    assert report["input"]["vcf_quality"]["unusable_genotype_calls"] == 0
