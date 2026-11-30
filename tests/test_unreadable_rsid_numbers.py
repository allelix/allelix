"""Unreadable identifier digits cannot abort calls at this or a later site."""

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, extract, found, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("bad", ["rs²", "rs³", "rs" + "9" * 4301])
@pytest.mark.parametrize("shape", ["split_mixed", "split_both", "merged", "plain"])
def test_bad_identifier_number_does_not_abort(tmp_path, build, pos, bad, shape):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, P38 + 100, "G", "A")],
        identity=[(R1, P38 + 100, "G", "A")],
    )
    if shape.startswith("split"):
        other = "rs³" if shape == "split_both" else "rs5"
        rows = [(pos, bad, "G", "A", "0/1"), (pos, other, "G", "T", "1/0")]
    else:
        rows = [
            (
                pos,
                bad,
                "G",
                "A,T" if shape == "merged" else "A",
                "1/2" if shape == "merged" else "0/1",
            )
        ]
    rows.append((pos + 100, R1, "G", "A", "0/1"))
    source = vcf(tmp_path / "in.vcf", rows)
    report = analyze(data, source, tmp_path / "out.json", build=build)
    assert (R1, "A", "heterozygous") in found(report, "clinvar")
    text = extract(data, source, build, [R1])
    assert R1 in text and "not in file" not in text


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("ids", [("rs5", "rs6"), (".", ".")])
def test_regular_identifier_control(tmp_path, build, pos, ids):
    data = caches(tmp_path / "data", clinvar=[(R1, P38 + 100, "G", "A")])
    source = vcf(
        tmp_path / "in.vcf",
        [
            (pos, ids[0], "G", "A", "0/1"),
            (pos, ids[1], "G", "T", "1/0"),
            (pos + 100, R1, "G", "A", "0/1"),
        ],
    )
    report = analyze(data, source, tmp_path / "out.json", build=build)
    assert (R1, "A", "heterozygous") in found(report, "clinvar")
