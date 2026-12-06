"""A reference-and-missing sibling does not erase a known diploid genotype."""

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, extract, found, vcf, warning


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize(
    "called,sibling,zygosity",
    [
        ("0/1", "0/.", "heterozygous"),
        ("0/1", "./0", "heterozygous"),
        ("0/1", "0/0", "heterozygous"),
        ("0/1", "./.", "half_call"),
        ("1/1", "./.", "homozygous"),
        ("1", "./.", "hemizygous"),
    ],
)
def test_kept_call_matches_the_evidence_in_its_sibling(
    tmp_path,
    build,
    pos,
    phased,
    reverse,
    called,
    sibling,
    zygosity,
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A")],
        identity=[(R1, P38, "G", "A")],
        gwas=[(R1, "A")],
        pharmgkb=[(R1, "AG"), (R1, "AA")],
        snpedia=[(R1, "A", "G"), (R1, "A", "A")],
    )
    if phased and called == "0/1" and sibling == "./0":
        zygosity = "half_call"
    sep = "|" if phased else "/"
    rows = [
        (pos, ".", "G", "A", called.replace("/", sep)),
        (pos, ".", "G", "T", sibling.replace("/", sep)),
    ]
    if reverse:
        rows.reverse()
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json", build=build)
    assert found(report, "clinvar") == {(R1, "A", zygosity)}
    assert found(report, "gwas") == {(R1, "A", zygosity)}
    if zygosity == "half_call":
        assert not found(report, "pharmgkb") and not found(report, "snpedia")
        assert warning(report, "split_site_calls") > 0
    else:
        assert found(report, "pharmgkb") and found(report, "snpedia")
        assert warning(report, "split_site_calls") == 0
    text = extract(data, tmp_path / "in.vcf", build, [R1])
    assert "not in file" not in text
    expected = (
        "A"
        if zygosity == "hemizygous"
        else "A/A"
        if zygosity == "homozygous"
        else "A/-"
        if zygosity == "half_call"
        else "A/G"
    )
    assert expected in text or expected[::-1] in text, text
