"""A listed compatible alias is selected per carried ALT in every record encoding."""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("shape", ["single", "uncalled_alt", "merged", "split"])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("aliases", [False, True])
def test_first_compatible_listed_alias_survives_each_encoding(
    tmp_path, build, pos, shape, reverse, aliases
):
    names = [R2, R1] if reverse else [R1, R2]
    identity = [(names[0], P38, "G", "A")]
    if aliases:
        identity.append((names[1], P38, "G", "A"))
    genotype = "AG" if shape in ("single", "uncalled_alt") else "AT"
    data = caches(
        tmp_path / "data",
        identity=identity,
        clinvar=[("rs880271299", P38 + 50, "C", "T")],
        gnomad=[("rs880271299", "C", "T")],
        pharmgkb=[(name, genotype) for name in names],
    )
    listed = ";".join(names)
    if shape == "split":
        rows = [(pos, listed, "G", "A", "1/0"), (pos, ".", "G", "T", "0/1")]
    else:
        alt = "A" if shape == "single" else "A,T"
        gt = "1/2" if shape == "merged" else "0/1"
        rows = [(pos, listed, "G", alt, gt)]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json", build=build)
    assert {a["rsid"] for a in report["annotations"] if a["source"] == "pharmgkb"} == {names[0]}
