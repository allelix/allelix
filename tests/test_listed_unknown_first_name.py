"""A misplaced later listed name is not evidence against the unknown first name."""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, found, vcf, warning


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
def test_unknown_first_name_keeps_its_reading_when_only_the_later_name_is_disproved(
    tmp_path, build, pos, reverse
):
    names = [R2, R1] if reverse else [R1, R2]
    data = caches(
        tmp_path / "data",
        identity=[(names[1], P38 + 50, "G", "A")],
        pharmgkb=[(name, "AG") for name in names],
    )
    source = vcf(tmp_path / "in.vcf", [(pos, ";".join(names), "G", "A", "0/1")])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    assert found(report, "pharmgkb") == {(names[0], "A", "heterozygous")}
    assert warning(report, "listed_rsid_unbound") == 2
    assert warning(report, "listed_rsid_unnamed") == 0
