"""Keeping a single-ALT record's first listed name does not rewrite its ID column."""

import pytest
from allele_naming_contract_helpers import at, info
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf, warning


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("identity_on", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
def test_first_listed_name_keeps_the_original_id_without_a_recovery_stamp(
    tmp_path, build, pos, identity_on, reverse
):
    first, second = (R2, R1) if reverse else (R1, R2)
    data = caches(
        tmp_path / "data",
        identity=[(first, P38, "G", "A")] if identity_on else [],
        gwas=[(first, "A")],
    )
    written = f"{first};{second}"
    source = vcf(tmp_path / "input.vcf", [(pos, written, "G", "A", "0/1")])
    for attempt in range(3):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        (row,) = at(output, pos)
        assert row[2] == written
        assert "ALLELIX_ORIGINAL_ID" not in info(row)
        assert warning(report, "listed_rsid_unnamed") == 0
        assert warning(report, "listed_rsid_unbound") == (1 if identity_on else 2)
        source = output
