"""Any name already listed by a record leaves its ID column intact."""

import pytest
from allele_naming_contract_helpers import at, info, names
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize(
    "placement,alts",
    [("none", "T")]
    + [(p, a) for p in ("clinvar", "identity") for a in ("T", "T,G", "T,<NON_REF>")],
)
@pytest.mark.parametrize("reverse", [False, True])
def test_first_or_later_listed_name_is_not_a_recovery(
    tmp_path, monkeypatch, build, pos, placement, alts, reverse
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1 if placement == "clinvar" else "", "C", "T")],
        identity=[(R1, P38, "C", "T")] if placement == "identity" else [],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "CC")
    written = f"{R2};{R1}" if reverse else f"{R1};{R2}"
    source = vcf(tmp_path / "input.vcf", [(pos, written, "C", alts, "0/1")])
    for attempt in range(3):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        (row,) = at(output, pos)
        assert row[2] == written
        assert "ALLELIX_ORIGINAL_ID" not in info(row)
        found = [a for a in report["annotations"] if a["source"] == "clinvar"]
        assert len(found) == 1
        assert found[0]["rsid"] in written.split(";")
        assert names(output, row)[1] == found[0]["rsid"]
        source = output
