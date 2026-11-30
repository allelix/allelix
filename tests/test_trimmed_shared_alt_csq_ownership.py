"""Equal written ALTs on different-REF records keep their own finding's CSQ name."""

import re

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, vcf
from test_trimmed_pair_record_ownership import transcripts


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("listed", [False, True])
@pytest.mark.parametrize("named_rows", [False, True])
@pytest.mark.parametrize("gts", [("0/1", "0/1"), ("1/0", "0/1"), ("1/.", "./1")])
def test_shared_written_alt_keeps_record_and_finding_name(
    tmp_path, monkeypatch, build, pos, reverse, listed, named_rows, gts
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1 if named_rows else "", "GAC", "G"), (R2 if named_rows else "", "GA", "G")],
        identity=[(R1, P38, "GAC", "G"), (R2, P38, "GA", "G")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GAC")
    inputs = [
        (pos, f"{R1};{R2}" if listed else R1, "GAC", "G", gts[0]),
        (pos, f"{R1};{R2}" if listed else R2, "GA", "G", gts[1]),
    ]
    if reverse:
        inputs.reverse()
    source = vcf(tmp_path / "input.vcf", inputs)
    expected = {"GAC": R1, "GA": R2}
    for attempt in range(3):
        output = tmp_path / f"written-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        findings = [a for a in report["annotations"] if a["source"] == "clinvar"]
        assert sorted((a["ref"], a["alt"], a["rsid"]) for a in findings) == sorted(
            (ref, "G", name) for ref, name in expected.items()
        )
        header = next(
            line for line in output.read_text().splitlines() if line.startswith("##INFO=<ID=CSQ,")
        )
        fields = re.search(r'Format: ([^"\n]+)', header).group(1).split("|")
        written = [r for r in records(output) if r[1] == str(pos)]
        assert [(r[3], r[4]) for r in written] == [(r[2], r[3]) for r in inputs]
        for row in written:
            own_binding = R1 if row[3] == "GAC" else R2
            assert row[2] == (f"{R1};{R2}" if listed else own_binding)
            info = dict(item.split("=", 1) for item in row[7].split(";") if "=" in item)
            assert info["ALLELIX_CLINVAR"].split("|")[1] == expected[row[3]]
            entries = [
                dict(zip(fields, e.split("|"), strict=True)) for e in info["CSQ"].split(",")
            ]
            assert len(entries) == 1
            assert entries[0]["ALLELE_NUM"] == "1"
            assert entries[0]["Feature"] == "ENST00000888001.1"
            assert entries[0]["Existing_variation"] == expected[row[3]]
        source = output
