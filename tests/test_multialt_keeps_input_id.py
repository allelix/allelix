"""One called real ALT may recover an ID; per-ALT report and CSQ names agree."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, found, records, vcf
from test_csq_names_survive_stamped_id import _names


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("written", [".", R2, f"{R1};{R2}"])
@pytest.mark.parametrize("gt", ["0/1", "1/2"])
@pytest.mark.parametrize("reverse", [False, True])
def test_multialt_retains_written_id_and_finding_name_on_reread(
    tmp_path, monkeypatch, build, pos, written, gt, reverse
):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    alts = ["A", "T"]
    if reverse:
        alts.reverse()
        gt = gt.translate(str.maketrans("12", "21"))
    source = vcf(tmp_path / "input.vcf", [(pos, written, "G", ",".join(alts), gt)])
    before = None
    expected_name = R1
    called = {a for a in gt.split("/") if a not in {"0", "."}}
    recovered = written == "." and len(called) == 1
    for attempt in range(3):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        findings = found(report, "clinvar")
        assert {(rid, alt) for rid, alt, _ in findings} == {(expected_name, "A")}
        row, names = _names(output, pos)
        assert row[2] == (R1 if recovered else written)
        if recovered and attempt == 0:
            assert "ALLELIX_ORIGINAL_ID=." in row[7]
        else:
            assert "ALLELIX_ORIGINAL_ID=" not in row[7]
        assert names[alts.index("A") + 1] == expected_name
        if written == ".":
            assert names[alts.index("T") + 1] == ""
        assert "ALLELIX_CLINVAR=" in row[7]
        if before is not None:
            assert findings == before[0]
            assert names == before[1]
        before = findings, names
        source = output


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("gt", ["0/1", "1/1", "1"])
def test_single_alt_record_still_gets_its_resolved_name(tmp_path, build, pos, gt):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    output = tmp_path / "output.vcf"
    analyze(
        data,
        vcf(tmp_path / "input.vcf", [(pos, ".", "G", "A", gt)]),
        tmp_path / "out.json",
        "--vcf-out",
        output,
        build=build,
    )
    (row,) = [r for r in records(output) if r[1] == str(pos)]
    assert row[2] == R1
    assert "ALLELIX_ORIGINAL_ID=." in row[7]
