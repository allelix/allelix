"""Each written ALT has one source-bound name through genotype and spelling changes."""

from collections import Counter

import pytest
from allele_naming_contract_helpers import at, findings, names, stamp_names
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize(
    "ref,alts,called,row_ref,row_alt,target",
    [
        ("TC", "AC,GC", "0/1", "T", "A", "AC"),
        ("TC", "GC,AC", "0/2", "T", "A", "AC"),
        ("CTC", "CC,C", "0/1", "CT", "C", "CC"),
        ("T", "A,C", "0/1", "T", "A", "A"),
    ],
)
@pytest.mark.parametrize("gt_mode", ["reference", "called", "both", "other"])
def test_clinvar_names_the_written_alt_in_reports_stamps_and_every_csq(
    tmp_path, monkeypatch, build, pos, ref, alts, called, row_ref, row_alt, target, gt_mode
):
    data = caches(tmp_path / "data", clinvar=[(R2, row_ref, row_alt)])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, ref + "CCCC")
    target_index = alts.split(",").index(target) + 1
    other_index = 3 - target_index
    gt = {"reference": "0/0", "called": called, "both": "1/2", "other": f"0/{other_index}"}[
        gt_mode
    ]
    source = vcf(tmp_path / "input.vcf", [(pos, R1, ref, alts, gt)])
    for attempt in range(2):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        expected = Counter({(R2, row_alt): 1}) if gt_mode in {"called", "both"} else Counter()
        assert findings(report, "clinvar") == expected
        (row,) = at(output, pos)
        assert names(output, row)[target_index] == R2
        if expected:
            assert stamp_names(row)[target] == R2
        source = output


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("evidence", ["none", "identity_other", "clinvar_other"])
@pytest.mark.parametrize("gt", ["0/0", "0/1", "0/2", "1/2"])
def test_written_name_fallback_depends_on_alt_evidence_not_carriage(
    tmp_path, monkeypatch, build, pos, evidence, gt
):
    cv = [("", "G", "T")]
    if evidence == "clinvar_other":
        cv.append((R1, "G", "A"))
    identity = [(R1, P38, "G", "A")] if evidence == "identity_other" else []
    data = caches(tmp_path / "data", clinvar=cv, identity=identity)
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    source = vcf(tmp_path / "input.vcf", [(pos, R1, "G", "A,T", gt)])
    expected = R1 if evidence == "none" else ""
    for attempt in range(2):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        (row,) = at(output, pos)
        assert names(output, row)[2] == expected
        target_findings = [
            a for a in report["annotations"] if a["source"] == "clinvar" and a["alt"] == "T"
        ]
        if "2" in gt:
            assert len(target_findings) == 1
            assert target_findings[0]["rsid"] == expected
            assert stamp_names(row)["T"] == (expected or ".")
        else:
            assert not target_findings
        source = output
