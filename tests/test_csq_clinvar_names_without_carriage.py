"""Consequence entries name each ALT independently of GT.

A record of one real ALT shows its written rsID; a merged record, and a record with no rsID,
ClinVar's own rsID for the ALT. A ClinVar finding of the one-ALT record whose written rsID is
ClinVar's row for another ALT is labelled by the row's own rsID.
"""

import re

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("padded", [False, True])
@pytest.mark.parametrize("written_id", [R1, "."])
@pytest.mark.parametrize(
    "alts,gt",
    [
        ("T", "0/1"),
        ("T", "0/0"),
        ("T", "./."),
        ("A,T", "0/1"),
        ("A,T", "0/2"),
        ("A,T", "1/2"),
        ("A,T", "0/0"),
        ("A,T", "./."),
    ],
)
def test_each_alt_keeps_its_clinvar_name_without_a_carrier(
    tmp_path, monkeypatch, build, pos, padded, written_id, alts, gt
):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A"), (R2, "G", "T")])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    raw_alts = ",".join(a + "C" for a in alts.split(",")) if padded else alts
    source = vcf(
        tmp_path / "input.vcf",
        [(pos, written_id, "GC" if padded else "G", raw_alts, gt)],
    )
    expected = {"A": R1, "T": R2}
    one_alt_written = "," not in alts and written_id != "."
    if one_alt_written:
        expected = {alts: written_id}
    for attempt in range(2):
        written = tmp_path / f"written-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", written, build=build
        )
        header = next(
            line for line in written.read_text().splitlines() if line.startswith("##INFO=<ID=CSQ,")
        )
        fields = re.search(r'Format: ([^"\n]+)', header).group(1).split("|")
        row = next(r for r in records(written) if r[1] == str(pos))
        info = dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)
        entries = [dict(zip(fields, x.split("|"), strict=True)) for x in info["CSQ"].split(",")]
        assert len(entries) == len(alts.split(","))
        names = {}
        for entry in entries:
            alt = alts.split(",")[int(entry["ALLELE_NUM"]) - 1]
            assert entry["Existing_variation"] == expected[alt]
            assert entry["CLIN_SIG"] == "pathogenic"
            names[alt] = entry["Existing_variation"]
        for finding in report["annotations"]:
            if finding["source"] == "clinvar":
                label = R2 if one_alt_written else names[finding["alt"][0]]
                assert finding["rsid"] == label
        source = written
