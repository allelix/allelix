"""A ClinVar finding and its ALT's consequence: CSQ shows the ALT's name, the finding its label.

They agree, except on a record of one real ALT whose written rsID is among ClinVar's rsIDs at
the locus for another ALT: CSQ shows the written name, the finding ClinVar's row label.
"""

import re

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("alts,gt", [("T", "0/1"), ("A,T", "1/2"), ("T,A", "1/2")])
@pytest.mark.parametrize("written_id", [R1, "."])
def test_csq_names_each_alt_and_the_finding_takes_its_row_label(
    tmp_path, monkeypatch, build, pos, alts, gt, written_id
):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A"), (R2, "G", "T")])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "G")
    source = vcf(tmp_path / "input.vcf", [(pos, written_id, "G", alts, gt)])
    for attempt in range(2):
        written = tmp_path / f"written-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", written, build=build
        )
        findings = {a["alt"]: a["rsid"] for a in report["annotations"] if a["source"] == "clinvar"}
        assert findings == {a: {"A": R1, "T": R2}[a] for a in alts.split(",")}
        header = next(
            x for x in written.read_text().splitlines() if x.startswith("##INFO=<ID=CSQ,")
        )
        fields = re.search(r'Format: ([^"\n]+)', header).group(1).split("|")
        row = next(r for r in records(written) if r[1] == str(pos))
        info = dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)
        entries = [dict(zip(fields, x.split("|"), strict=True)) for x in info["CSQ"].split(",")]
        for entry in entries:
            alt = row[4].split(",")[int(entry["ALLELE_NUM"]) - 1]
            one_alt_written = "," not in alts and written_id != "."
            name = written_id if one_alt_written else findings[alt]
            assert entry["Existing_variation"] == name
            assert entry["CLIN_SIG"] == "pathogenic"
        assert len(entries) == len(findings)
        source = written
