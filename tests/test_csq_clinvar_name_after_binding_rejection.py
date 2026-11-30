"""Dropping a positional identity binding cannot hide the ALT's ClinVar name in CSQ."""

import re

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("misplaced", [False, True])
@pytest.mark.parametrize("gt", ["1/2", "0/0", "./."])
def test_clinvar_name_survives_a_rejected_position_binding(
    tmp_path, monkeypatch, build, pos, misplaced, gt
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, "G", "T")],
        identity=[(R1, P38 + 500 if misplaced else P38, "G", "A"), (R2, P38, "G", "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "G")
    source = vcf(tmp_path / "in.vcf", [(pos, ".", "G", "A,T", gt)])
    written = tmp_path / "out.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", written, build=build)
    clinvar = {a["alt"]: a["rsid"] for a in report["annotations"] if a["source"] == "clinvar"}
    if gt == "1/2" and not misplaced:
        assert clinvar == {"A": R1, "T": R2}
    if gt == "1/2" and misplaced:
        # R1 placed at another locus names nothing: the merged call is the whole-call conflict
        assert "A" not in clinvar
        assert (
            next(
                w["count"]
                for w in report["report_warnings"]
                if w["code"] == "identity_locus_conflict"
            )
            == 1
        )
    header = next(
        line for line in written.read_text().splitlines() if line.startswith("##INFO=<ID=CSQ,")
    )
    fields = re.search(r'Format: ([^"\n]+)', header).group(1).split("|")
    row = next(r for r in records(written) if r[1] == str(pos))
    info = dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)
    entries = [dict(zip(fields, x.split("|"), strict=True)) for x in info["CSQ"].split(",")]
    names = {e["ALLELE_NUM"]: e["Existing_variation"] for e in entries}
    if misplaced:
        # a ClinVar rsID placed at another locus never names its ALT in CSQ
        assert names["1"] != R1, names
        assert R1 not in row[7]
    else:
        assert names == {"1": R1, "2": R2}
