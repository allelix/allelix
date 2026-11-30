"""Only annotations of the split site's own records use its record-key mapping."""

import re

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, signature, vcf
from test_trimmed_pair_record_ownership import transcripts

from allelix.reports import _pipeline


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("batch", [1, 5000])
@pytest.mark.parametrize("lone_first", [False, True])
def test_revisited_position_keeps_each_record_findings(
    tmp_path, monkeypatch, build, pos, batch, lone_first
):
    monkeypatch.setattr(_pipeline, "_BATCH_SIZE", batch)
    data = caches(tmp_path / "data", clinvar=[(R1, "GAC", "G"), (R2, "GA", "G")])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GAC")
    pair = [(pos, ".", "GAC", "G", "1/0"), (pos, ".", "GA", "G", "0/1")]
    lone = [(pos, ".", "GAC", "GC", "0/1")]
    separator = [(pos + 300, ".", "C", "T", "0/1")]
    rows = lone + separator + pair if lone_first else pair + separator + lone
    written = tmp_path / "out.vcf"
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", rows),
        tmp_path / "out.json",
        "--vcf-out",
        written,
        build=build,
    )
    assert sum(a["source"] == "clinvar" and a["rsid"] == R2 for a in report["annotations"]) == 2
    target = [r for r in records(written) if r[1] == str(pos)]
    assert len(target) == 3
    declaration = next(
        line for line in written.read_text().splitlines() if line.startswith("##INFO=<ID=CSQ,")
    )
    fields = re.search(r'Format: ([^"\n]+)', declaration).group(1).split("|")
    for record in target:
        own = R1 if record[3:5] == ["GAC", "G"] else R2
        other = R2 if own == R1 else R1
        info = dict(item.split("=", 1) for item in record[7].split(";") if "=" in item)
        assert f"|{own}|" in info.get("ALLELIX_CLINVAR", "")
        assert f"|{other}|" not in info.get("ALLELIX_CLINVAR", "")
        entries = [dict(zip(fields, e.split("|"), strict=True)) for e in info["CSQ"].split(",")]
        assert {e["Existing_variation"] for e in entries} == {own}
    reread = analyze(data, written, tmp_path / "again.json", build=build)
    assert signature(reread) == signature(report)
