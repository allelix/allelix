"""A stamped record name must not leak onto another ALT on re-annotation."""

import re

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, analyze, caches, found, records, vcf


def _names(path, pos):
    text = path.read_text()
    header = next(x for x in text.splitlines() if x.startswith("##INFO=<ID=CSQ,"))
    fields = re.search(r'Format: ([^"\n]+)', header).group(1).split("|")
    row = next(r for r in records(path) if r[1] == str(pos))
    info = dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)
    entries = [dict(zip(fields, x.split("|"), strict=True)) for x in info["CSQ"].split(",")]
    return row, {int(e["ALLELE_NUM"]): e["Existing_variation"] for e in entries}


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("written", [".", R1])
@pytest.mark.parametrize("gt", ["0/1", "1/2", "2/2"])
def test_each_alt_keeps_its_name_when_the_record_id_was_stamped(
    tmp_path, monkeypatch, build, pos, reverse, written, gt
):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    alts = ["A", "T"]
    if reverse:
        alts.reverse()
        gt = gt.translate(str.maketrans("12", "21"))
    source = vcf(tmp_path / "input.vcf", [(pos, written, "G", ",".join(alts), gt)])
    before_names = before_findings = None
    for attempt in range(3):
        output = tmp_path / f"written-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        row, names = _names(output, pos)
        assert set(names) == {1, 2}
        assert names[alts.index("A") + 1] == R1
        if written == ".":
            assert names[alts.index("T") + 1] == ""
        findings = found(report, "clinvar")
        if attempt:
            assert names == before_names
            assert findings == before_findings
        before_names, before_findings = names, findings
        assert row[2]
        source = output
