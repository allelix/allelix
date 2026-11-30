"""A report finding's per-ALT name survives CSQ writing and repeated annotation."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, analyze, caches, found, vcf
from test_csq_names_survive_stamped_id import _names


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("gt,clinvar_alt", [("0/1", "A"), ("1/2", "T")])
def test_written_name_of_an_alts_finding_is_its_csq_name(
    tmp_path, monkeypatch, build, pos, reverse, gt, clinvar_alt
):
    data = caches(tmp_path / "data", clinvar=[("", "G", clinvar_alt)])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    alts = ["A", "T"]
    if reverse:
        alts.reverse()
        gt = gt.translate(str.maketrans("12", "21"))
    source = vcf(tmp_path / "input.vcf", [(pos, R1, "G", ",".join(alts), gt)])
    # No row-owned rsID or identity placement binds the written name elsewhere.
    expected = {i + 1: R1 for i in range(len(alts))}
    before = None
    for attempt in range(3):
        output = tmp_path / f"written-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        findings = found(report, "clinvar")
        assert {(rid, alt) for rid, alt, _ in findings} == {(R1, clinvar_alt)}
        row, names = _names(output, pos)
        assert row[2]
        assert names == expected
        if before is not None:
            assert findings == before
        before = findings
        source = output
