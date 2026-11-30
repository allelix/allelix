"""A record with one called real ALT retains its recovered name and per-ALT ownership."""

from collections import Counter

import pytest
from allele_naming_contract_helpers import at, findings, info, names
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("other", ["<NON_REF>", "<*>", "*", "T"])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("with_finding", [False, True])
def test_one_called_real_alt_is_stamped_and_named_without_leaking_to_another_alt(
    tmp_path, monkeypatch, build, pos, other, reverse, with_finding
):
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "G", "A")],
        clinvar=[(R1, "G", "A")] if with_finding else [],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    alts = [other, "A"] if reverse else ["A", other]
    own_index = alts.index("A") + 1
    gt = f"{own_index}/{alts.index('*') + 1}" if other == "*" else f"0/{own_index}"
    source = vcf(tmp_path / "input.vcf", [(pos, ".", "G", ",".join(alts), gt)])
    for attempt in range(3):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        assert findings(report, "clinvar") == (
            Counter({(R1, "A"): 1}) if with_finding else Counter()
        )
        (row,) = at(output, pos)
        assert row[2] == R1
        if attempt == 0:
            assert info(row)["ALLELIX_ORIGINAL_ID"] == "."
        csq = names(output, row)
        assert csq[own_index] == R1
        assert all(name == "" for index, name in csq.items() if index != own_index)
        assert row[3:5] == ["G", ",".join(alts)]
        assert row[9].split(":")[0] == gt
        source = output


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
def test_called_alts_with_different_names_keep_the_written_record_id(
    tmp_path, monkeypatch, build, pos, reverse
):
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
        clinvar=[(R1, "G", "A"), (R2, "G", "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    alts = ["T", "A"] if reverse else ["A", "T"]
    source = vcf(tmp_path / "input.vcf", [(pos, ".", "G", ",".join(alts), "1/2")])
    for attempt in range(2):
        output = tmp_path / f"output-{attempt}.vcf"
        analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        (row,) = at(output, pos)
        assert row[2] == "."
        assert names(output, row) == {i + 1: R1 if a == "A" else R2 for i, a in enumerate(alts)}
        source = output
