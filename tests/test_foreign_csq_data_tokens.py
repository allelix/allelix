"""Foreign consequence tokens survive writing and repeated annotation."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, analyze, caches, records, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("declared", [False, True])
@pytest.mark.parametrize("second_record", [False, True])
def test_foreign_csq_is_preserved_once_across_two_writes(
    tmp_path, monkeypatch, build, pos, declared, second_record
):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "G")
    foreign = "CSQ=A|missense_variant|MODERATE|FOREIGN"
    rows = [(pos, R1, "G", "A", "0/1", "." if second_record else foreign)]
    if second_record:
        rows.append((pos + 1, ".", "C", "A", "0/1", foreign))
    source = vcf(tmp_path / "input.vcf", rows)
    if declared:
        text = source.read_text().replace(
            "#CHROM", '##INFO=<ID=CSQ,Number=.,Type=String,Description="Foreign entries">\n#CHROM'
        )
        source.write_text(text)
    for attempt in range(2):
        written = tmp_path / f"written-{attempt}.vcf"
        analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", written, build=build
        )
        target = next(r for r in records(written) if r[1] == str(pos + int(second_record)))
        tokens = target[7].split(";")
        assert tokens.count(foreign) == 1
        assert sum(x.startswith("CSQ=") for x in tokens) == 1
        assert sum(x.startswith("ALLELIX_CSQ=") for x in tokens) == 1
        assert "##INFO=<ID=ALLELIX_CSQ," in written.read_text()
        source = written


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
def test_owned_csq_is_replaced_without_spurious_foreign_fallback(
    tmp_path, monkeypatch, build, pos
):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "G")
    source = vcf(tmp_path / "input.vcf", [(pos, R1, "G", "A", "0/1")])
    for attempt in range(2):
        written = tmp_path / f"written-{attempt}.vcf"
        analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", written, build=build
        )
        tokens = next(r for r in records(written) if r[1] == str(pos))[7].split(";")
        assert sum(x.startswith("CSQ=") for x in tokens) == 1
        assert not any(x.startswith("ALLELIX_CSQ=") for x in tokens)
        source = written
