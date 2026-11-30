"""Each trimmed split record owns its findings and consequence name."""

import re

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, signature, vcf
from test_transcript_download_integrity import _api, _close, _new, _payloads, _transport

from allelix.consequence.model import Exon, Transcript

FAMILIES = [
    (("GAC", "G"), ("GA", "G"), "GAC"),
    (("G", "A"), ("GT", "G"), "GT"),
    (("GA", "GTA"), ("G", "GC"), "GA"),
]
ENCODINGS = [("1/0", "0/1"), ("1|0", "0|1"), ("1/.", "./1"), ("1|.", ".|1")]


def transcripts(data, root, monkeypatch, build, pos, sequence):
    class Genome:
        def sequence(self, chrom, start, end):
            return "".join(
                sequence[p - pos] if pos <= p < pos + len(sequence) else "C"
                for p in range(start, end + 1)
            )

    tx = Transcript(
        "ENST00000888001.1",
        "ENSG00000888001.1",
        "VERIFYGENE",
        "1",
        1,
        (Exon(1, pos - 10, pos + 30),),
        refseq="NR_00888001.1",
        biotype="lncRNA",
    )
    loader, annotator = _api()
    payloads = _payloads(root, build, "synthetic", transcripts=[tx], genome=Genome())
    _transport(monkeypatch, loader, annotator, payloads, build, [])
    subject = _new(annotator, data, build)
    try:
        subject.setup()
        assert subject.cache_status(build).ready
    finally:
        _close(subject)
    cfg = data / "config.toml"
    cfg.write_text(cfg.read_text().replace("transcripts=false", "transcripts=true"))


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("first,second,genome", FAMILIES)
@pytest.mark.parametrize("gts", ENCODINGS)
@pytest.mark.parametrize("contract", ["ownership", "roundtrip", "csq"])
def test_trimmed_pair_preserves_its_record_keys(
    tmp_path,
    monkeypatch,
    build,
    pos,
    first,
    second,
    genome,
    gts,
    contract,
):
    data = caches(tmp_path / "data", clinvar=[(R1, *first), (R2, *second)])
    transcripts(data, tmp_path / "transcripts", monkeypatch, build, pos, genome)
    source = vcf(tmp_path / "in.vcf", [(pos, ".", *first, gts[0]), (pos, ".", *second, gts[1])])
    written = tmp_path / "out.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", written, build=build)
    assert {(a["rsid"], a["alt"]) for a in report["annotations"]} == {
        (R1, first[1]),
        (R2, second[1]),
    }
    target = [r for r in records(written) if r[1] == str(pos)]
    assert [(r[3], r[4]) for r in target] == [first, second]
    if contract == "roundtrip":
        reread = analyze(data, written, tmp_path / "reread.json", build=build)
        assert signature(reread) == signature(report)
        assert reread["input"]["total_variants"] == report["input"]["total_variants"]
    elif contract == "ownership":
        for record, own, other in zip(target, (R1, R2), (R2, R1), strict=True):
            values = dict(x.split("=", 1) for x in record[7].split(";") if "=" in x)
            assert f"|{own}|" in values.get("ALLELIX_CLINVAR", "")
            assert f"|{other}|" not in values.get("ALLELIX_CLINVAR", "")
            assert record[2] == own
    else:
        declaration = next(
            x for x in written.read_text().splitlines() if x.startswith("##INFO=<ID=CSQ,")
        )
        fields = re.search(r'Format: ([^"\n]+)', declaration).group(1).split("|")
        for record, name in zip(target, (R1, R2), strict=True):
            info = dict(x.split("=", 1) for x in record[7].split(";") if "=" in x)
            assert "CSQ" in info
            entries = [
                dict(zip(fields, e.split("|"), strict=True)) for e in info["CSQ"].split(",")
            ]
            assert {e["Existing_variation"] for e in entries} == {name}
            assert all(e["CLIN_SIG"] == "pathogenic" for e in entries)


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("first,second,genome", FAMILIES)
def test_merged_control_keeps_both_alt_findings_on_reread(
    tmp_path,
    monkeypatch,
    build,
    pos,
    first,
    second,
    genome,
):
    data = caches(tmp_path / "data", clinvar=[(R1, *first), (R2, *second)])
    transcripts(data, tmp_path / "transcripts", monkeypatch, build, pos, genome)
    frame = max((first[0], second[0]), key=len)
    alts = [alt + frame[len(ref) :] for ref, alt in (first, second)]
    source = vcf(tmp_path / "in.vcf", [(pos, ".", frame, ",".join(alts), "1/2")])
    written = tmp_path / "out.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", written, build=build)
    assert {a["rsid"] for a in report["annotations"]} == {R1, R2}
    reread = analyze(data, written, tmp_path / "reread.json", build=build)
    assert signature(reread) == signature(report)
