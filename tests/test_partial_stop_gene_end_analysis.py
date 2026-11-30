"""Every partial-stop gene-end crossing remains analyzable, with and without VCF output."""

import contextlib
import sqlite3

import pytest
from revision_contract_helpers import R1, analyze, caches
from test_partial_stop_crossing_gene_end import MODELS, crossing_input, model_reference
from test_transcript_download_integrity import _api, _close, _new, _payloads, _transport

from allelix.annotators.clinvar import clinvar_db_filename


@pytest.mark.parametrize("item", MODELS, ids=[m["model"]["symbol"] for m in MODELS])
@pytest.mark.parametrize("vcf_out", [False, True])
def test_analysis_continues_after_a_partial_stop_gene_end_crossing(
    tmp_path, monkeypatch, item, vcf_out
):
    tx, genome = model_reference(item)
    pos, ref, alt = crossing_input(tx, genome, "deletion")
    data = caches(tmp_path / "data", clinvar=[(R1, ref, alt)])
    with contextlib.closing(sqlite3.connect(data / clinvar_db_filename("GRCh38"))) as conn, conn:
        conn.execute(
            "UPDATE clinvar_variants SET chromosome='MT', position=?, gene=?", (pos, tx.symbol)
        )
    loader, annotator = _api()
    payloads = _payloads(tmp_path / "tx", "GRCh38", "synthetic", transcripts=[tx], genome=genome)
    _transport(monkeypatch, loader, annotator, payloads, "GRCh38", [])
    subject = _new(annotator, data, "GRCh38")
    try:
        subject.setup()
        assert subject.cache_status("GRCh38").ready
    finally:
        _close(subject)
    config = data / "config.toml"
    config.write_text(config.read_text().replace("transcripts=false", "transcripts=true"))
    source = tmp_path / "input.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        f"chrM\t{pos}\t{R1}\t{ref}\t{alt}\t99\tPASS\t.\tGT\t1\n"
        "chrM\t16560\t.\tC\tA\t99\tPASS\t.\tGT\t1\n"
    )
    output = tmp_path / "output.vcf"
    report = analyze(
        data, source, tmp_path / "report.json", *(["--vcf-out", output] if vcf_out else [])
    )
    findings = [a for a in report["annotations"] if a["source"] == "clinvar"]
    assert len(findings) == 1
    assert findings[0]["consequence"] is not None
    assert not findings[0]["consequence"]["hgvsp"]
    if vcf_out:
        rows = [r.split("\t") for r in output.read_text().splitlines() if not r.startswith("#")]
        assert len(rows) == 2
        assert rows[0][1] == str(pos) and rows[1][1] == "16560"
        assert "CSQ=" in rows[0][7]
