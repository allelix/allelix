"""The record writer uses the same mitochondrial-reference decision as analysis."""

from dataclasses import replace

import pytest
from test_csq_writer_contract import _data, _entries, _run, _transcripts


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("chrom", ["chrM", "M", "MT"])
@pytest.mark.parametrize("declared", ["absent", "bare", "rcrs", "hg19"])
def test_mito_csq_and_record_counts_follow_the_parser_reference_decision(
    tmp_path, monkeypatch, build, chrom, declared
):
    txs = [replace(t, chrom="MT", codon_table=2) for t in _transcripts()]
    data = _data(tmp_path, monkeypatch, build, transcripts=txs)
    meta = ""
    if declared != "absent":
        length = {"bare": "", "rcrs": ",length=16569", "hg19": ",length=16571"}[declared]
        meta = f"##contig=<ID={chrom}{length}>\n"
    targets = [
        f"{chrom}\t104\t.\tG\tA,C\t.\tPASS\t.\tGT\t1",
        f"{chrom}\t106\t.\tA\tG\t.\tPASS\t.\tGT\t.",
    ]
    refused = declared == "hg19" or (
        build == "GRCh37" and chrom in {"chrM", "M"} and declared != "rcrs"
    )
    source = None
    for attempt in range(2):
        text, rows, report, source = _run(
            tmp_path / f"run-{attempt}", data, build, targets, meta=meta, source=source
        )
        mt_rows = [r for r in rows if r[0] == chrom]
        assert len(mt_rows) == 2
        stats_line = next(x for x in text.splitlines() if x.startswith("##ALLELIX_CSQ_STATS="))
        stats = dict(x.split("=", 1) for x in stats_line.split("<", 1)[1].rstrip(">").split(","))
        assert int(stats["MtNotRcrs"]) == (2 if refused else 0)
        if refused:
            assert all(not any(x.startswith("CSQ=") for x in r[7].split(";")) for r in mt_rows)
            assert not any(a["chromosome"] == "MT" for a in report["annotations"])
        else:
            entries = [_entries(text, r) for r in mt_rows]
            assert all(entries)
            assert {e["ALLELE_NUM"] for e in entries[0]} == {"1", "2"}
            assert all(e["HGVSc"] for group in entries for e in group)
