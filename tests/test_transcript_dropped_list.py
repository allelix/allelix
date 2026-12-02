"""The MANE transcripts a build's cache leaves out are listed inside it and counted by db status.

On GRCh37 a MANE transcript that GENCODE's lift37 does not carry over whole,
or whose sequence on hg19 is not MANE's, is left out, and no gene effect is
reported for it there; another kept transcript of its gene can still give
one. The cache holds the list (transcript, gene, reason) in
``dropped_transcripts``; ``allelix db status`` says how many, for each build
that leaves any out.
"""

import contextlib
import sqlite3

from click.testing import CliRunner
from test_csq_writer_contract import _data

from allelix.annotators.transcripts import TranscriptAnnotator
from allelix.consequence.cache import write_dropped

DROPPED = [
    ("ENST00000289473.11", "NCF1", "rna_differs"),
    ("ENST00000000002.1", "GENE2", "version_differs"),
]


def _drop(data, build, rows):
    import json

    from allelix.databases.cache_state import (
        integrity_stamp_path,
        sha256_file,
        write_integrity_stamp,
    )

    tx_db = data / f"transcripts.{build}.sqlite"
    with contextlib.closing(sqlite3.connect(tx_db)) as conn, conn:
        write_dropped(conn, rows)
    stamp_data = json.loads(integrity_stamp_path(tx_db).read_text(encoding="utf-8"))
    write_integrity_stamp(
        tx_db, sha256=sha256_file(tx_db), source_sha256=stamp_data["source_sha256"]
    )


def test_the_dropped_list_is_read_back_sorted_from_the_installed_cache(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch, "GRCh37")
    _drop(data, "GRCh37", DROPPED)
    subject = TranscriptAnnotator(data, build="GRCh37")
    assert subject.cache_status("GRCh37").ready, "listing the drops keeps the pinned cache ready"
    assert subject.dropped_transcripts("GRCh37") == sorted(DROPPED)


def test_a_build_that_leaves_none_out_lists_none(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch, "GRCh38")
    assert TranscriptAnnotator(data, build="GRCh38").dropped_transcripts("GRCh38") == []
    assert TranscriptAnnotator(data, build="GRCh38").status_notes() == []


def test_db_status_counts_the_transcripts_a_build_leaves_out(tmp_path, monkeypatch):
    from allelix.cli import main

    data = _data(tmp_path, monkeypatch, "GRCh37")
    _drop(data, "GRCh37", DROPPED)
    result = CliRunner().invoke(main, ["db", "status", "--data-dir", str(data)])
    assert result.exit_code == 0, result.output
    text = " ".join(result.output.split())
    assert (
        "MANE transcripts: 2 are left out of the GRCh37 cache. No gene effects are reported "
        "for these transcripts; other retained transcripts of the same gene can still give "
        "an effect" in text
    )


def test_a_cache_without_the_table_lists_none(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch, "GRCh37")
    with contextlib.closing(sqlite3.connect(data / "transcripts.GRCh37.sqlite")) as conn, conn:
        conn.execute("DROP TABLE IF EXISTS dropped_transcripts")
    assert TranscriptAnnotator(data, build="GRCh37").dropped_transcripts("GRCh37") == []


def test_db_status_names_each_build_s_transcript_set_and_its_count(tmp_path, monkeypatch):
    # the row reads readiness, version and record count like every other: each installed
    # build's transcript set and its kept transcripts, never a bare "—" for a ready cache
    from allelix.cli import main

    data = _data(tmp_path, monkeypatch, "GRCh37")
    with contextlib.closing(sqlite3.connect(data / "transcripts.GRCh37.sqlite")) as conn:
        version, count = conn.execute(
            "SELECT version, record_count FROM database_versions WHERE name = 'transcripts'"
        ).fetchone()
    result = CliRunner().invoke(
        main, ["db", "status", "--data-dir", str(data)], env={"COLUMNS": "300"}
    )
    assert result.exit_code == 0, result.output
    (row,) = [
        line for line in result.output.splitlines() if "MANE transcripts" in line and "│" in line
    ]
    cells = [c.strip() for c in row.split("│")[1:-1]]
    assert cells[0] == "MANE transcripts"
    assert cells[2] == f"GRCh37:{version}"
    assert cells[3] == f"GRCh37:{count:,}"


def test_db_status_names_both_ready_builds_grch37_first(tmp_path, monkeypatch):
    # both builds installed and ready, with different sets and counts: each is named, GRCh37
    # first, so a row that read only the first ready build would fail here
    from test_transcript_download_integrity import _api, _close, _new, _payloads, _transport

    from allelix.cli import main
    from allelix.consequence.model import Exon, Transcript

    def synthetic(n):
        return [
            Transcript(
                f"ENST0000088800{i}.1",
                f"ENSG0000088800{i}.1",
                f"SYN{i}",
                "1",
                1,
                (Exon(1, 100 + 50 * i, 120 + 50 * i),),
                refseq=f"NR_0088800{i}.1",
                biotype="lncRNA",
            )
            for i in range(1, n + 1)
        ]

    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    for build, generation, n in (("GRCh38", "set-for-38", 3), ("GRCh37", "set-for-37", 2)):
        payloads = _payloads(
            tmp_path / "source" / build, build, generation, transcripts=synthetic(n)
        )
        _transport(monkeypatch, loader, annotator, payloads, build, [])
        subject = _new(annotator, data, build)
        try:
            subject.setup()
            assert subject.is_ready()
        finally:
            _close(subject)
    result = CliRunner().invoke(
        main, ["db", "status", "--data-dir", str(data)], env={"COLUMNS": "300"}
    )
    assert result.exit_code == 0, result.output
    (row,) = [
        line for line in result.output.splitlines() if "MANE transcripts" in line and "│" in line
    ]
    cells = [c.strip() for c in row.split("│")[1:-1]]
    assert cells[1] == "yes"
    assert cells[2] == "GRCh37:set-for-37; GRCh38:set-for-38"
    assert cells[3] == "GRCh37:2; GRCh38:3"
