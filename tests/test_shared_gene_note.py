"""A missing transcript is not necessarily a missing gene effect."""

import contextlib
import sqlite3

import pytest
from test_csq_writer_contract import _data, _transcripts

from allelix.annotators.transcripts import TranscriptAnnotator
from allelix.consequence.cache import write_dropped
from allelix.consequence.caller import call_record
from allelix.consequence.report import consequence


@pytest.mark.parametrize("kept_status", ["MANE_Select", "MANE_Plus_Clinical"])
def test_dropped_transcript_does_not_claim_its_gene_has_no_effect(
    tmp_path, monkeypatch, kept_status
):
    import json

    from allelix.databases.cache_state import (
        integrity_stamp_path,
        sha256_file,
        write_integrity_stamp,
    )

    models = _transcripts()
    kept = next(t for t in models if t.mane_status == kept_status)
    dropped = next(t for t in models if t.mane_status != kept_status)
    data = _data(tmp_path, monkeypatch, "GRCh37", transcripts=[kept])
    tx_db = data / "transcripts.GRCh37.sqlite"
    with contextlib.closing(sqlite3.connect(tx_db)) as conn, conn:
        write_dropped(conn, [(dropped.transcript, dropped.symbol, "rna_differs")])
    stamp_data = json.loads(integrity_stamp_path(tx_db).read_text(encoding="utf-8"))
    write_integrity_stamp(
        tx_db, sha256=sha256_file(tx_db), source_sha256=stamp_data["source_sha256"]
    )
    annotator = TranscriptAnnotator(data, build="GRCh37")
    assert annotator.cache_status("GRCh37").ready
    with contextlib.closing(annotator):
        cache = annotator.open("GRCh37")
        near = cache.near("1", 104, 104)
        (entries,) = call_record(104, "G", ["A"], near, cache.reference(near))
        effect = consequence(entries, ("1", 104, "G", "A"), kept.symbol)
        assert effect is not None and effect["transcript"] == kept.transcript
    note = " ".join(annotator.status_notes())
    assert "1" in note and "GRCh37" in note
    assert "their genes get no gene effect" not in note, note
