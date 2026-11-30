"""A reference reader must not consume an accepted transcript iterable twice."""

import contextlib
import sqlite3


def test_reference_reads_the_same_bases_for_a_list_and_a_generator(tmp_path):
    from allelix.consequence.cache import TranscriptCache, write_transcripts, write_windows
    from allelix.consequence.model import Exon, Transcript
    from allelix.databases.schema import TRANSCRIPT_SCHEMA, TRANSCRIPT_WINDOWS_SCHEMA

    class Genome:
        def sequence(self, chrom, start, end):
            return "".join("ACGT"[(p - 1) % 4] for p in range(start, end + 1))

    t = Transcript(
        "ENST00000888001.1",
        "ENSG00000888001.1",
        "SYNTHETIC",
        "1",
        1,
        (Exon(1, 100, 110),),
        biotype="lncRNA",
    )
    tx, win = tmp_path / "transcripts.sqlite", tmp_path / "windows.sqlite"
    with contextlib.closing(sqlite3.connect(tx)) as conn, conn:
        conn.executescript(TRANSCRIPT_SCHEMA)
        write_transcripts(conn, [t])
    with contextlib.closing(sqlite3.connect(win)) as conn, conn:
        conn.executescript(TRANSCRIPT_WINDOWS_SCHEMA)
        write_windows(conn, [t], Genome(), 10)
    expected = Genome().sequence("1", 100, 110)
    assert TranscriptCache(tx, win).reference([t]).sequence("1", 100, 110) == expected
    assert TranscriptCache(tx, win).reference(iter([t])).sequence("1", 100, 110) == expected
