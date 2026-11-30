"""The transcript cache and its reference windows: written at build time, read at run time.

Synthetic transcripts and sequence only. Packing round-trips every base and
N run; a cache written from transcripts reads back the same transcripts, by
position within VEP's 5,000-base distance; the windows give the bases they
hold and N elsewhere; and the same inputs give the same bytes.
"""

import contextlib
import hashlib
import sqlite3

import pytest

from allelix.consequence.cache import (
    TranscriptCache,
    pack,
    unpack,
    write_transcripts,
    write_windows,
)
from allelix.consequence.model import Exon, Transcript
from allelix.databases.schema import TRANSCRIPT_SCHEMA, TRANSCRIPT_WINDOWS_SCHEMA


@pytest.mark.parametrize(
    "seq",
    ["", "A", "ACGT", "ACGTA", "NNNN", "ANNC", "NACGTN", "acgtn", "GATTACA" * 37 + "N" * 9 + "C"],
)
def test_packing_round_trips_every_base_and_n_run(seq):
    data, runs = pack(seq)
    assert len(data) == (len(seq) + 3) // 4
    assert unpack(data, len(seq), runs) == seq.upper()


def test_packing_refuses_another_letter():
    with pytest.raises(ValueError, match="not a base"):
        pack("ACRT")


class _Genome:
    def __init__(self, seq):
        self.seq = seq

    def sequence(self, chrom, start, end):
        return "".join(
            self.seq[p - 1] if 1 <= p <= len(self.seq) else "N" for p in range(start, end + 1)
        )


GENOME = _Genome(("ACGTTGCA" * 2000)[:15000])

T1 = Transcript(
    "ENST00000000001.1",
    "ENSG00000000001.1",
    "GENE1",
    "1",
    1,
    (Exon(1, 1001, 1100), Exon(2, 1501, 1600)),
    cds_start=1051,
    cds_end=1550,
    refseq="NM_000001.1",
    hgnc_id="HGNC:1",
    protein="ENSP00000000001.1",
    flags=frozenset({"selenocysteine"}),
    selenocysteine=frozenset({7}),
)
T2 = Transcript(
    "ENST00000000002.1",
    "ENSG00000000002.1",
    "GENE2",
    "1",
    -1,
    (Exon(1, 9001, 9100),),
    refseq="NR_000002.1",
    biotype="lncRNA",
)
T3 = Transcript("ENST00000000003.1", "ENSG3", "GENE3", "X", 1, (Exon(1, 50, 60),))


def _build(tmp_path, flank=10):
    tx, win = tmp_path / "transcripts.sqlite", tmp_path / "windows.sqlite"
    with contextlib.closing(sqlite3.connect(tx)) as conn, conn:
        conn.executescript(TRANSCRIPT_SCHEMA)
        write_transcripts(conn, [T3, T2, T1])  # out of order on purpose
    with contextlib.closing(sqlite3.connect(win)) as conn, conn:
        conn.executescript(TRANSCRIPT_WINDOWS_SCHEMA)
        write_windows(conn, [T1, T2, T3], GENOME, flank)
    return tx, win


def test_a_cache_reads_back_the_transcripts_it_was_written_from(tmp_path):
    cache = TranscriptCache(*_build(tmp_path))
    got = {t.transcript: t for t in cache.near("1", 1, 20000)}
    assert got == {T1.transcript: T1, T2.transcript: T2}
    assert cache.near("X", 55, 55) == [T3]


def test_rows_are_written_in_chromosome_then_position_order(tmp_path):
    tx, _win = _build(tmp_path)
    with contextlib.closing(sqlite3.connect(tx)) as conn:
        assert [r[0] for r in conn.execute("SELECT transcript FROM transcripts ORDER BY id")] == [
            T1.transcript,
            T2.transcript,
            T3.transcript,
        ]


@pytest.mark.parametrize(
    "start,end,expected",
    [
        (1001 - 5000, 1001 - 5000, [T1.transcript]),  # exactly 5,000 bases before
        (1001 - 5001, 1001 - 5001, []),
        (1600 + 5000, 1600 + 5000, [T1.transcript, T2.transcript]),
        (9100 + 5001, 9100 + 5001, []),
    ],
)
def test_near_holds_the_transcripts_within_vep_s_distance(tmp_path, start, end, expected):
    cache = TranscriptCache(*_build(tmp_path))
    assert [t.transcript for t in cache.near("1", start, end)] == expected


def test_the_windows_give_their_bases_and_n_outside_them(tmp_path):
    cache = TranscriptCache(*_build(tmp_path, flank=10))
    ref = cache.reference([T1])
    assert ref.sequence("1", 991, 1110) == GENOME.sequence("1", 991, 1110)
    assert ref.sequence("1", 1200, 1202) == "NNN", "Between the exons' windows"
    assert ref.sequence("1", 989, 991) == "NN" + GENOME.sequence("1", 991, 991)
    assert ref.sequence("2", 1001, 1001) == "N"


def test_the_same_inputs_give_the_same_bytes(tmp_path):
    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    first, second = _build(tmp_path / "a"), _build(tmp_path / "b")
    assert [digest(p) for p in first] == [digest(p) for p in second]
