"""MANE's files read into transcripts, checked against MANE's own sequences, and the 2bit reader.

Synthetic GTF, summary and FASTA lines in MANE v1.5's layout, and a 2bit file
written by the test. A transcript only on an alt scaffold is left out and
counted; a transcript whose spliced sequence or translation differs from
MANE's is refused with its reason; selenocysteine positions become protein
positions; and the 2bit reader gives the bases and N blocks as written.
"""

import importlib.util
import struct
import sys
from pathlib import Path

import pytest

from allelix.consequence.mane_source import (
    check_transcript,
    mane_transcripts,
    read_fasta,
    read_gtf,
    read_summary,
)


def _gtf_line(kind, start, end, strand, tid, extra=""):
    attrs = f'gene_id "ENSG00000000001.2"; transcript_id "{tid}"; gene_name "GENE1"; {extra}'
    return f"chr1\tBestRefSeq\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attrs}"


TID, TID_ALT = "ENST00000000001.3", "ENST00000000002.1"
GTF = [
    "#!genome-build GRCh38.p14",
    _gtf_line(
        "transcript", 101, 140, "+", TID, 'tag "MANE_Select"; transcript_type "protein_coding";'
    ),
    _gtf_line("exon", 101, 114, "+", TID, 'exon_number "1";'),
    _gtf_line("exon", 131, 140, "+", TID, 'exon_number "2";'),
    _gtf_line("CDS", 104, 114, "+", TID, 'exon_number "1";'),
    _gtf_line("CDS", 131, 131, "+", TID, 'exon_number "2";'),
    _gtf_line("stop_codon", 132, 134, "+", TID, 'exon_number "2";'),
    _gtf_line("Selenocysteine", 107, 109, "+", TID),
    _gtf_line("transcript", 201, 210, "+", TID_ALT, 'tag "MANE_Select";'),
    _gtf_line("exon", 201, 210, "+", TID_ALT, 'exon_number "1";'),
]
SUMMARY = [
    "#NCBI_GeneID\tEnsembl_Gene\tHGNC_ID\tsymbol\tname\tRefSeq_nuc\tRefSeq_prot\tEnsembl_nuc"
    "\tEnsembl_prot\tMANE_status\tGRCh38_chr\tchr_start\tchr_end\tchr_strand",
    "GeneID:1\tENSG00000000001.2\tHGNC:1\tGENE1\tgene one\tNM_000001.4\tNP_000001.1\t"
    f"{TID}\tENSP00000000001.3\tMANE Select\tNC_000001.11\t101\t140\t+",
    "GeneID:2\tENSG00000000002.1\tHGNC:2\tGENE2\tgene two\tNR_000002.1\t\t"
    f"{TID_ALT}\t\tMANE Select\tNT_187361.1\t201\t210\t+",
]
# Exon 1 (101-114): a 3-base 5' UTR, then ATG TGA(Sec) AAA GG; the intron (115-130);
# exon 2 (131-140): the C that ends GGC, the stop TAA, a 6-base 3' UTR.
SEQ = {101 + i: b for i, b in enumerate("CCCATGTGAAAAGG" + "GTTTTTTTTTTTTTAG" + "CTAACCCCCC")}
SPLICED = "CCCATGTGAAAAGG" + "CTAACCCCCC"


class _Ref:
    def sequence(self, chrom, start, end):
        return "".join(SEQ.get(p, "N") for p in range(start, end + 1))


def _transcripts():
    return mane_transcripts(read_gtf(GTF), read_summary(SUMMARY))


def test_mane_rows_become_transcripts_and_alt_scaffold_ones_are_left_out():
    transcripts, checks = _transcripts()
    (t,) = transcripts
    assert (t.transcript, t.refseq, t.protein, t.hgnc_id) == (
        TID,
        "NM_000001.4",
        "ENSP00000000001.3",
        "HGNC:1",
    )
    assert (t.chrom, t.strand, t.cds_start, t.cds_end) == ("1", 1, 104, 134), "Stop included"
    assert [(e.number, e.start, e.end) for e in t.exons] == [(1, 101, 114), (2, 131, 140)]
    assert (t.mane_status, t.transcript_set, t.biotype) == (
        "MANE_Select",
        "MANE v1.5",
        "protein_coding",
    )
    assert t.selenocysteine == {2} and "selenocysteine" in t.flags
    assert checks["alt_scaffold_only"] == 1 and checks["kept_MANE_Select"] == 1


def test_a_transcript_that_matches_mane_s_sequences_passes():
    (t,), _ = _transcripts()
    assert t.spliced(_Ref()) == SPLICED and t.cds(_Ref()) == "ATGTGAAAAGGCTAA"
    assert check_transcript(t, _Ref(), {TID: SPLICED}, {t.protein: "MUKG"}) is None


@pytest.mark.parametrize(
    "rna_edit,protein,reason",
    [
        (None, "MUKG", "no_rna"),
        ("A", "MUKG", "rna_differs"),
        ("", "MUKA", "protein_differs"),
    ],
)
def test_a_transcript_that_differs_from_mane_is_refused_with_its_reason(rna_edit, protein, reason):
    (t,), _ = _transcripts()
    rna = {} if rna_edit is None else {TID: SPLICED + rna_edit}
    assert check_transcript(t, _Ref(), rna, {t.protein: protein}) == reason


def test_fasta_is_keyed_by_the_first_word_of_its_header():
    assert read_fasta([">ENST1.2 some text", "acg", "TT", ">ENSP3.4", "MK"]) == {
        "ENST1.2": "ACGTT",
        "ENSP3.4": "MK",
    }


@pytest.fixture
def builder(monkeypatch):
    monkeypatch.setattr(sys, "path", list(sys.path))
    path = Path(__file__).resolve().parents[1] / "scripts" / "build_transcript_cache.py"
    spec = importlib.util.spec_from_file_location("transcript_cache_builder_test", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _twobit(path, seqs, n_blocks):
    """A version-0 2bit file, little-endian, without masks."""
    codes = {"T": 0, "C": 1, "A": 2, "G": 3, "N": 0}
    names = list(seqs)
    index_size = sum(1 + len(n) + 4 for n in names)
    offset = 16 + index_size
    header = struct.pack("<IIII", 0x1A412743, 0, len(names), 0)
    index, records = b"", b""
    for name in names:
        seq, blocks = seqs[name], n_blocks.get(name, [])
        index += (
            struct.pack("B", len(name)) + name.encode() + struct.pack("<I", offset + len(records))
        )
        packed = bytearray((len(seq) + 3) // 4)
        for i, base in enumerate(seq):
            packed[i // 4] |= codes[base] << (6 - 2 * (i % 4))
        records += struct.pack("<II", len(seq), len(blocks))
        records += struct.pack(f"<{len(blocks)}I", *(s for s, _ in blocks))
        records += struct.pack(f"<{len(blocks)}I", *(n for _, n in blocks))
        records += struct.pack("<II", 0, 0) + bytes(packed)
    path.write_bytes(header + index + records)


def test_the_2bit_reader_gives_bases_n_blocks_and_n_off_the_sequence(tmp_path, builder):
    path = tmp_path / "tiny.2bit"
    _twobit(path, {"chr1": "ACGTACGTNNAC", "chrM": "GATC"}, {"chr1": [(8, 2)]})
    reader = builder.TwoBit(path)
    try:
        assert reader.sequence("1", 1, 12) == "ACGTACGTNNAC"
        assert reader.sequence("1", 3, 5) == "GTA"
        assert reader.sequence("1", 11, 14) == "ACNN"
        assert reader.sequence("MT", 1, 4) == "GATC"
        assert reader.length("chrM") == 4
    finally:
        reader.close()
