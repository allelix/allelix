"""The GRCh37 transcripts: GENCODE's lift37 GTF filtered to MANE-equivalent transcripts.

A lift37 transcript stands for its GRCh38 MANE transcript only when its
ENST and version are MANE's (GENCODE writes a lifted ID with a ``_N``
suffix), it carries the MANE tag of that status, its whole transcript
mapped to one contig (``remap_status full_contig``), and it has the same
number of exons and the same CDS length. Every other is dropped with its
reason; its sequence is checked against MANE's own afterwards, by the
build, on hg19. A dropped transcript leaves its gene without an entry,
never with a wrong one.
"""

import pytest

from allelix.consequence.lift37_source import TRANSCRIPT_SET, lift37_transcripts, mane_lines
from allelix.consequence.mane_source import read_gtf
from allelix.consequence.model import Exon, Transcript

TID = "ENST00000000001.3"
T38 = Transcript(
    TID,
    "ENSG00000000001.2",
    "GENE1",
    "1",
    1,
    (Exon(1, 1101, 1114), Exon(2, 1131, 1140)),
    cds_start=1104,
    cds_end=1134,
    refseq="NM_000001.4",
    hgnc_id="HGNC:1",
    protein="ENSP00000000001.3",
)


def _line(kind, start, end, tid, extra="", strand="+", chrom="chr1"):
    attrs = (
        f'gene_id "ENSG00000000001.2_1"; transcript_id "{tid}"; gene_name "GENE1"; '
        f'transcript_type "protein_coding"; {extra}'
    )
    return f"{chrom}\tENSEMBL\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attrs}"


def _gtf(
    tid=TID + "_1",
    tag='tag "MANE_Select";',
    remap="full_contig",
    exons=((101, 114), (131, 140)),
    cds=((104, 114), (131, 131)),
    stop=(132, 134),
    chrom="chr1",
):
    lines = [_line("transcript", 101, 140, tid, f'{tag} remap_status "{remap}";', chrom=chrom)]
    for n, (lo, hi) in enumerate(exons, 1):
        lines.append(_line("exon", lo, hi, tid, f'exon_number "{n}";', chrom=chrom))
    for lo, hi in cds:
        lines.append(_line("CDS", lo, hi, tid, chrom=chrom))
    if stop:
        lines.append(_line("stop_codon", *stop, tid, chrom=chrom))
    return read_gtf(lines)


def test_an_equivalent_transcript_takes_its_lift37_coordinates_and_keeps_mane_s_ids():
    (t,), checks, dropped = lift37_transcripts(_gtf(), [T38])
    assert (t.transcript, t.refseq, t.protein, t.hgnc_id) == (
        TID,
        "NM_000001.4",
        "ENSP00000000001.3",
        "HGNC:1",
    )
    assert (t.chrom, t.strand, t.cds_start, t.cds_end) == ("1", 1, 104, 134)
    assert [(e.number, e.start, e.end) for e in t.exons] == [(1, 101, 114), (2, 131, 140)]
    assert t.transcript_set == TRANSCRIPT_SET == "MANE v1.5 / GENCODE 50lift37"
    assert checks == {"kept_MANE_Select": 1} and dropped == []


@pytest.mark.parametrize(
    "gtf,reason",
    [
        (dict(tid="ENST00000000001.2_1"), "version_differs"),
        (dict(tid="ENST00000000009.1_1"), "not_in_lift37"),
        (dict(tag='tag "basic";'), "mane_tag_missing"),
        (dict(tag='tag "MANE_Plus_Clinical";'), "mane_tag_missing"),
        (dict(remap="partial"), "remap_partial"),
        (dict(remap="full_fragment"), "remap_full_fragment"),
        (dict(exons=((101, 114), (121, 125), (131, 140))), "exons_differ"),
        (dict(cds=((104, 114), (131, 134)), stop=(135, 137)), "cds_length_differs"),
    ],
)
def test_a_transcript_that_is_not_mane_s_is_dropped_with_its_reason(gtf, reason):
    kept, checks, dropped = lift37_transcripts(_gtf(**gtf), [T38])
    assert kept == []
    assert checks == {f"dropped_{reason}": 1}
    assert dropped == [(TID, "GENE1", reason)]


def test_a_transcript_lifted_to_two_places_is_dropped():
    two = {**_gtf(), **_gtf(tid=TID + "_2")}
    kept, _, dropped = lift37_transcripts(two, [T38])
    assert kept == [] and dropped == [(TID, "GENE1", "mapped_more_than_once")]


def test_the_lifted_chromosome_is_the_gtf_s():
    (t,), _, _ = lift37_transcripts(_gtf(chrom="chr2"), [T38])
    assert t.chrom == "2"


def test_only_mane_transcripts_lines_are_read_whatever_their_version():
    other = 'gene_id "G"; transcript_id "ENST00000000777.1_1";'
    lines = [
        'chr1\tE\tgene\t1\t9\t.\t+\t.\tgene_id "G";',
        f'chr1\tE\texon\t1\t9\t.\t+\t.\ttranscript_id "{TID}_1";',
        'chr1\tE\texon\t1\t9\t.\t+\t.\ttranscript_id "ENST00000000001.2_4";',
        f"chr1\tE\texon\t1\t9\t.\t+\t.\t{other}",
    ]
    assert list(mane_lines(lines, [T38])) == lines[1:3]


def test_a_transcript_lift37_places_on_a_paralog_s_locus_is_dropped():
    # RPS17's MANE transcript: lift37 places it, whole and otherwise equivalent, on the
    # paralogous RPS17L locus of GRCh37, not RPS17's own
    from dataclasses import replace

    rps17 = replace(T38, transcript="ENST00000647841.1", symbol="RPS17")
    kept, checks, dropped = lift37_transcripts(_gtf(tid="ENST00000647841.1_9"), [rps17])
    assert kept == []
    assert dropped == [("ENST00000647841.1", "RPS17", "paralog_locus")]
    assert checks == {"dropped_paralog_locus": 1}


def test_formats_md_names_the_paralog_locus_drop():
    from pathlib import Path

    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    assert (
        "RPS17's MANE transcript is left out too: lift37 placed it on the paralogous RPS17L locus"
        in text
    )
