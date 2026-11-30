"""The mitochondrial transcripts read from an Ensembl MT GFF3, and checked against the rCRS.

Synthetic GFF3 lines in Ensembl 116's layout (gene or ncRNA_gene, then
mRNA, tRNA or rRNA, then exon and CDS) over a synthetic 16,569-base
sequence: a plus-strand gene whose stop is completed by polyadenylation, a
minus-strand gene, a tRNA, and two genes sharing bases in different frames.
"""

import pytest

from allelix.consequence.caller import call
from allelix.consequence.codons import VERTEBRATE_MITOCHONDRIAL, complement
from allelix.consequence.mt_source import (
    GFF3_URL,
    RCRS_LENGTH,
    TRANSCRIPT_SET,
    MtSourceError,
    check_mt,
    read_mt_gff3,
)


def _gene(kind, start, end, strand, gid, name, biotype, hgnc):
    desc = f"synthetic gene [Source:HGNC Symbol%3BAcc:HGNC:{hgnc}]"
    attrs = (
        f"ID=gene:{gid};Name={name};biotype={biotype};description={desc};gene_id={gid};version=1"
    )
    return f"MT\tinsdc\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attrs}"


def _transcript(kind, start, end, strand, tid, gid, biotype, version=2):
    attrs = (
        f"ID=transcript:{tid};Parent=gene:{gid};biotype={biotype};"
        f"tag=Ensembl_canonical;transcript_id={tid};version={version}"
    )
    return f"MT\tinsdc\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attrs}"


def _exon(start, end, strand, tid):
    attrs = f"Parent=transcript:{tid};rank=1;version=1"
    return f"MT\tinsdc\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs}"


def _cds(start, end, strand, tid, pid):
    attrs = f"ID=CDS:{pid};Parent=transcript:{tid};protein_id={pid};version=3"
    return f"MT\tinsdc\tCDS\t{start}\t{end}\t.\t{strand}\t0\t{attrs}"


def _coding(start, end, strand, n):
    gid, tid, pid = f"ENSG0000000000{n}", f"ENST0000000000{n}", f"ENSP0000000000{n}"
    return [
        _gene("gene", start, end, strand, gid, f"MT-G{n}", "protein_coding", 9000 + n),
        _transcript("mRNA", start, end, strand, tid, gid, "protein_coding"),
        _exon(start, end, strand, tid),
        _cds(start, end, strand, tid, pid),
    ]


# G1: 101-107, ATA AAA T (an ATA start, its stop completed to TAA).
# G2: 201-209 on the minus strand, ATG TGG AGG (AGG is a table-2 stop).
# G3 and G4 share 300-303 in different frames: G3 is 295-303 (ATG AAA TAA),
# G4 is 300-308 (ATA AAC TAA), so G3's stop TAA holds G4's start ATA.
G1, G2_TX, G3, G4 = "ATAAAAT", "ATGTGGAGG", "ATGAAATAA", "ATAAACTAA"


def _sequence():
    bases = ["C"] * RCRS_LENGTH
    for i, b in enumerate(G1):
        bases[100 + i] = b
    for i, b in enumerate(complement(G2_TX)):
        bases[200 + i] = b
    for i, b in enumerate(G3):
        bases[294 + i] = b
    for i, b in enumerate(G4):
        assert bases[299 + i] in ("C", b), "G3 and G4 agree on their shared bases"
        bases[299 + i] = b
    return "".join(bases)


SEQ = _sequence()


def _lines():
    return [
        "##gff-version 3",
        "##sequence-region   MT 1 16569",
        "MT\tGRCh38\tchromosome\t1\t16569\t.\t.\t.\tID=chromosome:MT",
        *_coding(101, 107, "+", 1),
        *_coding(201, 209, "-", 2),
        *_coding(295, 303, "+", 3),
        *_coding(300, 308, "+", 4),
        _gene("ncRNA_gene", 500, 560, "-", "ENSG00000000009", "MT-T9", "Mt_tRNA", 9009),
        _transcript("tRNA", 500, 560, "-", "ENST00000000009", "ENSG00000000009", "Mt_tRNA", 1),
        _exon(500, 560, "-", "ENST00000000009"),
    ]


def _read():
    return check_mt(read_mt_gff3(_lines()), SEQ)


def test_the_pinned_source_is_ensembl_116():
    assert "/release-116/" in GFF3_URL and GFF3_URL.endswith(".chromosome.MT.gff3.gz")


def test_each_transcript_is_read_with_its_versioned_ids_and_the_mito_code():
    by_symbol = {t.symbol: t for t in _read()}
    assert sorted(by_symbol) == ["MT-G1", "MT-G2", "MT-G3", "MT-G4", "MT-T9"]
    g1 = by_symbol["MT-G1"]
    assert (g1.transcript, g1.gene_id, g1.protein) == (
        "ENST00000000001.2",
        "ENSG00000000001.1",
        "ENSP00000000001.3",
    )
    assert (g1.chrom, g1.strand, g1.cds_start, g1.cds_end) == ("MT", 1, 101, 107)
    assert (g1.hgnc_id, g1.mane_status, g1.transcript_set) == ("HGNC:9001", "none", TRANSCRIPT_SET)
    assert all(t.codon_table == VERTEBRATE_MITOCHONDRIAL for t in by_symbol.values())
    trna = by_symbol["MT-T9"]
    assert (trna.biotype, trna.coding, trna.strand, trna.protein) == ("Mt_tRNA", False, -1, "")


def test_only_a_cds_that_is_not_whole_codons_is_flagged_incomplete():
    flags = {t.symbol: t.flags for t in _read()}
    assert flags["MT-G1"] == {"incomplete_stop"}
    assert not flags["MT-G2"] and not flags["MT-G3"] and not flags["MT-G4"]


def test_transcripts_come_in_position_order():
    assert [t.tx_start for t in _read()] == sorted(t.tx_start for t in _read())


def test_a_sequence_that_is_not_the_rcrs_is_refused():
    with pytest.raises(MtSourceError, match="16569"):
        check_mt(read_mt_gff3(_lines()), SEQ + "C")  # hg19's chrM is 16,571 bases


@pytest.mark.parametrize(
    "at,base,message",
    [(101, "C", "not a table-2 start"), (104, "T", "only stop")],
    ids=["no_start", "early_stop"],  # CTA is no start; TAA at codon 2 stops early
)
def test_a_cds_without_its_start_or_with_an_early_stop_is_refused(at, base, message):
    seq = SEQ[: at - 1] + base + SEQ[at:]
    with pytest.raises(MtSourceError, match=message):
        check_mt(read_mt_gff3(_lines()), seq)


def test_a_feature_off_mt_or_a_coding_transcript_without_a_cds_is_refused():
    with pytest.raises(MtSourceError, match="not MT"):
        read_mt_gff3([line.replace("MT\t", "1\t", 1) for line in _coding(101, 107, "+", 1)])
    with pytest.raises(MtSourceError, match="CDS"):
        read_mt_gff3(_coding(101, 107, "+", 1)[:3])


class _Ref:
    def sequence(self, chrom, start, end):
        return "".join(SEQ[p - 1] if 1 <= p <= len(SEQ) else "N" for p in range(start, end + 1))


def _coding_entries(pos, alt):
    entries = call(pos, SEQ[pos - 1], alt, _read(), _Ref())
    return {e.transcript.symbol: e for e in entries if e.distance is None}


def test_a_shared_base_gets_one_entry_per_gene_each_in_its_own_frame():
    entries = _coding_entries(301, "C")  # G3's stop TAA > CAA; G4's start ATA > ACA
    assert set(entries) == {"MT-G3", "MT-G4"}
    assert (set(entries["MT-G3"].terms), entries["MT-G3"].codons) == ({"stop_lost"}, "Taa/Caa")
    assert (set(entries["MT-G4"].terms), entries["MT-G4"].codons) == ({"start_lost"}, "aTa/aCa")


def test_the_minus_strand_gene_is_read_in_its_own_orientation():
    e = _coding_entries(209, "C")["MT-G2"]  # genomic T > C is ATG > GTG, a table-2 start
    assert (e.cds_position, e.codons) == ("1", "Atg/Gtg")
    assert set(e.terms) == {"start_retained_variant"}


def test_a_trna_change_is_a_non_coding_exon_entry():
    e = _coding_entries(530, "A")["MT-T9"]
    assert set(e.terms) == {"non_coding_transcript_exon_variant"}
    assert e.hgvsc.startswith("ENST00000000009.1:n.")
