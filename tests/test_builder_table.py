"""Small independent build checks; synthetic inputs only."""

import contextlib
import gzip
import hashlib
import importlib.util
import sqlite3
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

from allelix.consequence.lift37_source import lift37_transcripts
from allelix.consequence.mane_source import read_gtf
from allelix.consequence.model import Exon, Transcript

ROOT = Path(__file__).resolve().parents[1]


def builder():
    spec = importlib.util.spec_from_file_location(
        "review_build", ROOT / "scripts/build_transcript_cache.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def feature(kind, tid, start, strand="+", version=".3", lift=False):
    ident = tid + version + ("_1" if lift else "")
    attrs = (
        f'gene_id "GENE{tid}"; gene_name "SYN"; transcript_id "{ident}"; '
        'transcript_type "protein_coding"; tag "MANE_Select"; '
        'remap_status "full_contig"; exon_number "1";'
    )
    return f"chr1\tSYN\t{kind}\t{start}\t{start + 8}\t.\t{strand}\t.\t{attrs}\n"


def test_build_drops_and_artifacts(tmp_path, monkeypatch):
    b = builder()
    mane = tmp_path / "mane"
    mane.mkdir()
    tids = [f"ENST{i:011}" for i in range(1, 5)]
    header = (
        "#Ensembl_Gene\tHGNC_ID\tsymbol\tRefSeq_nuc\tRefSeq_prot\tEnsembl_nuc\t"
        "Ensembl_prot\tMANE_status\tGRCh38_chr\n"
    )
    summary = header + "".join(
        f"GENE{t}\tHGNC:1\tSYN\tNM_1\tNP_1\t{t}.3\tP{i}\tMANE Select\tNC_000001.11\n"
        for i, t in enumerate(tids)
    )
    gtf = "".join(
        feature(k, t, 1001 + i * 20)
        for i, t in enumerate(tids)
        for k in ("transcript", "exon", "CDS")
    )
    rna = "".join(
        f">{t}.3\n" + ("ATGAAATAA" if i == 2 else "ATGGAATAA") + "\n" for i, t in enumerate(tids)
    )
    protein = "".join(f">P{i}\n" + ("MK" if i == 3 else "ME") + "\n" for i in range(4))
    for key, text in dict(gtf=gtf, summary=summary, rna=rna, protein=protein).items():
        with gzip.open(mane / b.MANE_FILES[key], "wt") as out:
            out.write(text)
    lift = tmp_path / "gencode.v50lift37.basic.annotation.gtf"
    lift.write_text(
        "".join(
            feature(k, t, 101 + i * 20, version=".4" if i == 1 else ".3", lift=True)
            for i, t in enumerate(tids)
            for k in ("transcript", "exon", "CDS")
        )
        + "".join(
            f"chr1\tSYN\tgene\t{101 + i * 20}\t{109 + i * 20}\t.\t+\t.\t"
            f'gene_id "GENE{t}"; gene_type "protein_coding";\n'
            for i, t in enumerate(tids)
        )
    )
    lift.write_bytes(gzip.compress(lift.read_bytes(), mtime=0))
    nuclear = tmp_path / "hg19"
    nuclear.write_bytes(b"nuclear")
    mtref = tmp_path / "rcrs"
    mtref.write_bytes(b"rcrs")
    gff = tmp_path / "mt.gff"
    gff.write_bytes(b"synthetic MT")

    class Reference:
        def __init__(self, path):
            self.path = path

        def sequence(self, chrom, start, end):
            if chrom == "MT":
                assert self.path == mtref, "hg19 mitochondrial sequence must never be used"
                return "A" * (end - start + 1)
            assert self.path == nuclear
            bases = {101 + i * 20 + j: v for i in range(4) for j, v in enumerate("ATGGAATAA")}
            return "".join(bases.get(p, "N") for p in range(start, end + 1))

        def close(self):
            pass

    monkeypatch.setattr(b, "TwoBit", Reference)

    def mt(args, ref):
        assert ref.path == mtref
        return [
            Transcript("MT_SYN", "MT_GENE", "MT_SYN", "MT", 1, (Exon(1, 1, 9),), biotype="rRNA")
        ]

    monkeypatch.setattr(b, "_mt", mt)
    args = SimpleNamespace(
        mane_dir=mane,
        reference=nuclear,
        mt_reference=mtref,
        mt_gff3=gff,
        gencode_gtf=lift,
        output_dir=tmp_path / "out",
        source_date="2026-11-20",
        allow_drops=3,
        gzip=True,
        flank=0,
    )
    assert b.build_grch37(args) == 2
    with contextlib.closing(
        sqlite3.connect(args.output_dir / "transcripts.GRCh37.sqlite")
    ) as conn:
        assert conn.execute(
            "select transcript from transcripts order by transcript"
        ).fetchall() == [(tids[0] + ".3",), ("MT_SYN",)]
        checks = dict(conn.execute('select "check",count from build_checks'))
        assert checks == {
            "dropped_version_differs": 1,
            "dropped_rna_differs": 1,
            "dropped_protein_differs": 1,
            "kept_MANE_Select": 1,
            "kept_mt": 1,
        }
        assert conn.execute("select count(*) from gene_spans where chrom='1'").fetchone() == (4,)
    lines = (args.output_dir / "transcripts.GRCh37.dropped.tsv").read_text().splitlines()
    assert lines[1:] == [
        tids[1] + ".3\tSYN\tversion_differs",
        tids[2] + ".3\tSYN\trna_differs",
        tids[3] + ".3\tSYN\tprotein_differs",
    ]
    with contextlib.closing(
        sqlite3.connect(args.output_dir / "transcripts.GRCh37.sqlite")
    ) as conn:
        rows = conn.execute(
            "select transcript,symbol,reason from dropped_transcripts order by transcript"
        ).fetchall()
    assert rows == [tuple(line.split("\t")) for line in lines[1:]], (
        "builder table must equal its published dropped.tsv"
    )
    sha = hashlib.sha256(
        (args.output_dir / "transcripts.GRCh37.sqlite.gz").read_bytes()
    ).hexdigest()
    with contextlib.closing(
        sqlite3.connect(args.output_dir / "transcript_windows.GRCh37.sqlite")
    ) as conn:
        assert conn.execute(
            "select sha256 from source_files where name='transcripts.GRCh37.sqlite.gz'"
        ).fetchone() == (sha,)
    old = {p.name: p.read_bytes() for p in args.output_dir.iterdir()}
    assert b.build_grch37(args) == 2
    assert old == {p.name: p.read_bytes() for p in args.output_dir.iterdir()}


def test_minus_strand_and_noncoding_are_preserved():
    t = Transcript(
        "ENST00000000001.3", "G", "S", "1", -1, (Exon(1, 101, 109),), cds_start=101, cds_end=109
    )
    lines = [
        feature(k, "ENST00000000001", 201, strand="-", lift=True)
        for k in ("transcript", "exon", "CDS")
    ]
    (lifted,), _, drops = lift37_transcripts(read_gtf(lines), [t])
    assert (
        not drops and lifted.strand == -1 and lifted.cds_cdna_end - lifted.cds_cdna_start + 1 == 9
    )
    t = replace(t, cds_start=None, cds_end=None, protein="", biotype="non_coding")
    (lifted,), _, drops = lift37_transcripts(read_gtf(lines[:2]), [t])
    assert not drops and not lifted.coding
