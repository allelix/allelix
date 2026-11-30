"""Offline synthetic source caches and CLI controls for reader contracts."""

import contextlib
import json
import sqlite3

from click.testing import CliRunner

from allelix.annotators.clinvar import clinvar_db_filename, clinvar_record_name
from allelix.cli import main
from allelix.databases._versions import (
    CLINVAR_INTERPRETER_VERSION,
    GNOMAD_SCHEMA_VERSION,
    PHARMGKB_INTERPRETER_VERSION,
)
from allelix.databases.gwas_loader import _CATEGORIZER_VERSION
from allelix.databases.rsid_identity_loader import write_identity_db
from allelix.databases.schema import CLINVAR_SCHEMA, GNOMAD_SCHEMA, GWAS_SCHEMA, PHARMGKB_SCHEMA
from allelix.databases.snpedia_parser import _PARSER_VERSION, _STRUCTURED_SCHEMA

P38, P37 = 777201, 777101
R1, R2 = "rs880271201", "rs880271202"
HV = "rs1801133"  # a high-value rsID, placed here only by the synthetic identity table


def _stamp(c, name, n, tag):
    c.execute(
        "INSERT INTO database_versions(name,source_url,version,downloaded_at,record_count,"
        "local_version_tag) VALUES (?,'test://offline','synthetic','2026-01-01',?,?)",
        (name, n, tag),
    )


def caches(d, *, clinvar=(), identity=(), gnomad=(), gwas=(), pharmgkb=(), snpedia=()):
    """clinvar: (rsid, ref, alt) at P38/P37 on chr1, or (rsid, pos38, ref, alt)."""
    d.mkdir(parents=True, exist_ok=True)
    for build in ("GRCh37", "GRCh38"):
        with contextlib.closing(sqlite3.connect(d / clinvar_db_filename(build))) as c, c:
            c.executescript(CLINVAR_SCHEMA)
            for i, row in enumerate(clinvar):
                rid, pos38, ref, alt = row if len(row) == 4 else (row[0], P38, row[1], row[2])
                pos = pos38 if build == "GRCh38" else pos38 - 100
                c.execute(
                    "INSERT INTO clinvar_variants(rsid,chromosome,position,ref,alt,gene,"
                    "clinical_significance,aggregate,condition,review_status,allele_id) VALUES "
                    "(?,'1',?,?,?,'VERIFYGENE','Pathogenic','Pathogenic','Synthetic verification',"
                    "'criteria provided, single submitter',?)",
                    (rid, pos, ref, alt, 88101 + i),
                )
            _stamp(
                c, clinvar_record_name(build), len(clinvar), f"iv:{CLINVAR_INTERPRETER_VERSION}"
            )
    write_identity_db(
        [(r, "1", p38 - 100, ref, alt, p38, ref, alt, 0) for r, p38, ref, alt in identity],
        d / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://offline",
        downloaded_at="2026-01-01",
    )
    with contextlib.closing(sqlite3.connect(d / "gnomad.sqlite")) as c, c:
        c.executescript(GNOMAD_SCHEMA)
        for rid, ref, alt in gnomad:
            c.execute(
                "INSERT INTO gnomad_frequencies(chrom,pos,ref,alt,rsid,af) "
                "VALUES ('1',?,?,?,?,0.01)",
                (P38, ref, alt, rid),
            )
        _stamp(c, "gnomad", len(gnomad), f"sv:{GNOMAD_SCHEMA_VERSION}")
    with contextlib.closing(sqlite3.connect(d / "gwas.sqlite")) as c, c:
        c.executescript(GWAS_SCHEMA)
        for rid, risk in gwas:
            c.execute(
                "INSERT INTO gwas_associations(rsid,risk_allele,trait,p_value,gene,"
                "study_accession,trait_category) VALUES (?,?,?,1e-30,'VERIFYGENE',?,'disease')",
                (rid, risk, f"Verification trait {rid}", f"GCST{rid[-4:]}"),
            )
        _stamp(c, "gwas", len(gwas), f"cv:{_CATEGORIZER_VERSION}")
    if pharmgkb:
        with contextlib.closing(sqlite3.connect(d / "pharmgkb.sqlite")) as c, c:
            c.executescript(PHARMGKB_SCHEMA)
            for i, (rid, gt) in enumerate(pharmgkb):
                c.execute(
                    "INSERT INTO pharmgkb_annotations(rsid,genotype,gene,drugs,phenotype,"
                    "phenotype_category,annotation_text,level_of_evidence,score,pgkb_annotation_id,"
                    "function_class,is_nonfinding) VALUES (?,?,'VERIFYGENE','Synthetic drug',"
                    "'Synthetic response','Efficacy','Verification','1A',10,?,'decreased',0)",
                    (rid, gt, str(89101 + i)),
                )
            _stamp(c, "pharmgkb", len(pharmgkb), f"iv:{PHARMGKB_INTERPRETER_VERSION}")
    if snpedia:
        with contextlib.closing(sqlite3.connect(d / "snpedia.sqlite")) as c, c:
            c.executescript(_STRUCTURED_SCHEMA)
            for rid, a1, a2 in snpedia:
                c.execute(
                    "INSERT INTO snpedia_genotypes(rsid,allele1,allele2,magnitude,repute,summary,"
                    "gene,orientation) VALUES (?,?,?,6,'Bad','Verification','VERIFYGENE','plus')",
                    (rid, a1, a2),
                )
            _stamp(c, "snpedia", len(snpedia), f"pv:{_PARSER_VERSION}")
    cfg = {
        "clinvar": bool(clinvar),
        "rsid_identity": bool(identity),
        "gnomad": bool(gnomad),
        "gwas": bool(gwas),
        "pharmgkb": bool(pharmgkb),
        "snpedia": bool(snpedia),
        "cadd": False,
        "alphamissense": False,
        "transcripts": False,
    }
    (d / "config.toml").write_text(
        "[sources]\n" + "".join(f"{k}={str(v).lower()}\n" for k, v in cfg.items())
    )
    return d


HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    '##ALT=<ID=NON_REF,Description="Any other allele">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
)


def vcf(path, rows):
    """rows: (pos, id, ref, alt, gt[, info]); unrelated flanks keep the file analyzable."""
    full = [(100001, ".", "G", "T", "0/1"), *rows, (999991, ".", "G", "T", "0/1")]
    text = HEADER
    for r in full:
        pos, rid, ref, alt, gt = r[:5]
        info = r[5] if len(r) > 5 else "."
        text += f"1\t{pos}\t{rid}\t{ref}\t{alt}\t99\tPASS\t{info}\tGT:GQ:DP\t{gt}:99:30\n"
    path.write_text(text)
    return path


def invoke(args):
    return CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(main, [str(a) for a in args])


def analyze(data, source, out, *extra, build="GRCh38"):
    result = invoke(
        [
            "analyze",
            source,
            "--data-dir",
            data,
            "--no-update",
            "--build",
            build,
            "--gwas-all",
            "--gwas-min-magnitude",
            "0",
            "--min-magnitude",
            "0",
            "--snpedia-min-magnitude",
            "0",
            "--include-benign",
            "--output",
            out,
            *extra,
        ]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    return json.loads(out.read_text())


def found(report, source):
    return {
        (a["rsid"], a["alt"], a["zygosity"])
        for a in report["annotations"]
        if a["source"] == source
    }


def records(path):
    return [line.split("\t") for line in path.read_text().splitlines() if line and line[0] != "#"]


GWAS_COLS = [
    "DATE ADDED TO CATALOG",
    "PUBMEDID",
    "FIRST AUTHOR",
    "DATE",
    "JOURNAL",
    "LINK",
    "STUDY",
    "DISEASE/TRAIT",
    "INITIAL SAMPLE SIZE",
    "REPLICATION SAMPLE SIZE",
    "REGION",
    "CHR_ID",
    "CHR_POS",
    "REPORTED GENE(S)",
    "MAPPED_GENE",
    "UPSTREAM_GENE_ID",
    "DOWNSTREAM_GENE_ID",
    "SNP_GENE_IDS",
    "UPSTREAM_GENE_DISTANCE",
    "DOWNSTREAM_GENE_DISTANCE",
    "STRONGEST SNP-RISK ALLELE",
    "SNPS",
    "MERGED",
    "SNP_ID_CURRENT",
    "CONTEXT",
    "INTERGENIC",
    "RISK ALLELE FREQUENCY",
    "P-VALUE",
    "PVALUE_MLOG",
    "OR or BETA",
    "95% CI (TEXT)",
    "PLATFORM [SNPS PASSING QC]",
    "CNV",
    "MAPPED_TRAIT",
    "MAPPED_TRAIT_URI",
    "STUDY ACCESSION",
    "GENOTYPING TECHNOLOGY",
]


def _gwas_row(rsid, allele, odds, ci, p, study):
    row = dict.fromkeys(GWAS_COLS, "")
    row.update(
        {
            "DISEASE/TRAIT": "Synthetic disease",
            "STRONGEST SNP-RISK ALLELE": f"{rsid}-{allele}",
            "SNPS": rsid,
            "P-VALUE": p,
            "OR or BETA": odds,
            "95% CI (TEXT)": ci,
            "MAPPED_TRAIT": "synthetic disease",
            "MAPPED_TRAIT_URI": "http://example.org/EFO_0000001",
            "STUDY ACCESSION": study,
            "MAPPED_GENE": "VERIFYGENE",
            "PUBMEDID": "1",
        }
    )
    return "\t".join(row[c] for c in GWAS_COLS)


def _two_rsid_data(path):
    return caches(
        path,
        clinvar=[(R1, "G", "A"), (R2, "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
        gnomad=[(R1, "G", "A"), (R2, "G", "T")],
        gwas=[(R1, "A"), (R2, "T")],
    )


def signature(report):
    return sorted(
        (a["source"], a["rsid"], a["alt"], a["genotype_match"], a["zygosity"])
        for a in report["annotations"]
    )


def extract(data, path, build, names):
    result = invoke(
        ["extract", path, "--data-dir", data, "--build", build, "--snps", ",".join(names)]
    )
    assert result.exit_code == 0, (result.output, repr(result.exception))
    return result.output


def warning(report, code):
    return next((x["count"] for x in report.get("report_warnings", []) if x["code"] == code), 0)
