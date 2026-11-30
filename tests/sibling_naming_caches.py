"""Synthetic source caches on chr1 and chr11, and the VCF and CLI helpers that read them.

``caches`` writes ClinVar (both builds), the identity table, gnomAD, the GWAS
Catalog and optionally ClinPGx, each with its installed schema and version tag,
so every command runs offline. A row's GRCh37 position is its GRCh38 position
less 100. ``vcf`` writes the given records, each with an optional FILTER,
between two unrelated flanking records. All rsIDs and loci are synthetic.
"""

import contextlib
import json
import re
import sqlite3
from pathlib import Path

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

P38 = 777201
HBB = 5227003
R1, R2 = "rs880271201", "rs880271202"
LENGTHS = {"1": 248956422, "11": 135086622}


def _stamp(c, name, n, tag):
    c.execute(
        "INSERT INTO database_versions(name,source_url,version,downloaded_at,record_count,"
        "local_version_tag) VALUES (?,'test://offline','synthetic','2026-01-01',?,?)",
        (name, n, tag),
    )


def caches(d, *, clinvar=(), identity=(), gwas=(), gnomad=(), pharmgkb=(), identity_on=None):
    """clinvar and identity rows: (rsid, chrom, pos38, ref, alt); gnomad rows: (chrom, pos38,
    ref, alt, rsid); gwas rows: (rsid, risk allele); pharmgkb (ClinPGx) rows: (rsid, genotype)."""
    d.mkdir(parents=True, exist_ok=True)
    for build in ("GRCh37", "GRCh38"):
        with contextlib.closing(sqlite3.connect(d / clinvar_db_filename(build))) as c, c:
            c.executescript(CLINVAR_SCHEMA)
            for i, (rid, chrom, pos38, ref, alt) in enumerate(clinvar):
                c.execute(
                    "INSERT INTO clinvar_variants(rsid,chromosome,position,ref,alt,gene,"
                    "clinical_significance,aggregate,condition,review_status,allele_id) VALUES "
                    "(?,?,?,?,?,'VERIFYGENE','Pathogenic','Pathogenic',?,"
                    "'criteria provided, single submitter',?)",
                    (
                        rid,
                        chrom,
                        pos38 if build == "GRCh38" else pos38 - 100,
                        ref,
                        alt,
                        f"Synthetic verification {i}",
                        88101 + i,
                    ),
                )
            _stamp(
                c, clinvar_record_name(build), len(clinvar), f"iv:{CLINVAR_INTERPRETER_VERSION}"
            )
    write_identity_db(
        [(r, ch, p - 100, ref, alt, p, ref, alt, 0) for r, ch, p, ref, alt in identity],
        d / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://offline",
        downloaded_at="2026-01-01",
    )
    with contextlib.closing(sqlite3.connect(d / "gnomad.sqlite")) as c, c:
        c.executescript(GNOMAD_SCHEMA)
        for chrom, pos, ref, alt, rsid in gnomad:
            c.execute(
                "INSERT INTO gnomad_frequencies(chrom,pos,ref,alt,rsid,af,af_popmax) "
                "VALUES (?,?,?,?,?,0.01,0.01)",
                (chrom, pos, ref, alt, rsid),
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
    cfg = {
        "clinvar": bool(clinvar),
        "rsid_identity": bool(identity) if identity_on is None else identity_on,
        "gnomad": bool(gnomad),
        "gwas": bool(gwas),
        "pharmgkb": bool(pharmgkb),
        "snpedia": False,
        "cadd": False,
        "alphamissense": False,
        "transcripts": False,
    }
    (d / "config.toml").write_text(
        "[sources]\n" + "".join(f"{k}={str(v).lower()}\n" for k, v in cfg.items())
    )
    return d


def vcf(path, rows):
    """rows: (chrom, pos, id, ref, alt, gt[, filter]), between two unrelated flanking records."""
    text = "##fileformat=VCFv4.2\n" + "".join(
        f"##contig=<ID={c},length={n}>\n" for c, n in LENGTHS.items()
    )
    text += (
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    full = [("1", 100001, ".", "G", "T", "0/1"), *rows, ("1", 999991, ".", "G", "T", "0/1")]
    for row in full:
        chrom, pos, rid, ref, alt, gt = row[:6]
        filt = row[6] if len(row) > 6 else "PASS"
        text += f"{chrom}\t{pos}\t{rid}\t{ref}\t{alt}\t99\t{filt}\t.\tGT:GQ:DP\t{gt}:99:30\n"
    path.write_text(text, encoding="utf-8")
    return path


def invoke(args):
    return CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(main, [str(a) for a in args])


def analyze(data, source, out, *extra):
    result = invoke(
        [
            "analyze",
            source,
            "--data-dir",
            data,
            "--no-update",
            "--build",
            "GRCh38",
            "--gwas-all",
            "--gwas-min-magnitude",
            "0",
            "--min-magnitude",
            "0",
            "--include-benign",
            "--output",
            out,
            *extra,
        ]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    return json.loads(out.read_text())


def extract_genotypes(data, source, snps):
    """{rsid: genotype cell} from extract's table ('not in file' where it says so)."""
    result = invoke(
        ["extract", source, "--data-dir", data, "--snps", ",".join(snps), "--build", "grch38"]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    out = {}
    for line in result.output.splitlines():
        cells = [c.strip() for c in re.split(r"[│|]", line)]
        for s in snps:
            if s in cells:
                rest = [c for c in cells[cells.index(s) + 1 :] if c]
                out[s] = rest[2] if len(rest) >= 3 else ""
    return out


def plink_rows(data, source, out):
    """The .bim rows export plink writes for ``source``."""
    result = invoke(
        ["export", "plink", source, "--data-dir", data, "-o", out, "--build", "grch38"]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    return [line.split("\t") for line in Path(f"{out}.bim").read_text().splitlines()]


def findings(report, source):
    return {(a["rsid"], a.get("alt")) for a in report["annotations"] if a["source"] == source}
