"""A merged record reads exactly as its split forms, the ID column copied to each record or not.

The split forms are what ``bcftools norm -m-`` and ``vt decompose`` write: each copies the ID
column to every record. A written or listed rsID that names another ALT the call carries names that
ALT only: it is no rejection of the call, and it never saves a different ALT whose own name fails,
which is then the conflict, as in the split forms. Only the (record, ALT) pairs that are the
conflict are skipped by the dropped-name counter, and a repeated record counts as one. A call that
carries no ALT beside a missing allele is named and guarded as the same record called 0/0; its
genotype stays a half call. An ALT withheld alone is named as not checked exactly as the same
record alone is.
"""

import contextlib
import json
import re
import sqlite3

import pytest
from click.testing import CliRunner

from allelix.annotators.clinvar import clinvar_db_filename, clinvar_record_name
from allelix.cli import main
from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION, GNOMAD_SCHEMA_VERSION
from allelix.databases.gwas_loader import _CATEGORIZER_VERSION
from allelix.databases.rsid_identity_loader import write_identity_db
from allelix.databases.schema import CLINVAR_SCHEMA, GNOMAD_SCHEMA, GWAS_SCHEMA

P38 = 777201
ELSEWHERE = 555000
R1, R2, R3, R4, R6 = "rs880271201", "rs880271202", "rs880271203", "rs880271204", "rs880271206"


def _stamp(c, name, n, tag):
    c.execute(
        "INSERT INTO database_versions(name,source_url,version,downloaded_at,record_count,"
        "local_version_tag) VALUES (?,?,?,?,?,?)",
        (name, "test://offline", "synthetic", "2026-01-01", n, tag),
    )


def caches(d, *, clinvar=(), identity=(), gnomad=(), gwas=()):
    """clinvar and identity rows: (rsid, chrom, pos38, ref, alt), GRCh37 = pos38 - 100; gnomad
    rows: (chrom, pos38, ref, alt, rsid); gwas rows: (rsid, risk allele)."""
    d.mkdir(parents=True, exist_ok=True)
    for build in ("GRCh37", "GRCh38"):
        with contextlib.closing(sqlite3.connect(d / clinvar_db_filename(build))) as c, c:
            c.executescript(CLINVAR_SCHEMA)
            for i, (rid, chrom, pos38, ref, alt) in enumerate(clinvar):
                c.execute(
                    "INSERT INTO clinvar_variants(rsid,chromosome,position,ref,alt,gene,"
                    "clinical_significance,aggregate,condition,review_status,allele_id) VALUES "
                    "(?,?,?,?,?,?,?,?,?,?,?)",
                    (
                        rid,
                        chrom,
                        pos38 if build == "GRCh38" else pos38 - 100,
                        ref,
                        alt,
                        "VERIFYGENE",
                        "Pathogenic",
                        "Pathogenic",
                        f"Synthetic verification {i}",
                        "criteria provided, single submitter",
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
                "study_accession,trait_category) VALUES (?,?,?,1e-30,?,?,?)",
                (
                    rid,
                    risk,
                    f"Verification trait {rid}",
                    "VERIFYGENE",
                    f"GCST{rid[-4:]}",
                    "disease",
                ),
            )
        _stamp(c, "gwas", len(gwas), f"cv:{_CATEGORIZER_VERSION}")
    sources = {
        "clinvar": bool(clinvar),
        "rsid_identity": bool(identity),
        "gnomad": bool(gnomad),
        "gwas": bool(gwas),
        "pharmgkb": False,
        "snpedia": False,
        "cadd": False,
        "alphamissense": False,
        "transcripts": False,
    }
    (d / "config.toml").write_text(
        "[sources]\n" + "".join(f"{k}={str(v).lower()}\n" for k, v in sources.items())
    )
    return d


LENGTHS = {"1": 248956422, "11": 135086622}


def vcf(path, rows):
    """rows: (chrom, pos, id, ref, alt, gt); unrelated flanks keep the file analyzable."""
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
    for chrom, pos, rid, ref, alt, gt in full:
        text += f"{chrom}\t{pos}\t{rid}\t{ref}\t{alt}\t99\tPASS\t.\tGT:GQ:DP\t{gt}:99:30\n"
    path.write_text(text, encoding="utf-8")
    return path


def invoke(args):
    return CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(main, [str(a) for a in args])


def analyze(data, source, out):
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
        ]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    return json.loads(out.read_text())


def extract(data, source, snps):
    """{rsid: the genotype cell extract shows for it}."""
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


def clinvar_alts(report, pos=P38):
    return sorted(
        {
            a.get("alt")
            for a in report["annotations"]
            if a["source"] == "clinvar" and a.get("position", pos) == pos
        }
    )


def count(report, code):
    return sum(w.get("count") or 0 for w in report.get("report_warnings", []) if w["code"] == code)


# A G A,T 1/2 call and its split forms. The identity table places R1 on this G>A; T's only found
# name is placed at another locus (R3 at 1:555000, from gnomAD or ClinVar), or, as at
# tests/fixtures/mock_vcf.vcf's 1:100000, the written R1 is also placed on G>T at 1:555000, which
# leaves R1 placed at the call's locus and so not foreign to T.
TABLE = [(R1, "1", P38, "G", "A"), (R3, "1", ELSEWHERE, "G", "A")]
SHAPES = {
    "gnomad_on_T": dict(
        clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
        gnomad=[("1", P38, "G", "T", R3)],
        identity=TABLE,
    ),
    "clinvar_on_T": dict(
        clinvar=[("", "1", P38, "G", "A"), (R3, "1", P38, "G", "T")], identity=TABLE
    ),
    "written_two_loci": dict(
        clinvar=[(R2, "1", P38, "G", "A"), (R1, "1", P38, "G", "T")],
        identity=[(R1, "1", P38, "G", "A"), (R1, "1", ELSEWHERE, "G", "T")],
    ),
}


def forms(idcol):
    """The merged record and its bcftools and vt split forms, the ID column copied to each."""
    return {
        "merged": [("1", P38, idcol, "G", "A,T", "1/2")],
        "bcftools": [("1", P38, idcol, "G", "A", "1/0"), ("1", P38, idcol, "G", "T", "0/1")],
        "vt": [("1", P38, idcol, "G", "A", "1/."), ("1", P38, idcol, "G", "T", "./1")],
    }


@pytest.mark.parametrize("idcol", [R1, "."], ids=["written", "dot"])
@pytest.mark.parametrize("shape", list(SHAPES))
def test_a_merged_record_reads_as_its_split_forms_with_the_id_copied_or_not(
    tmp_path, shape, idcol
):
    data = caches(tmp_path / "data", **SHAPES[shape])
    seen = {}
    for form, rows in forms(idcol).items():
        report = analyze(data, vcf(tmp_path / f"{form}.vcf", rows), tmp_path / f"{form}.json")
        seen[form] = (clinvar_alts(report), count(report, "identity_locus_conflict"))
    assert seen["merged"] == seen["bcftools"] == seen["vt"], seen
    if shape == "written_two_loci":
        # R1 is placed on A here and on T at another locus: placed at the call's locus, it is not
        # foreign to T, so T is kept and reported unnamed; a written R1 dropped for T is counted
        # once, in every form
        assert seen["merged"] == (["A", "T"], 1 if idcol == R1 else 0), seen
    else:
        # T's own name fails, so T is the conflict, counted once; a written R1 names A only and
        # never saves T; A keeps its finding
        assert seen["merged"] == (["A"], 1), seen


# A merged call whose T is the conflict alone (ClinVar's own G>T rsID R3, placed only at
# 1:555000) while A has a dropped position-found name: gnomAD's G>A row "R4;R6", R4 placed
# elsewhere, so A is named R6 and R4's drop is counted once.
PARTIAL = dict(
    clinvar=[("", "1", P38, "G", "A"), (R3, "1", P38, "G", "T")],
    gnomad=[("1", P38, "G", "A", f"{R4};{R6}")],
    identity=[(R3, "1", ELSEWHERE, "G", "A"), (R4, "1", ELSEWHERE, "G", "C")],
)


def test_a_merged_partial_conflict_counts_its_other_alts_dropped_name_as_the_split_forms(tmp_path):
    data = caches(tmp_path / "data", **PARTIAL)
    seen = {}
    for form, rows in forms(".").items():
        report = analyze(data, vcf(tmp_path / f"{form}.vcf", rows), tmp_path / f"{form}.json")
        seen[form] = count(report, "position_found_rsid_dropped")
    assert seen["merged"] == seen["bcftools"] == seen["vt"] == 1, seen


def test_a_repeated_merged_partial_conflict_counts_as_one_record(tmp_path):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A"), (R3, "1", P38, "G", "T")],
        identity=TABLE,
    )
    rec = ("1", P38, ".", "G", "A,T", "1/2")
    alone = analyze(data, vcf(tmp_path / "a.vcf", [rec]), tmp_path / "a.json")
    twice = analyze(data, vcf(tmp_path / "b.vcf", [rec, rec]), tmp_path / "b.json")
    assert clinvar_alts(alone) == clinvar_alts(twice) == ["A"]
    # the conflict ALT's foreign rsID is never counted as dropped, through a sibling copy either;
    # the conflict itself is counted once per record, as for a repeated record of one ALT
    for report in (alone, twice):
        assert count(report, "position_found_rsid_dropped") == 0, report["report_warnings"]
    assert count(alone, "identity_locus_conflict") == 1
    assert count(twice, "identity_locus_conflict") == 2


def _reference_reading(data, tmp_path, idcol, alts, gt, snps):
    src = vcf(
        tmp_path / f"{gt.replace('/', '_').replace('|', 'p')}.vcf",
        [("1", P38, idcol, "G", alts, gt)],
    )
    report = analyze(data, src, tmp_path / f"{gt.replace('/', '_').replace('|', 'p')}.json")
    # whether extract answers each rsID (the genotype cell itself is the call's own: G/- or G/G)
    answered = {r: g != "not in file" for r, g in extract(data, src, snps).items()}
    return (
        answered,
        count(report, "identity_locus_conflict"),
        clinvar_alts(report),
        [(u.get("rsid"), u.get("reason")) for u in report.get("high_value_unchecked") or []],
    )


@pytest.mark.parametrize("alts", ["T", "A,T"])
@pytest.mark.parametrize("gt", ["0/.", ".|0"])
def test_a_reference_half_call_reads_as_the_same_record_called_0_0_under_a_foreign_written_rsid(
    tmp_path, gt, alts
):
    # the table places the written R1 only at 1:555000: extract answers nothing under it (case 4),
    # as for the record called 0/0, and every other surface reads as 0/0 does
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
        identity=[(R1, "1", ELSEWHERE, "G", "T")],
        gwas=[(R1, "G")],
    )
    half = _reference_reading(data, tmp_path, R1, alts, gt, [R1])
    hom = _reference_reading(data, tmp_path, R1, alts, "0/0", [R1])
    assert half[0][R1] is False, half
    assert half == hom, (half, hom)


@pytest.mark.parametrize("gt", ["0/.", ".|0"])
def test_a_reference_half_call_reads_as_the_same_record_called_0_0_under_a_foreign_listed_rsid(
    tmp_path, gt
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R2, "1", P38, "G", "A"), (R2, "1", P38, "G", "T")],
        identity=[(R2, "1", ELSEWHERE, "G", "A")],
    )
    half = _reference_reading(data, tmp_path, f"{R1};{R2}", "T", gt, [R1, R2])
    hom = _reference_reading(data, tmp_path, f"{R1};{R2}", "T", "0/0", [R1, R2])
    assert half[0] == {R1: True, R2: False}, half
    assert half == hom, (half, hom)


@pytest.mark.parametrize("gt,shown", [("0/.", "G/-"), (".|0", "-/G")])
def test_a_reference_half_call_still_answers_its_written_rsid_placed_on_the_record(
    tmp_path, gt, shown
):
    # the written R1 is placed on this record's G>A: no name is rejected at a foreign locus, so the
    # half call answers R1, as the same record called 0/0 answers it
    data = caches(tmp_path / "data", **SHAPES["gnomad_on_T"])
    src = vcf(tmp_path / "shown.vcf", [("1", P38, R1, "G", "A,T", gt)])
    assert extract(data, src, [R1])[R1] == shown
    half = _reference_reading(data, tmp_path, R1, "A,T", gt, [R1])
    assert half[0][R1] is True and half[1] == 0, half


HV, HV_POS = "rs1801133", 11796321  # MTHFR, a high-value rsID; G>A on GRCh38


@pytest.mark.parametrize(
    "rows",
    [
        [("1", HV_POS, ".", "G", "A,C", "1/2")],
        [("1", HV_POS, ".", "G", "A", "1/0"), ("1", HV_POS, ".", "G", "C", "0/1")],
        [("1", HV_POS, ".", "G", "A", "1/."), ("1", HV_POS, ".", "G", "C", "./1")],
    ],
    ids=["merged", "bcftools", "vt"],
)
def test_an_alt_withheld_alone_is_named_as_not_checked_as_the_same_record_alone(tmp_path, rows):
    # ClinVar's own G>A row carries the high-value rsID, which the table places only at 1:555000;
    # C is named by R1, placed on G>C here. A is withheld alone, and named as not checked exactly
    # as the A record alone is: under its rejected rsID, with its P/LP gene
    data = caches(
        tmp_path / "data",
        clinvar=[(HV, "1", HV_POS, "G", "A"), ("", "1", HV_POS, "G", "C")],
        identity=[(HV, "1", ELSEWHERE, "G", "A"), (R1, "1", HV_POS, "G", "C")],
    )
    alone = analyze(
        data,
        vcf(tmp_path / "alone.vcf", [("1", HV_POS, ".", "G", "A", "0/1")]),
        tmp_path / "alone.json",
    )
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json")
    assert "A" not in clinvar_alts(report, pos=HV_POS)
    want = [(u["rsid"], u["gene"], u["reason"]) for u in alone["high_value_unchecked"]]
    got = [(u["rsid"], u["gene"], u["reason"]) for u in report.get("high_value_unchecked") or []]
    assert want == [(HV, "MTHFR", "identity_locus_conflict")], want
    assert got == want, report.get("high_value_unchecked")
