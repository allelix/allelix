"""Rare, measured third alleles must not alone make both strands fit."""

import json
import sqlite3
from contextlib import closing

import pytest
from click.testing import CliRunner

from allelix.annotators import get_annotators
from allelix.cli import main
from allelix.databases._versions import GNOMAD_SCHEMA_VERSION, PHARMGKB_INTERPRETER_VERSION
from allelix.databases.gwas_loader import _CATEGORIZER_VERSION
from allelix.databases.rsid_identity_loader import write_identity_db
from allelix.databases.schema import GNOMAD_SCHEMA, GWAS_SCHEMA, PHARMGKB_SCHEMA
from allelix.databases.snpedia_parser import _PARSER_VERSION, _STRUCTURED_SCHEMA
from allelix.models import Variant

RS = "rs880280301"
POS = {"GRCh37": 103001, "GRCh38": 203001}
LENGTH = {"GRCh37": 249250621, "GRCh38": 248956422}
DISABLED = frozenset({"clinvar", "pharmgkb", "snpedia", "alphamissense", "cadd"})


def stamp(conn, name, count, tag):
    conn.execute(
        "INSERT INTO database_versions "
        "(name,source_url,version,downloaded_at,record_count,local_version_tag) "
        "VALUES (?, 'test://synthetic', 'synthetic', '2026-11-20T00:00:00Z', ?, ?)",
        (name, count, tag),
    )


def caches(
    root,
    *,
    ref="G",
    risk="T",
    rare_af=0.0001,
    rare_at_site=True,
    missing_rare=False,
    common_af=0.15,
    af_popmax=None,
):
    root.mkdir(parents=True, exist_ok=True)
    # G/T/A or C/T/A: a T row fits directly and via A's complement until
    # the low-frequency A is excluded from the strand-evidence set.
    write_identity_db(
        [(RS, "1", POS["GRCh37"], ref, alt, POS["GRCh38"], ref, alt, 0) for alt in ("T", "A")],
        root / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://identity",
        downloaded_at="2026-11-20T00:00:00Z",
    )
    with closing(sqlite3.connect(root / "gwas.sqlite")) as c, c:
        c.executescript(GWAS_SCHEMA)
        c.execute(
            "INSERT INTO gwas_associations "
            "(rsid,risk_allele,trait,p_value,or_beta,ci_text,gene,study_accession,"
            "pubmed_id,trait_category) VALUES (?,?, 'Synthetic disease',1e-120,3.1,"
            "'[2.7-3.5]','SYNGENE','GCST-SYN','1','disease')",
            (RS, risk),
        )
        stamp(c, "gwas", 1, f"cv:{_CATEGORIZER_VERSION}")
    with closing(sqlite3.connect(root / "gnomad.sqlite")) as c, c:
        c.executescript(GNOMAD_SCHEMA)
        c.execute(
            "INSERT INTO gnomad_frequencies (chrom,pos,ref,alt,rsid,af,af_popmax) "
            "VALUES ('1',?,?, 'T',?,?,?)",
            (POS["GRCh38"], ref, RS, common_af, common_af),
        )
        if not missing_rare:
            c.execute(
                "INSERT INTO gnomad_frequencies (chrom,pos,ref,alt,rsid,af,af_popmax) "
                "VALUES ('1',?,?, 'A',?,?,?)",
                (POS["GRCh38"] + (0 if rare_at_site else 500), ref, RS, rare_af, af_popmax),
            )
        stamp(c, "gnomad", 1 if missing_rare else 2, f"sv:{GNOMAD_SCHEMA_VERSION}")
    return root


def run(root, build, *, ref="G", batch=False, switched_off=(), alleles=None):
    sources = get_annotators(
        root, switched_off=DISABLED | frozenset(switched_off), gwas_filter_traits=False
    )
    try:
        gwas = next(s for s in sources if s.name == "gwas")
        call = Variant(RS, "1", POS[build], *(alleles or (ref, "T")), build=build, ref=ref)
        rows = list(gwas.batch_annotate([call])) if batch else gwas.annotate(call)
        return [
            (a.rsid, a.alt, a.genotype_match, a.effect_direction) for a in rows
        ], gwas.run_counts()
    finally:
        for source in sources:
            source.close()


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("batch", [False, True])
@pytest.mark.parametrize("ref", ["G", "C"])
@pytest.mark.parametrize("risk", ["T", "A"])
def test_measured_rare_third_allele_releases_one_definite_reading(
    tmp_path, build, batch, ref, risk
):
    root = caches(tmp_path, ref=ref, risk=risk)
    rows, counts = run(root, build, ref=ref, batch=batch)
    # T reads direct; A reads complement-to-T. Both describe the same
    # carried forward T; no direct A match is invented in this G/T or C/T call.
    assert len(rows) == 1
    assert rows[0][0:2] == (RS, "T")
    assert rows[0][3] == "increases"
    assert counts.get("both_fit", 0) == 0


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("batch", [False, True])
@pytest.mark.parametrize(
    "af,expected", [(0.0, True), (0.000999, True), (0.001, False), (0.001001, False)]
)
def test_threshold_is_strictly_below_one_in_a_thousand(tmp_path, build, batch, af, expected):
    rows, counts = run(caches(tmp_path, rare_af=af), build, batch=batch)
    assert bool(rows) is expected
    assert counts.get("both_fit", 0) == (0 if expected else 1)


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize(
    "mode", ["missing-row", "null-af", "wrong-position", "disabled", "absent"]
)
def test_absent_or_unusable_frequency_is_not_evidence_of_rarity(tmp_path, build, mode):
    root = caches(
        tmp_path,
        missing_rare=mode == "missing-row",
        rare_af=None if mode == "null-af" else 0.0001,
        rare_at_site=mode != "wrong-position",
    )
    if mode == "absent":
        (root / "gnomad.sqlite").unlink()
    rows, counts = run(root, build, switched_off={"gnomad"} if mode == "disabled" else ())
    assert rows == []
    assert counts.get("both_fit", 0) == 1


@pytest.mark.parametrize("build", POS)
def test_switching_identity_off_is_not_replaced_with_gnomad_inference(tmp_path, build):
    rows, _ = run(caches(tmp_path), build, switched_off={"rsid_identity"})
    assert rows == []


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize(
    "global_af,popmax,expected",
    [
        (0.0001, 0.02, False),
        (0.0001, 0.001, False),
        (0.0001, 0.0009, True),
        (0.0001, None, True),
        (0.01, None, False),
    ],
)
def test_popmax_is_used_when_present_global_only_when_unavailable(
    tmp_path, build, global_af, popmax, expected
):
    rows, _ = run(caches(tmp_path, rare_af=global_af, af_popmax=popmax), build)
    assert bool(rows) is expected


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize(
    "column", ["af_afr", "af_amr", "af_asj", "af_eas", "af_fin", "af_nfe", "af_sas"]
)
def test_any_common_group_prevents_pruning_even_if_grpmax_is_rare(tmp_path, build, column):
    root = caches(tmp_path, rare_af=0.0001, af_popmax=0.0001)
    with closing(sqlite3.connect(root / "gnomad.sqlite")) as c, c:
        c.execute(f"UPDATE gnomad_frequencies SET {column}=0.02 WHERE alt='A'")
    rows, counts = run(root, build)
    assert rows == []
    assert counts.get("both_fit", 0) == 1


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("column", ["af_asj", "af_fin"])
def test_valid_group_value_is_used_without_global_or_grpmax(tmp_path, build, column):
    root = caches(tmp_path, rare_af=None, af_popmax=None)
    with closing(sqlite3.connect(root / "gnomad.sqlite")) as c, c:
        c.execute(f"UPDATE gnomad_frequencies SET {column}=0.0001 WHERE alt='A'")
    rows, _ = run(root, build)
    assert len(rows) == 1 and rows[0][1] == "T"


@pytest.mark.parametrize("build", POS)
def test_invalid_group_value_does_not_hide_another_valid_common_group(tmp_path, build):
    root = caches(tmp_path, rare_af=0.0001, af_popmax=-1)
    with closing(sqlite3.connect(root / "gnomad.sqlite")) as c, c:
        c.execute("UPDATE gnomad_frequencies SET af_asj=0.02,af_fin=0.0001 WHERE alt='A'")
    rows, _ = run(root, build)
    assert rows == []


@pytest.mark.parametrize("build", POS)
def test_global_is_not_a_substitute_for_present_but_invalid_group_data(tmp_path, build):
    root = caches(tmp_path, rare_af=0.0001, af_popmax=-1)
    rows, counts = run(root, build)
    assert rows == []
    assert counts.get("both_fit", 0) == 1


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("bad", [-0.01, 1.01, float("inf"), -float("inf"), "unusable"])
@pytest.mark.parametrize("field", ["af", "af_popmax"])
def test_invalid_selected_frequency_is_unknown_not_rare(tmp_path, build, bad, field):
    root = caches(tmp_path)
    with closing(sqlite3.connect(root / "gnomad.sqlite")) as c, c:
        # Column is a fixed test parameter, never source text.
        c.execute(f"UPDATE gnomad_frequencies SET {field}=? WHERE alt='A'", (bad,))
    rows, counts = run(root, build)
    assert rows == []
    assert counts.get("both_fit", 0) == 1


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("alleles", [("A", "T"), ("A", "A")])
def test_called_rare_alt_is_never_pruned(tmp_path, build, alleles):
    rows, counts = run(caches(tmp_path), build, alleles=alleles)
    assert rows == []
    assert counts.get("both_fit", 0) == 1


@pytest.mark.parametrize("build", POS)
def test_reference_and_palindromic_site_are_not_pruned(tmp_path, build):
    root = caches(tmp_path, ref="A")
    with closing(sqlite3.connect(root / "rsid_identity.sqlite")) as c, c:
        c.execute("DELETE FROM rsid_identity WHERE alt37='A'")
        c.execute("UPDATE rsid_identity SET palindromic=1")
    with closing(sqlite3.connect(root / "gnomad.sqlite")) as c, c:
        # Even if an inappropriate REF=ALT frequency row is present, it
        # cannot delete the REF from the identity alleles to force a reading.
        c.execute("UPDATE gnomad_frequencies SET af=0,af_popmax=0 WHERE alt='A'")
    rows, counts = run(root, build, ref="A")
    assert rows == []
    assert sum(counts.values()) == 1


@pytest.mark.parametrize(
    "mode", ["absent-mapping", "different-ref", "different-alt", "several-placements"]
)
@pytest.mark.parametrize("batch", [False, True])
def test_grch37_requires_one_same_allele_grch38_mapping(tmp_path, mode, batch):
    root = caches(tmp_path)
    with closing(sqlite3.connect(root / "rsid_identity.sqlite")) as c, c:
        if mode == "absent-mapping":
            c.execute("UPDATE rsid_identity SET pos38=0")
        elif mode == "different-ref":
            c.execute("UPDATE rsid_identity SET ref38='C'")
        elif mode == "different-alt":
            c.execute("UPDATE rsid_identity SET alt38='C' WHERE alt37='A'")
        else:
            c.execute(
                "INSERT INTO rsid_identity SELECT rsid,chrom,pos37,ref37,alt37,"
                "pos38+500,ref38,alt38,palindromic FROM rsid_identity"
            )
    rows, counts = run(root, "GRCh37", batch=batch)
    assert rows == []
    assert sum(counts.values()) == 1


def genotype_sources(root):
    with closing(sqlite3.connect(root / "pharmgkb.sqlite")) as c, c:
        c.executescript(PHARMGKB_SCHEMA)
        c.execute(
            "INSERT INTO pharmgkb_annotations "
            "(rsid,genotype,gene,drugs,phenotype,phenotype_category,annotation_text,"
            "level_of_evidence,score,pgkb_annotation_id,function_class,is_nonfinding) "
            "VALUES (?,'AA','SYNGENE','Synthetic drug','Synthetic response','Efficacy',"
            "'Synthetic evidence','1A',10,'880280301','decreased',0)",
            (RS,),
        )
        stamp(c, "pharmgkb", 1, f"iv:{PHARMGKB_INTERPRETER_VERSION}")
    with closing(sqlite3.connect(root / "snpedia.sqlite")) as c, c:
        c.executescript(_STRUCTURED_SCHEMA)
        c.execute(
            "INSERT INTO snpedia_genotypes "
            "(rsid,allele1,allele2,magnitude,repute,summary,gene,orientation) "
            "VALUES (?,'T','T',6,'Bad','Synthetic text','SYNGENE',NULL)",
            (RS,),
        )
        stamp(c, "snpedia", 1, f"pv:{_PARSER_VERSION}")


def read_genotype_sources(root, build, switched_off, batch):
    sources = get_annotators(root, switched_off={"clinvar", *switched_off})
    try:
        call = Variant(RS, "1", POS[build], "T", "T", build=build, ref=None)
        out = {}
        for source in sources:
            if source.name not in {"pharmgkb", "snpedia"}:
                continue
            rows = list(source.batch_annotate([call])) if batch else source.annotate(call)
            out[source.name] = [(a.rsid, a.genotype_match, a.description) for a in rows]
        return out
    finally:
        for source in sources:
            source.close()


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("batch", [False, True])
def test_frequency_pruning_is_gwas_only(tmp_path, build, batch):
    root = caches(tmp_path)
    genotype_sources(root)
    without = read_genotype_sources(root, build, {"gnomad"}, batch)
    with_frequency = read_genotype_sources(root, build, set(), batch)
    assert without == with_frequency == {"pharmgkb": [], "snpedia": []}
    # A shared pruning provider would change these: AA would become a
    # definite complement for ClinPGx; unknown-orientation TT would become
    # definite direct for SNPedia. Their original rules must remain.
    with closing(sqlite3.connect(root / "pharmgkb.sqlite")) as c, c:
        c.execute("UPDATE pharmgkb_annotations SET genotype='TT'")
    with closing(sqlite3.connect(root / "snpedia.sqlite")) as c, c:
        c.execute("UPDATE snpedia_genotypes SET orientation='plus'")
    positive = read_genotype_sources(root, build, set(), batch)
    assert positive["pharmgkb"] and positive["snpedia"], "Both fixture sources really match"


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("auto", [False, True])
def test_cli_wires_frequency_evidence_for_auto_and_explicit_build(tmp_path, build, auto):
    root = caches(tmp_path / "data")
    source = tmp_path / "synthetic.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=1,length={LENGTH[build]}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n"
        f"1\t{POS[build]}\t{RS}\tG\tT\t100\tPASS\t.\tGT\t0/1\n"
    )
    output = tmp_path / "report.json"
    invocation = CliRunner().invoke(
        main,
        [
            "analyze",
            str(source),
            "--data-dir",
            str(root),
            "--no-update",
            "--build",
            "auto" if auto else build,
            "--gwas-all",
            "--gwas-min-magnitude",
            "0",
            "--min-magnitude",
            "0",
            "--output",
            str(output),
        ],
    )
    assert invocation.exit_code == 0, invocation.output
    report = json.loads(output.read_text())
    rows = [a for a in report["annotations"] if a["source"] == "gwas"]
    assert [(a["rsid"], a["alt"]) for a in rows] == [(RS, "T")]
