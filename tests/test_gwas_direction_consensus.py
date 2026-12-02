"""Source-row consensus for conflicting odds-raising GWAS alleles.

Synthetic sources only. No web requests or imports from conftest.
"""

import csv
import importlib
import json
import sqlite3
from contextlib import closing

import pytest
from click.testing import CliRunner

from allelix.annotators import gwas as gwas_module
from allelix.annotators.gwas import GWASCatalogAnnotator
from allelix.cli import main
from allelix.databases import gwas_loader
from allelix.databases.gwas_loader import (
    gwas_source_hash,
    load_gwas_tsv,
    schema_is_current,
    source_skip_counts,
)
from allelix.databases.rsid_identity_loader import write_identity_db
from allelix.models import Variant

RS = "rs880280101"
OTHER = "rs880280102"
URI = "http://www.ebi.ac.uk/efo/EFO_9999101"
FIELDS = [
    "SNPS",
    "STRONGEST SNP-RISK ALLELE",
    "DISEASE/TRAIT",
    "MAPPED_TRAIT",
    "MAPPED_TRAIT_URI",
    "P-VALUE",
    "OR or BETA",
    "95% CI (TEXT)",
    "MAPPED_GENE",
    "STUDY ACCESSION",
    "PUBMEDID",
    "RISK ALLELE FREQUENCY",
]


def row(allele, label, *, rsid=RS, uri=URI, effect="3.1", ci="[2.75-3.49]", p="1e-120"):
    return dict(
        zip(
            FIELDS,
            [
                rsid,
                f"{rsid}-{allele}",
                label,
                "Synthetic disease",
                uri,
                p,
                effect,
                ci,
                "SYNGENE",
                f"GCST-{label}",
                "1",
                "0.85" if allele == "T" else "0.15",
            ],
            strict=True,
        )
    )


def build(root, rows):
    root.mkdir(parents=True, exist_ok=True)
    path = root / "source.tsv"
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    db = root / "gwas.sqlite"
    load_gwas_tsv(path, db, source_url="test://synthetic", remote_signal="synthetic-release")
    with closing(sqlite3.connect(db)) as c:
        kept = c.execute(
            "SELECT rsid,risk_allele,trait FROM gwas_associations ORDER BY rsid,trait"
        ).fetchall()
        skipped = source_skip_counts(c)
    return kept, skipped


def sentinel():
    # Keeps the cache nonempty when every row in a tied group is removed.
    return row("A", "independent", rsid=OTHER, uri=URI + "9")


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("counts", [(6, 1), (2, 1), (1, 2), (1, 1), (3, 3)])
def test_majority_or_tie_is_counted_before_selection(tmp_path, reverse, counts):
    c_count, t_count = counts
    rows = [row("C", f"C-{i}") for i in range(c_count)]
    rows += [row("T", f"T-{i}", p="1e-320") for i in range(t_count)]
    if reverse:
        rows.reverse()
    kept, skipped = build(tmp_path, [*rows, sentinel()])
    wanted = "C" if c_count > t_count else "T" if t_count > c_count else None
    expected = {(RS, wanted, f"{wanted}-{i}") for i in range(max(counts))} if wanted else set()
    assert {r for r in kept if r[0] == RS} == expected
    dropped = min(counts) if wanted else sum(counts)
    assert skipped is not None and skipped.get("direction_conflict") == dropped


def test_source_votes_are_not_post_dedup_cache_row_votes(tmp_path):
    # Six agreeing source rows collapse to one existing (rsID, trait) key;
    # the two minority rows have different labels. The six still win.
    rows = [row("C", "same-source-trait", p=f"{i + 1}e-110") for i in range(6)]
    rows += [row("T", "minority-a"), row("T", "minority-b"), sentinel()]
    kept, skipped = build(tmp_path, rows)
    assert [r for r in kept if r[0] == RS] == [(RS, "C", "same-source-trait")]
    assert skipped.get("direction_conflict") == 2


def test_minority_removed_before_lowest_p_can_hide_majority(tmp_path):
    rows = [row("C", "shared", p="1e-20"), row("C", "other")]
    rows += [row("T", "shared", p="1e-320"), sentinel()]
    kept, _ = build(tmp_path, rows)
    assert set(r for r in kept if r[0] == RS) == {
        (RS, "C", "shared"),
        (RS, "C", "other"),
    }


@pytest.mark.parametrize(
    "effect,ci,allele",
    [
        ("0.3", "[0.2-0.4]", "T"),
        ("1", "[0.9-1.1]", "T"),
        ("3.1", "[2.75-3.49] unit increase", "T"),
        ("3.1", "", "T"),
        ("3.1", "[2.75-3.49]", "?"),
    ],
)
def test_only_identified_odds_raising_rows_vote(tmp_path, effect, ci, allele):
    # One OR-raising C row is not outvoted by protective, neutral, beta,
    # uncertain-measure or riskless rows. These rows themselves remain.
    rows = [row("C", "raising")]
    rows += [row(allele, f"control-{i}", effect=effect, ci=ci) for i in range(3)]
    kept, _ = build(tmp_path, rows)
    assert len(kept) == 4
    assert (RS, "C", "raising") in kept


def test_groups_do_not_leak_between_rsids_or_mapped_traits(tmp_path):
    rows = [row("C", "a"), row("C", "b"), row("T", "minority")]
    rows += [row("T", "another-trait", uri=URI + "2"), row("T", "another-rsid", rsid=OTHER)]
    kept, _ = build(tmp_path, rows)
    assert set(kept) == {
        (RS, "C", "a"),
        (RS, "C", "b"),
        (RS, "T", "another-trait"),
        (OTHER, "T", "another-rsid"),
    }


@pytest.mark.parametrize(
    "counts,winner",
    [((4, 2, 1), "C"), ((1, 2, 4), "TA"), ((3, 3, 1), "TA"), ((2, 2, 2), "TA"), ((2, 1, 1), "")],
)
@pytest.mark.parametrize("reverse", [False, True])
def test_more_than_two_alleles_keeps_only_unique_top_side(tmp_path, counts, winner, reverse):
    # T and A are one candidate, an allele and its complement (cv:6): C votes against both.
    rows = [row(a, f"{a}-{i}") for a, n in zip("CTA", counts, strict=True) for i in range(n)]
    kept, skipped = build(tmp_path, [*(reversed(rows) if reverse else rows), sentinel()])
    expected = {(RS, a, f"{a}-{i}") for a, n in zip("CTA", counts, strict=True) for i in range(n)}
    expected = {r for r in expected if r[1] in winner} if winner else set()
    assert {r for r in kept if r[0] == RS} == expected
    assert skipped.get("direction_conflict") == sum(counts) - len(expected)


def test_no_uri_falls_back_to_exact_trait_text(tmp_path):
    rows = [
        row("C", "Exact trait", uri=""),
        row("C", "Exact trait", uri=""),
        row("T", "Exact trait", uri=""),
        row("T", "exact trait", uri=""),
    ]
    kept, skipped = build(tmp_path, rows)
    assert set(kept) == {(RS, "C", "Exact trait"), (RS, "T", "exact trait")}
    assert skipped.get("direction_conflict") == 1


def test_multi_term_uri_is_one_exact_string_not_individual_terms(tmp_path):
    combined = URI + "," + URI + "2"
    rows = [
        row("C", "major-a", uri=combined),
        row("C", "major-b", uri=combined),
        row("T", "minor", uri=combined),
        row("T", "single", uri=URI),
        row("T", "reordered", uri=URI + "2," + URI),
    ]
    kept, skipped = build(tmp_path, rows)
    assert set(kept) == {
        (RS, "C", "major-a"),
        (RS, "C", "major-b"),
        (RS, "T", "single"),
        (RS, "T", "reordered"),
    }
    assert skipped.get("direction_conflict") == 1


def test_votes_are_source_rows_even_with_same_study(tmp_path):
    rows = [row("C", f"major-{i}") for i in range(3)] + [row("T", "minor")]
    for r in rows[:3]:
        r["STUDY ACCESSION"] = "GCST-SAME"
    kept, skipped = build(tmp_path, rows)
    assert {r[1] for r in kept} == {"C"}
    assert skipped.get("direction_conflict") == 1


def test_existing_skipped_rows_never_vote(tmp_path):
    rows = [row("C", "a"), row("C", "b"), row("T", "minor")]
    invalid = [row("T", f"wrong-owner-{i}") for i in range(4)]
    for r in invalid:
        r["STRONGEST SNP-RISK ALLELE"] = f"{OTHER}-T"
    kept, skipped = build(tmp_path, rows + invalid)
    assert set(kept) == {(RS, "C", "a"), (RS, "C", "b")}
    assert skipped.get("other_snp") == 4
    assert skipped.get("direction_conflict") == 1


@pytest.mark.parametrize("build_name,pos", [("GRCh37", 101001), ("GRCh38", 201001)])
@pytest.mark.parametrize("genotype,expected", [("TT", set()), ("CT", {"C"}), ("CC", {"C"})])
def test_carriers_only_get_the_retained_direction(tmp_path, build_name, pos, genotype, expected):
    build(tmp_path, [row("C", "a"), row("C", "b"), row("T", "minority"), sentinel()])
    # No strand provider: these source alleles are already forward in this
    # independent direction test; strand reading is tested apart.
    with GWASCatalogAnnotator(tmp_path, filter_traits=False) as annotator:
        call = Variant(RS, "1", pos, *genotype, build=build_name, ref="C")
        one = annotator.annotate(call)
        many = list(annotator.batch_annotate([call]))
    for annotations in (one, many):
        assert {a.alt for a in annotations} == expected


def test_saved_drop_count_is_disclosed_without_reingesting(tmp_path):
    build(tmp_path, [row("C", "a"), row("C", "b"), row("T", "minority"), sentinel()])
    result = CliRunner().invoke(main, ["db", "status", "--data-dir", str(tmp_path)])
    assert result.exit_code == 0, result.output
    text = " ".join(result.output.lower().split())
    expected = (
        "direction_conflict: 1 rows (odds-raising rows naming a different allele "
        "from most rows for the same variant and trait)"
    )
    assert expected in text, text


def expected_note(count):
    start = (
        "1 GWAS Catalog row was left out"
        if count == 1
        else f"{count} GWAS Catalog rows were left out"
    )
    pronoun = "it" if count == 1 else "them"
    return (
        f"{start}: other rows for the same variant and trait named a different allele "
        f"as the one raising the odds, and more of {pronoun} did. When the two sides "
        "had the same number of rows, both were left out."
    )


@pytest.mark.parametrize("count", [1, 2])
@pytest.mark.parametrize("surface", ["terminal", "html"])
def test_report_note_pins_approved_words_and_source_row_count(tmp_path, count, surface):
    root = tmp_path / "data"
    build(
        root,
        [
            *[row("C", f"c-{i}") for i in range(3)],
            *[row("T", f"t-{i}") for i in range(count)],
            sentinel(),
        ],
    )
    write_identity_db(
        [(RS, "1", 101001, "C", "T", 201001, "C", "T", 0)],
        root / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://identity",
        downloaded_at="2026-11-20T00:00:00Z",
    )
    source = tmp_path / "input.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n"
        f"1\t201001\t{RS}\tC\tT\t100\tPASS\t.\tGT\t0/1\n"
    )
    args = [
        "analyze",
        str(source),
        "--data-dir",
        str(root),
        "--no-update",
        "--build",
        "GRCh38",
        "--gwas-all",
        "--gwas-min-magnitude",
        "0",
        "--min-magnitude",
        "0",
    ]
    path = tmp_path / "report.html"
    if surface == "html":
        args += ["--output", str(path)]
    result = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(main, args)
    assert result.exit_code == 0, result.output
    text = path.read_text() if surface == "html" else result.output
    assert expected_note(count) in " ".join(text.split())


def old_cv4_cache(tmp_path):
    build(tmp_path, [row("C", "a"), row("C", "b"), row("T", "minority"), sentinel()])
    retained = tmp_path / "gwas_catalog_associations.tsv"
    retained.write_bytes((tmp_path / "source.tsv").read_bytes())
    db = tmp_path / "gwas.sqlite"
    # Construct the old cache's observable state independently of the
    # candidate loader: cv:4 kept this minority row and had no new count.
    with closing(sqlite3.connect(db)) as c, c:
        c.execute("DELETE FROM gwas_associations WHERE trait='minority'")
        c.execute(
            "INSERT INTO gwas_associations "
            "(rsid,risk_allele,trait,p_value,or_beta,ci_text,trait_category) "
            "VALUES (?,'T','minority',1e-120,3.1,'[2.75-3.49]','disease')",
            (RS,),
        )
        c.execute("DELETE FROM gwas_source_skips WHERE reason='direction_conflict'")
        c.execute(
            "UPDATE database_versions SET local_version_tag='cv:4',record_count=4,content_hash=?",
            (gwas_source_hash(retained),),
        )
    return db


def test_cv4_cache_reingests_its_retained_source_with_the_new_count(tmp_path, monkeypatch):
    db = old_cv4_cache(tmp_path)
    assert gwas_loader._CATEGORIZER_VERSION == 7
    assert not schema_is_current(db)
    monkeypatch.setattr(gwas_module, "GWAS_MIN_ROWS", 0)
    with GWASCatalogAnnotator(tmp_path) as annotator:
        assert not annotator.is_ready()
        assert annotator.prepare_cache(), "The retained source rebuilds locally, without a fetch"
        assert annotator.is_ready()
        assert annotator.source_skip_counts().get("direction_conflict") == 1
    with closing(sqlite3.connect(db)) as c:
        assert c.execute(
            "SELECT local_version_tag FROM database_versions WHERE name='gwas'"
        ).fetchone() == ("cv:7",)
        assert not c.execute("SELECT 1 FROM gwas_associations WHERE trait='minority'").fetchall()


@pytest.mark.parametrize("stale", [False, True])
def test_update_reads_and_discloses_the_same_retained_release(tmp_path, monkeypatch, stale):
    db = old_cv4_cache(tmp_path) if stale else None
    if db is None:
        build(tmp_path, [row("C", "a"), row("C", "b"), row("T", "minority"), sentinel()])
        db = tmp_path / "gwas.sqlite"
    module = importlib.import_module("allelix.cli.db")
    monkeypatch.setattr(module.console, "_width", 500)
    monkeypatch.setattr(module, "get_annotators", lambda data, **kw: [GWASCatalogAnnotator(data)])
    monkeypatch.setattr(gwas_module, "GWAS_MIN_ROWS", 0)
    monkeypatch.setattr(
        GWASCatalogAnnotator, "fetch_remote_signal", lambda self: "synthetic-release"
    )

    def no_download(*args, **kwargs):
        pytest.fail("This retained source needs no network download")

    monkeypatch.setattr(gwas_module, "download", no_download)
    result = CliRunner().invoke(main, ["db", "update", "--data-dir", str(tmp_path)])
    assert result.exit_code == 0, (result.output, result.exception)
    with closing(sqlite3.connect(db)) as conn:
        assert conn.execute(
            "SELECT local_version_tag FROM database_versions WHERE name='gwas'"
        ).fetchone() == ("cv:7",)
        assert not conn.execute(
            "SELECT 1 FROM gwas_associations WHERE trait='minority'"
        ).fetchall()
        assert source_skip_counts(conn).get("direction_conflict") == 1
    assert "direction_conflict" in result.output and "1" in result.output


def test_no_update_leaves_old_cv4_cache_untouched_and_does_not_use_its_rows(tmp_path):
    root = tmp_path / "data"
    db = old_cv4_cache(root)
    before = db.read_bytes()
    write_identity_db(
        [(RS, "1", 101001, "C", "T", 201001, "C", "T", 0)],
        root / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://identity",
        downloaded_at="2026-11-20T00:00:00Z",
    )
    path = tmp_path / "input.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        f"1\t201001\t{RS}\tC\tT\t99\tPASS\t.\tGT\t0/1\n"
    )
    output = tmp_path / "report.json"
    result = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(
        main,
        [
            "analyze",
            str(path),
            "--data-dir",
            str(root),
            "--no-update",
            "--build",
            "GRCh38",
            "--gwas-all",
            "--min-magnitude",
            "0",
            "--gwas-min-magnitude",
            "0",
            "--output",
            str(output),
        ],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    report = json.loads(output.read_text())
    assert not [a for a in report["annotations"] if a["source"] == "gwas"]
    assert "out of date" in result.output and "cv:7" in result.output
    assert db.read_bytes() == before, "--no-update must not reingest or stamp the source"
