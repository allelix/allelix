"""Runtime source-row consensus for conflicting odds-raising GWAS alleles (ADR-0074, cv:8).

Synthetic sources only. No web requests or imports from conftest.
"""

from __future__ import annotations

import csv
import importlib
import json
import sqlite3
from contextlib import closing
from typing import TYPE_CHECKING

import pytest
from click.testing import CliRunner

from allelix.annotators import gwas as gwas_module
from allelix.annotators.gwas import GWASCatalogAnnotator
from allelix.cli import main
from allelix.databases import gwas_loader
from allelix.databases.gwas_loader import (
    gwas_source_hash,
    load_gwas_tsv,
    source_skip_counts,
)
from allelix.databases.rsid_identity_loader import write_identity_db
from allelix.models import Variant

if TYPE_CHECKING:
    from pathlib import Path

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


def row(
    allele: str,
    label: str,
    *,
    rsid: str = RS,
    uri: str = URI,
    effect: str = "3.1",
    ci: str = "[2.75-3.49]",
    p: str = "1e-120",
) -> dict[str, str]:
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


def build(root: Path, rows: list[dict[str, str]]) -> tuple[list[tuple], dict[str, int]]:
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
            "SELECT rsid, risk_allele, trait, odds_raising_count "
            "FROM gwas_associations ORDER BY rsid, trait, risk_allele"
        ).fetchall()
        skipped = source_skip_counts(c) or {}
    return kept, skipped


def sentinel() -> dict[str, str]:
    return row("A", "independent", rsid=OTHER, uri=URI + "9")


def _annotate_het(
    root: Path,
    genotype: str = "CT",
    *,
    rsid: str = RS,
    pos: int = 201001,
    build_name: str = "GRCh38",
) -> tuple[list, dict[str, int]]:
    with GWASCatalogAnnotator(root, filter_traits=False) as annotator:
        call = Variant(rsid, "1", pos, *genotype, build=build_name, ref=genotype[0])
        anns = list(annotator.batch_annotate([call]))
        return anns, annotator.run_counts()


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("counts", [(6, 1), (2, 1), (1, 2), (1, 1), (3, 3)])
def test_majority_or_tie_persists_votes_and_resolves_at_runtime(
    tmp_path: Path, reverse: bool, counts: tuple[int, int]
) -> None:
    """cv:8 persists per-allele odds_raising_count and resolves majority/ties at runtime."""
    c_count, t_count = counts
    rows = [row("C", f"C-{i}") for i in range(c_count)]
    rows += [row("T", f"T-{i}", p="1e-320") for i in range(t_count)]
    if reverse:
        rows.reverse()
    kept, skipped = build(tmp_path, [*rows, sentinel()])
    assert "direction_conflict" not in skipped
    # All distinct (rsid, risk_allele, trait) rows survive build time with exact vote counts.
    rs_kept = {r for r in kept if r[0] == RS}
    assert len(rs_kept) == c_count + t_count
    assert {r[3] for r in rs_kept if r[1] == "C"} == {c_count}
    assert {r[3] for r in rs_kept if r[1] == "T"} == {t_count}

    anns, abstained = _annotate_het(tmp_path, "CT")
    wanted = "C" if c_count > t_count else "T" if t_count > c_count else None
    expected_traits = {f"{wanted}-{i}" for i in range(max(counts))} if wanted else set()
    assert {a.trait for a in anns} == expected_traits
    expected_dropped = min(counts) if wanted else sum(counts)
    assert abstained["forward_conflict"] == expected_dropped


def test_source_votes_are_not_post_dedup_cache_row_votes(tmp_path: Path) -> None:
    """Six agreeing source rows on one trait beat two minority rows on distinct traits."""
    rows = [row("C", "same-source-trait", p=f"{i + 1}e-110") for i in range(6)]
    rows += [row("T", "minority-a"), row("T", "minority-b"), sentinel()]
    kept, _ = build(tmp_path, rows)
    c_rows = [r for r in kept if r[0] == RS and r[1] == "C"]
    assert c_rows == [(RS, "C", "same-source-trait", 6)]

    anns, abstained = _annotate_het(tmp_path, "CT")
    assert [(a.alt, a.trait) for a in anns] == [("C", "same-source-trait")]
    assert abstained["forward_conflict"] == 2


def test_minority_does_not_hide_majority_with_lower_p_value(tmp_path: Path) -> None:
    """Minority T with extreme p-value loses to majority C at runtime."""
    rows = [row("C", "shared", p="1e-20"), row("C", "other")]
    rows += [row("T", "shared", p="1e-320"), sentinel()]
    build(tmp_path, rows)
    anns, abstained = _annotate_het(tmp_path, "CT")
    assert {(a.alt, a.trait) for a in anns} == {("C", "shared"), ("C", "other")}
    assert abstained["forward_conflict"] == 1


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
def test_only_identified_odds_raising_rows_vote(
    tmp_path: Path, effect: str, ci: str, allele: str
) -> None:
    """One OR-raising C row is not outvoted by protective, neutral, beta, or riskless rows."""
    rows = [row("C", "raising")]
    rows += [row(allele, f"control-{i}", effect=effect, ci=ci) for i in range(3)]
    build(tmp_path, rows)
    anns, abstained = _annotate_het(tmp_path, "CT")
    assert len(anns) == 4
    assert ("C", "raising") in {(a.alt, a.trait) for a in anns}
    assert abstained["forward_conflict"] == 0


def test_groups_do_not_leak_between_rsids_or_mapped_traits(tmp_path: Path) -> None:
    rows = [row("C", "a"), row("C", "b"), row("T", "minority")]
    rows += [row("T", "another-trait", uri=URI + "2"), row("T", "another-rsid", rsid=OTHER)]
    build(tmp_path, rows)
    anns_rs, abstained_rs = _annotate_het(tmp_path, "CT", rsid=RS)
    anns_other, abstained_other = _annotate_het(tmp_path, "CT", rsid=OTHER)
    assert {(a.alt, a.trait) for a in anns_rs} == {
        ("C", "a"),
        ("C", "b"),
        ("T", "another-trait"),
    }
    assert abstained_rs["forward_conflict"] == 1
    assert {(a.alt, a.trait) for a in anns_other} == {("T", "another-rsid")}
    assert abstained_other["forward_conflict"] == 0


def test_no_uri_falls_back_to_exact_trait_text(tmp_path: Path) -> None:
    rows = [
        row("C", "Exact trait", uri=""),
        row("C", "Exact trait", uri=""),
        row("T", "Exact trait", uri=""),
        row("T", "exact trait", uri=""),
    ]
    build(tmp_path, rows)
    anns, abstained = _annotate_het(tmp_path, "CT")
    assert {(a.alt, a.trait) for a in anns} == {("C", "Exact trait"), ("T", "exact trait")}
    assert abstained["forward_conflict"] == 1


def test_multi_term_uri_is_one_exact_string_not_individual_terms(tmp_path: Path) -> None:
    combined = URI + "," + URI + "2"
    rows = [
        row("C", "major-a", uri=combined),
        row("C", "major-b", uri=combined),
        row("T", "minor", uri=combined),
        row("T", "single", uri=URI),
        row("T", "reordered", uri=URI + "2," + URI),
    ]
    build(tmp_path, rows)
    anns, abstained = _annotate_het(tmp_path, "CT")
    assert {(a.alt, a.trait) for a in anns} == {
        ("C", "major-a"),
        ("C", "major-b"),
        ("T", "single"),
        ("T", "reordered"),
    }
    assert abstained["forward_conflict"] == 1


def test_votes_are_source_rows_even_with_same_study(tmp_path: Path) -> None:
    rows = [row("C", f"major-{i}") for i in range(3)] + [row("T", "minor")]
    for r in rows[:3]:
        r["STUDY ACCESSION"] = "GCST-SAME"
    build(tmp_path, rows)
    anns, abstained = _annotate_het(tmp_path, "CT")
    assert {a.alt for a in anns} == {"C"}
    assert abstained["forward_conflict"] == 1


def test_existing_skipped_rows_never_vote(tmp_path: Path) -> None:
    rows = [row("C", "a"), row("C", "b"), row("T", "minor")]
    invalid = [row("T", f"wrong-owner-{i}") for i in range(4)]
    for r in invalid:
        r["STRONGEST SNP-RISK ALLELE"] = f"{OTHER}-T"
    _, skipped = build(tmp_path, rows + invalid)
    assert skipped.get("other_snp") == 4
    anns, abstained = _annotate_het(tmp_path, "CT")
    assert {(a.alt, a.trait) for a in anns} == {("C", "a"), ("C", "b")}
    assert abstained["forward_conflict"] == 1


@pytest.mark.parametrize("build_name,pos", [("GRCh37", 101001), ("GRCh38", 201001)])
@pytest.mark.parametrize("genotype,expected", [("TT", set()), ("CT", {"C"}), ("CC", {"C"})])
def test_carriers_only_get_the_retained_direction(
    tmp_path: Path, build_name: str, pos: int, genotype: str, expected: set[str]
) -> None:
    build(tmp_path, [row("C", "a"), row("C", "b"), row("T", "minority"), sentinel()])
    with GWASCatalogAnnotator(tmp_path, filter_traits=False) as annotator:
        call = Variant(RS, "1", pos, *genotype, build=build_name, ref="C")
        one = annotator.annotate(call)
        many = list(annotator.batch_annotate([call]))
    for anns in (one, many):
        assert {a.alt for a in anns} == expected


@pytest.mark.parametrize("count", [1, 2])
@pytest.mark.parametrize("surface", ["terminal", "html"])
def test_report_note_shows_runtime_forward_conflict_count(
    tmp_path: Path, count: int, surface: str
) -> None:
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
    text = " ".join((path.read_text() if surface == "html" else result.output).split())
    expected = (
        "1 GWAS Catalog row was excluded: rows for the same variant and trait name "
        "different alleles on the forward strand (when a majority allele exists, its "
        "rows are kept and only minority rows are excluded)."
        if count == 1
        else f"{count} GWAS Catalog rows were excluded: rows for the same variant and trait "
        "name different alleles on the forward strand (when a majority allele exists, "
        "its rows are kept and only minority rows are excluded)."
    )
    assert expected in text


def old_cv4_cache(tmp_path: Path) -> Path:
    build(tmp_path, [row("C", "a"), row("C", "b"), row("T", "minority"), sentinel()])
    retained = tmp_path / "gwas_catalog_associations.tsv"
    retained.write_bytes((tmp_path / "source.tsv").read_bytes())
    db = tmp_path / "gwas.sqlite"
    with closing(sqlite3.connect(db)) as c, c:
        # Simulate a true pre-cv:8 (v2.11.1) layout lacking gwas_direction_votes,
        # odds_raising_count, and or_or_beta_text so migration must classify OUTDATED.
        c.execute("DROP TABLE gwas_direction_votes")
        c.execute("ALTER TABLE gwas_associations DROP COLUMN odds_raising_count")
        c.execute("ALTER TABLE gwas_associations DROP COLUMN or_or_beta_text")
        c.execute(
            "UPDATE database_versions SET local_version_tag='cv:4', "
            "record_count=4, content_hash=?",
            (gwas_source_hash(retained),),
        )
    return db


def test_cv4_cache_reingests_its_retained_source_to_cv8(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from allelix.databases.cache_state import CacheState

    db = old_cv4_cache(tmp_path)
    assert gwas_loader._CATEGORIZER_VERSION == 8
    monkeypatch.setattr(gwas_module, "GWAS_MIN_ROWS", 0)
    with GWASCatalogAnnotator(tmp_path) as annotator:
        assert annotator.cache_status().state is CacheState.OUTDATED
        assert not annotator.is_ready()
        assert annotator.prepare_cache(), "The retained source rebuilds locally, without a fetch"
        assert annotator.is_ready()
        skips = annotator.source_skip_counts()
        assert skips is not None and "direction_conflict" not in skips
    with closing(sqlite3.connect(db)) as c:
        assert c.execute(
            "SELECT local_version_tag FROM database_versions WHERE name='gwas'"
        ).fetchone() == ("cv:8",)
        assert c.execute(
            "SELECT odds_raising_count FROM gwas_associations WHERE trait='minority'"
        ).fetchone() == (1,)


@pytest.mark.parametrize("stale", [False, True])
def test_update_reads_and_discloses_the_same_retained_release(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, stale: bool
) -> None:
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

    def no_download(*args: object, **kwargs: object) -> None:
        pytest.fail("This retained source needs no network download")

    monkeypatch.setattr(gwas_module, "download", no_download)
    result = CliRunner().invoke(main, ["db", "update", "--data-dir", str(tmp_path)])
    assert result.exit_code == 0, (result.output, result.exception)
    with closing(sqlite3.connect(db)) as conn:
        assert conn.execute(
            "SELECT local_version_tag FROM database_versions WHERE name='gwas'"
        ).fetchone() == ("cv:8",)
        assert conn.execute(
            "SELECT odds_raising_count FROM gwas_associations WHERE trait='minority'"
        ).fetchone() == (1,)


def test_no_update_leaves_old_cv4_cache_untouched_and_does_not_use_its_rows(
    tmp_path: Path,
) -> None:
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
    assert "out of date" in result.output and "cv:8" in result.output
    assert db.read_bytes() == before, "--no-update must not reingest or stamp the source"
