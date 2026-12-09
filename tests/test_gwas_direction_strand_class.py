"""Runtime GWAS direction consensus sums plus-strand and complement-strand votes (ADR-0074).

At build time (`cv:8`), ``gwas_loader`` persists per-``(rsid, group_kind,
group_value, risk_allele)`` odds-raising (``OR > 1``) source counts in
``gwas_direction_votes``. At annotation, after strand reading and rare
third-allele pruning, a resolved biallelic site combines plus-strand and
complement-strand votes onto each forward allele: minority rows and tied
groups abstain regardless of genotype and are counted under
``strand_abstentions.gwas.forward_conflict``. A/T and C/G sites, unknown
rsIDs, and sites where both readings fit still abstain on strand.

Synthetic sources only.
"""

from __future__ import annotations

import csv
import json
import sqlite3
from contextlib import closing
from typing import TYPE_CHECKING

import pytest
from click.testing import CliRunner

from allelix.cli import main
from allelix.databases.gwas_loader import load_gwas_tsv, source_skip_counts
from allelix.databases.rsid_identity_loader import write_identity_db

if TYPE_CHECKING:
    from pathlib import Path

RS = "rs880280301"
OTHER = "rs880280399"
URI = "http://www.ebi.ac.uk/efo/EFO_9999301"
POS37, POS38 = 101301, 201301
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


def row(allele, label, *, rsid=RS, uri=URI, effect="1.30", ci="[1.10-1.50]", p="1e-10"):
    values = [rsid, f"{rsid}-{allele}", label, "Synthetic disease", uri, p, effect, ci]
    values += ["SYNGENE", f"GCST-{label}", "1", ""]
    return dict(zip(FIELDS, values, strict=True))


def sentinel():
    # Keeps the cache nonempty when a whole group is left out.
    return row("C", "independent", rsid=OTHER, uri=URI + "9")


def build(root: Path, rows) -> tuple[set, dict]:
    root.mkdir(parents=True, exist_ok=True)
    path = root / "source.tsv"
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    db = root / "gwas.sqlite"
    load_gwas_tsv(path, db, source_url="test://synthetic", remote_signal="synthetic-release")
    with closing(sqlite3.connect(db)) as c:
        kept = set(c.execute("SELECT rsid, risk_allele, trait FROM gwas_associations"))
        skipped = source_skip_counts(c)
    return {k for k in kept if k[0] == RS}, skipped


# ---- runtime strand-aware voting (cv:8, ADR-0074) ----


@pytest.mark.parametrize(
    "alleles,expected_alleles,conflicts",
    [
        ("AT", {"A"}, 0),  # A and complement T both resolve to A on G/A site
        ("AAT", {"A"}, 0),
        ("ATC", {"A"}, 1),  # {A,T} 2 vs C(->G) 1 -> A wins, C abstains
        ("GCA", {"G"}, 1),  # {G,C} 2 vs A 1 -> G wins, A abstains
        ("AC", set(), 2),  # A vs C(->G): 1-vs-1 tie -> both abstain
        ("AG", set(), 2),  # A vs G: 1-vs-1 tie -> both abstain
        ("TTCG", set(), 4),  # 2 vs 2 tie -> all 4 abstain
    ],
)
@pytest.mark.parametrize("reverse", [False, True])
def test_complementary_letters_vote_as_one_candidate(
    tmp_path: Path, alleles: str, expected_alleles: set[str], conflicts: int, reverse: bool
) -> None:
    root = tmp_path / "data"
    rows = [row(a, f"{a}-{i}") for i, a in enumerate(alleles)]
    got, skipped = build(root, [*(reversed(rows) if reverse else rows), sentinel()])
    assert got == {(RS, a, f"{a}-{i}") for i, a in enumerate(alleles)}
    assert "direction_conflict" not in skipped
    identity(root, [("G", "A")])
    report = analyze_chip(tmp_path, root, "AG")
    assert {a for r, a in gwas(report) if r == RS} == expected_alleles
    assert report["strand_abstentions"]["gwas"]["forward_conflict"] == conflicts


@pytest.mark.parametrize("field", [f"{RS}-AT", f"{RS}-?", f"{RS}-N", f"{RS}-X"])
def test_a_risk_field_that_is_not_one_base_never_votes(tmp_path: Path, field: str) -> None:
    root = tmp_path / "data"
    rows = [row("A", "a"), row("G", "g-0"), row("G", "g-1")]
    rows[0]["STRONGEST SNP-RISK ALLELE"] = field
    got, skipped = build(root, [*rows, sentinel()])
    assert got == {(RS, None, "a"), (RS, "G", "g-0"), (RS, "G", "g-1")}
    assert "direction_conflict" not in skipped
    identity(root, [("G", "A")])
    report = analyze_chip(tmp_path, root, "AG")
    assert report["strand_abstentions"]["gwas"]["forward_conflict"] == 0


@pytest.mark.parametrize("effect,ci", [("0.50", "[0.40-0.60]"), ("0.2", "[0.1-0.3] unit")])
def test_rows_that_do_not_raise_the_odds_never_vote(tmp_path: Path, effect: str, ci: str) -> None:
    root = tmp_path / "data"
    rows = [row("A", "raising"), row("G", "control-0", effect=effect, ci=ci)]
    got, skipped = build(root, [*rows, sentinel()])
    assert got == {(RS, "A", "raising"), (RS, "G", "control-0")}
    assert "direction_conflict" not in skipped
    identity(root, [("G", "A")])
    report = analyze_chip(tmp_path, root, "AG")
    assert report["strand_abstentions"]["gwas"]["forward_conflict"] == 0


# ---- the rows read at annotation ----


def identity(root: Path, sites) -> None:
    """``sites``: (ref, alt) pairs of RS on both builds; two pairs make a three-allele site."""
    rows = [(RS, "1", POS37, ref, alt, POS38, ref, alt, 0) for ref, alt in sites]
    rows.append((OTHER, "1", POS37 + 10, "C", "T", POS38 + 10, "C", "T", 0))
    write_identity_db(
        rows,
        root / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://identity",
        downloaded_at="2026-11-21T00:00:00Z",
    )


def analyze_chip(tmp_path: Path, root: Path, genotype: str, *, rsid: str = RS) -> dict:
    chip = tmp_path / f"chip-{genotype}.txt"
    chip.write_text(
        "# This data file generated by 23andMe at: Mon Jun 01 00:00:00 2020\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        f"{rsid}\t1\t{POS37}\t{genotype}\n"
        f"{OTHER}\t1\t{POS37 + 10}\tCC\n"
    )
    out = tmp_path / f"report-{genotype}.json"
    args = ["analyze", str(chip), "--data-dir", str(root), "--no-update", "--build", "GRCh37"]
    args += ["--gwas-all", "--gwas-min-magnitude", "0", "--min-magnitude", "0"]
    result = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(
        main, [*args, "--output", str(out)]
    )
    assert result.exit_code == 0, result.output
    return json.loads(out.read_text())


def gwas(report: dict) -> set[tuple[str, str]]:
    return {(a["rsid"], a["alt"]) for a in report["annotations"] if a["source"] == "gwas"}


@pytest.mark.parametrize("genotype,expected", [("AA", {"A"}), ("AG", {"A"}), ("GG", set())])
def test_one_allele_written_on_both_strands_reaches_its_carriers(tmp_path, genotype, expected):
    """rsX-A and rsX-T at a G/A site are both the A allele, written on the two strands."""
    root = tmp_path / "data"
    build(root, [row("A", "a", p="1e-10"), row("T", "t", p="1e-12"), sentinel()])
    identity(root, [("G", "A")])
    report = analyze_chip(tmp_path, root, genotype)
    assert {a for r, a in gwas(report) if r == RS} == expected
    assert report["strand_abstentions"]["gwas"]["forward_conflict"] == 0


@pytest.mark.parametrize("genotype", ["AA", "AT", "TT"])
def test_an_a_t_site_still_abstains(tmp_path, genotype):
    root = tmp_path / "data"
    build(root, [row("A", "a"), row("T", "t"), sentinel()])
    identity(root, [("A", "T")])
    report = analyze_chip(tmp_path, root, genotype)
    assert {a for r, a in gwas(report) if r == RS} == set()
    counts = report["strand_abstentions"]["gwas"]
    assert counts["palindromic"] >= 1
    assert counts["forward_conflict"] == 0


def test_an_rsid_the_identity_table_lacks_still_abstains(tmp_path):
    root = tmp_path / "data"
    build(root, [row("A", "a"), row("T", "t"), sentinel()])
    identity(root, [])  # RS is not in the table
    report = analyze_chip(tmp_path, root, "AA")
    assert {a for r, a in gwas(report) if r == RS} == set()
    assert report["strand_abstentions"]["gwas"]["not_in_identity_table"] >= 1


@pytest.mark.parametrize("genotype", ["AA", "GA", "TT"])
def test_a_three_allele_site_both_readings_fit_still_abstains(tmp_path, genotype):
    """At G/A/T, {A, T} holds two forward alleles: without a rare ALT set aside, no reading."""
    root = tmp_path / "data"
    build(root, [row("A", "a"), row("T", "t"), sentinel()])
    identity(root, [("G", "A"), ("G", "T")])
    report = analyze_chip(tmp_path, root, genotype)
    assert {a for r, a in gwas(report) if r == RS} == set()
    counts = report["strand_abstentions"]["gwas"]
    assert counts["both_fit"] >= 1
    assert counts["forward_conflict"] == 0


# ---- the guard at annotation ----


def conflicting_cache(root: Path) -> int:
    """A cache whose kept odds-raising rows for one group name A and G at a G/A site.

    The 2.8 vote never keeps these together; the rows are written in directly, as
    a cache from another build of the vote could hold them. Also a protective G
    row in the same group, which the guard must leave alone. Returns the cache's
    saved source-row ``direction_conflict``.
    """
    build(root, [row("A", "raising-a"), sentinel()])
    with closing(sqlite3.connect(root / "gwas.sqlite")) as c, c:
        for allele, trait, effect, ci in (
            ("G", "raising-g", 1.4, "[1.20-1.60]"),
            ("G", "protective-g", 0.5, "[0.40-0.60]"),
        ):
            c.execute(
                "INSERT INTO gwas_associations (rsid, risk_allele, trait, p_value, or_beta,"
                " ci_text, mapped_trait_uri, trait_category) VALUES (?,?,?,?,?,?,?,?)",
                (RS, allele, trait, 1e-12, effect, ci, URI, "disease"),
            )
        return source_skip_counts(c).get("direction_conflict", 0)


@pytest.mark.parametrize("genotype", ["AA", "GG", "AG"])
def test_a_group_reading_two_forward_alleles_is_left_out_for_every_genotype(tmp_path, genotype):
    root = tmp_path / "data"
    saved = conflicting_cache(root)
    identity(root, [("G", "A")])
    report = analyze_chip(tmp_path, root, genotype)
    found = {(a["alt"], a["trait"]) for a in report["annotations"] if a["source"] == "gwas"}
    raising = {(alt, t) for alt, t in found if t.startswith("raising")}
    assert raising == set()
    # The protective row does not raise the odds: the guard leaves it to its carriers.
    assert (("G", "protective-g") in found) == ("G" in genotype)
    assert report["strand_abstentions"]["gwas"]["forward_conflict"] == 2
    with closing(sqlite3.connect(root / "gwas.sqlite")) as c:
        assert source_skip_counts(c).get("direction_conflict", 0) == saved


def test_the_guard_note_is_shown_apart_from_the_release_count(tmp_path):
    root = tmp_path / "data"
    conflicting_cache(root)
    identity(root, [("G", "A")])
    chip = tmp_path / "chip.txt"
    chip.write_text(
        "# This data file generated by 23andMe at: Mon Jun 01 00:00:00 2020\n"
        f"# rsid\tchromosome\tposition\tgenotype\n{RS}\t1\t{POS37}\tAA\n"
    )
    args = ["analyze", str(chip), "--data-dir", str(root), "--no-update", "--build", "GRCh37"]
    args += ["--gwas-all", "--gwas-min-magnitude", "0", "--min-magnitude", "0"]
    result = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(main, args)
    assert result.exit_code == 0, result.output
    text = " ".join(result.output.split())
    assert (
        "2 GWAS Catalog rows were excluded: rows for the same variant and trait name "
        "different alleles on the forward strand (when a majority allele exists, its "
        "rows are kept and only minority rows are excluded)."
    ) in text
    assert "rows were left out: other rows" not in text  # the release count is 0 here
