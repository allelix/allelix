"""Source votes group complementary spellings without inventing strand certainty."""

import contextlib
import sqlite3

import pytest
from revision_contract_helpers import (
    GWAS_COLS,
    P37,
    P38,
    R1,
    R2,
    _gwas_row,
    analyze,
    caches,
    found,
    vcf,
)

from allelix.databases.gwas_loader import load_gwas_tsv, source_skip_counts


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize(
    "ref,alt,votes,kept,conflicts,reported",
    [
        ("G", "A", ("A", "T"), ("A", "T"), 0, "A"),
        ("G", "A", ("A", "A", "T"), ("A", "A", "T"), 0, "A"),
        ("G", "A", ("A", "T", "G"), ("A", "T"), 1, "A"),
        ("G", "A", ("A", "C"), (), 2, None),
        ("G", "A", ("A", "G"), (), 2, None),
        ("A", "T", ("A", "T"), ("A", "T"), 0, None),
        ("C", "G", ("C", "G"), ("C", "G"), 0, None),
        ("G", "A", ("A", "T", "C", "G"), (), 4, None),
    ],
)
@pytest.mark.parametrize("identity_known", [False, True])
def test_votes_and_reporting_have_separate_strand_contracts(
    tmp_path,
    build,
    pos,
    ref,
    alt,
    votes,
    kept,
    conflicts,
    reported,
    identity_known,
):
    identity = [(R1, P38, ref, alt)] if identity_known else [(R2, P38 + 100, "G", "A")]
    data = caches(tmp_path / "data", identity=identity, gwas=[(R2, "A")])
    lines = []
    for i, allele in enumerate(votes):
        row = _gwas_row(R1, allele, "1.3", "[1.1-1.5]", "1e-12", f"GCST{i}").split("\t")
        row[GWAS_COLS.index("DISEASE/TRAIT")] = f"Synthetic disease wording {i}"
        lines.append("\t".join(row))
    sentinel = _gwas_row(R2, "A", "1.3", "[1.1-1.5]", "1e-12", "GCSTsentinel")
    source = tmp_path / "source.tsv"
    source.write_text("\t".join(GWAS_COLS) + "\n" + "\n".join([*lines, sentinel]) + "\n")
    (data / "gwas.sqlite").unlink()
    load_gwas_tsv(source, data / "gwas.sqlite")
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as con:
        actual = sorted(
            r[0]
            for r in con.execute(
                "SELECT risk_allele FROM gwas_associations WHERE rsid=?",
                (R1,),
            )
        )
        skips = source_skip_counts(con)
    assert actual == sorted(votes)
    assert "direction_conflict" not in skips
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [(pos, R1, ref, alt, "0/1")]),
        tmp_path / "out.json",
        build=build,
    )
    expected = {(R1, reported, "heterozygous")} if identity_known and reported else set()
    assert found(report, "gwas") == expected
    assert len({a["alt"] for a in report["annotations"] if a["source"] == "gwas"}) <= 1
    expected_fc = conflicts if identity_known else 0
    assert report["strand_abstentions"]["gwas"].get("forward_conflict", 0) == expected_fc


@pytest.mark.parametrize("allele", ["AT", "?", "N", "Z"])
def test_non_base_risk_field_does_not_vote(tmp_path, allele):
    source = tmp_path / "source.tsv"
    rows = [
        _gwas_row(R1, allele, "1.3", "[1.1-1.5]", "1e-12", "GCSTunknown"),
        _gwas_row(R1, "A", "1.3", "[1.1-1.5]", "1e-12", "GCSTknown"),
    ]
    distinct = []
    for i, text in enumerate(rows):
        fields = text.split("\t")
        fields[GWAS_COLS.index("DISEASE/TRAIT")] = f"Distinct wording {i}"
        distinct.append("\t".join(fields))
    source.write_text("\t".join(GWAS_COLS) + "\n" + "\n".join(distinct) + "\n")
    db = tmp_path / "gwas.sqlite"
    load_gwas_tsv(source, db)
    with contextlib.closing(sqlite3.connect(db)) as con:
        actual = [r[0] for r in con.execute("SELECT risk_allele FROM gwas_associations")]
        assert len(actual) == 2 and set(actual) == {None, "A"}
        assert source_skip_counts(con).get("direction_conflict", 0) == 0


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("gt", ["0/0", "0/1", "1/1"])
def test_runtime_conflict_is_independent_of_the_carried_allele(tmp_path, build, pos, gt):
    data = caches(tmp_path / "data", identity=[(R1, P38, "G", "A")], gwas=[(R1, "A")])
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as con, con:
        con.execute("DELETE FROM gwas_associations")
        for risk in ("A", "G"):
            con.execute(
                "INSERT INTO gwas_associations(rsid,risk_allele,trait,p_value,or_beta,ci_text,"
                "mapped_trait_uri,gene,study_accession,trait_category) "
                "VALUES (?,?,'Synthetic disease',1e-30,1.3,'[1.1-1.5]',"
                "'http://example.org/same','VERIFYGENE',?,'disease')",
                (R1, risk, "GCST" + risk),
            )
        before = source_skip_counts(con)
    source = vcf(tmp_path / "in.vcf", [(pos, R1, "G", "A", gt)])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    assert not found(report, "gwas")
    assert report["strand_abstentions"]["gwas"].get("forward_conflict", 0) == 2
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as con:
        assert source_skip_counts(con) == before


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
def test_current_cache_tag_requires_the_new_vote(tmp_path, build, pos):
    from allelix.annotators.gwas import GWASCatalogAnnotator
    from allelix.databases.gwas_loader import _CATEGORIZER_VERSION

    data = caches(tmp_path / "data", gwas=[(R1, "A")])
    assert _CATEGORIZER_VERSION == 8
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as con, con:
        con.execute("UPDATE database_versions SET local_version_tag='cv:5' WHERE name='gwas'")
    with GWASCatalogAnnotator(data) as ann:
        assert not ann.cache_status().ready
