# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Offline CI guard tying canonical loader SQL outputs & schemas to `_versions.py`.

Every code-driven cache loader (ClinVar, ClinPGx/CPIC, GWAS Catalog, SNPedia)
is executed on a tiny, fixed edge-case synthetic fixture and hashed via a
deterministic canonical SQL row dump (excluding timestamps, URLs, remote
signals, and autoincrement ``id`` columns — never raw SQLite file bytes).
Pre-built cache schemas (gnomAD, AlphaMissense, CADD, rsID identity,
transcripts) are likewise fingerprinted from normalized ``sqlite_master`` DDL.

If any loader's canonical output or schema changes without bumping its
corresponding constant in ``allelix/databases/_versions.py``, this test fails
and names the exact constant that must be bumped.
"""

from __future__ import annotations

import ast
import contextlib
import hashlib
import json
import os
import sqlite3
import subprocess
from pathlib import Path

import pytest

from allelix.databases import _versions, cpic_loader, gwas_loader, snpedia_parser
from allelix.databases.gwas_loader import load_gwas_tsv
from allelix.databases.manager import load_clinvar_tsv
from allelix.databases.pharmgkb_loader import load_pharmgkb_tsv
from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db
from allelix.databases.schema import (
    ALPHAMISSENSE_SCHEMA,
    CADD_SCHEMA,
    GNOMAD_SCHEMA,
    GWAS_GENOME_AF_SCHEMA,
    TRANSCRIPT_SCHEMA,
    TRANSCRIPT_WINDOWS_SCHEMA,
)
from allelix.databases.snpedia_parser import parse_raw_pages

# Volatile or surrogate columns excluded from canonical SQL row dumps so
# fingerprints are invariant across run dates, SQLite versions, and rowids.
_EXCLUDED_GLOBAL_COLS = frozenset({"downloaded_at", "source_url", "remote_signal", "id"})
_EXCLUDED_TABLE_COLS: dict[str, frozenset[str]] = {
    "database_versions": frozenset({"version", "content_hash"}),
    "snpedia_genotypes": frozenset({"scraped_at"}),
}


def canonical_db_fingerprint(
    db_path: Path, *, exclude_tables: frozenset[str] = frozenset()
) -> str:
    """Return a deterministic SHA-256 hex digest of normalized DDL, columns, and sorted rows."""
    table_payload: dict[str, dict[str, object]] = {}
    with contextlib.closing(sqlite3.connect(db_path)) as conn:
        ddl_entries = sorted(
            (
                row[0],
                row[1],
                " ".join(str(row[2] or "").split()),
            )
            for row in conn.execute(
                "SELECT type, name, sql, tbl_name FROM sqlite_master "
                "WHERE name NOT LIKE 'sqlite_%' AND sql IS NOT NULL"
            )
            if row[3] not in exclude_tables
        )
        tables = sorted(
            row[0]
            for row in conn.execute(
                "SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%'"
            )
            if row[0] not in exclude_tables
        )
        for table in tables:
            excluded = _EXCLUDED_GLOBAL_COLS | _EXCLUDED_TABLE_COLS.get(table, frozenset())
            cols = [
                row[1]
                for row in conn.execute(f'PRAGMA table_info("{table}")')
                if row[1] not in excluded
            ]
            if not cols:
                table_payload[table] = {"columns": [], "rows": []}
                continue
            col_sql = ", ".join(f'"{c}"' for c in cols)
            rows = [list(r) for r in conn.execute(f'SELECT {col_sql} FROM "{table}"')]
            rows.sort(key=lambda r: json.dumps(r, sort_keys=True, separators=(",", ":")))
            table_payload[table] = {"columns": cols, "rows": rows}
    payload = {"ddl": ddl_entries, "tables": table_payload}
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def canonical_ddl_fingerprint(*schemas: str) -> str:
    """Return a deterministic SHA-256 hex digest of normalized SQLite DDL."""
    with contextlib.closing(sqlite3.connect(":memory:")) as conn:
        for ddl in schemas:
            conn.executescript(ddl)
        entries = sorted(
            (
                row[0],
                row[1],
                " ".join(str(row[2] or "").split()),
            )
            for row in conn.execute(
                "SELECT type, name, sql FROM sqlite_master "
                "WHERE name NOT LIKE 'sqlite_%' AND sql IS NOT NULL"
            )
        )
    blob = json.dumps(entries, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def _assert_fingerprint_matches(
    *,
    name: str,
    version_const: str,
    current_version: int,
    pinned_version: int,
    actual_sha: str,
    pinned_sha: str,
) -> None:
    if actual_sha != pinned_sha and current_version == pinned_version:
        pytest.fail(
            f"Canonical {name} cache output changed (got {actual_sha}, pinned {pinned_sha}) "
            f"without bumping allelix.databases._versions.{version_const} "
            f"(still {current_version}). Bump {version_const} and update the pinned "
            f"(version, sha256) entry in tests/databases/test_cache_fingerprint_guard.py."
        )
    if current_version != pinned_version:
        pytest.fail(
            f"allelix.databases._versions.{version_const} was bumped from {pinned_version} "
            f"to {current_version}. Update the pinned tuple for {name!r} in "
            f"tests/databases/test_cache_fingerprint_guard.py to "
            f"({current_version}, {actual_sha!r})."
        )


def test_all_ten_version_constants_consolidated_in_versions_module() -> None:
    """All 10 database content/schema version constants live in `_versions.py`."""
    expected = {
        "CLINVAR_INTERPRETER_VERSION": 11,
        "PHARMGKB_INTERPRETER_VERSION": 2,
        "GWAS_CATEGORIZER_VERSION": 8,
        "SNPEDIA_PARSER_VERSION": 7,
        "GNOMAD_SCHEMA_VERSION": 2,
        "GWAS_GENOME_AF_SCHEMA_VERSION": 1,
        "ALPHAMISSENSE_SCHEMA_VERSION": 1,
        "CADD_SCHEMA_VERSION": 1,
        "RSID_IDENTITY_SCHEMA_VERSION": 1,
        "TRANSCRIPT_SCHEMA_VERSION": 1,
    }
    for attr, expected_min in expected.items():
        val = getattr(_versions, attr)
        assert isinstance(val, int) and not isinstance(val, bool)
        assert val >= expected_min
    assert gwas_loader._CATEGORIZER_VERSION == _versions.GWAS_CATEGORIZER_VERSION
    assert snpedia_parser._PARSER_VERSION == _versions.SNPEDIA_PARSER_VERSION


def test_fingerprint_guard_fails_loudly_when_output_drifts_without_version_bump() -> None:
    """Guard enforces exact (version, sha256) match and names the constant to bump."""
    with pytest.raises(pytest.fail.Exception, match="CLINVAR_INTERPRETER_VERSION"):
        _assert_fingerprint_matches(
            name="clinvar",
            version_const="CLINVAR_INTERPRETER_VERSION",
            current_version=11,
            pinned_version=11,
            actual_sha="0" * 64,
            pinned_sha="f" * 64,
        )
    with pytest.raises(pytest.fail.Exception, match="CLINVAR_INTERPRETER_VERSION"):
        _assert_fingerprint_matches(
            name="clinvar",
            version_const="CLINVAR_INTERPRETER_VERSION",
            current_version=12,
            pinned_version=11,
            actual_sha="0" * 64,
            pinned_sha="0" * 64,
        )
    with pytest.raises(pytest.fail.Exception, match="CLINVAR_INTERPRETER_VERSION"):
        _assert_fingerprint_matches(
            name="clinvar",
            version_const="CLINVAR_INTERPRETER_VERSION",
            current_version=12,
            pinned_version=11,
            actual_sha="0" * 64,
            pinned_sha="f" * 64,
        )


def test_canonical_db_fingerprint_detects_column_rename_with_identical_values(
    tmp_path: Path,
) -> None:
    """Renaming a column while keeping identical row values must change the digest."""
    db_a = tmp_path / "a.sqlite"
    db_b = tmp_path / "b.sqlite"
    with contextlib.closing(sqlite3.connect(db_a)) as conn:
        conn.execute("CREATE TABLE t (rsid TEXT NOT NULL, score REAL)")
        conn.execute("INSERT INTO t VALUES ('rs1', 1.5)")
        conn.commit()
    with contextlib.closing(sqlite3.connect(db_b)) as conn:
        conn.execute("CREATE TABLE t (rsid TEXT NOT NULL, weight REAL)")
        conn.execute("INSERT INTO t VALUES ('rs1', 1.5)")
        conn.commit()
    assert canonical_db_fingerprint(db_a) != canonical_db_fingerprint(db_b)


# Pinned (version, canonical_sha256) pairs for code-driven loaders and prebuilt schemas.
_PINNED_LOADERS: dict[str, tuple[str, int, str]] = {
    "clinvar": (
        "CLINVAR_INTERPRETER_VERSION",
        11,
        "9782ec04197b20c10416feec559749137b0a7f41eb56f4d14df225e549766ccd",
    ),
    "pharmgkb": (
        "PHARMGKB_INTERPRETER_VERSION",
        2,
        "107cc145d2ac2037ccc65cadd49898d887d34a7a9ac2c9a949e8e0f6048b72ec",
    ),
    "gwas": (
        "GWAS_CATEGORIZER_VERSION",
        8,
        "ed30239484c30d7d6c04a360e514f5269a41ae4ec29dd4048259106dde19300c",
    ),
    "snpedia": (
        "SNPEDIA_PARSER_VERSION",
        7,
        "418c87c15ef56ff720df3cfc7d97dc7b6808cdb45fd697bb82ddb1a5facbe29e",
    ),
    "rsid_identity": (
        "RSID_IDENTITY_SCHEMA_VERSION",
        1,
        "b82d53610b51648ce7092b1b60f1fd09817d1c593dedfc80ccfa737e99e6eb9f",
    ),
}

_PINNED_SCHEMAS: dict[str, tuple[str, int, str]] = {
    "gnomad": (
        "GNOMAD_SCHEMA_VERSION",
        2,
        "1bfb80cb4b9fad9fa654e78745aac8c3e09c900d17d770258642c557a32b28fb",
    ),
    "gwas_genome_af": (
        "GWAS_GENOME_AF_SCHEMA_VERSION",
        1,
        "e073f61ecdff5c82b8512777e4f4fb1ba6d157e54b7da37b3368622569941c9b",
    ),
    "alphamissense": (
        "ALPHAMISSENSE_SCHEMA_VERSION",
        1,
        "3c34164f387c3820be7ca01bd2e1701ccfac517a81306ec336e01cf48ddab414",
    ),
    "cadd": (
        "CADD_SCHEMA_VERSION",
        1,
        "df9e99b298ba4c63cd5ccb0a42cfd61ac6b65e07442492f9ccdca18fa3672728",
    ),
    "transcripts": (
        "TRANSCRIPT_SCHEMA_VERSION",
        1,
        "0b08afe1515b8d6b47c0eb921fddebbc8c1aac3ea2003b0c1fc7ab0940f8ca93",
    ),
}


def _build_clinvar_fixture(tmp_path: Path) -> Path:
    vs_header = (
        "#AlleleID\tType\tName\tGeneID\tGeneSymbol\tHGNC_ID\tClinicalSignificance"
        "\tClinSigSimple\tLastEvaluated\tRS# (dbSNP)\tnsv/esv (dbVar)"
        "\tRCVaccession\tPhenotypeIDS\tPhenotypeList\tOrigin\tOriginSimple"
        "\tAssembly\tChromosomeAccession\tChromosome\tStart\tStop\tReferenceAllele"
        "\tAlternateAllele\tCytogenetic\tReviewStatus\tNumberSubmitters"
        "\tGuidelines\tTestedInGTR\tOtherIDs\tSubmitterCategories\tVariationID"
        "\tPositionVCF\tReferenceAlleleVCF\tAlternateAlleleVCF"
        "\tSomaticClinicalImpact\tSomaticClinicalImpactLastEvaluated"
        "\tReviewStatusClinicalImpact\tOncogenicity\tOncogenicityLastEvaluated"
        "\tReviewStatusOncogenicity\tSCVsForAggregateGermlineClassification"
        "\tSCVsForAggregateSomaticClinicalImpact"
        "\tSCVsForAggregateOncogenicityClassification"
    )

    def vs_row(
        *,
        allele_id: str,
        var_id: str,
        name: str,
        gene: str,
        rs: str,
        chrom: str,
        pos: str,
        ref: str,
        alt: str,
        agg: str,
        rev: str,
        scvs: str,
    ) -> str:
        c = [""] * 43
        c[0] = allele_id
        c[1] = "single nucleotide variant"
        c[2] = name
        c[4] = gene
        c[6] = agg
        c[9] = rs
        c[13] = "Hereditary cancer"
        c[15] = "germline"
        c[16] = "GRCh38"
        c[18] = chrom
        c[19] = pos
        c[20] = pos
        c[24] = rev
        c[30] = var_id
        c[31] = pos
        c[32] = ref
        c[33] = alt
        c[40] = scvs
        return "\t".join(c)

    vs_path = tmp_path / "variant_summary.txt"
    vs_path.write_text(
        "\n".join(
            [
                vs_header,
                # Normal P/LP variant with rsID
                vs_row(
                    allele_id="1001",
                    var_id="101",
                    name="NM_007294.4(BRCA1):c.181T>G (p.Cys61Gly)",
                    gene="BRCA1",
                    rs="28897672",
                    chrom="17",
                    pos="43106487",
                    ref="A",
                    alt="C",
                    agg="Pathogenic",
                    rev="reviewed by expert panel",
                    scvs="SCV000001",
                ),
                # rsID-less variant + placeholder gene sentence stripped
                vs_row(
                    allele_id="1002",
                    var_id="102",
                    name="NM_000546.6(TP53):c.743G>A (p.Arg248Gln)",
                    gene="covers 10 genes, see ClinVar",
                    rs="-1",
                    chrom="17",
                    pos="7674220",
                    ref="C",
                    alt="T",
                    agg="Conflicting classifications of pathogenicity",
                    rev="criteria provided, conflicting classifications",
                    scvs="SCV000002;SCV000003",
                ),
                # Normal-allele c.= REF==ALT SNV
                vs_row(
                    allele_id="1003",
                    var_id="103",
                    name="NM_001191016.2(CASP12):c.373=",
                    gene="CASP12",
                    rs="497116",
                    chrom="11",
                    pos="104894775",
                    ref="G",
                    alt="G",
                    agg="Benign",
                    rev="criteria provided, single submitter",
                    scvs="SCV000004",
                ),
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    ss_header = (
        "#VariationID\tClinicalSignificance\tDateLastEvaluated\tDescription"
        "\tSubmittedPhenotypeInfo\tReportedPhenotypeInfo\tReviewStatus"
        "\tCollectionMethod\tOriginCounts\tSubmitter\tSCV\tSubmittedGeneSymbol"
        "\tExplanationOfInterpretation\tSomaticClinicalImpact\tOncogenicity"
        "\tContributesToAggregateClassification"
    )
    ss_path = tmp_path / "submission_summary.txt"
    ss_path.write_text(
        "\n".join(
            [
                ss_header,
                "\t".join(
                    [
                        "101",
                        "Pathogenic",
                        "2025-01-01",
                        "-",
                        "-",
                        "C0006142:Breast cancer",
                        "reviewed by expert panel",
                        "clinical testing",
                        "germline:1",
                        "ENIGMA",
                        "SCV000001.1",
                        "BRCA1",
                        "-",
                        "-",
                        "-",
                        "Yes",
                    ]
                ),
                "\t".join(
                    [
                        "102",
                        "Pathogenic",
                        "2025-01-01",
                        "-",
                        "-",
                        "C0023890:Li-Fraumeni",
                        "criteria provided, single submitter",
                        "clinical testing",
                        "germline:1",
                        "LabA",
                        "SCV000002.1",
                        "TP53",
                        "-",
                        "-",
                        "-",
                        "Yes",
                    ]
                ),
                "\t".join(
                    [
                        "102",
                        "Uncertain significance",
                        "2025-01-01",
                        "-",
                        "-",
                        "C0023890:Li-Fraumeni",
                        "criteria provided, single submitter",
                        "clinical testing",
                        "germline:1",
                        "LabB",
                        "SCV000003.1",
                        "TP53",
                        "-",
                        "-",
                        "-",
                        "Yes",
                    ]
                ),
                "\t".join(
                    [
                        "103",
                        "Benign",
                        "2025-01-01",
                        "-",
                        "-",
                        "not provided",
                        "criteria provided, single submitter",
                        "clinical testing",
                        "germline:1",
                        "LabC",
                        "SCV000004.1",
                        "CASP12",
                        "-",
                        "-",
                        "-",
                        "Yes",
                    ]
                ),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    db = tmp_path / "clinvar.GRCh38.sqlite"
    load_clinvar_tsv(vs_path, ss_path, db, "GRCh38", source_url="fixture://clinvar")
    return db


def _build_pharmgkb_fixture(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    # Exercise CPIC fetch_cpic_allele_functions with a *1 / *1x2 shared definitionid
    # so any change in CPIC copy-number / reference handling immediately shifts the hash.
    fake_cpic = {
        "sequence_location": [
            {"id": 1, "dbsnpid": "rs1065852", "genesymbol": "CYP2D6"},
            {"id": 2, "dbsnpid": "rs4244285", "genesymbol": "CYP2C19"},
        ],
        "allele_definition": [
            {
                "id": 10,
                "genesymbol": "CYP2D6",
                "name": "*1",
                "matchesreferencesequence": True,
                "structuralvariation": False,
            },
            {
                "id": 11,
                "genesymbol": "CYP2D6",
                "name": "*10",
                "matchesreferencesequence": False,
                "structuralvariation": False,
            },
            {
                "id": 20,
                "genesymbol": "CYP2C19",
                "name": "*38",
                "matchesreferencesequence": True,
                "structuralvariation": False,
            },
            {
                "id": 21,
                "genesymbol": "CYP2C19",
                "name": "*2",
                "matchesreferencesequence": False,
                "structuralvariation": False,
            },
        ],
        "allele": [
            {
                "id": 100,
                "genesymbol": "CYP2D6",
                "name": "*1",
                "definitionid": 10,
                "clinicalfunctionalstatus": "Normal function",
            },
            {
                "id": 101,
                "genesymbol": "CYP2D6",
                "name": "*1x2",
                "definitionid": 10,
                "clinicalfunctionalstatus": "Increased function",
            },
            {
                "id": 102,
                "genesymbol": "CYP2D6",
                "name": "*10",
                "definitionid": 11,
                "clinicalfunctionalstatus": "Decreased function",
            },
            {
                "id": 200,
                "genesymbol": "CYP2C19",
                "name": "*38",
                "definitionid": 20,
                "clinicalfunctionalstatus": "Normal function",
            },
            {
                "id": 201,
                "genesymbol": "CYP2C19",
                "name": "*2",
                "definitionid": 21,
                "clinicalfunctionalstatus": "No function",
            },
        ],
        "allele_location_value": [
            {"alleledefinitionid": 10, "locationid": 1, "variantallele": "G"},
            {"alleledefinitionid": 11, "locationid": 1, "variantallele": "A"},
            {"alleledefinitionid": 20, "locationid": 2, "variantallele": "G"},
            {"alleledefinitionid": 21, "locationid": 2, "variantallele": "A"},
        ],
    }

    def fake_get_json(url: str, *, timeout: int = 60) -> list[dict[str, object]]:
        endpoint = url.split("?", 1)[0].rsplit("/", 1)[-1]
        rows = fake_cpic[endpoint]
        cpic_loader._check_whole_table(url, rows, f"0-{len(rows) - 1}/{len(rows)}")
        return rows

    monkeypatch.setattr(cpic_loader, "_http_get_json", fake_get_json)
    cpic_lookup = cpic_loader.fetch_cpic_allele_functions("https://fixture.invalid/v1")

    dump_dir = tmp_path / "pharmgkb_dump"
    dump_dir.mkdir()
    (dump_dir / "clinical_annotations.tsv").write_text(
        "Clinical Annotation ID\tVariant/Haplotypes\tGene\tLevel of Evidence"
        "\tScore\tPhenotype Category\tDrug(s)\tPhenotype(s)\n"
        "1001\trs1065852\tCYP2D6\t1A\t25.0\tMetabolism/PK\tcodeine\tPain\n"
        "1002\trs4244285\tCYP2C19\t1A\t30.0\tEfficacy\tclopidogrel\tCoronary artery disease\n",
        encoding="utf-8",
    )
    (dump_dir / "clinical_ann_alleles.tsv").write_text(
        "Clinical Annotation ID\tGenotype/Allele\tAnnotation Text\tAllele Function\n"
        "1001\tGG\tNormal CYP2D6 metabolism.\t\n"
        "1001\tAA\tDecreased CYP2D6 metabolism.\t\n"
        "1002\tGG\tNormal CYP2C19 metabolism.\t\n"
        "1002\tGA\tReduced clopidogrel activation.\t\n",
        encoding="utf-8",
    )
    db = tmp_path / "pharmgkb.sqlite"
    load_pharmgkb_tsv(
        dump_dir,
        db,
        source_url="fixture://pharmgkb",
        version="2026-01-01",
        allele_function_lookup=cpic_lookup,
    )
    return db


def _build_gwas_fixture(tmp_path: Path) -> Path:
    tsv = tmp_path / "gwas.tsv"
    header = (
        "SNPS\tSTRONGEST SNP-RISK ALLELE\tDISEASE/TRAIT\tP-VALUE\tPVALUE_MLOG"
        "\tOR or BETA\t95% CI (TEXT)\tMAPPED_GENE\tSTUDY ACCESSION\tPUBMEDID"
        "\tRISK ALLELE FREQUENCY\tCONTEXT\tMAPPED_TRAIT\tMAPPED_TRAIT_URI"
    )
    tsv.write_text(
        "\n".join(
            [
                header,
                "\t".join(
                    [
                        "rs1801133",
                        "rs1801133-A",
                        "Homocysteine levels",
                        "1e-50",
                        "50.0",
                        "0.15",
                        "[0.12-0.18] unit increase",
                        "MTHFR",
                        "GCST001",
                        "100001",
                        "0.32",
                        "missense_variant",
                        "homocysteine measurement",
                        "http://ebi/EFO_1",
                    ]
                ),
                # Extreme p-value (< 1e-308) preserved via PVALUE_MLOG
                "\t".join(
                    [
                        "rs429358",
                        "rs429358-C",
                        "Alzheimer disease",
                        "0",
                        "412.5",
                        "3.2",
                        "[2.9-3.5]",
                        "APOE",
                        "GCST002",
                        "100002",
                        "0.15",
                        "missense_variant",
                        "Alzheimer disease",
                        "http://ebi/EFO_2",
                    ]
                ),
                # Two studies with opposing strand classes on OR > 1
                "\t".join(
                    [
                        "rs9271366",
                        "rs9271366-G",
                        "Multiple sclerosis",
                        "1e-20",
                        "20.0",
                        "1.8",
                        "[1.6-2.0]",
                        "HLA-DRB1",
                        "GCST003",
                        "100003",
                        "0.14",
                        "intergenic_variant",
                        "multiple sclerosis",
                        "http://ebi/EFO_3",
                    ]
                ),
                "\t".join(
                    [
                        "rs9271366",
                        "rs9271366-A",
                        "Multiple sclerosis",
                        "1e-18",
                        "18.0",
                        "1.5",
                        "[1.3-1.7]",
                        "HLA-DRB1",
                        "GCST004",
                        "100004",
                        "0.20",
                        "intergenic_variant",
                        "multiple sclerosis",
                        "http://ebi/EFO_3",
                    ]
                ),
                # Missing risk allele row
                "\t".join(
                    [
                        "rs7903146",
                        "rs7903146-?",
                        "Type 2 diabetes",
                        "1e-30",
                        "30.0",
                        "1.4",
                        "[1.3-1.5]",
                        "TCF7L2",
                        "GCST005",
                        "100005",
                        "NR",
                        "intron_variant",
                        "type 2 diabetes mellitus",
                        "http://ebi/EFO_4",
                    ]
                ),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    db = tmp_path / "gwas.sqlite"
    load_gwas_tsv(tsv, db, source_url="fixture://gwas", min_rows=0)
    return db


def _build_snpedia_fixture(tmp_path: Path) -> Path:
    db = tmp_path / "snpedia.sqlite"
    with contextlib.closing(sqlite3.connect(db)) as conn:
        conn.execute(
            "CREATE TABLE pages "
            "(title TEXT PRIMARY KEY, category TEXT, content TEXT, scraped_at TEXT)"
        )
        conn.execute(
            "INSERT INTO pages VALUES (?, 'snp', ?, '2026-01-01T00:00:00')",
            ("Rs1801133", "{{Rsnum|Gene=MTHFR|StabilizedOrientation=minus}}"),
        )
        conn.execute(
            "INSERT INTO pages VALUES (?, 'genotype', ?, '2026-01-01T00:00:00')",
            (
                "Rs1801133(C;T)",
                "{{Genotype|magnitude=2.0|repute=Bad|summary=Reduced MTHFR activity}}",
            ),
        )
        conn.execute(
            "INSERT INTO pages VALUES (?, 'genotype', ?, '2026-01-01T00:00:00')",
            (
                "Rs1801133(C;C)",
                "{{Genotype|magnitude=0.0|repute=Good|summary=Normal MTHFR activity}}",
            ),
        )
        conn.commit()
    parse_raw_pages(str(db))
    return db


def test_clinvar_loader_canonical_fingerprint(tmp_path: Path) -> None:
    db = _build_clinvar_fixture(tmp_path)
    const_name, pinned_ver, pinned_sha = _PINNED_LOADERS["clinvar"]
    _assert_fingerprint_matches(
        name="clinvar",
        version_const=const_name,
        current_version=getattr(_versions, const_name),
        pinned_version=pinned_ver,
        actual_sha=canonical_db_fingerprint(db),
        pinned_sha=pinned_sha,
    )


def test_pharmgkb_loader_canonical_fingerprint(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    db = _build_pharmgkb_fixture(tmp_path, monkeypatch)
    with contextlib.closing(sqlite3.connect(db)) as conn:
        fn_map = dict(
            conn.execute(
                "SELECT rsid || ':' || allele, function_class FROM pharmgkb_allele_function"
            )
        )
        gg_nonfinding = conn.execute(
            "SELECT is_nonfinding FROM pharmgkb_annotations "
            "WHERE rsid = 'rs1065852' AND genotype = 'GG'"
        ).fetchone()
    assert fn_map["rs1065852:G"] == "normal"
    assert fn_map["rs1065852:A"] == "decreased"
    assert gg_nonfinding == (1,)
    const_name, pinned_ver, pinned_sha = _PINNED_LOADERS["pharmgkb"]
    _assert_fingerprint_matches(
        name="pharmgkb",
        version_const=const_name,
        current_version=getattr(_versions, const_name),
        pinned_version=pinned_ver,
        actual_sha=canonical_db_fingerprint(db),
        pinned_sha=pinned_sha,
    )


def test_gwas_loader_canonical_fingerprint(tmp_path: Path) -> None:
    db = _build_gwas_fixture(tmp_path)
    const_name, pinned_ver, pinned_sha = _PINNED_LOADERS["gwas"]
    _assert_fingerprint_matches(
        name="gwas",
        version_const=const_name,
        current_version=getattr(_versions, const_name),
        pinned_version=pinned_ver,
        actual_sha=canonical_db_fingerprint(db),
        pinned_sha=pinned_sha,
    )


def test_snpedia_parser_canonical_fingerprint(tmp_path: Path) -> None:
    db = _build_snpedia_fixture(tmp_path)
    const_name, pinned_ver, pinned_sha = _PINNED_LOADERS["snpedia"]
    _assert_fingerprint_matches(
        name="snpedia",
        version_const=const_name,
        current_version=getattr(_versions, const_name),
        pinned_version=pinned_ver,
        actual_sha=canonical_db_fingerprint(db, exclude_tables=frozenset({"pages"})),
        pinned_sha=pinned_sha,
    )


def _build_rsid_identity_fixture(tmp_path: Path) -> Path:
    placements37 = {
        # Normal biallelic SNV
        "rs101": [("rs101", "1", 1000, "A", ("G",))],
        # Build-swapped reference (A/G on GRCh37 <-> G/A on GRCh38)
        "rs102": [("rs102", "1", 2000, "A", ("G",))],
        # Palindromic SNV (A/T)
        "rs103": [("rs103", "2", 3000, "A", ("T",))],
        # Indel
        "rs104": [("rs104", "3", 4000, "ATG", ("A",))],
        # Multi-placement exclusion
        "rs105": [("rs105", "4", 5000, "C", ("T",)), ("rs105", "4", 5500, "C", ("T",))],
    }
    placements38 = {
        "rs101": [("rs101", "1", 1010, "A", ("G",))],
        "rs102": [("rs102", "1", 2010, "G", ("A",))],
        "rs103": [("rs103", "2", 3010, "A", ("T",))],
        "rs104": [("rs104", "3", 4010, "ATG", ("A",))],
        "rs105": [("rs105", "4", 5010, "C", ("T",))],
    }
    db = tmp_path / "rsid_identity.sqlite"
    rows = build_identity_rows(placements37, placements38)
    write_identity_db(
        rows,
        db,
        version="2026-01-01",
        source_url="https://example.invalid/dbsnp",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    return db


def test_rsid_identity_loader_canonical_fingerprint(tmp_path: Path) -> None:
    """rsid_identity fingerprint runs shipped pair_alleles + write_identity_db, not DDL alone."""
    db = _build_rsid_identity_fixture(tmp_path)
    actual = canonical_db_fingerprint(db)
    const_name, pinned_ver, pinned_sha = _PINNED_LOADERS["rsid_identity"]
    _assert_fingerprint_matches(
        name="rsid_identity",
        version_const=const_name,
        current_version=getattr(_versions, const_name),
        pinned_version=pinned_ver,
        actual_sha=actual,
        pinned_sha=pinned_sha,
    )
    # Changing emitted rows (e.g. from pair_alleles) must change the fingerprint.
    mutated = tmp_path / "mutated.sqlite"
    with (
        contextlib.closing(sqlite3.connect(db)) as src,
        contextlib.closing(sqlite3.connect(mutated)) as dst,
    ):
        src.backup(dst)
        dst.execute("UPDATE rsid_identity SET palindromic = 1 WHERE rsid = 'rs101'")
        dst.commit()
    assert canonical_db_fingerprint(mutated) != actual


@pytest.mark.parametrize(
    ("name", "schemas"),
    [
        ("gnomad", (GNOMAD_SCHEMA,)),
        ("gwas_genome_af", (GWAS_GENOME_AF_SCHEMA,)),
        ("alphamissense", (ALPHAMISSENSE_SCHEMA,)),
        ("cadd", (CADD_SCHEMA,)),
        ("transcripts", (TRANSCRIPT_SCHEMA, TRANSCRIPT_WINDOWS_SCHEMA)),
    ],
)
def test_prebuilt_cache_schema_canonical_fingerprint(name: str, schemas: tuple[str, ...]) -> None:
    const_name, pinned_ver, pinned_sha = _PINNED_SCHEMAS[name]
    _assert_fingerprint_matches(
        name=f"{name} schema",
        version_const=const_name,
        current_version=getattr(_versions, const_name),
        pinned_version=pinned_ver,
        actual_sha=canonical_ddl_fingerprint(*schemas),
        pinned_sha=pinned_sha,
    )


def _extract_pinned_table(source_text: str) -> dict[str, tuple[str, int, str]]:
    """Safely extract ``_PINNED_LOADERS`` and ``_PINNED_SCHEMAS`` literals via AST."""
    tree = ast.parse(source_text)
    extracted: dict[str, tuple[str, int, str]] = {}
    for node in tree.body:
        target_name: str | None = None
        value_node: ast.expr | None = None
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            target_name = node.target.id
            value_node = node.value
        elif isinstance(node, ast.Assign) and len(node.targets) == 1:
            t = node.targets[0]
            if isinstance(t, ast.Name):
                target_name = t.id
                value_node = node.value
        if target_name in {"_PINNED_LOADERS", "_PINNED_SCHEMAS"} and value_node is not None:
            raw = ast.literal_eval(value_node)
            if isinstance(raw, dict):
                for key, entry in raw.items():
                    if (
                        isinstance(key, str)
                        and isinstance(entry, tuple)
                        and len(entry) == 3
                        and isinstance(entry[0], str)
                        and isinstance(entry[1], int)
                        and isinstance(entry[2], str)
                    ):
                        extracted[key] = entry
    return extracted


def _assert_pinned_bump_against_base(
    base_pins: dict[str, tuple[str, int, str]],
    current_pins: dict[str, tuple[str, int, str]],
) -> None:
    """Fail if any pinned golden digest changed relative to merge-base without a version bump."""
    for name, (_base_const, base_ver, base_sha) in sorted(base_pins.items()):
        cur = current_pins.get(name)
        if cur is None:
            continue
        cur_const, cur_ver, cur_sha = cur
        if cur_ver < base_ver:
            pytest.fail(
                f"Pinned version for {name!r} regressed from {base_ver} to {cur_ver} "
                f"(allelix.databases._versions.{cur_const})."
            )
        if cur_sha != base_sha and cur_ver <= base_ver:
            pytest.fail(
                f"Pinned fingerprint for {name!r} changed ({base_sha} -> {cur_sha}) "
                f"relative to merge-base without bumping allelix.databases._versions.{cur_const} "
                f"(still {cur_ver}). Bump {cur_const} whenever canonical cache output changes."
            )


def _load_merge_base_pins(
    repo_root: Path,
    rel_path: str = "tests/databases/test_cache_fingerprint_guard.py",
    candidate_refs: tuple[str, ...] = ("origin/main", "main", "origin/dev", "dev"),
) -> dict[str, tuple[str, int, str]] | None:
    """Read pinned (version, sha256) tuples from a distinct merge-base or ``HEAD^1``."""
    if not (repo_root / ".git").exists():
        return None
    head_res = subprocess.run(
        ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=False,
    )
    head_sha = head_res.stdout.strip() if head_res.returncode == 0 else ""

    def _pins_at(rev: str) -> dict[str, tuple[str, int, str]] | None:
        show = subprocess.run(
            ["git", "-C", str(repo_root), "show", f"{rev}:{rel_path}"],
            capture_output=True,
            text=True,
            check=False,
        )
        if show.returncode == 0 and show.stdout:
            pins = _extract_pinned_table(show.stdout)
            if pins:
                return pins
        return None

    env_base = os.environ.get("ALLELIX_GIT_BASE", "").strip()
    if (
        7 <= len(env_base) <= 40
        and all(c in "0123456789abcdefABCDEF" for c in env_base)
        and set(env_base) != {"0"}
    ):
        verified = subprocess.run(
            ["git", "-C", str(repo_root), "rev-parse", "--verify", f"{env_base}^{{commit}}"],
            capture_output=True,
            text=True,
            check=False,
        )
        resolved = verified.stdout.strip() if verified.returncode == 0 else ""
        if resolved and resolved != head_sha:
            mb_env = subprocess.run(
                ["git", "-C", str(repo_root), "merge-base", "HEAD", resolved],
                capture_output=True,
                text=True,
                check=False,
            )
            base_sha = mb_env.stdout.strip() if mb_env.returncode == 0 else resolved
            if base_sha and base_sha != head_sha:
                pins = _pins_at(base_sha)
                if pins:
                    return pins

    for ref in candidate_refs:
        mb = subprocess.run(
            ["git", "-C", str(repo_root), "merge-base", "HEAD", ref],
            capture_output=True,
            text=True,
            check=False,
        )
        if mb.returncode != 0:
            continue
        base_sha = mb.stdout.strip()
        if not base_sha or (head_sha and base_sha == head_sha):
            continue
        pins = _pins_at(base_sha)
        if pins:
            return pins
    parent = subprocess.run(
        ["git", "-C", str(repo_root), "rev-parse", "--verify", "HEAD^1"],
        capture_output=True,
        text=True,
        check=False,
    )
    parent_sha = parent.stdout.strip() if parent.returncode == 0 else ""
    if parent_sha and parent_sha != head_sha:
        return _pins_at(parent_sha)
    return None


def test_pinned_digests_do_not_drift_against_git_merge_base() -> None:
    """Any golden digest change vs merge-base must increment its `_versions.py` constant."""
    repo_root = Path(__file__).resolve().parents[2]
    current_pins = {**_PINNED_LOADERS, **_PINNED_SCHEMAS}
    # Always verify AST extraction matches the live module tables.
    extracted_self = _extract_pinned_table(Path(__file__).read_text(encoding="utf-8"))
    assert extracted_self == current_pins
    base_pins = _load_merge_base_pins(repo_root)
    if base_pins is not None:
        _assert_pinned_bump_against_base(base_pins, current_pins)


def test_merge_base_version_bump_guard_rejects_digest_only_edit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Digest-only edit at unchanged version fails loudly; version bump passes (with real git)."""
    monkeypatch.delenv("ALLELIX_GIT_BASE", raising=False)
    base_pins = {
        "clinvar": ("CLINVAR_INTERPRETER_VERSION", 11, "a" * 64),
        "gnomad": ("GNOMAD_SCHEMA_VERSION", 2, "b" * 64),
    }
    # Same version + changed digest -> MUST fail.
    with pytest.raises(pytest.fail.Exception, match="CLINVAR_INTERPRETER_VERSION"):
        _assert_pinned_bump_against_base(
            base_pins,
            {
                "clinvar": ("CLINVAR_INTERPRETER_VERSION", 11, "c" * 64),
                "gnomad": ("GNOMAD_SCHEMA_VERSION", 2, "b" * 64),
            },
        )
    # Version regression -> MUST fail.
    with pytest.raises(pytest.fail.Exception, match="regressed"):
        _assert_pinned_bump_against_base(
            base_pins,
            {
                "clinvar": ("CLINVAR_INTERPRETER_VERSION", 10, "a" * 64),
                "gnomad": ("GNOMAD_SCHEMA_VERSION", 2, "b" * 64),
            },
        )
    # Version bumped alongside digest change -> PASSES.
    _assert_pinned_bump_against_base(
        base_pins,
        {
            "clinvar": ("CLINVAR_INTERPRETER_VERSION", 12, "c" * 64),
            "gnomad": ("GNOMAD_SCHEMA_VERSION", 2, "b" * 64),
        },
    )

    # End-to-end check against a real temporary git repo's merge-base.
    repo = tmp_path / "repo"
    guard = repo / "tests" / "databases" / "test_cache_fingerprint_guard.py"
    guard.parent.mkdir(parents=True)
    guard.write_text(
        '_PINNED_LOADERS = {"clinvar": ("CLINVAR_INTERPRETER_VERSION", 11, "'
        + ("a" * 64)
        + '")}\n_PINNED_SCHEMAS = {}\n',
        encoding="utf-8",
    )
    git_env = {
        "GIT_AUTHOR_NAME": "Test",
        "GIT_AUTHOR_EMAIL": "test@example.invalid",
        "GIT_COMMITTER_NAME": "Test",
        "GIT_COMMITTER_EMAIL": "test@example.invalid",
    }
    for cmd in (
        ["git", "-C", str(repo), "init", "-b", "main"],
        ["git", "-C", str(repo), "add", "."],
        ["git", "-C", str(repo), "commit", "-m", "base"],
        ["git", "-C", str(repo), "checkout", "-b", "feature"],
    ):
        subprocess.run(cmd, check=True, capture_output=True, env=git_env)
    base_sha = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    guard.write_text(
        '_PINNED_LOADERS = {"clinvar": ("CLINVAR_INTERPRETER_VERSION", 11, "'
        + ("d" * 64)
        + '")}\n_PINNED_SCHEMAS = {}\n',
        encoding="utf-8",
    )
    for cmd in (
        ["git", "-C", str(repo), "add", "."],
        ["git", "-C", str(repo), "commit", "-m", "digest-only edit"],
    ):
        subprocess.run(cmd, check=True, capture_output=True, env=git_env)
    # 1. Distinct branch merge-base resolves `main` (not HEAD).
    loaded_base = _load_merge_base_pins(repo, candidate_refs=("main",))
    assert loaded_base == {"clinvar": ("CLINVAR_INTERPRETER_VERSION", 11, "a" * 64)}
    edited_cur = _extract_pinned_table(guard.read_text(encoding="utf-8"))
    with pytest.raises(pytest.fail.Exception, match="CLINVAR_INTERPRETER_VERSION"):
        _assert_pinned_bump_against_base(loaded_base, edited_cur)
    # 2. When candidate ref matches HEAD (self-compare), skip it and fall back to HEAD^1.
    fallback_base = _load_merge_base_pins(repo, candidate_refs=("feature",))
    assert fallback_base == {"clinvar": ("CLINVAR_INTERPRETER_VERSION", 11, "a" * 64)}
    with pytest.raises(pytest.fail.Exception, match="CLINVAR_INTERPRETER_VERSION"):
        _assert_pinned_bump_against_base(fallback_base, edited_cur)
    # 3. Multi-commit push: commit2 touches an unrelated file; HEAD^1 already has the edit,
    #    so ALLELIX_GIT_BASE=<pre-push SHA> catches the earlier commit's digest-only edit.
    (repo / "README.txt").write_text("unrelated\n", encoding="utf-8")
    for cmd in (
        ["git", "-C", str(repo), "add", "."],
        ["git", "-C", str(repo), "commit", "-m", "unrelated follow-up"],
    ):
        subprocess.run(cmd, check=True, capture_output=True, env=git_env)
    head_sha = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    monkeypatch.setenv("ALLELIX_GIT_BASE", base_sha)
    env_loaded = _load_merge_base_pins(repo, candidate_refs=("feature",))
    assert env_loaded == {"clinvar": ("CLINVAR_INTERPRETER_VERSION", 11, "a" * 64)}
    with pytest.raises(pytest.fail.Exception, match="CLINVAR_INTERPRETER_VERSION"):
        _assert_pinned_bump_against_base(env_loaded, edited_cur)
    # 4. All-zero SHA (new branch push) and HEAD self-SHA are ignored cleanly.
    for ignored in ("0" * 40, head_sha):
        monkeypatch.setenv("ALLELIX_GIT_BASE", ignored)
        assert _load_merge_base_pins(repo, candidate_refs=("main",)) == {
            "clinvar": ("CLINVAR_INTERPRETER_VERSION", 11, "a" * 64)
        }
