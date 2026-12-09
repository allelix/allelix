# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Unified `allelix analyze` CLI contract: `--panel methylation` and `--only`."""

from __future__ import annotations

import json
import sqlite3
from typing import TYPE_CHECKING

import pytest
from click.testing import CliRunner

from allelix.annotators.clinvar import clinvar_db_filename, clinvar_record_name
from allelix.cli import main
from allelix.databases._versions import (
    CLINVAR_INTERPRETER_VERSION,
    PHARMGKB_INTERPRETER_VERSION,
    RSID_IDENTITY_SCHEMA_VERSION,
    SNPEDIA_PARSER_VERSION,
)
from allelix.databases.schema import (
    CLINVAR_SCHEMA,
    PHARMGKB_SCHEMA,
    RSID_IDENTITY_SCHEMA,
)
from allelix.databases.snpedia_parser import _STRUCTURED_SCHEMA as SNPEDIA_SCHEMA
from allelix.reports.panels import BUILTIN_PANELS, load_builtin_panel

if TYPE_CHECKING:
    from pathlib import Path

_EXPECTED_METHYLATION_GENES = frozenset(
    {
        "ACAT1",
        "AHCY",
        "BHMT",
        "BHMT2",
        "CBS",
        "COMT",
        "DHFR",
        "DNMT1",
        "DNMT3A",
        "DNMT3B",
        "FOLR1",
        "FOLR2",
        "FUT2",
        "GNMT",
        "GSTM1",
        "GSTP1",
        "MAOA",
        "MAT1A",
        "MAT2A",
        "MAT2B",
        "MTHFD1",
        "MTHFD1L",
        "MTHFR",
        "MTR",
        "MTRR",
        "NOS3",
        "PEMT",
        "SHMT1",
        "SHMT2",
        "SLC19A1",
        "SUOX",
        "TCN1",
        "TCN2",
        "VDR",
    }
)


def _create_clinvar(
    data_dir: Path,
    build: str,
    rows: list[tuple[str, str, int, str, str, str, str, str, int]],
) -> None:
    data_dir.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(data_dir / clinvar_db_filename(build))
    conn.executescript(CLINVAR_SCHEMA)
    conn.executemany(
        """
        INSERT INTO clinvar_variants (
            rsid, chromosome, position, ref, alt,
            clinical_significance, condition, gene, review_status,
            aggregate_review_status, allele_id, aggregate,
            submitters_same, submitters_total, normal_allele
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, 'criteria provided, multiple submitters, no conflicts',
                  'criteria provided, multiple submitters, no conflicts', 1001, ?, 2, 2, ?)
        """,
        [
            (r, c, p, ref, alt, sig, cond, gene, sig, norm)
            for r, c, p, ref, alt, sig, cond, gene, norm in rows
        ],
    )
    conn.execute(
        "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
        "record_count, local_version_tag) VALUES (?, 'test://synthetic', '2026-01', "
        "'2026-01-01', ?, ?)",
        (clinvar_record_name(build), len(rows), f"iv:{CLINVAR_INTERPRETER_VERSION}"),
    )
    conn.commit()
    conn.close()


def _create_pharmgkb(
    data_dir: Path,
    rows: list[tuple[str, str, str, str, str]],
) -> None:
    data_dir.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(data_dir / "pharmgkb.sqlite")
    conn.executescript(PHARMGKB_SCHEMA)
    conn.executemany(
        """
        INSERT INTO pharmgkb_annotations (
            rsid, genotype, gene, drugs, phenotype, phenotype_category,
            annotation_text, level_of_evidence, score, pgkb_annotation_id,
            allele_function, function_class, is_nonfinding
        ) VALUES (?, ?, ?, ?, 'Synthetic drug phenotype', 'Efficacy',
                  'Synthetic ClinPGx note', ?, 100.0, 'CA1', '', 'other', 0)
        """,
        rows,
    )
    conn.execute(
        "INSERT INTO pharmgkb_allele_function (rsid, allele, function_class, source) "
        "VALUES ('rs0', 'A', 'normal', 'cpic_template')"
    )
    conn.execute(
        "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
        "record_count, local_version_tag) VALUES ('pharmgkb', 'test://synthetic', '2026-01', "
        "'2026-01-01', ?, ?)",
        (len(rows), f"iv:{PHARMGKB_INTERPRETER_VERSION}"),
    )
    conn.commit()
    conn.close()


def _create_identity(
    data_dir: Path,
    rows: list[tuple[str, str, int, str, str, int, str, str, int]],
) -> None:
    data_dir.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(data_dir / "rsid_identity.sqlite")
    conn.executescript(RSID_IDENTITY_SCHEMA)
    conn.executemany(
        "INSERT INTO rsid_identity "
        "(rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38, palindromic) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
        rows,
    )
    conn.execute(
        "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
        "record_count, local_version_tag) VALUES ('rsid_identity', 'test://synthetic', '2026-01', "
        "'2026-01-01', ?, ?)",
        (len(rows), f"sv:{RSID_IDENTITY_SCHEMA_VERSION}"),
    )
    conn.commit()
    conn.close()


def _create_snpedia(
    data_dir: Path,
    rows: list[tuple[str, str, str, float, str, str, str]],
) -> None:
    data_dir.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(data_dir / "snpedia.sqlite")
    conn.executescript(SNPEDIA_SCHEMA)
    conn.executemany(
        "INSERT INTO snpedia_genotypes "
        "(rsid, allele1, allele2, magnitude, repute, summary, gene, orientation) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, 'plus')",
        rows,
    )
    conn.execute(
        "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
        "record_count, local_version_tag) VALUES ('snpedia', 'test://synthetic', '2026-01', "
        "'2026-01-01', ?, ?)",
        (len(rows), f"pv:{SNPEDIA_PARSER_VERSION}"),
    )
    conn.commit()
    conn.close()


def test_builtin_methylation_panel_matches_exact_34_genes() -> None:
    assert BUILTIN_PANELS == ("acmg-sf", "methylation")
    panel = load_builtin_panel("METHYLATION")
    assert panel.name == "methylation"
    assert panel.genes == _EXPECTED_METHYLATION_GENES
    assert len(panel.genes) == 34
    meta = panel.to_metadata_dict()
    assert meta["name"] == "methylation"
    assert meta["gene_count"] == 34


@pytest.mark.parametrize("retired", ["methylation", "pharmacogenomics"])
def test_retired_subcommands_fail_cleanly(retired: str) -> None:
    res = CliRunner().invoke(main, [retired, "--help"])
    assert res.exit_code == 2
    assert "no such command" in res.output.lower()


@pytest.mark.parametrize(
    ("only_args", "expected_json"),
    [
        (["--only", "clinpgx"], ["clinpgx"]),
        (["--only", "pharmgkb"], ["clinpgx"]),
        (["--only", "clinvar", "--only", "clinpgx"], ["clinpgx", "clinvar"]),
        (["--only", "ClinVar, GWAS , pharmgkb"], ["clinpgx", "clinvar", "gwas"]),
        (["--only", "snpedia,snpedia"], ["snpedia"]),
    ],
)
def test_only_parsing_normalization_and_json_recording(
    tmp_path: Path,
    mock_mhg_path: Path,
    all_annotators_data_dir: Path,
    only_args: list[str],
    expected_json: list[str],
) -> None:
    if "snpedia" in expected_json:
        _create_snpedia(
            all_annotators_data_dir,
            [("rs1801133", "A", "G", 2.0, "Bad", "Synthetic SNPedia note", "MTHFR")],
        )
    out = tmp_path / "report.json"
    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(mock_mhg_path),
            *only_args,
            "--no-update",
            "--data-dir",
            str(all_annotators_data_dir),
            "--output",
            str(out),
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["filters"]["only"] == expected_json
    allowed_internal = {"pharmgkb" if s == "clinpgx" else s for s in expected_json}
    assert all(a["source"] in allowed_internal for a in payload["annotations"])


@pytest.mark.parametrize("bad_value", ["", ",", "clinvar,", "bogus", "gnomad", "clinvar,unknown"])
def test_only_rejects_empty_and_unknown_sources(mock_mhg_path: Path, bad_value: str) -> None:
    res = CliRunner().invoke(main, ["analyze", str(mock_mhg_path), "--only", bad_value])
    assert res.exit_code == 2
    assert "--only" in res.output


def test_only_contradictions_with_config_and_flags(tmp_path: Path, mock_mhg_path: Path) -> None:
    # 1. --only snpedia + --exclude-snpedia
    r1 = CliRunner().invoke(
        main, ["analyze", str(mock_mhg_path), "--only", "snpedia", "--exclude-snpedia"]
    )
    assert r1.exit_code == 2
    assert "--exclude-snpedia" in r1.output

    # 2. --only clinvar when config.toml disables clinvar
    cfg_dir = tmp_path / "cfg_disabled"
    cfg_dir.mkdir()
    (cfg_dir / "config.toml").write_text("[sources]\nclinvar = false\n", encoding="utf-8")
    r2 = CliRunner().invoke(
        main,
        [
            "analyze",
            str(mock_mhg_path),
            "--only",
            "clinvar",
            "--no-update",
            "--data-dir",
            str(cfg_dir),
        ],
    )
    assert r2.exit_code == 2
    assert "config.toml" in r2.output

    # 3. --only snpedia when license.commercial = true
    lic_dir = tmp_path / "cfg_commercial"
    lic_dir.mkdir()
    (lic_dir / "config.toml").write_text("[license]\ncommercial = true\n", encoding="utf-8")
    r3 = CliRunner().invoke(
        main,
        [
            "analyze",
            str(mock_mhg_path),
            "--only",
            "snpedia",
            "--no-update",
            "--data-dir",
            str(lic_dir),
        ],
    )
    assert r3.exit_code == 2
    assert "commercial" in r3.output


def test_only_clinpgx_preserves_clinvar_rsid_recovery_and_disclosures_on_vcf(
    tmp_path: Path,
) -> None:
    """Under `--only clinpgx`, ClinVar stays active for rsID recovery, while ClinVar findings
    are omitted, `clinvar_skipped` is disclosed, and `source_dependency_unavailable` is NOT."""
    data = tmp_path / "data"
    # ClinVar knows rs9990001 at chr1:1000 G>A, and rsid_identity is absent so ONLY ClinVar
    # can recover rs9990001 for the ID=. VCF row.
    _create_clinvar(
        data,
        "GRCh38",
        [("rs9990001", "1", 1000, "G", "A", "Pathogenic", "Test cond", "CYP2C19", 0)],
    )
    _create_pharmgkb(data, [("rs9990001", "AG", "CYP2C19", "clopidogrel", "1A")])

    vcf = tmp_path / "rsidless.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\t.\tG\tA\t.\tPASS\t.\tGT:GQ\t0/1:99\n",
        encoding="utf-8",
    )
    out_json = tmp_path / "out.json"
    out_vcf = tmp_path / "out.vcf"

    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_json),
            "--vcf-out",
            str(out_vcf),
        ],
    )
    assert res.exit_code == 0, res.output
    # Omitted uninstalled sources must not emit "Skipping ... not installed" lines.
    assert "Skipping GWAS" not in res.output
    assert "Skipping SNPedia" not in res.output

    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert payload["filters"]["only"] == ["clinpgx"]
    # ClinPGx finding surfaced ONLY because ClinVar recovered rs9990001 for ID=.!
    assert [a["source"] for a in payload["annotations"]] == ["pharmgkb"]
    assert payload["annotations"][0]["rsid"] == "rs9990001"
    # ClinVar is NOT listed in annotators[] (it emitted no findings)
    assert all(a["name"] != "clinvar" for a in payload["annotators"])
    # ADR-0049 disclosure: clinvar is skipped/excluded, clinvar_skipped fires,
    # and source_dependency_unavailable does NOT fire!
    by_name = {s["name"]: s for s in payload["sources"]}
    assert by_name["clinvar"]["state"] == "skipped"
    assert by_name["clinvar"]["reason"] == "excluded"
    assert by_name["gwas"]["state"] == "skipped"
    assert by_name["gwas"]["reason"] == "excluded"
    warning_codes = {w["code"] for w in payload["report_warnings"]}
    assert "clinvar_skipped" in warning_codes
    assert "source_dependency_unavailable" not in warning_codes
    # Annotated VCF records clinvar:excluded in ##ALLELIX_SkippedSources
    vcf_text = out_vcf.read_text(encoding="utf-8")
    assert "##ALLELIX_SkippedSources=" in vcf_text
    assert "clinvar:excluded" in vcf_text


def test_only_clinpgx_preserves_gvcf_interior_ref_block_assessment(tmp_path: Path) -> None:
    """Under `--only clinpgx`, gVCF interior REF blocks still synthesize ClinPGx hom-ref calls."""
    data = tmp_path / "data"
    _create_identity(data, [("rs9990002", "1", 1000, "C", "T", 2000, "C", "T", 0)])
    # ClinVar marks reference base C as reference-carried (REF==ALT, normal_allele=0)
    # and T as the normal allele (normal_allele=1), so hom-ref CC is NOT suppressed
    # and surfaces as a ClinPGx finding when assessed from the gVCF interior REF block.
    _create_clinvar(
        data,
        "GRCh38",
        [
            ("rs9990002", "1", 2000, "C", "C", "Pathogenic", "Ref-carried", "VKORC1", 0),
            ("rs9990002", "1", 2000, "C", "T", "Benign", "Normal allele", "VKORC1", 1),
        ],
    )
    _create_pharmgkb(data, [("rs9990002", "CC", "VKORC1", "warfarin", "1A")])

    gvcf = tmp_path / "sample.g.vcf"
    gvcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">\n'
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1990\t.\tA\t<NON_REF>\t.\tPASS\tEND=2010\tGT:GQ:MIN_DP\t0/0:40:25\n",
        encoding="utf-8",
    )
    out_json = tmp_path / "gvcf.json"
    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(gvcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_json),
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert payload["input"]["gvcf"] is True
    assert payload["input"]["vcf_quality"]["gvcf_block_target_calls"] >= 1
    assert [(a["source"], a["rsid"], a["genotype_match"]) for a in payload["annotations"]] == [
        ("pharmgkb", "rs9990002", "CC")
    ]


def test_only_clinpgx_preserves_vcf_out_csq_clin_sig(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Under `--only clinpgx --vcf-out`, ClinVar stays wired into CSQ CLIN_SIG while
    ClinVar findings are omitted and `##ALLELIX_SkippedSources` records `clinvar:excluded`."""
    from test_csq_writer_contract import FIELDS, RS_A, _data

    data = _data(tmp_path, monkeypatch, "GRCh38")
    _create_pharmgkb(data, [(RS_A, "AG", "SYNTHETIC", "clopidogrel", "1A")])
    vcf = tmp_path / "csq.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        f"1\t104\t{RS_A}\tG\tA\t.\tPASS\t.\tGT:GQ\t0/1:99\n",
        encoding="utf-8",
    )
    out_json = tmp_path / "report.json"
    out_vcf = tmp_path / "annotated.vcf"
    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_json),
            "--vcf-out",
            str(out_vcf),
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert [a["source"] for a in payload["annotations"]] == ["pharmgkb"]
    vcf_lines = out_vcf.read_text(encoding="utf-8").splitlines()
    assert any(
        line.startswith("##ALLELIX_SkippedSources=") and "clinvar:excluded" in line
        for line in vcf_lines
    )
    data_lines = [line for line in vcf_lines if not line.startswith("#")]
    assert len(data_lines) == 1
    info_field = data_lines[0].split("\t")[7]
    csq_entries = [part[4:] for part in info_field.split(";") if part.startswith("CSQ=")]
    assert csq_entries
    clin_sig_idx = FIELDS.index("CLIN_SIG")
    first_csq = csq_entries[0].split(",")[0].split("|")
    assert "pathogenic" in first_csq[clin_sig_idx]


def test_retired_clinvar_never_suppresses_clinpgx_reference_carried_call(tmp_path: Path) -> None:
    """An outdated ClinVar cache (< current interpreter version) holding REF==ALT T>T
    must abstain (never return T as normal) so a ClinPGx T/T finding stays visible."""
    data = tmp_path / "data"
    _create_clinvar(
        data,
        "GRCh37",
        [("rs6025", "1", 169519049, "T", "T", "Pathogenic", "Factor V Leiden", "F5", 0)],
    )
    # Mark GRCh37 ClinVar as outdated (pre-v3 interpreter tag).
    conn = sqlite3.connect(data / clinvar_db_filename("GRCh37"))
    conn.execute(
        "UPDATE database_versions SET local_version_tag = 'iv:4' WHERE name = ?",
        (clinvar_record_name("GRCh37"),),
    )
    conn.commit()
    conn.close()
    _create_pharmgkb(data, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])

    chip = tmp_path / "chip.txt"
    chip.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "rs6025\t1\t169519049\tTT\n",
        encoding="utf-8",
    )
    out_json = tmp_path / "out.json"
    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(chip),
            "--only",
            "clinpgx",
            "--build",
            "grch37",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_json),
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert [(a["source"], a["rsid"], a["genotype_match"]) for a in payload["annotations"]] == [
        ("pharmgkb", "rs6025", "TT")
    ]


@pytest.mark.parametrize("failure_mode", ["missing", "corrupt", "outdated"])
def test_only_fails_closed_when_requested_source_unready_despite_other_caches(
    tmp_path: Path, mock_mhg_path: Path, failure_mode: str
) -> None:
    """`analyze --only clinvar` fails closed before parsing or writing output when ClinVar
    is missing, corrupt, or outdated, even if ClinPGx is ready in the same data dir."""
    data = tmp_path / "data"
    _create_pharmgkb(data, [("rs1801133", "AG", "MTHFR", "methotrexate", "2A")])
    if failure_mode == "corrupt":
        (data / clinvar_db_filename("GRCh37")).write_bytes(b"not-a-sqlite-db")
        (data / clinvar_db_filename("GRCh38")).write_bytes(b"not-a-sqlite-db")
    elif failure_mode == "outdated":
        for build in ("GRCh37", "GRCh38"):
            _create_clinvar(
                data,
                build,
                [("rs1801133", "1", 11856378, "G", "A", "Pathogenic", "Test", "MTHFR", 0)],
            )
            conn = sqlite3.connect(data / clinvar_db_filename(build))
            conn.execute("UPDATE database_versions SET local_version_tag = 'iv:4'")
            conn.commit()
            conn.close()

    out_json = tmp_path / "should_not_exist.json"
    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(mock_mhg_path),
            "--only",
            "clinvar",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_json),
        ],
    )
    assert res.exit_code == 1
    assert not out_json.exists()
    assert "None of the requested --only source(s) are ready" in res.output
    assert "ClinVar" in res.output


def test_only_clinpgx_fails_closed_when_only_clinvar_is_ready(
    tmp_path: Path, mock_mhg_path: Path
) -> None:
    """ClinVar staying active as a support dependency must never let `--only clinpgx`
    succeed when ClinPGx itself is missing."""
    data = tmp_path / "data"
    _create_clinvar(
        data,
        "GRCh37",
        [("rs1801133", "1", 11856378, "G", "A", "Pathogenic", "Test", "MTHFR", 0)],
    )
    out_json = tmp_path / "should_not_exist.json"
    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(mock_mhg_path),
            "--only",
            "clinpgx",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_json),
        ],
    )
    assert res.exit_code == 1
    assert not out_json.exists()
    assert "None of the requested --only source(s) are ready" in res.output
    assert "ClinPGx" in res.output


def test_only_clinvar_skipped_wording_and_disabled_precedence(tmp_path: Path) -> None:
    """`--only clinpgx` distinguishes excluded primary findings from disabled ClinVar,
    and `[sources] clinvar = false` retains `disabled` precedence over `--only`."""
    data = tmp_path / "data"
    _create_clinvar(
        data,
        "GRCh38",
        [("rs9990001", "1", 1000, "G", "A", "Pathogenic", "Test", "CYP2C19", 0)],
    )
    _create_pharmgkb(data, [("rs9990001", "AG", "CYP2C19", "clopidogrel", "1A")])
    vcf = tmp_path / "sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs9990001\tG\tA\t.\tPASS\t.\tGT:GQ\t0/1:99\n",
        encoding="utf-8",
    )

    # 1. Pure --only clinpgx (ClinVar active as support dependency, omitted from findings)
    out_only = tmp_path / "only.json"
    r1 = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_only),
        ],
    )
    assert r1.exit_code == 0, r1.output
    p1 = json.loads(out_only.read_text(encoding="utf-8"))
    cv_warn1 = next(w for w in p1["report_warnings"] if w["code"] == "clinvar_skipped")
    assert (
        "Primary ClinVar findings were excluded from this report (--only)" in cv_warn1["message"]
    )
    assert "ClinVar was not used" not in cv_warn1["message"]
    assert not any(w["code"] == "source_dependency_unavailable" for w in p1["report_warnings"])

    # 2. Overlapping [sources] clinvar = false + --only clinpgx -> disabled wins
    (data / "config.toml").write_text("[sources]\nclinvar = false\n", encoding="utf-8")
    out_dis = tmp_path / "disabled_and_only.json"
    r2 = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_dis),
        ],
    )
    assert r2.exit_code == 0, r2.output
    p2 = json.loads(out_dis.read_text(encoding="utf-8"))
    by_name = {s["name"]: s for s in p2["sources"]}
    assert by_name["clinvar"]["state"] == "skipped"
    assert by_name["clinvar"]["reason"] == "disabled"
    cv_warn2 = next(w for w in p2["report_warnings"] if w["code"] == "clinvar_skipped")
    assert "ClinVar was not used" in cv_warn2["message"]
    assert any(w["code"] == "source_dependency_unavailable" for w in p2["report_warnings"])


def test_diff_aligns_mismatched_and_disjoint_only_scopes(tmp_path: Path) -> None:
    """`--diff` aligns mismatched/disjoint `--only` scopes (including v18 baselines)
    and never reports findings from omitted sources as clinical additions or removals."""
    data = tmp_path / "data"
    _create_clinvar(
        data,
        "GRCh38",
        [("rs9990001", "1", 1000, "G", "A", "Pathogenic", "Test cond", "CYP2C19", 0)],
    )
    _create_pharmgkb(data, [("rs9990001", "AG", "CYP2C19", "clopidogrel", "1A")])
    vcf = tmp_path / "sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs9990001\tG\tA\t.\tPASS\t.\tGT:GQ\t0/1:99\n",
        encoding="utf-8",
    )

    def _run_json(name: str, extra: list[str]) -> tuple[dict, str]:
        out = tmp_path / name
        res = CliRunner().invoke(
            main,
            [
                "analyze",
                str(vcf),
                "--min-magnitude",
                "0",
                "--no-update",
                "--data-dir",
                str(data),
                "--output",
                str(out),
                *extra,
            ],
        )
        assert res.exit_code == 0, res.output
        return json.loads(out.read_text(encoding="utf-8")), " ".join(res.output.split())

    # Baseline 1: --only clinvar
    _run_json("base_clinvar.json", ["--only", "clinvar"])
    # Baseline 2: --only clinpgx
    _run_json("base_clinpgx.json", ["--only", "clinpgx"])
    # Baseline 3: simulated v18 unrestricted baseline (both clinvar + clinpgx, no filters.only)
    full, _ = _run_json("base_full.json", [])
    v18 = dict(full)
    v18["schema_version"] = "18"
    v18["filters"] = {k: v for k, v in full["filters"].items() if k != "only"}
    (tmp_path / "base_v18.json").write_text(json.dumps(v18), encoding="utf-8")

    # Case A: Disjoint (--only clinvar baseline vs --only clinpgx current)
    disjoint, disjoint_out = _run_json(
        "diff_disjoint.json", ["--only", "clinpgx", "--diff", str(tmp_path / "base_clinvar.json")]
    )
    assert disjoint["diff"]["new"] == []
    assert disjoint["diff"]["removed"] == []
    assert disjoint["diff"]["changed"] == []
    assert any("disjoint assessed primary source scopes" in n for n in disjoint["diff"]["notes"])
    assert "disjoint assessed primary source scopes" in disjoint_out

    # Case B: v18 unrestricted baseline vs --only clinpgx current (ClinVar NOT reported removed)
    partial_v18, v18_out = _run_json(
        "diff_v18.json", ["--only", "clinpgx", "--diff", str(tmp_path / "base_v18.json")]
    )
    assert partial_v18["diff"]["new"] == []
    assert partial_v18["diff"]["removed"] == []
    assert partial_v18["diff"]["changed"] == []
    assert any("assessed different primary sources" in n for n in partial_v18["diff"]["notes"])
    assert "assessed different primary sources" in v18_out

    # Case C: --only clinpgx baseline vs unrestricted v19 current (ClinVar NOT reported new)
    partial_rev, rev_out = _run_json(
        "diff_rev.json", ["--diff", str(tmp_path / "base_clinpgx.json")]
    )
    assert partial_rev["diff"]["new"] == []
    assert partial_rev["diff"]["removed"] == []
    assert partial_rev["diff"]["changed"] == []
    assert any("assessed different primary sources" in n for n in partial_rev["diff"]["notes"])
    assert "assessed different primary sources" in rev_out


def test_only_fails_closed_when_cache_serves_only_other_build_and_counts_active_dbs(
    tmp_path: Path,
) -> None:
    """`--only clinvar` with GRCh38-only ClinVar on a GRCh37 VCF exits 1 with no output;
    when another source (ClinPGx) also serves GRCh37, the summary counts only 1 active DB."""
    data = tmp_path / "data"
    _create_clinvar(
        data,
        "GRCh38",
        [("rs9990001", "1", 1000, "G", "A", "Pathogenic", "Test cond", "CYP2C19", 0)],
    )
    vcf37 = tmp_path / "grch37.vcf"
    vcf37.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "1\t1000\trs9990001\tG\tA\t.\tPASS\t.\tGT:GQ\t0/1:99\n",
        encoding="utf-8",
    )
    out_fail = tmp_path / "must_not_exist.json"
    r_fail = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf37),
            "--only",
            "clinvar",
            "--build",
            "grch37",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_fail),
        ],
    )
    assert r_fail.exit_code == 1
    assert not out_fail.exists()
    assert "serve GRCh37" in r_fail.output

    # With ClinPGx installed too, an unrestricted run succeeds and reports 1 active DB (not 2).
    _create_pharmgkb(data, [("rs9990001", "AG", "CYP2C19", "clopidogrel", "1A")])
    out_ok = tmp_path / "ok.json"
    r_ok = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf37),
            "--build",
            "grch37",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_ok),
        ],
    )
    assert r_ok.exit_code == 0, r_ok.output
    assert "from 1 database(s)" in r_ok.output


def test_diff_intersects_assessed_sources_and_rejects_malformed_v19_only(tmp_path: Path) -> None:
    """When baseline assessed ClinVar and current run requests `--only clinvar,clinpgx` with
    only ClinPGx ready, ClinVar is not treated as common and baseline pathogenic findings are
    not reported as removed. Malformed v19 `filters.only` values fail closed."""
    data_full = tmp_path / "data_full"
    _create_clinvar(
        data_full,
        "GRCh38",
        [("rs9990001", "1", 1000, "G", "A", "Pathogenic", "Test cond", "CYP2C19", 0)],
    )
    _create_pharmgkb(data_full, [("rs9990001", "AG", "CYP2C19", "clopidogrel", "1A")])

    data_pgx_only = tmp_path / "data_pgx_only"
    _create_pharmgkb(data_pgx_only, [("rs9990001", "AG", "CYP2C19", "clopidogrel", "1A")])

    vcf = tmp_path / "sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs9990001\tG\tA\t.\tPASS\t.\tGT:GQ\t0/1:99\n",
        encoding="utf-8",
    )

    base_cv = tmp_path / "base_cv.json"
    r1 = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinvar",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_full),
            "--output",
            str(base_cv),
        ],
    )
    assert r1.exit_code == 0, r1.output

    # Current run requests --only clinvar,clinpgx, but ONLY ClinPGx is ready!
    curr_lost_cv = tmp_path / "curr_lost_cv.json"
    r2 = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinvar,clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_pgx_only),
            "--diff",
            str(base_cv),
            "--output",
            str(curr_lost_cv),
        ],
    )
    assert r2.exit_code == 0, r2.output
    p2 = json.loads(curr_lost_cv.read_text(encoding="utf-8"))
    assert p2["diff"]["removed"] == []
    assert p2["diff"]["new"] == []
    assert any("disjoint assessed primary source scopes" in n for n in p2["diff"]["notes"])

    # Reverse direction: baseline assessed only ClinPGx (via --only clinvar,clinpgx on
    # pgx-only dir), current run has both ClinVar + ClinPGx ready -> ClinVar NOT "new".
    curr_regained_cv = tmp_path / "curr_regained_cv.json"
    r3 = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinvar,clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_full),
            "--diff",
            str(curr_lost_cv),
            "--output",
            str(curr_regained_cv),
        ],
    )
    assert r3.exit_code == 0, r3.output
    p3 = json.loads(curr_regained_cv.read_text(encoding="utf-8"))
    assert p3["diff"]["new"] == []
    assert p3["diff"]["removed"] == []
    assert any("assessed different primary sources" in n for n in p3["diff"]["notes"])

    # Malformed v19 filters.only and sources values must fail closed during preflight
    # with a clean CLI error (never TypeError or silent unrestricted expansion).
    base_payload = json.loads(base_cv.read_text(encoding="utf-8"))
    for bad_filters in (
        None,
        {},
        "not-a-dict",
        {**base_payload["filters"], "only": "clinvar"},
        {**base_payload["filters"], "only": []},
        {**base_payload["filters"], "only": [123]},
        {**base_payload["filters"], "only": ["bogus"]},
        {**base_payload["filters"], "only": ["PHARMGKB"]},
        {**base_payload["filters"], "only": ["pharmgkb"]},
        {**base_payload["filters"], "only": ["clinvar", "clinvar"]},
    ):
        bad_path = tmp_path / "bad_v19.json"
        bad_doc = dict(base_payload)
        bad_doc["filters"] = bad_filters
        bad_path.write_text(json.dumps(bad_doc), encoding="utf-8")
        r_bad = CliRunner().invoke(
            main,
            [
                "analyze",
                str(vcf),
                "--no-update",
                "--data-dir",
                str(data_full),
                "--diff",
                str(bad_path),
            ],
        )
        assert r_bad.exit_code == 1, (bad_filters, r_bad.output)
        assert not isinstance(r_bad.exception, TypeError)

    for bad_sources in (
        "not-a-list",
        ["not-a-dict"],
        [{"name": ["clinvar"], "state": "used"}],
        [{"name": "clinvar", "state": "bogus"}],
    ):
        bad_path = tmp_path / "bad_v19_sources.json"
        bad_doc = dict(base_payload)
        bad_doc["sources"] = bad_sources
        bad_path.write_text(json.dumps(bad_doc), encoding="utf-8")
        r_bad = CliRunner().invoke(
            main,
            [
                "analyze",
                str(vcf),
                "--no-update",
                "--data-dir",
                str(data_full),
                "--diff",
                str(bad_path),
            ],
        )
        assert r_bad.exit_code == 1, (bad_sources, r_bad.output)
        assert not isinstance(r_bad.exception, TypeError)

    # Historical v1 baseline listing only ClinVar in annotators[]
    # compared against --only clinpgx must NOT report ClinPGx as "new".
    v1_base = tmp_path / "v1_clinvar_only.json"
    v1_base.write_text(
        json.dumps(
            {
                "schema_version": "1",
                "generated_at": "2025-01-01T00:00:00+00:00",
                "annotators": [{"name": "clinvar", "version": "2025-01-01"}],
                "annotations": [
                    {
                        "source": "clinvar",
                        "rsid": "rs8880001",
                        "significance": "clinvar_pathogenic",
                        "magnitude": 5.0,
                        "chromosome": "1",
                        "position": 5000,
                        "ref": "G",
                        "alt": "A",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    out_v1 = tmp_path / "diff_v1_pgx.json"
    r_v1 = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_full),
            "--diff",
            str(v1_base),
            "--output",
            str(out_v1),
        ],
    )
    assert r_v1.exit_code == 0, r_v1.output
    p_v1 = json.loads(out_v1.read_text(encoding="utf-8"))
    assert p_v1["diff"]["new"] == []
    assert p_v1["diff"]["removed"] == []
    assert any("disjoint assessed primary source scopes" in n for n in p_v1["diff"]["notes"])

    # v19 baseline marking pharmgkb as ready_not_used (never queried)
    # compared against --only clinpgx must NOT fabricate a "new" ClinPGx finding.
    rnu_base = tmp_path / "v19_ready_not_used.json"
    rnu_doc = dict(base_payload)
    rnu_doc["sources"] = [
        {"name": "clinvar", "display_name": "ClinVar", "state": "used", "reason": None},
        {"name": "pharmgkb", "display_name": "ClinPGx", "state": "ready_not_used", "reason": None},
    ]
    rnu_base.write_text(json.dumps(rnu_doc), encoding="utf-8")
    out_rnu = tmp_path / "diff_rnu.json"
    r_rnu = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_full),
            "--diff",
            str(rnu_base),
            "--output",
            str(out_rnu),
        ],
    )
    assert r_rnu.exit_code == 0, r_rnu.output
    p_rnu = json.loads(out_rnu.read_text(encoding="utf-8"))
    assert p_rnu["diff"]["new"] == []
    assert p_rnu["diff"]["removed"] == []
    assert any("disjoint assessed primary source scopes" in n for n in p_rnu["diff"]["notes"])

    # Equal declared scopes (--only clinpgx vs --only clinpgx) still
    # filter BOTH annotation lists by assessed intersection so an inconsistent skipped
    # ClinVar row in the baseline never leaks through as "1 removed".
    eq_base = tmp_path / "v19_equal_scope_inconsistent.json"
    eq_doc = {
        "schema_version": "19",
        "generated_at": "2026-01-01T00:00:00+00:00",
        "input": {"build": "GRCh38"},
        "filters": {"only": ["clinpgx"]},
        "sources": [
            {
                "name": "clinvar",
                "display_name": "ClinVar",
                "state": "skipped",
                "reason": "excluded",
            },
            {"name": "pharmgkb", "display_name": "ClinPGx", "state": "used", "reason": None},
        ],
        "annotations": [
            {
                "source": "clinvar",
                "rsid": "rs8880001",
                "significance": "clinvar_pathogenic",
                "magnitude": 5.0,
                "chromosome": "1",
                "position": 5000,
                "ref": "G",
                "alt": "A",
            }
        ],
    }
    eq_base.write_text(json.dumps(eq_doc), encoding="utf-8")
    out_eq = tmp_path / "diff_eq.json"
    r_eq = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_full),
            "--diff",
            str(eq_base),
            "--output",
            str(out_eq),
        ],
    )
    assert r_eq.exit_code == 0, r_eq.output
    p_eq = json.loads(out_eq.read_text(encoding="utf-8"))
    assert p_eq["diff"]["removed"] == []

    # Minimal legacy baseline without sources[] or annotators[] discloses
    # the baseline provenance gap explicitly in diff.notes.
    bare_base = tmp_path / "v1_bare.json"
    bare_base.write_text(
        json.dumps(
            {
                "schema_version": "1",
                "generated_at": "2025-01-01T00:00:00+00:00",
                "annotations": [],
            }
        ),
        encoding="utf-8",
    )
    out_bare = tmp_path / "diff_bare.json"
    r_bare = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_full),
            "--diff",
            str(bare_base),
            "--output",
            str(out_bare),
        ],
    )
    assert r_bare.exit_code == 0, r_bare.output
    p_bare = json.loads(out_bare.read_text(encoding="utf-8"))
    assert any(
        "does not record which primary sources were assessed" in n for n in p_bare["diff"]["notes"]
    )

    # v19 baseline with filters.only=["clinpgx"], empty annotators[], and either
    # empty sources[] or only non-primary sources (gnomAD) must NOT promote filters.only into
    # proof of assessment; must disclose the comparison gap and emit 0 fabricated "new" rows.
    for tag, src_list in (
        ("empty_sources", []),
        ("gnomad_only", [{"name": "gnomad", "display_name": "gnomAD", "state": "used"}]),
    ):
        missing_prov = tmp_path / f"v19_{tag}.json"
        missing_prov.write_text(
            json.dumps(
                {
                    "schema_version": "19",
                    "generated_at": "2026-01-01T00:00:00+00:00",
                    "input": {"build": "GRCh38"},
                    "filters": {"only": ["clinpgx"]},
                    "annotators": [],
                    "sources": src_list,
                    "annotations": [],
                }
            ),
            encoding="utf-8",
        )
        out_mp = tmp_path / f"diff_{tag}.json"
        r_mp = CliRunner().invoke(
            main,
            [
                "analyze",
                str(vcf),
                "--only",
                "clinpgx",
                "--min-magnitude",
                "0",
                "--no-update",
                "--data-dir",
                str(data_full),
                "--diff",
                str(missing_prov),
                "--output",
                str(out_mp),
            ],
        )
        assert r_mp.exit_code == 0, r_mp.output
        p_mp = json.loads(out_mp.read_text(encoding="utf-8"))
        assert p_mp["diff"]["new"] == [], (tag, p_mp["diff"])
        assert p_mp["diff"]["removed"] == [], (tag, p_mp["diff"])
        assert any(
            "does not record any assessed primary sources" in n for n in p_mp["diff"]["notes"]
        )

    # Legacy v18 baseline with explicit filters.only=["clinvar"] and empty
    # provenance compared against --only clinpgx preserves filters.only as an upper bound ->
    # 0 fabricated "new" findings + disjoint scope disclosure.
    v18_only_cv = tmp_path / "v18_only_clinvar.json"
    v18_only_cv.write_text(
        json.dumps(
            {
                "schema_version": "18",
                "generated_at": "2025-12-01T00:00:00+00:00",
                "input": {"build": "GRCh38"},
                "filters": {"only": ["clinvar"]},
                "sources": [],
                "annotators": [],
                "annotations": [],
            }
        ),
        encoding="utf-8",
    )
    out_v18_only = tmp_path / "diff_v18_only_cv.json"
    r_v18_only = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_full),
            "--diff",
            str(v18_only_cv),
            "--output",
            str(out_v18_only),
        ],
    )
    assert r_v18_only.exit_code == 0, r_v18_only.output
    p_v18_only = json.loads(out_v18_only.read_text(encoding="utf-8"))
    assert p_v18_only["diff"]["new"] == []
    assert p_v18_only["diff"]["removed"] == []
    assert any("disjoint primary source scopes" in n for n in p_v18_only["diff"]["notes"])

    # Pre-v19 baselines with an explicit empty or unrecognized filters.only list stay bound to
    # an empty upper bound (frozenset()) instead of widening to unrestricted scope, and format
    # the empty baseline scope as "(none)" rather than "()".
    for tag, legacy_only in (("empty", []), ("unknown", ["unknown"])):
        v18_empty_only = tmp_path / f"v18_only_{tag}.json"
        v18_empty_only.write_text(
            json.dumps(
                {
                    "schema_version": "18",
                    "generated_at": "2025-12-01T00:00:00+00:00",
                    "input": {"build": "GRCh38"},
                    "filters": {"only": legacy_only},
                    "sources": [],
                    "annotators": [],
                    "annotations": [],
                }
            ),
            encoding="utf-8",
        )
        out_empty_only = tmp_path / f"diff_v18_only_{tag}.json"
        r_empty_only = CliRunner().invoke(
            main,
            [
                "analyze",
                str(vcf),
                "--only",
                "clinpgx",
                "--min-magnitude",
                "0",
                "--no-update",
                "--data-dir",
                str(data_full),
                "--diff",
                str(v18_empty_only),
                "--output",
                str(out_empty_only),
            ],
        )
        assert r_empty_only.exit_code == 0, r_empty_only.output
        p_empty_only = json.loads(out_empty_only.read_text(encoding="utf-8"))
        assert p_empty_only["diff"]["new"] == [], (tag, p_empty_only["diff"])
        assert p_empty_only["diff"]["removed"] == [], (tag, p_empty_only["diff"])
        assert any(
            "filters.only (none)" in n and "disjoint primary source scopes" in n
            for n in p_empty_only["diff"]["notes"]
        ), (tag, p_empty_only["diff"]["notes"])


def test_legacy_full_four_source_only_diff_note_falls_back_to_provenance_warning(
    tmp_path: Path,
    mock_mhg_path: Path,
    all_annotators_data_dir: Path,
) -> None:
    """When a legacy baseline without provenance specifies all four primary sources in
    filters.only and the current run assesses all four, diff notes must never print an empty
    `uncompared source(s) ()` clause and must emit the provenance-gap warning instead."""
    import shutil

    data_all4 = tmp_path / "data_all4"
    shutil.copytree(all_annotators_data_dir, data_all4)
    _create_snpedia(data_all4, [("rs429358", "C", "T", 3.0, "Bad", "Synthetic", "APOE")])

    v18_all_four = tmp_path / "v18_all_four.json"
    v18_all_four.write_text(
        json.dumps(
            {
                "schema_version": "18",
                "generated_at": "2025-12-01T00:00:00+00:00",
                "input": {"build": "GRCh37"},
                "filters": {"only": ["clinvar", "clinpgx", "gwas", "snpedia"]},
                "sources": [],
                "annotators": [],
                "annotations": [],
            }
        ),
        encoding="utf-8",
    )
    out_all_four = tmp_path / "diff_v18_all_four.json"
    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(mock_mhg_path),
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data_all4),
            "--diff",
            str(v18_all_four),
            "--output",
            str(out_all_four),
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(out_all_four.read_text(encoding="utf-8"))
    notes = payload["diff"]["notes"]
    assert all("uncompared source(s) ()" not in n for n in notes), notes
    assert any("does not record which primary sources were assessed" in n for n in notes), notes


def test_cross_build_fallback_ignores_other_chrom_normal_allele_and_invalidates_on_close(
    tmp_path: Path,
) -> None:
    """(a) An other-build C>C normal-allele row on chr2 (or at the mapped chr1 locus with
    normal_allele=1) must NEVER suppress a chr1 F5 rs6025 T/T ClinPGx finding;
    (b) closing ClinVar and retiring the ready build invalidates memoized fallback answers."""
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.pharmgkb import PharmGKBAnnotator
    from allelix.annotators.reference_fallback import ReferenceCarriedFallback
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.models import Variant

    data = tmp_path / "data"
    # rs6025 on chr1: GRCh37 REF=T (variant), GRCh38 REF=C (normal).
    _create_identity(data, [("rs6025", "1", 169519049, "T", "C", 169549811, "C", "T", 0)])
    # GRCh37 ClinVar is outdated (retired); GRCh38 ClinVar has ONLY an unrelated chr2 C>C
    # normal-allele row AND a chr1 mapped C>C normal_allele=1 row.
    _create_clinvar(
        data,
        "GRCh37",
        [("rs6025", "1", 169519049, "T", "T", "Pathogenic", "F5 Leiden", "F5", 0)],
    )
    conn37 = sqlite3.connect(data / clinvar_db_filename("GRCh37"))
    conn37.execute("UPDATE database_versions SET local_version_tag = 'iv:4'")
    conn37.commit()
    conn37.close()
    _create_clinvar(
        data,
        "GRCh38",
        [
            ("rs6025", "2", 999999, "C", "C", "Benign", "Other chrom C>C", "F5", 0),
            ("rs6025", "1", 169549811, "C", "C", "Benign", "Normal allele", "F5", 1),
        ],
    )
    _create_pharmgkb(data, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])

    call = Variant("rs6025", "1", 169519049, "T", "T", build="GRCh37", ref="T")
    with (
        ClinVarAnnotator(data) as cv,
        RsidIdentityAnnotator(data) as ident,
        GnomadAnnotator(data) as gnomad,
    ):
        fb = ReferenceCarriedFallback(cv, ident, gnomad)
        assert fb.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        with PharmGKBAnnotator(
            data,
            clinvar_ref_provider=fb.reference_at,
            normal_allele_provider=fb.normal_allele_for,
            reference_prefetch=fb.prefetch,
        ) as pgx:
            hits = list(pgx.batch_annotate([call]))
            assert [(h.rsid, h.genotype_match) for h in hits] == [("rs6025", "TT")]

    # Part (b): reuse the same ReferenceCarriedFallback after closing ClinVar and retiring GRCh38.
    data2 = tmp_path / "data2"
    _create_identity(data2, [("rs6025", "1", 169519049, "T", "C", 169549811, "C", "T", 0)])
    # GRCh38 holds a reference-carried variant C>C (normal_allele=0) so GRCh37 REF=T is normal.
    _create_clinvar(
        data2,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "C", "Pathogenic", "Ref-carried", "F5", 0)],
    )
    _create_pharmgkb(data2, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])

    with (
        ClinVarAnnotator(data2) as cv2,
        RsidIdentityAnnotator(data2) as ident2,
        GnomadAnnotator(data2) as gnomad2,
    ):
        fb2 = ReferenceCarriedFallback(cv2, ident2, gnomad2)
        # While GRCh38 is current, T is inferred normal -> TT suppressed.
        assert fb2.reference_at("rs6025", "GRCh37", ("1", 169519049)) == "T"
        # Close owner and retire GRCh38 cache; reusing fb2 must invalidate cached "T"!
        cv2.close()
        conn38 = sqlite3.connect(data2 / clinvar_db_filename("GRCh38"))
        conn38.execute("UPDATE database_versions SET local_version_tag = 'iv:4'")
        conn38.commit()
        conn38.close()
        assert fb2.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        with PharmGKBAnnotator(
            data2,
            clinvar_ref_provider=fb2.reference_at,
            normal_allele_provider=fb2.normal_allele_for,
            reference_prefetch=fb2.prefetch,
        ) as pgx2:
            hits2 = list(pgx2.batch_annotate([call]))
            assert [(h.rsid, h.genotype_match) for h in hits2] == [("rs6025", "TT")]
        assert fb2.normal_allele_for("rs6025", "GRCh37", None) is None

    # Part (c): Contradictory other-build ClinVar rows (both C>T and C>C with normal_allele=0)
    # must abstain rather than arbitrarily suppress.
    data3 = tmp_path / "data3"
    _create_identity(data3, [("rs6025", "1", 169519049, "T", "C", 169549811, "C", "T", 0)])
    _create_clinvar(
        data3,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0),
            ("rs6025", "1", 169549811, "C", "C", "Pathogenic", "Conflicting C>C", "F5", 0),
        ],
    )
    with (
        ClinVarAnnotator(data3) as cv3,
        RsidIdentityAnnotator(data3) as ident3,
        GnomadAnnotator(data3) as gnomad3,
    ):
        fb3 = ReferenceCarriedFallback(cv3, ident3, gnomad3)
        assert fb3.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None


def test_only_clinpgx_reconstructs_rsidless_reference_carried_call_parity(tmp_path: Path) -> None:
    """An rsID-less GRCh37 VCF with both ClinVar builds + ClinPGx ready and NO
    rsid_identity cache emits identical rs6025 T/T ClinPGx Level 1A findings (mag 9.0)
    under both unrestricted `analyze` and `analyze --only clinpgx`."""
    data = tmp_path / "data"
    # Both ClinVar builds ready; NO rsid_identity cache.
    # GRCh37 F5 rs6025 has REF=T == ALT=T (reference-carried pathogenic variant);
    # GRCh38 has C>T so ClinVar knows C is the normal allele.
    _create_clinvar(
        data,
        "GRCh37",
        [("rs6025", "1", 169519049, "T", "T", "Pathogenic", "Factor V Leiden", "F5", 0)],
    )
    _create_clinvar(
        data,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Factor V Leiden", "F5", 0)],
    )
    _create_pharmgkb(data, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])

    vcf = tmp_path / "rsidless_grch37.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "1\t169519049\t.\tT\t.\t50\tPASS\t.\tGT:GQ\t0/0:40\n",
        encoding="utf-8",
    )

    out_full = tmp_path / "full.json"
    out_only = tmp_path / "only.json"
    runner = CliRunner()
    res_full = runner.invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_full),
        ],
    )
    assert res_full.exit_code == 0, res_full.output
    res_only = runner.invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--only",
            "clinpgx",
            "--min-magnitude",
            "0",
            "--no-update",
            "--data-dir",
            str(data),
            "--output",
            str(out_only),
        ],
    )
    assert res_only.exit_code == 0, res_only.output

    pgx_full = [
        (a["rsid"], a["genotype_match"], a["significance"], a["magnitude"])
        for a in json.loads(out_full.read_text(encoding="utf-8"))["annotations"]
        if a["source"] == "pharmgkb"
    ]
    pgx_only = [
        (a["rsid"], a["genotype_match"], a["significance"], a["magnitude"])
        for a in json.loads(out_only.read_text(encoding="utf-8"))["annotations"]
        if a["source"] == "pharmgkb"
    ]
    assert pgx_full == [("rs6025", "TT", "pharmgkb_loe_1a", 9.0)]
    assert pgx_only == pgx_full


def test_cross_build_fallback_abstains_on_triallelic_normal_allele_and_invalidates_without_close(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tri-allelic normal_allele=1 veto and close-free cache invalidation:
    (a) With a strand-resolved tri-allelic identity mapping (one row per ALT,
        same_strand is True), co-located C>G normal_allele=1 rows veto suppression
        whether their ClinVar rsid matches ('rs6025'), is empty (''), or differs ('rs9999');
    (b) ClinVar cache_generation() NEVER opens/closes a separate FD (preserving live POSIX
        SQLite read locks), initializes lazily (never touching files during __init__),
        invalidates fallback answers on disk replacement without close(), and immediately
        synchronizes ReferenceCarriedFallback.abstentions()."""
    import builtins
    import shutil

    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.pharmgkb import PharmGKBAnnotator
    from allelix.annotators.reference_fallback import ReferenceCarriedFallback
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.models import Variant

    tri_identity_rows = [
        ("rs6025", "1", 169519049, "T", "C", 169549811, "C", "T", 0),
        ("rs6025", "1", 169519049, "T", "G", 169549811, "C", "G", 0),
    ]
    call = Variant("rs6025", "1", 169519049, "T", "T", build="GRCh37", ref="T")

    # Part (a): Tri-allelic C>C (normal_allele=0) + co-located C>G (normal_allele=1)
    # with matching rsid, empty rsid "", and alternate rsid "rs9999".
    for idx, normal_rsid in enumerate(("rs6025", "", "rs9999")):
        data_tri = tmp_path / f"tri_{idx}"
        _create_identity(data_tri, tri_identity_rows)
        _create_clinvar(
            data_tri,
            "GRCh38",
            [
                ("rs6025", "1", 169549811, "C", "C", "Pathogenic", "Ref-carried", "F5", 0),
                (normal_rsid, "1", 169549811, "C", "G", "Benign", "Explicit normal G", "F5", 1),
            ],
        )
        _create_pharmgkb(data_tri, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])
        with (
            ClinVarAnnotator(data_tri) as cv_tri,
            RsidIdentityAnnotator(data_tri) as ident_tri,
            GnomadAnnotator(data_tri) as gnomad_tri,
        ):
            # Explicitly prove strand resolution succeeded (did not abstain before reconciliation).
            site_info = ident_tri.reference_differing_sites()["rs6025"]
            assert site_info[5] is True, f"Expected resolved same_strand=True, got {site_info}"
            fb_tri = ReferenceCarriedFallback(cv_tri, ident_tri, gnomad_tri)
            assert fb_tri.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
            assert fb_tri.abstentions() == 1
            with PharmGKBAnnotator(
                data_tri,
                clinvar_ref_provider=fb_tri.reference_at,
                normal_allele_provider=fb_tri.normal_allele_for,
                reference_prefetch=fb_tri.prefetch,
            ) as pgx_tri:
                hits_tri = list(pgx_tri.batch_annotate([call]))
                assert [(h.rsid, h.genotype_match) for h in hits_tri] == [("rs6025", "TT")]

    # Symmetric case: C>T (normal_allele=0) + co-located C>G (normal_allele=1, rsid="") abstains.
    data_sym = tmp_path / "sym"
    _create_identity(data_sym, tri_identity_rows)
    _create_clinvar(
        data_sym,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0),
            ("", "1", 169549811, "C", "G", "Benign", "Explicit normal G", "F5", 1),
        ],
    )
    with (
        ClinVarAnnotator(data_sym) as cv_sym,
        RsidIdentityAnnotator(data_sym) as ident_sym,
        GnomadAnnotator(data_sym) as gnomad_sym,
    ):
        assert ident_sym.reference_differing_sites()["rs6025"][5] is True
        fb_sym = ReferenceCarriedFallback(cv_sym, ident_sym, gnomad_sym)
        assert fb_sym.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None

    # Part (b): Lazy init (no file opens during __init__), POSIX read-lock safety during
    # cache_generation(), disk replacement invalidation without close(), and abstentions() sync.
    data_live = tmp_path / "live"
    _create_identity(data_live, [("rs6025", "1", 169519049, "T", "C", 169549811, "C", "T", 0)])
    _create_clinvar(
        data_live,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0)],
    )
    _create_pharmgkb(data_live, [("rs6025", "CC", "F5", "hormonal contraceptives", "1A")])

    # Lazy init: constructing ClinVarAnnotator must NOT open any ClinVar DB file.
    real_open = builtins.open
    opened_paths: list[str] = []

    def tracking_open(file, *args, **kwargs):
        opened_paths.append(str(file))
        return real_open(file, *args, **kwargs)

    monkeypatch.setattr(builtins, "open", tracking_open)
    cv_lazy = ClinVarAnnotator(data_live)
    assert not any("clinvar" in p for p in opened_paths)
    cv_lazy.close()
    monkeypatch.setattr(builtins, "open", real_open)

    # Stage a separate retired-tag GRCh38 SQLite file to swap onto disk.
    retired_dir = tmp_path / "retired_stage"
    _create_clinvar(
        retired_dir,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0)],
    )
    retired_db = retired_dir / clinvar_db_filename("GRCh38")
    rconn = sqlite3.connect(retired_db)
    rconn.execute("UPDATE database_versions SET local_version_tag = 'iv:4'")
    rconn.commit()
    rconn.close()

    call_cc = Variant("rs6025", "1", 169519049, "C", "C", build="GRCh37", ref="T")
    with (
        ClinVarAnnotator(data_live) as cv_live,
        RsidIdentityAnnotator(data_live) as ident_live,
        GnomadAnnotator(data_live) as gnomad_live,
    ):
        fb_live = ReferenceCarriedFallback(cv_live, ident_live, gnomad_live)
        assert fb_live.reference_at("rs6025", "GRCh37", ("1", 169519049)) == "C"
        # Verify POSIX read lock survives 5 cache_generation() calls (no separate FD opened/closed)
        # by testing lock contention from a SEPARATE OS subprocess!
        import subprocess
        import sys

        ro_conn = cv_live._connection("GRCh38")
        assert ro_conn is not None
        ro_conn.execute("BEGIN DEFERRED")
        ro_conn.execute("SELECT COUNT(*) FROM clinvar_variants").fetchone()
        opened_paths.clear()
        monkeypatch.setattr(builtins, "open", tracking_open)
        for _ in range(5):
            _ = cv_live.cache_generation()
        monkeypatch.setattr(builtins, "open", real_open)
        assert not any("clinvar" in p for p in opened_paths)
        child = subprocess.run(
            [
                sys.executable,
                "-c",
                "import sqlite3, sys\n"
                "c = sqlite3.connect(sys.argv[1], timeout=0.0)\n"
                "try:\n"
                "    c.execute('BEGIN EXCLUSIVE')\n"
                "    sys.exit(2)\n"
                "except sqlite3.OperationalError as e:\n"
                "    assert 'locked' in str(e).lower(), str(e)\n"
                "    sys.exit(0)\n"
                "finally:\n"
                "    c.close()\n",
                str(data_live / clinvar_db_filename("GRCh38")),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert child.returncode == 0, (child.returncode, child.stdout, child.stderr)
        ro_conn.execute("COMMIT")

        # Replace cache on disk WITHOUT calling cv_live.close()!
        shutil.copyfile(retired_db, data_live / clinvar_db_filename("GRCh38"))
        # Immediately invalidated: fallback returns None, abstentions() == 1, ClinPGx emits CC.
        assert fb_live.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        assert fb_live.abstentions() == 1
        with PharmGKBAnnotator(
            data_live,
            clinvar_ref_provider=fb_live.reference_at,
            normal_allele_provider=fb_live.normal_allele_for,
            reference_prefetch=fb_live.prefetch,
        ) as pgx_live:
            hits_live = list(pgx_live.batch_annotate([call_cc]))
            assert [(h.rsid, h.genotype_match) for h in hits_live] == [("rs6025", "CC")]
        # Restore a ready cache on disk: abstentions() immediately resets to 0 without prefetch()!
        _create_clinvar(
            tmp_path / "restored_stage",
            "GRCh38",
            [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0)],
        )
        shutil.copyfile(
            tmp_path / "restored_stage" / clinvar_db_filename("GRCh38"),
            data_live / clinvar_db_filename("GRCh38"),
        )
        assert fb_live.abstentions() == 0


def test_fallback_foreign_rsid_no_suppression_hard_abstain_with_gnomad_and_pre_swap(
    tmp_path: Path,
) -> None:
    """Foreign rsID isolation, ClinVar-over-gnomAD hard-abstention, and pre-fallback swap:
    1. Foreign rsID row (rs9999 C>C normal_allele=0) alongside rs6025 C>G (normal_allele=0)
       at a strand-resolved tri-allelic site NEVER positively authorizes suppression for rs6025.
    2. Explicit normal_allele=1 conflict (rsid='', 'rs9999', or 'rs6025') hard-abstains even
       when a ready gnomAD cache has T=0.80, G=0.05 (never delegates a ClinVar conflict to gnomAD).
    3. Warming ClinVarAnnotator via reference_at() then swapping the pathname to a retired cache
       BEFORE the first ReferenceCarriedFallback lookup immediately invalidates on first access."""
    import os

    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.pharmgkb import PharmGKBAnnotator
    from allelix.annotators.reference_fallback import ReferenceCarriedFallback
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases._versions import GNOMAD_SCHEMA_VERSION
    from allelix.databases.gnomad_loader import GNOMAD_DB_FILENAME
    from allelix.databases.schema import GNOMAD_SCHEMA
    from allelix.models import Variant

    def _create_gnomad(data_dir: Path, rows: list[tuple[str, int, str, str, str, float]]) -> None:
        data_dir.mkdir(parents=True, exist_ok=True)
        conn = sqlite3.connect(data_dir / GNOMAD_DB_FILENAME)
        for stmt in GNOMAD_SCHEMA.split(";"):
            s = stmt.strip()
            if s:
                conn.execute(s)
        conn.executemany(
            "INSERT INTO gnomad_frequencies (chrom, pos, ref, alt, rsid, af) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            rows,
        )
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                "gnomad",
                "test://mock",
                "4.1",
                "2026-01-01T00:00:00Z",
                len(rows),
                f"sv:{GNOMAD_SCHEMA_VERSION}",
            ),
        )
        conn.commit()
        conn.close()

    tri_identity = [
        ("rs6025", "1", 169519049, "T", "C", 169549811, "C", "T", 0),
        ("rs6025", "1", 169519049, "T", "G", 169549811, "C", "G", 0),
    ]
    call_tt = Variant("rs6025", "1", 169519049, "T", "T", build="GRCh37", ref="T")

    # (1) Foreign rsID C>C (normal_allele=0) must NOT positively authorize suppression for rs6025.
    d1 = tmp_path / "r5_foreign_rsid"
    _create_identity(d1, tri_identity)
    _create_clinvar(
        d1,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "G", "Pathogenic", "rs6025 C>G", "F5", 0),
            ("rs9999", "1", 169549811, "C", "C", "Pathogenic", "foreign C>C", "F5", 0),
        ],
    )
    _create_pharmgkb(d1, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])
    with (
        ClinVarAnnotator(d1) as cv1,
        RsidIdentityAnnotator(d1) as ident1,
        GnomadAnnotator(d1) as gn1,
    ):
        assert ident1.reference_differing_sites()["rs6025"][5] is True
        fb1 = ReferenceCarriedFallback(cv1, ident1, gn1)
        assert fb1.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        with PharmGKBAnnotator(
            d1,
            clinvar_ref_provider=fb1.reference_at,
            normal_allele_provider=fb1.normal_allele_for,
            reference_prefetch=fb1.prefetch,
        ) as pgx1:
            hits1 = list(pgx1.batch_annotate([call_tt]))
            assert [(h.rsid, h.genotype_match, h.magnitude) for h in hits1] == [
                ("rs6025", "TT", 9.0)
            ]

    # (2) Explicit normal_allele=1 conflict hard-abstains even with gnomAD T=0.80, G=0.05.
    for idx, norm_rsid in enumerate(("", "rs9999", "rs6025")):
        d2 = tmp_path / f"r5_gnomad_conflict_{idx}"
        _create_identity(d2, tri_identity)
        _create_clinvar(
            d2,
            "GRCh38",
            [
                ("rs6025", "1", 169549811, "C", "C", "Pathogenic", "Ref-carried", "F5", 0),
                (norm_rsid, "1", 169549811, "C", "G", "Benign", "Explicit normal G", "F5", 1),
            ],
        )
        _create_gnomad(
            d2,
            [
                ("1", 169549811, "C", "T", "rs6025", 0.80),
                ("1", 169549811, "C", "G", "rs6025", 0.05),
            ],
        )
        _create_pharmgkb(d2, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])
        with (
            ClinVarAnnotator(d2) as cv2,
            RsidIdentityAnnotator(d2) as ident2,
            GnomadAnnotator(d2) as gn2,
        ):
            assert gn2.is_ready() is True
            fb2 = ReferenceCarriedFallback(cv2, ident2, gn2)
            assert fb2.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
            assert fb2.abstentions() == 1
            with PharmGKBAnnotator(
                d2,
                clinvar_ref_provider=fb2.reference_at,
                normal_allele_provider=fb2.normal_allele_for,
                reference_prefetch=fb2.prefetch,
            ) as pgx2:
                hits2 = list(pgx2.batch_annotate([call_tt]))
                assert [(h.rsid, h.genotype_match) for h in hits2] == [("rs6025", "TT")]

    # (3) Warm ClinVarAnnotator via reference_at(), then atomically swap pathname to retired cache
    # BEFORE constructing ReferenceCarriedFallback: first fallback lookup immediately returns None
    # and reads_build("GRCh38") returns False without needing close().
    d3 = tmp_path / "r5_warm_then_swap"
    _create_identity(d3, [("rs6025", "1", 169519049, "T", "C", 169549811, "C", "T", 0)])
    _create_clinvar(
        d3,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0)],
    )
    retired_stage = tmp_path / "r5_retired_stage"
    _create_clinvar(
        retired_stage,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0)],
    )
    ret_path = retired_stage / clinvar_db_filename("GRCh38")
    rconn = sqlite3.connect(ret_path)
    rconn.execute("UPDATE database_versions SET local_version_tag = 'iv:4'")
    rconn.commit()
    rconn.close()

    with (
        ClinVarAnnotator(d3) as cv3,
        RsidIdentityAnnotator(d3) as ident3,
        GnomadAnnotator(d3) as gn3,
    ):
        # Warm owner directly BEFORE any fallback exists.
        assert cv3.reference_at("rs6025", "GRCh38", ("1", 169549811)) == "C"
        # Swap pathname atomically (new inode, retired tag) WITHOUT calling cv3.close()!
        os.replace(ret_path, d3 / clinvar_db_filename("GRCh38"))
        # First ReferenceCarriedFallback lookup immediately sees retired cache!
        fb3 = ReferenceCarriedFallback(cv3, ident3, gn3)
        assert fb3.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        assert cv3.reads_build("GRCh38") is False

    # (4) Co-located ClinVar variant alleles veto gnomAD major-allele nominations:
    # (a) foreign rs9999 C>T (normal_allele=0) vetoes gnomAD T=0.80 -> rs6025 T/T preserved;
    # (b) matching rs6025 C>G (normal_allele=0) vetoes gnomAD G=0.80 -> rs6025 G/G preserved.
    d4a = tmp_path / "gnomad_veto_foreign_ct"
    _create_identity(d4a, tri_identity)
    _create_clinvar(
        d4a,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "G", "Pathogenic", "rs6025 C>G", "F5", 0),
            ("rs9999", "1", 169549811, "C", "T", "Pathogenic", "foreign C>T", "F5", 0),
        ],
    )
    _create_gnomad(
        d4a,
        [
            ("1", 169549811, "C", "T", "rs6025", 0.80),
            ("1", 169549811, "C", "G", "rs6025", 0.05),
        ],
    )
    _create_pharmgkb(d4a, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])
    with (
        ClinVarAnnotator(d4a) as cv4a,
        RsidIdentityAnnotator(d4a) as ident4a,
        GnomadAnnotator(d4a) as gn4a,
    ):
        fb4a = ReferenceCarriedFallback(cv4a, ident4a, gn4a)
        assert fb4a.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        assert fb4a.abstentions() == 1
        with PharmGKBAnnotator(
            d4a,
            clinvar_ref_provider=fb4a.reference_at,
            normal_allele_provider=fb4a.normal_allele_for,
            reference_prefetch=fb4a.prefetch,
        ) as pgx4a:
            hits4a = list(pgx4a.batch_annotate([call_tt]))
            assert [(h.rsid, h.genotype_match, h.magnitude) for h in hits4a] == [
                ("rs6025", "TT", 9.0)
            ]

    d4b = tmp_path / "gnomad_veto_matching_cg"
    _create_identity(d4b, tri_identity)
    _create_clinvar(
        d4b,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "G", "Pathogenic", "rs6025 C>G", "F5", 0)],
    )
    _create_gnomad(
        d4b,
        [
            ("1", 169549811, "C", "G", "rs6025", 0.80),
            ("1", 169549811, "C", "T", "rs6025", 0.05),
        ],
    )
    _create_pharmgkb(d4b, [("rs6025", "GG", "F5", "hormonal contraceptives", "1A")])
    call_gg = Variant("rs6025", "1", 169519049, "G", "G", build="GRCh37", ref="T")
    with (
        ClinVarAnnotator(d4b) as cv4b,
        RsidIdentityAnnotator(d4b) as ident4b,
        GnomadAnnotator(d4b) as gn4b,
    ):
        fb4b = ReferenceCarriedFallback(cv4b, ident4b, gn4b)
        assert fb4b.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        assert fb4b.abstentions() == 1
        with PharmGKBAnnotator(
            d4b,
            clinvar_ref_provider=fb4b.reference_at,
            normal_allele_provider=fb4b.normal_allele_for,
            reference_prefetch=fb4b.prefetch,
        ) as pgx4b:
            hits4b = list(pgx4b.batch_annotate([call_gg]))
            assert [(h.rsid, h.genotype_match) for h in hits4b] == [("rs6025", "GG")]

    # (5) Strand-inverted equal-reference site (same_strand=False: GRCh37 T == GRCh38 A,
    # GRCh37 C == GRCh38 G): GRCh38 ClinVar A>A (0) + A>G (1) vetoes gnomAD A=0.80 -> T/T emitted.
    d5 = tmp_path / "gnomad_veto_strand_inverted"
    _create_identity(
        d5,
        [("rs6025", "1", 169519049, "T", "C", 169549811, "A", "G", 0)],
    )
    _create_clinvar(
        d5,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "A", "A", "Pathogenic", "Ref-carried A", "F5", 0),
            ("rs6025", "1", 169549811, "A", "G", "Benign", "Explicit normal G", "F5", 1),
        ],
    )
    _create_gnomad(
        d5,
        [("1", 169549811, "A", "G", "rs6025", 0.20)],  # GRCh38 REF A has AF = 0.80
    )
    _create_pharmgkb(d5, [("rs6025", "TT", "F5", "hormonal contraceptives", "1A")])
    with (
        ClinVarAnnotator(d5) as cv5,
        RsidIdentityAnnotator(d5) as ident5,
        GnomadAnnotator(d5) as gn5,
    ):
        assert ident5.reference_differing_sites()["rs6025"][5] is False
        fb5 = ReferenceCarriedFallback(cv5, ident5, gn5)
        assert fb5.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        assert fb5.abstentions() == 1
        with PharmGKBAnnotator(
            d5,
            clinvar_ref_provider=fb5.reference_at,
            normal_allele_provider=fb5.normal_allele_for,
            reference_prefetch=fb5.prefetch,
        ) as pgx5:
            hits5 = list(pgx5.batch_annotate([call_tt]))
            assert [(h.rsid, h.genotype_match) for h in hits5] == [("rs6025", "TT")]

    # (6) Warming plp_phase_candidate_loci() via an ADR-0071 .keys sidecar captures the lazy
    # backing snapshot, so an atomic cache swap before cache_generation() invalidates the stale
    # sidecar immediately without close().
    d6 = tmp_path / "sidecar_warm_then_swap"
    _create_clinvar(
        d6,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0)],
    )
    with ClinVarAnnotator(d6, builds=("GRCh38",)) as cv_writer:
        written_sidecars = cv_writer.write_sidecars()
        assert written_sidecars

    stage_v2 = tmp_path / "sidecar_v2_stage"
    _create_clinvar(
        stage_v2,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0),
            ("rs8888", "1", 200000000, "G", "A", "Pathogenic", "Added locus", "GENE2", 0),
        ],
    )
    with ClinVarAnnotator(d6, builds=("GRCh38",)) as cv6:
        loci_before = cv6.plp_phase_candidate_loci("GRCh38")
        assert list(loci_before["1"]) == [169549811]
        # Atomically replace the SQLite cache on disk WITHOUT close()!
        os.replace(
            stage_v2 / clinvar_db_filename("GRCh38"),
            d6 / clinvar_db_filename("GRCh38"),
        )
        # cache_generation() sees the backing change and invalidates the cached sidecar.
        assert cv6.cache_generation() >= 1
        loci_after = cv6.plp_phase_candidate_loci("GRCh38")
        assert list(loci_after["1"]) == [169549811, 200000000]

    # (7) Direct second plp_phase_candidate_loci() call refreshes automatically on disk swap
    # WITHOUT calling cache_generation() or close() beforehand.
    d7 = tmp_path / "direct_phase_loci_refresh"
    _create_clinvar(
        d7,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0)],
    )
    with ClinVarAnnotator(d7, builds=("GRCh38",)) as cv_writer7:
        assert cv_writer7.write_sidecars()
    stage_v7 = tmp_path / "direct_phase_loci_stage"
    _create_clinvar(
        stage_v7,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Variant T", "F5", 0),
            ("rs8888", "1", 200000000, "G", "A", "Pathogenic", "Added locus", "GENE2", 0),
        ],
    )
    with ClinVarAnnotator(d7, builds=("GRCh38",)) as cv7:
        assert list(cv7.plp_phase_candidate_loci("GRCh38")["1"]) == [169549811]
        os.replace(
            stage_v7 / clinvar_db_filename("GRCh38"),
            d7 / clinvar_db_filename("GRCh38"),
        )
        # Direct second call (no cache_generation(), no close()) immediately observes new DB.
        assert list(cv7.plp_phase_candidate_loci("GRCh38")["1"]) == [169549811, 200000000]

    # (8) Direct ClinVar decision is vetoed by a co-located foreign row with a different REF:
    # resolved strand (same_strand=True), target C>T (normal_allele=0) + foreign G>C (normal=0)
    # must veto candidate C -> hard-abstain, ClinPGx emits C/C (mag 9.0).
    d8 = tmp_path / "direct_clinvar_diff_ref_veto"
    _create_identity(d8, tri_identity)
    _create_clinvar(
        d8,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Target C>T", "F5", 0),
            ("rs9999", "1", 169549811, "G", "C", "Pathogenic", "Foreign G>C", "F5", 0),
        ],
    )
    _create_pharmgkb(d8, [("rs6025", "CC", "F5", "hormonal contraceptives", "1A")])
    call_cc_37 = Variant("rs6025", "1", 169519049, "C", "C", build="GRCh37", ref="T")
    with (
        ClinVarAnnotator(d8) as cv8,
        RsidIdentityAnnotator(d8) as ident8,
        GnomadAnnotator(d8) as gn8,
    ):
        assert ident8.reference_differing_sites()["rs6025"][5] is True
        fb8 = ReferenceCarriedFallback(cv8, ident8, gn8)
        assert fb8.reference_at("rs6025", "GRCh37", ("1", 169519049)) is None
        assert fb8.abstentions() == 1
        with PharmGKBAnnotator(
            d8,
            clinvar_ref_provider=fb8.reference_at,
            normal_allele_provider=fb8.normal_allele_for,
            reference_prefetch=fb8.prefetch,
        ) as pgx8:
            hits8 = list(pgx8.batch_annotate([call_cc_37]))
            assert [(h.rsid, h.genotype_match, h.magnitude) for h in hits8] == [
                ("rs6025", "CC", 9.0)
            ]

    # (9) Unresolved strand (same_strand=None) on GRCh38 with mapped GRCh37 rows marking BOTH
    # C and G as normal_allele=0 must veto gnomAD nominating C under either strand orientation ->
    # hard-abstain, abstentions()==1, ClinPGx emits C/C (mag 9.0).
    d9 = tmp_path / "unresolved_strand_both_orientations_veto"
    # Palindromic C/G site where strand relation cannot be established (same_strand is None).
    _create_identity(d9, [("rs6025", "1", 169519049, "C", "G", 169549811, "G", "C", 1)])
    _create_clinvar(
        d9,
        "GRCh37",
        [
            ("rs6025", "1", 169519049, "A", "C", "Pathogenic", "Variant C", "F5", 0),
            ("rs9999", "1", 169519049, "A", "G", "Pathogenic", "Variant G", "F5", 0),
        ],
    )
    _create_gnomad(
        d9,
        [("1", 169549811, "G", "C", "rs6025", 0.80)],  # gnomAD nominates C (AF=0.80)
    )
    _create_pharmgkb(d9, [("rs6025", "CC", "F5", "hormonal contraceptives", "1A")])
    call_cc_38 = Variant("rs6025", "1", 169549811, "C", "C", build="GRCh38", ref="G")
    with (
        ClinVarAnnotator(d9) as cv9,
        RsidIdentityAnnotator(d9) as ident9,
        GnomadAnnotator(d9) as gn9,
    ):
        assert ident9.reference_differing_sites()["rs6025"][5] is None
        fb9 = ReferenceCarriedFallback(cv9, ident9, gn9)
        assert fb9.reference_at("rs6025", "GRCh38", ("1", 169549811)) is None
        assert fb9.abstentions() == 1
        with PharmGKBAnnotator(
            d9,
            clinvar_ref_provider=fb9.reference_at,
            normal_allele_provider=fb9.normal_allele_for,
            reference_prefetch=fb9.prefetch,
        ) as pgx9:
            hits9 = list(pgx9.batch_annotate([call_cc_38]))
            assert [(h.rsid, h.genotype_match, h.magnitude) for h in hits9] == [
                ("rs6025", "CC", 9.0)
            ]

    # (10) Input-build ClinVar lookup (both direct and prefetched): GRCh38 C/C call at
    # 1:169549811 with target rs6025 C>T (normal_allele=0) and co-located foreign rs9999
    # G>C (normal_allele=0) vetoes candidate C, records an abstention on ReferenceCarriedFallback,
    # and lets ClinPGx emit rs6025 CC at magnitude 9.0.
    d10 = tmp_path / "input_build_clinvar_colocated_veto"
    _create_identity(d10, tri_identity)
    _create_clinvar(
        d10,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "T", "Pathogenic", "Target C>T", "F5", 0),
            ("rs9999", "1", 169549811, "G", "C", "Pathogenic", "Foreign G>C", "F5", 0),
        ],
    )
    _create_pharmgkb(d10, [("rs6025", "CC", "F5", "hormonal contraceptives", "1A")])
    call_cc_in38 = Variant("rs6025", "1", 169549811, "C", "C", build="GRCh38", ref="C")
    for use_prefetch in (False, True):
        with (
            ClinVarAnnotator(d10) as cv10,
            RsidIdentityAnnotator(d10) as ident10,
            GnomadAnnotator(d10) as gn10,
        ):
            fb10 = ReferenceCarriedFallback(cv10, ident10, gn10)
            if use_prefetch:
                fb10.prefetch([call_cc_in38])
            assert fb10.reference_at("rs6025", "GRCh38", ("1", 169549811)) is None
            assert fb10.abstentions() == 1
            with PharmGKBAnnotator(
                d10,
                clinvar_ref_provider=fb10.reference_at,
                normal_allele_provider=fb10.normal_allele_for,
                reference_prefetch=fb10.prefetch if use_prefetch else None,
            ) as pgx10:
                hits10 = list(pgx10.batch_annotate([call_cc_in38]))
                assert [(h.rsid, h.genotype_match, h.magnitude) for h in hits10] == [
                    ("rs6025", "CC", 9.0)
                ]

    # (11) Disagreement among normal-only (normal_allele=1) rows (e.g. C>T normal=1 +
    # C>C normal=1 for the same rsID) vetoes candidate C in both direct and prefetched
    # modes, records abstentions()==1, and lets ClinPGx emit CC at magnitude 9.0, while a
    # single unambiguous CASP12-like A>G (normal_allele=1) record still returns A.
    d11 = tmp_path / "normal_only_disagreement_veto"
    _create_identity(d11, tri_identity)
    _create_clinvar(
        d11,
        "GRCh38",
        [
            ("rs6025", "1", 169549811, "C", "T", "risk factor", "Normal C>T", "F5", 1),
            ("rs6025", "1", 169549811, "C", "C", "risk factor", "Normal C>C", "F5", 1),
            ("rs900231001", "12", 104890000, "A", "G", "risk factor", "CASP12 A>G", "CASP12", 1),
        ],
    )
    _create_pharmgkb(d11, [("rs6025", "CC", "F5", "hormonal contraceptives", "1A")])
    call_casp12 = Variant("rs900231001", "12", 104890000, "A", "A", build="GRCh38", ref="A")
    for use_prefetch in (False, True):
        with (
            ClinVarAnnotator(d11) as cv11,
            RsidIdentityAnnotator(d11) as ident11,
            GnomadAnnotator(d11) as gn11,
        ):
            fb11 = ReferenceCarriedFallback(cv11, ident11, gn11)
            if use_prefetch:
                fb11.prefetch([call_cc_in38, call_casp12])
            assert fb11.reference_at("rs6025", "GRCh38", ("1", 169549811)) is None
            assert fb11.abstentions() == 1
            assert fb11.reference_at("rs900231001", "GRCh38", ("12", 104890000)) == "A"
            with PharmGKBAnnotator(
                d11,
                clinvar_ref_provider=fb11.reference_at,
                normal_allele_provider=fb11.normal_allele_for,
                reference_prefetch=fb11.prefetch if use_prefetch else None,
            ) as pgx11:
                hits11 = list(pgx11.batch_annotate([call_cc_in38]))
                assert [(h.rsid, h.genotype_match, h.magnitude) for h in hits11] == [
                    ("rs6025", "CC", 9.0)
                ]

    # (12) Input-build ClinVar veto through normal_allele_for() increments abstentions() to 1
    # in both direct and prefetched modes (even without calling reference_at() first).
    d12 = tmp_path / "normal_allele_for_veto_abstention"
    _create_identity(d12, tri_identity)
    _create_clinvar(
        d12,
        "GRCh37",
        [
            ("rs6025", "1", 169519049, "T", "T", "Pathogenic", "Ref-carried T", "F5", 0),
            ("rs9999", "1", 169519049, "G", "C", "Pathogenic", "Foreign G>C", "F5", 0),
        ],
    )
    _create_clinvar(
        d12,
        "GRCh38",
        [("rs6025", "1", 169549811, "C", "T", "Pathogenic", "GRCh38 C>T", "F5", 0)],
    )
    for use_prefetch in (False, True):
        with (
            ClinVarAnnotator(d12) as cv12,
            RsidIdentityAnnotator(d12) as ident12,
            GnomadAnnotator(d12) as gn12,
        ):
            fb12 = ReferenceCarriedFallback(cv12, ident12, gn12)
            if use_prefetch:
                fb12.prefetch([call_tt])
            assert fb12.normal_allele_for("rs6025", "GRCh37", ("1", 169519049)) is None
            assert fb12.abstentions() == 1


def test_load_builtin_panel_rejects_malformed_yaml(monkeypatch: pytest.MonkeyPatch) -> None:
    """Malformed built-in panel YAML fails closed with ValueError."""
    import yaml

    from allelix.reports.panels import load_builtin_panel

    load_builtin_panel.cache_clear()
    monkeypatch.setattr(yaml, "safe_load", lambda _fh: ["not-a-dict"])
    try:
        with pytest.raises(ValueError, match="Malformed built-in panel file"):
            load_builtin_panel("methylation")
    finally:
        load_builtin_panel.cache_clear()
