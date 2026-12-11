# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for built-in ACMG SF gene-list filter and same-gene heterozygous grouping."""

from __future__ import annotations

import json
import sqlite3
from io import StringIO
from typing import TYPE_CHECKING

import pytest
from click.testing import CliRunner
from rich.console import Console

from allelix.cli import main
from allelix.databases.schema import CLINVAR_SCHEMA
from allelix.models import Annotation, Variant
from allelix.reports._pipeline import AnalysisResult, _mark_haploid
from allelix.reports.diff import load_previous_report
from allelix.reports.html import render_html
from allelix.reports.json_report import SCHEMA_VERSION, render_json
from allelix.reports.panels import BUILTIN_PANELS, load_acmg_sf_genes, load_builtin_panel
from allelix.reports.same_gene_hets import (
    PHASE_IN_CIS,
    PHASE_IN_TRANS,
    PHASE_UNKNOWN,
    compute_same_gene_het_groups,
)
from allelix.reports.terminal import render_terminal

if TYPE_CHECKING:
    from pathlib import Path


def _clinvar_ann(
    *,
    rsid: str,
    gene: str,
    chrom: str,
    pos: int,
    ref: str = "A",
    alt: str = "G",
    genotype_match: str = "AG",
    significance: str = "clinvar_pathogenic",
    magnitude: float = 9.0,
    condition: str = "Test condition",
    aggregate_capped: bool = False,
    common_allele_capped: bool = False,
    outside_aggregate: bool = False,
    haploid: bool = False,
    phased: bool = False,
    phase_set: int | None = None,
    haplotype_index: int | None = None,
) -> Annotation:
    return Annotation(
        source="clinvar",
        rsid=rsid,
        significance=significance,
        category="clinical",
        magnitude=magnitude,
        description=f"ClinVar: {condition}",
        attribution="ClinVar",
        genotype_match=genotype_match,
        condition=condition,
        gene=gene,
        review_status="criteria provided, multiple submitters, no conflicts",
        alt=alt,
        aggregate_capped=aggregate_capped,
        common_allele_capped=common_allele_capped,
        outside_aggregate=outside_aggregate,
        locus_ref=ref,
        carried_alleles=(ref, alt) if len(genotype_match) == 2 else (alt, alt),
        locus=(chrom, pos),
        haploid=haploid,
        phased=phased,
        phase_set=phase_set,
        haplotype_index=haplotype_index,
    )


def _dummy_result(tmp_path: Path, annotations: list[Annotation]) -> AnalysisResult:
    p = tmp_path / "sample.vcf"
    p.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
    return AnalysisResult(
        file_path=p,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=len(annotations),
        skipped_count=0,
        annotations=annotations,
        annotators_used=[("clinvar", "2026-01-01")],
        sample_id="SAMPLE1",
    )


def test_builtin_acmg_sf_v33_panel_loads_84_genes() -> None:
    assert "acmg-sf" in BUILTIN_PANELS
    panel = load_builtin_panel("ACMG-SF")
    assert panel.name == "acmg-sf"
    assert panel.version == "3.3"
    assert len(panel.genes) == 84
    assert {"BRCA1", "BRCA2", "CFTR"} - panel.genes == {"CFTR"}
    assert {"ABCD1", "CYP27A1", "PLN", "CALM1", "CALM2", "CALM3", "TTN"} <= panel.genes
    assert load_acmg_sf_genes() == panel.genes
    with pytest.raises(ValueError, match="Unknown panel"):
        load_builtin_panel("nonexistent-panel")


def test_same_gene_hets_in_trans_in_cis_and_unknown() -> None:
    # 1. Phased same integer PS, opposite haplotypes -> in_trans
    g_trans = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs1",
                gene="CFTR",
                chrom="7",
                pos=100,
                phased=True,
                phase_set=500,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs2",
                gene="CFTR",
                chrom="7",
                pos=200,
                phased=True,
                phase_set=500,
                haplotype_index=1,
            ),
        ]
    )
    assert len(g_trans) == 1
    assert g_trans[0].gene == "CFTR"
    assert g_trans[0].phase_status == PHASE_IN_TRANS
    assert g_trans[0].phase_set == 500
    assert "in trans" in g_trans[0].message

    # 2. Phased same integer PS, same haplotype -> in_cis
    g_cis = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs1",
                gene="CFTR",
                chrom="7",
                pos=100,
                phased=True,
                phase_set=500,
                haplotype_index=1,
            ),
            _clinvar_ann(
                rsid="rs2",
                gene="CFTR",
                chrom="7",
                pos=200,
                phased=True,
                phase_set=500,
                haplotype_index=1,
            ),
        ]
    )
    assert len(g_cis) == 1
    assert g_cis[0].phase_status == PHASE_IN_CIS
    assert g_cis[0].phase_set == 500
    assert "in cis" in g_cis[0].message

    # 3. Phased with MISSING PS (None) must NOT collide as same phase set -> unknown
    g_no_ps = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs1",
                gene="CFTR",
                chrom="7",
                pos=100,
                phased=True,
                phase_set=None,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs2",
                gene="CFTR",
                chrom="7",
                pos=200,
                phased=True,
                phase_set=None,
                haplotype_index=1,
            ),
        ]
    )
    assert len(g_no_ps) == 1
    assert g_no_ps[0].phase_status == PHASE_UNKNOWN
    assert g_no_ps[0].phase_set is None
    assert "Phase unknown" in g_no_ps[0].message

    # 4. Phased with DIFFERENT integer PS -> unknown
    g_diff_ps = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs1",
                gene="CFTR",
                chrom="7",
                pos=100,
                phased=True,
                phase_set=500,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs2",
                gene="CFTR",
                chrom="7",
                pos=200,
                phased=True,
                phase_set=900,
                haplotype_index=1,
            ),
        ]
    )
    assert len(g_diff_ps) == 1
    assert g_diff_ps[0].phase_status == PHASE_UNKNOWN
    assert g_diff_ps[0].phase_set is None


def test_same_gene_hets_excludes_scored_down_homozygous_haploid_and_duplicate_submissions() -> (
    None
):
    anns = [
        # Two ClinVar submissions for the EXACT SAME variant (locus+alt) -> counts as 1
        _clinvar_ann(rsid="rs1", gene="HFE", chrom="6", pos=100, alt="G", magnitude=9.0),
        _clinvar_ann(rsid="rs1", gene="HFE", chrom="6", pos=100, alt="G", magnitude=8.0),
        # Second site is BA1 common-allele capped -> excluded
        _clinvar_ann(
            rsid="rs2",
            gene="HFE",
            chrom="6",
            pos=200,
            alt="T",
            common_allele_capped=True,
            magnitude=1.5,
        ),
        # Third site is aggregate-capped -> excluded
        _clinvar_ann(
            rsid="rs3",
            gene="HFE",
            chrom="6",
            pos=300,
            alt="C",
            aggregate_capped=True,
            magnitude=2.0,
        ),
        # Fourth site is homozygous -> excluded
        _clinvar_ann(
            rsid="rs4", gene="HFE", chrom="6", pos=400, alt="T", genotype_match="TT", magnitude=9.0
        ),
        # Fifth site is haploid -> excluded
        _clinvar_ann(
            rsid="rs5",
            gene="HFE",
            chrom="6",
            pos=500,
            alt="C",
            genotype_match="C",
            haploid=True,
            magnitude=9.0,
        ),
    ]
    assert compute_same_gene_het_groups(anns) == []


def test_mark_haploid_stamps_multiallelic_1_pipe_2_haplotypes_in_trans() -> None:
    # Multi-allelic 1|2 at one site: allele1='G' (hap 0), allele2='T' (hap 1), PS=1000
    v = Variant(
        rsid="rs100",
        chromosome="7",
        position=1000,
        allele1="G",
        allele2="T",
        ref="A",
        ref_from_input=True,
        phased=True,
        phase_set=1000,
    )
    a_g = _clinvar_ann(
        rsid="rs100", gene="CFTR", chrom="7", pos=1000, ref="A", alt="G", genotype_match="GT"
    )
    a_t = _clinvar_ann(
        rsid="rs100", gene="CFTR", chrom="7", pos=1000, ref="A", alt="T", genotype_match="GT"
    )
    _mark_haploid([a_g, a_t], [v])
    assert (a_g.phased, a_g.phase_set, a_g.haplotype_index) == (True, 1000, 0)
    assert (a_t.phased, a_t.phase_set, a_t.haplotype_index) == (True, 1000, 1)

    groups = compute_same_gene_het_groups([a_g, a_t])
    assert len(groups) == 1
    assert groups[0].phase_status == PHASE_IN_TRANS
    assert groups[0].phase_set == 1000


def test_json_html_terminal_render_panel_and_same_gene_hets(tmp_path: Path) -> None:
    assert SCHEMA_VERSION == "19"
    panel = load_builtin_panel("acmg-sf")
    anns = [
        _clinvar_ann(rsid="rs11", gene="BRCA1", chrom="17", pos=43057062, phased=False),
        _clinvar_ann(rsid="rs12", gene="BRCA1", chrom="17", pos=43091434, phased=False),
        _clinvar_ann(rsid="rs99", gene="NOTACMG", chrom="1", pos=100000, phased=False),
    ]
    res = _dummy_result(tmp_path, anns)

    # JSON with --panel acmg-sf filters NOTACMG, records filters.panel, emits same_gene_het_groups
    json_out = tmp_path / "report.json"
    count = render_json(
        res,
        output_path=json_out,
        genes=panel.genes,
        panel_info=panel.to_metadata_dict(),
    )
    assert count == 2
    payload = json.loads(json_out.read_text(encoding="utf-8"))
    assert payload["schema_version"] == "19"
    assert payload["filters"]["panel"]["name"] == "acmg-sf"
    assert payload["filters"]["panel"]["version"] == "3.3"
    assert payload["filters"]["panel"]["gene_count"] == 84
    assert len(payload["same_gene_het_groups"]) == 1
    assert payload["same_gene_het_groups"][0]["gene"] == "BRCA1"
    assert payload["same_gene_het_groups"][0]["phase_status"] == PHASE_UNKNOWN
    # Diff loader accepts schema 18 cleanly.
    assert load_previous_report(json_out)["schema_version"] == "19"

    # Full HTML report includes ACMG SF toggle chip + data-acmg attributes + same-gene hets section
    html_out = tmp_path / "report.html"
    render_html(res, output_path=html_out, panel_info=panel.to_metadata_dict())
    html_text = html_out.read_text(encoding="utf-8")
    assert 'id="acmg-filter"' in html_text
    assert 'data-acmg="1"' in html_text
    assert 'data-acmg="0"' in html_text
    assert 'id="same-gene-hets"' in html_text
    assert "Phase unknown" in html_text
    assert "ACMG SF v3.3 Reference Gene List" in html_text

    # Terminal renders panel notice + same-gene het block cleanly
    buf = StringIO()
    render_terminal(res, Console(file=buf, width=160), panel_info=panel.to_metadata_dict())
    term = buf.getvalue()
    assert "ACMG SF v3.3 Reference Gene List" in term
    assert "Multiple Heterozygous Findings in the Same Gene" in term
    assert "BRCA1" in term


def test_cli_panel_and_filter_file_mutually_exclusive(tmp_path: Path) -> None:
    vcf = tmp_path / "in.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "17\t43057062\trs80357906\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    ff = tmp_path / "genes.txt"
    ff.write_text("BRCA1\n", encoding="utf-8")
    result = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--panel",
            "acmg-sf",
            "--filter-file",
            str(ff),
            "--no-update",
            "--data-dir",
            str(tmp_path),
        ],
    )
    assert result.exit_code != 0
    assert "cannot be used together" in result.output


def test_cli_analyze_with_panel_acmg_sf_end_to_end(tmp_path: Path) -> None:
    from allelix.annotators.clinvar import clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION

    for b in ("GRCh37", "GRCh38"):
        db = tmp_path / f"clinvar.{b}.sqlite"
        conn = sqlite3.connect(db)
        conn.executescript(CLINVAR_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                clinvar_record_name(b),
                "https://example.org/clinvar",
                "2026-01-01",
                "2026-01-01T00:00:00Z",
                3,
                f"iv:{CLINVAR_INTERPRETER_VERSION}",
            ),
        )
        conn.executemany(
            "INSERT INTO clinvar_variants "
            "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
            "review_status, aggregate_review_status, allele_id, aggregate) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                (
                    "rs1001",
                    "17",
                    43057062,
                    "A",
                    "G",
                    "Pathogenic",
                    "Hereditary breast cancer",
                    "BRCA1",
                    "criteria provided, multiple submitters, no conflicts",
                    "criteria provided, multiple submitters, no conflicts",
                    "1001",
                    "Pathogenic",
                ),
                (
                    "rs1002",
                    "17",
                    43091434,
                    "C",
                    "T",
                    "Likely pathogenic",
                    "Hereditary breast cancer",
                    "BRCA1",
                    "criteria provided, multiple submitters, no conflicts",
                    "criteria provided, multiple submitters, no conflicts",
                    "1002",
                    "Likely pathogenic",
                ),
                (
                    "rs2001",
                    "1",
                    100000,
                    "G",
                    "A",
                    "Pathogenic",
                    "Other condition",
                    "OTHERGENE",
                    "criteria provided, multiple submitters, no conflicts",
                    "criteria provided, multiple submitters, no conflicts",
                    "2001",
                    "Pathogenic",
                ),
            ],
        )
        conn.commit()
        conn.close()

    vcf = tmp_path / "phased.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "17\t43057062\trs1001\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:43057062\n"
        "17\t43091434\trs1002\tC\tT\t50\tPASS\t.\tGT:PS\t1|0:43057062\n"
        "1\t100000\trs2001\tG\tA\t50\tPASS\t.\tGT:PS\t0/1:.\n",
        encoding="utf-8",
    )
    out = tmp_path / "out.json"
    result = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--build",
            "GRCh38",
            "--panel",
            "acmg-sf",
            "--no-update",
            "--no-gnomad",
            "--no-alphamissense",
            "--no-cadd",
            "--data-dir",
            str(tmp_path),
            "--output",
            str(out),
        ],
    )
    assert result.exit_code == 0, result.output
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["schema_version"] == "19"
    assert {a["gene"] for a in data["annotations"]} == {"BRCA1"}
    assert data["filters"]["panel"]["name"] == "acmg-sf"
    assert len(data["same_gene_het_groups"]) == 1
    grp = data["same_gene_het_groups"][0]
    assert grp["gene"] == "BRCA1"
    assert grp["phase_status"] == PHASE_IN_TRANS
    assert grp["phase_set"] == 43057062


def test_same_gene_hets_multigene_intergenic_deletions_low_penetrance_ps0_and_halfcall() -> None:
    # 1. Multi-gene BRCA1 + BRCA1;NBR2 group together under BRCA1; intergenic "-" / "." excluded
    groups = compute_same_gene_het_groups(
        [
            _clinvar_ann(rsid="rs1", gene="BRCA1", chrom="17", pos=100),
            _clinvar_ann(rsid="rs2", gene="BRCA1;NBR2", chrom="17", pos=200),
            _clinvar_ann(rsid="rs3", gene="-", chrom="1", pos=10),
            _clinvar_ann(rsid="rs4", gene="-", chrom="1", pos=20),
            _clinvar_ann(rsid="rs5", gene=".", chrom="1", pos=30),
            _clinvar_ann(rsid="rs6", gene=".", chrom="1", pos=40),
        ]
    )
    assert [g.gene for g in groups] == ["BRCA1"]
    assert len(groups[0].variants) == 2

    # 2. Same-anchor multi-allelic deletions with distinct locus_ref do NOT collapse
    del_groups = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs10",
                gene="CFTR",
                chrom="7",
                pos=1000,
                ref="ACG",
                alt="A",
                genotype_match="AG",
                phased=True,
                phase_set=1000,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs11",
                gene="CFTR",
                chrom="7",
                pos=1000,
                ref="AC",
                alt="A",
                genotype_match="AG",
                phased=True,
                phase_set=1000,
                haplotype_index=1,
            ),
        ]
    )
    assert len(del_groups) == 1
    assert len(del_groups[0].variants) == 2
    assert del_groups[0].phase_status == PHASE_IN_TRANS

    # 3. Combined P/LP and low-penetrance P/LP significances qualify
    sig_groups = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs20",
                gene="HFE",
                chrom="6",
                pos=100,
                significance="clinvar_pathogenic/likely_pathogenic",
            ),
            _clinvar_ann(
                rsid="rs21",
                gene="HFE",
                chrom="6",
                pos=200,
                significance="clinvar_pathogenic,_low_penetrance",
            ),
            _clinvar_ann(
                rsid="rs22",
                gene="HFE",
                chrom="6",
                pos=300,
                significance="clinvar_likely_pathogenic,_low_penetrance",
            ),
        ]
    )
    assert len(sig_groups) == 1
    assert len(sig_groups[0].variants) == 3

    # 4. Phased genotypes with missing PS=. report separate/missing PS message (not unphased)
    missing_ps = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs30",
                gene="LDLR",
                chrom="19",
                pos=100,
                phased=True,
                phase_set=None,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs31",
                gene="LDLR",
                chrom="19",
                pos=200,
                phased=True,
                phase_set=None,
                haplotype_index=1,
            ),
        ]
    )
    assert missing_ps[0].phase_status == PHASE_UNKNOWN
    assert "separate or missing phase sets" in missing_ps[0].message
    assert "from unphased data" not in missing_ps[0].message

    # 5. Integer phase_set=0 works for both in_trans and in_cis (never treated as falsy)
    ps0_trans = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs40",
                gene="MYH7",
                chrom="14",
                pos=100,
                phased=True,
                phase_set=0,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs41",
                gene="MYH7",
                chrom="14",
                pos=200,
                phased=True,
                phase_set=0,
                haplotype_index=1,
            ),
        ]
    )
    assert ps0_trans[0].phase_status == PHASE_IN_TRANS
    assert ps0_trans[0].phase_set == 0

    ps0_cis = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs40",
                gene="MYH7",
                chrom="14",
                pos=100,
                phased=True,
                phase_set=0,
                haplotype_index=1,
            ),
            _clinvar_ann(
                rsid="rs41",
                gene="MYH7",
                chrom="14",
                pos=200,
                phased=True,
                phase_set=0,
                haplotype_index=1,
            ),
        ]
    )
    assert ps0_cis[0].phase_status == PHASE_IN_CIS
    assert ps0_cis[0].phase_set == 0

    # 6. Half-call (./1 or 1/., rendered as "G/.") is NOT heterozygous and must be excluded
    half_a = _clinvar_ann(rsid="rs50", gene="APC", chrom="5", pos=100, genotype_match="G/.")
    half_a.carried_alleles = ("G", "G")
    full_b = _clinvar_ann(rsid="rs51", gene="APC", chrom="5", pos=200, genotype_match="AG")
    assert compute_same_gene_het_groups([half_a, full_b]) == []


@pytest.mark.parametrize("reverse_order", [False, True], ids=["forward", "reversed"])
def test_same_gene_hets_contradictory_observations_order_independent_end_to_end(
    tmp_path: Path, reverse_order: bool
) -> None:
    """Contradictory phased records for one allele yield identical unknown phase in both orders."""
    from allelix.annotators.clinvar import clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION

    db = tmp_path / "clinvar.GRCh38.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs80357336",
                "17",
                43057062,
                "A",
                "G",
                "Pathogenic",
                "Hereditary breast cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "1001",
                "Pathogenic",
            ),
            (
                "rs886040303",
                "17",
                43091434,
                "C",
                "T",
                "Pathogenic",
                "Hereditary breast cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "1002",
                "Pathogenic",
            ),
        ],
    )
    conn.commit()
    conn.close()

    dup_rows = [
        "17\t43057062\trs80357336\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:7\n",
        "17\t43057062\trs80357336\tA\tG\t50\tPASS\t.\tGT:PS\t1|0:7\n",
    ]
    if reverse_order:
        dup_rows.reverse()
    vcf = tmp_path / f"contra_{int(reverse_order)}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "".join(dup_rows)
        + "17\t43091434\trs886040303\tC\tT\t50\tPASS\t.\tGT:PS\t0|1:7\n",
        encoding="utf-8",
    )
    out = tmp_path / f"out_{int(reverse_order)}.json"
    res = CliRunner().invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--build",
            "GRCh38",
            "--no-update",
            "--no-gnomad",
            "--no-alphamissense",
            "--no-cadd",
            "--data-dir",
            str(tmp_path),
            "--output",
            str(out),
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert len(payload["same_gene_het_groups"]) == 1
    grp = payload["same_gene_het_groups"][0]
    assert grp["gene"] == "BRCA1"
    assert grp["variant_count"] == 2
    assert grp["phase_status"] == PHASE_UNKNOWN
    assert grp["phase_set"] is None
    assert "contradictory phase" in grp["message"]


def test_same_gene_hets_chromosome_scoped_ps_and_third_unphased_member() -> None:
    """PS is scoped to chromosome; a third unphased member is explicitly marked unresolved."""
    # X and Y sharing PS=7 with opposite haplotypes must NOT be called in_trans.
    xy = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs1",
                gene="SHOX",
                chrom="X",
                pos=100,
                phased=True,
                phase_set=7,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs2",
                gene="SHOX",
                chrom="Y",
                pos=200,
                phased=True,
                phase_set=7,
                haplotype_index=1,
            ),
        ]
    )
    assert len(xy) == 1
    assert xy[0].phase_status == PHASE_UNKNOWN
    assert xy[0].phase_set is None

    # 3 variants: rs1 + rs2 proven in_trans in PS=7 on chr17; rs3 unphased -> message names both!
    three = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs1",
                gene="BRCA1",
                chrom="17",
                pos=100,
                phased=True,
                phase_set=7,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs2",
                gene="BRCA1",
                chrom="17",
                pos=200,
                phased=True,
                phase_set=7,
                haplotype_index=1,
            ),
            _clinvar_ann(
                rsid="rs3",
                gene="BRCA1",
                chrom="17",
                pos=300,
                phased=False,
                phase_set=None,
                haplotype_index=None,
            ),
        ]
    )
    assert len(three) == 1
    assert three[0].phase_status == PHASE_IN_TRANS
    assert three[0].phase_set == 7
    assert "rs1" in three[0].message and "rs2" in three[0].message
    assert "rs3" in three[0].message and "unresolved" in three[0].message
    by_rs = {v.rsid: v for v in three[0].variants}
    assert by_rs["rs3"].phased is False and by_rs["rs3"].phase_set is None


def test_panel_filter_intersects_same_gene_het_group_labels_without_dropping_gene_field(
    tmp_path: Path,
) -> None:
    """BRCA1;NBR2 under --panel acmg-sf emits BRCA1 group only (no NBR2 group)."""
    panel = load_builtin_panel("acmg-sf")
    anns = [
        _clinvar_ann(rsid="rs1", gene="BRCA1;NBR2", chrom="17", pos=100),
        _clinvar_ann(rsid="rs2", gene="BRCA1;NBR2", chrom="17", pos=200),
    ]
    res = _dummy_result(tmp_path, anns)

    json_out = tmp_path / "panel_het.json"
    render_json(res, output_path=json_out, genes=panel.genes, panel_info=panel.to_metadata_dict())
    payload = json.loads(json_out.read_text(encoding="utf-8"))
    assert [a["gene"] for a in payload["annotations"]] == ["BRCA1;NBR2", "BRCA1;NBR2"]
    assert [g["gene"] for g in payload["same_gene_het_groups"]] == ["BRCA1"]

    html_out = tmp_path / "panel_het.html"
    render_html(res, output_path=html_out, genes=panel.genes, panel_info=panel.to_metadata_dict())
    html_text = html_out.read_text(encoding="utf-8")
    het_section = html_text[html_text.index('id="same-gene-hets"') :]
    het_end = het_section.index("</section>")
    assert "<strong>BRCA1</strong>" in het_section[:het_end]
    assert "<strong>NBR2</strong>" not in het_section[:het_end]

    buf = StringIO()
    render_terminal(
        res,
        Console(file=buf, width=160),
        genes=panel.genes,
        panel_info=panel.to_metadata_dict(),
    )
    term = buf.getvalue()
    assert "BRCA1" in term
    assert "NBR2 (" not in term


@pytest.mark.parametrize("reverse_order", [False, True], ids=["het-then-hom", "hom-then-het"])
def test_same_gene_hets_contradictory_het_and_hom_observations_leave_phase_unresolved(
    reverse_order: bool,
) -> None:
    """Conflicting 0|1:7 and 1|1:7 observations for the same allele must never yield in_cis."""
    obs = [
        _clinvar_ann(
            rsid="rs80357336",
            gene="BRCA1",
            chrom="17",
            pos=43057062,
            genotype_match="AG",
            phased=True,
            phase_set=7,
            haplotype_index=1,
        ),
        _clinvar_ann(
            rsid="rs80357336",
            gene="BRCA1",
            chrom="17",
            pos=43057062,
            genotype_match="GG",
            phased=True,
            phase_set=7,
            haplotype_index=None,
        ),
    ]
    if reverse_order:
        obs.reverse()
    second = _clinvar_ann(
        rsid="rs886040303",
        gene="BRCA1",
        chrom="17",
        pos=43091434,
        genotype_match="CT",
        phased=True,
        phase_set=7,
        haplotype_index=1,
    )
    groups = compute_same_gene_het_groups([*obs, second])
    assert len(groups) == 1
    assert groups[0].gene == "BRCA1"
    assert groups[0].phase_status == PHASE_UNKNOWN
    assert groups[0].phase_set is None
    assert "contradictory phase" in groups[0].message


def test_same_gene_hets_colliding_rsid_disambiguated_in_partial_trans_message() -> None:
    """When two alleles share an rsID, partial trans messages disambiguate them by locus."""
    groups = compute_same_gene_het_groups(
        [
            _clinvar_ann(
                rsid="rs123",
                gene="BRCA1",
                chrom="17",
                pos=100,
                ref="A",
                alt="G",
                genotype_match="AG",
                phased=True,
                phase_set=7,
                haplotype_index=0,
            ),
            _clinvar_ann(
                rsid="rs456",
                gene="BRCA1",
                chrom="17",
                pos=200,
                ref="C",
                alt="T",
                genotype_match="CT",
                phased=True,
                phase_set=7,
                haplotype_index=1,
            ),
            _clinvar_ann(
                rsid="rs123",
                gene="BRCA1",
                chrom="17",
                pos=100,
                ref="A",
                alt="T",
                genotype_match="AT",
                phased=False,
                phase_set=None,
                haplotype_index=None,
            ),
        ]
    )
    assert len(groups) == 1
    msg = groups[0].message
    assert groups[0].phase_status == PHASE_IN_TRANS
    assert "rs123 (chr17:100 A>G)" in msg
    assert "rs123 (chr17:100 A>T)" in msg
    assert "unresolved" in msg


def test_rsid_only_and_mixed_filter_files_and_generator_genes_preserve_groups(
    tmp_path: Path,
) -> None:
    """rsID-only / mixed filters preserve het groups; generator genes serialize in JSON filters."""
    anns = [
        _clinvar_ann(rsid="rs80357336", gene="BRCA1", chrom="17", pos=43057062),
        _clinvar_ann(rsid="rs886040303", gene="BRCA1", chrom="17", pos=43091434),
    ]
    res = _dummy_result(tmp_path, anns)

    # 1. rsID-only filter (genes=frozenset(), rsids=...) preserves BRCA1 group in all outputs.
    for genes_arg in (frozenset(), frozenset({"TP53"})):
        rsids_arg = frozenset({"rs80357336", "rs886040303"})
        j_out = tmp_path / f"rsid_filter_{len(genes_arg)}.json"
        render_json(res, output_path=j_out, genes=genes_arg, rsids=rsids_arg)
        payload = json.loads(j_out.read_text(encoding="utf-8"))
        assert [g["gene"] for g in payload["same_gene_het_groups"]] == ["BRCA1"]

        h_out = tmp_path / f"rsid_filter_{len(genes_arg)}.html"
        render_html(res, output_path=h_out, genes=genes_arg, rsids=rsids_arg)
        assert 'id="same-gene-hets"' in h_out.read_text(encoding="utf-8")

        buf = StringIO()
        render_terminal(res, Console(file=buf, width=160), genes=genes_arg, rsids=rsids_arg)
        assert "Multiple Heterozygous Findings in the Same Gene" in buf.getvalue()

    # 2. Generator-valued genes=iter(["BRCA1"]) serializes ["BRCA1"] (not []) in JSON filters.genes
    gen_out = tmp_path / "gen_filter.json"
    render_json(res, output_path=gen_out, genes=iter(["BRCA1"]))
    gen_payload = json.loads(gen_out.read_text(encoding="utf-8"))
    assert gen_payload["filters"]["genes"] == ["BRCA1"]
    assert [g["gene"] for g in gen_payload["same_gene_het_groups"]] == ["BRCA1"]


@pytest.mark.parametrize("reverse_dup", [False, True], ids=["het-then-ref", "ref-then-het"])
@pytest.mark.parametrize("second_gt", ["0|1:7", "1|0:7"], ids=["would-be-cis", "would-be-trans"])
def test_passing_hom_ref_contradicts_same_allele_phase_end_to_end(
    tmp_path: Path, reverse_dup: bool, second_gt: str
) -> None:
    """Passing 0|0:7 + 0|1:7 at one BRCA1 allele preserves findings and clears phase."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import run_analysis

    db = tmp_path / "clinvar.GRCh38.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs80357336",
                "17",
                43057062,
                "A",
                "G",
                "Pathogenic",
                "Hereditary breast cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "17677",
                "Pathogenic",
            ),
            (
                "rs886040303",
                "17",
                43091434,
                "C",
                "T",
                "Pathogenic",
                "Hereditary breast cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "17678",
                "Pathogenic",
            ),
        ],
    )
    conn.commit()
    conn.close()

    dup_rows = [
        "17\t43057062\trs80357336\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:7",
        "17\t43057062\trs80357336\tA\tG\t50\tPASS\t.\tGT:PS\t0|0:7",
    ]
    if reverse_dup:
        dup_rows.reverse()
    vcf = tmp_path / f"ref_conflict_{int(reverse_dup)}_{second_gt[0]}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "\n".join(dup_rows)
        + f"\n17\t43091434\trs886040303\tC\tT\t50\tPASS\t.\tGT:PS\t{second_gt}\n",
        encoding="utf-8",
    )
    cv = ClinVarAnnotator(tmp_path, builds=("GRCh38",))
    with cv:
        res = run_analysis(vcf, VcfParser(), [cv], build_override="GRCh38")
    assert len(res.annotations) == 2
    assert ("17", 43057062, "A", "G") in res.hom_ref_alleles

    j_out = tmp_path / f"ref_conflict_{int(reverse_dup)}_{second_gt[0]}.json"
    render_json(res, output_path=j_out)
    payload = json.loads(j_out.read_text(encoding="utf-8"))
    groups = payload["same_gene_het_groups"]
    assert len(groups) == 1
    assert groups[0]["gene"] == "BRCA1"
    assert groups[0]["phase_status"] == PHASE_UNKNOWN
    assert groups[0]["phase_set"] is None
    by_rsid = {v["rsid"]: v for v in groups[0]["variants"]}
    assert by_rsid["rs80357336"]["phased"] is False
    assert by_rsid["rs80357336"]["phase_set"] is None
    assert by_rsid["rs80357336"]["haplotype"] is None

    # Control: a filtered 0|0:7 row must NOT spuriously contradict a valid passing in_cis call.
    filtered_vcf = tmp_path / "filtered_ref_not_contradicting.vcf"
    filtered_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "17\t43057062\trs80357336\tA\tG\t50\tLowQual\t.\tGT:PS\t0|0:7\n"
        "17\t43057062\trs80357336\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:7\n"
        "17\t43091434\trs886040303\tC\tT\t50\tPASS\t.\tGT:PS\t0|1:7\n",
        encoding="utf-8",
    )
    cv2 = ClinVarAnnotator(tmp_path, builds=("GRCh38",))
    with cv2:
        res_ok = run_analysis(filtered_vcf, VcfParser(), [cv2], build_override="GRCh38")
    assert res_ok.hom_ref_alleles == frozenset()
    groups_ok = compute_same_gene_het_groups(
        res_ok.annotations, hom_ref_alleles=res_ok.hom_ref_alleles
    )
    assert len(groups_ok) == 1
    assert groups_ok[0].phase_status == PHASE_IN_CIS


@pytest.mark.parametrize("reverse_dup", [False, True], ids=["het-then-ref", "ref-then-het"])
@pytest.mark.parametrize("second_gt", ["0|1:7", "1|0:7"], ids=["would-be-trans", "would-be-cis"])
def test_reference_carried_clinvar_f5_hom_ref_contradiction_clears_phase(
    tmp_path: Path, reverse_dup: bool, second_gt: str
) -> None:
    """GRCh37 F5 rs6025 (REF=T scored, VCF T>C with 0|0:7 + 0|1:7) clears phase in both orders."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import run_analysis

    db = tmp_path / "clinvar.GRCh37.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh37"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs6025",
                "1",
                169519049,
                "T",
                "T",
                "Pathogenic",
                "Factor V Leiden thrombophilia",
                "F5",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "15654",
                "Pathogenic",
            ),
            (
                "rs99990001",
                "1",
                169520000,
                "G",
                "A",
                "Pathogenic",
                "Factor V deficiency",
                "F5",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "999901",
                "Pathogenic",
            ),
        ],
    )
    conn.commit()
    conn.close()

    dup_rows = [
        "1\t169519049\trs6025\tT\tC\t50\tPASS\t.\tGT:PS\t0|1:7",
        "1\t169519049\trs6025\tT\tC\t50\tPASS\t.\tGT:PS\t0|0:7",
    ]
    if reverse_dup:
        dup_rows.reverse()
    vcf = tmp_path / f"f5_ref_carried_{int(reverse_dup)}_{second_gt[0]}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "\n".join(dup_rows)
        + f"\n1\t169520000\trs99990001\tG\tA\t50\tPASS\t.\tGT:PS\t{second_gt}\n",
        encoding="utf-8",
    )
    cv = ClinVarAnnotator(tmp_path, builds=("GRCh37",))
    with cv:
        res = run_analysis(vcf, VcfParser(), [cv], build_override="GRCh37")
    assert len(res.annotations) == 2
    assert ("1", 169519049, "T", "C") in res.hom_ref_alleles

    j_out = tmp_path / f"f5_ref_carried_{int(reverse_dup)}_{second_gt[0]}.json"
    render_json(res, output_path=j_out)
    payload = json.loads(j_out.read_text(encoding="utf-8"))
    groups = payload["same_gene_het_groups"]
    assert len(groups) == 1
    assert groups[0]["gene"] == "F5"
    assert groups[0]["phase_status"] == PHASE_UNKNOWN
    assert groups[0]["phase_set"] is None
    by_rsid = {v["rsid"]: v for v in groups[0]["variants"]}
    assert by_rsid["rs6025"]["phased"] is False
    assert by_rsid["rs6025"]["phase_set"] is None
    assert by_rsid["rs6025"]["haplotype"] is None


def test_hom_ref_allele_tracking_is_zero_on_unwatched_parse_and_bounded_to_clinvar_plp(
    tmp_path: Path,
) -> None:
    """100k passing 0/0 rows keep zero keys unwatched and only watched P/LP loci on analyze."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import run_analysis

    n_rows = 100_000
    vcf = tmp_path / "all_sites_100k.vcf"
    header = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    )
    body = "".join(f"17\t{1000 + i}\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\n" for i in range(n_rows))
    vcf.write_text(header + body, encoding="utf-8")

    # Unwatched parse (stats / compare / extract / export path): zero hom_ref_alleles retained.
    unwatched = VcfParser()
    assert list(unwatched.parse(vcf)) == []
    assert unwatched.quality_stats.hom_ref_calls == n_rows
    assert unwatched.quality_stats.hom_ref_alleles == set()

    # Analysis with 1 ClinVar P/LP locus at 17:1042 bounds retention strictly to that 1 locus.
    db = tmp_path / "clinvar.GRCh38.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            1,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.execute(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (
            "rs1042",
            "17",
            1042,
            "A",
            "G",
            "Pathogenic",
            "Synthetic condition",
            "BRCA1",
            "reviewed by expert panel",
            "reviewed by expert panel",
            "1042",
            "Pathogenic",
        ),
    )
    conn.commit()
    conn.close()

    cv = ClinVarAnnotator(tmp_path, builds=("GRCh38",))
    watched_parser = VcfParser()
    with cv:
        res = run_analysis(vcf, watched_parser, [cv], build_override="GRCh38")
    assert watched_parser.quality_stats.hom_ref_alleles == {("17", 1042, "A", "G")}
    assert res.hom_ref_alleles == frozenset()  # no emitted annotations to contradict
    assert watched_parser._hom_ref_watch_loci == {}  # cleaned up after run_analysis


@pytest.mark.parametrize("reverse_dup", [False, True], ids=["het-then-ref", "ref-then-het"])
@pytest.mark.parametrize("second_gt", ["0|1:7", "1|0:7"], ids=["would-be-cis", "would-be-trans"])
def test_padded_clinvar_and_minimal_hom_ref_contradiction_clears_phase(
    tmp_path: Path, reverse_dup: bool, second_gt: str
) -> None:
    """Padded ClinVar CA>CG at 1:100 vs minimal 1:101 A>G 0|0:7 clears phase in both orders."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import run_analysis

    db = tmp_path / "clinvar.GRCh38.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs1001",
                "1",
                100,
                "CA",
                "CG",
                "Pathogenic",
                "Synthetic condition",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "1001",
                "Pathogenic",
            ),
            (
                "rs1002",
                "1",
                200,
                "C",
                "T",
                "Pathogenic",
                "Synthetic condition",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "1002",
                "Pathogenic",
            ),
        ],
    )
    conn.commit()
    conn.close()

    dup_rows = [
        "1\t100\trs1001\tCA\tCG\t50\tPASS\t.\tGT:PS\t0|1:7",
        "1\t101\t.\tA\tG\t50\tPASS\t.\tGT:PS\t0|0:7",
    ]
    if reverse_dup:
        dup_rows.reverse()
    vcf = tmp_path / f"padded_conflict_{int(reverse_dup)}_{second_gt[0]}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "\n".join(dup_rows)
        + f"\n1\t200\trs1002\tC\tT\t50\tPASS\t.\tGT:PS\t{second_gt}\n",
        encoding="utf-8",
    )

    cv = ClinVarAnnotator(tmp_path, builds=("GRCh38",))
    with cv:
        # Normalized candidate loci watch pos 101 (trimmed from 1:100 CA>CG) and 200
        assert list(cv.plp_phase_candidate_loci("GRCh38")["1"]) == [101, 200]
        res = run_analysis(vcf, VcfParser(), [cv], build_override="GRCh38")
    assert len(res.annotations) == 2
    assert ("1", 101, "A", "G") in res.hom_ref_alleles
    groups = compute_same_gene_het_groups(res.annotations, hom_ref_alleles=res.hom_ref_alleles)
    assert len(groups) == 1
    assert groups[0].phase_status == PHASE_UNKNOWN
    assert groups[0].phase_set is None


def test_padded_hom_ref_rows_never_retain_unwatched_positions_and_sidecar_handles_readonly(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """100 padded 0/0 rows at watched 1:100 retain 0 unwatched keys; sidecar loads without SQL."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.databases.sidecar import sidecar_path
    from allelix.parsers.vcf import VcfParser

    # 1. 100 padded 0/0 rows at watched 1:100 trimming to unwatched 101..200 retain zero keys
    vcf = tmp_path / "padded_100.vcf"
    rows = [f"1\t100\t.\t{'A' * k}A\t{'A' * k}G\t50\tPASS\t.\tGT\t0/0\n" for k in range(1, 101)]
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + "".join(rows),
        encoding="utf-8",
    )
    parser = VcfParser()
    parser.watch_hom_ref_loci({"1": [100]})
    assert list(parser.parse(vcf)) == []
    assert parser.quality_stats.hom_ref_calls == 100
    assert parser.quality_stats.hom_ref_alleles == set()

    # 2. ADR-0071 sidecar stores normalized P/LP loci (padded + reference-carried), loads with
    # zero SQL queries when fresh, and degrades cleanly to SQL on stale/read-only cache dirs.
    cache = tmp_path / "ro_cache"
    cache.mkdir()
    db = cache / "clinvar.GRCh37.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh37"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs1001",
                "1",
                100,
                "CA",
                "CG",
                "Pathogenic",
                "Synthetic",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "1001",
                "Pathogenic",
            ),
            (
                "rs6025",
                "1",
                169519049,
                "T",
                "T",
                "Pathogenic",
                "Factor V Leiden",
                "F5",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "15654",
                "Pathogenic",
            ),
        ],
    )
    conn.commit()
    conn.close()

    with ClinVarAnnotator(cache, builds=("GRCh37",)) as cv:
        assert cv.write_sidecars() == ["clinvar.GRCh37.sqlite.keys"]
    assert sidecar_path(db).is_file()

    # Warm sidecar load uses zero SQLite queries
    with ClinVarAnnotator(cache, builds=("GRCh37",)) as cv_warm:
        monkeypatch.setattr(
            cv_warm, "_connection", lambda _b: pytest.fail("sidecar should satisfy without SQL")
        )
        assert list(cv_warm.plp_phase_candidate_loci("GRCh37")["1"]) == [101, 169519049]

    # Stale / missing sidecar on a read-only cache dir falls back cleanly to SQL with no writes
    sidecar_path(db).write_bytes(b"corrupt")
    cache.chmod(0o555)
    try:
        with ClinVarAnnotator(cache, builds=("GRCh37",)) as cv_ro:
            assert list(cv_ro.plp_phase_candidate_loci("GRCh37")["1"]) == [101, 169519049]
    finally:
        cache.chmod(0o755)


@pytest.mark.parametrize("reverse_dup", [False, True], ids=["het-then-ref", "ref-then-het"])
@pytest.mark.parametrize("second_gt", ["0|1:7", "1|0:7"], ids=["would-be-cis", "would-be-trans"])
def test_padded_ref_carried_and_mixed_clnsig_spelling_clear_phase(
    tmp_path: Path, reverse_dup: bool, second_gt: str
) -> None:
    """Multi-base REF==ALT (CA>CA) and mixed 'Likely pathogenic,_low_penetrance' stay watched."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import run_analysis

    # Case A: multi-base reference-carried CA>CA at 1:100 vs VCF 1:100 CA>CG (0|0:7 + 0|1:7)
    db_a = tmp_path / "case_a"
    db_a.mkdir()
    conn = sqlite3.connect(db_a / "clinvar.GRCh38.sqlite")
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs2001",
                "1",
                100,
                "CA",
                "CA",
                "Pathogenic",
                "Synthetic",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "2001",
                "Pathogenic",
            ),
            (
                "rs2002",
                "1",
                200,
                "C",
                "T",
                "Pathogenic",
                "Synthetic",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "2002",
                "Pathogenic",
            ),
        ],
    )
    conn.commit()
    conn.close()

    dup_a = [
        "1\t100\trs2001\tCA\tCG\t50\tPASS\t.\tGT:PS\t0|1:7",
        "1\t100\trs2001\tCA\tCG\t50\tPASS\t.\tGT:PS\t0|0:7",
    ]
    if reverse_dup:
        dup_a.reverse()
    vcf_a = tmp_path / f"padded_ref_carried_{int(reverse_dup)}_{second_gt[0]}.vcf"
    vcf_a.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "\n".join(dup_a)
        + f"\n1\t200\trs2002\tC\tT\t50\tPASS\t.\tGT:PS\t{second_gt}\n",
        encoding="utf-8",
    )
    with ClinVarAnnotator(db_a, builds=("GRCh38",)) as cv_a:
        assert list(cv_a.plp_phase_candidate_loci("GRCh38")["1"]) == [100, 101, 200]
        res_a = run_analysis(vcf_a, VcfParser(), [cv_a], build_override="GRCh38")
    assert len(res_a.annotations) == 2
    groups_a = compute_same_gene_het_groups(
        res_a.annotations, hom_ref_alleles=res_a.hom_ref_alleles
    )
    assert len(groups_a) == 1
    assert groups_a[0].phase_status == PHASE_UNKNOWN
    assert groups_a[0].phase_set is None

    # Case B: mixed-spelling "Likely pathogenic,_low_penetrance" at 1:101 A>G
    db_b = tmp_path / "case_b"
    db_b.mkdir()
    conn_b = sqlite3.connect(db_b / "clinvar.GRCh38.sqlite")
    conn_b.executescript(CLINVAR_SCHEMA)
    conn_b.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn_b.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs3001",
                "1",
                101,
                "A",
                "G",
                "Likely pathogenic,_low_penetrance",
                "Synthetic",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "3001",
                "Likely pathogenic, low penetrance",
            ),
            (
                "rs3002",
                "1",
                200,
                "C",
                "T",
                "Pathogenic",
                "Synthetic",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "3002",
                "Pathogenic",
            ),
        ],
    )
    conn_b.commit()
    conn_b.close()

    dup_b = [
        "1\t101\trs3001\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:7",
        "1\t101\trs3001\tA\tG\t50\tPASS\t.\tGT:PS\t0|0:7",
    ]
    if reverse_dup:
        dup_b.reverse()
    vcf_b = tmp_path / f"mixed_clnsig_{int(reverse_dup)}_{second_gt[0]}.vcf"
    vcf_b.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "\n".join(dup_b)
        + f"\n1\t200\trs3002\tC\tT\t50\tPASS\t.\tGT:PS\t{second_gt}\n",
        encoding="utf-8",
    )
    with ClinVarAnnotator(db_b, builds=("GRCh38",)) as cv_b:
        assert list(cv_b.plp_phase_candidate_loci("GRCh38")["1"]) == [101, 200]
        res_b = run_analysis(vcf_b, VcfParser(), [cv_b], build_override="GRCh38")
    assert len(res_b.annotations) == 2
    groups_b = compute_same_gene_het_groups(
        res_b.annotations, hom_ref_alleles=res_b.hom_ref_alleles
    )
    assert len(groups_b) == 1
    assert groups_b[0].phase_status == PHASE_UNKNOWN
    assert groups_b[0].phase_set is None


def test_same_gene_hets_display_label_and_allele_key_edge_branches() -> None:
    """Cover unplaced/empty display labels and deduplicated record_key + locus allele keys."""
    from allelix.reports.same_gene_hets import (
        SameGeneHetVariant,
        _variant_display_label,
        annotation_vcf_allele_keys,
    )

    unplaced_ref = SameGeneHetVariant(
        rsid="",
        chromosome="",
        position=None,
        ref="G",
        alt="A",
        genotype="G/A",
        significance="clinvar_pathogenic",
        condition="Cond",
        review_status="",
        magnitude=5.0,
        phased=False,
        phase_set=None,
        haplotype=None,
    )
    assert _variant_display_label(unplaced_ref) == "G>A"

    unplaced_alt_only = SameGeneHetVariant(
        rsid="",
        chromosome="",
        position=None,
        ref="",
        alt="A",
        genotype="G/A",
        significance="clinvar_pathogenic",
        condition="Cond",
        review_status="",
        magnitude=5.0,
        phased=False,
        phase_set=None,
        haplotype=None,
    )
    assert _variant_display_label(unplaced_alt_only) == "A"

    empty_var = SameGeneHetVariant(
        rsid="",
        chromosome="",
        position=None,
        ref="",
        alt="",
        genotype="G/A",
        significance="clinvar_pathogenic",
        condition="Cond",
        review_status="",
        magnitude=5.0,
        phased=False,
        phase_set=None,
        haplotype=None,
    )
    assert _variant_display_label(empty_var) == "variant"

    # record_key and locus matching the same trimmed allele deduplicate cleanly.
    ann = _clinvar_ann(rsid="rs1", gene="CFTR", chrom="7", pos=100, ref="G", alt="A")
    ann.record_key = ("chr7", 100, "G", "A")
    assert annotation_vcf_allele_keys(ann) == (("7", 100, "G", "A"),)

    # Reference-carried allele with duplicate carried_alleles deduplicates cleanly.
    ref_ann = Annotation(
        rsid="rs2",
        source="clinvar",
        gene="F5",
        significance="clinvar_pathogenic",
        category="clinical",
        condition="Thrombophilia",
        description="Pathogenic",
        attribution="ClinVar",
        genotype_match="T/C",
        alt="T",
        locus=("1", 200),
        locus_ref="T",
        magnitude=5.0,
        reference_carries_alt=True,
        carried_alleles=("C", "C", "T", "-"),
    )
    assert annotation_vcf_allele_keys(ref_ann) == (("1", 200, "T", "C"),)


def test_html_hides_acmg_toggle_when_no_acmg_findings_and_spanning_del_text(
    tmp_path: Path,
) -> None:
    """HTML hides the ACMG SF filter toggle when zero findings belong to ACMG SF."""
    from allelix.reports.high_value import _REASON_TEXT

    assert _REASON_TEXT["spanning_deletion"] == "overlapped by a spanning deletion"

    non_acmg_ann = _clinvar_ann(
        rsid="rs1801133", gene="MTHFR", chrom="1", pos=11796321, ref="G", alt="A"
    )
    res = AnalysisResult(
        file_path=tmp_path / "sample.vcf",
        sample_id="S1",
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=1,
        skipped_count=0,
        annotators_used=[("clinvar", "20260101")],
        annotations=[non_acmg_ann],
    )
    html_out = tmp_path / "methylation_report.html"
    render_html(res, output_path=html_out)
    html_text = html_out.read_text(encoding="utf-8")
    assert 'id="acmg-filter"' not in html_text
    assert 'id="variant-table"' in html_text
