# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Executable non-diagnostic wording & printable HTML summary guard tests.

Enforces the strict research / educational framing policy across CLI help,
rendered HTML reports (including 1-Page Printable Summary, ACMG SF panel,
and same-gene heterozygous groups), packaged JSON schemas, and YAML data
files: positive medical/diagnostic claims must never ship, while negated
disclaimers (e.g. "not a medical test or diagnosis") remain permitted.
"""

from __future__ import annotations

import re
from importlib import resources
from typing import TYPE_CHECKING

import click
import pytest
from click.testing import CliRunner

from allelix.cli import main
from allelix.models import Annotation
from allelix.reports._pipeline import AnalysisResult
from allelix.reports.html import render_html
from allelix.reports.panels import load_builtin_panel

if TYPE_CHECKING:
    from pathlib import Path


# Positive diagnostic/medical claim patterns prohibited across user-facing surfaces.
# Negated disclaimer forms ("not a medical test or diagnosis",
# "not a medical test or diagnostic tool", "not medical advice",
# "not a clinical screening panel") are explicitly excluded via negative lookbehind.
_PROHIBITED_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("doctor-ready claim", re.compile(r"\bdoctor[- ]ready\b", re.IGNORECASE)),
    ("clinician-ready claim", re.compile(r"\bclinician[- ]ready\b", re.IGNORECASE)),
    (
        "positive medical advice claim",
        re.compile(r"(?<!not )(?<!not give )(?<!not provide )\bmedical advice\b", re.IGNORECASE),
    ),
    (
        "positive clinical screening claim",
        re.compile(r"(?<!not a )(?<!not )\bclinical screening\b", re.IGNORECASE),
    ),
    (
        "order confirmation testing claim",
        re.compile(r"\border confirmation testing\b", re.IGNORECASE),
    ),
    (
        "positive diagnostic tool/report claim",
        re.compile(
            r"(?<!not a )(?<!not )(?<!non-)\bdiagnostic (?:tool|report|result|test|panel)\b",
            re.IGNORECASE,
        ),
    ),
)

_EXT_LINK_RE = re.compile(r"<a\b[^>]*\bhref=['\"]https?://[^>]*>", re.IGNORECASE)


def _assert_no_prohibited_claims(text: str, label: str) -> None:
    for name, pattern in _PROHIBITED_PATTERNS:
        m = pattern.search(text)
        assert m is None, f"Prohibited {name} found in {label}: {m.group(0)!r}"


def _collect_cli_help_texts() -> list[tuple[str, str]]:
    runner = CliRunner()
    out: list[tuple[str, str]] = []

    def walk(cmd: click.Command, prefix: list[str]) -> None:
        res = runner.invoke(main, [*prefix, "--help"])
        assert res.exit_code == 0, f"{prefix} --help failed: {res.output}"
        out.append(("allelix " + " ".join(prefix) if prefix else "allelix", res.output))
        if isinstance(cmd, click.Group):
            for name in sorted(cmd.commands):
                sub = cmd.commands[name]
                walk(sub, [*prefix, name])

    walk(main, [])
    return out


def test_wording_guard_catches_positive_claims_and_permits_negated_disclaimers() -> None:
    # Control: negated disclaimer passes
    _assert_no_prohibited_claims(
        "Research & educational reference summary — not a medical test or diagnosis. "
        "Informational only — not a diagnostic tool, not a clinical screening panel.",
        "negated-control",
    )
    # Control: every positive claim fails
    for bad in (
        "Print this doctor-ready summary",
        "Clinician-ready report",
        "Use this medical advice for treatment",
        "This clinical screening panel checks 84 genes",
        "Order confirmation testing immediately",
        "Allelix is a diagnostic report for patients",
    ):
        with pytest.raises(AssertionError):
            _assert_no_prohibited_claims(bad, "positive-control")


def test_all_cli_help_texts_pass_non_diagnostic_wording_guard() -> None:
    texts = _collect_cli_help_texts()
    assert len(texts) >= 10
    for cmd_name, help_text in texts:
        _assert_no_prohibited_claims(help_text, f"CLI help ({cmd_name})")


@pytest.mark.parametrize(
    "filename",
    [
        "high_value_snps.yaml",
        "acmg_sf.yaml",
        "methylation.yaml",
        "report_schema_v19.json",
        "progress_events_schema_v1.json",
    ],
)
def test_packaged_data_and_schema_files_pass_wording_guard(filename: str) -> None:
    res = resources.files("allelix.data").joinpath(filename)
    with resources.as_file(res) as path:
        text = path.read_text(encoding="utf-8")
    _assert_no_prohibited_claims(text, f"allelix/data/{filename}")


def test_printable_summary_html_structure_escaping_links_and_wording(tmp_path: Path) -> None:
    p = tmp_path / "sample.vcf"
    p.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
    anns = [
        Annotation(
            source="clinvar",
            rsid="rs80357906",
            significance="clinvar_pathogenic",
            category="clinical",
            magnitude=9.5,
            description="ClinVar: Hereditary breast cancer",
            attribution="ClinVar",
            genotype_match="AG",
            references=["clinvar:allele/17677"],
            condition='Hereditary breast <cancer> & "ovarian"',
            gene="BRCA1",
            review_status="reviewed by expert panel",
            aggregate_review_status="reviewed by expert panel",
            alt="G",
            allele_frequency=0.00012,
            clinvar_allele_af=0.00009,
            consequence={
                "transcript": "ENST00000357654.9",
                "hgvsc": "c.5266dup",
                "hgvsp": "p.Gln1756ProfsTer74",
            },
            locus_ref="A",
            carried_alleles=("A", "G"),
            locus=("17", 43057062),
        ),
        # Second het P/LP in BRCA1 to also exercise same-gene het block in print summary
        Annotation(
            source="clinvar",
            rsid="rs80357914",
            significance="clinvar_likely_pathogenic",
            category="clinical",
            magnitude=8.5,
            description="ClinVar: Hereditary breast cancer",
            attribution="ClinVar",
            genotype_match="CT",
            references=["clinvar:allele/17678"],
            condition="Hereditary breast cancer",
            gene="BRCA1",
            review_status="criteria provided, multiple submitters, no conflicts",
            aggregate_review_status="criteria provided, multiple submitters, no conflicts",
            alt="T",
            locus_ref="C",
            carried_alleles=("C", "T"),
            locus=("17", 43091434),
        ),
        # 1-star ClinVar P/LP must NOT appear in >= 2-star printable ClinVar table
        Annotation(
            source="clinvar",
            rsid="rs123456",
            significance="clinvar_pathogenic",
            category="clinical",
            magnitude=9.0,
            description="ClinVar: Single submitter entry",
            attribution="ClinVar",
            genotype_match="AG",
            references=["clinvar:allele/99999"],
            condition="Single submitter condition",
            gene="LDLR",
            review_status="criteria provided, single submitter",
            aggregate_review_status="criteria provided, single submitter",
            alt="G",
            locus_ref="A",
            carried_alleles=("A", "G"),
            locus=("19", 11100000),
        ),
        # ClinPGx Level 1A entry SHOULD appear in printable summary
        Annotation(
            source="pharmgkb",
            rsid="rs4244285",
            significance="pharmgkb_loe_1a",
            category="pharma",
            magnitude=6.5,
            description="ClinPGx Level 1A: Clopidogrel metabolism <test>",
            attribution="ClinPGx",
            genotype_match="GA",
            references=["pharmgkb:annotation/1447954390"],
            gene="CYP2C19",
            alt="A",
            locus_ref="G",
            carried_alleles=("G", "A"),
            locus=("10", 94781859),
        ),
    ]
    result = AnalysisResult(
        file_path=p,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=4,
        skipped_count=0,
        annotations=anns,
        annotators_used=[("clinvar", "2026-01-01"), ("pharmgkb", "2026-01-01")],
        sample_id="SAMPLE1",
    )
    out = tmp_path / "printable.html"
    panel = load_builtin_panel("acmg-sf")
    render_html(result, output_path=out, panel_info=panel.to_metadata_dict())
    html_text = out.read_text(encoding="utf-8")

    # @media print rules and print summary container present
    assert "@media print" in html_text
    assert 'id="print-summary"' in html_text
    assert 'id="print-summary-btn"' in html_text
    assert "ClinVar ID (VariationID) &amp; Stars" in html_text
    assert "VCV000017677" in html_text
    assert "ENST00000357654.9: c.5266dup / p.Gln1756ProfsTer74" in html_text
    assert "AF 0.00012, FAF95 9e-05" in html_text
    assert "LEVEL 1A" in html_text
    assert "Research &amp; educational reference summary — not a medical test or diagnosis." in (
        html_text
    )

    # 1-star ClinVar entry (VCV000099999) is excluded from >= 2-star printable summary block
    summary_start = html_text.index('id="print-summary"')
    summary_end = html_text.index("</details>", summary_start)
    summary_html = html_text[summary_start:summary_end]
    assert "VCV000017677" in summary_html
    assert "VCV000017678" in summary_html
    assert "VCV000099999" not in summary_html
    assert "&lt;test&gt;" in summary_html
    assert "<test>" not in summary_html

    # Every external <a> tag across the entire HTML report keeps #4 hardening
    for tag in _EXT_LINK_RE.findall(html_text):
        assert 'target="_blank"' in tag or "target='_blank'" in tag, tag
        assert 'rel="noopener noreferrer"' in tag or "rel='noopener noreferrer'" in tag, tag

    # Full rendered HTML passes the non-diagnostic wording guard
    _assert_no_prohibited_claims(html_text, "rendered HTML report")


def test_html_print_summary_zero_findings_acmg_multigene_mane_hgvs_and_escaping(
    tmp_path: Path,
) -> None:
    p = tmp_path / "empty.vcf"
    p.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")

    # 1. Zero-finding HTML report: print button + beforeprint/afterprint must sit ABOVE
    # `if (!tbody) return;` so Ctrl+P / Print button work with zero findings.
    empty_res = AnalysisResult(
        file_path=p,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=10,
        skipped_count=0,
        annotations=[],
        annotators_used=[("clinvar", "2026-01-01")],
        sample_id="EMPTY",
    )
    empty_out = tmp_path / "empty.html"
    render_html(
        empty_res,
        output_path=empty_out,
        panel_info={"name": "custom", "title": "Custom List", "gene_count": "<b>84</b>"},
    )
    empty_html = empty_out.read_text(encoding="utf-8")
    guard_idx = empty_html.index("if (!tbody) return;")
    assert empty_html.index("beforeprint") < guard_idx
    assert empty_html.index("afterprint") < guard_idx
    assert empty_html.index("print-summary-btn") < guard_idx
    # @media print rules: JS-disabled ::details-content reveal + hide .same-gene-hets & .education
    media_print = empty_html[empty_html.index("@media print") :]
    assert ".print-summary-details::details-content" in media_print
    assert "content-visibility: visible !important;" in media_print
    assert ".same-gene-hets" in media_print
    assert ".education" in media_print
    # Print button calls window.print() only (does not mutate printDetails.open before beforeprint)
    btn_block = empty_html[empty_html.index("printBtn.addEventListener") : guard_idx]
    assert "window.print();" in btn_block
    assert "printDetails.open" not in btn_block
    # Panel gene_count is HTML-escaped
    assert "&lt;b&gt;84&lt;/b&gt; genes" in empty_html
    assert "<b>84</b> genes" not in empty_html

    # 2. Multi-gene ACMG SF tagging, pre-prefixed MANE hgvsc, and combined/low-penetrance P/LP
    anns = [
        Annotation(
            source="clinvar",
            rsid="rs80357906",
            significance="clinvar_pathogenic/likely_pathogenic",
            category="clinical",
            magnitude=9.0,
            description="ClinVar: Hereditary breast cancer",
            attribution="ClinVar",
            genotype_match="AG",
            references=["clinvar:allele/17677"],
            condition="Hereditary breast cancer",
            gene="BRCA1;NBR2",
            review_status="reviewed by expert panel",
            aggregate_review_status="reviewed by expert panel",
            alt="G",
            consequence={
                "transcript": "ENST00000357654.9",
                "hgvsc": "ENST00000357654.9:c.5266dup",
                "hgvsp": "p.Gln1756ProfsTer74",
            },
            locus_ref="A",
            carried_alleles=("A", "G"),
            locus=("17", 43057062),
        ),
        Annotation(
            source="clinvar",
            rsid="rs777001",
            significance="clinvar_pathogenic,_low_penetrance",
            category="clinical",
            magnitude=7.5,
            description="ClinVar: Low penetrance variant",
            attribution="ClinVar",
            genotype_match="CT",
            references=["clinvar:allele/55555"],
            condition="Low penetrance risk",
            gene="HFE",
            review_status="criteria provided, multiple submitters, no conflicts",
            aggregate_review_status="criteria provided, multiple submitters, no conflicts",
            alt="T",
            locus_ref="C",
            carried_alleles=("C", "T"),
            locus=("6", 26093141),
        ),
        Annotation(
            source="gwas",
            rsid="rs6511720",
            significance="gwas_association",
            category="trait",
            magnitude=3.5,
            description="GWAS: LDL cholesterol",
            attribution="GWAS Catalog",
            genotype_match="GT",
            gene="LDLR, SMARCA4",
            alt="T",
            locus_ref="G",
            carried_alleles=("G", "T"),
            locus=("19", 11091630),
        ),
    ]
    res = AnalysisResult(
        file_path=p,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=3,
        skipped_count=0,
        annotations=anns,
        annotators_used=[("clinvar", "2026-01-01"), ("gwas", "2026-01-01")],
        sample_id="MULTI",
    )
    multi_out = tmp_path / "multi.html"
    render_html(res, output_path=multi_out)
    multi_html = multi_out.read_text(encoding="utf-8")

    # Both BRCA1;NBR2 (ClinVar) and LDLR, SMARCA4 (GWAS) match ACMG SF via gene_tokens
    assert multi_html.count('data-acmg="1"') >= 2
    # Pre-prefixed hgvsc does not double the transcript ID
    assert "ENST00000357654.9: c.5266dup / p.Gln1756ProfsTer74" in multi_html
    assert "ENST00000357654.9: ENST00000357654.9:" not in multi_html
    # Combined P/LP and low-penetrance P/LP both appear in printable summary with padded VCV
    summary_start = multi_html.index('id="print-summary"')
    summary_end = multi_html.index("</details>", summary_start)
    summary_html = multi_html[summary_start:summary_end]
    assert "VCV000017677" in summary_html
    assert "VCV000055555" in summary_html


@pytest.mark.parametrize("reverse_order", [False, True], ids=["forward", "reversed"])
def test_printable_summary_deletions_aggregate_stars_unchecked_and_faf95(
    tmp_path: Path, reverse_order: bool
) -> None:
    """REF-aware dedup, strict aggregate stars, unchecked sites, and allele-verified FAF95."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION, GNOMAD_SCHEMA_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA, GNOMAD_SCHEMA
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import run_analysis
    from allelix.reports.high_value import UNCHECKED_DI_CALL, UncheckedSite

    p = tmp_path / "del.vcf"
    p.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")

    # 1. Distinct deletions AC>A and ACG>A at the same locus & rsID, plus un-aggregated 3-star row.
    del_ac = Annotation(
        source="clinvar",
        rsid="rs555",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="ClinVar: Deletion 1",
        attribution="ClinVar",
        genotype_match="AC/A",
        references=["clinvar:allele/10001"],
        condition="Condition 1",
        gene="CFTR",
        review_status="reviewed by expert panel",
        aggregate_review_status="reviewed by expert panel",
        alt="A",
        locus_ref="AC",
        carried_alleles=("AC", "A"),
        locus=("7", 1000),
    )
    del_acg = Annotation(
        source="clinvar",
        rsid="rs555",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="ClinVar: Deletion 2",
        attribution="ClinVar",
        genotype_match="ACG/A",
        references=["clinvar:allele/10002"],
        condition="Condition 2",
        gene="CFTR",
        review_status="reviewed by expert panel",
        aggregate_review_status="reviewed by expert panel",
        alt="A",
        locus_ref="ACG",
        carried_alleles=("ACG", "A"),
        locus=("7", 1000),
    )
    # Empty aggregate_review_status with expert-panel per-submission status must be excluded.
    unaggregated = Annotation(
        source="clinvar",
        rsid="rs888",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="ClinVar: Unaggregated",
        attribution="ClinVar",
        genotype_match="AG",
        references=["clinvar:allele/30003"],
        condition="Unaggregated condition",
        gene="LDLR",
        review_status="reviewed by expert panel",
        aggregate_review_status="",
        alt="G",
        locus_ref="A",
        carried_alleles=("A", "G"),
        locus=("19", 11100000),
    )
    anns = [del_acg, del_ac, unaggregated] if reverse_order else [del_ac, del_acg, unaggregated]
    res = AnalysisResult(
        file_path=p,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=3,
        skipped_count=0,
        annotations=anns,
        annotators_used=[("clinvar", "2026-01-01")],
        sample_id="S1",
    )
    out = tmp_path / f"del_{int(reverse_order)}.html"
    unchecked = [
        UncheckedSite(
            rsid="i4000378",
            gene="BRCA1",
            name="5382insC",
            reason=UNCHECKED_DI_CALL,
            call="D/D",
            high_value=True,
        )
    ]
    render_html(
        res,
        output_path=out,
        high_value_unchecked_sites=unchecked,
        high_value_unchecked_counts=["2 other vendor probes at P/LP loci"],
    )
    html_text = out.read_text(encoding="utf-8")
    summary_start = html_text.index('id="print-summary"')
    summary_end = html_text.index("</details>", summary_start)
    summary_html = html_text[summary_start:summary_end]
    assert "VCV000010001" in summary_html
    assert "VCV000010002" in summary_html
    assert "VCV000030003" not in summary_html
    assert "BRCA1 5382insC (i4000378)" in summary_html
    assert "2 other vendor probes at P/LP loci" in summary_html

    # 2. Zero-finding ACMG report STILL prints named high-value unchecked sites in #print-summary
    empty_res = AnalysisResult(
        file_path=p,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=1,
        skipped_count=0,
        annotations=[],
        annotators_used=[("clinvar", "2026-01-01")],
        sample_id="ZERO",
    )
    zero_out = tmp_path / f"zero_{int(reverse_order)}.html"
    panel = load_builtin_panel("acmg-sf")
    render_html(
        empty_res,
        output_path=zero_out,
        genes=panel.genes,
        panel_info=panel.to_metadata_dict(),
        high_value_unchecked_sites=unchecked,
    )
    zero_html = zero_out.read_text(encoding="utf-8")
    zs = zero_html[
        zero_html.index('id="print-summary"') : zero_html.index(
            "</details>", zero_html.index('id="print-summary"')
        )
    ]
    assert "BRCA1 5382insC (i4000378)" in zs

    # 3. Allele-verified FAF95 display for >=2-star ClinVar row without mutating clinvar_allele_af.
    if not reverse_order:
        cache = tmp_path / "cache"
        cache.mkdir()
        cv_db = cache / "clinvar.GRCh38.sqlite"
        conn = sqlite3.connect(cv_db)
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
                "rs80357906",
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
        )
        conn.commit()
        conn.close()

        gn_db = cache / "gnomad.sqlite"
        gconn = sqlite3.connect(gn_db)
        gconn.executescript(GNOMAD_SCHEMA)
        gconn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                "gnomad",
                "https://example.org/gnomad",
                "4.1",
                "2026-01-01T00:00:00Z",
                1,
                f"sv:{GNOMAD_SCHEMA_VERSION}",
            ),
        )
        gconn.execute(
            "INSERT INTO gnomad_frequencies "
            "(chrom, pos, ref, alt, rsid, af, af_popmax, faf95_max) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            ("17", 43057062, "A", "G", "rs80357906", 0.00012, 0.00025, 0.00009),
        )
        gconn.commit()
        gconn.close()

        sample_vcf = tmp_path / "brca1_gnomad.vcf"
        sample_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr17,length=83257441>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "17\t43057062\trs80357906\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
            encoding="utf-8",
        )
        cv = ClinVarAnnotator(cache, builds=("GRCh38",))
        gn = GnomadAnnotator(cache)
        with cv, gn:
            enriched = run_analysis(
                sample_vcf, VcfParser(), [cv], build_override="GRCh38", gnomad=gn
            )
        assert len(enriched.annotations) == 1
        ann = enriched.annotations[0]
        # ADR-0052 field stays None for 3-star variant, while internal gnomad_faf95 carries FAF95
        assert ann.clinvar_allele_af is None
        assert ann.gnomad_faf95 == pytest.approx(0.00009)
        faf_out = tmp_path / "faf_print.html"
        render_html(enriched, output_path=faf_out)
        faf_html = faf_out.read_text(encoding="utf-8")
        assert "AF 0.00012, FAF95 9e-05" in faf_html


@pytest.mark.parametrize(
    "rel_path", ["README.md", "docs/formats.md", "docs/migration-v3.md", "examples/README.md"]
)
def test_user_facing_docs_pass_non_diagnostic_wording_guard(rel_path: str) -> None:
    """User-facing repository docs enforce the same non-diagnostic wording contract."""
    from pathlib import Path

    doc_path = Path(__file__).resolve().parents[1] / rel_path
    assert doc_path.is_file(), f"Missing expected doc surface: {doc_path}"
    _assert_no_prohibited_claims(doc_path.read_text(encoding="utf-8"), rel_path)


def test_printable_summary_word_boundary_truncation_and_array_file_header(tmp_path: Path) -> None:
    """Long ClinPGx summaries truncate at word boundaries with '…'; empty sample_id shows File:."""
    from allelix.reports.html import _truncate_words

    # Exact unit checks for _truncate_words
    short = "Short summary within limit."
    assert _truncate_words(short, 140) == short
    exact_140 = "a" * 140
    assert _truncate_words(exact_140, 140) == exact_140
    long_desc = (
        "Patients with the CC genotype may have an increased risk of efavirenz-induced "
        "side effects compared to patients with the TT genotype when treated with standard doses."
    )
    # limit=84/86 would hard-slice mid-word ("side e" / "side eff");
    # word-boundary truncation backs up cleanly to "side…".
    assert long_desc[:84].endswith("side e")
    for lim in (84, 86):
        truncated = _truncate_words(long_desc, lim)
        assert truncated.endswith("side\u2026")
        assert len(truncated) <= lim
        assert "side e" not in truncated
    # Exact boundary where text[limit - 1] is whitespace keeps the preceding word intact
    assert _truncate_words("alpha beta gamma", 11) == "alpha beta\u2026"
    assert _truncate_words("alpha beta", 1) == "\u2026"
    # Single unspaced token over limit still caps cleanly with '…'
    single_token = "X" * 200
    tok_trunc = _truncate_words(single_token, 140)
    assert len(tok_trunc) == 140
    assert tok_trunc.endswith("\u2026")

    # Rendered printable summary on a consumer array file (empty sample_id) + long ClinPGx text
    arr_path = tmp_path / "array_<23andMe>&v5.txt"
    arr_path.write_text("# 23andMe\n", encoding="utf-8")
    pgx_ann = Annotation(
        source="pharmgkb",
        rsid="rs3745274",
        significance="pharmgkb_loe_1b",
        category="pharma",
        magnitude=6.0,
        description=long_desc,
        attribution="ClinPGx",
        genotype_match="TT",
        references=["pharmgkb:annotation/1447954391"],
        gene="CYP2B6",
        alt="T",
        locus_ref="G",
        carried_alleles=("G", "T"),
        locus=("19", 41006936),
    )
    arr_res = AnalysisResult(
        file_path=arr_path,
        parser_name="23andme",
        parser_display_name="23andMe",
        build="GRCh38",
        total_variants=1,
        skipped_count=0,
        annotations=[pgx_ann],
        annotators_used=[("pharmgkb", "2026-01-01")],
        sample_id="",
    )
    out = tmp_path / "array_printable.html"
    render_html(arr_res, output_path=out)
    html_text = out.read_text(encoding="utf-8")
    summary_start = html_text.index('id="print-summary"')
    summary_end = html_text.index("</details>", summary_start)
    summary_html = html_text[summary_start:summary_end]

    # Empty sample_id shows escaped File: <name>, never Sample: (unknown)
    assert "Sample: (unknown)" not in summary_html
    assert "File: array_&lt;23andMe&gt;&amp;v5.txt" in summary_html
    # Long ClinPGx summary truncated cleanly on a word boundary with U+2026 ellipsis
    expected_cell = _truncate_words(long_desc, 140)
    assert expected_cell.endswith("\u2026")
    assert expected_cell in summary_html
    assert long_desc[:140] not in summary_html

    # Control: VCF with non-empty sample_id keeps "Sample: <sample_id>"
    vcf_res = AnalysisResult(
        file_path=arr_path,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=1,
        skipped_count=0,
        annotations=[pgx_ann],
        annotators_used=[("pharmgkb", "2026-01-01")],
        sample_id="NA12878",
    )
    vcf_out = tmp_path / "vcf_printable.html"
    render_html(vcf_res, output_path=vcf_out)
    vcf_html = vcf_out.read_text(encoding="utf-8")
    vcf_start = vcf_html.index('id="print-summary"')
    vcf_end = vcf_html.index("</details>", vcf_start)
    vcf_summary = vcf_html[vcf_start:vcf_end]
    assert "Sample: NA12878" in vcf_summary
    assert "File: array_" not in vcf_summary
