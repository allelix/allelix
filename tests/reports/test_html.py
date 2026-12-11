# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for the HTML report renderer."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from allelix.models import Annotation
from allelix.reports._pipeline import AnalysisResult, BuildDiagnostics
from allelix.reports.html import render_html


def _result(annotations: list[Annotation]) -> AnalysisResult:
    return AnalysisResult(
        file_path=Path("genotype.txt"),
        parser_name="myhappygenes",
        parser_display_name="MyHappyGenes (Tempus)",
        sample_id="MHG_HTML",
        build="GRCh37",
        total_variants=10,
        skipped_count=0,
        annotators_used=[("clinvar", "20260101")],
        annotations=annotations,
    )


def _ann(**overrides) -> Annotation:
    defaults = {
        "source": "clinvar",
        "rsid": "rs1801133",
        "significance": "clinvar_pathogenic",
        "category": "clinical",
        "magnitude": 9.0,
        "description": "ClinVar classifies this allele as Pathogenic",
        "attribution": "ClinVar",
        "genotype_match": "AG",
        "gene": "MTHFR",
        "condition": "MTHFR deficiency",
    }
    defaults.update(overrides)
    return Annotation(**defaults)


# ---- Existing tests (updated for new structure) ----


class TestPanelCoverageHtml:
    """HTML report grows a Panel Coverage section near the top
    when --filter-file supplied a rsid panel."""

    def _result_with_panel(
        self,
        annotations: list[Annotation],
        *,
        panel_rsids: frozenset[str],
        genotyped_panel_rsids: frozenset[str],
        panel_annotated_rsids: frozenset[str],
    ) -> AnalysisResult:
        base = _result(annotations)
        base.panel_rsids = panel_rsids
        base.genotyped_panel_rsids = genotyped_panel_rsids
        base.panel_annotated_rsids = panel_annotated_rsids
        return base

    def test_no_panel_omits_section(self, tmp_path: Path):
        out = tmp_path / "r.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert "Panel coverage" not in body

    def test_section_lists_every_rsid_with_its_state(self, tmp_path: Path):
        out = tmp_path / "r.html"
        result = self._result_with_panel(
            [_ann(rsid="rs1801133")],
            panel_rsids=frozenset({"rs1801133", "rs4680", "rs_nocall", "rs999"}),
            genotyped_panel_rsids=frozenset({"rs1801133", "rs4680", "rs_nocall"}),
            panel_annotated_rsids=frozenset({"rs1801133"}),
        )
        result.no_call_panel_rsids = frozenset({"rs_nocall"})
        result.panel_genotypes = {"rs1801133": "A/G", "rs4680": "C/T", "rs_nocall": "-/-"}
        render_html(result, output_path=out)
        body = out.read_text()
        assert (
            "4 requested: 1 annotated, 1 typed (no annotation), 1 no call, 1 not on chip." in body
        )
        assert "<th>Genotype</th><th>State</th><th>Annotations</th>" in body
        assert "<td><code>rs4680</code></td><td></td><td><code>C/T</code></td>" in body
        assert "<td><code>-/-</code></td><td>no call</td><td>0</td>" in body
        assert "<td><code>rs999</code></td><td></td><td></td><td>not on chip</td>" in body

    def test_vcf_input_says_not_in_file(self, tmp_path: Path):
        out = tmp_path / "r.html"
        result = self._result_with_panel(
            [],
            panel_rsids=frozenset({"rs999"}),
            genotyped_panel_rsids=frozenset(),
            panel_annotated_rsids=frozenset(),
        )
        result.parser_name = "vcf"
        render_html(result, output_path=out)
        body = out.read_text()
        assert (
            "1 requested: 0 annotated, 0 typed (no annotation), 0 no call, 1 not in file." in body
        )
        assert "may be reference at that position" in body
        assert "not on chip" not in body


class TestRenderHtml:
    def test_writes_self_contained_file(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert body.startswith("<!DOCTYPE html>")
        assert "<style>" in body
        assert '<link rel="stylesheet"' not in body
        assert "<script src=" not in body

    def test_disclaimer_present(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert "Informational only" in body
        assert "not medical advice" in body

    def test_attribution_visible(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert "ClinVar" in body
        assert "rs1801133" in body
        assert "MTHFR" in body

    def test_html_escapes_user_supplied_strings(self, tmp_path: Path):
        evil = _ann(condition='<script>alert("xss")</script>')
        out = tmp_path / "report.html"
        render_html(_result([evil]), output_path=out)
        body = out.read_text()
        html_part = body.split('<script id="variant-data"')[0]
        assert "<script>alert" not in html_part
        assert "&lt;script&gt;" in body
        assert "</script>" not in body.split('<script id="variant-data"')[1].split("</script>")[0]

    def test_empty_annotations(self, tmp_path: Path):
        out = tmp_path / "report.html"
        count = render_html(_result([]), output_path=out)
        assert count == 0
        body = out.read_text()
        assert "No annotations" in body

    def test_min_magnitude_filter(self, tmp_path: Path):
        anns = [_ann(rsid="lo", magnitude=2.0), _ann(rsid="hi", magnitude=8.0)]
        out = tmp_path / "report.html"
        count = render_html(_result(anns), output_path=out, min_magnitude=5.0)
        assert count == 1
        body = out.read_text()
        assert "hi" in body
        assert ">lo<" not in body

    def test_genes_filter(self, tmp_path: Path):
        anns = [_ann(rsid="m", gene="MTHFR"), _ann(rsid="b", gene="BRCA1")]
        out = tmp_path / "report.html"
        render_html(_result(anns), output_path=out, genes={"MTHFR"})
        body = out.read_text()
        assert "MTHFR" in body
        assert ">BRCA1<" not in body


class TestEducationSection:
    def test_education_section_present(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert "Reading This Report" in body

    def test_education_pseudogene_warning(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        assert "cross-hybridize" in out.read_text()

    def test_education_carrier_vs_affected(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        assert "Carrier vs. affected" in out.read_text()

    def test_education_confirmatory_testing(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        assert "Confirmatory testing" in out.read_text()


def _diag(**overrides) -> BuildDiagnostics:
    fields = {
        "effective_build": "GRCh37",
        "source": "seeds",
        "file_label": "GRCh37",
        "detected_build": "GRCh37",
        "matched_count": 5,
        "inspected_count": 5,
        "position_confident": True,
    }
    fields.update(overrides)
    return BuildDiagnostics(**fields)


class TestBuildMismatchBanner:
    def test_no_banner_without_mismatch(self, tmp_path: Path):
        r = _result([_ann()])
        r.build_diagnostics = _diag()
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        assert "Build mismatch" not in out.read_text()

    def test_banner_on_mismatch(self, tmp_path: Path):
        r = _result([_ann()])
        r.build_diagnostics = _diag(
            effective_build="GRCh38", detected_build="GRCh38", label_overridden=True
        )
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "Build mismatch" in body
        assert "the file says GRCh37, but its known-SNP positions say GRCh38 (5/5)" in body
        assert "notice-warn" in body

    def test_banner_on_build_against_tentative_seeds(self, tmp_path: Path):
        r = _result([_ann()])
        r.build_diagnostics = _diag(
            source="override",
            file_label=None,
            detected_build="GRCh38",
            matched_count=2,
            inspected_count=2,
            position_confident=False,
        )
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "<strong>Build warning.</strong> --build grch37 was given" in body
        assert "tentatively say GRCh38 (2/2)" in body

    def test_tentative_grch36_mismatch_is_not_described_as_authoritative(self, tmp_path: Path):
        r = _result([_ann()])
        r.build_diagnostics = _diag(
            effective_build="GRCh36",
            detected_build="GRCh36",
            matched_count=3,
            inspected_count=4,
            position_confident=False,
            label_overridden=True,
            tentative_grch36=True,
        )
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "known-SNP positions tentatively say GRCh36 (3/4)" in body
        assert "positions say GRCh36" not in body

    def test_tie_shows_the_inconclusive_notice(self, tmp_path: Path):
        r = _result([_ann()])
        r.build_diagnostics = _diag(
            source="contig_lengths",
            detected_build=None,
            matched_count=0,
            inspected_count=4,
            position_confident=False,
            tied_builds=("GRCh37", "GRCh38"),
            tied_votes=2,
        )
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "Build evidence inconclusive." in body
        assert "tied between GRCh37 and GRCh38 (2 each of 4)" in body
        assert (
            "Using GRCh37, which the contig lengths decide; it is one of the tied builds." in body
        )

    def test_grch36_tie_mismatch_banner(self, tmp_path: Path):
        r = _result([_ann()])
        r.build_diagnostics = _diag(
            effective_build="GRCh36",
            detected_build=None,
            matched_count=0,
            inspected_count=4,
            position_confident=False,
            label_overridden=True,
            tentative_grch36=True,
            tied_builds=("GRCh36", "GRCh38"),
            tied_votes=2,
        )
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "known-SNP positions are tied between GRCh36 and GRCh38" in body
        assert "Using GRCh36 as the safe choice" in body
        assert "Build evidence inconclusive." in body

    def test_no_banner_with_override(self, tmp_path: Path):
        r = _result([_ann()])
        r.build_diagnostics = _diag(
            effective_build="GRCh38", detected_build=None, source="override"
        )
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        assert "Build mismatch" not in out.read_text()

    @pytest.mark.parametrize(
        ("source", "label"),
        [
            ("override", "forced with --build"),
            ("contig_lengths", "from the contig lengths"),
            ("default", "format default; the file states no build"),
        ],
    )
    def test_build_card_shows_the_source(self, tmp_path: Path, source: str, label: str):
        r = _result([_ann()])
        r.build_diagnostics = _diag(source=source)
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        assert f'<div class="build-source">{label}</div>' in out.read_text()

    def test_no_banner_without_diagnostics(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        assert "Build mismatch" not in out.read_text()


class TestLicenseAttributions:
    def _result_with_annotators(self, annotators: list[tuple[str, str | None]]) -> AnalysisResult:
        return AnalysisResult(
            file_path=Path("genotype.txt"),
            parser_name="myhappygenes",
            parser_display_name="MyHappyGenes (Tempus)",
            sample_id="MHG_LICENSE",
            build="GRCh37",
            total_variants=10,
            skipped_count=0,
            annotators_used=annotators,
            annotations=[_ann()],
        )

    def test_pharmgkb_attribution_present(self, tmp_path: Path):
        r = self._result_with_annotators([("clinvar", "20260101"), ("pharmgkb", "2026-01")])
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "ClinPGx" in body
        assert "CC BY-SA 4.0" in body

    def test_snpedia_attribution_present(self, tmp_path: Path):
        r = self._result_with_annotators([("clinvar", "20260101"), ("snpedia", None)])
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "SNPedia" in body
        assert "CC BY-NC-SA 3.0 US" in body

    def test_gnomad_attribution_present(self, tmp_path: Path):
        r = self._result_with_annotators([("clinvar", "20260101"), ("gnomad", "4.1")])
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "ODbL" in body
        assert "gnomAD" in body

    def test_gwas_attribution_present(self, tmp_path: Path):
        r = self._result_with_annotators([("clinvar", "20260101"), ("gwas", "2026-01")])
        out = tmp_path / "report.html"
        render_html(r, output_path=out)
        body = out.read_text()
        assert "NHGRI-EBI GWAS Catalog" in body


class TestReputeClassification:
    def test_pathogenic_is_bad(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann(significance="clinvar_pathogenic")]), output_path=out)
        body = out.read_text()
        assert "badge-bad" in body
        assert "pill-bad" in body

    def test_benign_is_good(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann(significance="clinvar_benign")]), output_path=out)
        body = out.read_text()
        assert "badge-good" in body
        assert "pill-good" in body

    def test_vus_is_neutral(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(
            _result([_ann(significance="clinvar_uncertain_significance")]),
            output_path=out,
        )
        body = out.read_text()
        assert "badge-neutral" in body
        assert "pill-neutral" in body

    def test_snpedia_bad(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann(significance="snpedia_bad")]), output_path=out)
        assert "badge-bad" in out.read_text()

    def test_snpedia_good(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann(significance="snpedia_good")]), output_path=out)
        assert "badge-good" in out.read_text()


# ---- New tests for v1.8.0 redesign ----


class TestHtmlFiveColumns:
    def test_html_five_columns(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        thead = body.split("<thead>")[1].split("</thead>")[0]
        th_count = thead.count("<th")
        assert th_count == 5


class TestHtmlNoHorizontalScroll:
    def test_no_page_level_overflow_x(self, tmp_path: Path) -> None:
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        css_match = re.search(r"<style>(.*?)</style>", out.read_text(encoding="utf-8"), re.DOTALL)
        assert css_match is not None
        css = css_match.group(1)
        # Only the panel-coverage scroll wrapper uses overflow-x: auto; the page and
        # interactive variant table never horizontally scroll.
        without_panel_wrap = re.sub(r"\.panel-coverage-wrap\s*\{[^}]*\}", "", css)
        assert "overflow-x" not in without_panel_wrap


class TestHtmlVariantGrouping:
    def test_two_annotations_same_variant_one_row(self, tmp_path: Path):
        anns = [
            _ann(source="clinvar", attribution="ClinVar", magnitude=9.0),
            _ann(
                source="snpedia", attribution="SNPedia", magnitude=4.0, significance="snpedia_bad"
            ),
        ]
        out = tmp_path / "report.html"
        render_html(_result(anns), output_path=out)
        body = out.read_text()
        tbody = body.split("<tbody>")[1].split("</tbody>")[0]
        tr_count = tbody.count("<tr ")
        assert tr_count == 1

    def test_different_variants_different_rows(self, tmp_path: Path):
        anns = [
            _ann(rsid="rs1", genotype_match="AG"),
            _ann(rsid="rs2", genotype_match="CC"),
        ]
        out = tmp_path / "report.html"
        render_html(_result(anns), output_path=out)
        body = out.read_text()
        tbody = body.split("<tbody>")[1].split("</tbody>")[0]
        tr_count = tbody.count("<tr ")
        assert tr_count == 2


class TestHtmlDataAttributes:
    def test_data_attributes_present(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert "data-row-id=" in body
        assert "data-magnitude=" in body
        assert "data-gene=" in body
        assert "data-genotype=" in body
        assert "data-repute=" in body
        assert "data-search-text=" in body


class TestHtmlVariantDataJson:
    def _extract_json(self, html_body: str) -> list:
        start = html_body.index('id="variant-data"')
        json_start = html_body.index(">", start) + 1
        json_end = html_body.index("</script>", json_start)
        raw = html_body[json_start:json_end].replace("<\\/", "</")
        return json.loads(raw)

    def test_variant_data_json(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        data = self._extract_json(out.read_text())
        assert isinstance(data, list)
        assert len(data) == 1
        entry = data[0]
        assert "rsid" in entry
        assert "gene" in entry
        assert "genotype" in entry
        assert "zygosity" in entry
        assert "annotations" in entry
        assert len(entry["annotations"]) >= 1

    def test_enrichment_fields_numeric(self, tmp_path: Path):
        ann = _ann(
            allele_frequency=0.23,
            am_pathogenicity=0.057,
            am_class="likely_benign",
            cadd_phred=38.0,
        )
        out = tmp_path / "report.html"
        render_html(_result([ann]), output_path=out)
        data = self._extract_json(out.read_text())
        v = data[0]
        assert v["allele_frequency"] == 0.23
        assert isinstance(v["allele_frequency"], float)
        assert v["am_pathogenicity"] == 0.057
        assert isinstance(v["am_pathogenicity"], float)
        assert v["am_class"] == "likely_benign"
        assert v["cadd_phred"] == 38.0
        assert isinstance(v["cadd_phred"], float)
        a = v["annotations"][0]
        assert "allele_frequency" not in a
        assert "am_pathogenicity" not in a
        assert "cadd_phred" not in a


class TestHtmlSearchTextAllSources:
    def test_search_text_contains_all_sources(self, tmp_path: Path):
        anns = [
            _ann(source="clinvar", attribution="ClinVar"),
            _ann(
                source="snpedia", attribution="SNPedia", magnitude=4.0, significance="snpedia_bad"
            ),
        ]
        out = tmp_path / "report.html"
        render_html(_result(anns), output_path=out)
        body = out.read_text()
        # Find data-search-text attribute value
        idx = body.index("data-search-text=")
        search_text = body[idx : idx + 500]
        assert "clinvar" in search_text
        assert "snpedia" in search_text


class TestHtmlSidebarExists:
    def test_sidebar_elements_present(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert 'id="detail-panel"' in body
        assert 'id="backdrop"' in body


class TestHtmlViewportMeta:
    def test_viewport_meta_present(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        assert '<meta name="viewport"' in out.read_text()


class TestHtmlSelfContained:
    def test_no_external_resources(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert '<link rel="stylesheet"' not in body
        assert "<script src=" not in body


class TestHtmlMagnitudeBadge:
    def test_badge_class_present(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        assert 'class="badge' in out.read_text()


class TestHtmlDefaultSortDesc:
    def test_first_row_has_highest_magnitude(self, tmp_path: Path):
        anns = [
            _ann(rsid="rs_low", magnitude=2.0, genotype_match="AA"),
            _ann(rsid="rs_high", magnitude=8.0, genotype_match="CC"),
        ]
        out = tmp_path / "report.html"
        render_html(_result(anns), output_path=out)
        body = out.read_text()
        tbody = body.split("<tbody>")[1].split("</tbody>")[0]
        first_tr_idx = tbody.index("<tr ")
        second_tr_idx = tbody.index("<tr ", first_tr_idx + 1)
        first_row = tbody[first_tr_idx:second_tr_idx]
        assert 'data-magnitude="8.0"' in first_row


class TestHtmlDarkMode:
    def test_css_custom_properties_present(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert "prefers-color-scheme: dark" in body
        assert "[data-theme=" in body

    def test_toggle_button_present(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        assert 'id="theme-toggle"' in body
        assert "theme-toggle" in body

    def test_no_hardcoded_colors_in_component_css(self, tmp_path: Path):
        out = tmp_path / "report.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text()
        style_start = body.index("<style>") + len("<style>")
        style_end = body.index("</style>")
        css = body[style_start:style_end]
        for line in css.split("\n"):
            stripped = line.strip()
            if not stripped or stripped.startswith(":root") or stripped.startswith("--"):
                continue
            if "@media (prefers-color-scheme" in stripped:
                continue
            if "[data-theme" in stripped:
                continue
            if "badge-bad" in stripped or "badge-good" in stripped:
                continue
            if "badge-neutral" in stripped:
                continue
            if "pill-bad" in stripped or "pill-good" in stripped:
                continue
            if "card-bad" in stripped or "card-good" in stripped:
                continue
            if ".filter-btn.active" in stripped:
                continue
            if "#search:focus" in stripped:
                continue
            if "box-shadow: inset" in stripped:
                continue
            if "border-color: #1976d2" in stripped:
                continue
            assert "color: #" not in stripped or "var(--" in stripped, (
                f"Hardcoded color found: {stripped}"
            )


class TestHtmlEscaping:
    def test_escaping_in_table_and_data_attrs(self, tmp_path: Path):
        ann = _ann(condition='x < y & "z"')
        out = tmp_path / "report.html"
        render_html(_result([ann]), output_path=out)
        body = out.read_text()
        assert "x &lt; y &amp; &quot;z&quot;" in body
        assert 'x < y & "z"' not in body.split("<script")[0]


def _extract_json(html_body: str) -> list:
    """Extract the variant-data JSON blob from rendered HTML."""
    start = html_body.index('id="variant-data"')
    json_start = html_body.index(">", start) + 1
    json_end = html_body.index("</script>", json_start)
    raw = html_body[json_start:json_end].replace("<\\/", "</")
    return json.loads(raw)


def _extract_js(html_body: str) -> str:
    """Extract the main DOMContentLoaded script block."""
    marker = 'document.addEventListener("DOMContentLoaded"'
    start = html_body.index(marker)
    block_start = html_body.rindex("<script>", 0, start)
    block_end = html_body.index("</script>", start)
    return html_body[block_start:block_end]


def _rich_report(tmp_path: Path) -> str:
    """Render a report with all enrichment fields populated."""
    ann = _ann(
        gene="BRCA1",
        allele_frequency=0.254,
        am_pathogenicity=0.320,
        am_class="ambiguous",
        cadd_phred=0.1,
        review_status="criteria_provided,_single_submitter",
        # 2.8: the stars come from the aggregate review status; a different
        # one here gives the panel every review key its script reads.
        aggregate_review_status="criteria_provided,_multiple_submitters,_no_conflicts",
        references=["clinvar:allele/100001"],
    )
    out = tmp_path / "report.html"
    render_html(_result([ann]), output_path=out)
    return out.read_text()


class TestJsHtmlContract:
    """Verify the JS selectors and field references match what the HTML emits.

    These tests guard against the class of bugs where Python changes a DOM id,
    data attribute, or JSON field name but the JS still references the old one.
    """

    def test_variant_table_id_unique(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        assert body.count('id="variant-table"') == 1

    def test_js_element_ids_exist_in_html(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        js = _extract_js(body)
        ids = re.findall(r'getElementById\("([^"]+)"\)', js)
        assert len(ids) >= 5
        for eid in ids:
            assert f'id="{eid}"' in body, f"JS references #{eid} but HTML has no such id"

    def test_variant_table_tbody_selector(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        assert 'querySelector("#variant-table tbody")' in body
        assert 'id="variant-table"' in body
        start = body.index('id="variant-table"')
        table_region = body[start : start + 2000]
        assert "<tbody>" in table_region

    def test_data_sort_attrs_match_dataset_keys(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        sort_keys = set(re.findall(r'data-sort="([^"]+)"', body))
        assert sort_keys
        js = _extract_js(body)
        for key in sort_keys:
            assert f"dataset.{key}" in js or "dataset[key]" in js, (
                f'data-sort="{key}" in HTML but JS never reads dataset.{key}'
            )

    def test_row_data_attrs_match_js_references(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        js = _extract_js(body)
        js_dataset_refs = set(re.findall(r"\.dataset\.([a-zA-Z]+)", js))
        html_before_script = body.split("<script>")[0]
        for attr in js_dataset_refs:
            kebab = re.sub(r"([A-Z])", r"-\1", attr).lower()
            assert f"data-{kebab}=" in html_before_script, (
                f"JS reads dataset.{attr} but no data-{kebab} attribute in HTML"
            )

    def test_variant_json_keys_match_js_reads(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        data = _extract_json(body)
        js = _extract_js(body)
        v_fields = set(re.findall(r"v\.([a-z_]+)", js)) - {"locale"}
        v = data[0]
        for field in v_fields:
            assert field in v, f"JS reads v.{field} but _build_variant_data does not emit it"

    def test_annotation_json_keys_match_js_reads(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        data = _extract_json(body)
        js = _extract_js(body)
        a_fields = set(re.findall(r"\ba\.([a-z_A-Z]+)\b", js))
        a_fields -= {"com", "length", "source", "dataset", "append"}
        a_fields -= {"classList", "scrollIntoView", "querySelector"}
        a_fields -= {"preventDefault", "stopPropagation", "textContent"}
        ann = data[0]["annotations"][0]
        for field in a_fields:
            assert field in ann, f"JS reads a.{field} but annotation dict does not contain it"

    def test_enrichment_on_variant_not_annotation(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        data = _extract_json(body)
        v = data[0]
        assert "allele_frequency" in v
        assert "am_pathogenicity" in v
        assert "cadd_phred" in v
        ann = v["annotations"][0]
        assert "allele_frequency" not in ann
        assert "am_pathogenicity" not in ann
        assert "cadd_phred" not in ann

    def test_filter_btn_data_filter_attrs(self, tmp_path: Path):
        body = _rich_report(tmp_path)
        js = _extract_js(body)
        html_filters = set(re.findall(r'data-filter="([^"]+)"', body))
        assert {"all", "bad", "good", "neutral"} <= html_filters
        for f in html_filters:
            assert f'"{f}"' in js


class TestImputationNote:
    """The "Imputed genotypes" note says how the input was imputed."""

    def _body(self, tmp_path: Path, method: str) -> str:
        r = _result([_ann()])
        r.input_method = method
        out = tmp_path / f"{method or 'none'}.html"
        render_html(r, output_path=out)
        return " ".join(out.read_text().split())

    def test_imputed_array(self, tmp_path: Path) -> None:
        body = self._body(tmp_path, "array-imputed")
        assert "<h3>Imputed genotypes</h3>" in body
        assert "This file extends a genotyping array by imputation" in body
        assert "low-pass" not in body
        assert "A genotyping array extended by imputation" in body  # the input-method banner

    def test_low_pass_wording_is_unchanged(self, tmp_path: Path) -> None:
        body = self._body(tmp_path, "low-pass-wgs-imputed")
        assert (
            "This file comes from low-pass whole genome sequencing: each position was read "
            "only about twice, and most genotypes were filled in (imputed) from a reference "
            "panel of other people. Imputation is accurate for common variants" in body
        )

    def test_measured_input_has_no_imputation_note(self, tmp_path: Path) -> None:
        assert "<h3>Imputed genotypes</h3>" not in self._body(tmp_path, "")


class TestMetricsPerAllele:
    """gnomAD, AlphaMissense and CADD values belong to one allele each."""

    @staticmethod
    def _site(alt: str, **metrics) -> Annotation:
        return _ann(
            rsid="rs900960021",
            genotype_match="AT",
            gene="GENE",
            alt=alt,
            locus=("2", 5000),
            locus_ref="G",
            **metrics,
        )

    @staticmethod
    def _payload(group: list[Annotation]) -> dict:
        from allelix.reports.html import _build_variant_data

        (entry,) = json.loads(_build_variant_data([group]))
        return entry

    def test_two_alleles_are_labelled_and_never_merged(self) -> None:
        entry = self._payload(
            [self._site("A", allele_frequency=0.1), self._site("T", cadd_phred=35.0)]
        )
        assert entry["allele_metrics"] == [
            {"allele": "A", "allele_frequency": 0.1},
            {
                "allele": "T",
                "cadd_phred": 35.0,
                "cadd_label": "35.0 (top 0.1% predicted deleterious)",
            },
        ]
        for unlabelled in (
            "allele_frequency",
            "am_pathogenicity",
            "am_class",
            "cadd_phred",
            "cadd_label",
        ):
            assert unlabelled not in entry

    def test_one_allele_keeps_the_flat_fields(self) -> None:
        entry = self._payload(
            [self._site("A", allele_frequency=0.1), self._site("A", cadd_phred=35.0)]
        )
        assert entry["allele_frequency"] == 0.1 and entry["cadd_phred"] == 35.0
        assert entry["allele_metrics"] == []

    def test_page_labels_each_value_with_its_allele(self, tmp_path: Path) -> None:
        out = tmp_path / "r.html"
        render_html(
            _result([self._site("A", allele_frequency=0.1), self._site("T", cadd_phred=35.0)]),
            output_path=out,
        )
        body = out.read_text(encoding="utf-8")
        assert 'metricRows(m, m.allele + ": ")' in body
        assert 'metricRows(v, "")' in body


class TestUndecodableFilenameRendering:
    """HTML and JSON reports sanitize surrogate-escaped OS filenames to strict UTF-8."""

    @pytest.mark.parametrize(
        ("raw_bytes", "expected"),
        [
            (b"J\xc3\xb6rg.vcf", "J\u00f6rg.vcf"),
            (b"bad\xffname.vcf", "bad\ufffdname.vcf"),
        ],
    )
    def test_html_and_json_render_surrogate_escaped_names_without_crashing(
        self, tmp_path: Path, raw_bytes: bytes, expected: str
    ) -> None:
        import json
        import os

        from allelix.reports import display_filename
        from allelix.reports.json_report import render_json

        surrogate_name = os.fsdecode(raw_bytes)
        if surrogate_name == raw_bytes.decode("utf-8", "replace") and b"\xff" not in raw_bytes:
            # Force surrogateescape form to exercise the ASCII-locale path on UTF-8 hosts too.
            surrogate_name = raw_bytes.decode("ascii", "surrogateescape")
        assert display_filename(surrogate_name) == expected

        res = _result([])
        res.file_path = Path(surrogate_name)
        html_out = tmp_path / "report.html"
        json_out = tmp_path / "report.json"
        render_html(res, output_path=html_out)
        render_json(res, output_path=json_out)

        html_text = html_out.read_text(encoding="utf-8")
        assert expected in html_text
        payload = json.loads(json_out.read_text(encoding="utf-8"))
        assert payload["input"]["file"] == expected

    def test_forced_format_warning_and_diff_baseline_match_use_display_filename(
        self, tmp_path: Path
    ) -> None:
        import os

        from allelix.cli._helpers import _forced_format_warning
        from allelix.parsers.twentythreeandme import TwentyThreeAndMeParser
        from allelix.reports import display_filename
        from allelix.reports.json_report import render_json

        surrogate_name = os.fsdecode(b"J\xc3\xb6rg.txt")
        if surrogate_name == "J\u00f6rg.txt":
            surrogate_name = b"J\xc3\xb6rg.txt".decode("ascii", "surrogateescape")

        bad_path = tmp_path / "unrecognized.txt"
        bad_path.write_text("not a 23andme file\n", encoding="utf-8")
        # Construct a Path carrying the surrogate-escaped name (for warning text)
        # while verifying _forced_format_warning sanitizes it cleanly.
        fake_path = Path(surrogate_name)
        assert display_filename(fake_path) == "J\u00f6rg.txt"

        # Real file on disk with surrogate-escaped non-UTF-8 byte if FS allows, else check helper.
        raw_bad = tmp_path / os.fsdecode(b"bad\xff.txt")
        raw_bad.write_text("not a 23andme file\n", encoding="utf-8")
        warning = _forced_format_warning(raw_bad, TwentyThreeAndMeParser())
        assert warning is not None
        assert "bad\ufffd.txt" in warning
        assert "\udcff" not in warning

        # JSON report's input.file matches display_filename(file_path) identically for --diff.
        res = _result([])
        res.file_path = raw_bad
        json_out = tmp_path / "baseline.json"
        render_json(res, output_path=json_out)
        import json

        prev = json.loads(json_out.read_text(encoding="utf-8"))
        assert prev["input"]["file"] == display_filename(raw_bad)


class _AnchorCollector:
    """Collect every ``<a>`` element's attributes from an HTML document."""

    def __init__(self) -> None:
        from html.parser import HTMLParser

        anchors: list[dict[str, str | None]] = []

        class _Parser(HTMLParser):
            def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
                if tag.lower() == "a":
                    anchors.append({k.lower(): v for k, v in attrs})

        self._parser = _Parser()
        self.anchors = anchors

    def feed(self, html_text: str) -> list[dict[str, str | None]]:
        self._parser.feed(html_text)
        return self.anchors


def _extract_js_reference_rules(script_body: str):
    """Extract the live regexes and URL templates directly from emitted ``referenceUrl`` JS."""
    import re
    import urllib.parse

    fn_match = re.search(
        r"function referenceUrl\(ref\)\s*\{(.*?)\n  \}\n\n"
        r"  function renderReferences\(refs\)\s*\{(.*?)\n  \}",
        script_body,
        re.S,
    )
    assert fn_match is not None, "emitted JS must define referenceUrl and renderReferences"
    ref_fn_body, render_fn_body = fn_match.group(1), fn_match.group(2)

    # Extract each prefix rule directly from the emitted JS ``referenceUrl``.
    prefix_re = (
        r"if \(\(m = /(\^[^/]+(?:/[^/]+)*\$)/\.exec\(ref\)\)\)\s*\n"
        r'\s*return "([^"]+)" \+ m\[1\](?: \+ "([^"]*)")?;'
    )
    prefix_rules: list[tuple[re.Pattern[str], str, str]] = []
    for m in re.finditer(prefix_re, ref_fn_body.replace(r"\/", "/")):
        prefix_rules.append((re.compile(m.group(1)), m.group(2), m.group(3) or ""))
    assert len(prefix_rules) == 4, f"expected 4 prefixed rules in JS, got {len(prefix_rules)}"

    unsafe_m = re.search(r"!/([^/]+)/\.test\(ref\)", ref_fn_body)
    host_m = re.search(r"/(\^[^/]+\$)/\.test\(u\.hostname\)", ref_fn_body)
    assert unsafe_m is not None and host_m is not None
    unsafe_re = re.compile(unsafe_m.group(1))
    host_re = re.compile(host_m.group(1))

    # Verify renderReferences emits class, escAttr(url), target, rel, and plain fallback.
    assert '<a class="ref-link" href="\' + escAttr(url) +' in render_fn_body
    assert '\'" target="_blank" rel="noopener noreferrer">\' + esc(ref) + "</a>"' in render_fn_body
    assert '<span class="ref-plain">\' + esc(ref) + "</span>"' in render_fn_body

    def eval_reference_url(ref: str) -> str | None:
        if not isinstance(ref, str) or not ref:
            return None
        for pattern, base, suffix in prefix_rules:
            hit = pattern.fullmatch(ref)
            if hit:
                return f"{base}{hit.group(1)}{suffix}"
        if ref.startswith("https://") and not unsafe_re.search(ref):
            try:
                parsed = urllib.parse.urlsplit(ref)
                _ = parsed.port
            except ValueError:
                return None
            if (
                parsed.scheme == "https"
                and parsed.hostname
                and host_re.fullmatch(parsed.hostname)
                and parsed.username is None
                and parsed.password is None
            ):
                return ref
        return None

    return eval_reference_url


class TestCitationReferenceLinks:
    """Live JS citation links resolve all 5 emitters safely and fall back on hostile inputs."""

    def test_no_dead_python_reference_helpers(self) -> None:
        from allelix.reports import html as html_mod

        assert not hasattr(html_mod, "reference_url")
        assert not hasattr(html_mod, "render_reference_html")

    @pytest.mark.parametrize(
        ("token", "expected_url"),
        [
            ("pubmed:29059683", "https://pubmed.ncbi.nlm.nih.gov/29059683/"),
            ("gwas:GCST004988", "https://www.ebi.ac.uk/gwas/studies/GCST004988"),
            ("clinvar:allele/3520", "https://www.ncbi.nlm.nih.gov/clinvar/variation/3520/"),
            (
                "pharmgkb:annotation/655384602",
                "https://www.clinpgx.org/summaryAnnotation/655384602",
            ),
            (
                "https://www.snpedia.com/index.php/Rs1801133(C;T)",
                "https://www.snpedia.com/index.php/Rs1801133(C;T)",
            ),
            (
                "https://www.snpedia.com/index.php/Rs1801133",
                "https://www.snpedia.com/index.php/Rs1801133",
            ),
        ],
    )
    def test_live_js_resolves_valid_reference_tokens(
        self, tmp_path: Path, token: str, expected_url: str
    ) -> None:
        out = tmp_path / "r.html"
        render_html(_result([]), output_path=out)
        eval_ref = _extract_js_reference_rules(out.read_text(encoding="utf-8"))
        assert eval_ref(token) == expected_url

    @pytest.mark.parametrize(
        "token",
        [
            "",
            "pubmed:abc",
            "pubmed:123/extra",
            "pubmed: 123",
            "gwas:NOTGCST",
            "gwas:GCST",
            "gwas:GCST123?x=1",
            "clinvar:allele/abc",
            "clinvar:allele/3520/extra",
            "pharmgkb:annotation/abc",
            "unknown:12345",
            "http://www.snpedia.com/index.php/Rs1801133",
            "javascript:alert(1)",
            "data:text/html,<script>alert(1)</script>",
            'https://example.com/a"onclick="alert(1)',
            "https://example.com/a'onclick='alert(1)",
            "https://example.com/<script>alert(1)</script>",
            "https://example.com/has space",
            "https://user:pass@example.com/",
            "https://.",
            "https://localhost/foo",
            "https://example.com:badport/x",
        ],
    )
    def test_live_js_rejects_malformed_or_unsafe_reference_tokens(
        self, tmp_path: Path, token: str
    ) -> None:
        out = tmp_path / "r.html"
        render_html(_result([]), output_path=out)
        eval_ref = _extract_js_reference_rules(out.read_text(encoding="utf-8"))
        assert eval_ref(token) is None

    def test_embedded_variant_data_preserves_raw_references_and_script_renders_links(
        self, tmp_path: Path
    ) -> None:
        import json
        import re

        from allelix.models import Annotation

        anns = [
            Annotation(
                source="clinvar",
                rsid="rs1801133",
                significance="clinvar_pathogenic",
                category="clinical",
                magnitude=5.0,
                description="ClinVar entry",
                attribution="ClinVar",
                genotype_match="AA",
                references=["clinvar:allele/3520"],
                gene="MTHFR",
            ),
            Annotation(
                source="gwas",
                rsid="rs1801133",
                significance="gwas_association",
                category="trait",
                magnitude=2.0,
                description="GWAS entry",
                attribution="GWAS Catalog",
                genotype_match="AA",
                references=["pubmed:29059683", "gwas:GCST004988"],
                gene="MTHFR",
            ),
            Annotation(
                source="pharmgkb",
                rsid="rs1801133",
                significance="pharmgkb_loe_1a",
                category="pharma",
                magnitude=4.0,
                description="ClinPGx entry",
                attribution="ClinPGx",
                genotype_match="AA",
                references=["pharmgkb:annotation/655384602"],
                gene="MTHFR",
            ),
            Annotation(
                source="snpedia",
                rsid="rs1801133",
                significance="snpedia_bad",
                category="trait",
                magnitude=2.5,
                description="SNPedia entry",
                attribution="SNPedia",
                genotype_match="AA",
                references=["https://www.snpedia.com/index.php/Rs1801133(C;T)"],
                gene="MTHFR",
            ),
        ]
        out = tmp_path / "citations.html"
        render_html(_result(anns), output_path=out)
        body = out.read_text(encoding="utf-8")

        # Embedded variant-data JSON stays 100% unchanged (raw reference strings).
        match = re.search(
            r'<script id="variant-data" type="application/json">(.*?)</script>', body, re.S
        )
        assert match is not None
        rows = json.loads(match.group(1))
        by_src = {a["source"]: a["references"] for a in rows[0]["annotations"]}
        assert by_src == {
            "clinvar": ["clinvar:allele/3520"],
            "gwas": ["pubmed:29059683", "gwas:GCST004988"],
            "pharmgkb": ["pharmgkb:annotation/655384602"],
            "snpedia": ["https://www.snpedia.com/index.php/Rs1801133(C;T)"],
        }

        # Client-side JS emits live-verified HTTPS targets, attribute escaping,
        # safe target/rel, wrapping CSS, and keyboard Enter guard on links.
        assert "https://pubmed.ncbi.nlm.nih.gov/" in body
        assert "https://www.ebi.ac.uk/gwas/studies/" in body
        assert "https://www.ncbi.nlm.nih.gov/clinvar/variation/" in body
        assert "https://www.clinpgx.org/summaryAnnotation/" in body
        assert 'target="_blank" rel="noopener noreferrer"' in body
        assert "function escAttr(" in body
        assert "function referenceUrl(" in body
        assert "function renderReferences(" in body
        assert 'closest("a, button, summary, input")' in body
        assert ".ref-list" in body and ".ref-link" in body and "minmax(0, 1fr)" in body


class TestAllExternalLinksHardened:
    """Every external <a href='http...'> across Allelix HTML outputs has target + rel."""

    @staticmethod
    def _assert_all_external_anchors_hardened(html_text: str) -> int:
        anchors = _AnchorCollector().feed(html_text)
        external = [
            a for a in anchors if (a.get("href") or "").startswith(("http://", "https://"))
        ]
        for a in external:
            assert a.get("target") == "_blank", f"missing target=_blank on {a}"
            rel_tokens = set((a.get("rel") or "").split())
            assert {"noopener", "noreferrer"} <= rel_tokens, f"missing noopener/noreferrer on {a}"
        return len(external)

    def test_full_analyze_report_all_external_links_have_target_and_rel(
        self, tmp_path: Path
    ) -> None:
        res = _result([])
        res.annotators_used = [
            ("clinvar", "2026-12-01"),
            ("pharmgkb", "2026-12-01"),
            ("gwas", "2026-12-01"),
            ("snpedia", "2026-12-01"),
            ("gnomad", "4.1"),
            ("alphamissense", "1.0"),
            ("cadd", "1.7"),
            ("rsid_identity", "157"),
        ]
        out = tmp_path / "full.html"
        render_html(res, output_path=out)
        count = self._assert_all_external_anchors_hardened(out.read_text(encoding="utf-8"))
        # 1 magnitude guide + 1 github footer + 8 * 2 source/license links = 18
        assert count >= 18

    def test_diff_and_pharma_reports_all_external_links_have_target_and_rel(
        self, tmp_path: Path
    ) -> None:
        from allelix.reports.diff import DiffResult

        res = _result([])
        diff = DiffResult(
            new=[],
            removed=[],
            changed=[],
            previous_generated_at="2026-11-01T00:00:00Z",
        )
        diff_out = tmp_path / "diff.html"
        render_html(res, output_path=diff_out, diff=diff)
        assert (
            self._assert_all_external_anchors_hardened(diff_out.read_text(encoding="utf-8")) >= 2
        )

        pharma_out = tmp_path / "pharma.html"
        render_html(res, output_path=pharma_out, category="pharma")
        assert (
            self._assert_all_external_anchors_hardened(pharma_out.read_text(encoding="utf-8")) >= 2
        )


class TestAlleleFrequencyPrecision:
    """HTML serialization and detail-panel JS preserve small positive allele frequencies."""

    @pytest.mark.parametrize(
        ("af", "expected_val"),
        [
            (0.253, 0.253),
            (0.05, 0.05),
            (0.00012, 0.00012),
            (1e-6, 1e-6),
            (5.1e-7, 5.1e-7),
            (5.0e-7, 5.0e-7),
            (4.9e-7, 4.9e-7),
            (3e-7, 3e-7),
            (1e-7, 1e-7),
            (1.2345678e-9, 1.23457e-9),
            (0.0, 0.0),
        ],
    )
    def test_embedded_json_preserves_small_positive_and_zero_af(
        self, tmp_path: Path, af: float, expected_val: float
    ) -> None:
        ann = _ann(rsid="rs900770001", allele_frequency=af)
        out = tmp_path / "af.html"
        render_html(_result([ann]), output_path=out)
        body = out.read_text(encoding="utf-8")
        match = re.search(
            r'<script id="variant-data" type="application/json">(.*?)</script>', body, re.DOTALL
        )
        assert match is not None
        entries = json.loads(match.group(1))
        assert len(entries) == 1
        got = entries[0]["allele_frequency"]
        assert got == pytest.approx(expected_val, rel=1e-6)
        if af > 0:
            assert got > 0.0
        else:
            assert got == 0.0

    def test_missing_af_omitted_and_printable_cell_preserves_ultra_rare_af(
        self, tmp_path: Path
    ) -> None:
        from allelix.reports.html import _gnomad_freq_cell

        none_ann = _ann(rsid="rs900770002", allele_frequency=None)
        out = tmp_path / "none_af.html"
        render_html(_result([none_ann]), output_path=out)
        body = out.read_text(encoding="utf-8")
        match = re.search(
            r'<script id="variant-data" type="application/json">(.*?)</script>', body, re.DOTALL
        )
        assert match is not None
        entries = json.loads(match.group(1))
        assert "allele_frequency" not in entries[0]

        assert _gnomad_freq_cell(_ann(allele_frequency=None)) == "—"
        assert _gnomad_freq_cell(_ann(allele_frequency=0.0)) == "AF 0"
        assert _gnomad_freq_cell(_ann(allele_frequency=0.00012)) == "AF 0.00012"
        assert _gnomad_freq_cell(_ann(allele_frequency=1e-7)) == "AF 1e-07"

    def test_emitted_js_formats_common_rare_ultrarare_and_zero_af(self, tmp_path: Path) -> None:
        import shutil
        import subprocess

        cases = [
            ("rs100001", 0.253, "25.3%"),
            ("rs100002", 0.05, "5.0%"),
            ("rs100003", 0.00012, "0.012%"),
            ("rs100004", 5.1e-7, "5.1e-5%"),
            ("rs100005", 4.9e-7, "4.9e-5%"),
            ("rs100006", 1e-7, "1.0e-5%"),
            ("rs100007", 0.0, "0%"),
        ]
        out = tmp_path / "js_af.html"
        render_html(
            _result([_ann(rsid=rsid, allele_frequency=af) for rsid, af, _exp in cases]),
            output_path=out,
        )
        body = out.read_text(encoding="utf-8")

        data_match = re.search(
            r'<script id="variant-data" type="application/json">(.*?)</script>',
            body,
            re.DOTALL,
        )
        assert data_match is not None
        entries = json.loads(data_match.group(1))
        embedded_by_rsid = {entry["rsid"]: entry["allele_frequency"] for entry in entries}
        embedded_afs = [embedded_by_rsid[rsid] for rsid, _af, _exp in cases]
        assert embedded_afs == [0.253, 0.05, 0.00012, 5.1e-7, 4.9e-7, 1e-7, 0.0]

        fn_match = re.search(
            r"(function formatAlleleFrequency\(af\)\s*\{.*?\n  \})",
            body,
            re.DOTALL,
        )
        assert fn_match is not None, "emitted JS must define formatAlleleFrequency"
        fn_source = fn_match.group(1)
        fn_lines = [line.strip() for line in fn_source.splitlines() if line.strip()]
        assert fn_lines == [
            "function formatAlleleFrequency(af) {",
            'if (af <= 0) return "0%";',
            "var pct = af * 100;",
            'if (pct >= 1) return pct.toFixed(1) + "%";',
            'if (pct >= 0.0001) return Number(pct.toPrecision(3)).toString() + "%";',
            'return pct.toExponential(1) + "%";',
            "}",
        ]
        assert "formatAlleleFrequency(m.allele_frequency)" in body
        assert "(m.allele_frequency * 100).toFixed(1)" not in body

        node = shutil.which("node")
        if node is not None:
            script = (
                f"{fn_source}\n"
                f"const inputs = {json.dumps(embedded_afs)};\n"
                "console.log(JSON.stringify(inputs.map(formatAlleleFrequency)));\n"
            )
            proc = subprocess.run(
                [node, "-e", script],
                capture_output=True,
                text=True,
                check=True,
            )
            assert json.loads(proc.stdout) == [exp for _rsid, _af, exp in cases]


class TestTableScopingAndPrintReadability:
    """Variant-table CSS is scoped to #variant-table; legend/panel/print tables and print CSS."""

    def test_variant_table_css_scoped_strictly_to_variant_table(self, tmp_path: Path) -> None:
        out = tmp_path / "scoped.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text(encoding="utf-8")
        style_match = re.search(r"<style>(.*?)</style>", body, re.DOTALL)
        assert style_match is not None
        css = style_match.group(1)

        # No bare unscoped table/thead/tbody/nth-child rules leak to other tables.
        assert re.search(r"(?m)^\s*table\s*\{", css) is None
        assert re.search(r"(?m)^\s*thead\s+th\s*\{", css) is None
        assert re.search(r"(?m)^\s*tbody\s+td\s*\{", css) is None
        assert re.search(r"(?m)^\s*tbody\s+tr\b", css) is None
        assert re.search(r"(?m)^\s*th:nth-child\(", css) is None
        assert re.search(r"(?m)^\s*th\.sortable\b", css) is None

        # Mobile @media (max-width: 1023px) column widths are scoped to #variant-table too.
        mobile_match = re.search(r"@media \(max-width: 1023px\)\s*\{(.*?)\n\}", css, re.DOTALL)
        assert mobile_match is not None
        mobile_css = mobile_match.group(1)
        assert "#variant-table th:nth-child(2)" in mobile_css
        assert "#variant-table td:nth-child(2)" in mobile_css
        assert re.search(r"(?m)^\s*th:nth-child\(", mobile_css) is None

        # Interactive table keeps its fixed-layout and pointer/selection rules.
        assert "#variant-table {" in css
        assert "#variant-table th:nth-child(1) { width: 50px; }" in css
        assert "#variant-table tbody tr { cursor: pointer;" in css

    def test_all_five_legend_tables_use_legend_table_class(self, tmp_path: Path) -> None:
        out = tmp_path / "legend.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text(encoding="utf-8")
        assert body.count('<table class="legend-table">') == 5
        assert 'table style="width:auto;' not in body
        assert "table.legend-table {" in body

    def test_panel_coverage_scroll_wrapper_and_both_print_summary_tables(
        self, tmp_path: Path
    ) -> None:
        cv = _ann(
            source="clinvar",
            rsid="rs80357906",
            significance="clinvar_pathogenic",
            category="clinical",
            magnitude=8.0,
            gene="BRCA1",
            review_status="reviewed by expert panel",
            aggregate_review_status="reviewed by expert panel",
            references=["clinvar:allele/17661"],
            locus=("17", 43057051),
        )
        pgx = _ann(
            source="pharmgkb",
            rsid="rs2108622",
            significance="pharmgkb_loe_1a",
            category="pharma",
            magnitude=7.0,
            gene="CYP4F2",
            description="Patients with the TT genotype may require a higher warfarin dose.",
            locus=("19", 15879621),
        )
        res = _result([cv, pgx])
        res.panel_rsids = frozenset({"rs80357906", "rs2108622"})
        res.genotyped_panel_rsids = frozenset({"rs80357906", "rs2108622"})
        res.panel_annotated_rsids = frozenset({"rs80357906", "rs2108622"})
        res.panel_genotypes = {"rs80357906": "A/G", "rs2108622": "C/T"}
        res.no_call_panel_rsids = frozenset()

        out = tmp_path / "tables.html"
        render_html(res, output_path=out)
        body = out.read_text(encoding="utf-8")

        # Panel coverage table is wrapped in a scrollable container.
        assert "<div class='panel-coverage-wrap'><table class='panel-coverage'>" in body
        assert ".panel-coverage-wrap {" in body
        assert "overflow-x: auto;" in body
        assert "table.panel-coverage {" in body

        # Both printable summary tables render with proportional layout and data-label attrs.
        assert body.count('<table class="print-summary-table">') == 2
        assert '<td data-label="Gene">CYP4F2</td>' in body
        assert '<td data-label="MANE Transcript &amp; HGVS">' in body
        assert '<td data-label="ClinVar ID (VariationID) &amp; Stars">' in body
        assert '<td data-label="Summary">' in body
        assert ".print-summary-table {" in body
        assert "table-layout: auto;" in body
        assert ".print-summary-table td:first-child," in body

        # Column headers wrap (no nowrap on thead th) and narrow screens stack labeled rows.
        thead_rule = re.search(r"\.print-summary-table thead th\s*\{([^}]*)\}", body, re.DOTALL)
        assert thead_rule is not None
        assert "nowrap" not in thead_rule.group(1)
        stacked_match = re.search(
            r"@media screen and \(max-width: 640px\)\s*\{(.*?)\n\}\n@media print", body, re.DOTALL
        )
        assert stacked_match is not None
        stacked_css = stacked_match.group(1)
        assert ".print-summary-table thead { display: none; }" in stacked_css
        assert "content: attr(data-label);" in stacked_css
        assert "overflow-wrap: anywhere;" in stacked_css

    def test_consolidated_media_print_hides_disclaimer_and_resets_notice_warn_vars(
        self, tmp_path: Path
    ) -> None:
        out = tmp_path / "print.html"
        render_html(_result([_ann()]), output_path=out)
        body = out.read_text(encoding="utf-8")
        style_match = re.search(r"<style>(.*?)</style>", body, re.DOTALL)
        assert style_match is not None
        css = style_match.group(1)

        # Single consolidated @media print block (duplicate block removed).
        assert css.count("@media print") == 1
        print_block = css[css.index("@media print") :]

        # Hides redundant yellow disclaimer banner, panel-coverage grid, and empty-state block.
        assert ".notice.disclaimer" in print_block
        assert ".panel-coverage-wrap" in print_block
        assert ".panel-coverage" in print_block
        assert ".empty" in print_block

        # Keeps filter scope (.panel-info) and hazard warnings (.notice-warn) visible.
        assert ".panel-info" not in print_block
        assert ".notice-warn" not in print_block

        # Resets dark-mode --notice-warn-* custom properties to print-readable light values.
        assert "--notice-warn-bg:" in print_block
        assert "--notice-warn-border:" in print_block
        assert "#331a00" not in print_block

    @pytest.mark.parametrize(
        ("genes", "rsids", "filter_name", "panel_info", "expected_snippets"),
        [
            (
                ["brca2", "BRCA1"],
                None,
                None,
                None,
                ["Gene filter: 2 genes (BRCA1, BRCA2)"],
            ),
            (
                ["MTHFR"],
                ["rs1801133", "rs4680"],
                "my_<custom>&panel.txt",
                None,
                [
                    "Custom filter (my_&lt;custom&gt;&amp;panel.txt): 1 gene (MTHFR), "
                    "2 rsIDs (rs1801133, rs4680)"
                ],
            ),
            (
                [],
                [],
                "blank.txt",
                None,
                ["Custom filter (blank.txt): empty filter (0 genes, 0 rsIDs"],
            ),
            (
                None,
                ["rs1801133", "rs4680"],
                None,
                None,
                ["rsID filter: 2 rsIDs (rs1801133, rs4680)"],
            ),
            (
                ["MTHFR", "COMT"],
                None,
                None,
                {
                    "name": "methylation",
                    "title": "Methylation Panel",
                    "version": "1.0",
                    "gene_count": 34,
                },
                ["Methylation Panel"],
            ),
        ],
    )
    def test_custom_filter_scope_visible_in_banner_and_printable_summary_even_with_zero_findings(
        self,
        tmp_path: Path,
        genes: list[str] | None,
        rsids: list[str] | None,
        filter_name: str | None,
        panel_info: dict[str, object] | None,
        expected_snippets: list[str],
    ) -> None:
        out = tmp_path / "custom_filter.html"
        render_html(
            _result([]),
            output_path=out,
            genes=genes,
            rsids=rsids,
            filter_path=tmp_path / filter_name if filter_name else None,
            panel_info=panel_info,
        )
        body = out.read_text(encoding="utf-8")
        banner_start = body.index('<div class="notice panel-info">')
        banner_end = body.index("</div>", banner_start)
        banner_html = body[banner_start:banner_end]

        summary_start = body.index('id="print-summary"')
        summary_end = body.index("</details>", summary_start)
        summary_html = body[summary_start:summary_end]

        for snippet in expected_snippets:
            assert snippet in banner_html
            assert snippet in summary_html

    def test_same_gene_hets_screen_html_and_terminal_use_variant_display_label(
        self, tmp_path: Path
    ) -> None:
        """Screen HTML #same-gene-hets and terminal render shared-rsID, rsID-less, and unplaced."""
        import io

        from rich.console import Console

        from allelix.reports.terminal import render_terminal

        anns = [
            # Multi-allelic shared-rsID (1/2) on CFTR: disambiguated with REF>ALT.
            Annotation(
                source="clinvar",
                rsid="rs75039782",
                significance="clinvar_pathogenic",
                category="clinical",
                magnitude=9.0,
                description="Pathogenic allele A",
                attribution="ClinVar",
                genotype_match="A/G",
                condition="Cystic fibrosis",
                gene="CFTR",
                alt="A",
                locus=("7", 117559590),
                locus_ref="C",
                carried_alleles=("A", "G"),
            ),
            Annotation(
                source="clinvar",
                rsid="rs75039782",
                significance="clinvar_pathogenic",
                category="clinical",
                magnitude=9.0,
                description="Pathogenic allele G",
                attribution="ClinVar",
                genotype_match="A/G",
                condition="Cystic fibrosis",
                gene="CFTR",
                alt="G",
                locus=("7", 117559590),
                locus_ref="C",
                carried_alleles=("A", "G"),
            ),
            # rsID-less positioned variant on HBB + position-less unplaced variant on HBB.
            Annotation(
                source="clinvar",
                rsid="",
                significance="clinvar_pathogenic",
                category="clinical",
                magnitude=9.0,
                description="rsID-less HBB",
                attribution="ClinVar",
                genotype_match="A/T",
                condition="Beta-thalassemia",
                gene="HBB",
                alt="T",
                locus=("11", 5227002),
                locus_ref="A",
                carried_alleles=("A", "T"),
            ),
            Annotation(
                source="clinvar",
                rsid="",
                significance="clinvar_likely_pathogenic",
                category="clinical",
                magnitude=8.0,
                description="Unplaced HBB",
                attribution="ClinVar",
                genotype_match="G/C",
                condition="Beta-thalassemia",
                gene="HBB",
                alt="C",
                locus=None,
                locus_ref="G",
                carried_alleles=("G", "C"),
            ),
        ]
        res = _result(anns)
        out = tmp_path / "same_gene_labels.html"
        render_html(res, output_path=out)
        html_text = out.read_text(encoding="utf-8")
        sec_start = html_text.index('id="same-gene-hets"')
        sec_end = html_text.index("</section>", sec_start)
        sec_html = html_text[sec_start:sec_end]

        buf = io.StringIO()
        con = Console(file=buf, force_terminal=False, width=200)
        render_terminal(res, console=con)
        term_text = buf.getvalue()

        for surface, text in (("html", sec_html), ("terminal", term_text)):
            if surface == "html":
                assert "rs75039782 (chr7:117559590 C&gt;A)" in text
                assert "rs75039782 (chr7:117559590 C&gt;G)" in text
                assert "chr11:5227002 A&gt;T" in text
                assert "<code>G&gt;C</code>" in text
                assert ":0" not in text
            else:
                assert "rs75039782 (chr7:117559590 C>A)" in text
                assert "rs75039782 (chr7:117559590 C>G)" in text
                assert "chr11:5227002 A>T" in text
                assert "G>C (G/C)" in text
                assert ":0" not in text

    def test_long_unbroken_filter_filename_wraps_in_scope_banner_and_print_meta(
        self, tmp_path: Path
    ) -> None:
        long_name = "a" * 116 + ".txt"
        assert len(long_name) == 120
        out = tmp_path / "long_filter.html"
        render_html(
            _result([]),
            output_path=out,
            genes=["BRCA1"],
            filter_path=tmp_path / long_name,
        )
        body = out.read_text(encoding="utf-8")
        style_match = re.search(r"<style>(.*?)</style>", body, re.DOTALL)
        assert style_match is not None
        css = style_match.group(1)

        panel_info_rule = re.search(r"\.panel-info\s*\{([^}]*)\}", css, re.DOTALL)
        print_meta_rule = re.search(r"\.print-summary-meta\s*\{([^}]*)\}", css, re.DOTALL)
        print_body_rule = re.search(r"\.print-summary-body\s*\{([^}]*)\}", css, re.DOTALL)
        assert panel_info_rule is not None
        assert print_meta_rule is not None
        assert print_body_rule is not None
        assert "overflow-wrap: anywhere;" in panel_info_rule.group(1)
        assert "overflow-wrap: anywhere;" in print_meta_rule.group(1)
        assert "overflow-wrap: anywhere;" in print_body_rule.group(1)
        assert long_name in body

    def test_methylation_panel_html_uses_methylation_panel_scope_not_custom_filter(
        self, tmp_path: Path, mock_mhg_path: Path, all_annotators_data_dir: Path
    ) -> None:
        from click.testing import CliRunner

        from allelix.cli import main

        out = tmp_path / "methylation.html"
        res = CliRunner().invoke(
            main,
            [
                "analyze",
                str(mock_mhg_path),
                "--panel",
                "methylation",
                "--data-dir",
                str(all_annotators_data_dir),
                "--no-update",
                "--output",
                str(out),
            ],
        )
        assert res.exit_code == 0, res.output
        body = out.read_text(encoding="utf-8")
        banner_start = body.index('<div class="notice panel-info">')
        banner_end = body.index("</div>", banner_start)
        banner_html = body[banner_start:banner_end]

        summary_start = body.index('id="print-summary"')
        summary_end = body.index("</details>", summary_start)
        summary_html = body[summary_start:summary_end]

        assert "One-Carbon &amp; Methylation Pathway Reference Gene List (34 genes)" in banner_html
        assert "One-Carbon &amp; Methylation Pathway Reference Gene List" in summary_html
        assert "Custom filter" not in banner_html
        assert "Custom filter" not in summary_html

    def test_branded_zero_truncation_print_frame_and_offline_svg(self, tmp_path: Path) -> None:
        """Printable summary uses an inline SVG brand header, a semantic table page frame
        without `position: fixed`, and never truncates high-star findings or safety notices."""
        anns = [
            Annotation(
                source="clinvar",
                rsid=f"rs99000{i:02d}",
                significance="clinvar_pathogenic",
                category="clinical",
                magnitude=9.0,
                description=f"Pathogenic finding #{i}",
                attribution="ClinVar",
                genotype_match="AG",
                gene="BRCA1" if i < 2 else f"GENE{i}",
                condition=f"Condition {i}",
                review_status="reviewed by expert panel",
                aggregate_review_status="reviewed by expert panel",
                references=[f"clinvar:allele/{10000 + i}"],
                locus=("17", 43000000 + i * 10),
                locus_ref="A",
                alt="G",
            )
            for i in range(25)
        ]
        result = AnalysisResult(
            file_path=tmp_path / "dense.vcf",
            parser_name="vcf",
            parser_display_name="VCF",
            build="GRCh38",
            total_variants=25,
            skipped_count=0,
            annotations=anns,
            annotators_used=[("clinvar", "2026-01-01")],
            sample_id="DENSE_SAMPLE",
        )
        out = tmp_path / "branded.html"
        render_html(
            result,
            output_path=out,
            high_value_no_calls=["rs6025 (F5) — no-call", "rs1800562 (HFE) — no-call"],
            high_value_unchecked=["rs80357906 (BRCA1) — D/I call not checked"],
        )
        html_text = out.read_text(encoding="utf-8")
        css_block = html_text[html_text.index("<style>") : html_text.index("</style>")]
        print_css = css_block[css_block.index("@media print") :]

        # Semantic repeating page frame & @page margins, zero position: fixed in @media print.
        assert "@page" in print_css
        assert "position: fixed" not in print_css
        assert "max-height" not in print_css
        assert "overflow: hidden" not in print_css
        assert ".print-page-frame > thead { display: table-header-group; }" in print_css
        assert ".print-page-frame > tfoot { display: table-footer-group; }" in print_css
        # Safety notices (.notice-warn) are never hidden in print.
        assert ".notice-warn" not in print_css.split("display: none")[0]
        for rule in print_css.split("}"):
            if "display: none" in rule:
                assert ".notice-warn" not in rule
                assert ".print-page-frame" not in rule
                assert ".print-summary-table" not in rule
                assert ".print-unchecked-list" not in rule

        # Semantic repeating page frame wraps the entire print-visible body (notices + summary).
        frame_start = html_text.index('<table class="print-page-frame">')
        frame_end = html_text.index(
            "</table>", html_text.index('<tfoot class="print-page-frame-foot">')
        ) + len("</table>")
        frame_html = html_text[frame_start:frame_end]
        assert '<thead class="print-page-frame-head">' in frame_html
        assert '<tbody class="print-page-frame-body">' in frame_html
        assert '<tfoot class="print-page-frame-foot">' in frame_html
        assert '<svg class="print-brand-logo"' in frame_html
        assert '<span class="print-brand-wordmark">Allelix</span>' in frame_html
        assert "<img" not in frame_html
        assert "http://" not in css_block and "https://" not in css_block
        assert ".details-summary" in print_css
        assert 'title="Print or save reference summary"' in html_text
        assert "1-page" not in html_text

        summary_start = frame_html.index('id="print-summary"')
        summary_end = frame_html.index("</details>", summary_start)
        summary_html = frame_html[summary_start:summary_end]

        # Zero truncation: all 25 >=2-star ClinVar rows, same-gene het group + member variants,
        # high-value no-calls, and unchecked sites are preserved inside the repeating frame.
        for i in range(25):
            assert f"VCV{10000 + i:09d}" in summary_html
        assert "Multiple Heterozygous Findings in the Same Gene" in summary_html
        assert "rs9900000" in summary_html and "rs9900001" in summary_html
        assert "rs80357906 (BRCA1)" in summary_html
        assert "rs6025 (F5)" in frame_html
        assert "rs1800562 (HFE)" in frame_html
        assert frame_html.index("rs6025 (F5)") > frame_html.index(
            '<tbody class="print-page-frame-body">'
        )
        assert frame_html.index("rs6025 (F5)") < frame_html.index(
            '<tfoot class="print-page-frame-foot">'
        )

    def test_print_preserves_same_allele_distinct_clinvar_findings_and_noncurated_unchecked(
        self, tmp_path: Path
    ) -> None:
        """Two distinct >=2-star ClinVar P/LP findings at the same (chrom, pos, ref, alt),
        all non-curated ClinVar P/LP unchecked sites, and single pgx-notice all appear inside
        <table class='print-page-frame'> without silent collapse or duplication."""
        from allelix.reports._sources import SKIPPED, ReportWarning, SourceRecord
        from allelix.reports.high_value import UNCHECKED_DI_CALL, UncheckedSite

        shared_a = _ann(
            rsid="rs5550001",
            source="clinvar",
            gene="BRCA1",
            significance="clinvar_pathogenic",
            condition="Hereditary breast cancer",
            genotype_match="G/A",
            alt="A",
            locus=("17", 43091434),
            locus_ref="G",
            magnitude=5.0,
            aggregate_review_status="reviewed by expert panel",
            references=["clinvar:allele/20001"],
        )
        shared_b = _ann(
            rsid="rs5550001",
            source="clinvar",
            gene="BRCA1",
            significance="clinvar_pathogenic",
            condition="Hereditary ovarian cancer syndrome",
            genotype_match="G/A",
            alt="A",
            locus=("17", 43091434),
            locus_ref="G",
            magnitude=5.0,
            aggregate_review_status="reviewed by expert panel",
            references=["clinvar:allele/20002"],
        )
        pgx_1a = _ann(
            rsid="rs2108622",
            source="pharmgkb",
            gene="CYP4F2",
            significance="pharmgkb_loe_1a",
            condition="warfarin",
            genotype_match="C/T",
            alt="T",
            locus=("19", 15990431),
            locus_ref="C",
            magnitude=4.0,
            description="Synthetic Level 1A warfarin entry.",
        )
        noncurated_site = UncheckedSite(
            rsid="rs7777777",
            gene="PALB2",
            name="",
            reason=UNCHECKED_DI_CALL,
            call="D/I",
            high_value=False,
            own_plp=True,
        )
        result = AnalysisResult(
            file_path=Path("sample.vcf"),
            parser_name="vcf",
            parser_display_name="VCF",
            build="GRCh38",
            total_variants=10,
            skipped_count=0,
            annotations=[shared_a, shared_b, pgx_1a],
            annotators_used=[("clinvar", "2026-01-01"), ("pharmgkb", "2026-01-01")],
            report_warnings=[ReportWarning("clinvar_skipped", "Synthetic safety warning.")],
            sources=[
                SourceRecord("gwas", "GWAS Catalog", SKIPPED, "missing", message="GWAS: missing.")
            ],
            sample_id="MULTI_SAME_ALLELE",
        )
        out = tmp_path / "same_allele.html"
        render_html(
            result,
            output_path=out,
            high_value_unchecked=[noncurated_site.text],
            high_value_unchecked_counts=[
                "1 site(s) at rsIDs ClinVar classifies Pathogenic/Likely pathogenic"
            ],
            high_value_unchecked_sites=[noncurated_site],
        )
        html_text = out.read_text(encoding="utf-8")
        frame_start = html_text.index('<table class="print-page-frame">')
        frame_end = html_text.index(
            "</table>", html_text.index('<tfoot class="print-page-frame-foot">')
        ) + len("</table>")
        frame_html = html_text[frame_start:frame_end]
        body_start = frame_html.index('<tbody class="print-page-frame-body">')
        foot_start = frame_html.index('<tfoot class="print-page-frame-foot">')
        frame_body = frame_html[body_start:foot_start]
        summary_html = frame_body[
            frame_body.index('id="print-summary"') : frame_body.index(
                "</details>", frame_body.index('id="print-summary"')
            )
        ]

        # Assert strictly inside #print-summary (not the screen-only #variant-table).
        assert "VCV000020001" in summary_html
        assert "VCV000020002" in summary_html
        assert "Hereditary breast cancer" in summary_html
        assert "Hereditary ovarian cancer syndrome" in summary_html
        # Non-curated ClinVar P/LP D/I unchecked entry appears in #print-summary without
        # duplicating the summary roll-up bullet.
        assert "rs7777777" in summary_html
        assert "PALB2" in summary_html
        assert (
            "1 site(s) at rsIDs ClinVar classifies Pathogenic/Likely pathogenic"
            not in summary_html
        )
        # Safety warnings & failed-source notice are inside the repeating frame body, once each.
        assert frame_body.count("Synthetic safety warning.") == 1
        assert frame_body.count("GWAS: missing.") == 1
        # Pharmacogenomic scope banner appears exactly once in print (legend is hidden in print;
        # #print-summary does not emit a duplicate pgx-notice).
        assert frame_body.count('<div class="notice pgx-notice">') == 1
        assert "pgx-notice" not in summary_html

    def test_print_summary_keeps_no_varid_same_allele_calls_and_allele_aware_het_labels(
        self, tmp_path: Path
    ) -> None:
        """Two qualifying >=2-star ClinVar calls at the same allele and condition without
        VariationIDs both appear in #print-summary, and repeated rsIDs in same_gene_het_groups
        display locus/allele-aware labels."""
        call_a = _ann(
            rsid="rs5550001",
            source="clinvar",
            gene="BRCA1",
            significance="clinvar_pathogenic",
            condition="Shared hereditary condition",
            genotype_match="G/A",
            alt="A",
            locus=("17", 43091434),
            locus_ref="G",
            magnitude=5.0,
            aggregate_review_status="reviewed by expert panel",
            references=[],
        )
        call_b = _ann(
            rsid="rs5550002",
            source="clinvar",
            gene="BRCA1",
            significance="clinvar_pathogenic",
            condition="Shared hereditary condition",
            genotype_match="A/A",
            alt="A",
            locus=("17", 43091434),
            locus_ref="G",
            magnitude=5.0,
            aggregate_review_status="reviewed by expert panel",
            references=[],
        )
        het_1 = _ann(
            rsid="rs12345",
            source="clinvar",
            gene="CFTR",
            significance="clinvar_pathogenic",
            condition="Cystic fibrosis",
            genotype_match="G/A",
            alt="A",
            locus=("7", 117559590),
            locus_ref="G",
            magnitude=5.0,
            aggregate_review_status="reviewed by expert panel",
            references=[],
        )
        het_2 = _ann(
            rsid="rs12345",
            source="clinvar",
            gene="CFTR",
            significance="clinvar_pathogenic",
            condition="Cystic fibrosis",
            genotype_match="C/T",
            alt="T",
            locus=("7", 117587778),
            locus_ref="C",
            magnitude=5.0,
            aggregate_review_status="reviewed by expert panel",
            references=[],
        )
        result = AnalysisResult(
            file_path=Path("multi.vcf"),
            parser_name="vcf",
            parser_display_name="VCF",
            build="GRCh38",
            total_variants=4,
            skipped_count=0,
            annotations=[call_a, call_b, het_1, het_2],
            annotators_used=[("clinvar", "2026-01-01")],
            sample_id="NO_VARID",
        )
        out = tmp_path / "no_varid.html"
        render_html(result, output_path=out)
        html_text = out.read_text(encoding="utf-8")
        summary_start = html_text.index('id="print-summary"')
        summary_html = html_text[summary_start : html_text.index("</details>", summary_start)]

        assert "rs5550001" in summary_html and "G/A" in summary_html
        assert "rs5550002" in summary_html and "A/A" in summary_html
        assert "rs12345 (chr7:117559590 G&gt;A)" in summary_html
        assert "rs12345 (chr7:117587778 C&gt;T)" in summary_html

    def test_print_summary_unplaced_clinvar_and_unchecked_fallbacks(self, tmp_path: Path) -> None:
        """Unplaced >=2-star ClinVar calls render build-only coordinates, named-only
        unchecked lists fall back cleanly, duplicate sites dedupe, and inline-only
        structured sites retain the non-inline summary count."""
        from allelix.reports.high_value import UNCHECKED_DI_CALL, UncheckedSite

        unplaced = _ann(
            rsid="rs9900111",
            source="clinvar",
            gene="BRCA2",
            significance="clinvar_pathogenic",
            condition="Unplaced condition",
            genotype_match="A/G",
            alt="G",
            locus=None,
            magnitude=5.0,
            aggregate_review_status="reviewed by expert panel",
            references=[],
        )
        result = AnalysisResult(
            file_path=Path("unplaced.txt"),
            parser_name="23andme",
            parser_display_name="23andMe",
            build="GRCh37",
            total_variants=1,
            skipped_count=0,
            annotations=[unplaced],
            annotators_used=[("clinvar", "2026-01-01")],
            sample_id="",
        )
        out1 = tmp_path / "named_fallback.html"
        render_html(
            result,
            output_path=out1,
            high_value_unchecked_named=["rs80357906 (BRCA1): no-call"],
        )
        text1 = out1.read_text(encoding="utf-8")
        s1_start = text1.index('id="print-summary"')
        s1 = text1[s1_start : text1.index("</details>", s1_start)]
        assert "GRCh37" in s1
        assert "rs9900111" in s1
        assert "rs80357906 (BRCA1): no-call" in s1

        inline_site = UncheckedSite(
            rsid="rs80357906",
            gene="BRCA1",
            name="5382insC",
            reason=UNCHECKED_DI_CALL,
            call="D/I",
            high_value=True,
            own_plp=True,
        )
        out2 = tmp_path / "inline_plus_count.html"
        render_html(
            result,
            output_path=out2,
            high_value_unchecked_sites=[inline_site, inline_site],
            high_value_unchecked_counts=["2 other sites at ClinVar P/LP rsIDs"],
        )
        text2 = out2.read_text(encoding="utf-8")
        s2_start = text2.index('id="print-summary"')
        s2 = text2[s2_start : text2.index("</details>", s2_start)]
        assert s2.count("rs80357906") == 1
        assert "2 other sites at ClinVar P/LP rsIDs" in s2
