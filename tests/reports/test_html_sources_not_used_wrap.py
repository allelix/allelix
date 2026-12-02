# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A long cache path in "Sources not used" wraps instead of widening the page (2.7.1)."""

from __future__ import annotations

import dataclasses
import re
from typing import TYPE_CHECKING

from allelix.reports._sources import SKIPPED, SourceRecord
from allelix.reports.html import render_html
from tests.reports.test_html import _ann, _result

if TYPE_CHECKING:
    from pathlib import Path

LONG_PATH = "/home/someone/" + "very-long-folder-name/" * 12 + "gwas.sqlite"


def _page(tmp_path: Path) -> str:
    failed = SourceRecord(
        "gwas",
        "GWAS Catalog",
        SKIPPED,
        "corrupt",
        message=f"The GWAS Catalog cache at {LONG_PATH} is damaged.",
    )
    result = dataclasses.replace(_result([_ann()]), sources=[failed])
    out = tmp_path / "report.html"
    render_html(result, output_path=out)
    return out.read_text()


def test_sources_not_used_list_wraps_long_paths(tmp_path):
    page = _page(tmp_path)
    assert LONG_PATH in page
    notice = re.search(r"<strong>Sources not used\.</strong><ul class=\"([^\"]+)\">", page)
    assert notice, "The list carries a class its wrapping rule can name"
    css = "".join(re.findall(r"<style>(.*?)</style>", page, re.S))
    rule = re.search(r"(?m)^\." + re.escape(notice.group(1)) + r"\s*\{([^}]*)\}", css)
    assert rule and "overflow-wrap: anywhere" in rule.group(1)


def test_clinvar_warning_box_wraps_long_paths(tmp_path):
    """Long cache paths inside .notice-warn wrap instead of overflowing at 320 px."""
    from allelix.reports._pipeline import ReportWarning

    clinvar_path = "/home/someone/" + "very-long-folder-name/" * 12 + "clinvar_grch38.sqlite"
    warn = ReportWarning(
        "clinvar_skipped",
        f"ClinVar was not run: the cache at {clinvar_path} is damaged.",
    )
    result = dataclasses.replace(_result([_ann()]), report_warnings=[warn])
    out = tmp_path / "warn.html"
    render_html(result, output_path=out)
    page = out.read_text()
    assert clinvar_path in page
    css = "".join(re.findall(r"<style>(.*?)</style>", page, re.S))
    rule = re.search(r"(?m)^\.notice-warn\s*\{([^}]*)\}", css)
    assert rule and "overflow-wrap: anywhere" in rule.group(1)


def test_summary_card_values_wrap_long_unbroken_words(tmp_path):
    """Summary card values (e.g. 'MyHappyGenes (Tempus)') wrap instead of overflowing at 375 px."""
    result = dataclasses.replace(_result([_ann()]), parser_display_name="MyHappyGenes (Tempus)")
    out = tmp_path / "cards.html"
    render_html(result, output_path=out)
    page = out.read_text()
    assert "MyHappyGenes (Tempus)" in page
    css = "".join(re.findall(r"<style>(.*?)</style>", page, re.S))
    rule = re.search(r"(?m)^\.card \.value\s*\{([^}]*)\}", css)
    assert rule and "overflow-wrap: anywhere" in rule.group(1)


def test_coverage_drawer_and_site_tags_wrap_on_narrow_viewports(tmp_path):
    """Coverage drawer, summary, site tags, and filter bar wrap cleanly at 320 px / 375 px."""
    from allelix.reports.high_value import UNCHECKED_IDENTITY_CONFLICT, UncheckedSite

    site = UncheckedSite(
        rsid="rs786204890",
        gene="VERY_LONG_GENE_SYMBOL_EXAMPLE",
        name="",
        reason=UNCHECKED_IDENTITY_CONFLICT,
        call="A/G",
        detail="chr10:87933147",
        own_plp=True,
    )
    out = tmp_path / "drawer.html"
    render_html(
        _result([_ann()]),
        output_path=out,
        high_value_unchecked=[site.text],
        high_value_unchecked_named=[site.text],
        high_value_unchecked_sites=[site],
    )
    page = out.read_text()
    assert '<details class="coverage-drawer">' in page
    assert "VERY_LONG_GENE_SYMBOL_EXAMPLE (rs786204890)" in page
    css = "".join(re.findall(r"<style>(.*?)</style>", page, re.S))
    drawer_rule = re.search(r"(?m)^\.coverage-drawer\s*\{([^}]*)\}", css)
    summary_rule = re.search(r"(?m)^\.coverage-drawer > summary\s*\{([^}]*)\}", css)
    tags_rule = re.search(r"(?m)^\.site-tags\s*\{([^}]*)\}", css)
    tag_rule = re.search(r"(?m)^\.site-tag\s*\{([^}]*)\}", css)
    filters_rule = re.search(r"(?m)^\.filters\s*\{([^}]*)\}", css)
    assert drawer_rule and "overflow-wrap: anywhere" in drawer_rule.group(1)
    assert summary_rule and "overflow-wrap: anywhere" in summary_rule.group(1)
    assert tags_rule and "flex-wrap: wrap" in tags_rule.group(1)
    assert tag_rule and "overflow-wrap: anywhere" in tag_rule.group(1)
    assert "max-width: 100%" in tag_rule.group(1)
    assert filters_rule and "flex-wrap: wrap" in filters_rule.group(1)
