# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Self-contained HTML report renderer.

The output is a single ``.html`` file with inline CSS and JS. No external
assets, works from ``file://``. Per ADR-0003, every annotation carries its
source attribution and the page header restates the informational posture.

v1.8.0 redesign: 5-column table (Magnitude, Gene, Genotype, Repute,
Summary) with annotations grouped by variant and ``genotype_match``. Clicking a
row opens a sliding detail sidebar showing all source annotations vertically.
"""

from __future__ import annotations

import html
import json
import re
from collections import Counter, defaultdict
from datetime import UTC, datetime
from typing import TYPE_CHECKING

from allelix import __version__
from allelix.annotators.clinvar import (
    _AGGREGATE_CAP,
    _BENIGN_CLNSIGS,
    _CLNSIG_MAGNITUDE,
    _OUTSIDE_CONFLICT_CAP,
)
from allelix.annotators.gwas import _UNKNOWN_RISK_ALLELE_MAG_CAP
from allelix.annotators.gwas import _magnitude as _gwas_magnitude
from allelix.annotators.pharmgkb import _LOE_MAGNITUDE
from allelix.models import annotation_label, annotation_site
from allelix.reports import (
    REGULATORY_NOTICE,
    SINGLE_SNP_PGX_NOTICE,
    array_quality_lines,
    atomic_write_text,
    display_filename,
    input_left_unchecked,
    input_method_label,
    is_imputed,
    placement_lines,
    unplaced_contig_line,
    vcf_quality_lines,
)
from allelix.reports._pipeline import (
    COMMON_ALLELE_AF,
    COMMON_ALLELE_MAGNITUDE,
    PANEL_NOT_ON_CHIP,
    PANEL_STATES,
    _enrichment_allele,
    gene_tokens,
    is_vcf_parser,
    panel_reason_label,
    panel_state_label,
    rollup_gwas_duplicates,
)
from allelix.reports._sources import SKIPPED
from allelix.reports.association_text import (
    effect_words,
    forward_conflict_line,
    strand_abstention_lines,
)
from allelix.reports.build_text import INCONCLUSIVE, MISMATCH, build_notices, short_source
from allelix.reports.clinvar_text import (
    SINGLE_SUBMITTER_COMMON_NOTE,
    common_allele_line,
    detail_fields,
    scored_down_line,
    scored_down_variant_text,
)
from allelix.reports.high_value import (
    DI_CALLS_NOT_CHECKED,
    UNCHECKED_DI_CALL,
    UNCHECKED_FOREIGN_ALLELES,
    UNCHECKED_IDENTITY_CONFLICT,
    UNCHECKED_NOT_IN_FILE,
    UNCHECKED_PLACED_ELSEWHERE,
    UNCHECKED_SPLIT_SITE,
    UNCHECKED_UNKNOWN_ALLELES,
    UNCHECKED_UNPLACED,
    UNCHECKED_VENDOR_PROBE,
)
from allelix.utils.allele import is_rsid
from allelix.utils.plausibility import IMPLAUSIBLE, SUSPICIOUS, most_severe

if TYPE_CHECKING:
    from collections.abc import Iterable, Sequence
    from pathlib import Path

    from allelix.models import Annotation
    from allelix.reports._pipeline import AnalysisResult, PanelCoverage
    from allelix.reports._sources import ReportWarning, SourceRecord
    from allelix.reports.diff import ChangedAnnotation, DiffResult
    from allelix.reports.high_value import UncheckedSite
    from allelix.reports.same_gene_hets import SameGeneHetGroup


# ---------------------------------------------------------------------------
# Repute classification
# ---------------------------------------------------------------------------

_BAD_SIGNIFICANCE = frozenset(
    {
        "clinvar_pathogenic",
        "clinvar_pathogenic/likely_pathogenic",
        "clinvar_likely_pathogenic",
        "clinvar_risk_factor",
        "clinvar_pathogenic,_low_penetrance",
        "clinvar_likely_pathogenic,_low_penetrance",
        "clinvar_established_risk_allele",
        "clinvar_confers_sensitivity",
        "clinvar_likely_risk_allele",
        "snpedia_bad",
    }
)

_GOOD_SIGNIFICANCE = frozenset(
    {
        "clinvar_benign",
        "clinvar_benign/likely_benign",
        "clinvar_likely_benign",
        "clinvar_protective",
        "snpedia_good",
    }
)


def _classify_repute(significance: str) -> str:
    """Derive CSS class from the significance field."""
    sig = significance.lower()
    if sig in _BAD_SIGNIFICANCE:
        return "repute-bad"
    if sig in _GOOD_SIGNIFICANCE:
        return "repute-good"
    return "repute-neutral"


def _get_repute(ann: Annotation) -> str:
    """Return ``'bad'``, ``'good'``, or ``'neutral'`` for an annotation.

    A ClinVar row scored down to ClinVar's own Conflicting or Benign view
    (ADR-0045), or as a zero-star submission on a common allele (ADR-0052),
    is neutral, whatever its submitter said.
    """
    if ann.aggregate_capped or ann.common_allele_capped:
        return "neutral"
    return _classify_repute(ann.significance).removeprefix("repute-")


# ---------------------------------------------------------------------------
# HTML escaping
# ---------------------------------------------------------------------------


def _escape(value: str) -> str:
    return html.escape(value or "", quote=True)


# ---------------------------------------------------------------------------
# Static assets
# ---------------------------------------------------------------------------

_CSS = """\
:root {
  --bg: #fafafa;
  --bg-surface: #fff;
  --text: #212121;
  --text-muted: #757575;
  --border: #e0e0e0;
  --border-light: #f0f0f0;
  --hover: rgba(0, 0, 0, 0.04);
  --selected: rgba(25, 118, 210, 0.08);
  --backdrop: rgba(0, 0, 0, 0.3);
  --panel-bg: #fff;
  --panel-shadow: rgba(0, 0, 0, 0.15);
  --notice-bg: #fff8e1;
  --notice-border: #f9a825;
  --notice-warn-bg: #fff3e0;
  --notice-warn-border: #e65100;
  --link: #1976d2;
  --phase-trans-bg: #fee2e2;
  --phase-trans-fg: #991b1b;
  --phase-cis-bg: #e0f2fe;
  --phase-cis-fg: #075985;
  --phase-unknown-bg: #fef3c7;
  --phase-unknown-fg: #92400e;
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    --bg: #121212;
    --bg-surface: #1e1e1e;
    --text: #e0e0e0;
    --text-muted: #9e9e9e;
    --border: #333;
    --border-light: #2a2a2a;
    --hover: rgba(255, 255, 255, 0.06);
    --selected: rgba(100, 181, 246, 0.12);
    --backdrop: rgba(0, 0, 0, 0.5);
    --panel-bg: #1e1e1e;
    --panel-shadow: rgba(0, 0, 0, 0.4);
    --notice-bg: #332b00;
    --notice-border: #f9a825;
    --notice-warn-bg: #331a00;
    --notice-warn-border: #e65100;
    --link: #93c5fd;
    --phase-trans-bg: #450a0a;
    --phase-trans-fg: #fca5a5;
    --phase-cis-bg: #0c4a6e;
    --phase-cis-fg: #bae6fd;
    --phase-unknown-bg: #451a03;
    --phase-unknown-fg: #fde68a;
  }
}
[data-theme="dark"] {
  --bg: #121212;
  --bg-surface: #1e1e1e;
  --text: #e0e0e0;
  --text-muted: #9e9e9e;
  --border: #333;
  --border-light: #2a2a2a;
  --hover: rgba(255, 255, 255, 0.06);
  --selected: rgba(100, 181, 246, 0.12);
  --backdrop: rgba(0, 0, 0, 0.5);
  --panel-bg: #1e1e1e;
  --panel-shadow: rgba(0, 0, 0, 0.4);
  --notice-bg: #332b00;
  --notice-border: #f9a825;
  --notice-warn-bg: #331a00;
  --notice-warn-border: #e65100;
  --link: #93c5fd;
  --phase-trans-bg: #450a0a;
  --phase-trans-fg: #fca5a5;
  --phase-cis-bg: #0c4a6e;
  --phase-cis-fg: #bae6fd;
  --phase-unknown-bg: #451a03;
  --phase-unknown-fg: #fde68a;
}

*, *::before, *::after { box-sizing: border-box; }

body {
  font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
  font-size: 14px;
  line-height: 1.5;
  color: var(--text);
  background: var(--bg);
  padding: 24px;
  margin: 0;
}
h1 { margin-bottom: .25rem; }
.subtitle { color: var(--text-muted); margin-top: 0; }
a { color: var(--link); }

.notice {
  background: var(--notice-bg, #fff8e1); border-left: 4px solid var(--notice-border, #f9a825);
  padding: 1rem; margin: 1.5rem 0; border-radius: 4px; font-size: .95rem;
  min-width: 0; max-width: 100%;
}
.panel-info { overflow-wrap: anywhere; }
/* A cache path has no spaces: let it break anywhere rather than widen the
   page on a phone (2.7.1). */
.sources-not-used { overflow-wrap: anywhere; }
.sources-off { color: var(--text-muted); font-size: 0.9em; margin: 0.5em 0; }
.details-summary { margin: .5rem 0; }
.tech-details { margin: 0 0 1.5rem; }
.tech-details > summary { cursor: pointer; font-weight: 600; }
.unchecked-all > summary { cursor: pointer; font-weight: 600; }
.notice-warn {
  background: var(--notice-warn-bg, #fff3e0);
  border-left: 4px solid var(--notice-warn-border, #e65100);
  padding: 1rem; margin: 1.5rem 0; border-radius: 4px; font-size: .95rem;
  overflow-wrap: anywhere;
}
.coverage-drawer {
  background: var(--bg-surface);
  border: 1px solid var(--border);
  border-left: 4px solid var(--text-muted);
  border-radius: 6px;
  padding: .75rem 1rem;
  margin: 0 0 1.5rem;
  font-size: .9rem;
  overflow-wrap: anywhere;
}
.coverage-drawer > summary {
  cursor: pointer;
  font-weight: 600;
  color: var(--text);
  overflow-wrap: anywhere;
}
.coverage-drawer[open] > summary { margin-bottom: .75rem; }
.coverage-section {
  padding-top: .6rem;
  margin-top: .6rem;
  border-top: 1px solid var(--border-light);
}
.coverage-section:first-of-type {
  padding-top: 0;
  margin-top: 0;
  border-top: none;
}
.coverage-section h3 {
  font-size: .9rem;
  margin: 0 0 .35rem;
  color: var(--text);
}
.coverage-section p { margin: .25rem 0; }
.coverage-section ul { margin: .35rem 0; padding-left: 1.25rem; }
.coverage-reason { margin: .5rem 0; }
.coverage-reason-note {
  margin: 0 0 .35rem;
  color: var(--text-muted);
  font-size: .85rem;
}
.site-tags {
  display: flex;
  flex-wrap: wrap;
  gap: 4px 6px;
  margin: .25rem 0 .5rem;
}
.site-tag {
  display: inline-block;
  max-width: 100%;
  padding: 2px 8px;
  border-radius: 4px;
  border: 1px solid var(--border);
  background: var(--bg);
  font-family: 'SF Mono', 'Cascadia Code', Consolas, monospace;
  font-size: 12px;
  overflow-wrap: anywhere;
}
.panel-coverage-wrap {
  margin-top: .75rem;
  max-width: 100%;
  overflow-x: auto;
  -webkit-overflow-scrolling: touch;
}
table.panel-coverage {
  width: 100%; table-layout: auto; border-collapse: collapse;
  font-size: .85rem; background: var(--bg-surface);
  border: 1px solid var(--border); border-radius: 6px;
}
table.panel-coverage th,
table.panel-coverage td {
  text-align: left; padding: .4rem .75rem;
  border-bottom: 1px solid var(--border-light);
  vertical-align: top; white-space: nowrap;
}
table.panel-coverage thead th {
  font-size: 11px; font-weight: 600;
  text-transform: uppercase; letter-spacing: 0.4px;
  color: var(--text-muted); background: var(--bg);
  border-bottom: 2px solid var(--border);
}
table.panel-coverage tbody tr:last-child td { border-bottom: none; }
table.legend-table {
  width: auto; max-width: 100%; table-layout: auto;
  border-collapse: collapse; font-size: .85rem;
  margin: .5rem 0; background: var(--bg-surface);
  border: 1px solid var(--border); border-radius: 6px;
}
table.legend-table td {
  padding: 5px 10px; border-bottom: 1px solid var(--border-light);
  vertical-align: top; text-align: left;
}
table.legend-table tr:last-child td { border-bottom: none; }
table.legend-table td:first-child { white-space: nowrap; padding-right: 16px; }
.education {
  background: var(--bg-surface); border-left: 4px solid var(--border);
  padding: 1rem 1.25rem; margin: 1.5rem 0; border-radius: 4px; font-size: .9rem;
}
.education h2 { margin-top: 0; font-size: 1.05rem; }
.education h3 { font-size: .95rem; margin: .75rem 0 .25rem; }
.education p { margin: .35rem 0; }
details.education summary { cursor: pointer; font-size: 1.05rem; }
details.education[open] summary { margin-bottom: .5rem; }

/* Summary cards */
.summary {
  display: flex; flex-wrap: wrap; gap: .75rem; margin-bottom: 1.5rem;
}
.card {
  background: var(--bg-surface); padding: .75rem 1rem; border-radius: 8px;
  flex: 1 1 140px; min-width: 110px;
  border: 1px solid var(--border);
}
.card .label {
  font-size: .75rem; color: var(--text-muted);
  text-transform: uppercase; letter-spacing: .05em;
}
.card .value { font-size: 1.2rem; font-weight: 600; overflow-wrap: anywhere; }
.card .build-source { font-size: .75rem; font-weight: 400; color: var(--text-muted); }
.card-bad .value { color: #c62828; }
.card-good .value { color: #2e7d32; }

/* Controls */
.controls {
  display: flex; flex-wrap: wrap; gap: .75rem;
  align-items: center; margin-bottom: 1rem;
}
#search {
  flex: 1 1 250px; padding: 8px 12px; border: 1px solid var(--border);
  border-radius: 6px; font-size: 14px; outline: none;
  background: var(--bg-surface); color: var(--text);
}
#search:focus { border-color: #1976d2; box-shadow: 0 0 0 2px rgba(25,118,210,.15); }
.filters { display: flex; flex-wrap: wrap; gap: 4px; }
.filter-btn, .filter-toggle {
  padding: 6px 14px; border: 1px solid var(--border); border-radius: 6px;
  background: var(--bg-surface); cursor: pointer; font-size: 13px; color: var(--text);
}
.filter-btn:hover, .filter-toggle:hover { background: var(--hover); }
.filter-btn.active, .filter-toggle.active {
  background: #1976d2; color: #fff; border-color: #1976d2;
}
.same-gene-hets {
  background: var(--bg-surface); border: 1px solid var(--border);
  border-left: 4px solid #d97706; border-radius: 8px;
  padding: 14px 16px; margin: 16px 0;
}
.same-gene-hets h2 { margin: 0 0 8px 0; font-size: 16px; }
.same-gene-het-group { margin: 10px 0; padding-top: 8px; border-top: 1px solid var(--border); }
.same-gene-het-group:first-of-type { border-top: none; padding-top: 0; }
.same-gene-het-msg { margin: 4px 0 6px 0; font-size: 13px; color: var(--text-muted); }
.same-gene-het-list { margin: 4px 0 0 18px; padding: 0; font-size: 13px; }
.phase-badge {
  display: inline-block; padding: 2px 8px; border-radius: 999px;
  font-size: 11px; font-weight: 600; margin-left: 6px; vertical-align: middle;
}
.phase-in_trans { background: var(--phase-trans-bg); color: var(--phase-trans-fg); }
.phase-in_cis { background: var(--phase-cis-bg); color: var(--phase-cis-fg); }
.phase-unknown { background: var(--phase-unknown-bg); color: var(--phase-unknown-fg); }
.print-summary-details {
  background: var(--bg-surface); border: 1px solid var(--border);
  border-radius: 8px; padding: 12px 16px; margin: 16px 0;
}
.print-summary-details > summary { cursor: pointer; font-weight: 600; font-size: 14px; }
.print-summary-header, .print-summary-footer {
  font-size: 12px; color: var(--text-muted); margin: 8px 0;
}
.print-summary-meta {
  font-size: 12px; color: var(--text-muted); margin: 4px 0 10px 0; overflow-wrap: anywhere;
}
.print-summary-body { overflow-wrap: anywhere; }
.print-summary-table {
  width: 100%; table-layout: auto; border-collapse: collapse;
  margin: 8px 0 12px 0; font-size: 12px;
  background: var(--bg-surface);
}
.print-summary-table th, .print-summary-table td {
  border: 1px solid var(--border); padding: 6px 8px; text-align: left;
  vertical-align: top; overflow-wrap: break-word;
}
.print-summary-table thead th {
  font-size: 11px; font-weight: 600;
  color: var(--text-muted); background: var(--bg);
  border-bottom: 2px solid var(--border);
}
.print-summary-table td:first-child,
.print-summary-table td code { white-space: nowrap; }
.print-summary-subhead { font-size: 13px; margin: 10px 0 4px 0; }
.print-page-frame,
.print-page-frame > tbody,
.print-page-frame > tbody > tr,
.print-page-frame > tbody > tr > td {
  display: block; width: auto; border: none; padding: 0; margin: 0; background: transparent;
}
.print-page-frame > thead,
.print-page-frame > tfoot {
  display: none;
}
.print-brand-bar { display: none; }
.print-only-heading { display: none; }
.print-summary-screen-note {
  margin: 0 0 8px 0; padding-bottom: 5px; border-bottom: 1px solid var(--border-light);
  font-size: 11px; color: var(--text-muted);
}

/* Interactive variant table */
#variant-table {
  width: 100%; table-layout: fixed; border-collapse: collapse;
  background: var(--bg-surface); border: 1px solid var(--border);
  border-radius: 8px; overflow: hidden;
}
#variant-table thead th {
  text-align: left; padding: 10px 12px;
  font-size: 11px; font-weight: 600;
  text-transform: uppercase; letter-spacing: 0.5px;
  color: var(--text-muted); background: var(--bg);
  border-bottom: 2px solid var(--border); user-select: none;
}
#variant-table th.sortable { cursor: pointer; }
#variant-table th.sortable:hover { color: var(--text); }
#variant-table th .sort-arrow {
  font-size: .7rem; margin-left: .25rem; color: var(--text-muted);
}

#variant-table th:nth-child(1) { width: 50px; }
#variant-table th:nth-child(2) { width: 100px; }
#variant-table th:nth-child(3) { width: 80px; }
#variant-table th:nth-child(4) { width: 80px; }

#variant-table tbody td {
  padding: 8px 12px; font-size: 13px;
  border-bottom: 1px solid var(--border-light); vertical-align: middle;
}
#variant-table tbody tr { cursor: pointer; transition: background-color 0.15s; }
#variant-table tbody tr:hover { background: var(--hover); }
#variant-table tbody tr.selected {
  background: var(--selected);
  box-shadow: inset 3px 0 0 #1976d2;
}

.gene-cell, .gt-cell {
  font-family: 'SF Mono', 'Cascadia Code', Consolas, monospace;
  font-size: 12px;
}
.plaus { margin-left: 6px; cursor: help; font-family: sans-serif; }
/* The warning's explanation, shown at once on hover or keyboard focus
   (2.7.0). The browser's title tooltip waits about a second, and some
   viewers never show it. It is fixed, so the table's rounded-corner
   clipping does not cut it; the page script sets --tip-left, --tip-top and
   --tip-width beside the mark and inside the window. It takes no clicks,
   so the row still opens its panel. Touch screens have no hover: the
   panel's Plausibility line explains the warning there. */
.plaus::after {
  content: attr(aria-label); position: fixed; z-index: 900;
  left: var(--tip-left, auto); top: var(--tip-top, auto);
  visibility: hidden; pointer-events: none; box-sizing: border-box;
  width: max-content; max-width: var(--tip-width, min(22rem, calc(100vw - 16px)));
  padding: 6px 8px; border-radius: 4px;
  background: var(--panel-bg); color: var(--text);
  border: 1px solid var(--border); box-shadow: 0 2px 8px var(--panel-shadow);
  font: 12px/1.4 sans-serif; white-space: normal; text-align: left;
}
@media (hover: hover) {
  .plaus:hover::after { visibility: visible; }
}
.plaus:focus-visible::after { visibility: visible; }
.plaus-implausible { color: var(--notice-warn-border); }
.plaus-suspicious  { color: var(--notice-border); }
.sum-cell {
  overflow: hidden; text-overflow: ellipsis;
  white-space: nowrap; max-width: 0;
}

/* Badges and pills */
.badge {
  display: inline-flex; align-items: center; justify-content: center;
  width: 28px; height: 28px; border-radius: 50%;
  font-weight: 700; font-size: 13px; line-height: 1;
}
.badge-bad     { background: #ef5350; color: #fff; }
.badge-good    { background: #66bb6a; color: #fff; }
.badge-neutral { background: #bdbdbd; color: #424242; }

.pill {
  display: inline-block; padding: 2px 10px; border-radius: 12px;
  font-size: 12px; font-weight: 600; white-space: nowrap;
}
.pill-bad     { background: #ffebee; color: #c62828; border: 1px solid #ef9a9a; }
.pill-good    { background: #e8f5e9; color: #2e7d32; border: 1px solid #a5d6a7; }
.cue-badge {
  display: inline-block; padding: 1px 7px; margin-left: 6px; border-radius: 10px;
  font-size: 11px; font-weight: 600; vertical-align: middle;
  background: var(--phase-unknown-bg); color: var(--phase-unknown-fg);
}
.pgx-notice {
  font-size: .88rem; color: var(--text-muted); margin: .5rem 0 .75rem;
  line-height: 1.45;
}
.pill-neutral { background: var(--bg); color: var(--text-muted); border: 1px solid var(--border); }

/* Sidebar */
.sidebar-backdrop {
  display: none; position: fixed;
  top: 0; left: 0; right: 0; bottom: 0;
  background: var(--backdrop); z-index: 999;
}
.sidebar-backdrop.open { display: block; }

.detail-panel {
  position: fixed; top: 0; right: 0;
  width: 480px; height: 100vh;
  background: var(--panel-bg);
  transform: translateX(100%);
  transition: transform 0.25s ease;
  z-index: 1000; overflow-y: auto;
  display: flex; flex-direction: column;
}
/* The shadow only on the open panel: off screen it would show as a strip
   along the window's right edge (2.7.1). */
.detail-panel.open {
  transform: translateX(0);
  box-shadow: -2px 0 12px var(--panel-shadow);
}

.panel-header {
  position: sticky; top: 0; background: var(--panel-bg); z-index: 1;
  display: flex; justify-content: space-between; align-items: center;
  padding: 12px 16px; border-bottom: 1px solid var(--border);
}
.panel-close {
  font-size: 24px; background: none; border: none;
  cursor: pointer; color: var(--text-muted); padding: 0 4px; line-height: 1;
}
.panel-close:hover { color: var(--text); }
.panel-nav {
  display: flex; align-items: center; gap: 8px;
  font-size: 13px; color: var(--text-muted);
}
.panel-nav button {
  background: none; border: 1px solid var(--border); border-radius: 4px;
  padding: 2px 8px; cursor: pointer; font-size: 13px; color: var(--text);
}
.panel-nav button:hover { background: var(--hover); }

.panel-body { padding: 16px; flex: 1; }
.panel-gene { font-size: 20px; font-weight: 700; margin: 0; }
.panel-rsid { font-size: 14px; color: var(--text-muted); margin: 2px 0 8px; }
.panel-meta { display: flex; gap: 8px; align-items: center; margin-bottom: 16px; }

.field-row {
  display: grid; grid-template-columns: 120px minmax(0, 1fr);
  gap: 4px 12px; padding: 4px 0; font-size: 13px; line-height: 1.5;
}
.field-label { color: var(--text-muted); font-size: 12px; }
.field-value {
  color: var(--text); min-width: 0;
  overflow-wrap: anywhere; word-break: break-word;
}
.ref-list {
  display: flex; flex-wrap: wrap; gap: 4px 10px;
  align-items: baseline; max-width: 100%;
}
.ref-link {
  color: var(--link); text-decoration: underline;
  text-underline-offset: 2px; overflow-wrap: anywhere; max-width: 100%;
}
.ref-link:hover { opacity: 0.85; }
.ref-link:focus-visible {
  outline: 2px solid var(--link); outline-offset: 2px; border-radius: 2px;
}
.ref-plain { overflow-wrap: anywhere; max-width: 100%; }

.source-header {
  font-size: 11px; text-transform: uppercase; letter-spacing: 0.5px;
  color: var(--text-muted); border-bottom: 1px solid var(--border);
  padding: 16px 0 4px; margin-top: 8px;
}
.ann-entry { padding-bottom: 8px; margin-bottom: 8px; }
.ann-entry:not(:last-child) {
  border-bottom: 1px solid var(--border-light);
}

.empty { padding: 2rem; text-align: center; color: var(--text-muted); font-style: italic; }

footer {
  margin-top: 3rem; padding-top: 1rem; border-top: 1px solid var(--border);
  font-size: .8rem; color: var(--text-muted);
}

/* Theme toggle */
.theme-toggle {
  background: none; border: 1px solid var(--border); border-radius: 6px;
  padding: 6px 10px; cursor: pointer; font-size: 16px; line-height: 1;
  color: var(--text);
}
.theme-toggle:hover { background: var(--hover); }

@media (max-width: 1023px) {
  .detail-panel { width: 100%; }
  #variant-table th:nth-child(2), #variant-table td:nth-child(2) { width: 80px; }
  #variant-table th:nth-child(3), #variant-table td:nth-child(3) { width: 60px; }
  #variant-table th:nth-child(4), #variant-table td:nth-child(4) { width: 70px; }
}
@media (max-width: 480px) {
  body { padding: 14px; }
  .field-row { grid-template-columns: 96px minmax(0, 1fr); gap: 2px 8px; }
}
@media screen and (max-width: 640px) {
  .print-summary-table {
    display: block; width: 100%; border: none; background: transparent;
  }
  .print-summary-table thead { display: none; }
  .print-summary-table tbody { display: block; width: 100%; }
  .print-summary-table tr {
    display: block; width: 100%; margin: 0 0 10px 0;
    border: 1px solid var(--border); border-radius: 6px;
    background: var(--bg-surface);
  }
  .print-summary-table td {
    display: block; width: 100%; border: none;
    border-bottom: 1px solid var(--border-light);
    padding: 5px 8px; white-space: normal;
    overflow-wrap: anywhere; word-break: break-word;
  }
  .print-summary-table td:last-child { border-bottom: none; }
  .print-summary-table td:first-child,
  .print-summary-table td code {
    white-space: normal; overflow-wrap: anywhere;
  }
  .print-summary-table td::before {
    content: attr(data-label); display: block;
    font-size: 10px; font-weight: 600;
    text-transform: uppercase; letter-spacing: 0.4px;
    color: var(--text-muted); margin-bottom: 2px;
  }
}
@media print {
  @page { size: auto; margin: 0.5in 0.55in; }
  :root, :root:not([data-theme="light"]), [data-theme="dark"] {
    --bg: white;
    --bg-surface: white;
    --text: black;
    --text-muted: dimgray;
    --border: silver;
    --border-light: gainsboro;
    --notice-bg: white;
    --notice-border: gray;
    --notice-warn-bg: #fff8e1;
    --notice-warn-border: #b45309;
    --link: black;
    --phase-trans-bg: #fee2e2;
    --phase-trans-fg: #7f1d1d;
    --phase-cis-bg: #e0f2fe;
    --phase-cis-fg: #0c4a6e;
    --phase-unknown-bg: #fef3c7;
    --phase-unknown-fg: #78350f;
  }
  body { background: white; color: black; padding: 0; font-size: 10.5px; line-height: 1.35; }
  .report-title, .subtitle, body > footer,
  .details-summary, .print-summary-screen-note,
  .controls, .detail-panel, .sidebar-backdrop, .theme-toggle,
  .tech-details, .coverage-drawer, .legend, .education,
  .same-gene-hets, #variant-table, .summary, .diff-changed,
  .notice.disclaimer, .panel-coverage-wrap, .panel-coverage, .empty {
    display: none !important;
  }
  .print-summary-details {
    display: block !important; border: none; padding: 0; margin: 0;
    page-break-inside: auto;
  }
  .print-summary-details > summary { display: none; }
  .print-summary-details::details-content {
    content-visibility: visible !important; display: block !important;
  }
  .print-summary-details > .print-summary-body { display: block !important; }
  .print-page-frame {
    display: table; width: 100%; border-collapse: collapse; border: none;
  }
  .print-page-frame > thead { display: table-header-group; }
  .print-page-frame > tbody { display: table-row-group; }
  .print-page-frame > tfoot { display: table-footer-group; }
  .print-page-frame > thead > tr,
  .print-page-frame > tbody > tr,
  .print-page-frame > tfoot > tr { display: table-row; }
  .print-page-frame > thead > tr > td,
  .print-page-frame > tbody > tr > td,
  .print-page-frame > tfoot > tr > td {
    display: table-cell; border: none; padding: 0; text-align: left; vertical-align: top;
  }
  .print-brand-bar {
    display: flex; align-items: center; gap: 8px;
    padding-bottom: 5px; margin-bottom: 5px;
    border-bottom: 1.5px solid #4338ca;
  }
  .print-brand-logo { flex: 0 0 22px; width: 22px; height: 22px; }
  .print-brand-wordmark {
    font-size: 15px; font-weight: 700; letter-spacing: -0.02em; color: var(--text);
    margin-right: 6px;
  }
  .print-brand-subtitle { font-size: 10.5px; color: var(--text-muted); }
  .print-brand-version {
    margin-left: auto; font-size: 9.5px; color: var(--text-muted);
    font-family: 'SF Mono', 'Cascadia Code', Consolas, monospace;
  }
  .print-only-heading { display: none; }
  .print-summary-header {
    margin: 0 0 7px 0; padding-bottom: 4px; border-bottom: 1px solid var(--border-light);
    font-size: 9.5px; color: var(--text-muted);
  }
  .print-summary-footer {
    margin: 8px 0 0 0; padding-top: 5px; border-top: 1px solid var(--border-light);
    font-size: 9px; color: var(--text-muted);
  }
  .print-summary-meta { font-size: 9.5px; margin: 3px 0 7px 0; }
  .print-summary-subhead {
    font-size: 11px; margin: 7px 0 3px 0;
    break-after: avoid; page-break-after: avoid;
  }
  .print-summary-table { font-size: 9.5px; margin: 4px 0 8px 0; }
  .print-summary-table thead { display: table-header-group; }
  .print-summary-table th, .print-summary-table td { padding: 3px 5px; }
  .print-summary-table tr, .same-gene-het-group {
    break-inside: avoid; page-break-inside: avoid;
  }
  a { text-decoration: none; color: black; }
}
"""

# The array caveat in "Reading This Report", and its replacement for input
# whose genotypes are imputed (MyHeritage low-pass WGS).
_PSEUDOGENE_NOTE = """\
<h3>Pseudogene cross-hybridization</h3>
<p>Some genes have known pseudogenes with high sequence similarity
(e.g., PKD1 has six pseudogenes sharing &gt;97% identity). Array-based
genotyping probes can cross-hybridize, producing false genotype calls.
If a result seems inconsistent with your health history, confirmatory
testing by a different method is recommended.</p>
"""

# How each imputed input was produced, for the "Imputed genotypes" note.
_IMPUTATION_ORIGIN: dict[str, str] = {
    "low-pass-wgs-imputed": (
        "This file comes from low-pass whole genome sequencing: each position was\n"
        "read only about twice, and most genotypes were filled in (imputed) from a\n"
        "reference panel of other people."
    ),
    "array-imputed": (
        "This file extends a genotyping array by imputation: most of its genotypes\n"
        "were not measured but filled in (imputed) from a reference panel of other\n"
        "people."
    ),
}
_IMPUTATION_ORIGIN_DEFAULT = (
    "Most genotypes in this file were filled in (imputed) from a reference panel\n"
    "of other people rather than measured."
)
_IMPUTATION_NOTE = """\
<h3>Imputed genotypes</h3>
<p>{origin} Imputation is accurate for common variants
and least reliable for rare ones, which are the variants most findings in this
report are about. Confirm any finding by direct genotyping before acting on
it.</p>
"""


def _education_section(input_method: str) -> str:
    """The "Reading This Report" section, with the caveat that fits the input."""
    if is_imputed(input_method):
        origin = _IMPUTATION_ORIGIN.get(input_method, _IMPUTATION_ORIGIN_DEFAULT)
        return _EDUCATION_SECTION.replace(_PSEUDOGENE_NOTE, _IMPUTATION_NOTE.format(origin=origin))
    return _EDUCATION_SECTION


_EDUCATION_SECTION = """\
<details class="education">
<summary><strong>Reading This Report</strong></summary>

<h3>Pseudogene cross-hybridization</h3>
<p>Some genes have known pseudogenes with high sequence similarity
(e.g., PKD1 has six pseudogenes sharing &gt;97% identity). Array-based
genotyping probes can cross-hybridize, producing false genotype calls.
If a result seems inconsistent with your health history, confirmatory
testing by a different method is recommended.</p>

<h3>ClinVar aggregation</h3>
<p>ClinVar aggregates submissions from multiple sources. Different submitters
may classify the same variant differently, and significance labels may be
paired with conditions from a different submitter&rsquo;s entry. Single-submitter
entries carry less weight than expert-panel-reviewed classifications.</p>

<h3>Carrier vs. affected</h3>
<p>A variant classified as pathogenic in a recessive condition requires two
copies to cause disease. If you are heterozygous (one copy), you are a carrier.
Carrier status does not typically cause symptoms but may be relevant for family
planning.</p>
<p>A call marked <strong>Hemizygous</strong> is one the file declares as a single
copy, such as an X chromosome call in a male. For an X-linked recessive
condition, one copy of a pathogenic allele on a male's single X can cause the
condition; it does not make him a carrier in the sense above.</p>

<h3>The &#x26A0; warning</h3>
<p>&#x26A0; beside a genotype means the call looks doubtful because the
variant&rsquo;s frequency in gnomAD is at or under Allelix&rsquo;s limit for that
call (under it for two copies). With the default limits, that is two copies
of an allele below 0.01% in gnomAD, or one copy of an allele that gnomAD
lists with no carriers. A call this rare can be a genotyping or sequencing
error; confirm it before relying on it.
Allelix can only check variants with population counts in gnomAD, so no
&#x26A0; is not a guarantee.</p>

<h3>Confirmatory testing</h3>
<p>No genotyping platform is 100% accurate. Clinically significant findings
should be confirmed with an independent method before making medical
decisions.</p>
</details>
"""

_MAGNITUDE_LEGEND_TEMPLATE = """\
<details class="education">
<summary><strong>Understanding Magnitude Scores</strong></summary>

<p>Each annotation source uses its own criteria to assign a magnitude score
(0&ndash;10) that reflects clinical importance. Higher scores warrant more
attention. The score shown in the table is the maximum across all source
annotations for that variant.</p>

{scored_sources}
<h3>SNPedia (community-curated)</h3>
<p>Magnitude is assigned directly by community editors (0&ndash;10 scale).
Higher scores indicate greater clinical or personal relevance as judged by
contributors. See <a href="https://www.snpedia.com/index.php/Magnitude" \
target="_blank" rel="noopener noreferrer">\
SNPedia&rsquo;s magnitude documentation</a> for details.</p>

<h3>CADD (predicted deleteriousness)</h3>
<p>CADD PHRED scores rank how deleterious a variant is predicted to be,
relative to all possible human SNVs. CADD predicts how disruptive a change
is, not whether its effect is good or bad for you: ClinVar and the other
sources say that, and a protective variant can score high.</p>
<table class="legend-table">
<tr><td><strong>&ge; 30</strong></td><td>Top 0.1% predicted deleterious</td></tr>
<tr><td><strong>&ge; 20</strong></td><td>Top 1% predicted deleterious</td></tr>
<tr><td><strong>&ge; 10</strong></td><td>Top 10% predicted deleterious</td></tr>
<tr><td><strong>&lt; 10</strong></td><td>Below the top 10%</td></tr>
</table>

<h3>AlphaMissense (missense pathogenicity)</h3>
<p>DeepMind&rsquo;s protein-structure-based pathogenicity prediction for
missense variants. Score 0&ndash;1; higher = more likely pathogenic.</p>
<table class="legend-table">
<tr><td><strong>&ge; 0.564</strong></td><td>Likely pathogenic</td></tr>
<tr><td><strong>0.340 &ndash; 0.564</strong></td><td>Ambiguous</td></tr>
<tr><td><strong>&lt; 0.340</strong></td><td>Likely benign</td></tr>
</table>

</details>
"""

# The ClinVar, ClinPGx and GWAS sections of the legend are generated from the
# scoring code, so the legend cannot drift from the scores again.
_LEGEND_TABLE = '<table class="legend-table">'

_LOE_TEXT: dict[str, str] = {
    "1a": "CPIC guideline or FDA label",
    "1b": "strong clinical evidence",
    "2a": "moderate evidence",
    "2b": "moderate evidence, weaker replication",
    "3": "a single study or unreplicated evidence",
    "4": "case reports, non-significant studies or in vitro evidence",
}

# GWAS p-value tiers as ``_magnitude`` tests them (``p <= threshold``),
# strongest first, with a note; the score shown is the code's own.
_GWAS_TIERS: tuple[tuple[float, str], ...] = (
    (5e-100, ""),
    (5e-20, ""),
    (5e-8, " (genome-wide significance)"),
    (5e-6, " (suggestive)"),
    (5e-4, " (nominal)"),
)
# ``_magnitude``'s odds-ratio steps: (at or above, at or below, added).
_GWAS_ODDS_RATIO_STEPS: tuple[tuple[float, float, float], ...] = (
    (3.0, 0.33, 1.0),
    (2.0, 0.5, 0.5),
)
_GWAS_MAGNITUDE_CEILING = 9.0


def _num(value: float) -> str:
    """``9.0`` as ``9``, ``8.5`` as ``8.5``."""
    return f"{value:g}"


def _p_html(p: float) -> str:
    """``5e-08`` as ``5&times;10<sup>-8</sup>``."""
    mantissa, exponent = f"{p:.0e}".split("e")
    return f"{mantissa}&times;10<sup>{int(exponent)}</sup>"


def _clinvar_label(term: str) -> str:
    """``likely_pathogenic,_low_penetrance`` as ``Likely pathogenic, low penetrance``."""
    text = term.replace("_", " ").replace("vus-", "VUS-")
    return text[:1].upper() + text[1:]


def _legend_rows(rows: list[tuple[str, str]]) -> str:
    cells = "".join(
        f"<tr><td><strong>{score}</strong></td><td>{text}</td></tr>" for score, text in rows
    )
    return f"{_LEGEND_TABLE}{cells}</table>"


def _clinvar_legend() -> str:
    by_score: dict[float, list[str]] = defaultdict(list)
    for term, score in _CLNSIG_MAGNITUDE.items():
        label = _clinvar_label(term)
        if term in _BENIGN_CLNSIGS:
            label += " (shown with --include-benign)"
        by_score[score].append(label)
    rows = [(_num(score), " / ".join(by_score[score])) for score in sorted(by_score, reverse=True)]
    caps = ", ".join(
        f"{_escape(_clinvar_label(term))} {_num(cap)}"
        for term, cap in sorted(_AGGREGATE_CAP.items(), key=lambda item: -item[1])
    )
    return (
        "<h3>ClinVar (clinical significance)</h3>\n"
        "<p>Each submission is scored by its own classification:</p>\n"
        f"{_legend_rows(rows)}\n"
        "<p>A disease classification is never scored above ClinVar&rsquo;s own "
        f"classification of the variant: {caps}. Outranked Pathogenic or Likely pathogenic "
        "submissions kept beside a classification of another kind are scored "
        f"{_num(_OUTSIDE_CONFLICT_CAP)} when their review tier also holds other disease "
        "classifications.</p>\n"
        "<p>A Pathogenic or Likely pathogenic submission with zero stars (no assertion "
        "criteria, or no classification provided) is scored "
        f"{_num(COMMON_ALLELE_MAGNITUDE)} when gnomAD gives ClinVar&rsquo;s allele a "
        f"frequency of {_num(COMMON_ALLELE_AF * 100)}% or more.</p>\n"
        "<p>A classification without a score here is not shown; the report counts it.</p>\n"
    )


def _pgx_notice_lines_html() -> str:
    return "<br>".join(_escape(line) for line in SINGLE_SNP_PGX_NOTICE.splitlines())


def _clinpgx_legend() -> str:
    rows = [
        (_num(score), f"Level {level.upper()} &mdash; {_LOE_TEXT[level]}")
        for level, score in sorted(_LOE_MAGNITUDE.items(), key=lambda item: -item[1])
    ]
    return (
        f"<h3>ClinPGx (pharmacogenomic evidence)</h3>\n{_legend_rows(rows)}\n"
        f'<p class="pgx-notice">{_pgx_notice_lines_html()}</p>\n'
    )


def _gwas_legend() -> str:
    rows = [
        (_num(_gwas_magnitude(threshold, None)), f"p &le; {_p_html(threshold)}{note}")
        for threshold, note in _GWAS_TIERS
    ]
    rows.append((_num(_gwas_magnitude(None, None)), "weaker or no p-value"))
    steps = "; ".join(
        f"+{_num(added)} at {_num(high)} or more (or {_num(low)} or less)"
        for high, low, added in _GWAS_ODDS_RATIO_STEPS
    )
    return (
        "<h3>GWAS Catalog (trait associations)</h3>\n"
        f"{_legend_rows(rows)}\n"
        "<p>When the study reports a confirmed odds ratio, the score rises: "
        f"{steps}; at most {_num(_GWAS_MAGNITUDE_CEILING)}. When the study does not name "
        f"its risk allele, the score is at most {_num(_UNKNOWN_RISK_ALLELE_MAG_CAP)}.</p>\n"
    )


_MAGNITUDE_LEGEND = _MAGNITUDE_LEGEND_TEMPLATE.replace(
    "{scored_sources}", _clinvar_legend() + "\n" + _clinpgx_legend() + "\n" + _gwas_legend()
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _input_method_banner(method: str) -> str:
    """The input's declared genotyping method, e.g. MyHeritage low-pass WGS."""
    label = input_method_label(method)
    if not label:
        return ""
    caution = (
        " Rare variants are the least reliable imputed calls; confirm any finding by"
        " direct genotyping."
        if is_imputed(method)
        else ""
    )
    return (
        '<div class="notice"><strong>Input method.</strong> '
        f"{_escape(label[0].upper() + label[1:])}.{_escape(caution)}</div>"
    )


def _vcf_quality_banner(lines: list[str]) -> str:
    """What the input's quality checks found: VCF gating, array calls ClinVar cannot match."""
    if not lines:
        return ""
    items = "".join(f"<li>{_escape(line)}</li>" for line in lines)
    return f'<div class="notice"><strong>Input quality.</strong><ul>{items}</ul></div>'


# Routine chip/data-quality warning codes consolidated into the neutral
# coverage drawer below summary cards. Any other ReportWarning code stays
# fail-open as a top-of-page warning banner.
_COVERAGE_DRAWER_WARNING_CODES: frozenset[str] = frozenset(
    {
        "identity_locus_conflict",
        "clinvar_rsid_placed_elsewhere",
        "listed_rsid_unbound",
        "listed_rsid_unnamed",
        "position_found_rsid_dropped",
        "compound_haplotype_records",
    }
)


def _report_warnings_banner(warnings: list[ReportWarning]) -> str:
    """Top-of-page hazard warnings (``report_warnings``), one ``notice-warn`` each.

    ``di_calls_not_checked`` and routine chip/data-quality codes
    (``_COVERAGE_DRAWER_WARNING_CODES``) are consolidated into the collapsible
    coverage drawer below the summary cards; genuine run/file hazards stay
    visible at the top.
    """
    return "".join(
        f'<div class="notice-warn"><strong>Warning.</strong> {_escape(w.message)}</div>'
        for w in warnings
        if w.code != DI_CALLS_NOT_CHECKED and w.code not in _COVERAGE_DRAWER_WARNING_CODES
    )


def _coverage_warnings_section(warnings: list[ReportWarning]) -> tuple[str, int]:
    """Routine placement and rsID notes rendered neutrally inside the coverage drawer."""
    routine = [w for w in warnings if w.code in _COVERAGE_DRAWER_WARNING_CODES]
    if not routine:
        return "", 0
    items = "".join(f"<li>{_escape(w.message)}</li>" for w in routine)
    return (
        f'<div class="coverage-section"><h3>Placement &amp; rsID notes</h3><ul>{items}</ul></div>',
        len(routine),
    )


# A report warning that already names a source's failure, by warning code:
# that source is left out of "Sources not used", so the top says it once.
_WARNING_NAMES_SOURCE = {"clinvar_skipped": "clinvar"}


def _sources_failed_banner(sources: list[SourceRecord], warnings: list[ReportWarning]) -> str:
    """Sources whose cache could not be used: the user can act on these.

    A source a report warning already names (``_WARNING_NAMES_SOURCE``) is
    left out; with nothing else, there is no box.
    """
    warned = {_WARNING_NAMES_SOURCE[w.code] for w in warnings if w.code in _WARNING_NAMES_SOURCE}
    failed = [s for s in sources if s.failed and s.name not in warned]
    if not failed:
        return ""
    items = "".join(f"<li>{_escape(s.message)}</li>" for s in failed)
    return (
        '<div class="notice"><strong>Sources not used.</strong>'
        f'<ul class="sources-not-used">{items}</ul></div>'
    )


def _sources_off_line(sources: list[SourceRecord]) -> str:
    """Sources the user turned off."""
    chosen = [s for s in sources if s.state == SKIPPED and not s.failed]
    if not chosen:
        return ""
    names = ", ".join(f"{_escape(s.display_name)} ({_escape(s.choice_text)})" for s in chosen)
    return f'<p class="sources-off">Not run by choice: {names}.</p>'


def _clinvar_coverage_section(
    scored_down: int,
    unrecognised: int,
    common_allele: int,
    scored_down_variants: list[Annotation] | None = None,
) -> tuple[str, int, int]:
    """ADR-0045, ADR-0052: ClinVar rows scored down or not shown, inside the coverage drawer.

    Returns ``(html, total_scored_down, unrecognised)``.
    """
    lines = [
        line for line in (scored_down_line(scored_down), common_allele_line(common_allele)) if line
    ]
    if scored_down and scored_down_variants:
        lines[1:1] = [scored_down_variant_text(a) for a in scored_down_variants]
    if unrecognised:
        lines.append(
            f"{unrecognised} ClinVar row(s) not shown: their classification is not one "
            "Allelix scores yet."
        )
    if not lines:
        return "", 0, 0
    items = "".join(f"<li>{_escape(line)}</li>" for line in lines)
    return (
        f'<div class="coverage-section"><h3>ClinVar scoring notes</h3><ul>{items}</ul></div>',
        scored_down + common_allele,
        unrecognised,
    )


def _strand_banner(abstentions: dict[str, dict[str, int]]) -> str:
    """GWAS and SNPedia rows not assessed because their strand was not settled."""
    lines = strand_abstention_lines(abstentions)
    if not lines:
        return ""
    items = "".join(f"<li>{_escape(line)}</li>" for line in lines)
    return f'<div class="notice"><strong>Strand.</strong><ul>{items}</ul></div>'


def _gwas_banner(abstentions: dict[str, dict[str, int]]) -> str:
    """GWAS Catalog rows not assessed because forward-strand alleles conflicted."""
    line = forward_conflict_line(abstentions)
    if not line:
        return ""
    return f'<div class="notice"><strong>GWAS Catalog.</strong> {_escape(line)}</div>'


# The top of the HTML report: a short disclaimer and genuine run/file hazard
# warnings stay visible; general run notes sit in "Technical details", and
# routine coverage/data-quality notes sit in one calm drawer below the summary
# cards. JSON and terminal output keep every item unchanged.
_SHORT_DISCLAIMER = (
    "This report shows what public databases say about the variants in your file. "
    "It is for information only, not medical advice or a diagnosis."
)
_DETAILS_UNCHECKED = "Some calls could not be checked."
_DETAILS_BELOW = "Details below."
_DETAILS_SUMMARY_PLAIN = "More about how this report was made is in the details below."


def _rows(count: int, verb: str) -> str:
    """``1 ClinVar row was <verb>`` or ``N ClinVar rows were <verb>``."""
    if count == 1:
        return f"1 ClinVar row was {verb}."
    return f"{count:,} ClinVar rows were {verb}."


def _details_summary(*, unchecked: bool, scored_down: int, not_shown: int) -> str:
    """The line above "Technical details", naming only what the section holds."""
    parts = [_DETAILS_UNCHECKED] if unchecked else []
    if scored_down:
        parts.append(_rows(scored_down, "scored down"))
    if not_shown:
        parts.append(_rows(not_shown, "not shown"))
    if not parts:
        return _DETAILS_SUMMARY_PLAIN
    return " ".join([*parts, _DETAILS_BELOW])


def _technical_details(notices: list[str], *, summary: str) -> str:
    """The summary line and the collapsed section holding ``notices`` (HTML)."""
    line = _escape(summary)
    return (
        f'<p class="details-summary">{line}</p>'
        '<details class="tech-details"><summary>Technical details</summary>'
        f"{''.join(notices)}</details>"
    )


def _hv_nocall_banner(warnings: list[str] | None) -> str:
    if not warnings:
        return ""
    items = "".join(f"<li>{_escape(w)}</li>" for w in warnings)
    return (
        '<div class="notice-warn"><strong>High-value no-calls.</strong> '
        "The following clinically important SNPs returned no genotype call:"
        f"<ul>{items}</ul></div>"
    )


# Priority order when one rsID has multiple unchecked reasons in the HTML
# coverage drawer: each distinct rsID is shown once under its primary reason.
_UNCHECKED_REASON_ORDER: tuple[str, ...] = (
    UNCHECKED_SPLIT_SITE,
    UNCHECKED_IDENTITY_CONFLICT,
    UNCHECKED_DI_CALL,
    UNCHECKED_NOT_IN_FILE,
    UNCHECKED_UNPLACED,
    UNCHECKED_PLACED_ELSEWHERE,
    UNCHECKED_FOREIGN_ALLELES,
    UNCHECKED_UNKNOWN_ALLELES,
    UNCHECKED_VENDOR_PROBE,
)

# Concise once-per-reason descriptions for the HTML coverage drawer. None
# claims a disabled or missing source read the call.
_UNCHECKED_REASON_INFO: dict[str, tuple[str, str]] = {
    UNCHECKED_SPLIT_SITE: (
        "Contradicting split VCF records",
        "Sites written across multiple VCF records that contradict each other, "
        "so no source read them. Not assessed: neither a finding nor a normal result.",
    ),
    UNCHECKED_IDENTITY_CONFLICT: (
        "rsID placed at another locus",
        "Calls at a position the rsID identity table does not give for that rsID, "
        "so no source read the conflicting allele. Not assessed: neither a finding "
        "nor a normal result.",
    ),
    UNCHECKED_DI_CALL: (
        "Deletion/insertion (D/I) codes",
        "Array calls written as D or I codes cannot be matched against variant "
        "databases. Not assessed: neither a finding nor a normal result.",
    ),
    UNCHECKED_NOT_IN_FILE: (
        "Reference-carried sites absent from VCF",
        "No record in this VCF; the reference genome carries the ClinVar variant "
        "allele here, so a homozygous carrier has no record either (a gVCF or "
        "all-sites VCF distinguishes them). Not assessed.",
    ),
    UNCHECKED_UNPLACED: (
        "Unplaced rsID list rows",
        "Rows of the rsID and genotype list that could not be placed on this "
        "build, so ClinVar could not check them.",
    ),
    UNCHECKED_PLACED_ELSEWHERE: (
        "rsID placed elsewhere in ClinVar",
        "ClinVar places these rsIDs elsewhere on this build, so ClinVar did not "
        "report another variant's row at this position under them.",
    ),
    UNCHECKED_FOREIGN_ALLELES: (
        "Allele outside rsID's known alleles",
        "Calls naming a base that is not one of the rsID's own known alleles at "
        "this position, so ClinVar did not match them to another rsID's row there.",
    ),
    UNCHECKED_UNKNOWN_ALLELES: (
        "rsID alleles unknown at this position",
        "Calls whose rsID has no known alleles at this position in any source, "
        "so ClinVar did not check them against the variant there.",
    ),
    UNCHECKED_VENDOR_PROBE: (
        "Vendor probes without an rsID",
        "ClinVar does not match a vendor probe to the variant at its position, "
        "so ClinVar did not check these sites.",
    ),
}

_UNCHECKED_LINE_RE = re.compile(r"^(?P<site>.+?):\s+(?P<body>.+)$")
_PARENS_ID_RE = re.compile(r"^(?P<label>.+?)\s+\((?P<id>[^()]+)\)$")
_CALLED_PREFIX_RE = re.compile(r"^called\s+\S+,\s*", re.IGNORECASE)


def _site_tag_label(gene: str, name: str, rsid: str) -> str:
    """Compact ``GENE (rsID)`` tag for the coverage drawer."""
    if gene:
        return f"{gene} ({rsid})"
    if name:
        return f"{name} ({rsid})"
    return rsid


def _unchecked_site_key(site: UncheckedSite) -> tuple[str, str, int]:
    """Locus-aware identity key for unchecked sites so reused vendor probes never collapse."""
    if not is_rsid(site.rsid) and site.chromosome and site.position > 0:
        return (site.rsid, site.chromosome, site.position)
    return (site.rsid, "", 0)


def _deduplicate_unchecked_sites(
    sites: list[UncheckedSite],
) -> list[tuple[str, str, str, str, tuple[str, ...]]]:
    """Deduplicate multi-reason sites by locus-aware identity, preserving reused vendor probes."""
    by_key: dict[tuple[str, str, int], list[UncheckedSite]] = defaultdict(list)
    loci_per_rsid: dict[str, set[tuple[str, int]]] = defaultdict(set)
    for site in sites:
        key = _unchecked_site_key(site)
        by_key[key].append(site)
        if key[1] and key[2] > 0:
            loci_per_rsid[site.rsid].add((key[1], key[2]))

    rank = {reason: idx for idx, reason in enumerate(_UNCHECKED_REASON_ORDER)}
    deduped: list[tuple[str, str, str, str, tuple[str, ...]]] = []
    for (rsid, chrom, pos), group in by_key.items():
        ordered = sorted(group, key=lambda s: (rank.get(s.reason, len(rank)), s.reason))
        primary = ordered[0]
        gene = primary.gene or next((s.gene for s in ordered if s.gene), "")
        name = primary.name or next((s.name for s in ordered if s.name), "")
        texts = tuple(dict.fromkeys(s.text for s in ordered))
        show_loc = bool(
            chrom
            and pos > 0
            and (len(loci_per_rsid.get(rsid, ())) > 1 or any(s.show_locus for s in ordered))
        )
        display_id = f"{rsid}, chr{chrom}:{pos}" if show_loc else rsid
        deduped.append((primary.reason, gene, name, display_id, texts))
    return deduped


def _parse_unchecked_line(line: str) -> tuple[str, str, str]:
    """Fallback parser for raw unchecked site strings: ``(tag_label, site_id, reason_body)``."""
    m = _UNCHECKED_LINE_RE.match(line)
    if not m:
        return line, line, ""
    site_part, body = m.group("site").strip(), m.group("body").strip()
    pm = _PARENS_ID_RE.match(site_part)
    if pm:
        label, site_id = pm.group("label").strip(), pm.group("id").strip()
        gene = label.split()[0] if label else ""
        tag = f"{gene} ({site_id})" if gene else site_id
    else:
        site_id = site_part
        tag = site_part
    reason_body = _CALLED_PREFIX_RE.sub("", body)
    return tag, site_id, reason_body


def _unchecked_coverage_section(
    sites: list[str] | None,
    named: list[str] | None = None,
    counts: list[str] | None = None,
    structured_sites: list[UncheckedSite] | None = None,
) -> tuple[str, int]:
    """High-value and Pathogenic sites not checked, grouped once per reason.

    Inside the coverage drawer, named sites are deduplicated by rsID across
    reasons and displayed as compact ``GENE (rsID)`` tags under a single
    explanation per reason. Counted roll-up lines follow, and every full
    per-site detail stays available in a nested collapsed ``<details>``.
    Returns ``(section_html, distinct_site_count)``.
    """
    all_lines = list(sites) if sites else [s.text for s in (structured_sites or ())]
    if not all_lines:
        return "", 0

    parts: list[str] = []
    if structured_sites:
        inline_sites = (
            [s for s in structured_sites if s.named_inline] if counts else list(structured_sites)
        )
        deduped = _deduplicate_unchecked_sites(inline_sites)
        grouped: dict[str, list[tuple[str, str, str, tuple[str, ...]]]] = defaultdict(list)
        for reason, gene, name, rsid, texts in deduped:
            grouped[reason].append((gene, name, rsid, texts))
        order = list(_UNCHECKED_REASON_ORDER)
        for reason in sorted(
            grouped, key=lambda r: (order.index(r) if r in order else len(order), r)
        ):
            entries = sorted(
                grouped[reason], key=lambda item: (item[0].upper() or "\uffff", item[2])
            )
            heading, explanation = _UNCHECKED_REASON_INFO.get(
                reason,
                (reason.replace("_", " ").capitalize(), "Could not be fully checked."),
            )
            tags = "".join(
                f'<span class="site-tag" title="{_escape(" | ".join(texts))}">'
                f"{_escape(_site_tag_label(gene, name, rsid))}</span>"
                for gene, name, rsid, texts in entries
            )
            parts.append(
                '<div class="coverage-reason">'
                f'<p class="coverage-reason-note"><strong>{_escape(heading)} '
                f"({len(entries):,}):</strong> {_escape(explanation)}</p>"
                f'<div class="site-tags">{tags}</div></div>'
            )
        distinct_total = len({_unchecked_site_key(s) for s in structured_sites})
    else:
        inline_lines = list(named or []) if counts else list(all_lines)
        seen_ids: dict[str, tuple[str, str, list[str]]] = {}
        for line in inline_lines:
            tag, site_id, reason_body = _parse_unchecked_line(line)
            if site_id not in seen_ids:
                seen_ids[site_id] = (tag, reason_body, [line])
            else:
                seen_ids[site_id][2].append(line)
        by_body: dict[str, list[tuple[str, str, list[str]]]] = defaultdict(list)
        for site_id, (tag, reason_body, lines_for_id) in seen_ids.items():
            by_body[reason_body].append((tag, site_id, lines_for_id))
        for reason_body, body_entries in by_body.items():
            note = reason_body or "Could not be fully checked."
            tags = "".join(
                f'<span class="site-tag" title="{_escape(" | ".join(lines_for_id))}">'
                f"{_escape(tag)}</span>"
                for tag, _sid, lines_for_id in body_entries
            )
            parts.append(
                '<div class="coverage-reason">'
                f'<p class="coverage-reason-note"><strong>{len(body_entries):,} site(s):</strong> '
                f"{_escape(note)}</p>"
                f'<div class="site-tags">{tags}</div></div>'
            )
        distinct_total = len({_parse_unchecked_line(line)[1] for line in all_lines})

    if counts:
        count_items = "".join(f"<li>{_escape(line)}</li>" for line in counts)
        parts.append(f'<ul class="coverage-counts">{count_items}</ul>')

    total_entries = len(all_lines)
    detail_items = "".join(f"<li>{_escape(line)}</li>" for line in all_lines)
    detail_summary = (
        "The 1 site not checked"
        if total_entries == 1
        else f"All {total_entries:,} sites not checked"
    )
    parts.append(
        f'<details class="unchecked-all"><summary>{detail_summary}</summary>'
        f"<ul>{detail_items}</ul></details>"
    )

    section_html = (
        '<div class="coverage-section">'
        "<h3>High-value &amp; pathogenic sites not checked</h3>"
        f"{''.join(parts)}</div>"
    )
    return section_html, distinct_total


def _coverage_drawer(
    *,
    warnings: list[ReportWarning],
    unchecked_sites_text: list[str] | None,
    unchecked_named: list[str] | None,
    unchecked_counts: list[str] | None,
    unchecked_structured: list[UncheckedSite] | None,
    clinvar_scored_down: int,
    clinvar_unrecognised: int,
    clinvar_common_allele: int,
    clinvar_scored_down_variants: list[Annotation] | None,
) -> str:
    """One calm, neutral-styled collapsible drawer below summary cards.

    Consolidates routine chip/data-quality notices (``identity_locus_conflict``,
    ``clinvar_rsid_placed_elsewhere``, ``High-value sites not checked``,
    ``ClinVar rows scored down``) without emitting loud top-of-page warning
    banners. Omitted when none of these items are present.
    """
    unchecked_html, n_unchecked = _unchecked_coverage_section(
        unchecked_sites_text,
        unchecked_named,
        unchecked_counts,
        unchecked_structured,
    )
    placement_html, n_placement = _coverage_warnings_section(warnings)
    clinvar_html, n_scored_down, n_not_shown = _clinvar_coverage_section(
        clinvar_scored_down,
        clinvar_unrecognised,
        clinvar_common_allele,
        clinvar_scored_down_variants,
    )
    sections = [s for s in (unchecked_html, placement_html, clinvar_html) if s]
    if not sections:
        return ""

    summary_parts: list[str] = []
    if n_unchecked:
        summary_parts.append(
            "1 unchecked site" if n_unchecked == 1 else f"{n_unchecked:,} unchecked sites"
        )
    if n_scored_down:
        summary_parts.append(
            "1 ClinVar row scored down"
            if n_scored_down == 1
            else f"{n_scored_down:,} ClinVar rows scored down"
        )
    if n_not_shown:
        summary_parts.append(
            "1 ClinVar row not shown"
            if n_not_shown == 1
            else f"{n_not_shown:,} ClinVar rows not shown"
        )
    if n_placement:
        summary_parts.append(
            "1 placement note" if n_placement == 1 else f"{n_placement:,} placement notes"
        )
    summary_suffix = f" ({' · '.join(summary_parts)})" if summary_parts else ""
    return (
        '<details class="coverage-drawer">'
        f"<summary>Coverage &amp; data-quality notes{_escape(summary_suffix)}</summary>"
        f"{''.join(sections)}</details>"
    )


def _panel_coverage_section(coverage: PanelCoverage | None, parser_name: str = "") -> str:
    """Render the Panel coverage section (ADR-0051); quiet when no panel was supplied.

    One row per requested rsID with its gene, genotype, state and number
    of shown annotations. The four state counts sum to the number
    requested. VCF input has no chip: an rsID absent from it is "not in
    file", which may mean reference at that position or no variant call.
    """
    if coverage is None:
        return ""
    vcf = is_vcf_parser(parser_name)
    counts = ", ".join(
        f"{coverage['counts'][state]} {panel_state_label(state, vcf=vcf)}"
        for state in PANEL_STATES
    )
    note = (
        " An rsID not in the file may be reference at that position, or have no variant call."
        if vcf and coverage["counts"][PANEL_NOT_ON_CHIP]
        else ""
    )
    rows = "".join(
        f"<tr><td><code>{_escape(v['rsid'])}</code></td>"
        f"<td>{_escape(v['gene'] or '')}</td>"
        f"<td>{'<code>' + _escape(v['genotype']) + '</code>' if v['genotype'] else ''}</td>"
        f"<td>{panel_state_label(v['state'], vcf=vcf)}</td>"
        + (f"<td>{_escape(panel_reason_label(v['reason']))}</td>" if vcf else "")
        + f"<td>{v['annotation_count']}</td></tr>"
        for v in coverage["variants"]
    )
    table = (
        "<div class='panel-coverage-wrap'>"
        "<table class='panel-coverage'><thead><tr><th>rsID</th><th>Gene</th>"
        "<th>Genotype</th><th>State</th>"
        + ("<th>Reason</th>" if vcf else "")
        + "<th>Annotations</th></tr></thead>"
        f"<tbody>{rows}</tbody></table></div>"
        if rows
        else ""
    )
    return (
        '<div class="notice"><strong>Panel coverage.</strong> '
        f"{coverage['requested']} requested: {counts}.{note}{table}</div>"
    )


def _license_attributions(annotators_used: list[tuple[str, str | None]]) -> str:
    """Build license attribution HTML from annotator LicenseDescriptors."""
    import logging

    from allelix.annotators import get_annotator_class

    logger = logging.getLogger(__name__)
    parts: list[str] = []
    for name, _version in annotators_used:
        cls = get_annotator_class(name)
        if cls is None:
            logger.warning("No annotator class found for '%s' — attribution omitted", name)
            continue
        desc = cls.license
        source_link = desc.source_url or desc.license_url
        parts.append(
            f" <a href='{_escape(source_link)}' target='_blank' rel='noopener noreferrer'>"
            f"{_escape(cls.display_name)}</a>: "
            f"{_escape(desc.attribution_text)}"
            f" (<a href='{_escape(desc.license_url)}' target='_blank' "
            f"rel='noopener noreferrer'>license</a>)"
        )
    return "".join(parts)


# ClinVar's star rating for every aggregate (germline, oncogenicity and
# somatic clinical impact) and per-submission review status it defines
# (https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/), in
# the lower-case spaced form; the cache writes ClinVar's own spelling, and an
# underscored form (``criteria_provided,_single_submitter``) reads the same.
_REVIEW_STATUS_STARS: dict[str, int] = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, multiple submitters": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, conflicting interpretations": 1,
    "criteria provided, single submitter": 1,
    "no assertion criteria provided": 0,
    "no assertion provided": 0,
    "no classification provided": 0,
    "no classifications from unflagged records": 0,
    "no classification for the single variant": 0,
    "no classification for the individual variant": 0,
    "no interpretation for the single variant": 0,
    "flagged submission": 0,
}


def _status_key(status: str | None) -> str:
    """A review status in the lower-case spaced form ``_REVIEW_STATUS_STARS`` uses."""
    return " ".join((status or "").replace("_", " ").lower().split())


def _review_stars(status: str | None) -> str:
    """Render a ClinVar review status as filled/empty stars.

    A status ClinVar does not define gives no stars, never a guess.
    """
    star_count = _REVIEW_STATUS_STARS.get(_status_key(status))
    if star_count is None:
        return ""
    return "★" * star_count + "☆" * (4 - star_count)


# ---------------------------------------------------------------------------
# Variant grouping
# ---------------------------------------------------------------------------


def _group_annotations(
    annotations: list[Annotation],
) -> list[list[Annotation]]:
    """Group annotations by variant, ``genotype_match`` and site; sort by max magnitude.

    The variant is its rsID, or its locus when it has none (ADR-0046). The
    site keeps one rsID read at two places apart: the VCF record, else the
    locus. The record comes first, so a trimmed ClinVar allele (ADR-0047)
    stays with its record's other findings. The record is the call's own,
    so a split site's call, whose alleles come from two records (ADR-0062),
    is one row like the merged record. An rsID list has no site.
    """
    groups: dict[tuple, list[Annotation]] = defaultdict(list)
    for ann in annotations:
        record = ann.call_index if ann.call_index is not None else ann.record_index
        if record is not None:
            site: tuple | None = ("record", record)
        elif ann.locus is not None:
            site = ("locus", ann.locus)
        else:
            site = None
        key = (annotation_label(ann), ann.genotype_match, site)
        groups[key].append(ann)
    return sorted(
        groups.values(),
        key=lambda g: max(a.magnitude for a in g),
        reverse=True,
    )


# ---------------------------------------------------------------------------
# Variant data JSON
# ---------------------------------------------------------------------------


def _cadd_label(phred: float) -> str:
    """The panel's CADD value: the score, and its tier as a prediction (2.6.2).

    CADD's own term, framed as a prediction: shown next to a Good finding,
    "most deleterious" read as a verdict on the person's health.
    """
    for floor, tier in ((30, "top 0.1%"), (20, "top 1%"), (10, "top 10%")):
        if phred >= floor:
            return f"{phred:.1f} ({tier} predicted deleterious)"
    return f"{phred:.1f}"


def _serialize_allele_frequency(af: float) -> float:
    """Serialize allele frequency with significant-figure precision (no 5e-7 jump)."""
    if af <= 0.0:
        return 0.0
    return float(f"{af:.6g}")


def _add_metrics(target: dict, ann: Annotation) -> None:
    """Copy the annotation's enrichment values into ``target`` where it has none yet."""
    if ann.allele_frequency is not None and "allele_frequency" not in target:
        target["allele_frequency"] = _serialize_allele_frequency(ann.allele_frequency)
    if ann.am_pathogenicity is not None and "am_pathogenicity" not in target:
        target["am_pathogenicity"] = round(ann.am_pathogenicity, 4)
    if ann.am_class and "am_class" not in target:
        target["am_class"] = ann.am_class
    if ann.cadd_phred is not None and "cadd_phred" not in target:
        target["cadd_phred"] = round(ann.cadd_phred, 1)
        target["cadd_label"] = _cadd_label(target["cadd_phred"])


def _build_variant_data(sorted_groups: list[list[Annotation]]) -> str:
    """Serialize grouped annotations to JSON for the detail sidebar."""
    variant_data = []
    # A label shared by more than one group shows each group's position.
    shared = Counter(annotation_label(group[0]) for group in sorted_groups)
    for group in sorted_groups:
        display = max(group, key=lambda a: a.magnitude)
        entry: dict = {
            "rsid": annotation_label(display),
            "gene": display.gene or "",
            "genotype": display.genotype_match,
            "zygosity": display.zygosity,
            "plausibility": most_severe([a.plausibility for a in group]),
            "annotations": [],
        }
        # Empty, and no Position row, unless another group has this label.
        site = annotation_site(display)
        entry["locus"] = ""
        if site is not None and shared[entry["rsid"]] > 1:
            entry["locus"] = f"{site[0]}:{site[1]}"
        ordered = sorted(group, key=lambda a: -a.magnitude)
        # gnomAD, AlphaMissense and CADD describe one allele each. A variant
        # with more than one allele lists them per allele, never on one line.
        alleles = [_enrichment_allele(ann) or ann.alt for ann in ordered]
        several = len(set(alleles) - {""}) > 1
        per_allele: dict[str, dict] = {}
        for ann, allele in zip(ordered, alleles, strict=True):
            _add_metrics(per_allele.setdefault(allele, {}) if several else entry, ann)
        entry["allele_metrics"] = [
            {"allele": allele, **metrics} for allele, metrics in per_allele.items() if metrics
        ]
        for ann in ordered:
            a: dict = {"source": ann.source, "magnitude": ann.magnitude}
            if ann.significance:
                a["significance"] = ann.significance
            if ann.aggregate_review_status:
                a["reviewStatus"] = ann.aggregate_review_status
                # The panel's Review Status row: the stars of ClinVar's
                # review of the variant as a whole, or its text itself for a
                # status ClinVar does not define. Never guessed from the
                # submissions or the submission's own tier.
                a["reviewStars"] = (
                    _review_stars(ann.aggregate_review_status) or ann.aggregate_review_status
                )
            if ann.review_status:
                # The submission's own review status, shown beside the stars
                # only where it says something they do not.
                a["submissionReviewStatus"] = ann.review_status
                if _status_key(ann.review_status) != _status_key(ann.aggregate_review_status):
                    a["submissionReviewDiffers"] = True
            # Label and value pairs for the detail panel: ClinVar's own
            # classification and the split (ADR-0045), a GWAS row's effect;
            # always present, as the panel script reads it.
            a["clinvar"] = [list(pair) for pair in detail_fields(ann)]
            effect = effect_words(ann)
            if effect:
                a["clinvar"].append(["Effect", effect])
            if ann.imputed_rare_call:
                a["clinvar"].append(
                    [
                        "Imputation",
                        "Imputed rare call — rare variants are the least reliable imputed "
                        "calls; confirm by direct genotyping",
                    ]
                )
            if ann.condition:
                a["condition"] = ann.condition
            if ann.description:
                a["description"] = ann.description
            if ann.references:
                a["references"] = ann.references
            if ann.attribution:
                a["attribution"] = ann.attribution
            a["repute"] = _get_repute(ann)
            if ann.category:
                a["category"] = ann.category
            if ann.single_submitter_common_allele:
                a["singleSubmitterCommon"] = True
            if ann.imputed_rare_call:
                a["imputedRareCall"] = True
            entry["annotations"].append(a)
        variant_data.append(entry)

    # Every "<" is written as \u003c: in a script element, "<!--" and
    # "<script" change how the browser finds the closing tag, not only "</".
    # JSON.parse reads it back as "<".
    json_str = json.dumps(variant_data, ensure_ascii=False)
    return json_str.replace("<", "\\u003c")


# ---------------------------------------------------------------------------
# Row rendering
# ---------------------------------------------------------------------------


def _build_search_text(group: list[Annotation]) -> str:
    """Concatenate all searchable fields from all annotations in a group."""
    parts: list[str] = []
    display = max(group, key=lambda a: a.magnitude)
    parts.extend(
        [
            annotation_label(display),
            display.gene,
            display.genotype_match,
            display.zygosity,
            most_severe([a.plausibility for a in group]),
        ]
    )
    for ann in group:
        parts.extend(
            [
                ann.source,
                ann.significance,
                ann.condition,
                ann.description,
                ann.attribution,
                ann.gene,
                ann.am_class,
                SINGLE_SUBMITTER_COMMON_NOTE if ann.single_submitter_common_allele else "",
                "imputed rare call" if ann.imputed_rare_call else "",
            ]
        )
    return " ".join(p for p in parts if p).lower()


def _summary_text(group: list[Annotation]) -> str:
    """Build the summary cell content."""
    display = max(group, key=lambda a: a.magnitude)
    source_label = _escape(display.attribution or display.source)
    extra = len(group) - 1
    prefix = f"[{source_label} +{extra}]" if extra > 0 else f"[{source_label}]"
    text = _escape(display.condition or display.description or "")
    return f"{prefix} {text}"


# ADR-0041: hover text for the warning icon beside a flagged genotype.
_PLAUSIBILITY_TITLES: dict[str, str] = {
    IMPLAUSIBLE: (
        "Implausible call: homozygous for an allele that is very rare in gnomAD. "
        "Often a genotyping artifact; confirm before relying on it."
    ),
    SUSPICIOUS: (
        "Suspicious call: gnomAD's frequency of this allele is at or below the limit for one "
        "copy (by default, gnomAD reports no carriers). Confirm before relying on it."
    ),
}


def _plausibility_icon(plausibility: str) -> str:
    """The warning mark beside a flagged genotype, or "" (2.6.2).

    Only a warning is shown. A call that was not assessed gets no mark: the
    JSON report keeps its value and reason (ADR-0050, amendment 2.6.2).
    """
    warning = _PLAUSIBILITY_TITLES.get(plausibility)
    if warning is None:
        return ""
    return (
        f'<span class="plaus plaus-{plausibility}" tabindex="0" role="img"'
        f' aria-label="{_escape(warning)}">⚠</span>'
    )


def _row_html(
    group: list[Annotation],
    row_id: int,
    acmg_genes: frozenset[str] = frozenset(),
) -> str:
    """Render a single variant group as an HTML table row."""
    display = max(group, key=lambda a: a.magnitude)
    repute = _get_repute(display)
    mag = max(a.magnitude for a in group)
    search_text = _build_search_text(group)
    plausibility = most_severe([a.plausibility for a in group])
    is_acmg = any(bool(acmg_genes & gene_tokens(a.gene or "", source=a.source)) for a in group)
    cues: list[str] = []
    if any(a.single_submitter_common_allele for a in group):
        cues.append(
            f' <span class="cue-badge cue-common">{_escape(SINGLE_SUBMITTER_COMMON_NOTE)}</span>'
        )
    if any(a.imputed_rare_call for a in group):
        cues.append(' <span class="cue-badge cue-imputed">Imputed rare call</span>')

    return (
        f'<tr data-row-id="{row_id}"'
        f' data-magnitude="{mag:.1f}"'
        f' data-gene="{_escape(display.gene)}"'
        f' data-genotype="{_escape(display.genotype_match)}"'
        f' data-repute="{_escape(repute)}"'
        f' data-acmg="{"1" if is_acmg else "0"}"'
        f' data-plausibility="{_escape(plausibility)}"'
        f' data-search-text="{_escape(search_text)}">'
        f'<td class="mag-cell">'
        f'<span class="badge badge-{repute}">{int(mag)}</span></td>'
        f'<td class="gene-cell">{_escape(display.gene) or "—"}</td>'
        f'<td class="gt-cell">{_escape(display.genotype_match)}'
        f"{_plausibility_icon(plausibility)}</td>"
        f'<td class="repute-cell">'
        f'<span class="pill pill-{repute}">{repute.capitalize()}</span></td>'
        f'<td class="sum-cell">{_summary_text(group)}{"".join(cues)}</td>'
        "</tr>"
    )


# ---------------------------------------------------------------------------
# Inline JavaScript
# ---------------------------------------------------------------------------

_SCRIPT = """\
<script>
document.addEventListener("DOMContentLoaded", function() {
  /* --- Theme toggle: every page, with or without findings (2.7.1) --- */
  var toggleBtn = document.getElementById("theme-toggle");
  function setTheme(theme) {
    document.documentElement.setAttribute("data-theme", theme);
    toggleBtn.textContent = theme === "dark" ? "\\u2600" : "\\u263E";
  }
  toggleBtn.addEventListener("click", function() {
    var current = document.documentElement.getAttribute("data-theme");
    if (!current) {
      var prefersDark = window.matchMedia("(prefers-color-scheme: dark)").matches;
      setTheme(prefersDark ? "light" : "dark");
    } else {
      setTheme(current === "dark" ? "light" : "dark");
    }
  });

  /* --- Print Summary button + Ctrl+P / Cmd+P auto-expand on every page --- */
  var printDetails = document.getElementById("print-summary-details");
  var printWasOpen = false;
  window.addEventListener("beforeprint", function() {
    if (printDetails) {
      printWasOpen = printDetails.open;
      printDetails.open = true;
    }
  });
  window.addEventListener("afterprint", function() {
    if (printDetails) {
      printDetails.open = printWasOpen;
    }
  });
  var printBtn = document.getElementById("print-summary-btn");
  if (printBtn) {
    printBtn.addEventListener("click", function() {
      window.print();
    });
  }

  /* A page without findings has no table and no page data. */
  var tbody = document.querySelector("#variant-table tbody");
  if (!tbody) return;
  var variantData = JSON.parse(
    document.getElementById("variant-data").textContent
  );
  var searchInput = document.getElementById("search");
  var panel = document.getElementById("detail-panel");
  var backdrop = document.getElementById("backdrop");
  var panelBody = document.getElementById("panel-body");
  var panelPos = document.getElementById("panel-position");
  var activeFilter = "all";
  var acmgOnly = false;
  var selectedIndex = -1;

  /* --- Filter counts --- */
  var allRows = Array.from(tbody.querySelectorAll("tr"));
  document.getElementById("count-all").textContent = allRows.length;
  document.getElementById("count-bad").textContent =
    allRows.filter(function(r){ return r.dataset.repute === "bad"; }).length;
  document.getElementById("count-good").textContent =
    allRows.filter(function(r){ return r.dataset.repute === "good"; }).length;
  document.getElementById("count-neutral").textContent =
    allRows.filter(function(r){ return r.dataset.repute === "neutral"; }).length;
  var acmgCountEl = document.getElementById("count-acmg");
  if (acmgCountEl) {
    acmgCountEl.textContent = allRows.filter(function(r){ return r.dataset.acmg === "1"; }).length;
  }

  /* --- Search + filter --- */
  function getVisibleRows() {
    return Array.from(tbody.querySelectorAll("tr")).filter(
      function(r) { return r.style.display !== "none"; }
    );
  }

  function applyFilters() {
    var term = searchInput.value.toLowerCase();
    allRows.forEach(function(row) {
      var matchesSearch = !term || row.dataset.searchText.indexOf(term) !== -1;
      var matchesFilter =
        activeFilter === "all" || row.dataset.repute === activeFilter;
      var matchesAcmg = !acmgOnly || row.dataset.acmg === "1";
      row.style.display = matchesSearch && matchesFilter && matchesAcmg ? "" : "none";
    });
    selectedIndex = -1;
    allRows.forEach(function(r) { r.classList.remove("selected"); });
  }

  searchInput.addEventListener("input", applyFilters);

  document.querySelectorAll(".filter-btn").forEach(function(btn) {
    btn.addEventListener("click", function() {
      document.querySelectorAll(".filter-btn").forEach(function(b) {
        b.classList.remove("active");
      });
      btn.classList.add("active");
      activeFilter = btn.dataset.filter;
      applyFilters();
    });
  });

  var acmgBtn = document.getElementById("acmg-filter");
  if (acmgBtn) {
    acmgBtn.addEventListener("click", function() {
      acmgOnly = !acmgOnly;
      acmgBtn.classList.toggle("active", acmgOnly);
      acmgBtn.setAttribute("aria-pressed", acmgOnly ? "true" : "false");
      applyFilters();
    });
  }

  /* --- Sort --- */
  document.querySelectorAll("th.sortable").forEach(function(th) {
    th.addEventListener("click", function() {
      var key = th.dataset.sort;
      var rows = Array.from(tbody.querySelectorAll("tr"));

      var wasAsc = th.classList.contains("sort-asc");
      document.querySelectorAll("th.sortable").forEach(function(h) {
        h.classList.remove("sort-asc", "sort-desc", "sort-active");
        var arrow = h.querySelector(".sort-arrow");
        if (arrow) arrow.textContent = "";
      });

      var dir = wasAsc ? -1 : 1;
      th.classList.add("sort-active", dir === 1 ? "sort-asc" : "sort-desc");
      var arrow = th.querySelector(".sort-arrow");
      if (arrow) arrow.textContent = dir === 1 ? "\\u25B2" : "\\u25BC";

      var reputeOrder = {"bad": 0, "neutral": 1, "good": 2};
      rows.sort(function(a, b) {
        var av = a.dataset[key];
        var bv = b.dataset[key];
        if (key === "magnitude") return dir * (Number(av) - Number(bv));
        if (key === "repute") {
          var ao = reputeOrder[av] !== undefined ? reputeOrder[av] : 1;
          var bo = reputeOrder[bv] !== undefined ? reputeOrder[bv] : 1;
          return dir * (ao - bo);
        }
        return dir * av.localeCompare(bv);
      });
      rows.forEach(function(row) { tbody.appendChild(row); });
    });
  });

  /* --- Sidebar --- */
  function populatePanel(row) {
    var idx = Number(row.dataset.rowId);
    var v = variantData[idx];
    if (!v) return;

    var visible = getVisibleRows();
    var pos = visible.indexOf(row) + 1;
    panelPos.textContent = pos + " of " + visible.length;

    var h = '<h2 class="panel-gene">' + esc(v.gene || "\\u2014") + "</h2>";
    h += '<div class="panel-rsid">' + esc(v.rsid) + "</div>";

    var dispAnn = v.annotations[0];
    var repute = dispAnn ? dispAnn.repute : "neutral";
    var mag = dispAnn ? Math.floor(dispAnn.magnitude) : 0;
    h += '<div class="panel-meta">';
    h += '<span class="badge badge-' + repute + '">' + mag + "</span>";
    h += '<span class="pill pill-' + repute + '">' +
         repute.charAt(0).toUpperCase() + repute.slice(1) + "</span>";
    h += "</div>";

    h += fieldRow("Genotype", v.genotype);
    h += fieldRow("Zygosity", v.zygosity);
    // Set only when another row has the same rsID (one rsID at two sites).
    if (v.locus) h += fieldRow("Position", v.locus);
    if (v.plausibility === "implausible")
      h += fieldRow("Plausibility",
        "\u26a0 Implausible: homozygous for an allele that is very rare " +
        "in gnomAD; often a genotyping artifact");
    else if (v.plausibility === "suspicious")
      h += fieldRow("Plausibility",
        "\u26a0 Suspicious: gnomAD's frequency of this allele is at or below " +
        "the limit for one copy (by default, gnomAD reports no carriers)");

    var hasMetrics = v.allele_frequency != null ||
                     v.am_pathogenicity != null || v.cadd_phred != null;
    if (hasMetrics || v.allele_metrics.length) {
      h += '<div class="source-header">VARIANT METRICS</div>';
      if (hasMetrics) h += metricRows(v, "");
      // More than one allele: each value is shown with the allele it is for.
      for (var mi = 0; mi < v.allele_metrics.length; mi++) {
        var m = v.allele_metrics[mi];
        h += metricRows(m, m.allele + ": ");
      }
    }

    var groups = {};
    var groupOrder = [];
    for (var i = 0; i < v.annotations.length; i++) {
      var a = v.annotations[i];
      var src = a.source;
      if (!groups[src]) { groups[src] = []; groupOrder.push(src); }
      groups[src].push(a);
    }
    for (var gi = 0; gi < groupOrder.length; gi++) {
      var src = groupOrder[gi];
      var anns = groups[src];
      h += '<div class="source-header">' + esc(src) + "</div>";
      for (var ai = 0; ai < anns.length; ai++) {
        var a = anns[ai];
        h += '<div class="ann-entry">';
        h += fieldRow("Magnitude", a.magnitude.toFixed(1));
        if (a.significance)
          h += fieldRow("Significance", a.significance);
        // The aggregate's stars and its own words; a status ClinVar does
        // not define is its own text, shown once with no stars.
        if (a.reviewStars)
          h += fieldRow("Review Status", a.reviewStars === a.reviewStatus
            ? a.reviewStars : a.reviewStars + " " + a.reviewStatus);
        if (a.submissionReviewDiffers)
          h += fieldRow("Submission Review", a.submissionReviewStatus);
        for (var ci = 0; ci < a.clinvar.length; ci++)
          h += fieldRow(a.clinvar[ci][0], a.clinvar[ci][1]);
        if (a.condition) h += fieldRow("Condition", a.condition);
        if (a.description)
          h += fieldRow("Description", a.description);
        if (a.attribution)
          h += fieldRow("Attribution", a.attribution);
        if (a.references && a.references.length)
          h += fieldRowHtml("References", renderReferences(a.references));
        h += "</div>";
      }
    }
    panelBody.innerHTML = h;
  }

  function formatAlleleFrequency(af) {
    if (af <= 0) return "0%";
    var pct = af * 100;
    if (pct >= 1) return pct.toFixed(1) + "%";
    if (pct >= 0.0001) return Number(pct.toPrecision(3)).toString() + "%";
    return pct.toExponential(1) + "%";
  }

  function metricRows(m, prefix) {
    var rows = "";
    if (m.allele_frequency != null)
      rows += fieldRow("Frequency", prefix + formatAlleleFrequency(m.allele_frequency));
    if (m.am_pathogenicity != null) {
      var amText = m.am_pathogenicity.toFixed(3);
      if (m.am_class) amText += " (" + m.am_class + ")";
      rows += fieldRow("AlphaMissense", prefix + amText);
    }
    if (m.cadd_phred != null) rows += fieldRow("CADD PHRED", prefix + m.cadd_label);
    return rows;
  }

  function fieldRow(label, value) {
    return fieldRowHtml(label, esc(String(value)));
  }

  function fieldRowHtml(label, valueHtml) {
    return '<div class="field-row"><div class="field-label">' +
           esc(label) + '</div><div class="field-value">' +
           valueHtml + "</div></div>";
  }

  function escAttr(s) {
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function referenceUrl(ref) {
    if (typeof ref !== "string" || !ref) return null;
    var m;
    if ((m = /^pubmed:(\\d+)$/.exec(ref)))
      return "https://pubmed.ncbi.nlm.nih.gov/" + m[1] + "/";
    if ((m = /^gwas:(GCST\\d+)$/.exec(ref)))
      return "https://www.ebi.ac.uk/gwas/studies/" + m[1];
    if ((m = /^clinvar:allele\\/(\\d+)$/.exec(ref)))
      return "https://www.ncbi.nlm.nih.gov/clinvar/variation/" + m[1] + "/";
    if ((m = /^pharmgkb:annotation\\/(\\d+)$/.exec(ref)))
      return "https://www.clinpgx.org/summaryAnnotation/" + m[1];
    if (ref.indexOf("https://") === 0 && !/[\\s\\x00-\\x1f\\x7f"'<>`\\\\]/.test(ref)) {
      try {
        var u = new URL(ref);
        if (
          u.protocol === "https:" &&
          u.hostname &&
          /^[A-Za-z0-9-]+(?:\\.[A-Za-z0-9-]+)+$/.test(u.hostname) &&
          !u.username &&
          !u.password
        ) {
          return ref;
        }
      } catch (err) {
        return null;
      }
    }
    return null;
  }

  function renderReferences(refs) {
    var parts = [];
    for (var i = 0; i < refs.length; i++) {
      var ref = String(refs[i]);
      var url = referenceUrl(ref);
      if (url) {
        parts.push(
          '<a class="ref-link" href="' + escAttr(url) +
          '" target="_blank" rel="noopener noreferrer">' + esc(ref) + "</a>"
        );
      } else {
        parts.push('<span class="ref-plain">' + esc(ref) + "</span>");
      }
    }
    return '<span class="ref-list">' + parts.join("") + "</span>";
  }

  function esc(s) {
    var d = document.createElement("div");
    d.appendChild(document.createTextNode(s));
    return d.innerHTML;
  }

  function openPanel(row) {
    populatePanel(row);
    panel.classList.add("open");
    backdrop.classList.add("open");
  }

  function closePanel() {
    panel.classList.remove("open");
    backdrop.classList.remove("open");
  }

  function selectRow(row) {
    allRows.forEach(function(r) { r.classList.remove("selected"); });
    row.classList.add("selected");
    row.scrollIntoView({ block: "nearest" });
    if (panel.classList.contains("open")) {
      populatePanel(row);
    }
  }

  /* Row click */
  tbody.addEventListener("click", function(e) {
    var row = e.target.closest("tr");
    if (!row) return;
    var rows = getVisibleRows();
    selectedIndex = rows.indexOf(row);
    selectRow(row);
    openPanel(row);
  });

  /* Close */
  document.getElementById("panel-close").addEventListener("click", closePanel);
  backdrop.addEventListener("click", closePanel);

  /* Prev / Next */
  document.getElementById("panel-prev").addEventListener("click", function() {
    var rows = getVisibleRows();
    if (selectedIndex > 0) {
      selectedIndex--;
      selectRow(rows[selectedIndex]);
    }
  });
  document.getElementById("panel-next").addEventListener("click", function() {
    var rows = getVisibleRows();
    if (selectedIndex < rows.length - 1) {
      selectedIndex++;
      selectRow(rows[selectedIndex]);
    }
  });

  /* --- Warning tooltip: beside its mark, inside the window --- */
  function placeTip(mark) {
    var box = mark.getBoundingClientRect();
    var view = document.documentElement;
    var gap = 8;
    var width = Math.min(352, view.clientWidth - 2 * gap);
    var left = Math.min(box.left - gap, view.clientWidth - gap - width);
    mark.style.setProperty("--tip-width", width + "px");
    mark.style.setProperty("--tip-left", Math.max(gap, left) + "px");
    mark.style.setProperty("--tip-top", (box.bottom + 6) + "px");
    var height = parseFloat(getComputedStyle(mark, "::after").height) || 0;
    var top = box.bottom + 6;
    if (top + height > view.clientHeight - gap) top = box.top - 6 - height;
    top = Math.max(gap, Math.min(top, view.clientHeight - gap - height));
    mark.style.setProperty("--tip-top", top + "px");
  }
  function tipTarget(e) {
    var mark = e.target.closest && e.target.closest(".plaus");
    if (mark) placeTip(mark);
  }
  document.addEventListener("pointerover", tipTarget);
  document.addEventListener("focusin", tipTarget);
  function replaceShownTip() {
    var mark = document.querySelector(".plaus:hover, .plaus:focus-visible");
    if (mark) placeTip(mark);
  }
  window.addEventListener("scroll", replaceShownTip, { passive: true });
  window.addEventListener("resize", replaceShownTip);

  /* Keyboard */
  document.addEventListener("keydown", function(e) {
    if (document.activeElement === searchInput) return;
    var rows = getVisibleRows();
    if (!rows.length) return;

    if (e.key === "Escape") { closePanel(); return; }
    if (e.key === "ArrowDown") {
      e.preventDefault();
      selectedIndex = Math.min(selectedIndex + 1, rows.length - 1);
      selectRow(rows[selectedIndex]);
    }
    if (e.key === "ArrowUp") {
      e.preventDefault();
      selectedIndex = Math.max(selectedIndex - 1, 0);
      selectRow(rows[selectedIndex]);
    }
    if (
      e.key === "Enter" &&
      selectedIndex >= 0 &&
      !(document.activeElement &&
        document.activeElement.closest("a, button, summary, input"))
    ) {
      openPanel(rows[selectedIndex]);
    }
  });

});
</script>
"""


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------


_CLINVAR_VAR_ID_RE = re.compile(r"^clinvar:allele/(\d+)$")


def _clinvar_variation_id(references: Sequence[str]) -> str:
    """Extract numeric ClinVar VariationID from ``clinvar:allele/<id>`` reference tokens."""
    for ref in references:
        m = _CLINVAR_VAR_ID_RE.match(ref)
        if m:
            return m.group(1)
    return ""


def _mane_hgvs_cell(consequence: dict | None) -> str:
    """Format compact MANE transcript and HGVS notation for the printable summary."""
    if not isinstance(consequence, dict):
        return "—"
    tx = str(consequence.get("transcript") or "")
    prefix = f"{tx}:" if tx else ""
    parts = [str(consequence[k]) for k in ("hgvsc", "hgvsp", "hgvsg") if consequence.get(k)]
    cleaned = [p[len(prefix) :] if prefix and p.startswith(prefix) else p for p in parts]
    hgvs = " / ".join(cleaned)
    if tx and hgvs:
        return f"{tx}: {hgvs}"
    return tx or hgvs or "—"


def _gnomad_freq_cell(ann: Annotation) -> str:
    """Format compact gnomAD AF / FAF95 text for the printable summary."""
    parts: list[str] = []
    if ann.allele_frequency is not None:
        parts.append(f"AF {ann.allele_frequency:.4g}")
    faf95 = ann.gnomad_faf95 if ann.gnomad_faf95 is not None else ann.clinvar_allele_af
    if faf95 is not None:
        parts.append(f"FAF95 {faf95:.4g}")
    return ", ".join(parts) if parts else "—"


def _truncate_words(text: str, limit: int = 140) -> str:
    """Truncate ``text`` at a word boundary ending in ``…`` when over ``limit``."""
    if len(text) <= limit:
        return text
    if limit <= 1:
        return "\u2026"
    head = text[: limit - 1]
    if not text[limit - 1].isspace() and not head[-1].isspace():
        parts = head.rsplit(None, 1)
        if len(parts) == 2 and parts[0]:
            head = parts[0]
    cleaned = head.rstrip(" ,;:-") or head.rstrip()
    return f"{cleaned}\u2026"


def _preview_filter_tokens(tokens: list[str], singular: str, plural: str, limit: int = 8) -> str:
    label = singular if len(tokens) == 1 else plural
    shown = ", ".join(tokens[:limit])
    suffix = ", \u2026" if len(tokens) > limit else ""
    return f"{len(tokens)} {label} ({shown}{suffix})"


def _custom_filter_scope_text(
    genes: Sequence[str] | None,
    rsids: Sequence[str] | None,
    *,
    filter_path: Path | None = None,
) -> str | None:
    """Concise description of a filter scope (built-in panel, ``--filter-file``, or gene/rsID)."""
    if genes is None and rsids is None and filter_path is None:
        return None
    gene_list = sorted({g.strip().upper() for g in (genes or ()) if g.strip()})
    rsid_list = sorted({r.strip() for r in (rsids or ()) if r.strip()})
    if filter_path is not None:
        prefix = f"Custom filter ({display_filename(filter_path)}): "
    elif gene_list and rsid_list:
        prefix = "Gene / rsID filter: "
    elif gene_list:
        prefix = "Gene filter: "
    elif rsid_list:
        prefix = "rsID filter: "
    else:
        prefix = "Filter: "
    if not gene_list and not rsid_list:
        return f"{prefix}empty filter (0 genes, 0 rsIDs — matches no variants)"
    parts: list[str] = []
    if gene_list:
        parts.append(_preview_filter_tokens(gene_list, "gene", "genes"))
    if rsid_list:
        parts.append(_preview_filter_tokens(rsid_list, "rsID", "rsIDs"))
    return prefix + ", ".join(parts)


_PRINT_BRAND_SVG = (
    '<svg class="print-brand-logo" viewBox="0 0 32 32" width="22" height="22" '
    'fill="none" xmlns="http://www.w3.org/2000/svg" aria-hidden="true" focusable="false">'
    '<circle cx="16" cy="16" r="14" stroke="#4338ca" stroke-width="1.5" opacity="0.35"/>'
    '<path d="M10 6C10 6 22 12 22 16C22 20 10 26 10 26" stroke="#4338ca" '
    'stroke-width="2" stroke-linecap="round" fill="none"/>'
    '<path d="M22 6C22 6 10 12 10 16C10 20 22 26 22 26" stroke="#4338ca" '
    'stroke-width="2" stroke-linecap="round" fill="none" opacity="0.45"/>'
    '<circle cx="10" cy="10" r="2" fill="#4338ca"/>'
    '<circle cx="22" cy="10" r="2" fill="#4338ca" opacity="0.45"/>'
    '<circle cx="16" cy="16" r="2" fill="#4338ca" opacity="0.75"/>'
    '<circle cx="22" cy="22" r="2" fill="#4338ca"/>'
    '<circle cx="10" cy="22" r="2" fill="#4338ca" opacity="0.45"/>'
    "</svg>"
)


def _printable_summary_section(
    result: AnalysisResult,
    filtered: Sequence[Annotation],
    same_gene_hets: Sequence[SameGeneHetGroup],
    panel_info: dict[str, object] | None,
    *,
    custom_filter_scope: str | None = None,
    high_value_unchecked: Sequence[str] | None = None,
    high_value_unchecked_named: Sequence[str] | None = None,
    high_value_unchecked_counts: Sequence[str] | None = None,
    high_value_unchecked_sites: Sequence[UncheckedSite] | None = None,
) -> str:
    """Render the branded Printable Summary block (auto-expanded in ``@media print``)."""
    # 1. ClinVar >= 2-star Pathogenic / Likely pathogenic (un-capped).
    # Review-star inclusion uses aggregate_review_status strictly (never
    # per-submission review_status fallback) so un-aggregated submissions
    # cannot overstate aggregate review strength.
    from collections import Counter

    from allelix.reports.same_gene_hets import _QUALIFYING_SIGNIFICANCES, _variant_display_label

    clinvar_buckets: dict[tuple[object, ...], list[tuple[Annotation, int]]] = {}
    for a in filtered:
        if a.source != "clinvar":
            continue
        if a.significance not in _QUALIFYING_SIGNIFICANCES:
            continue
        if a.aggregate_capped or a.common_allele_capped or a.outside_aggregate:
            continue
        status_text = a.aggregate_review_status
        stars = _REVIEW_STATUS_STARS.get(_status_key(status_text)) or 0
        if stars < 2:
            continue
        var_id = _clinvar_variation_id(a.references) or ""
        if a.locus is not None and a.locus[1] > 0:
            dedup_key: tuple[object, ...] = (
                "locus",
                a.locus[0],
                a.locus[1],
                a.locus_ref or "",
                a.alt,
                var_id,
                a.condition,
                a.rsid,
                a.genotype_match,
            )
        else:
            dedup_key = (
                "unplaced",
                a.rsid,
                a.locus_ref or "",
                a.alt,
                var_id,
                a.condition,
                a.genotype_match,
            )
        clinvar_buckets.setdefault(dedup_key, []).append((a, stars))

    clinvar_high: list[tuple[Annotation, int]] = []
    for bucket in clinvar_buckets.values():
        best = min(
            bucket,
            key=lambda item: (
                -item[0].magnitude,
                -item[1],
                item[0].rsid,
                _clinvar_variation_id(item[0].references) or "",
                item[0].condition,
                item[0].genotype_match,
            ),
        )
        clinvar_high.append(best)
    clinvar_high.sort(
        key=lambda item: (
            -item[0].magnitude,
            item[0].locus[0] if item[0].locus else "",
            item[0].locus[1] if item[0].locus else 0,
            item[0].locus_ref or "",
            item[0].alt,
            item[0].rsid,
            _clinvar_variation_id(item[0].references) or "",
            item[0].condition,
            item[0].genotype_match,
        )
    )

    # 2. ClinPGx Level 1A / 1B entries
    clinpgx_high: list[Annotation] = [
        a
        for a in filtered
        if a.source == "pharmgkb"
        and a.significance.lower() in ("pharmgkb_loe_1a", "pharmgkb_loe_1b")
    ]

    sample_id = result.sample_id.strip() if result.sample_id else ""
    source_label = (
        f"Sample: {_escape(sample_id)}"
        if sample_id
        else f"File: {_escape(display_filename(result.file_path))}"
    )
    meta_parts = [
        source_label,
        f"Format: {_escape(result.parser_display_name)}",
        f"Build: {_escape(result.build)}",
        f"Allelix v{_escape(__version__)}",
    ]
    if panel_info:
        meta_parts.append(f"Filter: {_escape(str(panel_info.get('title') or panel_info['name']))}")
    elif custom_filter_scope:
        meta_parts.append(_escape(custom_filter_scope))
    meta_html = f'<p class="print-summary-meta">{" · ".join(meta_parts)}</p>'

    sections: list[str] = []
    if clinvar_high:
        rows: list[str] = []
        for a, _stars in clinvar_high:
            coords = (
                f"{result.build} chr{a.locus[0]}:{a.locus[1]:,}"
                if a.locus is not None and a.locus[1] > 0
                else result.build
            )
            var_id = _clinvar_variation_id(a.references)
            if var_id:
                vcv_acc = f"VCV{int(var_id):09d}"
                cv_link = (
                    f'<a href="https://www.ncbi.nlm.nih.gov/clinvar/variation/{var_id}/" '
                    f'target="_blank" rel="noopener noreferrer">{vcv_acc}</a>'
                )
            else:
                cv_link = "—"
            stars_str = _review_stars(a.aggregate_review_status)
            rows.append(
                "<tr>"
                f'<td data-label="Gene">{_escape(a.gene) or "—"}</td>'
                f'<td data-label="Condition">{_escape(a.condition) or "—"}</td>'
                f'<td data-label="MANE Transcript &amp; HGVS">'
                f"{_escape(_mane_hgvs_cell(a.consequence))}</td>"
                f'<td data-label="Build &amp; Coordinates">{_escape(coords)}</td>'
                f'<td data-label="rsID"><code>{_escape(a.rsid or "—")}</code></td>'
                f'<td data-label="Genotype">{_escape(a.genotype_match)}</td>'
                f'<td data-label="ClinVar ID (VariationID) &amp; Stars">'
                f"{cv_link} {_escape(stars_str)}</td>"
                f'<td data-label="gnomAD AF / FAF95">{_escape(_gnomad_freq_cell(a))}</td>'
                "</tr>"
            )
        sections.append(
            '<h3 class="print-summary-subhead">'
            "ClinVar Pathogenic / Likely Pathogenic (&ge; 2 Review Stars)</h3>"
            '<table class="print-summary-table">'
            "<thead><tr>"
            "<th>Gene</th><th>Condition</th><th>MANE Transcript &amp; HGVS</th>"
            "<th>Build &amp; Coordinates</th><th>rsID</th><th>Genotype</th>"
            "<th>ClinVar ID (VariationID) &amp; Stars</th><th>gnomAD AF / FAF95</th>"
            "</tr></thead>"
            f"<tbody>{''.join(rows)}</tbody></table>"
        )

    if same_gene_hets:
        phase_labels = {
            "in_trans": "In trans",
            "in_cis": "In cis",
            "unknown": "Phase unknown",
        }
        het_items_list: list[str] = []
        for g in same_gene_hets:
            phase_label = phase_labels.get(g.phase_status, g.phase_status)
            rsid_counts = Counter(v.rsid for v in g.variants if v.rsid)
            members = "".join(
                "<li>"
                f"<code>{_escape(_variant_display_label(v, rsid_counts))}</code> "
                f"({_escape(v.genotype)}) — {_escape(v.condition or v.significance)}"
                "</li>"
                for v in g.variants
            )
            het_items_list.append(
                "<li>"
                f"<strong>{_escape(g.gene)}</strong> ({len(g.variants)} het variants; "
                f"{_escape(phase_label)}): {_escape(g.message)}"
                f"<ul>{members}</ul>"
                "</li>"
            )
        sections.append(
            '<h3 class="print-summary-subhead">'
            "Multiple Heterozygous Findings in the Same Gene</h3>"
            f"<ul>{''.join(het_items_list)}</ul>"
        )

    if clinpgx_high:
        pgx_rows = "".join(
            "<tr>"
            f'<td data-label="Gene">{_escape(a.gene) or "—"}</td>'
            f'<td data-label="rsID"><code>{_escape(a.rsid or "—")}</code></td>'
            f'<td data-label="Genotype">{_escape(a.genotype_match)}</td>'
            f'<td data-label="Evidence">'
            f"{_escape(a.significance.replace('pharmgkb_loe_', 'Level ').upper())}</td>"
            f'<td data-label="Summary">{_escape(_truncate_words(a.description, 140))}</td>'
            "</tr>"
            for a in clinpgx_high
        )
        sections.append(
            '<h3 class="print-summary-subhead">ClinPGx Level 1A / 1B Reference Entries</h3>'
            '<table class="print-summary-table">'
            "<thead><tr>"
            "<th>Gene</th><th>rsID</th><th>Genotype</th><th>Evidence</th><th>Summary</th>"
            "</tr></thead>"
            f"<tbody>{pgx_rows}</tbody></table>"
        )

    if not sections:
        sections.append(
            '<p class="print-summary-meta">'
            "No ClinVar &ge; 2-star Pathogenic/Likely pathogenic entries, same-gene multiple "
            "heterozygous groups, or ClinPGx Level 1A/1B entries matched the current filters."
            "</p>"
        )

    # 3. Coverage qualifications: every structured unchecked site (including
    # non-curated ClinVar P/LP rsIDs such as D/I calls) appears in print even on
    # zero-finding or panel-filtered reports so print never hides an unchecked
    # site behind the hidden coverage drawer.
    named_unchecked: list[str] = []
    if high_value_unchecked_sites:
        seen_keys: set[tuple[tuple[str, str, int], str, str]] = set()
        for site in high_value_unchecked_sites:
            skey = (_unchecked_site_key(site), site.reason, site.text)
            if skey not in seen_keys:
                seen_keys.add(skey)
                named_unchecked.append(site.text)
    elif high_value_unchecked:
        named_unchecked = list(dict.fromkeys(high_value_unchecked))
    elif high_value_unchecked_named:
        named_unchecked = list(dict.fromkeys(high_value_unchecked_named))
    has_expanded_non_inline = bool(
        high_value_unchecked_sites and any(not s.named_inline for s in high_value_unchecked_sites)
    )
    unchecked_counts = [] if has_expanded_non_inline else list(high_value_unchecked_counts or ())
    if named_unchecked or unchecked_counts:
        qual_items = "".join(f"<li>{_escape(text)}</li>" for text in named_unchecked)
        count_items = "".join(f"<li>{_escape(line)}</li>" for line in unchecked_counts)
        sections.append(
            '<h3 class="print-summary-subhead">'
            "Coverage Qualifications (Sites Not Checked)</h3>"
            f'<ul class="print-unchecked-list">{qual_items}{count_items}</ul>'
        )

    disclaimer = "Research &amp; educational reference summary — not a medical test or diagnosis."
    return (
        '<details class="print-summary-details" id="print-summary-details">'
        "<summary>Printable Summary "
        "(auto-expanded when printing or saving to PDF)</summary>"
        '<section class="print-summary-body" id="print-summary">'
        f'<p class="print-summary-screen-note"><strong>Informational only:</strong> '
        f"{disclaimer}</p>"
        f"{meta_html}" + "".join(sections) + "</section></details>"
    )


def _panel_info_banner(
    panel_info: dict[str, object] | None,
    *,
    custom_filter_scope: str | None = None,
) -> str:
    """Render an informational banner for a built-in gene list or custom filter scope."""
    if not panel_info:
        if not custom_filter_scope:
            return ""
        return (
            '<div class="notice panel-info">'
            f"<strong>{_escape(custom_filter_scope)}</strong>. "
            "Informational reference lookup only — not a medical test or diagnosis. "
            "Absence of findings does not indicate a normal result or full variant coverage."
            "</div>"
        )
    title = _escape(
        str(panel_info.get("title") or panel_info.get("name") or "Reference Gene List")
    )
    gene_count = panel_info.get("gene_count")
    count_str = f" ({_escape(str(gene_count))} genes)" if gene_count else ""
    source_url = str(panel_info.get("source_url") or "")
    link_html = ""
    if source_url.startswith("https://"):
        safe_url = _escape(source_url)
        link_html = (
            f' (<a href="{safe_url}" target="_blank" rel="noopener noreferrer">source list</a>)'
        )
    return (
        '<div class="notice panel-info">'
        f"<strong>Reference gene-list filter: {title}{count_str}</strong>{link_html}. "
        "Informational reference lookup only — not a medical test or diagnosis. "
        "Absence of findings does not indicate a normal result or full gene coverage."
        "</div>"
    )


def _same_gene_hets_section(groups: Sequence[SameGeneHetGroup]) -> str:
    """Render the Same-Gene Multiple Heterozygous Findings informational block."""
    if not groups:
        return ""
    from allelix.reports.same_gene_hets import _variant_display_label

    phase_labels = {
        "in_trans": "In trans",
        "in_cis": "In cis",
        "unknown": "Phase unknown",
    }
    blocks: list[str] = []
    for g in groups:
        badge_label = phase_labels.get(g.phase_status, "Phase unknown")
        rsid_counts = Counter(v.rsid for v in g.variants if v.rsid)
        items = "".join(
            "<li>"
            f"<code>{_escape(_variant_display_label(v, rsid_counts))}</code> "
            f"({_escape(v.genotype)}) — {_escape(v.condition or v.significance)}"
            "</li>"
            for v in g.variants
        )
        blocks.append(
            '<div class="same-gene-het-group">'
            f"<strong>{_escape(g.gene)}</strong> "
            f"({len(g.variants)} heterozygous ClinVar P/LP variants)"
            f'<span class="phase-badge phase-{_escape(g.phase_status)}">{badge_label}</span>'
            f'<p class="same-gene-het-msg">{_escape(g.message)}</p>'
            f'<ul class="same-gene-het-list">{items}</ul>'
            "</div>"
        )
    return (
        '<section class="same-gene-hets" id="same-gene-hets">'
        "<h2>Multiple Heterozygous Findings in the Same Gene "
        "(Informational Reference Summary)</h2>" + "".join(blocks) + "</section>"
    )


def render_html(
    result: AnalysisResult,
    *,
    output_path: Path,
    min_magnitude: float = 0.0,
    category: str | None = None,
    genes: Iterable[str] | None = None,
    rsids: Iterable[str] | None = None,
    source_min_magnitudes: dict[str, float] | None = None,
    title: str = "Allelix Genotype Report",
    diff: DiffResult | None = None,
    high_value_no_calls: list[str] | None = None,
    high_value_unchecked: list[str] | None = None,
    high_value_unchecked_named: list[str] | None = None,
    high_value_unchecked_counts: list[str] | None = None,
    high_value_unchecked_sites: list[UncheckedSite] | None = None,
    panel_info: dict[str, object] | None = None,
    filter_path: Path | None = None,
) -> int:
    """Write a self-contained HTML report. Returns the number of annotations rendered.

    Routine chip/data-quality notices (unchecked clinically important sites,
    placement/rsID notes, and ClinVar rows scored down) are consolidated into
    one calm collapsible coverage drawer below the summary cards. Top-of-page
    warning banners are reserved for genuine run/file hazards.
    """
    gene_filter = tuple(genes) if genes is not None else None
    rsid_filter = tuple(rsids) if rsids is not None else None
    filtered = result.filter(
        min_magnitude=min_magnitude,
        category=category,
        genes=gene_filter,
        rsids=rsid_filter,
        source_min_magnitudes=source_min_magnitudes,
    )
    filtered = rollup_gwas_duplicates(filtered)
    # Use display_name (e.g. "ClinPGx") in the subtitle, not the lowercase
    # internal identifier (e.g. "pharmgkb"). The terminal renderer already
    # does this via `a.display_name` — keep HTML consistent.
    from allelix.annotators import get_annotator_class

    def _display(name: str) -> str:
        cls = get_annotator_class(name)
        return cls.display_name if cls is not None else name

    annotators_str = ", ".join(
        f"{_display(name)} ({version or 'unknown'})" for name, version in result.annotators_used
    )

    coverage_drawer = _coverage_drawer(
        warnings=result.report_warnings,
        unchecked_sites_text=high_value_unchecked,
        unchecked_named=high_value_unchecked_named,
        unchecked_counts=high_value_unchecked_counts,
        unchecked_structured=high_value_unchecked_sites,
        clinvar_scored_down=result.clinvar_scored_down,
        clinvar_unrecognised=result.clinvar_unrecognised,
        clinvar_common_allele=result.clinvar_common_allele,
        clinvar_scored_down_variants=result.clinvar_scored_down_variants,
    )
    build_warn = ""
    diag = result.build_diagnostics
    if diag is not None:
        # The same wording as the CLI (ADR-0044); the report shows the label
        # mismatch and the tie, the notices that change how to read it.
        for notice in build_notices(diag):
            if notice.kind in (MISMATCH, INCONCLUSIVE):
                lead, _, rest = notice.text.partition(": ")
                build_warn += (
                    f'<div class="notice-warn"><strong>{_escape(lead)}.</strong> '
                    f"{_escape(rest)}</div>"
                )
    build_card = _escape(result.build)
    if diag is not None:
        build_card += f'<div class="build-source">{_escape(short_source(diag))}</div>'

    diff_banner = ""
    if diff is not None:
        from allelix.models import annotation_to_public_dict
        from allelix.reports.diff import diff_site_label, diff_sites, summarize_diff

        # A changed finding names its site when its rsID appears at two or more
        # sites across the compared reports (unchanged sites included).
        sites = diff_sites(diff)

        def at_site(c: ChangedAnnotation) -> str:
            site = diff_site_label(annotation_to_public_dict(c.current), sites)
            return "" if site is None else f" at {_escape(site)}"

        changed_items = "".join(
            "<li>"
            f"{_escape(annotation_label(c.current))}{at_site(c)} "
            f"({_escape(c.current.attribution)}): "
            f"{_escape(c.previous_significance)} "
            + ("" if c.previous_magnitude is None else f"(magnitude {c.previous_magnitude:.1f}) ")
            + f"&rarr; {_escape(c.current.significance)} (magnitude {c.current.magnitude:.1f})"
            + (
                "; below the display floor, so it is not in the table below"
                if c.below_display_floor
                else ""
            )
            + "</li>"
            for c in diff.changed
        )
        from allelix.reports import sanitize_display_text

        diff_banner = (
            f'<div class="notice"><strong>Diff: </strong>{_escape(summarize_diff(diff))}'
            + "".join(f"<p>{_escape(sanitize_display_text(note))}</p>" for note in diff.notes)
            + (f'<ul class="diff-changed">{changed_items}</ul>' if changed_items else "")
            + "</div>"
        )

    floor_note = ""
    if source_min_magnitudes and min_magnitude > 0:
        ran = {name for name, _version in result.annotators_used}
        lower_floors = {
            src: floor
            for src, floor in source_min_magnitudes.items()
            # A GWAS floor never lowers the global one (ADR-0024).
            if floor < min_magnitude and src in ran and src != "gwas"
        }
        if lower_floors:
            parts = ", ".join(
                f"{src.upper()} (mag &ge; {floor:.1f})"
                for src, floor in sorted(lower_floors.items())
            )
            floor_note = (
                '<div class="notice">'
                f"<strong>Source-specific thresholds.</strong> "
                f"The global minimum magnitude is {min_magnitude:.1f}, "
                f"but lower thresholds apply to: {parts}. "
                "Some rows below the global threshold may appear from these sources."
                "</div>"
            )

    # Group annotations by variant
    from allelix.reports.panels import load_acmg_sf_genes
    from allelix.reports.same_gene_hets import compute_same_gene_het_groups

    acmg_genes = load_acmg_sf_genes()
    same_gene_hets = compute_same_gene_het_groups(
        filtered,
        allowed_genes=gene_filter,
        allowed_rsids=rsid_filter,
        hom_ref_alleles=result.hom_ref_alleles,
    )
    sorted_groups = _group_annotations(filtered)

    # Count reputes for summary cards
    def _display_repute(g: list[Annotation]) -> str:
        return _get_repute(max(g, key=lambda a: a.magnitude))

    bad_count = sum(1 for g in sorted_groups if _display_repute(g) == "bad")
    good_count = sum(1 for g in sorted_groups if _display_repute(g) == "good")

    if sorted_groups:
        rows_html = "\n".join(_row_html(g, i, acmg_genes) for i, g in enumerate(sorted_groups))
        has_acmg_rows = 'data-acmg="1"' in rows_html
        variant_json = _build_variant_data(sorted_groups)

        body = (
            '<table id="variant-table">'
            "<thead><tr>"
            '<th data-sort="magnitude" class="sortable sort-active sort-desc">'
            'Mag<span class="sort-arrow">&#x25BC;</span></th>'
            '<th data-sort="gene" class="sortable">'
            'Gene<span class="sort-arrow"></span></th>'
            '<th data-sort="genotype" class="sortable">'
            'GT<span class="sort-arrow"></span></th>'
            '<th data-sort="repute" class="sortable">'
            'Repute<span class="sort-arrow"></span></th>'
            "<th>Summary</th>"
            "</tr></thead>"
            f"<tbody>{rows_html}</tbody></table>"
            f'<script id="variant-data" type="application/json">{variant_json}</script>'
        )

        sidebar = (
            '<div class="sidebar-backdrop" id="backdrop"></div>'
            '<div class="detail-panel" id="detail-panel">'
            '<div class="panel-header">'
            '<button class="panel-close" id="panel-close" aria-label="Close">&times;</button>'
            '<div class="panel-nav">'
            '<button id="panel-prev" aria-label="Previous">&lsaquo; Prev</button>'
            '<span id="panel-position"></span>'
            '<button id="panel-next" aria-label="Next">Next &rsaquo;</button>'
            "</div></div>"
            '<div class="panel-body" id="panel-body"></div>'
            "</div>"
        )
    else:
        body = '<div class="empty">No annotations matched the current filters.</div>'
        sidebar = ""
        variant_json = ""
        has_acmg_rows = False

    # Search and filters act on the findings table; a page without one shows
    # only the theme button, which works on every page (2.7.1).
    acmg_toggle = (
        '<button class="filter-toggle" id="acmg-filter" type="button" '
        'aria-pressed="false" '
        'title="Filter to ACMG SF v3.3 informational reference gene list">'
        'ACMG SF gene list <span id="count-acmg"></span></button>'
        if has_acmg_rows
        else ""
    )
    table_controls = (
        (
            '<input type="text" id="search" placeholder="Search variants..." '
            'aria-label="Search variants">'
            '<div class="filters">'
            '<button class="filter-btn active" data-filter="all">'
            'All <span id="count-all"></span></button>'
            '<button class="filter-btn" data-filter="bad">'
            'Bad <span id="count-bad"></span></button>'
            '<button class="filter-btn" data-filter="good">'
            'Good <span id="count-good"></span></button>'
            '<button class="filter-btn" data-filter="neutral">'
            'Neutral <span id="count-neutral"></span></button>'
            f"{acmg_toggle}"
            "</div>"
        )
        if variant_json
        else ""
    )
    controls = (
        '<div class="controls">'
        f"{table_controls}"
        '<button class="filter-toggle" id="print-summary-btn" type="button" '
        'title="Print or save reference summary">Print Summary</button>'
        '<button class="theme-toggle" id="theme-toggle" '
        'aria-label="Toggle dark mode" title="Toggle dark/light mode">'
        "&#x263E;</button>"
        "</div>"
    )

    unplaced_line = unplaced_contig_line(result.unplaced_contig_calls)
    input_quality = (
        vcf_quality_lines(
            result.vcf_quality,
            sources_ran={name for name, _ver in result.annotators_used},
        )
        + array_quality_lines(result.array_quality, result.probe_classes)
        + placement_lines(result.placement)
        + ([unplaced_line] if unplaced_line else [])
    )
    # An imputed input's caution (confirm by direct genotyping) stays in view.
    imputed = is_imputed(result.input_method)
    counts = [
        _vcf_quality_banner(input_quality),
        _strand_banner(result.strand_abstentions),
        _gwas_banner(result.strand_abstentions),
    ]
    summary_line = _details_summary(
        unchecked=input_left_unchecked(
            result.vcf_quality, result.array_quality, result.probe_classes
        )
        or bool(strand_abstention_lines(result.strand_abstentions)),
        scored_down=0,
        not_shown=0,
    )
    details = _technical_details(
        [
            '<div class="notice"><strong>Informational only.</strong> '
            f"{_escape(REGULATORY_NOTICE)}</div>",
            _sources_off_line(result.sources),
            "" if imputed else _input_method_banner(result.input_method),
            *counts,
        ],
        summary=summary_line,
    )
    summary_cards = "\n".join(
        f'<div class="card{css}"><div class="label">{label}</div>'
        f'<div class="value">{value}</div></div>'
        for label, value, css in [
            ("Sample", _escape(result.sample_id) or "(unknown)", ""),
            ("Format", _escape(result.parser_display_name), ""),
            ("Build", build_card, ""),
            ("Variants", f"{len(sorted_groups):,}", ""),
            ("Bad", str(bad_count), " card-bad"),
            ("Good", str(good_count), " card-good"),
            ("Total Annotations", f"{len(filtered):,}", ""),
        ]
    )

    custom_filter_scope = (
        None
        if panel_info
        else _custom_filter_scope_text(gene_filter, rsid_filter, filter_path=filter_path)
    )
    pgx_scope_banner = (
        f'<div class="notice pgx-notice"><strong>Pharmacogenomic scope:</strong> '
        f"{_pgx_notice_lines_html()}</div>"
        if any(a.source == "pharmgkb" for a in filtered)
        else ""
    )
    printable_summary = _printable_summary_section(
        result,
        filtered,
        same_gene_hets,
        panel_info,
        custom_filter_scope=custom_filter_scope,
        high_value_unchecked=high_value_unchecked,
        high_value_unchecked_named=high_value_unchecked_named,
        high_value_unchecked_counts=high_value_unchecked_counts,
        high_value_unchecked_sites=high_value_unchecked_sites,
    )
    print_disclaimer = (
        "Research &amp; educational reference summary — not a medical test or diagnosis."
    )
    version_escaped = _escape(__version__)
    print_brand_bar = (
        '<div class="print-brand-bar">'
        f"{_PRINT_BRAND_SVG}"
        '<span class="print-brand-wordmark">Allelix</span>'
        '<span class="print-brand-subtitle">Informational Genotype Reference Summary</span>'
        f'<span class="print-brand-version">v{version_escaped}</span>'
        "</div>"
    )
    document = (
        "<!DOCTYPE html>"
        "<html lang='en'><head><meta charset='utf-8'>"
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        '<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,'
        "%3Csvg viewBox='0 0 32 32' fill='none'"
        " xmlns='http://www.w3.org/2000/svg'%3E"
        "%3Ccircle cx='16' cy='16' r='14' stroke='%236366f1'"
        " stroke-width='1.5' opacity='0.3'/%3E"
        "%3Cpath d='M10 6C10 6 22 12 22 16C22 20 10 26 10 26'"
        " stroke='%236366f1' stroke-width='2'"
        " stroke-linecap='round' fill='none'/%3E"
        "%3Cpath d='M22 6C22 6 10 12 10 16C10 20 22 26 22 26'"
        " stroke='%236366f1' stroke-width='2'"
        " stroke-linecap='round' fill='none' opacity='0.4'/%3E"
        "%3Ccircle cx='10' cy='10' r='2' fill='%236366f1'/%3E"
        "%3Ccircle cx='22' cy='10' r='2' fill='%236366f1'"
        " opacity='0.4'/%3E"
        "%3Ccircle cx='16' cy='16' r='2' fill='%236366f1'"
        " opacity='0.7'/%3E"
        "%3Ccircle cx='22' cy='22' r='2' fill='%236366f1'/%3E"
        "%3Ccircle cx='10' cy='22' r='2' fill='%236366f1'"
        " opacity='0.4'/%3E"
        '%3C/svg%3E">'
        f"<title>{_escape(title)}</title>"
        f"<style>{_CSS}</style>"
        "</head><body>"
        '<table class="print-page-frame">'
        '<thead class="print-page-frame-head"><tr><td>'
        f"{print_brand_bar}"
        f'<p class="print-summary-header"><strong>Informational only:</strong> '
        f"{print_disclaimer}</p>"
        "</td></tr></thead>"
        '<tbody class="print-page-frame-body"><tr><td>'
        f'<h1 class="report-title">{_escape(title)}</h1>'
        '<p class="subtitle">Source: '
        f"<code>{_escape(display_filename(result.file_path))}</code> · "
        f"Annotators: {_escape(annotators_str)} · "
        f"Generated {datetime.now(UTC).strftime('%Y-%m-%d %H:%M UTC')}</p>"
        f'<div class="notice disclaimer">{_SHORT_DISCLAIMER}</div>'
        f"{build_warn}"
        f"{_report_warnings_banner(result.report_warnings)}"
        f"{_sources_failed_banner(result.sources, result.report_warnings)}"
        f"{_hv_nocall_banner(high_value_no_calls)}"
        f"{_input_method_banner(result.input_method) if imputed else ''}"
        f"{details}"
        f"{_panel_coverage_section(result.panel_coverage(filtered), result.parser_name)}"
        f"{_education_section(result.input_method)}"
        f"{_MAGNITUDE_LEGEND}"
        f"{diff_banner}"
        f'<div class="summary">{summary_cards}</div>'
        f"{coverage_drawer}"
        f"{_panel_info_banner(panel_info, custom_filter_scope=custom_filter_scope)}"
        f"{pgx_scope_banner}"
        f"{_same_gene_hets_section(same_gene_hets)}"
        f"{printable_summary}"
        f"{floor_note}"
        f"{controls}"
        f"{body}"
        "</td></tr></tbody>"
        '<tfoot class="print-page-frame-foot"><tr><td>'
        f'<p class="print-summary-footer">{print_disclaimer} &middot; '
        f"Allelix v{version_escaped}</p>"
        "</td></tr></tfoot>"
        "</table>"
        f"{sidebar}"
        f"{_SCRIPT}"
        f"<footer>Generated by Allelix v{version_escaped} — "
        "<a href='https://github.com/allelix/allelix' target='_blank' "
        "rel='noopener noreferrer'>github.com/allelix/allelix</a>. "
        "All variant classifications attributed to their source databases."
        f"{_license_attributions(result.annotators_used)}</footer>"
        "</body></html>"
    )
    atomic_write_text(output_path, document, input_path=result.file_path)
    return len(filtered)
