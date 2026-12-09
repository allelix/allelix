# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Terminal report rendering for `allelix analyze`.

the terminal output is a quick-eyeball view (custom panels,
sanity checks, extracts). Deep-dive enrichment data (allele frequency,
AlphaMissense, CADD, ClinVar review status, derived zygosity) belongs
in the HTML/JSON report — not in a 12-column-wide terminal table that
Rich squeezes to hairline-zero-width on typical 100-120 col terminals.

The bare-minimum column set kept here is:

    rsID | Gene? | Source | Significance | Mag | GT | Condition?

Gene and Condition are conditional on at least one filtered row having
a value. Source uses a short attribution (``GWAS Catalog`` → ``GWAS``)
and Significance drops the redundant ``source_`` prefix that the
Source column already conveys.
"""

from __future__ import annotations

import textwrap
from collections import Counter
from typing import TYPE_CHECKING

from rich.table import Table

from allelix.models import annotation_label, annotation_site, public_dict_label
from allelix.reports._pipeline import (
    PANEL_NO_CALL,
    PANEL_NOT_ON_CHIP,
    PANEL_STATES,
    is_vcf_parser,
    panel_reason_label,
    panel_state_label,
    rollup_gwas_duplicates,
)
from allelix.reports.association_text import effect_note
from allelix.reports.clinvar_text import terminal_note
from allelix.utils.markup import literal, warning_mark
from allelix.utils.plausibility import IMPLAUSIBLE, SUSPICIOUS

if TYPE_CHECKING:
    from collections.abc import Iterable

    from rich.console import Console

    from allelix.models import Annotation
    from allelix.reports._pipeline import AnalysisResult
    from allelix.reports.diff import DiffResult


def render_terminal(
    result: AnalysisResult,
    console: Console,
    *,
    min_magnitude: float = 0.0,
    category: str | None = None,
    genes: Iterable[str] | None = None,
    rsids: Iterable[str] | None = None,
    source_min_magnitudes: dict[str, float] | None = None,
    panel_info: dict[str, object] | None = None,
) -> int:
    """Render an AnalysisResult as a Rich table. Returns annotation count.

    Per ADR-0003 (regulatory posture), every row shows the source attribution
    in its own column — no rendered claim is unattributed.
    """
    from allelix.reports.same_gene_hets import compute_same_gene_het_groups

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
    if panel_info is not None:
        title = str(panel_info.get("title") or panel_info.get("name") or "Reference gene list")
        gene_count = panel_info.get("gene_count")
        count_part = f" ({gene_count} genes)" if gene_count else ""
        console.print(
            f"[dim]Reference gene-list filter: {literal(title)}{count_part} — "
            "informational lookup only; absence of findings does not indicate a "
            "normal result or full gene coverage.[/dim]"
        )
    _print_table(filtered, console)
    same_gene_hets = compute_same_gene_het_groups(
        filtered,
        allowed_genes=gene_filter,
        allowed_rsids=rsid_filter,
        hom_ref_alleles=result.hom_ref_alleles,
    )
    if same_gene_hets:
        console.print()
        console.print(
            "[bold yellow]Multiple Heterozygous Findings in the Same Gene "
            "(Informational Reference Summary):[/bold yellow]"
        )
        from allelix.reports.same_gene_hets import _variant_display_label

        for group in same_gene_hets:
            rsid_counts = Counter(v.rsid for v in group.variants if v.rsid)
            labels = ", ".join(
                f"{_variant_display_label(v, rsid_counts)} ({v.genotype})" for v in group.variants
            )
            console.print(
                f"  [bold]{literal(group.gene)}[/bold] ({len(group.variants)} heterozygous "
                f"ClinVar P/LP variants; {literal(group.phase_status)}): {literal(labels)}"
            )
            console.print(f"    [dim]{literal(group.message)}[/dim]")
    _print_panel_coverage_warning(result, console, filtered)
    if any(a.source == "pharmgkb" for a in filtered):
        from allelix.reports import SINGLE_SNP_PGX_NOTICE

        for line in SINGLE_SNP_PGX_NOTICE.splitlines():
            console.print(f"[dim]{literal(line)}[/dim]")
    _print_regulatory_notice(console)
    return len(filtered)


def _print_regulatory_notice(console: Console) -> None:
    """Emit the ADR-0003 regulatory notice in terminal output.

    HTML and JSON already carry the same notice.
    The terminal is the default analyze output; without this line the
    disclaimer that lives in the other surfaces is missing from the
    most common one.
    """
    from allelix.reports import REGULATORY_NOTICE

    console.print(f"\n[dim italic]{REGULATORY_NOTICE}[/dim italic]")


def _print_panel_coverage_warning(
    result: AnalysisResult,
    console: Console,
    filtered_annotations: list[Annotation],
) -> None:
    """The four panel coverage counts, then the no-call and not-on-chip rsIDs (ADR-0051).

    "Not on your chip" is critically different from "homozygous
    reference", so the gap is never silent. Quiet when no panel was
    supplied. The post-filter list decides "annotated", as in the other
    reports.
    """
    coverage = result.panel_coverage(filtered_annotations)
    if coverage is None:
        return
    vcf = is_vcf_parser(result.parser_name)
    console.print(
        "Panel coverage: "
        + " / ".join(
            f"{coverage['counts'][state]} {panel_state_label(state, vcf=vcf)}"
            for state in PANEL_STATES
        )
    )
    mark = warning_mark(console)
    for state in (PANEL_NO_CALL, PANEL_NOT_ON_CHIP):
        rsids = [v["rsid"] for v in coverage["variants"] if v["state"] == state]
        if rsids:
            sample = ", ".join(rsids[:3]) + (", …" if len(rsids) > 3 else "")
            console.print(
                f"[yellow]{mark}[/yellow] {len(rsids)} {panel_state_label(state, vcf=vcf)}: "
                + literal(sample)
            )
    if vcf:
        for variant in coverage["variants"]:
            if variant["genotype"] or variant["reason"]:
                console.print(
                    literal(
                        f"{variant['rsid']}: {variant['genotype'] or '—'}"
                        + (
                            f" ({panel_reason_label(variant['reason'])})"
                            if variant["reason"]
                            else ""
                        )
                    )
                )


def render_terminal_diff(
    diff: DiffResult,
    console: Console,
) -> int:
    """Render a diff summary and tables for new/changed/removed annotations.

    Uses the same bare-min column set as the main annotation table.
    """
    from allelix.models import annotation_to_public_dict
    from allelix.reports.diff import diff_site_label, diff_sites, summarize_diff

    summary = summarize_diff(diff)
    # An rsID at two or more sites across the compared reports (unchanged sites
    # included) shows each row's site under it, as the main table does.
    sites = diff_sites(diff)

    def label(d: dict, fallback: str) -> str:
        site = diff_site_label(d, sites)
        if site is None:
            return _label_cell(fallback)
        width = max(_LABEL_LINE, len(d["rsid"]))
        lines = textwrap.wrap(site, width, break_long_words=True, break_on_hyphens=False)
        return literal("\n".join([d["rsid"], *lines]))

    for note in diff.notes:
        if note.startswith("Warning:"):
            console.print(f"[bold yellow]{literal(note)}[/bold yellow]")
        else:
            console.print(f"[dim]{literal(note)}[/dim]")
    if not diff.has_changes:
        console.print(f"[green]{literal(summary)}[/green]")
        return 0

    console.print(f"[bold]{literal(summary)}[/bold]")
    total = 0

    if diff.new:
        has_gene = any(a.gene for a in diff.new)
        has_condition = any(a.condition for a in diff.new)
        table = Table(title=f"New Annotations ({len(diff.new)})")
        table.add_column("rsID", style="cyan", no_wrap=True, min_width=_LABEL_LINE)
        if has_gene:
            table.add_column("Gene", style="magenta", no_wrap=True)
        table.add_column("Source", style="blue", no_wrap=True)
        table.add_column("Significance", style="yellow", overflow="fold")
        table.add_column("Mag", justify="right", min_width=4)
        table.add_column("GT", overflow="fold")
        if has_condition:
            table.add_column("Condition", overflow="fold")
        for a in diff.new:
            row = [label(annotation_to_public_dict(a), annotation_label(a))]
            if has_gene:
                row.append(literal(a.gene or "—"))
            row.extend(
                [
                    _compact_source(a.attribution),
                    _compact_significance(a.significance, a.source)
                    + literal(terminal_note(a) + effect_note(a)),
                    f"{a.magnitude:.1f}",
                    literal(a.genotype_match)
                    + (" [yellow](imputed rare)[/yellow]" if a.imputed_rare_call else ""),
                ]
            )
            if has_condition:
                row.append(literal(a.condition or "—"))
            table.add_row(*row)
        console.print(table)
        total += len(diff.new)

    if diff.changed:
        has_gene = any(c.current.gene for c in diff.changed)
        has_condition = any(c.current.condition for c in diff.changed)
        # Below 80 columns nine columns cannot all fit: old and new values
        # share one column each, as "old -> new", like the genotype.
        narrow = console.width < _NARROW_WIDTH
        table = Table(title=f"Changed Annotations ({len(diff.changed)})")
        table.add_column("rsID", style="cyan", no_wrap=True, min_width=_LABEL_LINE)
        if has_gene:
            table.add_column("Gene", style="magenta", no_wrap=not narrow, overflow="fold")
        table.add_column("Source", style="blue", no_wrap=not narrow, overflow="fold")
        if narrow:
            table.add_column("Significance", style="yellow", overflow="fold")
            table.add_column("Mag", justify="right", overflow="fold", min_width=4)
        else:
            table.add_column("Old Sig", style="dim", overflow="fold")
            table.add_column("New Sig", style="yellow", overflow="fold")
            table.add_column("Old Mag", justify="right", style="dim", overflow="fold", min_width=4)
            table.add_column("New Mag", justify="right", overflow="fold", min_width=4)
        table.add_column("GT", overflow="fold")
        if has_condition:
            table.add_column("Condition", overflow="fold")
        for c in diff.changed:
            prev_mag_str = "—" if c.previous_magnitude is None else f"{c.previous_magnitude:.1f}"
            genotype = c.current.genotype_match
            if c.previous_genotype_match and c.previous_genotype_match != genotype:
                genotype = f"{c.previous_genotype_match} -> {genotype}"
            row = [label(annotation_to_public_dict(c.current), annotation_label(c.current))]
            if has_gene:
                row.append(literal(c.current.gene or "—"))
            old_sig = _compact_significance(c.previous_significance, c.current.source)
            new_sig = _compact_significance(c.current.significance, c.current.source)
            new_mag = f"{c.current.magnitude:.1f}" + (
                " (below display floor)" if c.below_display_floor else ""
            )
            row.append(_compact_source(c.current.attribution))
            if narrow:
                row.extend([f"{old_sig} -> {new_sig}", f"{prev_mag_str} -> {new_mag}"])
            else:
                row.extend([old_sig, new_sig, prev_mag_str, new_mag])
            row.append(literal(genotype))
            if has_condition:
                row.append(literal(c.current.condition or "—"))
            table.add_row(*row)
        console.print(table)
        total += len(diff.changed)

    if diff.removed:
        has_gene = any(d.get("gene") for d in diff.removed)
        has_condition = any(d.get("condition") for d in diff.removed)
        table = Table(title=f"Removed Annotations ({len(diff.removed)})")
        table.add_column("rsID", style="dim cyan", no_wrap=True, min_width=_LABEL_LINE)
        if has_gene:
            table.add_column("Gene", style="dim magenta", no_wrap=True)
        table.add_column("Source", style="dim blue", no_wrap=True)
        table.add_column("Significance", style="dim", overflow="fold")
        table.add_column("Mag", justify="right", style="dim", min_width=4)
        table.add_column("GT", overflow="fold", style="dim")
        if has_condition:
            table.add_column("Condition", overflow="fold", style="dim")
        for d in diff.removed:
            source = d.get("source", "")
            row = [label(d, public_dict_label(d))]
            if has_gene:
                row.append(literal(d.get("gene", "") or "—"))
            row.extend(
                [
                    _compact_source(d.get("attribution", "")),
                    _compact_significance(d.get("significance", ""), source),
                    f"{d.get('magnitude', 0.0):.1f}",
                    literal(d.get("genotype_match", "")),
                ]
            )
            if has_condition:
                row.append(literal(d.get("condition", "") or "—"))
            table.add_row(*row)
        console.print(table)
        total += len(diff.removed)

    return total


# A positional label (``chrom:pos REF>ALT``, which spells its alleles) is shown
# in lines of the rsID column's minimum width, so the column keeps its usual
# width and cannot push the other columns out of the table. An rsID is whole.
_LABEL_LINE = 11
# The changed table puts old and new values in one column below this width.
_NARROW_WIDTH = 80


def _label_cell(label: str) -> str:
    """The label as shown in the rsID column: an rsID whole, a locus in lines (escaped)."""
    if " " not in label:
        return literal(label)
    return literal(
        "\n".join(textwrap.wrap(label, _LABEL_LINE, break_long_words=True, break_on_hyphens=False))
    )


def _compact_significance(significance: str, source: str) -> str:
    """Strip the redundant ``source_`` prefix from significance.

    The Source column already shows the database, so
    ``clinvar_pathogenic`` shown next to ``ClinVar`` is wasteful — show
    just ``pathogenic``. Falls back to the raw value if the prefix
    doesn't match. The result is escaped for Rich: it is database text.
    """
    prefix = f"{source}_"
    if source and significance.startswith(prefix):
        return literal(significance[len(prefix) :])
    return literal(significance)


def _compact_source(attribution: str) -> str:
    """Shorten multi-word source names that reliably get truncated.

    ``GWAS Catalog`` renders as ``GWAS Ca…`` in narrow terminals; show
    ``GWAS`` instead. Other attributions pass through unchanged, escaped
    for Rich (a baseline report's removed row carries its own).
    """
    if attribution == "GWAS Catalog":
        return "GWAS"
    return literal(attribution)


def _plausibility_markers(console: Console) -> dict[str, str]:
    """ADR-0041 markers for flagged genotypes, distinct even on cp1252/ASCII consoles."""
    return {
        IMPLAUSIBLE: f" [yellow]{warning_mark(console)}[/yellow]",
        SUSPICIOUS: " [yellow]?[/yellow]",
    }


def _print_table(filtered: list[Annotation], console: Console) -> None:
    if not filtered:
        console.print("[yellow]No annotations matched the current filters.[/yellow]")
        return

    has_gene = any(a.gene for a in filtered)
    has_condition = any(a.condition for a in filtered)

    table = Table(title=f"Annotations ({len(filtered)})")
    table.add_column("rsID", style="cyan", no_wrap=True, min_width=_LABEL_LINE)
    if has_gene:
        table.add_column("Gene", style="magenta", no_wrap=True)
    table.add_column("Source", style="blue", no_wrap=True)
    table.add_column("Significance", style="yellow", overflow="fold")
    table.add_column("Mag", justify="right", min_width=4)
    table.add_column("GT", overflow="fold")
    if has_condition:
        table.add_column("Condition", overflow="fold")

    # An rsID read at more than one position shows the position under it,
    # wrapped to the column's width so a long contig name takes no width
    # from the other columns.
    sites: dict[str, set[tuple[str, int]]] = {}
    for a in filtered:
        site = annotation_site(a)
        if a.rsid and site is not None:
            sites.setdefault(a.rsid, set()).add(site)

    markers = _plausibility_markers(console)
    for a in filtered:
        site = annotation_site(a)
        if a.rsid and site is not None and len(sites[a.rsid]) > 1:
            width = max(_LABEL_LINE, len(a.rsid))
            position = textwrap.wrap(
                f"{site[0]}:{site[1]}", width, break_long_words=True, break_on_hyphens=False
            )
            label = literal("\n".join([a.rsid, *position]))
        else:
            label = _label_cell(annotation_label(a))
        row = [label]
        if has_gene:
            row.append(literal(a.gene or "—"))
        row.extend(
            [
                _compact_source(a.attribution),
                _compact_significance(a.significance, a.source)
                + literal(terminal_note(a) + effect_note(a)),
                f"{a.magnitude:.1f}",
                literal(a.genotype_match)
                + markers.get(a.plausibility, "")
                + (" [yellow](imputed rare)[/yellow]" if a.imputed_rare_call else ""),
            ]
        )
        if has_condition:
            row.append(literal(a.condition or "—"))
        table.add_row(*row)
    console.print(table)
    if {a.plausibility for a in filtered} & {IMPLAUSIBLE, SUSPICIOUS}:
        mark = warning_mark(console)
        console.print(
            f"[yellow]{mark}[/yellow] [dim]or[/dim] [yellow]?[/yellow] [dim]means the call looks "
            "doubtful because the variant's gnomAD frequency is at or under Allelix's "
            f"limit (under it for two copies). With the default limits: {mark}, two copies of an "
            "allele below 0.01% in gnomAD; ?, one copy of an allele that gnomAD lists with no "
            "carriers. A call this rare can be a genotyping or sequencing error; confirm it "
            "before relying on it. Allelix can only check variants with population counts in "
            "gnomAD, so no mark is not a guarantee.[/dim]"
        )
