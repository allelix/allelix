# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Shared click option decorator constants.

Each option is defined once here as a decorator that subcommand modules
apply. Centralizing the option definitions keeps help text consistent
across commands and makes it cheap to add a new option to every command
that takes a particular concept (e.g., ``--no-cadd``).
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import click


class _FiniteFloat(click.types.FloatParamType):
    """A float option that refuses nan, inf and -inf as a usage error (2.5.2)."""

    def convert(
        self,
        value: Any,  # noqa: ANN401 — click passes a string or an already-parsed number
        param: click.Parameter | None,
        ctx: click.Context | None,
    ) -> float:
        """Parse like ``float`` and fail on a value that is not a finite number."""
        number: float = super().convert(value, param, ctx)
        if not math.isfinite(number):
            self.fail(f"{value!r} is not a finite number.", param, ctx)
        return number


_FINITE_FLOAT = _FiniteFloat()

_FILE_ARG = click.argument(
    "file_path", type=click.Path(exists=True, dir_okay=False, path_type=Path)
)
_FORMAT_OPT = click.option(
    "--format",
    "fmt",
    default=None,
    help=(
        "Read the file with this reader even if it does not recognise the file, at your "
        "own risk (when it does not, every report carries a warning). Default: auto-detect."
    ),
)
_DATA_DIR_OPT = click.option(
    "--data-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Override database cache location.",
)
_MIN_MAG_OPT = click.option(
    "--min-magnitude",
    type=_FINITE_FLOAT,
    default=5.0,
    show_default=True,
    help=(
        "Filter annotations below this magnitude. 0 removes this floor; the per-source "
        "floors (--gwas-min-magnitude, --snpedia-min-magnitude) and the other filters "
        "still apply."
    ),
)
_OUTPUT_OPT = click.option(
    "--output",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help=(
        "Write a report file (.html or .json). Refuses input aliases and the "
        "annotated VCF's path and publishes atomically; a new file is "
        "0600 (yours alone), an existing one keeps its mode. Omit for terminal "
        "output."
    ),
)
_REPORT_FORMAT_OPT = click.option(
    "--report-format",
    type=click.Choice(["html", "json"], case_sensitive=False),
    default=None,
    help="Override report format detection (otherwise inferred from --output extension).",
)
_INCLUDE_BENIGN_OPT = click.option(
    "--include-benign",
    is_flag=True,
    default=False,
    help="Include ClinVar Benign/Likely_benign annotations (suppressed by default).",
)
_GWAS_MIN_MAG_OPT = click.option(
    "--gwas-min-magnitude",
    type=_FINITE_FLOAT,
    default=9.0,
    show_default=True,
    help=(
        "Magnitude floor for GWAS Catalog annotations; GWAS rows must meet the"
        " larger of this and --min-magnitude, except must-include rsIDs, which"
        " need only --min-magnitude."
    ),
)
_SNPEDIA_MIN_MAG_OPT = click.option(
    "--snpedia-min-magnitude",
    type=_FINITE_FLOAT,
    default=2.0,
    show_default=True,
    help="Magnitude floor for SNPedia annotations (overrides --min-magnitude for SNPedia).",
)
_ONLY_OPT = click.option(
    "--only",
    "only_sources",
    multiple=True,
    metavar="SOURCE",
    help=(
        "Restrict output findings to one or more primary sources: "
        "clinvar, clinpgx, gwas, snpedia (repeatable or comma-separated). "
        "Supporting dependencies (such as ClinVar reference-allele resolution "
        "or rsID recovery) stay active when installed."
    ),
)
_EXCLUDE_SNPEDIA_OPT = click.option(
    "--exclude-snpedia",
    is_flag=True,
    default=False,
    help=(
        "Exclude SNPedia annotations (CC BY-NC-SA 3.0, non-commercial). With "
        "license.commercial true they are excluded already."
    ),
)
_GWAS_ALL_OPT = click.option(
    "--gwas-all",
    is_flag=True,
    default=False,
    help="Include all GWAS trait categories (disables default noise filtering).",
)
_DIFF_OPT = click.option(
    "--diff",
    "diff_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help=(
        "Dev/QA tool: compare current output against a previous JSON report "
        "to detect regressions from code changes, database refreshes, or "
        "filter adjustments. Shows new, changed, and removed annotations. "
        "Not a monitoring tool — use for version-to-version validation."
    ),
)
_FILTER_FILE_OPT = click.option(
    "--filter-file",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help=(
        "Plain text file with rsIDs and/or gene names (one per line) to "
        "filter the report. Lines matching '^rs\\d+$' are rsIDs; everything "
        "else is a gene name. A # starts a comment, on its own line or after "
        "an entry; the rest of the line and blank lines are ignored."
    ),
)
_PANEL_OPT = click.option(
    "--panel",
    type=click.Choice(["acmg-sf", "methylation"], case_sensitive=False),
    default=None,
    help=(
        "Filter findings to a built-in informational reference gene list "
        "(acmg-sf: ACMG SF v3.3, 84 genes; methylation: one-carbon & methylation "
        "pathway, 34 genes). Cannot be combined with --filter-file."
    ),
)
_PROGRESS_JSON_OPT = click.option(
    "--progress-json",
    is_flag=True,
    default=False,
    help=(
        "Emit machine-readable NDJSON stage progress events to stderr (leaving "
        "stdout clean) and suppress plain-text stderr progress/warnings."
    ),
)
_NO_UPDATE_OPT = click.option(
    "--no-update",
    is_flag=True,
    default=False,
    help=(
        "Skip the pre-analysis update step: no cache conversion, local rebuild "
        "or freshness check, and no config.toml is created."
    ),
)
_NO_GNOMAD_OPT = click.option(
    "--no-gnomad",
    is_flag=True,
    default=False,
    help=(
        "Switch gnomAD off for this run: no population frequencies or "
        "plausibility check, and the sources that use gnomAD (the normal allele "
        "for ClinPGx and SNPedia, rsID resolution) run without it. Its cache is "
        "not prepared or refreshed, and the report says so (ADR-0067)."
    ),
)
_NO_ALPHAMISSENSE_OPT = click.option(
    "--no-alphamissense",
    is_flag=True,
    default=False,
    help=(
        "Switch AlphaMissense pathogenicity enrichment off for this run; its "
        "cache is not prepared or refreshed (ADR-0067)."
    ),
)
_NO_CADD_OPT = click.option(
    "--no-cadd",
    is_flag=True,
    default=False,
    help=(
        "Switch CADD deleteriousness score enrichment off for this run; its "
        "cache is not prepared or refreshed (ADR-0067)."
    ),
)
_BUILD_HELP = (
    "Genome build of the input file. 'auto' decides from the evidence "
    "the file carries (VCF contig lengths, known-SNP positions). Confident "
    "known-SNP positions replace a file label they contradict, and the build "
    "notice says so; the run stops when the contig lengths contradict the "
    "label, when positions too few to be confident disagree with it, or when "
    "the evidence is missing. Two GRCh36 exceptions: positions that point to "
    "GRCh36 without confidence, or a tie that includes GRCh36, take GRCh36 "
    "even against a modern label (the fail-safe; position lookups are off), "
    "and an array file labelled GRCh36 runs on its label without positions "
    "to check it (a VCF does not). "
    "'grch37' / 'grch38' force a specific build; the run still stops when "
    "the file's contig lengths or confident known-SNP positions say "
    "another build. Where the file's known-SNP positions match no build (0 of "
    "N), a forced build still runs, with a Build warning on the console and "
    "in every report. 'grch36' forces an old GRCh36 / hg18 file, with "
    "position-keyed lookups off and never checked (see docs/grch36-liftover.md). "
)
_BUILD_CHOICE = click.Choice(["grch37", "grch38", "grch36", "auto"], case_sensitive=False)
# analyze places an rsID and genotype list.
_BUILD_OPT = click.option(
    "--build",
    type=_BUILD_CHOICE,
    default="auto",
    help=(
        _BUILD_HELP + "A list of rsIDs and genotypes has no positions: it is placed on GRCh38, "
        "and any other build stops."
    ),
)
# stats, extract and export plink refuse an rsID and genotype list (ADR-0069).
_BUILD_OPT_POSITIONS = click.option(
    "--build",
    type=_BUILD_CHOICE,
    default="auto",
    help=(
        _BUILD_HELP + "A list of rsIDs and genotypes has no positions and is refused here; "
        "analyze reads it."
    ),
)
_SAMPLE_OPT = click.option(
    "--sample",
    type=str,
    default=None,
    help=(
        "VCF only: which sample column to read from a multi-sample VCF. "
        "Required when the VCF has more than one sample; ignored on "
        "single-sample VCFs and on array formats. Without it, a multi-sample "
        "VCF stops with an error naming the first ten samples; any plain VCF "
        "tool lists them all."
    ),
)
# VCF quality gate. Rows the variant caller filtered are skipped
# unless --keep-filtered; calls below the GQ floor become no-calls.
_KEEP_FILTERED_OPT = click.option(
    "--keep-filtered",
    is_flag=True,
    default=False,
    help=(
        "VCF only: keep rows whose FILTER, or whose selected sample's FT, is "
        "not PASS (for example LowQual, a VQSR tranche or LowAD). By default "
        "the variant caller's filters are honoured and those rows are "
        "skipped and counted."
    ),
)
# 2.6.2: the terminal names only the unchecked sites that are high-value or
# P/LP by their own rsID, and counts the rest by kind, unless asked for all.
_SHOW_UNCHECKED_OPT = click.option(
    "--show-unchecked",
    is_flag=True,
    default=False,
    help=(
        "On the terminal, list every high-value or Pathogenic site that could "
        "not be checked. By default the terminal names only high-value sites "
        "and non-D/I calls at rsIDs ClinVar classifies Pathogenic or Likely "
        "pathogenic, and counts the rest by kind. The HTML report keeps the full "
        "list in a collapsed section and the JSON report lists every site."
    ),
)
_MIN_GQ_OPT = click.option(
    "--min-gq",
    type=click.IntRange(min=0),
    default=20,
    show_default=True,
    help=(
        "VCF only: genotype quality floor. A call or gVCF reference block "
        "with GQ below this value, or with no reads (DP 0), is treated as a "
        "no-call. 0 turns the GQ floor off."
    ),
)
# annotated VCF output. Requires VCF/gVCF input (any other format
# errors out early). Existing output paths are refused (no clobber, no
# --force in v2.3.0). See ADR-0036 for the output contract.
_VCF_OUT_OPT = click.option(
    "--vcf-out",
    "vcf_out",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help=(
        "Write an annotated VCF at this path (stable v1.0.0 output contract, "
        "ADR-0036 / ADR-0077), uncompressed: a .gz or .bgz name is refused. "
        "Requires VCF or gVCF input. Refuses to overwrite an existing file or "
        "link (or one created during the run) or input aliases; publishes atomically."
    ),
)
