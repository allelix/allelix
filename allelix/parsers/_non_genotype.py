# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Refusal-path hints for common non-genotype consumer exports.

Runs only after every genotype parser's ``can_parse()`` returns ``False``
in ``detect_parser()``. Never accepts a file or attempts to parse genotypes;
only returns a specific, actionable refusal hint when the file's opening
bytes match a high-confidence non-genotype export (e.g. a 23andMe computed
summary, AncestryDNA ethnicity/matches export, or Promethease report).
"""

from __future__ import annotations

import csv
import io
import json
from typing import TYPE_CHECKING

from allelix.parsers._helpers import (
    _open_probe_text,
    quiet_input_notices,
)

if TYPE_CHECKING:
    from pathlib import Path

_SNIFF_BYTES = 8192

_HINT_23ANDME_SUMMARY = (
    "This looks like a 23andMe summary export (not raw SNP genotypes). "
    "Look inside your 23andMe raw data download for the genome_*.txt file "
    "and pass that file instead."
)
_HINT_ANCESTRY_SUMMARY = (
    "This looks like an AncestryDNA ethnicity or matches export (not raw SNP genotypes). "
    "Download your raw DNA text file (AncestryDNA.txt or its .zip) from AncestryDNA "
    "and pass that file instead."
)
_HINT_PROMETHEASE_REPORT = (
    "This looks like a Promethease summary report rather than raw genotype data. "
    "Pass your original raw DNA file from your testing company instead."
)

# 23andMe computed_data.csv keys that appear in the opening rows of the export.
_TWENTYTHREE_COMPUTED_KEYS = frozenset(
    {
        "ancestry_composition",
        "maternal_haplogroup",
        "paternal_haplogroup",
        "neanderthal",
        "neanderthal_variants",
        "dna_relatives",
        "computed_data",
        "phenotype_data",
        "relatives_in_common",
    }
)


def _read_head(file_path: Path) -> str | None:
    """Read up to ``_SNIFF_BYTES`` of decoded text, handling plain, .gz, and single-file .zip."""
    try:
        with (
            quiet_input_notices(),
            _open_probe_text(file_path, max_bytes=_SNIFF_BYTES, errors="replace") as fh,
        ):
            head = fh.read(_SNIFF_BYTES)
    except OSError:
        return None
    if not head or "\x00" in head:
        return None
    return head


def _first_non_empty_lines(text: str, limit: int = 12) -> list[str]:
    lines: list[str] = []
    for raw in text.splitlines():
        stripped = raw.strip()
        if stripped:
            lines.append(stripped)
            if len(lines) >= limit:
                break
    return lines


def _csv_header_columns(line: str) -> list[str]:
    """Parse one CSV header line into normalized lowercase column names."""
    if "," not in line:
        return []
    try:
        row = next(csv.reader(io.StringIO(line)))
    except csv.Error:
        return []
    return [col.strip().lower() for col in row if col.strip()]


def _is_promethease_html(lower_head: str) -> bool:
    if not any(tag in lower_head for tag in ("<!doctype html", "<html", "<head", "<title")):
        return False
    return "promethease" in lower_head


def _is_ancestry_json(text: str) -> bool:
    stripped = text.lstrip()
    if not stripped or stripped[0] not in "{[":
        return False
    # Try parsing when the whole JSON fits in the sniff window; otherwise fall
    # back to high-confidence structural key matching on the opening bytes.
    lower = stripped.lower()
    if stripped[0] == "{" and stripped.rstrip().endswith("}"):
        try:
            parsed = json.loads(stripped)
        except (json.JSONDecodeError, ValueError, RecursionError):
            parsed = None
        if isinstance(parsed, dict):
            keys = {str(k).lower() for k in parsed}
            if {"ethnicityregions", "geneticcommunities"} & keys:
                return True
            if "regions" in keys and ("percentage" in lower or "regionname" in lower):
                return "ancestry" in lower or "ethnicity" in lower
            if {"dnamatches", "matchlist"} & keys and (
                "sharedcentimorgans" in lower or "sharedcm" in lower or "matchguid" in lower
            ):
                return True
    has_ethnicity_keys = any(
        token in lower
        for token in (
            '"ethnicityregions"',
            '"geneticcommunities"',
            '"ancestryregions"',
        )
    )
    has_match_keys = any(
        token in lower for token in ('"dnamatches"', '"matchguid"', '"sharedcentimorgans"')
    ) and ("ancestry" in lower or '"relationship"' in lower or '"sharedsegments"' in lower)
    return has_ethnicity_keys or has_match_keys


def _classify_csv(lines: list[str], lower_head: str) -> str | None:
    cols = _csv_header_columns(lines[0])
    if len(cols) < 2:
        return None
    col_set = set(cols)

    # 23andMe ancestry_composition.csv:
    # Ancestry,Copy,Chromosome,Start Point,End Point
    if {"ancestry", "chromosome", "start point", "end point"} <= col_set:
        return _HINT_23ANDME_SUMMARY

    # 23andMe DNA relatives CSV:
    # Display Name, ..., Predicted Relationship, Percent DNA Shared, ...
    if {"display name", "predicted relationship"} <= col_set and (
        "percent dna shared" in col_set or "segments shared" in col_set
    ):
        return _HINT_23ANDME_SUMMARY

    # 23andMe computed_data.csv:
    # name,data whose rows contain 23andMe computed keys
    if {"name", "data"} <= col_set and (
        "23andme" in lower_head or any(key in lower_head for key in _TWENTYTHREE_COMPUTED_KEYS)
    ):
        return _HINT_23ANDME_SUMMARY

    # Promethease CSV summary export:
    # magnitude + repute (+ summary / geno / rsid / chromosome)
    if {"magnitude", "repute"} <= col_set and (
        {"summary", "geno", "rsid", "genes", "description"} & col_set
    ):
        return _HINT_PROMETHEASE_REPORT

    # AncestryDNA ethnicity CSV export:
    # Region/Ethnicity + Percentage/Percent + (Range/Low/High/Ancestry/Parent)
    if (
        ({"region", "ethnicity", "ethnicity region"} & col_set)
        and ({"percentage", "percent", "ethnicity percentage"} & col_set)
        and (
            {"range", "low", "high", "ancestry", "parent 1", "parent 2", "subregion"} & col_set
            or "ancestry" in lower_head
        )
    ):
        return _HINT_ANCESTRY_SUMMARY

    # AncestryDNA matches CSV export:
    # Shared cM / Shared DNA / Shared Centimorgans + Match/Relationship/Segments
    if ({"shared cm", "shared centimorgans", "shared dna"} & col_set) and (
        {"relationship", "predicted relationship", "segments", "shared segments", "match name"}
        & col_set
    ):
        return _HINT_ANCESTRY_SUMMARY

    return None


def sniff_non_genotype_hint(file_path: Path) -> str | None:
    """Return a refusal hint if ``file_path`` matches a known non-genotype export.

    Returns ``None`` for unrecognized files so the generic refusal message stays
    unchanged. Container-integrity errors (``DamagedFileError``,
    ``InputContainerError``) propagate so damaged inputs remain distinguishable.
    """
    head = _read_head(file_path)
    if head is None:
        return None
    try:
        lines = _first_non_empty_lines(head)
        if not lines:
            return None
        lower_head = head.lower()

        if _is_promethease_html(lower_head):
            return _HINT_PROMETHEASE_REPORT

        if _is_ancestry_json(head):
            return _HINT_ANCESTRY_SUMMARY

        return _classify_csv(lines, lower_head)
    except (ValueError, RecursionError):
        return None
