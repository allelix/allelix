# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Parser for Family Tree DNA (FTDNA) raw genotype export files.

Format reference (from real sample files; the rows here are invented):

    # FTDNA raw data download
    RSID,CHROMOSOME,POSITION,RESULT
    "rs3999990021","1","3999021","AA"
    "rs3999990022","1","3999022","AG"
    "rs3999990001","1","3999001","--"

Specifics:
    - CSV format, comma-delimited.
    - Optional comment lines starting with ``#``.
    - Header line: ``RSID,CHROMOSOME,POSITION,RESULT`` (quoted or unquoted).
    - Data fields are double-quoted; parser strips quotes.
    - RESULT column is concatenated genotype (e.g., "AG" not "A","G").
    - Haploid calls on MT/Y appear as single characters (e.g., "A").
    - No-calls represented as ``--``.
    - Build 37 (most files).
    - Detection key: header line matching ``RSID,CHROMOSOME,POSITION,RESULT``
      (case-insensitive, with or without quotes) within the first 50 lines.
"""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING, ClassVar

from allelix.models import DEFAULT_BUILD, Variant
from allelix.parsers._helpers import (
    DamagedFileError,
    is_haploid_call,
    is_padding_only,
    normalize_rsid,
    open_genotype_text,
    open_probe_text,
    parse_array_position,
    split_csv_line,
    split_genotype,
)
from allelix.parsers.base import GenotypeMetadata, GenotypeParser, read_header_build

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path

logger = logging.getLogger(__name__)

SNIFF_LINE_LIMIT = 50
EXPECTED_COLUMNS = 4
HEADER_CANONICAL = "RSID,CHROMOSOME,POSITION,RESULT"
# Lines before the column header that are neither comments nor the header
# (a spreadsheet re-save drops the leading '#') are warned about, but only
# the first few, so a long padded preamble does not flood the log.
PREAMBLE_WARNING_LIMIT = 5

# FTDNA and MyHeritage files share the same data shape and
# header line. Without an explicit exclusion, both `can_parse`
# implementations accept MyHeritage files and the routing was masked
# only by registry order (MyHeritage listed first in parsers/__init__.py).
# Reorder the registry and FTDNA silently mislabels source format. The
# discriminator is the MyHeritage signature comment in the first line.
_MYHERITAGE_SIGNATURE = "MyHeritage"


def _is_header_line(line: str) -> bool:
    """True if *line* is the FTDNA column header (quoted or unquoted).

    Trailing commas from a spreadsheet re-save (``RSID,...,RESULT,,,``)
    are ignored.
    """
    stripped = line.replace('"', "").replace("'", "").strip().rstrip(",")
    return stripped.upper() == HEADER_CANONICAL


class FTDNAParser(GenotypeParser):
    """Parser for Family Tree DNA consumer DNA genotype files."""

    name: ClassVar[str] = "ftdna"
    display_name: ClassVar[str] = "Family Tree DNA"
    file_extensions: ClassVar[list[str]] = [".csv"]
    url: ClassVar[str] = "https://www.familytreedna.com"

    def can_parse(self, file_path: Path) -> bool:
        """Recognize the file by its ``RSID,CHROMOSOME,POSITION,RESULT`` header.

        Rejects files carrying the MyHeritage signature comment.
        Both formats are byte-identical past the first comment line, so
        the discriminator must be checked explicitly — otherwise FTDNA
        also claims MyHeritage files and routing depends on registry
        order, which has silently mislabeled formats before.
        """
        try:
            with open_probe_text(file_path) as fh:
                for _ in range(SNIFF_LINE_LIMIT):
                    line = fh.readline()
                    if not line:
                        return False
                    line = line.rstrip("\r\n")
                    if _MYHERITAGE_SIGNATURE in line:
                        return False
                    if not line or line.startswith("#"):
                        continue
                    return _is_header_line(line)
        except (OSError, UnicodeDecodeError, DamagedFileError):
            return False
        return False

    def parse(self, file_path: Path) -> Iterator[Variant]:
        """Stream Variant objects, skipping comments and malformed lines."""
        with open_genotype_text(file_path) as fh:
            header_seen = False
            preamble_warnings = 0
            for lineno, raw in enumerate(fh, start=1):
                line = raw.rstrip("\r\n")
                if not line or line.startswith("#") or is_padding_only(line):
                    continue
                if not header_seen:
                    if _is_header_line(line):
                        header_seen = True
                        continue
                    preamble_warnings += 1
                    if preamble_warnings <= PREAMBLE_WARNING_LIMIT:
                        logger.warning(
                            "Line %d: expected FTDNA header, got %r — skipping",
                            lineno,
                            line,
                        )
                    continue

                parts = split_csv_line(line, EXPECTED_COLUMNS)
                if len(parts) != EXPECTED_COLUMNS:
                    logger.warning(
                        "Line %d: expected %d columns, got %d — skipping",
                        lineno,
                        EXPECTED_COLUMNS,
                        len(parts),
                    )
                    continue

                rsid, chrom, pos_str, genotype = parts
                try:
                    position = parse_array_position(pos_str)
                except ValueError:
                    logger.warning("Line %d: invalid position %r — skipping", lineno, pos_str)
                    continue

                allele1, allele2 = split_genotype(genotype)

                yield Variant(
                    rsid=normalize_rsid(rsid),
                    chromosome=chrom,
                    position=position,
                    allele1=allele1,
                    allele2=allele2,
                    build=DEFAULT_BUILD,
                    haploid=is_haploid_call(genotype),
                )

    def get_metadata(self, file_path: Path) -> GenotypeMetadata:
        """Extract metadata from header. FTDNA files have no sample ID field.

        The build is the header's build line, or None (ADR-0044).
        """
        return GenotypeMetadata(
            format=self.name,
            sample_id="",
            build=read_header_build(file_path),
        )
