# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Annotated VCF output writer (ADR-0036).

Two-pass architecture: the pipeline runs pass 1 (annotation) via the
existing analyze path and produces an annotation dict keyed by
``(chrom, pos, ref, alt)``. This writer performs pass 2: re-reads the
raw input file line by line, injects provenance / attribution /
``##INFO`` declarations into the header, and stamps INFO fields onto
each data line using the per-allele ``Number=A`` semantics required by
the VCF spec for multi-allelic sites.

The writer does not modify the parser and does not touch
``AnalysisResult``. Everything the writer needs is passed in
explicitly: source path, ``annotators_used`` (for INFO / provenance /
attribution declarations), the annotations dict, and an optional
recovered-rsID map. ``run_analysis`` in ``_pipeline.py`` produces
those inputs when called with ``collect_vcf_write_inputs=True``.

Chromosome-normalization boundary: the pipeline keys
``annotations_by_key`` on ``Variant.chromosome`` which the parser has
already run through ``normalize_chromosome`` (``chr22`` → ``22``,
``chrM`` → ``MT``, standard-name uppercase). The writer must apply
the same normalization when hashing the raw input line back into the
dict; the output CHROM column preserves the file's original convention
unchanged. Real GRCh38 VCFs from GATK / DeepVariant / DRAGEN routinely
use ``chr``-prefixed contigs, so any drift on this boundary silently
zeroes annotation stamping on the primary user's file.

The ``##ALLELIX_Attribution=<>`` block mirrors ``license_attributions``
from the HTML and JSON renderers — three output formats, three matching
lists. Rule-of-Three-plus-one: extraction into a shared helper waits
for a fourth call site.
"""

from __future__ import annotations

import logging
import os
import re
from dataclasses import dataclass, field
from datetime import UTC, datetime
from typing import TYPE_CHECKING

from allelix import __version__
from allelix.annotators import get_annotator_class
from allelix.consequence.csq import CsqRecord, is_ours
from allelix.consequence.csq import header_lines as csq_header_lines
from allelix.models import report_rank_key
from allelix.parsers._helpers import normalize_chromosome
from allelix.parsers.vcf import (
    _canonical_rsid,
    _info_end,
    _is_symbolic,
    _open_vcf,
    _reference_block_alts,
    is_data_line,
    reference_row_key,
)
from allelix.utils import source_id
from allelix.utils.numbers import readable_int

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Mapping
    from pathlib import Path

    from allelix.consequence.csq import RecordCsq
    from allelix.models import Annotation
    from allelix.parsers.vcf import Locus, RowKey

__all__ = ["VCF_LICENSE", "VCF_SCHEMA_VERSION", "VcfWriteInputs", "render_vcf"]


VCF_SCHEMA_VERSION = "0.8.0"
"""Semantic version of the annotated-VCF output contract.

Experimental — INFO field names and structure may change before v3.0.
Bump on any incompatible change to a declared INFO field, provenance
line, or attribution shape. ADR after real user feedback.

0.2.0: adds ``ALLELIX_FILTER`` (rows kept with ``--keep-filtered``), and
caller-rejected rows are no longer stamped by default.
0.3.0: ``##ALLELIX_Build=<ID=...,Source=...>`` records where the build came
from (ADR-0044); it was ``##ALLELIX_Build=<build>``.
0.4.0: ``##ALLELIX_SkippedSources=`` lists each registered source that did
not run, with its reason (``clinvar:outdated,cadd:disabled``), or ``none``,
so an annotated VCF never reads as complete when a source was skipped.
0.5.0: ``ALLELIX_CLINVAR`` also appears on an explicit ``0/0`` or haploid
``0`` record, where its value is a finding for the allele the reference
itself carries (ADR-0059). Re-annotation replaces earlier Allelix INFO.
0.6.0: such a finding is written in ``ALLELIX_CLINVAR_REF`` (``Number=1``,
``significance|rsID|gene``), never in an ALT slot. It appears on every
record whose call carries the reference allele: het, half call, hom-ref,
haploid, and a single-position record with ALT ``.``; not on a gVCF
``END`` block. ``ALLELIX_CLINVAR`` describes carried ALT alleles only.
Every field is written only on the records the analysis read a call from
that carries its allele: a duplicate record at the same CHROM, POS, REF
and ALT that gave no such call (low GQ, no call, hom-ref) borrows nothing.
0.7.0: ``##ALLELIX_InputMethod=<ID=...,Description="...">`` says the input's
genotypes are imputed (``array-imputed``, ``vcf-imputed``), as the JSON
``input.method`` does. A measured input has no such line.
0.8.0: adds ``CSQ`` (VEP-compatible consequences per ALT and MANE transcript,
``Format:`` in the header) and ``##ALLELIX_CSQ_Transcripts``; per-ALT rsIDs
are in CSQ ``Existing_variation``. Where the input carries another tool's
``CSQ``, Allelix's is ``ALLELIX_CSQ``, with the same Format.
"""

VCF_LICENSE = "AGPL-3.0-or-later"

_VariantKey = tuple[str, int, str, str]


@dataclass(frozen=True)
class VcfWriteInputs:
    """Everything the writer needs from the pipeline for pass 2.

    Populated by ``run_analysis`` when ``collect_vcf_write_inputs`` is
    True and attached to ``AnalysisResult.vcf_write_inputs``. Kept as a
    dedicated dataclass rather than two loose fields on ``AnalysisResult``
    so the writer's inputs stay together as one intentional surface.

    ``annotations_by_key`` values are references to the ``Annotation``
    objects on ``AnalysisResult.annotations`` — enrichment mutations
    (gnomAD allele frequency, AlphaMissense score, CADD phred) that
    happen after the streaming phase are visible through these refs
    without any per-annotation copy.
    """

    annotations_by_key: dict[_VariantKey, list[Annotation]]
    recovered_rsids: dict[_VariantKey, str]
    # Explicit reference records the analysis used, with the positions each
    # covers (``VcfQualityStats.reference_rows``).
    reference_rows: dict[RowKey, set[Locus]] = field(default_factory=dict)
    # For each key in ``annotations_by_key``, the input records
    # (``Variant.record_index``) whose own call carries it.
    record_rows: dict[_VariantKey, set[int]] | None = None
    # The rsID recovered for a record's own call, by record number.
    record_recovered: dict[int, str] = field(default_factory=dict)
    # The records (``Variant.record_index``) a reference call was rebuilt
    # from: only a finding of theirs is stamped on a ``reference_rows``
    # record (2.6.1). None: no such filter (a caller that keeps no numbers).
    reference_records: frozenset[int] | None = None
    # The (position, rsID) of explicit reference records whose own rsID had a
    # reference call of its own (``reference_carried_calls``): such a record
    # carries none of the site rsID's rebuilt findings.
    reference_split: frozenset[tuple[Locus, str]] = frozenset()
    # The gene effects of every record with an ALT (2.8): None when the
    # transcript caches for the build are not ready.
    csq: RecordCsq | None = None
    # The rsID that names an ALT, by (record_index, ALT): a split site's
    # binding ("" where nothing names it), or the rsID found for that ALT.
    csq_names: dict[tuple[int, str], str] = field(default_factory=dict)
    # Per (record_index, ALT), the rsIDs ("&"-joined) the identity table rejected
    # for that record's call, and its ClinVar own rsIDs placed at another locus:
    # none names the ALT in CSQ, ClinVar's row included.
    csq_rejected: dict[tuple[int, str], str] = field(default_factory=dict)
    # The sample column the analysis read (0-based among the samples; None:
    # not known, -1: a sites-only file). Only its GT decides a record's call.
    sample_index: int | None = None


_logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class _InfoSpec:
    """Metadata for one Allelix-emitted INFO field.

    ``Number=A`` semantics apply to every field here — one value per
    ALT allele, comma-joined in ALT-column order.
    """

    field: str
    vcf_type: str
    description: str


# One entry per Allelix-emitted INFO field. Keys are internal source
# tags, not ``Annotation.source`` values directly.
#
# **Primary sources** (``_PRIMARY_SOURCES``: clinvar, gwas, pharmgkb,
# snpedia) map 1:1 to ``Annotation.source`` — one Annotation object per
# primary hit, formatted via ``_format_primary``.
#
# **Enrichment sources** (``_ENRICHMENT_SOURCES``: gnomad, alphamissense,
# cadd) never create Annotation objects; the pipeline's enrichment phase
# mutates FIELDS on existing primary Annotations (``allele_frequency``,
# ``am_pathogenicity``, ``am_class``, ``cadd_phred``). Their INFO fields
# are extracted via ``_extract_enrichment`` from any annotation at the
# variant key that carries a non-None enrichment value.
#
# Insertion order is the header emission order — alphabetical for
# stable diffs across runs.
_INFO_SPECS: dict[str, _InfoSpec] = {
    "alphamissense": _InfoSpec(
        field="ALLELIX_ALPHAMISSENSE",
        vcf_type="String",
        description="AlphaMissense class | pathogenicity score",
    ),
    "cadd": _InfoSpec(
        field="ALLELIX_CADD",
        vcf_type="Float",
        description="CADD PHRED score",
    ),
    "clinvar": _InfoSpec(
        field="ALLELIX_CLINVAR",
        vcf_type="String",
        description="ClinVar significance | rsID | gene, for each carried ALT allele",
    ),
    "gnomad": _InfoSpec(
        field="ALLELIX_GNOMAD_AF",
        vcf_type="Float",
        description="gnomAD allele frequency",
    ),
    "gwas": _InfoSpec(
        field="ALLELIX_GWAS",
        vcf_type="String",
        description="GWAS trait | p_value | study",
    ),
    "pharmgkb": _InfoSpec(
        field="ALLELIX_CLINPGX",
        vcf_type="String",
        description="ClinPGx gene | significance",
    ),
    "snpedia": _InfoSpec(
        field="ALLELIX_SNPEDIA",
        vcf_type="String",
        description="SNPedia rsID | significance",
    ),
}

_PRIMARY_SOURCES: frozenset[str] = frozenset({"clinvar", "gwas", "pharmgkb", "snpedia"})
_ENRICHMENT_SOURCES: frozenset[str] = frozenset({"alphamissense", "cadd", "gnomad"})

# A ClinVar finding for the allele the reference itself carries (ADR-0059's
# 2.5.2 amendment): one value per record, never an ALT slot.
_CLINVAR_REF_FIELD = "ALLELIX_CLINVAR_REF"
_CLINVAR_REF_DESCRIPTION = (
    "ClinVar significance | rsID | gene of the highest-ranked finding for the allele "
    "the reference itself carries at this record, where the call carries the "
    "reference allele"
)
_ORIGINAL_ID_FIELD = "ALLELIX_ORIGINAL_ID"
# the input row's FILTER, repeated on a stamped row that the caller
# rejected and the user kept with --keep-filtered.
_FILTER_FIELD = "ALLELIX_FILTER"
_UNFILTERED = frozenset({"PASS", ".", ""})
_CONTIG_DECLARATION_PREFIX = "##contig=<ID="

# Chars reserved by the VCF INFO grammar: ``;`` separates fields, ``,``
# separates per-allele values, ``=`` separates key from value, and
# whitespace is either a column boundary (tab) or forbidden inside a
# value (space). Newlines and carriage returns are record-structural —
# an embedded ``\n`` in an INFO value would split the data line into
# two, corrupting the file. Substituting underscore is the safe minimum
# for a v0.1 writer; full percent-encoding per VCF 4.3 §1.6 (including
# the escape char ``%`` itself) is a follow-up when we see a real user
# need for round-tripping arbitrary text.
_INFO_SUBSTITUTIONS = str.maketrans(
    {
        ";": "_",
        ",": "_",
        "=": "_",
        " ": "_",
        "\t": "_",
        "\n": "_",
        "\r": "_",
    }
)


def _sanitize_info_value(value: str) -> str:
    """Replace VCF-reserved chars in an INFO value with underscore."""
    return value.translate(_INFO_SUBSTITUTIONS)


def _pipe_fields(*fields: object) -> str:
    """Fields joined by ``|``, each sanitized and with its own ``|`` replaced (2.8).

    A ``|`` inside one field (a ClinVar gene list such as ``GENE1|GENE2``)
    would otherwise read as one more field of the value's declared layout.
    """
    return "|".join(_sanitize_info_value(str(field)).replace("|", "_") for field in fields)


def _format_number(value: float) -> str:
    """Format a float for VCF using ``%g``.

    Trims trailing zeros while preserving precision, matching how
    bcftools renders AF/CADD.
    """
    return f"{value:g}"


def _format_primary(ann: Annotation) -> tuple[str, str] | None:
    """Format a primary-source Annotation as (source_key, INFO_value).

    Returns None when ``ann.source`` is not a primary source known to
    this writer (enrichment sources go through ``_extract_enrichment``
    against the whole per-key annotation list, not source-dispatched).
    """
    source = ann.source.lower()
    if source == "clinvar":
        return (
            "clinvar",
            _pipe_fields(ann.significance, ann.rsid or ".", ann.gene or "."),
        )
    if source == "gwas":
        if ann.p_value is not None:
            pval = _format_number(ann.p_value)
        elif ann.pvalue_mlog is not None:
            from allelix.annotators.gwas import format_gwas_pvalue

            pval = format_gwas_pvalue(None, ann.pvalue_mlog)
        else:
            pval = "."
        return (
            "gwas",
            _pipe_fields(ann.trait or ".", pval, ann.attribution),
        )
    if source == "pharmgkb":
        return (
            "pharmgkb",
            _pipe_fields(ann.gene or ".", ann.significance),
        )
    if source == "snpedia":
        return (
            "snpedia",
            _pipe_fields(ann.rsid, ann.significance),
        )
    return None


def _extract_enrichment(anns: Iterable[Annotation]) -> dict[str, str]:
    """Extract enrichment INFO values from any annotation at one variant.

    Enrichment (gnomAD AF, AlphaMissense, CADD) is a property of the
    variant, not the primary source — the pipeline mutates
    ``allele_frequency`` / ``am_pathogenicity`` / ``am_class`` /
    ``cadd_phred`` on the existing primary Annotation objects. All
    annotations at the same ``(chrom, pos, ref, alt)`` share the same
    enrichment values, so this takes the first non-None per field.

    Returns ``{source_key: formatted_value}`` for populated fields;
    omitted keys mean the enrichment source had nothing to say at this
    variant.
    """
    result: dict[str, str] = {}
    af = next((a.allele_frequency for a in anns if a.allele_frequency is not None), None)
    if af is not None:
        result["gnomad"] = _format_number(af)
    am_score = next((a.am_pathogenicity for a in anns if a.am_pathogenicity is not None), None)
    am_cls = next((a.am_class for a in anns if a.am_class), None)
    if am_score is not None or am_cls:
        score_str = "." if am_score is None else _format_number(am_score)
        result["alphamissense"] = _pipe_fields(am_cls or ".", score_str)
    cadd = next((a.cadd_phred for a in anns if a.cadd_phred is not None), None)
    if cadd is not None:
        result["cadd"] = _format_number(cadd)
    return result


def _build_info_field(per_source: dict[str, list[str]]) -> str:
    """Serialize per-allele INFO values into a single INFO-field string.

    ``per_source`` maps ``source_name → [value_per_ALT]``. Sources with
    no non-empty ALT slot are dropped; empty slots in a retained source
    render as ``.`` so ALT-column alignment holds. Emission order
    follows ``_INFO_SPECS`` insertion (alphabetical) for deterministic
    diffs.
    """
    fragments: list[str] = []
    for source in _INFO_SPECS:
        if source not in per_source:
            continue
        values = per_source[source]
        if not any(values):
            continue
        spec = _INFO_SPECS[source]
        joined = ",".join(v if v else "." for v in values)
        fragments.append(f"{spec.field}={joined}")
    return ";".join(fragments)


def _license_attributions(
    annotators_used: Iterable[tuple[str, str | None]],
) -> list[dict[str, str]]:
    """Attribution rows for licensed sources.

    VCF-shaped mirror of the ``_license_attributions`` helpers in
    ``html.py`` and ``json_report.py``. Three output formats, three
    matching lists.
    """
    rows: list[dict[str, str]] = []
    for name, _version in annotators_used:
        cls = get_annotator_class(name)
        if cls is None:
            _logger.warning("No annotator class found for '%s' — attribution omitted", name)
            continue
        desc = cls.license
        rows.append(
            {
                "name": cls.display_name,
                "spdx": desc.spdx,
                "url": desc.source_url or desc.license_url,
            }
        )
    return rows


def _emit_provenance_lines(
    *,
    build: str,
    build_source: str | None,
    annotators_used: list[tuple[str, str | None]],
    run_date: datetime,
    skipped_sources: list[tuple[str, str]] | None = None,
    input_method: str = "",
) -> list[str]:
    """Emit the provenance header block.

    Version, schema, license, run date, build, per-database version
    pins, and per-source attribution — everything a downstream tool
    needs to reproduce the annotation run from the file alone.
    """
    lines = [
        f"##ALLELIX_Version={__version__}",
        f"##ALLELIX_VCF_SchemaVersion={VCF_SCHEMA_VERSION}",
        f"##ALLELIX_License={VCF_LICENSE}",
        f"##ALLELIX_RunDate={run_date.isoformat()}",
        f"##ALLELIX_Build=<ID={build},Source={build_source or 'unknown'}>",
        "##ALLELIX_SkippedSources="
        + (",".join(f"{name}:{reason}" for name, reason in skipped_sources or []) or "none"),
    ]
    from allelix.reports import input_method_label, is_imputed

    if is_imputed(input_method):
        label = input_method_label(input_method).replace('"', "'")
        lines.append(f'##ALLELIX_InputMethod=<ID={input_method},Description="{label}">')
    for name, version in annotators_used:
        version_str = version if version else "unknown"
        lines.append(f"##ALLELIX_Database=<Name={name},Version={version_str}>")
    for row in _license_attributions(annotators_used):
        lines.append(
            f"##ALLELIX_Attribution=<Name={row['name']},License={row['spdx']},URL={row['url']}>"
        )
    return lines


def _emit_info_declarations(
    sources_used: set[str],
    *,
    include_original_id: bool,
    keep_filtered: bool = False,
    include_clinvar_ref: bool = False,
    include_source_id: bool = False,
) -> list[str]:
    """Emit ``##INFO=<>`` declarations for the sources used in this run.

    Sources not touched are omitted so the header only declares fields
    that actually appear in the file. ``ALLELIX_ORIGINAL_ID`` is
    declared once when the caller passed a non-empty ``recovered_rsids``
    map. ``ALLELIX_FILTER`` is declared when filtered rows were kept.
    """
    lines: list[str] = []
    for source, spec in _INFO_SPECS.items():
        if source in sources_used:
            lines.append(
                f"##INFO=<ID={spec.field},Number=A,Type={spec.vcf_type},"
                f'Description="{spec.description}">'
            )
    if include_clinvar_ref:
        lines.append(
            f"##INFO=<ID={_CLINVAR_REF_FIELD},Number=1,Type=String,"
            f'Description="{_CLINVAR_REF_DESCRIPTION}">'
        )
    if include_original_id:
        lines.append(
            f"##INFO=<ID={_ORIGINAL_ID_FIELD},Number=1,Type=String,"
            'Description="Original VCF ID column value before Allelix rsID recovery">'
        )
    if include_source_id:
        lines.append(source_id.HEADER)
    if keep_filtered:
        lines.append(
            f"##INFO=<ID={_FILTER_FIELD},Number=1,Type=String,"
            'Description="FILTER of a row the variant caller rejected, annotated by '
            'Allelix only because --keep-filtered was set">'
        )
    return lines


def _declared_contig_id(raw_line: str) -> str | None:
    """Return the raw contig ID from a ``##contig`` declaration."""
    if not raw_line.startswith(_CONTIG_DECLARATION_PREFIX):
        return None
    remainder = raw_line[len(_CONTIG_DECLARATION_PREFIX) :]
    contig_id = remainder.split(",", 1)[0].split(">", 1)[0]
    return contig_id or None


def _with_source(info: str, token: str) -> str:
    """``info`` with the ``ALLELIX_SOURCE_ID`` token last, where there is one."""
    if not token:
        return info
    return token if info in ("", ".") else f"{info};{token}"


def _missing_contig_ids(input_path: Path) -> tuple[list[str], str | None]:
    """Return emitted contig IDs absent from the input header, and the file's source-ID state.

    The state is ``"v1"`` where the header declares ``ALLELIX_SOURCE_ID`` in
    version v1 only, ``"foreign"`` where it declares it otherwise or a record
    carries the key undeclared (no value is then written or trusted), else None.

    IDs are compared and returned exactly as written in the VCF. The
    parser-normalized chromosome name is appropriate for annotation lookup,
    but a synthesized declaration must match the raw CHROM column consumed
    by downstream VCF tools. Missing IDs retain first-data-line order for
    deterministic output.
    """
    declared: set[str] = set()
    emitted: list[str] = []
    seen_emitted: set[str] = set()
    body_started = False
    state: str | None = None
    carried = False

    with _open_vcf(input_path) as fin:
        for raw_line in fin:
            if not body_started:
                declared_id = _declared_contig_id(raw_line)
                if declared_id is not None:
                    declared.add(declared_id)
                if raw_line.startswith(f"##INFO=<ID={source_id.FIELD},"):
                    v1 = source_id.is_v1(raw_line)
                    state = "v1" if v1 and state != "foreign" else "foreign"
                if raw_line.startswith("#CHROM"):
                    body_started = True
                continue
            if not raw_line.strip() or raw_line.startswith("#"):
                continue
            contig_id = raw_line.split("\t", 1)[0]
            if contig_id and contig_id not in seen_emitted:
                emitted.append(contig_id)
                seen_emitted.add(contig_id)
            if not carried and source_id.FIELD in raw_line:
                cols = raw_line.split("\t", 8)
                carried = len(cols) > 7 and source_id.find(cols[7]) is not None

    if carried and state is None:
        state = "foreign"
    return [contig_id for contig_id in emitted if contig_id not in declared], state


def _restores_a_source_id(
    input_path: Path,
    sample_index: int | None,
    record_names: Mapping[tuple[int, str], str],
    keep_filtered: bool,
) -> bool:
    """Whether a record's ``ALLELIX_SOURCE_ID`` gives its input ID back (``_restored_source_id``).

    Read before the header is written, record by record as the writer numbers
    them, for the ``ALLELIX_ORIGINAL_ID`` declaration.
    """
    record_index = -1
    body = False
    with _open_vcf(input_path) as fin:
        for raw_line in fin:
            if not body:
                # the writer passes a data line before #CHROM through, unnumbered
                body = raw_line.startswith("#CHROM")
                continue
            line = raw_line.rstrip("\n").rstrip("\r")
            if not is_data_line(line):
                continue
            record_index += 1
            if source_id.FIELD not in line:
                continue
            cols = line.split("\t")
            if len(cols) < 8:
                continue
            found = source_id.find(cols[7])
            if found is None:
                continue
            if cols[6].strip() not in _UNFILTERED and not keep_filtered:
                continue
            alts = [] if cols[4] in ("", ".") else cols[4].split(",")
            restored = _restored_source_id(
                found, cols[2], alts, cols[8:], sample_index, record_index, record_names
            )
            if restored is not None:
                return True
    return False


def _sources_used(
    annotations_by_key: Mapping[_VariantKey, list[Annotation]],
) -> set[str]:
    """Collect the internal source keys that actually appear in the run.

    Primary sources (``clinvar``, ``gwas``, ``pharmgkb``, ``snpedia``)
    are added when at least one Annotation object's ``source`` matches.
    Enrichment sources (``gnomad``, ``alphamissense``, ``cadd``) are
    added when at least one Annotation carries the corresponding
    populated field (``allele_frequency``, ``am_pathogenicity`` /
    ``am_class``, ``cadd_phred``) — the pipeline mutates these fields
    on primary annotations rather than emitting new source-tagged
    Annotation objects, so source-string dispatch alone would miss
    them entirely. Unknown primary sources are silently skipped so a
    future annotator can land without breaking the writer.
    """
    used: set[str] = set()
    for anns in annotations_by_key.values():
        for a in anns:
            src = a.source.lower()
            if src in _PRIMARY_SOURCES:
                used.add(src)
            if a.allele_frequency is not None:
                used.add("gnomad")
            if a.am_pathogenicity is not None or a.am_class:
                used.add("alphamissense")
            if a.cadd_phred is not None:
                used.add("cadd")
    return used


# Output names that promise a compressed file. The annotated VCF is plain
# text, so such a name would hold bytes no gzip or BGZF reader accepts (2.7.0).
COMPRESSED_SUFFIXES = (".gz", ".bgz")


def refuse_compressed_name(output_path: Path) -> None:
    """Raise ``ValueError`` for a ``.gz`` or ``.bgz`` annotated-VCF name (any case)."""
    if output_path.suffix.lower() in COMPRESSED_SUFFIXES:
        msg = (
            f"Cannot write {output_path}: the annotated VCF is written uncompressed "
            f"(plain-text VCF), and a {output_path.suffix} name says it is gzip-compressed. "
            "Use a name ending in .vcf; compress it afterwards with bgzip if you need to."
        )
        raise ValueError(msg)


def render_vcf(
    *,
    input_path: Path,
    output_path: Path,
    build: str,
    annotators_used: list[tuple[str, str | None]],
    annotations_by_key: Mapping[_VariantKey, list[Annotation]],
    recovered_rsids: Mapping[_VariantKey, str] | None = None,
    run_date: datetime | None = None,
    keep_filtered: bool = False,
    build_source: str | None = None,
    skipped_sources: list[tuple[str, str]] | None = None,
    reference_rows: Mapping[RowKey, set[Locus]] | None = None,
    record_rows: Mapping[_VariantKey, set[int]] | None = None,
    record_recovered: Mapping[int, str] | None = None,
    input_method: str = "",
    reference_records: frozenset[int] | None = None,
    replace_existing: bool = True,
    reference_split: frozenset[tuple[Locus, str]] = frozenset(),
    csq: RecordCsq | None = None,
    csq_names: Mapping[tuple[int, str], str] | None = None,
    sample_index: int | None = None,
    csq_rejected: Mapping[tuple[int, str], str] | None = None,
) -> int:
    """Write an annotated VCF from ``input_path`` to ``output_path``.

    A name that appears at ``output_path`` while the VCF is written is never
    replaced. ``replace_existing`` False extends that to a name already there
    when the writer starts: ``--vcf-out`` checked for none at start-up, so one
    there now came from another program during the run (2.7.0). A file system
    without hard links refuses the write (``StagedOutput.publish``).

    Pass 2 of the two-pass architecture. ``annotations_by_key`` and
    ``recovered_rsids`` are produced by ``run_analysis`` when called
    with ``collect_vcf_write_inputs=True``; the writer treats them as
    opaque lookups keyed by ``(chrom, pos, ref, alt)`` where ``chrom``
    is the parser-normalized bare form (``22``, ``X``, ``MT``).

    Multi-allelic sites use ``Number=A`` semantics — each Allelix
    INFO field holds one comma-joined value per ALT in column order,
    empty slots render as ``.``. Symbolic alleles (``<NON_REF>`` etc.)
    skip annotation lookup and preserve their column position.

    Header behaviour: every input ``##`` and blank line passes through as
    UTF-8 text (stripping a leading UTF-8 BOM and replacing invalid UTF-8
    byte sequences with ``U+FFFD``), except the ``##INFO=<ID=ALLELIX_...``
    declarations and ``##ALLELIX_...`` provenance lines an earlier run
    wrote; those are replaced by the current run's. ``ALLELIX_*`` INFO
    tokens on data rows
    are removed the same way before the current result is stamped.
    If the input omitted declarations for contigs present in its
    own data rows, minimal ``##contig=<ID=...>`` declarations are synthesized
    using the raw CHROM spelling. Those lines, injected ``##INFO``
    declarations, and the provenance / attribution block are inserted
    immediately before ``#CHROM``. Sample columns and FORMAT fields pass
    through unchanged.

    A row the caller rejected (FILTER not ``PASS`` / ``.``) is
    never freshly stamped, unless ``keep_filtered`` is set;
    then it is stamped like any row and also carries ``ALLELIX_FILTER``.
    Old ``ALLELIX_*`` tokens are removed from rejected rows and reference
    blocks too, but those rows get no new findings.

    ``record_rows`` names, for each key, the records (numbered as
    ``is_data_line`` counts them) whose own call carries that allele; a
    key's findings and enrichment go on those records only, and a recovered
    rsID goes on the record whose call it was recovered for
    (``record_recovered``). None stamps every record at the key, as before
    2.5.2 (direct callers), with ``recovered_rsids`` by key.
    A ClinVar finding for the allele the reference itself carries goes in
    ``ALLELIX_CLINVAR_REF``, on a record whose call carries the reference
    allele (in ``record_rows`` at ``(chrom, pos, REF, REF)``; never without
    ``record_rows``) or an explicit reference record in ``reference_rows``;
    never in an ALT slot.

    With ``csq`` (2.8), every record with an ALT gets the gene effects of
    each ALT in VEP's ``CSQ`` form, whatever its genotype or FILTER, as VEP
    writes them. An earlier Allelix run's ``CSQ`` is replaced; a ``CSQ`` of
    another tool in the input is kept exactly, and ours is then written as
    ``ALLELIX_CSQ`` with the same Format. ``csq_names`` gives the rsID that
    names an ALT, by ``(record_index, ALT)``; otherwise a one-ALT record's
    rsID names it, and an ALT of a record with several is unnamed.

    Returns the number of data lines stamped with at least one Allelix
    INFO field (either an annotation source or ``ALLELIX_ORIGINAL_ID``).
    """
    from allelix.reports import UnwritableDestinationError, staged_output, validate_output_path

    refuse_compressed_name(output_path)
    validate_output_path(input_path, output_path, legacy_temp=False)
    if not replace_existing and os.path.lexists(output_path):
        # Refused before the VCF is written; the commit refuses it again
        # if the name is taken later.
        msg = (
            f"Cannot write {output_path}: another program created it during this run, "
            "and it is left as it is. Choose a different path."
        )
        raise UnwritableDestinationError(msg)
    if run_date is None:
        run_date = datetime.now(UTC)
    if recovered_rsids is None:
        recovered_rsids = {}

    sources_used = _sources_used(annotations_by_key)
    record_recovered = record_recovered or {}
    include_original_id = bool(record_recovered if record_rows is not None else recovered_rsids)
    include_clinvar_ref = any(
        a.source == "clinvar" and a.reference_carries_alt
        for anns in annotations_by_key.values()
        for a in anns
    )
    # Every existing ALLELIX_SOURCE_ID is copied byte for byte. Where the file's
    # key is another's (``"foreign"``) its declaration is kept and no value is
    # written; else ours is declared where the input does or an ID is rewritten.
    missing_contig_ids, source_state = _missing_contig_ids(input_path)
    if source_state == "v1" and not include_original_id:
        # a restored input ID keeps the display ID it replaces: declared when one is
        include_original_id = _restores_a_source_id(
            input_path, sample_index, csq_names or {}, keep_filtered
        )
    ours_declared, foreign_csq = _csq_declarations(input_path)
    csq_key = "ALLELIX_CSQ" if foreign_csq else "CSQ"
    csq_names = csq_names or {}
    csq_rejected = csq_rejected or {}

    stamped = 0
    header_written = False
    reference_rows = reference_rows or {}
    record_index = -1
    # Stamped data lines waiting for their CSQ, which is looked up a batch at a time.
    pending: list[tuple[str, str, bool, int]] = []
    last_locus: list[str] = []
    # Where the ``##ALLELIX_CSQ_STATS`` line starts in the output.
    stats_at: int | None = None

    with staged_output(output_path) as staged:
        with (
            _open_vcf(input_path) as fin,
            staged.open_text(encoding="utf-8", newline="\n") as fout,
        ):

            def flush() -> int:
                """Write the pending lines, with CSQ when asked; the number stamped."""
                if not pending:
                    return 0
                lines = [line for _, line, _, _ in pending]
                if csq is not None:
                    # Read from the record as written: a recovered rsID in the
                    # stamped ID column names only the ALT it was found for.
                    records = [
                        _csq_record(raw, index, csq_names, csq_rejected)
                        for raw, line, _, index in pending
                    ]
                    wanted = [(i, r) for i, r in enumerate(records) if r is not None]
                    values = csq.values([r for _, r in wanted])
                    for (i, _), value in zip(wanted, values, strict=True):
                        if value:
                            lines[i] = _with_info_token(lines[i], f"{csq_key}={value}")
                fout.writelines(lines)
                count = sum(row_stamped for _, _, row_stamped, _ in pending)
                pending.clear()
                return count

            for raw_line in fin:
                if not header_written and raw_line.startswith("##"):
                    # Drop what an earlier Allelix run wrote; it is re-emitted fresh.
                    if (
                        not raw_line.startswith(("##INFO=<ID=ALLELIX_", "##ALLELIX_"))
                        and not is_ours(raw_line, "CSQ")
                    ) or (
                        source_state == "foreign"
                        and raw_line.startswith(f"##INFO=<ID={source_id.FIELD},")
                    ):
                        fout.write(raw_line)
                    continue
                if not header_written and raw_line.startswith("#CHROM"):
                    for contig_id in missing_contig_ids:
                        fout.write(f"##contig=<ID={contig_id}>\n")
                    for h in _emit_info_declarations(
                        sources_used,
                        include_original_id=include_original_id,
                        keep_filtered=keep_filtered,
                        include_clinvar_ref=include_clinvar_ref,
                        include_source_id=source_state == "v1"
                        or (source_state is None and include_original_id),
                    ):
                        fout.write(h + "\n")
                    for h in _emit_provenance_lines(
                        build=build,
                        build_source=build_source,
                        annotators_used=annotators_used,
                        run_date=run_date,
                        skipped_sources=skipped_sources,
                        input_method=input_method,
                    ):
                        fout.write(h + "\n")
                    if csq is not None:
                        for h in csq_header_lines(csq_key, build, __version__):
                            fout.write(h + "\n")
                        # The counts are known only at the end: a fixed-width line
                        # now, written over in place once every record is read.
                        stats_at = fout.tell()
                        fout.write(csq.stats.header_line(_STATS_WIDTH) + "\n")
                    fout.write(raw_line)
                    header_written = True
                    continue
                if not header_written:
                    # Data line before #CHROM — malformed input, but the parser
                    # tolerates it and so do we. Pass through untouched.
                    fout.write(raw_line)
                    continue
                if not is_data_line(raw_line.rstrip("\n").rstrip("\r")):
                    stamped += flush()
                    fout.write(raw_line)
                    continue
                record_index += 1
                if not raw_line.strip():
                    stamped += flush()
                    fout.write(raw_line)
                    continue

                new_line, row_stamped = _stamp_data_line(
                    raw_line,
                    sample_index=sample_index,
                    sources_used=sources_used,
                    annotations_by_key=annotations_by_key,
                    recovered_rsids=recovered_rsids,
                    keep_filtered=keep_filtered,
                    reference_rows=reference_rows,
                    record_rows=record_rows,
                    record_index=record_index,
                    record_recovered=record_recovered,
                    reference_records=reference_records,
                    reference_split=reference_split,
                    strip_csq=ours_declared,
                    source_state=source_state,
                    record_names=csq_names,
                )
                # A batch ends only between positions, so the records at one
                # position are named together.
                locus = raw_line.split("\t", 2)[:2]
                if len(pending) >= _CSQ_BATCH and locus != last_locus:
                    stamped += flush()
                pending.append((raw_line, new_line, row_stamped, record_index))
                last_locus = locus
            stamped += flush()
            if csq is not None and stats_at is not None:
                end = fout.tell()
                fout.seek(stats_at)
                fout.write(csq.stats.header_line(_STATS_WIDTH) + "\n")
                fout.seek(end)

        # A name created while this was written is another program's: it is
        # never replaced (2.7.0). With ``replace_existing`` False (--vcf-out),
        # neither is one that appeared before writing began.
        staged.publish(replace_new=False, replace_existing=replace_existing)

    return stamped


def _called_real_alts(alts: list[str], tail: list[str], sample_index: int | None) -> set[int]:
    """The 1-based indices of the record's real ALTs (not symbolic, not ``*``) its call names.

    The call is the analysed sample's GT (``sample_index``; every sample
    where it is not known). Each index is read as the parser reads it: one
    Python cannot convert (``²``, or longer than its digit limit) names no
    allele, so it never raises.
    """
    if len(tail) < 2 or sample_index == -1:
        return set()
    fields = tail[0].split(":")
    if "GT" not in fields:
        return set()
    at = fields.index("GT")
    columns = tail[1:] if sample_index is None else tail[1 + sample_index : 2 + sample_index]
    out: set[int] = set()
    for sample in columns:
        values = sample.split(":")
        if at >= len(values):
            continue
        for allele in re.split(r"[/|]", values[at]):
            index = readable_int(allele) if allele.isdigit() else None
            if index is not None and 0 < index <= len(alts):
                alt = alts[index - 1]
                if not _is_symbolic(alt) and alt != "*":
                    out.add(index)
    return out


def _stamp_data_line(
    raw_line: str,
    *,
    sources_used: set[str],
    annotations_by_key: Mapping[_VariantKey, list[Annotation]],
    recovered_rsids: Mapping[_VariantKey, str],
    keep_filtered: bool = False,
    reference_rows: Mapping[RowKey, set[Locus]] | None = None,
    record_rows: Mapping[_VariantKey, set[int]] | None = None,
    record_index: int = -1,
    record_recovered: Mapping[int, str] | None = None,
    reference_records: frozenset[int] | None = None,
    reference_split: frozenset[tuple[Locus, str]] = frozenset(),
    strip_csq: bool = False,
    sample_index: int | None = None,
    source_state: str | None = None,
    record_names: Mapping[tuple[int, str], str] | None = None,
) -> tuple[str, bool]:
    """Rewrite one VCF data line with Allelix INFO fields.

    ``strip_csq``: the input's ``CSQ`` is an earlier Allelix run's, so its
    tokens are dropped with the ``ALLELIX_*`` ones. ``record_names``: each
    (record index, ALT)'s current name, for a record read from
    ``ALLELIX_SOURCE_ID``.

    Returns ``(new_line_with_trailing_newline, was_stamped)``. Malformed
    rows (< 8 columns or non-integer POS) pass through unchanged and
    are reported as unstamped rather than raising — the writer never
    fails a whole file on one bad row.
    """
    line = raw_line.rstrip("\n").rstrip("\r")
    cols = line.split("\t")
    if len(cols) < 8:
        return raw_line, False
    chrom, pos_s, id_col, ref, alt_col, qual, filt, info = cols[:8]
    tail = cols[8:]
    try:
        pos = int(pos_s)
    except ValueError:
        return raw_line, False
    # An existing ALLELIX_SOURCE_ID, readable or not, is kept byte for byte, last.
    found = source_id.find(info)
    kept_source = (
        ""
        if found is None
        else next(token for token in info.split(";") if token.partition("=")[0] == source_id.FIELD)
    )
    # Drop earlier Allelix tokens; other tokens keep their exact text.
    info = (
        ";".join(
            token
            for token in info.split(";")
            if not token.split("=", 1)[0].startswith("ALLELIX_")
            and not (strip_csq and token.split("=", 1)[0] == "CSQ")
        )
        or "."
    )
    cols[7] = _with_source(info, kept_source)
    cleaned_line = "\t".join(cols) + "\n"
    caller_rejected = filt.strip() not in _UNFILTERED
    if caller_rejected and not keep_filtered:
        # Never put Allelix INFO on a row the caller rejected: other tools
        # would read it as an Allelix-endorsed call.
        return cleaned_line, False

    alts = [] if alt_col in ("", ".") else alt_col.split(",")
    per_source: dict[str, list[str]] = {src: ["" for _ in alts] for src in sources_used}
    row_stamped = False
    original_id: str | None = None
    recovered: str | None = None

    # The pipeline builds ``annotations_by_key`` from ``Variant.chromosome``
    # which the parser has already run through ``normalize_chromosome``
    # (``chr22`` → ``22``, ``chrM`` → ``MT``, standard-name uppercase).
    # The raw input line still carries the file's original convention
    # (real-world GRCh38 VCFs from GATK / DeepVariant / DRAGEN routinely
    # use ``chr``-prefixed contigs), so key lookups must use the
    # normalized form or every annotation on a ``chr``-prefixed file
    # silently misses. Only the lookup key is normalized — the output
    # column preserves the user's convention unchanged.
    key_chrom = normalize_chromosome(chrom)

    def own(key: _VariantKey) -> bool:
        """Whether this record's own call carries ``key``'s allele (2.5.2)."""
        return record_rows is None or record_index in record_rows.get(key, ())

    def carries_reference(key: _VariantKey) -> bool:
        """Whether this record's own call carries REF: needs ``record_rows``."""
        return record_rows is not None and record_index in record_rows.get(key, ())

    def produced_here(annotation: Annotation) -> bool:
        """Whether this record's own call produced ``annotation`` (``record_index``).

        Carrying the allele makes a record eligible; it does not make another
        record's finding its own. A duplicate with another genotype, or a
        record the analysis rejected (ADR-0063), produced none.
        """
        return record_rows is None or annotation.record_index == record_index

    reference_value = _reference_value(
        cols,
        key_chrom,
        pos,
        ref,
        annotations_by_key,
        reference_rows or {},
        carries_reference,
        produced_here,
        reference_records,
        reference_split,
    )

    for i, alt in enumerate(alts):
        if _is_symbolic(alt):
            continue
        key: _VariantKey = (key_chrom, pos, ref.upper(), alt.upper())
        anns = [a for a in annotations_by_key.get(key, []) if produced_here(a)] if own(key) else []
        # Primary sources: source-dispatched, one Annotation → one INFO
        # value slot. Where a source has several rows at the variant (two
        # ClinVar conditions, say), the slot takes the row the report
        # lists first, so the VCF never shows a different classification
        # from the report.
        for a in sorted(anns, key=report_rank_key):
            primary = _format_primary(a)
            if primary is None:
                continue
            src, value = primary
            if src not in per_source or per_source[src][i]:
                continue
            per_source[src][i] = value
            row_stamped = True
        # Enrichment sources: single per-variant lookup, not per-Annotation.
        # gnomAD AF / AlphaMissense / CADD are mutated onto primary
        # Annotation objects by the pipeline's enrichment phase, so they
        # aren't source-dispatched — extract once from any annotation at
        # this key that carries the field populated.
        if anns:
            enrichment = _extract_enrichment(anns)
            for src, value in enrichment.items():
                if src in per_source:
                    per_source[src][i] = value
                    row_stamped = True
        # First recovered rsID at this row wins. In practice the pipeline
        # emits at most one recovered rsID per position, but the loop is
        # defensive against future callers that key per-ALT.
        if record_rows is None and recovered is None and key in recovered_rsids:
            recovered = recovered_rsids[key]
            original_id = id_col
    if record_rows is not None and record_index in (record_recovered or {}):
        recovered = (record_recovered or {})[record_index]
        original_id = id_col
    if "," in alt_col and len(_called_real_alts(alts, tail, sample_index)) != 1:
        # The call's rsID goes into the ID column of a record with exactly one
        # called real ALT, the others uncalled, symbolic (``<NON_REF>``,
        # ``<*>``) or ``*``, as a gVCF writes a variant. A record calling
        # several real ALTs keeps its ID as written: their per-ALT names are
        # in CSQ and ALLELIX_CLINVAR.
        recovered = original_id = None

    # the input ID came from ALLELIX_SOURCE_ID: the ID column is the current
    # result, the current name where there is one (recovered, or the display
    # ID where it is a called ALT's name now), else that ID, and the display
    # ID it replaces is kept as ALLELIX_ORIGINAL_ID
    restored = (
        _restored_source_id(found, id_col, alts, tail, sample_index, record_index, record_names)
        if recovered is None and found is not None and source_state == "v1"
        else None
    )
    if restored is not None:
        original_id = id_col
    allelix_info = _build_info_field(per_source)
    if reference_value:
        ref_frag = f"{_CLINVAR_REF_FIELD}={reference_value}"
        allelix_info = f"{allelix_info};{ref_frag}" if allelix_info else ref_frag
        row_stamped = True
    if (recovered is not None or restored is not None) and original_id is not None:
        orig_frag = f"{_ORIGINAL_ID_FIELD}={_sanitize_info_value(original_id)}"
        allelix_info = f"{allelix_info};{orig_frag}" if allelix_info else orig_frag
    if allelix_info and caller_rejected:
        allelix_info += f";{_FILTER_FIELD}={_sanitize_info_value(filt.strip())}"

    if allelix_info:
        info = allelix_info if info in ("", ".") else f"{info};{allelix_info}"

    new_id = recovered if recovered is not None else id_col
    if restored is not None:
        new_id = restored
    if not kept_source and new_id != id_col and source_state != "foreign":
        # The record's ID column as its input wrote it, for every later pass.
        kept_source = f"{source_id.FIELD}={source_id.encode(id_col)}"
    info = _with_source(info, kept_source)
    new_cols = [chrom, pos_s, new_id, ref, alt_col, qual, filt, info, *tail]
    return "\t".join(new_cols) + "\n", (
        row_stamped or recovered is not None or restored is not None
    )


def _restored_source_id(
    found: str,
    id_col: str,
    alts: list[str],
    tail: list[str],
    sample_index: int | None,
    record_index: int,
    record_names: Mapping[tuple[int, str], str] | None,
) -> str | None:
    """The input ID a record's ``ALLELIX_SOURCE_ID`` gives back to its ID column, else None.

    The display ID stays where it is the current name of one of the record's
    called real ALTs (all of them, where none is called), and where no current
    name is known for any of them (no names were passed for the record: its
    naming is unknown, not empty); otherwise, where it differs from the
    decoded input ID, that ID is written back.
    """
    decoded = source_id.decode(found)
    if decoded is None or decoded == id_col:
        return None
    called = _called_real_alts(alts, tail, sample_index)
    real = [
        a
        for i, a in enumerate(alts, 1)
        if (i in called or not called) and not _is_symbolic(a) and a != "*"
    ]
    known = [
        record_names[(record_index, a.upper())]
        for a in real
        if record_names is not None and (record_index, a.upper()) in record_names
    ]
    if not known:
        return None
    return None if id_col in known else decoded


def _split_off(
    cols: list[str],
    ref: str,
    locus: Locus,
    annotation: Annotation,
    reference_split: frozenset[tuple[Locus, str]],
) -> bool:
    """Whether this record's own rsID had its own call at ``locus``, not ``annotation``'s."""
    if not reference_split or len(ref) != 1:
        return False
    record_id = _canonical_rsid(cols[2])
    return (locus, record_id) in reference_split and record_id != annotation.rsid


def _rebuilt_from(annotation: Annotation, reference_records: frozenset[int] | None) -> bool:
    """Whether ``annotation`` came from a reference call rebuilt from explicit records.

    A ``reference_rows`` record is stamped only with such a finding: a call
    carrying REF at the same site produced its finding itself, and an
    explicit hom-ref record beside it gave no call (2.6.1).
    """
    return reference_records is None or annotation.record_index in reference_records


def _reference_value(
    cols: list[str],
    key_chrom: str,
    pos: int,
    ref: str,
    annotations_by_key: Mapping[_VariantKey, list[Annotation]],
    reference_rows: Mapping[RowKey, set[Locus]],
    carries_reference: Callable[[_VariantKey], bool],
    produced_here: Callable[[Annotation], bool],
    reference_records: frozenset[int] | None = None,
    reference_split: frozenset[tuple[Locus, str]] = frozenset(),
) -> str:
    """The ``ALLELIX_CLINVAR_REF`` value of one record, or "".

    The highest-ranked ClinVar finding for an allele the reference itself
    carries, from a call read off this record: a call carrying REF (het,
    half call; keyed ``(chrom, pos, REF, REF)``), or an explicit reference
    record the analysis used (``reference_rows``), at the base of REF that
    covers the finding's position. A single-base explicit record whose own
    rsID had a reference call of its own there (``reference_split``: ClinVar
    places that rsID only elsewhere) is not stamped with the site rsID's
    finding (ADR-0051, ADR-0062).
    """
    # Each candidate locus says whether a finding there must come from this
    # record's own call (a call carrying REF), or from the explicit reference
    # record the analysis used (``reference_rows``, ADR-0059 and ADR-0062).
    loci: list[tuple[Locus, str, bool]] = []
    upper = ref.upper()
    if len(upper) == 1 and carries_reference((key_chrom, pos, upper, upper)):
        loci.append(((key_chrom, pos), upper, True))
    # A reference block spans many positions: never stamped (ADR-0059).
    block = _info_end(cols) is not None and _reference_block_alts(cols[4])
    for locus in () if block else reference_rows.get(reference_row_key(cols), ()):
        offset = locus[1] - pos
        if 0 <= offset < len(upper):
            loci.append((locus, upper[offset], False))
    candidates = [
        annotation
        for locus, base, own_call in loci
        for annotation in annotations_by_key.get((*locus, base, base), [])
        if (
            produced_here(annotation)
            if own_call
            else _rebuilt_from(annotation, reference_records)
            and not _split_off(cols, upper, locus, annotation, reference_split)
        )
        and annotation.source == "clinvar"
        and annotation.reference_carries_alt
        and annotation.locus == locus
        and annotation.locus_ref == base
    ]
    for annotation in sorted(candidates, key=report_rank_key):
        primary = _format_primary(annotation)
        if primary is not None:
            return primary[1]
    return ""


# Records looked up together for their CSQ (one query per source per batch).
_CSQ_BATCH = 2000
# Digits of each ``##ALLELIX_CSQ_STATS`` count: the line keeps one width, so it
# is written over in place.
_STATS_WIDTH = 12


def _csq_declarations(input_path: Path) -> tuple[bool, bool]:
    """Whether the input's ``CSQ`` is an earlier Allelix run's, and whether it is another tool's.

    A ``CSQ`` is Allelix's only where the header declares it so. One the header
    does not declare at all, but that a data line's INFO carries, is another
    tool's: Allelix then writes its own as ``ALLELIX_CSQ`` and keeps that one
    exactly, as for a declared one. The data lines are read only when the
    header declares no ``CSQ``, and only until the first one that carries it.
    """
    ours = foreign = False
    with _open_vcf(input_path) as fin:
        for raw_line in fin:
            if raw_line.startswith("##"):
                if raw_line.startswith("##INFO=<ID=CSQ,"):
                    if is_ours(raw_line, "CSQ"):
                        ours = True
                    else:
                        foreign = True
                continue
            if ours or foreign:
                break
            if raw_line.startswith("#") or "CSQ=" not in raw_line:
                continue
            cols = raw_line.split("\t", 8)
            if len(cols) > 7 and any(t.startswith("CSQ=") for t in cols[7].split(";")):
                foreign = True
                break
    return ours, foreign


def _with_info_token(line: str, token: str) -> str:
    """``line`` with ``token`` added at the end of its INFO column."""
    body = line.rstrip("\n").rstrip("\r")
    cols = body.split("\t")
    if len(cols) < 8:
        return line
    cols[7] = token if cols[7] in ("", ".") else f"{cols[7]};{token}"
    return "\t".join(cols) + "\n"


def _csq_record(
    line: str,
    record_index: int,
    names: Mapping[tuple[int, str], str],
    rejected: Mapping[tuple[int, str], str] | None = None,
) -> CsqRecord | None:
    """A data line, as written, as the CSQ writer reads it; None for a malformed or ALT-less one.

    An ALT is named by the analysis's binding for it (``names``), else by
    the record's one written rsID, else (None) by ClinVar's row for it; the
    CSQ writer then applies ClinVar's own rule (a name ClinVar holds at the
    locus yields to ClinVar's rsID for the ALT). None of that depends on the
    call: CSQ describes the ALT, as VEP does.
    """
    cols = line.rstrip("\n").rstrip("\r").split("\t")
    if len(cols) < 8:
        return None
    chrom, pos_s, id_col, ref, alt_col = cols[:5]
    try:
        pos = int(pos_s)
    except ValueError:
        return None
    alts = tuple(alt_col.split(",")) if alt_col not in ("", ".") else ()
    if not alts:
        return None
    # An ALT the analysis named takes that name; any other (an uncalled or
    # filtered record's) is named by the CSQ writer through the same chain.
    alt_names = tuple(names.get((record_index, alt.upper())) for alt in alts)
    rejected = rejected or {}
    return CsqRecord(
        normalize_chromosome(chrom),
        pos,
        ref,
        alts,
        alt_names,
        raw_chrom=chrom,
        id_column=id_col,
        rejected=tuple(rejected.get((record_index, alt.upper()), "") for alt in alts),
        index=record_index,
    )
