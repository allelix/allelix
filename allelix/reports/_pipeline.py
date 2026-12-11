# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Shared analysis pipeline used by `analyze`.

The CLI builds an `AnalysisResult` once and hands it to a renderer
(terminal, JSON, HTML). Renderers never query the database or re-iterate
the parser — they receive a fully-populated value object.

ADR-0044: the build is decided once, before any annotation, from the
evidence the file carries (``decide_file_build``). Parsers report the
build the file states, if any; the pipeline sets each variant's `build`
to the decided build before annotators see it, or stops.
"""

from __future__ import annotations

import contextlib
import copy
import logging
import math
import re
import threading
from array import array
from bisect import bisect_left
from dataclasses import dataclass, field, replace
from itertools import chain
from pathlib import Path
from typing import TYPE_CHECKING, TypedDict, cast

from allelix.annotators._placement import PlacementStats, place_stream
from allelix.annotators._resolution import resolve_batch
from allelix.annotators.base import variant_locus
from allelix.attribution import (
    Placements,
    attributed_rsids,
    build_placements,
    placement_index,
    site_names,
)
from allelix.databases.manager import is_pathogenic_aggregate
from allelix.models import (
    DEFAULT_BUILD,
    DI_ALLELES,
    HALF_CALL_CODE,
    HEMIZYGOUS_DELETION,
    HOMOZYGOUS,
    NO_CALL_MARKER,
    Variant,
    diploid_label,
    display_genotype,
    report_rank_key,
)
from allelix.parsers._helpers import is_rsid, normalize_chromosome, normalize_rsid
from allelix.parsers.base import ArrayInputStats
from allelix.parsers.split_site import Outcome, rsid_views, source_reads
from allelix.parsers.vcf import _listed_rsids as vcf_listed_rsids
from allelix.reports import display_filename, is_imputed
from allelix.reports._sources import ReportWarning
from allelix.reports.association_text import STRAND_CHECKED_SOURCES
from allelix.reports.clinvar_text import (
    PATHOGENIC_SIGNIFICANCES,
    common_allele_count,
    scored_down_count,
    scored_down_variants,
)
from allelix.utils.allele import trim_allele_pair
from allelix.utils.build_detect import (
    BUILD_GRCH36,
    BUILD_GRCH37,
    BUILD_GRCH38,
    KIND_ARRAY,
    KIND_VCF,
    NO_SEEDS,
    RCRS_LENGTH,
    SOURCE_OVERRIDE,
    SOURCE_RSID_PLACEMENT,
    BuildDecision,
    BuildDecisionError,
    BuildDetectionResult,
    NoPositionsError,
    check_late_seeds,
    contig_length_verdict,
    decide_build,
    decide_placement_build,
    detect_build,
    known_snp_seed,
    needs_late_seeds,
    normalize_build_label,
)
from allelix.utils.numbers import readable_int
from allelix.utils.plausibility import (
    DEFAULT_THRESHOLDS,
    GNOMAD_NOT_RUN,
    MULTI_HOMOZYGOUS_PLP_THRESHOLD,
    NO_ALLELE,
    NO_FREQUENCY,
    NOT_ASSESSED,
    PlausibilityThresholds,
    classify,
)
from allelix.utils.plausibility import HALF_CALL as REASON_HALF_CALL

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence

    from allelix.annotators.alphamissense import AlphaMissenseAnnotator
    from allelix.annotators.base import Annotator
    from allelix.annotators.cadd import CaddAnnotator
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.annotators.transcripts import TranscriptAnnotator
    from allelix.consequence.csq import RecordCsq
    from allelix.consequence.report import ConsequenceSummary
    from allelix.models import Annotation
    from allelix.parsers.base import GenotypeMetadata, GenotypeParser
    from allelix.parsers.split_site import SplitSite
    from allelix.parsers.vcf import (
        Locus,
        LocusState,
        ReferenceCall,
        ReferenceTargetCall,
        SplitSiteWithheld,
        VcfParser,
        VcfQualityStats,
    )
    from allelix.reports._sources import SourceRecord
    from allelix.reports.high_value import UncheckedCall
    from allelix.reports.vcf import VcfWriteInputs


# How many variants to accumulate before flushing to each annotator's
# batch_annotate. Each annotator further chunks internally for SQL
# parameter limits, so this is a Python-side batch boundary, not an
# SQL limit. 5000 keeps memory bounded at ~1.5 MB per pipeline buffer
# while letting the annotators' IN clauses run in batches of several
# hundred. Tuneable; the pipeline is correct at any size including 1.
_BATCH_SIZE = 5000


@dataclass
class BuildDiagnostics:
    """How the run's genome build was decided (ADR-0044).

    `effective_build` is the build used for annotation. `source` is one of
    ``allelix.utils.build_detect.BUILD_SOURCES``. `file_label` is the build
    the file states (None when it states none). `detected_build`,
    `matched_count`, `inspected_count` and `position_confident` describe the
    known-SNP evidence (from the whole-file pre-scan, or from the annotation
    pass when contig lengths decided). `lengths_status` / `lengths_detail`
    describe a VCF's contig lengths (None for other inputs).
    `label_overridden` is True when confident position evidence replaced a
    label the file stated; `tentative_grch36` marks the ADR-0025 fail-safe;
    `mt_skipped` counts MT records left out because chrM is declared with
    the hg19 length, or (`mt_ucsc_name`) because on GRCh37 a record names
    the mitochondrion chrM or M and that name is not declared with the rCRS
    length.
    """

    effective_build: str
    source: str
    file_label: str | None
    detected_build: str | None
    matched_count: int
    inspected_count: int
    position_confident: bool
    lengths_status: str | None = None
    lengths_detail: str | None = None
    label_overridden: bool = False
    tentative_grch36: bool = False
    mt_skipped: int = 0
    tied_builds: tuple[str, ...] = ()
    tied_votes: int = 0
    mt_ucsc_name: bool = False

    @property
    def inconclusive(self) -> bool:
        """True when the known-SNP positions tied and the build is one of the tied builds."""
        return bool(self.tied_builds) and not self.override

    @property
    def override(self) -> bool:
        """True when ``--build`` forced the build."""
        return self.source == SOURCE_OVERRIDE

    @property
    def mismatch(self) -> bool:
        """True when position evidence replaced the build the file states."""
        return self.label_overridden

    @classmethod
    def from_decision(
        cls,
        decision: BuildDecision,
        seeds: BuildDetectionResult | None = None,
        mt_skipped: int = 0,
        ucsc_mito_dropped: int = 0,
    ) -> BuildDiagnostics:
        """Diagnostics for ``decision``; ``seeds`` replaces its seed evidence when given.

        ``ucsc_mito_dropped`` counts the MT records the VCF parser left out by
        their UCSC name (``chrM``, ``M``); they join ``mt_skipped``.
        """
        evidence = decision.seeds if seeds is None else seeds
        lengths = decision.lengths
        return cls(
            effective_build=decision.build,
            source=decision.source,
            file_label=decision.file_label,
            detected_build=evidence.build,
            matched_count=evidence.matched,
            inspected_count=evidence.inspected,
            position_confident=evidence.is_confident,
            lengths_status=None if lengths is None else lengths.status,
            lengths_detail=None if lengths is None else lengths.detail,
            label_overridden=decision.label_overridden,
            tentative_grch36=decision.tentative_grch36,
            mt_skipped=mt_skipped + ucsc_mito_dropped,
            tied_builds=evidence.tied,
            tied_votes=evidence.tied_votes,
            mt_ucsc_name=ucsc_mito_dropped > 0,
        )

    def evidence(self) -> dict[str, object]:
        """JSON-ready evidence record (``input.build_evidence``)."""
        return {
            "file_label": self.file_label,
            "contig_lengths": self.lengths_status,
            "contig_lengths_detail": self.lengths_detail,
            "seeds_build": self.detected_build,
            "seeds_matched": self.matched_count,
            "seeds_inspected": self.inspected_count,
            "seeds_confident": self.position_confident,
            "label_overridden": self.label_overridden,
            "mt_records_skipped": self.mt_skipped,
            "seeds_tied": list(self.tied_builds),
        }


# Panel coverage states (ADR-0051), in report order. Each requested rsID is in
# exactly one.
PANEL_ANNOTATED = "annotated"
PANEL_TYPED_NO_ANNOTATION = "typed_no_annotation"
PANEL_NO_CALL = "no_call"
PANEL_NOT_ON_CHIP = "not_on_chip"
PANEL_STATES = (PANEL_ANNOTATED, PANEL_TYPED_NO_ANNOTATION, PANEL_NO_CALL, PANEL_NOT_ON_CHIP)
_PANEL_STATE_LABELS = {
    PANEL_ANNOTATED: "annotated",
    PANEL_TYPED_NO_ANNOTATION: "typed (no annotation)",
    PANEL_NO_CALL: "no call",
    PANEL_NOT_ON_CHIP: "not on chip",
}


def is_vcf_parser(parser_name: str) -> bool:
    """True when the input was read as a VCF or gVCF (it has no chip)."""
    return parser_name.lower() in {"vcf", "gvcf", "vcf parser"}


def panel_state_label(state: str, *, vcf: bool) -> str:
    """A panel state for display; ``not_on_chip`` is "not in file" for VCF input."""
    if vcf and state == PANEL_NOT_ON_CHIP:
        return "not in file"
    return _PANEL_STATE_LABELS[state]


def panel_reason_label(reason: str | None) -> str:
    """Plain-language explanation of an unusable explicit VCF panel record."""
    return {
        "no_call": "Caller no-call",
        "filtered": "Caller FILTER or sample FT rejected",
        "low_gq_call": "Low genotype quality or zero depth",
        "low_gq_block": "Low or missing genotype quality or zero depth",
        "spanning_deletion": "Spanning deletion not assessed",
        "symbolic_allele": "Symbolic allele not assessed",
        "excluded_mt": "MT excluded by existing build eligibility",
        "excluded_ucsc_mito": "UCSC mitochondrial reference excluded",
        "unusable_record": "No usable sample genotype",
        "reference_block_or_symbolic": "Reference block or symbolic record not assessed",
    }.get(reason or "", reason or "")


def gene_tokens(value: str, *, source: str = "") -> frozenset[str]:
    """Exact symbols in list fields; spaced GWAS flanking/interaction separators only."""
    separator = r"[;,]|\s+-\s+|\s+[xX]\s+" if source == "gwas" else r"[;,]"
    return frozenset(
        token.strip().upper() for token in re.split(separator, value) if token.strip()
    )


class PanelVariant(TypedDict):
    """One requested panel rsID and its state."""

    rsid: str
    gene: str | None
    state: str
    genotype: str | None
    annotation_count: int
    reason: str | None


class PanelCoverage(TypedDict):
    """Shape returned by AnalysisResult.panel_coverage().

    Same shape lands in the JSON report under ``panel_coverage`` and
    drives the HTML and terminal panel coverage. ``counts`` has one entry
    per state in ``PANEL_STATES``, and they sum to ``requested``.
    """

    requested: int
    counts: dict[str, int]
    variants: list[PanelVariant]


@dataclass
class AnalysisResult:
    """Everything a renderer needs to produce a report."""

    file_path: Path
    parser_name: str
    parser_display_name: str
    sample_id: str
    build: str
    total_variants: int
    skipped_count: int
    annotators_used: list[tuple[str, str | None]]
    annotations: list[Annotation] = field(default_factory=list)
    build_diagnostics: BuildDiagnostics | None = None
    hv_variants: list[Variant] = field(default_factory=list)
    # Array D/I calls at rsIDs ClinVar classifies Pathogenic or Likely
    # pathogenic: rsID -> (the call as written, ClinVar's gene). They are
    # never matched; the report names them as not checked.
    di_calls_at_plp: dict[str, tuple[str, str]] = field(default_factory=dict)
    # other calls the run could not check (unplaced rsID-list rows,
    # identity locus conflicts, foreign-allele calls, D/I calls at vendor
    # probes), before the high-value / P/LP filter of ``unchecked_sites``.
    unchecked_calls: list[UncheckedCall] = field(default_factory=list)
    # when --filter-file supplies a rsid panel, the pipeline
    # records which panel rsIDs the input file actually carries so
    # reporters can surface coverage (state 2: genotyped but no
    # annotations; state 3: not on the user's chip). Both None when
    # no panel was supplied — that path is the default analyze run
    # with no behavior change.
    panel_rsids: frozenset[str] | None = None
    genotyped_panel_rsids: frozenset[str] | None = None
    panel_annotated_rsids: frozenset[str] | None = None
    # Per-rsID genotype as the reports display it, collected only for a
    # supplied panel. VCF observations also include explicit reference
    # calls omitted from annotation. None on the default analyze path.
    panel_genotypes: dict[str, str] | None = None
    # Panel rsIDs whose call in the input is a no-call (either allele
    # missing), or an explicit VCF record rejected by quality/eligibility.
    # None when no panel was supplied.
    no_call_panel_rsids: frozenset[str] | None = None
    # Bounded, explicit VCF rejection/exclusion reasons; arrays keep their existing calls.
    panel_reasons: dict[str, str] | None = None
    # variants reaching the annotator phase with ref=None.
    # Used by the CLI to surface the strand-aware-matching-inactive
    # info line once per run for array inputs.
    no_ref_variant_count: int = 0
    # variants reaching the annotator phase whose rsID isn't
    # an "rs..." string (variant-caller VCFs emit ID=. — see the rsID-less resolution step).
    # Used by the CLI to surface the GRCh38 rsID-less undercount
    # warning until the dbSNP resolution lands.
    rsidless_variant_count: int = 0
    # pipeline-produced inputs for the annotated VCF writer.
    # Populated only when ``run_analysis`` is called with
    # ``collect_vcf_write_inputs=True`` — the ``--vcf-out`` code path.
    # None on every other analyze run (zero memory / CPU overhead on the
    # default path). Consumed by ``allelix.reports.vcf.render_vcf``.
    vcf_write_inputs: VcfWriteInputs | None = None
    # 2.8: the gene map used for the findings' gene effects and what it
    # could not read (``input.consequence``); None when the transcript
    # caches for the build are not ready.
    consequence_summary: ConsequenceSummary | None = None
    # what the VCF quality gate did (caller-filtered rows skipped or
    # kept, low-GQ calls turned into no-calls). None for non-VCF input.
    vcf_quality: VcfQualityStats | None = None
    # Passing allele-specific VCF hom-ref observations (chrom, pos, ref, alt)
    # colliding with emitted annotations, used to clear contradicted phase.
    hom_ref_alleles: frozenset[tuple[str, int, str, str]] = frozenset()
    # ADR-0051: what the parse of an array file saw, and the array calls
    # Calls on unplaced or unknown contigs (0, GL..., KI..., chrUn_...); rsID-bearing
    # calls still reach rsID-keyed annotators without a canonical locus (JSON v19).
    unplaced_contig_calls: int = 0
    # ClinVar can never match at an aggregate-P/LP site
    # (``i_probes_at_plp_loci``, ``di_calls_at_plp_rsids``). None for VCF
    # input; ``probe_classes`` is also None when ClinVar did not run.
    array_quality: ArrayInputStats | None = None
    probe_classes: dict[str, int] | None = None
    # What placement did with a file that has no positions (its rsIDs
    # placed from the identity table, ADR-0069). None for files with positions.
    placement: PlacementStats | None = None
    # How the input's genotypes were produced, when the file declares it
    # (GenotypeMetadata ``method``, e.g. "low-pass-wgs-imputed" for
    # MyHeritage low-pass WGS). Empty when not declared.
    input_method: str = ""
    # per high-value rsID, what a VCF says at its position on the
    # effective build: (called | reference | no_call, reason). A gVCF
    # position no record covers is (no_call, no_coverage). Absent rsIDs
    # are unknown (plain VCF, or no placement). None for non-VCF input.
    high_value_vcf_states: dict[str, LocusState] | None = None
    # ADR-0045 disclosure: ClinVar Pathogenic / Likely pathogenic rows
    # scored down to ClinVar's own view of the variant, and ClinVar
    # rows not shown because their classification has no score.
    clinvar_scored_down: int = 0
    # The variants behind ``clinvar_scored_down``, named with their
    # submitter split (``scored_down_variants``); from the unfiltered rows.
    clinvar_scored_down_variants: list[Annotation] = field(default_factory=list)
    clinvar_unrecognised: int = 0
    # ADR-0052 disclosure: zero-star ClinVar P/LP rows on a common allele,
    # scored below the default floor.
    clinvar_common_allele: int = 0
    # Per strand-checked source that ran (GWAS, SNPedia), what was
    # not assessed because its strand was not settled, by reason. GWAS
    # counts association rows, SNPedia counts sites.
    strand_abstentions: dict[str, dict[str, int]] = field(default_factory=dict)
    # Every registered source with its part in the run (used,
    # ready_not_used, or skipped with a reason), and report-level
    # warnings. Set by the CLI after the run; the renderers only read
    # them.
    sources: list[SourceRecord] = field(default_factory=list)
    report_warnings: list[ReportWarning] = field(default_factory=list)

    def panel_coverage(
        self, filtered_annotations: list[Annotation] | None = None
    ) -> PanelCoverage | None:
        """Every requested panel rsID in one of four states (ADR-0051).

        - ``annotated``: at least one shown annotation. It wins over a
          no-call, so a half call with a finding is annotated.
        - ``typed_no_annotation``: in the input and called, nothing shown.
        - ``no_call``: present but unusable (missing, rejected or excluded).
        - ``not_on_chip``: not in the input ("not in file" for VCF input,
          where an absent rsID may be reference at that position).

        "Shown" is ``filtered_annotations`` when the renderer passes its
        post-filter list, so an rsID whose annotations are all below the
        display floor is ``typed_no_annotation``, not annotated. Without
        it, ``panel_annotated_rsids`` (every annotation of the run) does.

        Returns None when no panel was supplied.
        """
        if self.panel_rsids is None:
            return None
        panel_rsids = self.panel_rsids
        genotyped = self.genotyped_panel_rsids or frozenset()
        no_calls = self.no_call_panel_rsids or frozenset()
        genotypes = self.panel_genotypes or {}
        if filtered_annotations is not None:
            shown = [a for a in filtered_annotations if a.rsid in panel_rsids]
            annotated = frozenset(a.rsid for a in shown)
        else:
            annotated = self.panel_annotated_rsids or frozenset()
            shown = [a for a in self.annotations if a.rsid in annotated]
        by_rsid: dict[str, list[Annotation]] = {}
        for a in shown:
            by_rsid.setdefault(a.rsid, []).append(a)
        variants: list[PanelVariant] = []
        for rsid in panel_rsids:
            hits = by_rsid.get(rsid, [])
            if rsid in annotated:
                state = PANEL_ANNOTATED
            elif rsid not in genotyped:
                state = PANEL_NOT_ON_CHIP
            elif rsid in no_calls:
                state = PANEL_NO_CALL
            else:
                state = PANEL_TYPED_NO_ANNOTATION
            variants.append(
                {
                    "rsid": rsid,
                    "gene": next((a.gene for a in hits if a.gene), None),
                    "state": state,
                    "genotype": genotypes.get(rsid) if rsid in genotyped else None,
                    "annotation_count": len(hits),
                    "reason": (self.panel_reasons or {}).get(rsid),
                }
            )
        variants.sort(key=lambda v: (PANEL_STATES.index(v["state"]), v["rsid"]))
        counts = dict.fromkeys(PANEL_STATES, 0)
        for v in variants:
            counts[v["state"]] += 1
        return {"requested": len(panel_rsids), "counts": counts, "variants": variants}

    def filter(
        self,
        *,
        min_magnitude: float = 0.0,
        category: str | None = None,
        genes: Iterable[str] | None = None,
        rsids: Iterable[str] | None = None,
        source_min_magnitudes: dict[str, float] | None = None,
    ) -> list[Annotation]:
        """Apply the standard filters and return a sorted list of annotations.

        Filters are independent and combine with AND. Sort is by magnitude
        descending, then rsid ascending (stable, deterministic).

        `source_min_magnitudes` sets the floor for specific sources
        (e.g. ``{"gwas": 9.0, "snpedia": 2.0}``). GWAS rows must meet the
        larger of it and ``min_magnitude`` (ADR-0024); must-include GWAS
        rsIDs are exempt from the GWAS floor and meet ``min_magnitude``.
        For other sources the entry IS the floor: it can raise OR lower
        the global ``min_magnitude``. Sources without an entry use the
        global floor.

        `genes` and `rsids` combine with OR: when either is provided, an
        annotation passes if it matches the gene set OR the rsid set.
        Empty collections (vs None) mean "match nothing" — an empty
        filter file produces an empty report.
        """
        # Materialize once so generator queries work across all source fields.
        gene_queries = tuple(genes) if genes is not None else None
        gene_sets: dict[str, set[str]] = {}
        rsid_set = {r.lower() for r in rsids} if rsids is not None else None
        out: list[Annotation] = []
        for a in self.annotations:
            floor = min_magnitude
            if source_min_magnitudes and a.source in source_min_magnitudes:
                source_floor = source_min_magnitudes[a.source]
                if a.source != "gwas":
                    floor = source_floor
                elif not a.is_must_include:
                    floor = max(min_magnitude, source_floor)
            if a.magnitude < floor:
                continue
            if category is not None and a.category != category:
                continue
            if gene_queries is not None or rsid_set is not None:
                gene_match = False
                if gene_queries is not None:
                    if a.source not in gene_sets:
                        gene_sets[a.source] = {
                            token
                            for query in gene_queries
                            for token in gene_tokens(query, source=a.source)
                        }
                    gene_match = bool(
                        gene_sets[a.source] & gene_tokens(a.gene or "", source=a.source)
                    )
                rsid_match = rsid_set is not None and a.rsid.lower() in rsid_set
                if not gene_match and not rsid_match:
                    continue
            out.append(a)
        out.sort(key=report_rank_key)
        return out


# ADR-0035: GWAS rollup reads trait / phecode / p_value from structured
# Annotation fields instead of regex-parsing the rendered ``description``
# prose. The prose helpers ``_gwas_base_trait`` and ``_gwas_p_value`` and the
# ``_PHECODE_DELIM`` shared-delimiter constant (the v2.0.1 suppress-half) are
# gone; rollup keys directly off ``a.trait``, ``a.phecode`` and ``a.p_value``,
# and ``_gwas_phecode_parent`` below takes the structured ``a.phecode``. The
# MTAG suffix is part of the catalog's trait, so it is read from ``a.trait``
# (``_gwas_mtag_base``) in any case and spacing.


def _gwas_mtag_base(trait: str) -> str | None:
    """The trait without a trailing ``(MTAG)``, or None when it has none.

    Case and the spacing around and inside the parentheses do not matter
    (``"X (mtag)"``, ``"X( MTAG )"``); ``(MTAG)`` inside the trait is not a
    suffix.
    """
    text = trait.rstrip()
    if not text.endswith(")"):
        return None
    start = text.rfind("(")
    if start < 0 or text[start + 1 : -1].strip().lower() != "mtag":
        return None
    return text[:start].rstrip()


def _gwas_twin_key(a: Annotation, trait: str) -> tuple[str, str, str | frozenset[str]]:
    """An MTAG row and its plain twin share rsID, trait, and allele identity.

    On resolved biallelic sites (``gwas_biallelic_alleles`` populated by
    ``GWASCatalogAnnotator``), opposite-allele rows for the same trait on a
    heterozygote share the unordered allele pair so MTAG twins roll up cleanly
    (ADR-0074). Multi-allelic sites and standalone annotations key on ``a.alt``.
    """
    allele_key: str | frozenset[str] = (
        a.gwas_biallelic_alleles if a.gwas_biallelic_alleles else a.alt
    )
    return (a.rsid, " ".join(trait.lower().split()), allele_key)


def _gwas_phecode_parent(phecode: str) -> str | None:
    """Return the integer parent of a structured PheCode (e.g., ``"411.4"`` → ``"411"``).

    Returns None when no PheCode is set or the prefix isn't an integer.
    """
    if not phecode:
        return None
    parent = phecode.split(".", 1)[0]
    return parent if parent.isdigit() else None


def rollup_gwas_duplicates(annotations: list[Annotation]) -> list[Annotation]:
    """Collapse GWAS MTAG twins and PheCode parent/child hierarchies.

    Operates on the filtered annotation list (the output of
    AnalysisResult.filter). Non-GWAS rows pass through untouched.
    Must-include rows are never dropped.

    See ADR-0024 'MTAG and PheCode rollup' for rules.
    """
    survivors: list[Annotation] = []
    gwas_rows: list[Annotation] = []
    for a in annotations:
        (gwas_rows if a.source == "gwas" else survivors).append(a)

    if not gwas_rows:
        return annotations

    mtag_base = {id(a): _gwas_mtag_base(a.trait) for a in gwas_rows}
    plain_keys = {_gwas_twin_key(a, a.trait) for a in gwas_rows if mtag_base[id(a)] is None}
    after_mtag = []
    for a in gwas_rows:
        base = mtag_base[id(a)]
        if a.is_must_include or base is None or _gwas_twin_key(a, base) not in plain_keys:
            after_mtag.append(a)

    by_parent: dict[tuple[str, str, str | frozenset[str]], list[Annotation]] = {}
    no_phecode: list[Annotation] = []
    for a in after_mtag:
        parent = _gwas_phecode_parent(a.phecode)
        if parent is None or a.is_must_include:
            no_phecode.append(a)
        else:
            allele_key: str | frozenset[str] = (
                a.gwas_biallelic_alleles if a.gwas_biallelic_alleles else a.alt
            )
            by_parent.setdefault((a.rsid, parent, allele_key), []).append(a)
    for group in by_parent.values():
        winner = min(group, key=_gwas_significance_rank)
        no_phecode.append(winner)

    survivors.extend(no_phecode)
    survivors.sort(key=report_rank_key)
    return survivors


def _gwas_significance_rank(ann: Annotation) -> tuple[int, float]:
    """Lower tuple sorts first (most significant GWAS row wins PheCode rollup).

    Ranks in ``-log10(p)`` space via ``pvalue_mlog`` when present so extreme
    hits (``< 1e-308``) never tie at IEEE-754 ``0.0``; falls back to
    ``p_value`` when ``pvalue_mlog`` is absent.
    """
    if ann.pvalue_mlog is not None and math.isfinite(ann.pvalue_mlog):
        return (0, -ann.pvalue_mlog)
    if ann.p_value is not None and math.isfinite(ann.p_value) and ann.p_value > 0:
        return (0, math.log10(ann.p_value))
    return (1, 0.0)


_IDENTITY_BUILDS: frozenset[str] = frozenset({BUILD_GRCH37, BUILD_GRCH38})

EnrichmentKey = tuple[str, int, str, str]
# ``RsidIdentityAnnotator.placements``: each rsID's identity rows.
IdentityRows = dict[str, list[tuple[str, int, str, str, int, str, str]]]


def watch_high_value(
    parser: GenotypeParser,
    hv_set: set[str],
    identity: RsidIdentityAnnotator | None,
    extra_loci: set[Locus] | None = None,
    *,
    rows: bool = False,
) -> IdentityRows | None:
    """Ask a VCF parser to record what the file says at high-value sites.

    Every identity placement of each rsID is watched, on both builds (the
    effective build is not known until streaming ends); rsIDs are watched
    directly as well, and so are ``extra_loci`` (ClinVar's reference-carried
    sites). ``rows`` keeps the reference records for the annotated VCF
    (``VcfParser.watch``). Returns the high-value rsIDs' identity rows
    (``RsidIdentityAnnotator.placements``), or None when there is no
    high-value list or the input is not a VCF.
    """
    from allelix.parsers.vcf import VcfParser

    if not isinstance(parser, VcfParser) or not (hv_set or extra_loci):
        return None
    placements: IdentityRows = {}
    if hv_set and identity is not None and identity.is_ready():
        placements = identity.placements(hv_set)
    loci = {
        locus
        for rsid_rows in placements.values()
        for chrom, pos37, _r37, _a37, pos38, _r38, _a38 in rsid_rows
        for locus in ((chrom, pos37), (chrom, pos38))
    } | (extra_loci or set())
    parser.watch(loci, hv_set, rows=rows)
    return placements if hv_set else None


# Sources that read a homozygous-reference genotype from a chip call, and so
# from an explicit VCF reference call (ADR-0064).
_REFERENCE_CALL_SOURCES = frozenset({"gwas", "pharmgkb", "snpedia"})


# An rsID's placement on the build: the rsID, and its minimal REF/ALT pairs
# (ADR-0047) at the watched position.
_Target = tuple[str, frozenset[tuple[int, str, str]]]


@dataclass
class _TargetIndex:
    """The sources' targets on the build, held compactly while the file streams (ADR-0064).

    ``sites``: each chromosome's sorted watched positions (a target's
    trimmed first base). ``rsids``: the sources' rsID numbers, sorted.
    ``shifted``: a trimmed site whose identity row is written elsewhere
    (a padded row), with the written positions. A target's alleles are
    read from the identity table only where a reference record was kept.
    """

    sites: dict[str, array[int]] = field(default_factory=dict)
    rsids: array[int] = field(default_factory=lambda: array("q"))
    shifted: dict[Locus, set[int]] = field(default_factory=dict)
    block_sites: dict[str, array[int]] = field(default_factory=dict)
    block_rsids: array[int] = field(default_factory=lambda: array("q"))


def _rsid_number(rsid: str) -> int | None:
    """An ASCII rsID's number, or None (non-ASCII or overlong digits give none)."""
    if len(rsid) <= 2 or rsid[0] != "r" or rsid[1] != "s":
        return None
    digits = rsid[2:]
    if not (digits.isascii() and digits.isdigit()):
        return None
    return int(digits) if len(digits) <= 18 else readable_int(digits)


def _sorted_unique(values: array[int]) -> array[int]:
    out: array[int] = array("q")
    for value in sorted(values):
        if not out or out[-1] != value:
            out.append(value)
    return out


def _target_pairs(
    pos: int, ref: str | None, alt: str | None
) -> dict[int, set[tuple[int, str, str]]]:
    """An identity row's trimmed REF/ALT pairs by site (no left-alignment); empty when unusable."""
    ref = (ref or "").upper()
    if not pos or not ref or not set(ref) <= _BASES:
        return {}
    alts = [a for a in (alt or "").upper().split(",") if a and set(a) <= _BASES]
    if len(ref) == 1 and all(len(a) == 1 for a in alts):
        # Single-base changes, the common row: each pair is already trimmed.
        pairs = [(pos, ref, a) for a in alts if a != ref]
    else:
        pairs = [trim_allele_pair(pos, ref, a) for a in alts if a != ref]
    if not pairs:
        if len(ref) != 1:
            return {}
        pairs = [(pos, ref, "")]
    by_site: dict[int, set[tuple[int, str, str]]] = {}
    for pair in pairs:
        by_site.setdefault(pair[0], set()).add(pair)
    return by_site


def _reference_targets(
    sources: list[Annotator],
    identity: RsidIdentityAnnotator | None,
    build: str,
    *,
    rc_sites: Mapping[Locus, tuple[str, str, bool]] | None = None,
    skip_mt: bool = False,
) -> _TargetIndex | None:
    """The sources' rsIDs, and the sites of their placements on ``build`` (ADR-0064, ADR-0075).

    Each identity row's REF/ALT pairs are trimmed (no left-alignment) and
    watched at their position for explicit ``0/0`` calls. Ref-actionable SNV
    sites (matching REF or its complement) plus ClinVar reference-carried SNV
    loci are additionally indexed in compact ``block_sites`` integer arrays for
    gVCF reference-block coverage. None when neither sources nor ``rc_sites``
    name any targets.
    """
    from allelix.annotators.base import REF_BASE_BIT

    numbers: array[int] = array("q")
    for source in sources:
        for rsid in source.reference_call_rsids():
            number = _rsid_number(rsid)
            if number is not None:
                numbers.append(number)
    rc_snv_sites: list[Locus] = []
    if rc_sites:
        for (chrom, pos), (allele, _rsid, normal_allele) in rc_sites.items():
            norm = normalize_chromosome(chrom)
            if (
                not normal_allele
                and len(allele) == 1
                and allele in _BASES
                and not (skip_mt and norm == "MT")
            ):
                rc_snv_sites.append((norm, pos))
    if not numbers and not rc_snv_sites:
        return None
    rsids_arr = _sorted_unique(numbers) if numbers else array("q")
    del numbers
    # Store 4-bit REF base masks in a compact 1-byte-per-rsID array (~0.5 MB
    # for ~500k rsIDs) instead of a Python dict[int, int] (~22 MB peak RSS).
    n_rsids = len(rsids_arr)
    block_masks = bytearray(n_rsids)
    has_block_masks = False
    if n_rsids:
        last_m_rsid = ""
        last_m_idx = -1
        for source in sources:
            for rsid, mask in source.reference_block_allele_masks():
                if not mask:
                    continue
                if rsid == last_m_rsid:
                    idx = last_m_idx
                else:
                    last_m_rsid = rsid
                    number = _rsid_number(rsid)
                    if number is None:
                        last_m_idx = idx = -1
                        continue
                    at_m = bisect_left(rsids_arr, number)
                    idx = at_m if (at_m < n_rsids and rsids_arr[at_m] == number) else -1
                    last_m_idx = idx
                if idx >= 0:
                    block_masks[idx] |= mask
                    has_block_masks = True
    index = _TargetIndex(rsids=rsids_arr, block_rsids=array("q"))
    block_sites: dict[str, array[int]] = {}
    for norm, pos in rc_snv_sites:
        at_b = block_sites.get(norm)
        if at_b is None:
            at_b = block_sites[norm] = array("q")
        at_b.append(pos)
    non_snv = bytearray(n_rsids)
    # Compact parallel arrays avoid millions of transient Python tuples during build.
    cand_pos: dict[str, array[int]] = {}
    cand_ridx: dict[str, array[int]] = {}
    if n_rsids and identity is not None and build in _IDENTITY_BUILDS and identity.is_ready():
        sites: dict[str, array[int]] = {}
        names: dict[str, str] = {}
        rsid_stream = (f"rs{number}" for number in index.rsids)
        if hasattr(identity, "iter_build_placements_with_rsid"):
            placement_stream = identity.iter_build_placements_with_rsid(rsid_stream, build)
        else:
            placement_stream = (
                (
                    row_rsid,
                    chrom,
                    *((pos37, ref37, alt37) if build == BUILD_GRCH37 else (pos38, ref38, alt38)),
                )
                for row_rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 in (
                    identity.iter_placements(rsid_stream)
                )
            )
        bases = _BASES
        base_bit = REF_BASE_BIT
        last_p_rsid = ""
        last_p_idx = -1
        for row_rsid, chrom, pos, ref, alt in placement_stream:
            if has_block_masks:
                if row_rsid == last_p_rsid:
                    ridx = last_p_idx
                else:
                    last_p_rsid = row_rsid
                    rnum = _rsid_number(row_rsid)
                    if rnum is not None:
                        at_idx = bisect_left(rsids_arr, rnum)
                        ridx = at_idx if (at_idx < n_rsids and rsids_arr[at_idx] == rnum) else -1
                    else:
                        ridx = -1
                    last_p_idx = ridx
            else:
                ridx = -1
            if (
                pos
                and ref
                and alt
                and len(ref) == 1
                and len(alt) == 1
                and ref in bases
                and alt in bases
            ):
                if alt == ref:
                    # Build-swapped single-base self-pair: keep rsID eligible as SNV.
                    continue
                name = names.get(chrom)
                if name is None:
                    name = names[chrom] = normalize_chromosome(chrom)
                at = sites.get(name)
                if at is None:
                    at = sites[name] = array("q")
                at.append(pos)
                if (
                    ridx >= 0
                    and not non_snv[ridx]
                    and not (skip_mt and name == "MT")
                    and (block_masks[ridx] & base_bit[ref])
                ):
                    cp = cand_pos.get(name)
                    if cp is None:
                        cp = cand_pos[name] = array("q")
                        cand_ridx[name] = array("I")
                    cp.append(pos)
                    cand_ridx[name].append(ridx)
                continue
            if pos and ridx >= 0:
                # Non-SNV (indel/MNV) placement on this build disqualifies this rsID
                # from gVCF reference-block inference (ADR-0075).
                non_snv[ridx] = 1
                block_masks[ridx] = 0
            by_site = _target_pairs(pos, ref, alt)
            if not by_site:
                continue
            name = names.get(chrom)
            if name is None:
                name = names[chrom] = normalize_chromosome(chrom)
            at = sites.get(name)
            if at is None:
                at = sites[name] = array("q")
            for site in by_site:
                at.append(site)
                if site != pos:
                    index.shifted.setdefault((name, site), set()).add(pos)
        index.sites = {chrom: _sorted_unique(at) for chrom, at in sites.items()}
    block_rsids_arr = array("q")
    if has_block_masks:
        for idx, mask in enumerate(block_masks):
            if mask and not non_snv[idx]:
                block_rsids_arr.append(rsids_arr[idx])
    index.block_rsids = block_rsids_arr
    for name, cp in cand_pos.items():
        cr = cand_ridx[name]
        at_b = block_sites.get(name)
        for pos, ridx in zip(cp, cr, strict=True):
            if non_snv[ridx]:
                continue
            if at_b is None:
                at_b = block_sites[name] = array("q")
            at_b.append(pos)
    del block_masks, non_snv, cand_pos, cand_ridx
    if block_sites:
        index.block_sites = {chrom: _sorted_unique(at) for chrom, at in block_sites.items()}
    return index


def _has_number(numbers: array[int], number: int | None) -> bool:
    if number is None:
        return False
    at = bisect_left(numbers, number)
    return at < len(numbers) and numbers[at] == number


def _targets_at(
    index: _TargetIndex, identity: RsidIdentityAnnotator | None, build: str, loci: set[Locus]
) -> dict[Locus, list[_Target]]:
    """The targets at these watched loci, from the identity table: ``locus -> [(rsid, pairs)]``."""
    if not loci or identity is None or not identity.is_ready():
        return {}
    query = set(loci)
    for locus in loci:
        query.update((locus[0], pos) for pos in index.shifted.get(locus, ()))
    targets: dict[Locus, list[_Target]] = {}
    for (chrom, pos), rows in identity.alleles_at_loci(build, query).items():
        for ref, alt, rsid in rows:
            if not _has_number(index.rsids, _rsid_number(rsid)):
                continue
            for site, found in _target_pairs(pos, ref, alt).items():
                if (chrom, site) not in loci:
                    continue
                place = targets.setdefault((chrom, site), [])
                target = (rsid, frozenset(found))
                if target not in place:
                    place.append(target)
    return targets


def _not_base_rsids(
    identity: RsidIdentityAnnotator | None, rsids: set[str], build: str
) -> set[str]:
    """The rsIDs among these that the table places as any variant but a single-base change."""
    if not rsids or identity is None or build not in _IDENTITY_BUILDS or not identity.is_ready():
        return set()
    out: set[str] = set()
    for rsid, rows in identity.placements(rsids).items():
        for _chrom, pos37, ref37, alt37, pos38, ref38, alt38 in rows:
            pos, ref, alt = (
                (pos37, ref37, alt37) if build == BUILD_GRCH37 else (pos38, ref38, alt38)
            )
            for found in _target_pairs(pos, ref, alt).values():
                if not all(_is_base_change(pair) for pair in found):
                    out.add(rsid)
    return out


def _is_base_change(pair: tuple[int, str, str]) -> bool:
    return len(pair[1]) == 1 and len(pair[2]) <= 1


def _describes(call: ReferenceTargetCall, target: _Target) -> tuple[int, str, str] | None:
    """The target pair a reference call's record is evidence for, or None (ADR-0064).

    A single-base change (``G>A``) is read from any record with that
    reference base there. Any other target (an insertion, a deletion, an
    MNV) only from a record with one ALT whose trimmed pair is the
    target's (ADR-0047; no left-alignment): a record describing another
    variant at the position says nothing about this one.
    """
    record_pos, record_ref, record_alts = call.record
    exact: set[tuple[int, str, str]] = set()
    for alt in record_alts:
        if alt and alt != "." and set(alt) <= _BASES and set(record_ref) <= _BASES:
            exact.add(trim_allele_pair(record_pos, record_ref, alt))
    for pair in sorted(target[1]):
        if _is_base_change(pair):
            if pair[1] == call.base:
                return pair
        elif pair in exact:
            return pair
    return None


_BLOCK_RESOLVE_BATCH = 4096


def _snv_placements_from_rows(
    rows: Mapping[str, Iterable[tuple[str, int, str, str, int, str, str]]],
    wanted: frozenset[str],
    build: str,
) -> Placements:
    """Placements for rsIDs whose every non-zero row on ``build`` is a single-base SNV."""
    if not wanted or build not in _IDENTITY_BUILDS:
        return {}
    grch37 = build == BUILD_GRCH37
    out: Placements = {}
    for rsid in wanted:
        rsid_rows = rows.get(rsid)
        if not rsid_rows:
            continue
        snv_places: set[tuple[str, int, str]] = set()
        has_non_snv = False
        for chrom, pos37, ref37, alt37, pos38, ref38, alt38 in rsid_rows:
            pos, ref, alt = (pos37, ref37, alt37) if grch37 else (pos38, ref38, alt38)
            if not pos:
                continue
            ref_u = ref.upper()
            alts = [a.upper() for a in alt.split(",") if a]
            if len(ref_u) != 1 or ref_u not in _BASES:
                has_non_snv = True
                break
            # Ignore single-base identity self-pairs (ref == alt) emitted for
            # build-swapped SNVs while disqualifying the rsID on any indel/MNV ALT.
            non_self = [a for a in alts if a != ref_u]
            if any(len(a) != 1 or a not in _BASES for a in non_self):
                has_non_snv = True
                break
            if non_self:
                snv_places.add((chrom, pos, ref_u))
        if snv_places and not has_non_snv:
            out[rsid] = frozenset(snv_places)
    return out


def _iter_gvcf_block_hits(
    parser: VcfParser,
) -> Iterator[tuple[str, int, str | None, bool]]:
    """Stream unpacked ``(chrom, pos, anchor_base, haploid)`` hits from ``parser``."""
    from allelix.parsers.vcf import _CODE_ANCHOR

    for chrom, packed_arr in parser.gvcf_block_hits.items():
        for packed in packed_arr:
            pos = packed >> 4
            acode = (packed >> 1) & 7
            anchor = _CODE_ANCHOR[acode] if acode < len(_CODE_ANCHOR) else None
            yield (chrom, pos, anchor, bool(packed & 1))
    yield from parser.gvcf_block_hits_wide


def _foreign_explicit_loci(
    identity: RsidIdentityAnnotator | None, rsids: set[str], build: str
) -> dict[str, set[Locus]]:
    """Each rsID's single-base ``(chrom, pos)`` loci on ``build`` from ``identity``."""
    if not rsids or identity is None or build not in _IDENTITY_BUILDS or not identity.is_ready():
        return {}
    out: dict[str, set[Locus]] = {}
    for rsid, rows in identity.placements(rsids).items():
        places = _base_placements(rows, build)
        if places:
            out[rsid] = places
    return out


def _is_foreign_reference_record(
    call: ReferenceTargetCall, foreign_loci: Mapping[str, set[Locus]]
) -> bool:
    """True when ``call.rsid`` is placed on the build outside ``call``'s represented positions."""
    from allelix.parsers.vcf import record_positions

    id_loci = foreign_loci.get(call.rsid)
    if not id_loci:
        return False
    chrom = call.locus[0]
    rec_pos, rec_ref, rec_alts = call.record
    if rec_pos > 0 and rec_ref:
        valid_positions = {rec_pos} | set(record_positions(rec_pos, rec_ref, ",".join(rec_alts)))
    else:
        valid_positions = {call.locus[1]}
    return not any(pchrom == chrom and ppos in valid_positions for pchrom, ppos in id_loci)


def _reference_target_variants(
    calls: list[ReferenceTargetCall],
    targets: dict[Locus, list[_Target]],
    rsids: array[int],
    build: str,
    *,
    skip: set[tuple[str, Locus]],
    blocked: set[Locus],
    skip_mt: bool,
    not_base: set[str],
    foreign_loci: Mapping[str, set[Locus]] | None = None,
    conflict_loci_out: set[Locus] | None = None,
) -> list[Variant]:
    """REF/REF calls for source rsIDs where a confident reference record sits (ADR-0064, ADR-0075).

    Both single-base and padded explicit ``0/0`` records carrying a written
    rsID placed elsewhere on ``build`` emit a conflict-bound call so ADR-0063
    rejects them as ``identity_locus_conflict`` and records their locus in
    ``conflict_loci_out`` so neither site placement nor unnamed siblings
    rescue them.
    """
    out: list[Variant] = []
    seen = set(skip)
    foreign_map = foreign_loci or {}
    foreign_conflict_loci: set[Locus] = set()
    foreign_emitted: set[tuple[str, int]] = set()
    for c in calls:
        chrom, _pos = c.locus
        if skip_mt and chrom == "MT":
            continue
        if c.rsid and c.locus not in blocked and _is_foreign_reference_record(c, foreign_map):
            foreign_conflict_loci.add(c.locus)
    if conflict_loci_out is not None:
        conflict_loci_out.update(foreign_conflict_loci)
    for c in calls:
        chrom, pos = c.locus
        if skip_mt and chrom == "MT":
            continue
        placed = targets.get(c.locus, ())
        here = [t for t in placed if not c.rsid or t[0] == c.rsid]
        found: list[tuple[str, tuple[int, str, str] | None]] = []
        if c.rsid and not here and _is_foreign_reference_record(c, foreign_map):
            if c.locus in blocked or (c.rsid, c.record_index) in foreign_emitted:
                continue
            foreign_emitted.add((c.rsid, c.record_index))
            variant = Variant(
                c.rsid,
                chrom,
                pos,
                c.base,
                c.base,
                build=build,
                ref=c.base,
                ref_from_input=True,
                haploid=c.haploid,
            )
            variant.record_index = c.record_index
            out.append(variant)
            continue
        if not c.rsid and c.locus in foreign_conflict_loci:
            # Never rescue a foreign-named explicit 0/0 record via an unnamed sibling.
            continue
        if c.rsid and c.own_site and not here:
            # Not placed here: the record's name decides and identity checks
            # it, unless the rsID is another kind of variant (``not_base``).
            if _has_number(rsids, _rsid_number(c.rsid)) and c.rsid not in not_base:
                found.append((c.rsid, None))
        else:
            for target in here:
                pair = _describes(c, target)
                if pair is not None:
                    found.append((target[0], pair))
        for rsid, pair in found:
            if (rsid, c.locus) in seen:
                continue
            if pair is None or _is_base_change(pair):
                if c.locus in blocked:
                    continue
                at, ref = pos, c.base
            else:
                span = range(pair[0], pair[0] + len(pair[1]))
                if any((chrom, site) in blocked for site in span):
                    continue
                at, ref = pair[0], pair[1]
            seen.add((rsid, c.locus))
            variant = Variant(
                rsid,
                chrom,
                at,
                ref,
                ref,
                build=build,
                ref=ref,
                ref_from_input=True,
                haploid=c.haploid,
            )
            variant.record_index = c.record_index
            out.append(variant)
    return out


def reference_carried_calls(
    stats: VcfQualityStats | None,
    sites: dict[Locus, tuple[str, str, bool]],
    build: str,
    identity: RsidIdentityAnnotator | None = None,
    clinvar_loci: Callable[[set[str]], dict[str, set[Locus]]] | None = None,
    *,
    block_loci_out: set[Locus] | None = None,
    foreign_loci_blocked: set[Locus] | None = None,
    conflict_loci_out: set[Locus] | None = None,
    foreign_conflict_variants_out: list[Variant] | None = None,
    split_keys_out: set[tuple[Locus, str, tuple[int, ...]]] | None = None,
) -> list[Variant]:
    """Hom-ref calls at ClinVar's reference-carried sites, as that homozygous genotype.

    At a site where ``build``'s reference carries a ClinVar row's allele (T
    at F5 rs6025 on GRCh37; the normal G at CASP12 rs497116), a ``0/0`` call
    or a reference block that passes the GQ gate is homozygous for it, which
    no record states. Block-derived calls require effective-build SNV identity
    evidence and anchor cross-checking (ADR-0075); explicit ``0/0`` calls keep
    their independent validation path. Each becomes a REF/REF call for the
    annotators, under the site's rsID, except an explicit record naming an rsID
    ClinVar (``clinvar_loci``) or identity places only at other positions: its
    call keeps that rsID, so ClinVar's placement guard and the identity check
    judge it as they judge the record's other calls (ADR-0051). Sets the two
    counts on ``stats``: the calls made (ClinVar may still withhold one), and
    on a plain VCF the variant sites (not normal-allele ones) no record covers:
    a homozygous carrier cannot be told from no coverage there.
    """
    from allelix.parsers.vcf import REFERENCE

    if stats is None or not sites:
        return []
    calls: list[Variant] = []
    unseen = 0
    unseen_rsids: list[str] = []
    id_ready = identity is not None and build in _IDENTITY_BUILDS and identity.is_ready()
    identity_rows = (
        identity.alleles_at_loci(build, set(sites)) if id_ready and identity is not None else {}
    )
    block_rc_rsids = {
        sites[locus][1]
        for locus in sites
        if any(s.from_block for s in stats.reference_calls.get(locus, ()))
    }
    block_rc_snv_places = (
        _snv_placements_from_rows(
            identity.placements(block_rc_rsids), frozenset(block_rc_rsids), build
        )
        if id_ready and block_rc_rsids and identity is not None
        else {}
    )
    named = {
        source.rsid
        for locus in sites
        for source in stats.reference_calls.get(locus, ())
        if source.rsid and source.rsid != sites[locus][1]
    }
    named_loci = clinvar_loci(named) if clinvar_loci is not None and named else {}
    id_named_loci = _foreign_explicit_loci(identity, named, build) if named else {}

    def _is_foreign_id(source: ReferenceCall, chrom_: str, pos_: int) -> bool:
        if source.from_block or not source.rsid:
            return False
        id_loci = id_named_loci.get(source.rsid)
        if not id_loci:
            return False
        valid_positions = source.represented_positions or (pos_,)
        return not any((chrom_, p) in id_loci for p in valid_positions)

    for (chrom, pos), (allele, rsid, normal_allele) in sorted(sites.items()):
        state = stats.locus_states.get((chrom, pos))
        non_block_state = stats.non_block_states.get((chrom, pos))
        all_sources = stats.reference_calls.get((chrom, pos))
        if (non_block_state is None or non_block_state[0] == REFERENCE) and all_sources:
            matching = []
            matching_count = 0
            rows_here = identity_rows.get((chrom, pos), [])
            known_refs = {
                ref.upper()
                for ref, _alt, _placed_rsid in rows_here
                if len(ref) == 1 and ref.upper() in "ACGT"
            }
            target_snv_refs: set[str] = set()
            target_has_non_snv = False
            for ref, alt, placed_rsid in rows_here:
                if placed_rsid != rsid:
                    continue
                ref_u = ref.upper()
                alt_u = alt.upper()
                if len(ref_u) == 1 and len(alt_u) == 1 and ref_u in _BASES and alt_u in _BASES:
                    if alt_u != ref_u:
                        target_snv_refs.add(ref_u)
                else:
                    target_has_non_snv = True
            conflict = len(known_refs | {allele}) > 1
            mismatched_foreign: list[ReferenceCall] = []
            for source, count in all_sources.items():
                if source.from_block:
                    if not id_ready:
                        # ADR-0075: abstain on gVCF blocks without effective-build identity.
                        continue
                    if conflict:
                        stats.reference_source_conflicts += count
                        continue
                    if (
                        len(target_snv_refs) != 1
                        or target_has_non_snv
                        or (chrom, pos, allele) not in block_rc_snv_places.get(rsid, ())
                    ):
                        # ADR-0075: require unambiguous SNV-only identity for the target rsID.
                        continue
                    if source.ref is not None and source.ref != allele:
                        stats.clinvar_ref_mismatches += count
                        continue
                    matching.append(source)
                    matching_count += count
                elif conflict:
                    stats.reference_source_conflicts += count
                elif source.ref is not None and source.ref != allele:
                    stats.clinvar_ref_mismatches += count
                    if _is_foreign_id(source, chrom, pos):
                        mismatched_foreign.append(source)
                else:
                    matching.append(source)
                    matching_count += count
            has_foreign_identity = (
                foreign_loci_blocked is not None and (chrom, pos) in foreign_loci_blocked
            ) or any(_is_foreign_id(source, chrom, pos) for source in all_sources)
            if has_foreign_identity and conflict_loci_out is not None:
                conflict_loci_out.add((chrom, pos))
            if foreign_conflict_variants_out is not None and mismatched_foreign:
                seen_mismatch_rsids = {s.rsid for s in matching if s.rsid}
                for msource in mismatched_foreign:
                    if msource.rsid in seen_mismatch_rsids:
                        continue
                    seen_mismatch_rsids.add(msource.rsid)
                    mbase = msource.ref or allele
                    mcall = Variant(
                        msource.rsid,
                        chrom,
                        pos,
                        mbase,
                        mbase,
                        build=build,
                        ref=mbase,
                        ref_from_input=True,
                        haploid=msource.haploid,
                    )
                    mcall.record_index = stats.reference_record_index.get(((chrom, pos), msource))
                    foreign_conflict_variants_out.append(mcall)
            if not matching:
                continue
            if len({source.haploid for source in matching}) > 1:
                stats.reference_ploidy_conflicts += matching_count
                continue
            # One call per rsID the records stand for: the site's, or a named
            # rsID ClinVar or the identity table places only elsewhere, kept for its guard.
            by_rsid: dict[str, list[ReferenceCall]] = {}
            for source in matching:
                loci = named_loci.get(source.rsid)
                valid_positions = source.represented_positions or (pos,)
                clinvar_foreign = bool(
                    loci and not any((chrom, p) in loci for p in valid_positions)
                )
                if _is_foreign_id(source, chrom, pos) or clinvar_foreign:
                    owner = source.rsid
                elif has_foreign_identity and not source.rsid:
                    # Unnamed sibling or block cannot rescue a foreign-named explicit 0/0 record.
                    continue
                else:
                    owner = rsid
                by_rsid.setdefault(owner, []).append(source)
            for owner, sources in by_rsid.items():
                if split_keys_out is not None and owner != rsid:
                    for src in sources:
                        split_keys_out.add(
                            ((chrom, pos), owner, src.represented_positions or (pos,))
                        )
                call = Variant(
                    owner,
                    chrom,
                    pos,
                    allele,
                    allele,
                    build=build,
                    ref=allele,
                    ref_from_input=any(source.ref is not None for source in sources),
                    haploid=sources[0].haploid,
                )
                # An explicit record's call keeps that record (ADR-0062).
                numbers = [
                    stats.reference_record_index[key]
                    for key in (((chrom, pos), source) for source in sources)
                    if key in stats.reference_record_index
                ]
                call.record_index = min(numbers) if numbers else None
                if (
                    block_loci_out is not None
                    and call.record_index is None
                    and any(source.from_block for source in sources)
                ):
                    block_loci_out.add((chrom, pos))
                calls.append(call)
        elif state is None and not stats.is_gvcf and not normal_allele:
            unseen += 1
            unseen_rsids.append(rsid)
    stats.reference_carried_calls = len(calls)
    stats.reference_carried_not_in_file = unseen
    stats.reference_carried_not_in_file_rsids = unseen_rsids
    return calls


def high_value_states(
    stats: VcfQualityStats | None,
    placements: IdentityRows | None,
    hv_set: set[str],
    build: str,
    split_sites: Sequence[SplitSite] = (),
) -> dict[str, LocusState] | None:
    """Each high-value rsID's state on the effective build, from the watch results.

    Attribution follows ``allelix.attribution`` (2.5.2): for an rsID the
    identity table places on ``build``, the explicit records starting at
    one of its placements with that placement's REF count, whatever their
    ID or ALT, and so do reference blocks covering a placement (a position
    state, as before). A record carrying the rsID's ID elsewhere does not.
    For an rsID with no placement, the records carrying its ID count. The
    stronger state wins. On a gVCF, a placed rsID that no record covers is
    a no-call (``no_coverage``). On a plain VCF it is unknown and left out.

    At a placement where a split site stands (``split_sites``), the state is
    the site's decision, not its raw records': a full call is called,
    and half calls alone are a no-call (``split_site_half_call``), since each
    allele was assessed alone. A withheld site keeps its records' state; it
    is named in ``high_value_unchecked`` instead. A full call elsewhere at the
    placement still wins (``scan_no_calls``).
    """
    from allelix.attribution import build_placements
    from allelix.parsers.vcf import NO_CALL, REASON_NO_COVERAGE, REFERENCE, strongest_state

    if stats is None or placements is None:
        return None
    on_build = build_placements(placements, build)
    decided = _split_site_states(split_sites)
    states: dict[str, LocusState] = {}
    for rsid in hv_set:
        places = on_build.get(rsid)
        state: LocusState | None
        if places:
            state = None
            for chrom, pos, ref in places:
                locus = (chrom, pos)
                site_state = decided.get((chrom, pos, ref.upper()))
                if site_state is not None:
                    state = strongest_state(state, site_state)
                    continue
                start_state = stats.start_states.get(locus, {}).get(ref)
                candidate: LocusState | None
                if start_state is not None:
                    candidate = start_state
                else:
                    candidate = stats.block_states.get(locus)
                    if (
                        candidate is not None
                        and candidate[0] == REFERENCE
                        and locus not in stats.block_interior_loci
                        and locus in stats.block_anchor_refs
                        and ref.upper() not in stats.block_anchor_refs[locus]
                    ):
                        # A reference block starting exactly on the watched site
                        # with a contradicting or non-ACGT anchor base abstains.
                        candidate = None
                deleted_state = stats.deleted_block_loci.get(locus)
                if (
                    candidate is not None
                    and candidate[0] == REFERENCE
                    and deleted_state is not None
                ):
                    place_state: LocusState | None = deleted_state
                else:
                    place_state = candidate
                state = strongest_state(state, place_state)
            if state is None and stats.is_gvcf:
                state = (NO_CALL, REASON_NO_COVERAGE)
        else:
            state = stats.non_block_rsid_states.get(rsid)
            if state is None:
                state = stats.rsid_states.get(rsid)
        if state is not None:
            states[rsid] = state
    return states


def _decided_sites(parser: object) -> Sequence[SplitSite]:
    """A VCF parser's decided split sites; none for other input."""
    ledger = getattr(parser, "split_sites", None)
    return ledger.sites if ledger is not None else ()


def _split_site_states(sites: Sequence[SplitSite]) -> dict[tuple[str, int, str], LocusState]:
    """Each split site's assessed state at its locus and REF, where it decides one."""
    from allelix.parsers.vcf import CALLED, NO_CALL, REASON_SPLIT_SITE_HALF_CALL

    states: dict[tuple[str, int, str], LocusState] = {}
    for site in sites:
        key = (site.chromosome, site.position, site.ref)
        if site.outcome in (Outcome.FULL, Outcome.FULL_KEPT):
            states[key] = (CALLED, "")
        elif site.outcome is Outcome.HALVES and site.calls and key not in states:
            states[key] = (NO_CALL, REASON_SPLIT_SITE_HALF_CALL)
    return states


def _enrichment_allele(a: Annotation) -> str | None:
    """The non-reference allele an annotation's enrichment describes, or None.

    The annotation's ``alt``; when it has none (a GWAS row with no reported
    risk allele), the user's single carried non-reference allele. None when
    the locus or its REF is unknown, when there is no such allele or more
    than one, or when the allele is the reference, unless the annotation
    says the build's reference carries the variant allele
    (``reference_carries_alt``, F5 c.1601G>A on GRCh37): that allele is
    the variant, and its GRCh38 key is the real variant there.
    """
    if a.locus is None or a.locus_ref is None:
        return None
    allele = a.alt
    if not allele:
        carried = {x for x in a.carried_alleles if x and x not in (a.locus_ref, NO_CALL_MARKER)}
        if len(carried) != 1:
            return None
        allele = carried.pop()
    if allele == a.locus_ref and not a.reference_carries_alt:
        return None
    return allele


_AUTOSOMES = frozenset(str(n) for n in range(1, 23))


def _is_unplaced_contig(v: Variant) -> bool:
    """True when ``v`` sits on a non-canonical/unplaced contig (ADR-0077)."""
    return bool(v.chromosome) and normalize_chromosome(v.chromosome) not in _CANONICAL_CHROMOSOMES


def _match_unplaced_origin(a: Annotation, candidates: list[Variant]) -> Variant | None:
    """Disambiguate among multiple unplaced origins sharing ``a.rsid``."""
    if a.record_key is not None and a.record_key[:2] == ("", 0):
        rk_ref, rk_alt = a.record_key[2].upper(), a.record_key[3].upper()
        matched = [
            v
            for v in candidates
            if (v.ref or "").upper() == rk_ref
            and rk_alt in {x.upper() for x in (v.input_alt or "").split(",") if x}
        ]
        if len(matched) == 1:
            return matched[0]
    if a.carried_alleles:
        matched = [v for v in candidates if (v.allele1, v.allele2) == a.carried_alleles]
        if len(matched) == 1:
            return matched[0]
    return None


def _restore_unplaced_coordinates(
    annotations: list[Annotation], unplaced_origins: list[Variant]
) -> None:
    """Restore original unplaced-contig coordinates onto annotations from zeroed views.

    Runs immediately after ``_annotate_batch`` (before ``_mark_haploid`` and
    ``--vcf-out`` indexing) so padded calls preserve both their record key and
    their trimmed offset (e.g. ``GL000220.1:70 CA>CG`` -> locus ``GL000220.1:71``).
    """
    by_rsid: dict[str, list[Variant]] = {}
    for v in unplaced_origins:
        if v.rsid:
            by_rsid.setdefault(v.rsid, []).append(v)
    for a in annotations:
        candidates = by_rsid.get(a.rsid)
        if not candidates:
            continue
        origin = candidates[0] if len(candidates) == 1 else _match_unplaced_origin(a, candidates)
        if origin is None or origin.position <= 0:
            continue
        if a.record_key is not None and a.record_key[:2] == ("", 0):
            a.record_key = (
                origin.chromosome,
                origin.position,
                a.record_key[2],
                a.record_key[3],
            )
        if a.locus is None or a.locus[0] == "":
            offset = a.locus[1] if (a.locus is not None and a.locus[1] >= 0) else 0
            a.locus = (origin.chromosome, origin.position + offset)
            if a.locus_ref is None and origin.ref is not None:
                a.locus_ref = origin.ref


def _mark_haploid(annotations: list[Annotation], variants: list[Variant]) -> None:
    """Give each annotation its own call's ploidy and record (ADR-0050, ADR-0062).

    ``variants`` is one run of ``_record_runs``: no two calls in it share a
    locus or an rsID, so an annotation finds its call without ambiguity, by
    the input record it names (``record_key``: a VCF allele matched after
    trimming, whose locus is the trimmed position, ADR-0047), else by locus,
    else by rsID when it has no locus. A haploid call's annotations show the
    called allele once, as a hemizygous call. Nothing is relabelled by
    another record at the same locus.
    """
    by_record = {(v.chromosome, v.position, v.ref): v for v in variants if v.ref is not None}
    by_locus = {variant_locus(v): v for v in variants}
    # A padded call's finding can carry its trimmed locus without a record
    # key (a GWAS row without a risk allele); its run holds no other call there.
    for v in variants:
        view = _trimmed_snv(v)
        if view is not None:
            by_locus.setdefault(variant_locus(view), v)
    by_rsid = {v.rsid: v for v in variants if v.rsid not in ("", ".")}
    for a in annotations:
        if a.record_key is not None:
            origin = by_record.get(a.record_key[:3])
        # A finding without a position (an unplaced row, ADR-0069) finds its
        # call by rsID.
        elif a.locus is not None and a.locus[1] > 0:
            origin = by_locus.get(a.locus)
        else:
            origin = by_rsid.get(a.rsid)
        if origin is None and len(variants) == 1:
            origin = variants[0]
        if origin is None:
            continue
        # A row matched in its trimmed form (ADR-0047) names the carried
        # allele as written in ``record_key``: a split indel site's two ALTs
        # can trim to one ALT (``GAC>G`` and ``GAC>GC``), so only the written
        # allele finds its own record.
        written = a.record_key[3] if a.record_key is not None else a.alt
        a.record_index = _allele_record(origin, written)
        a.call_index = origin.record_index
        a.star_half = origin.star_half
        matched_allele_rec = not origin.allele_records or bool(
            written and any(carried == written for carried, _rec in origin.allele_records)
        )
        if origin.split_site is not None and matched_allele_rec and a.record_index is not None:
            matched_rec = next(
                (r for r in origin.split_site.records if r.index == a.record_index),
                None,
            )
            a.info_typed = (
                matched_rec.variant.info_typed
                if matched_rec is not None and matched_rec.variant is not None
                else origin.info_typed
            )
        else:
            a.info_typed = origin.info_typed
        if (
            origin.phased
            and not origin.haploid
            and (origin.is_heterozygous or origin.star_half)
            and written
        ):
            a.phased = True
            a.phase_set = origin.phase_set
            a1_match = origin.allele1 == written
            a2_match = origin.allele2 == written
            if a1_match and not a2_match:
                a.haplotype_index = 0
            elif a2_match and not a1_match:
                a.haplotype_index = 1
        if origin.haploid:
            a.haploid = True
            gm = a.genotype_match
            half = len(gm) // 2
            first, second = gm.split("/", 1) if "/" in gm else (gm[:half], gm[half:])
            if first == second:
                a.genotype_match = first


def _record_runs(variants: list[Variant]) -> list[list[Variant]]:
    """Split a batch, in order, into runs in which no two calls share a locus or rsID.

    Each run is annotated on its own, so every finding is traced to the one
    call it came from (ADR-0062). A batch without such duplicates is one run.
    """
    runs: list[list[Variant]] = []
    run: list[Variant] = []
    seen: set[tuple[str, object]] = set()
    for v in variants:
        # An unknown position (ADR-0069) is no shared locus.
        keys: set[tuple[str, object]] = {("locus", variant_locus(v))} if v.position > 0 else set()
        if v.rsid not in ("", "."):
            keys.add(("rsid", v.rsid))
        view = _trimmed_snv(v)
        if view is not None:
            keys.add(("locus", variant_locus(view)))
        if run and keys & seen:
            runs.append(run)
            run, seen = [], set()
        run.append(v)
        seen |= keys
    if run:
        runs.append(run)
    return runs


class _PloidyContradictions:
    """Count calls at one position whose ploidy disagrees (ADR-0062).

    Every call's position and ploidy is kept compactly (one integer per
    call, by chromosome) and the positions are compared when the stream
    ends, so neither file order nor batching changes the count. Every call
    at a position that holds both a haploid and a diploid call is counted.
    No-calls take no part.
    """

    def __init__(self) -> None:
        self.count = 0
        self._calls: dict[str, array[int] | list[int]] = {}

    def add(self, v: Variant) -> None:
        if v.is_no_call and not v.is_half_call:
            return
        if v.position <= 0:
            # An unknown position (ADR-0069) is shared with no other call.
            return
        # A padded call is at its trimmed site, as for every other check (ADR-0061).
        chrom, pos = variant_locus(_trimmed_snv(v) or v)
        calls = self._calls.get(chrom)
        if calls is None:
            calls = self._calls[chrom] = array("q")
        key = pos << 1 | v.haploid
        try:
            calls.append(key)
        except OverflowError:
            # A position past the compact range keeps the chromosome as plain ints.
            calls = self._calls[chrom] = list(calls)
            calls.append(key)

    def add_reference(self, chrom: str, pos: int, haploid: bool) -> None:
        """An explicit reference record at ``pos`` (ADR-0064): a call for ploidy."""
        calls = self._calls.get(chrom)
        if calls is None:
            calls = self._calls[chrom] = array("q")
        key = pos << 1 | haploid
        try:
            calls.append(key)
        except OverflowError:
            calls = self._calls[chrom] = list(calls)
            calls.append(key)

    def close(self) -> None:
        count = 0
        for calls in self._calls.values():
            ordered = sorted(calls)
            start = 0
            while start < len(ordered):
                end = start
                while end < len(ordered) and ordered[end] >> 1 == ordered[start] >> 1:
                    end += 1
                if ordered[start] & 1 != ordered[end - 1] & 1:
                    count += end - start
                start = end
        self.count = count
        self._calls = {}


def _skip_mt_reference(add: Callable[[str, int, bool], None]) -> Callable[[str, int, bool], None]:
    """``add``, but not for a mitochondrial record the analysis skips."""

    def add_unless_mt(chrom: str, pos: int, haploid: bool) -> None:
        if chrom != "MT":
            add(chrom, pos, haploid)

    return add_unless_mt


CONTRADICTORY_CALLS = "contradictory_calls"


def _contradictory_calls_warning(count: int) -> ReportWarning | None:
    if not count:
        return None
    return ReportWarning(
        CONTRADICTORY_CALLS,
        f"{count} call(s) share a position with a call of a different ploidy: one record "
        "gives one copy, another gives two. Each finding keeps its own record's genotype "
        "and zygosity; check how the file was made or merged.",
        count,
    )


SPLIT_SITE_CALLS = "split_site_calls"


_SPLIT_SITE_SOURCES = (
    "only to the sources that read one allele (ClinVar and the GWAS Catalog, where they "
    "run), not to ClinPGx or SNPedia"
)


def _split_site_calls_warning(count: int) -> ReportWarning | None:
    """The ``split_site_calls`` warning: records that are not one exact complementary pair.

    A pair whose ALTs two rsIDs name is one full call, so every counted
    record is one whose genotype cannot be told from the records.
    """
    if not count:
        return None
    message = (
        f"{count} record(s) are one site's alleles written over several VCF records "
        "that are not one exact complementary pair (such as 1/0 and 0/1), so the "
        "person's genotype there cannot be told from them. Where the records agree, "
        f"each called allele is given {_SPLIT_SITE_SOURCES}; where they contradict "
        "each other, no source reads them."
    )
    return ReportWarning(SPLIT_SITE_CALLS, message, count)


COMPOUND_HAPLOTYPE_RECORDS = "compound_haplotype_records"
LISTED_RSID_UNBOUND = "listed_rsid_unbound"
LISTED_RSID_UNNAMED = "listed_rsid_unnamed"
POSITION_FOUND_RSID_DROPPED = "position_found_rsid_dropped"
SOURCE_ID_UNREADABLE = "source_id_unreadable"


def _count_warning(code: str, count: int, message: str) -> ReportWarning | None:
    """A counted report warning, ``{n}`` in ``message`` filled with the count; None at 0."""
    return ReportWarning(code, message.format(n=count), count) if count else None


def _name_site_alts(variants: list[Variant]) -> dict[tuple[int, str], str]:
    """Every ALT's name, keyed by its record and the ALT as that record writes it, for CSQ.

    The names are the single naming chain's (``annotators.naming_chain``), which
    resolution stored on each call (``Variant.naming``) for every real ALT of
    every record behind it, called or not: nothing here chooses a name.
    """
    out: dict[tuple[int, str], str] = {}
    # a record's own call first: a half call's naming holds its sibling record's ALT unread
    for own in (True, False):
        for v in variants:
            for key, named in (v.naming or {}).items():
                if (key[0] == v.record_index) is own:
                    out.setdefault(key, named.rsid)
    return out


def _symbolic_alt(alt: str) -> bool:
    return alt.startswith("<") or alt == "*" or "[" in alt or "]" in alt


def _source_bound(v: Variant, record: int, alt_field: str, called: set[int]) -> frozenset[str]:
    """The rsIDs a source other than the list ties to the record's ALTs, by the chain.

    ClinVar's own exact rows and gnomAD's exact rows for any of its real ALTs
    (those step 0 does not reject), and the chain's name for a called ALT
    (``called``: its 1-based indices) from any source but the list.
    """
    out: set[str] = set()
    for index, alt in enumerate(alt_field.split(","), 1):
        named = (v.naming or {}).get((record, alt.upper()))
        if named is None:
            continue
        out.update(x for x in (*named.clinvar, *named.gnomad) if x and x not in named.rejected)
        if index in called and named.rsid and named.source not in ("listed", ""):
            out.add(named.rsid)
    return frozenset(out)


def _record_lost(v: Variant, record: int, alt_field: str) -> bool:
    """Whether every real ALT of a record behind the call is the conflict alone.

    A merged record is read as its copied-ID split form: it is lost only where each of its ALTs
    is, as each one-ALT record of that form would be.
    """
    from allelix.annotators.naming_chain import _real

    return record in _conflict_record_indices(v) and set(_real(alt_field)) <= set(
        v.naming_conflict_alts
    )


def _conflict_record_indices(v: Variant) -> set[int]:
    """A joined call's records that are the conflict on their own (``naming_conflict_alts``)."""
    return {record for (record, alt) in v.naming or {} if alt.upper() in v.naming_conflict_alts}


def _listed_records(
    v: Variant,
) -> list[tuple[tuple, tuple[str, ...], str, str, bool, frozenset[str]]]:
    """Each input record behind a call that lists rsIDs.

    As (key, listed rsIDs, REF, ALT field, whether the record's own GT is
    called, the names that bind on the record itself). Every record, plain or
    split, joined or not, counts by one rule (``_source_bound``): a listed
    rsID binds where a source other than the list ties it to one of the
    record's own ALTs, by ClinVar's own exact row or by the chain's name for
    a called ALT; the identity table's placements are read in
    ``_unbound_listed``. A name the list alone gave binds nothing, and a name
    on a sibling record's ALT binds nothing on this record.

    A split-site call stands for several records, each with its own ID
    column and ALT, so each is its own record here, if it passed the quality
    gate and its GT calls an ALT; any other call is one.
    The key is unique per input record, across batches and revisited loci.
    """
    site = v.split_site
    if site is not None and site.records:
        from allelix.parsers.split_site import Outcome

        # Half calls and single-record kept-full calls each produce their own
        # Variant; only joined multi-record calls own every sibling record.
        own_record_only = site.outcome in (Outcome.HALVES, Outcome.FULL_KEPT)
        out: list[tuple[tuple, tuple[str, ...], str, str, bool, frozenset[str]]] = []
        for r in site.records:
            if own_record_only and r.index != v.record_index:
                continue
            listed = vcf_listed_rsids(r.raw_id, r.alt)
            called = any(a not in ("", ".", "0") for a in re.split(r"[/|]", r.gt))
            # Only a record that gave a call counts: a rejected or no-call
            # sibling is in neither listed count.
            if listed and r.passing and called:
                key = ("site", normalize_chromosome(site.chromosome), site.position, r.index)
                carried = {int(x) for x in re.split(r"[/|]", r.gt) if x.isdigit() and x != "0"}
                own = _source_bound(v, r.index, r.alt, carried)
                out.append((key, listed, r.ref, r.alt, True, own))
        return out
    if v.listed_rsids and v.record_index is not None:
        # A reference copy is no call of an ALT: a 0/. record calls nothing.
        called = bool({v.allele1, v.allele2} - {NO_CALL_MARKER, v.ref})
        if not called:
            return []  # a no-call (or a quality-masked call) is in neither count
        record_key: tuple = ("record", v.record_index)
        # A name the list alone gave (rule 3's first listed rsID) binds nothing:
        # only a placement or another source does.
        by_list = v.listed_fallback or any(
            n.source == "listed" and n.rsid == v.rsid for n in (v.naming or {}).values()
        )
        own = (frozenset() if by_list else frozenset({v.rsid})) | _source_bound(
            v, v.record_index, v.input_alt or "", set()
        )
        return [(record_key, tuple(v.listed_rsids), v.ref or "", v.input_alt or "", called, own)]
    return []


def _unbound_listed(
    variants: list[Variant],
    identity: RsidIdentityAnnotator | None,
    build: str,
    seen: set | None = None,
) -> int:
    """How many listed rsID occurrences bind to none of their record's ALTs.

    Each input record's listed rsIDs (once each) are counted once per input
    record (``_listed_records``: a split-site call's records each count):
    ``seen`` keeps the records counted so far, across batches. A listed rsID is bound when it
    named the call or one of its ALTs (``bind_alleles``, the position lookup),
    or when the identity table places it on ``build`` at the record's
    chromosome and position with one of its ALTs, called or not (each
    trimmed, ADR-0047). An unbound one names nothing: it is never guessed
    onto an ALT.
    """
    seen = set() if seen is None else seen
    calls = []
    for v in variants:
        for key, listed, ref, alt_field, _called, own in _listed_records(v):
            if key not in seen:
                seen.add(key)
                if v.naming_conflict or (key[0] == "site" and _record_lost(v, key[3], alt_field)):
                    # a conflict, whole or of the record alone, counts no dropped name, and no
                    # listed one either; a merged record counts as its split form, for the ALTs
                    # that are not the conflict
                    continue
                calls.append((v, listed, ref, alt_field, own))
    if not calls:
        return 0
    ready = identity is not None and build in _IDENTITY_BUILDS and identity.is_ready()
    rows = (
        identity.placements({r for _v, listed, _r, _a, _o in calls for r in listed})
        if ready and identity is not None
        else {}
    )
    unbound = 0
    for v, listed, ref, alt_field, names in calls:
        chrom = normalize_chromosome(v.chromosome)
        alleles = set()
        if ref:
            for alt in alt_field.split(","):
                if alt and alt[0] != "<" and alt != "*":
                    alleles.add(trim_allele_pair(v.position, ref.upper(), alt.upper()))
        for name in listed:
            bound = name in names
            if not bound and ready:
                for row_chrom, pos37, ref37, alt37, pos38, ref38, alt38 in rows.get(name, ()):
                    pos, ref, alt = (
                        (pos37, ref37, alt37) if build == BUILD_GRCH37 else (pos38, ref38, alt38)
                    )
                    if (
                        pos
                        and ref
                        and alt
                        and normalize_chromosome(str(row_chrom)) == chrom
                        and trim_allele_pair(pos, ref.upper(), alt.upper()) in alleles
                    ):
                        bound = True
                        break
            unbound += not bound
    return unbound


def _listed_rsid_warning(count: int) -> ReportWarning | None:
    """The ``listed_rsid_unbound`` note: listed rsIDs that name none of their record's ALTs."""
    if not count:
        return None
    message = f"{count} listed rsID occurrences could not be bound to an ALT of their record."
    return ReportWarning(LISTED_RSID_UNBOUND, message, count)


def _compound_haplotype_warning(count: int) -> ReportWarning | None:
    """The ``compound_haplotype_records`` note: sites read one record at a time.

    Records at one position whose ALTs change different reference bases
    describe one haplotype together; none contradicts another.
    """
    if not count:
        return None
    message = (
        f"{count} sites have records that together describe one haplotype; "
        "each record was read on its own."
    )
    return ReportWarning(COMPOUND_HAPLOTYPE_RECORDS, message, count)


PLACED_ELSEWHERE = "clinvar_rsid_placed_elsewhere"


def _placed_elsewhere_warning(count: int) -> ReportWarning | None:
    if not count:
        return None
    return ReportWarning(
        PLACED_ELSEWHERE,
        f"{count} call(s) carry the exact allele of a ClinVar row at their position, but "
        "ClinVar places the call's own rsID elsewhere on this build, so ClinVar did not "
        "report that row, which belongs to another variant, under the call's rsID. This is "
        "ClinVar's decision only; it does not change how other sources match the call.",
        count,
    )


CLINPGX_AMBIGUOUS_STRAND = "clinpgx_ambiguous_strand"


def _clinpgx_ambiguous_warning(count: int) -> ReportWarning | None:
    if not count:
        return None
    return ReportWarning(
        CLINPGX_AMBIGUOUS_STRAND,
        f"{count} call(s) match one ClinPGx genotype as written and another on the other "
        "strand. The strand of ClinPGx's genotypes at the site is ambiguous: nothing there "
        "can decide which reading is right, so ClinPGx reported neither for these calls. "
        "This is ClinPGx abstaining, not a finding; other sources match these calls by "
        "their own rules.",
        count,
    )


# ClinVar trims a padded VCF allele itself (ADR-0047), against its own rows.
_SELF_TRIMMING_SOURCES = frozenset({"clinvar"})


def _trimmed_snv(v: Variant) -> Variant | None:
    """A VCF call written with padding bases, as the single-base call it is (ADR-0047).

    ``GC>AC`` and ``CG>CA`` (one base before) are ``G>A``. Every carried
    non-reference allele must trim to one base at the same position and
    reference base; otherwise (an indel, two shapes in one call, a
    reference-only call) there is nothing to rewrite and None is returned.
    Only a REF read from the input is trimmed.
    """
    if not v.ref_from_input or v.ref is None or len(v.ref) == 1:
        return None
    frames: set[tuple[int, str]] = set()
    trimmed: dict[str, str] = {}
    for allele in {v.allele1, v.allele2} - {NO_CALL_MARKER, v.ref}:
        position, ref, alt = trim_allele_pair(v.position, v.ref, allele)
        if len(ref) != 1 or len(alt) != 1:
            return None
        frames.add((position, ref))
        trimmed[allele] = alt
    if len(frames) != 1:
        return None
    ((position, ref),) = frames
    trimmed[v.ref] = ref
    return replace(
        v,
        position=position,
        ref=ref,
        allele1=trimmed.get(v.allele1, v.allele1),
        allele2=trimmed.get(v.allele2, v.allele2),
    )


def _taken(variant: Variant, build: str, seeds: list[Variant], *, track_seeds: bool) -> Variant:
    """A parsed call, given the run's build in place; a build-detection seed is copied first.

    No parser depends on a yielded call's fields afterwards (a split site
    keeps its calls, read later only for whether it has any), so the call
    itself is accepted, not a copy. Resolution later changes the accepted
    call's rsID and REF in place; the late build check
    (``check_late_seeds``) reads the seeds as the parser gave them, so an
    rsID-less seed still votes by position.
    """
    if track_seeds and known_snp_seed(variant) is not None:
        seeds.append(replace(variant))
    variant.build = build
    return variant


def _trimmed_views(run: list[Variant]) -> dict[int, Variant]:
    """Each padded VCF call's single-base form (``_trimmed_snv``), by ``id`` of the call.

    Made once per run of calls and read by every source that does not trim:
    the form depends on the call alone, and no source changes the calls it
    is given.
    """
    views = {}
    for v in run:
        view = _trimmed_snv(v)
        if view is not None:
            views[id(v)] = view
    return views


def _annotate_batch(
    annotator: Annotator, batch: list[Variant], views: dict[int, Variant] | None = None
) -> list[Annotation]:
    """One annotator's findings for a batch, with padded VCF alleles trimmed first.

    Sources that do not trim (ClinPGx, SNPedia, GWAS) see a padded call as
    its single-base form, so ``GC>AC`` gets the findings ``G>A`` gets. Each
    padded call is annotated on its own, so its findings keep that call's
    genotype as written and are stamped on its own record (``record_key``),
    even when several padded records trim to one site. Plain calls go in one
    batch call per run of them; the findings keep the batch's call order.
    """
    # Which split-site calls and views this source reads.
    batch = [v for v in batch if source_reads(annotator.name, v)]
    if not batch:
        return []
    if annotator.name in _SELF_TRIMMING_SOURCES:
        return list(annotator.batch_annotate(batch))
    found: list[Annotation] = []
    plain: list[Variant] = []
    for v in batch:
        view = _trimmed_snv(v) if views is None else views.get(id(v))
        if view is None:
            plain.append(v)
            continue
        if plain:
            found.extend(annotator.batch_annotate(plain))
            plain = []
        found.extend(_as_written(a, v, view) for a in annotator.batch_annotate([view]))
    if plain:
        found.extend(annotator.batch_annotate(plain))
    return found


def _as_written(a: Annotation, original: Variant, view: Variant) -> Annotation:
    """A finding on a trimmed call, given the record's genotype and record key."""
    a.genotype_match = diploid_label(original)
    written = {
        trimmed: raw
        for raw, trimmed in ((original.allele1, view.allele1), (original.allele2, view.allele2))
        if raw != original.ref
    }
    if a.alt in written and original.ref is not None:
        a.record_key = (original.chromosome, original.position, original.ref, written[a.alt])
    return a


def _flag_plausibility(
    annotations: list[Annotation],
    keyed: list[tuple[Annotation, EnrichmentKey]],
    thresholds: PlausibilityThresholds,
    *,
    gnomad_ran: bool,
    rarity_afs: dict[int, float | None] | None = None,
) -> None:
    """Stamp plausibility and not-assessed reason per annotation (ADR-0041, ADR-0050, ADR-0073).

    Runs after gnomAD has stamped ``allele_frequency``. Uses the point outbred
    frequency ``max(af, af_popmax)`` from ``rarity_afs`` when provided (never
    FAF95, and never treating a missing frequency as zero). The copy count is
    of the same allele the frequency describes, counted in the user's
    alleles in the annotation's orientation; a call the file declares
    haploid is one copy.
    """
    keyed_ids = {id(a) for a, _key in keyed}
    for a in annotations:
        allele = _enrichment_allele(a)
        if not gnomad_ran:
            a.plausibility, a.plausibility_reason = NOT_ASSESSED, GNOMAD_NOT_RUN
        elif a.zygosity_code == HALF_CALL_CODE:
            # a half call's copy count is unknown (ADR-0047).
            a.plausibility, a.plausibility_reason = NOT_ASSESSED, REASON_HALF_CALL
        elif allele is None or a.locus is None or id(a) not in keyed_ids:
            a.plausibility, a.plausibility_reason = NOT_ASSESSED, NO_ALLELE
        else:
            copies = (
                1
                if (a.haploid or a.zygosity_code == HEMIZYGOUS_DELETION)
                else a.carried_alleles.count(allele)
            )
            freq = rarity_afs.get(id(a)) if rarity_afs is not None else a.allele_frequency
            a.plausibility, a.plausibility_reason = classify(freq, copies, a.locus[0], thresholds)


# ADR-0052: the per-submission review statuses ClinVar shows as zero stars.
ZERO_STAR_REVIEW_STATUSES: frozenset[str] = frozenset(
    {"no assertion criteria provided", "no classification provided"}
)
# ACMG/AMP BA1: a frequency of 5% or more is stand-alone benign evidence.
COMMON_ALLELE_AF = 0.05
# Below the default display floor of 5.0, with Conflicting's cap (ADR-0045).
COMMON_ALLELE_MAGNITUDE = 4.0


def _is_common_allele_candidate(a: Annotation) -> bool:
    """A zero-star ClinVar P/LP row above the cap, named by an rsID (ADR-0052)."""
    return (
        a.source == "clinvar"
        and a.significance in PATHOGENIC_SIGNIFICANCES
        and a.review_status.strip().lower() in ZERO_STAR_REVIEW_STATUSES
        and a.magnitude > COMMON_ALLELE_MAGNITUDE
        and is_rsid(a.rsid)
        and a.locus is not None
        and a.locus_ref is not None
        and bool(a.alt)
        and a.alt != a.locus_ref
    )


def _clinvar_allele_keys(
    candidates: list[Annotation],
    build: str,
    clinvar: ClinVarAnnotator,
    identity: RsidIdentityAnnotator,
) -> dict[int, EnrichmentKey]:
    """The GRCh38 gnomAD key of each candidate's ClinVar allele, by ``id()`` (ADR-0052).

    The key is ClinVar's own forward-strand REF and ALT at the rsID's
    GRCh38 locus in the identity table, whatever the user's call. The
    palindromic flag does not apply: it guards the orientation of a call,
    and here no call is translated. A candidate gets no key on any doubt:
    the table places the rsID at more than one locus on either build; one
    ClinVar build has no readable cache, or lacks the same REF and ALT at
    that locus; the table has no row with that REF and ALT on both builds;
    or the row is not at the table's locus on the analysis build.
    """
    rsids = {a.rsid for a in candidates}
    records: dict[str, dict[str, set[tuple[str, int, str, str]]]] = {}
    for b in (BUILD_GRCH37, BUILD_GRCH38):
        found = clinvar.records_of_rsids(rsids, b)
        if found is None:
            return {}
        records[b] = found
    if build not in records:
        return {}
    placements = identity.placements(rsids)
    keys: dict[int, EnrichmentKey] = {}
    for a in candidates:
        rows = placements.get(a.rsid, [])
        loci = {
            BUILD_GRCH37: {(chrom, pos37) for chrom, pos37, *_rest in rows},
            BUILD_GRCH38: {(row[0], row[4]) for row in rows},
        }
        if len(loci[BUILD_GRCH37]) != 1 or len(loci[BUILD_GRCH38]) != 1:
            continue
        on_build = {b: next(iter(places)) for b, places in loci.items()}
        ref, alt = cast("str", a.locus_ref), a.alt
        if a.locus != on_build[build]:
            continue
        if not all((*on_build[b], ref, alt) in records[b].get(a.rsid, set()) for b in records):
            continue
        if (ref, alt, ref, alt) not in {
            (r37, a37, r38, a38) for _c, _p, r37, a37, _q, r38, a38 in rows
        }:
            continue
        chrom, pos38 = on_build[BUILD_GRCH38]
        keys[id(a)] = (chrom, pos38, ref, alt)
    return keys


def _score_down_common_zero_star(
    annotations: list[Annotation],
    build: str,
    clinvar: ClinVarAnnotator | None,
    identity: RsidIdentityAnnotator | None,
    gnomad: GnomadAnnotator | None,
) -> None:
    """Score zero-star ClinVar P/LP rows on common alleles below floor (ADR-0052, ADR-0073).

    Uses gnomAD's outbred continental filtering allele frequency (``faf95_max``,
    95% lower confidence bound) for ClinVar's allele itself, looked up at the
    rsID's GRCh38 locus (``_clinvar_allele_keys``). Missing or NULL ``faf95_max``
    (for example singletons with AC <= 1) is read as "not common" and never
    demotes a finding. Without ClinVar on both builds, the identity table or
    gnomAD, or on any doubt about the allele, a row is unchanged; so is a row
    whose submission has one star or more.
    """
    candidates = [a for a in annotations if _is_common_allele_candidate(a)]
    if not candidates or clinvar is None or identity is None or gnomad is None:
        return
    if not identity.is_ready() or not gnomad.is_ready():
        return
    keys = _clinvar_allele_keys(candidates, build, clinvar, identity)
    freqs = gnomad.bulk_lookup_faf95_by_position(set(keys.values())) if keys else {}
    for a in candidates:
        faf95 = freqs.get(keys[id(a)]) if id(a) in keys else None
        if faf95 is None:
            continue
        a.clinvar_allele_af = faf95
        if faf95 >= COMMON_ALLELE_AF:
            a.magnitude = COMMON_ALLELE_MAGNITUDE
            a.common_allele_capped = True


_SINGLE_SUBMITTER_STATUS = "criteria provided, single submitter"
_IMPUTED_RARE_AF_CUTOFF = 0.01
_CANONICAL_CHROMOSOMES = frozenset({*(str(n) for n in range(1, 23)), "X", "Y", "MT"})
# Closed coding and canonical-splice SO terms from allelix/consequence/terms.py (ADR-0076).
_CODING_AND_CANONICAL_SPLICE_TERMS: frozenset[str] = frozenset(
    {
        "splice_acceptor_variant",
        "splice_donor_variant",
        "stop_gained",
        "frameshift_variant",
        "stop_lost",
        "start_lost",
        "inframe_insertion",
        "inframe_deletion",
        "missense_variant",
        "protein_altering_variant",
        "incomplete_terminal_codon_variant",
        "start_retained_variant",
        "stop_retained_variant",
        "synonymous_variant",
        "coding_sequence_variant",
    }
)
CLINPGX_SPANNING_DELETION_UNASSESSED = "clinpgx_spanning_deletion_unassessed"


def _flag_single_submitter_common_allele(
    annotations: list[Annotation],
    build: str,
    clinvar: ClinVarAnnotator | None,
    identity: RsidIdentityAnnotator | None,
    gnomad: GnomadAnnotator | None,
) -> None:
    """Flag 1-star single-submitter ClinVar P/LP rows with gnomAD FAF95 >= 5% (ADR-0076).

    Never alters magnitude. Uses ``a.gnomad_faf95`` populated by enrichment,
    falling back to ``_clinvar_allele_keys`` only when ``a.gnomad_faf95 is None``.
    """
    eligible: list[Annotation] = []
    need_fallback: list[Annotation] = []
    for a in annotations:
        if (
            a.source != "clinvar"
            or a.significance not in PATHOGENIC_SIGNIFICANCES
            or a.aggregate_capped
            or a.common_allele_capped
            or a.outside_aggregate
        ):
            continue
        norm_status = a.aggregate_review_status.strip().lower().replace("_", " ")
        if norm_status != _SINGLE_SUBMITTER_STATUS:
            continue
        eligible.append(a)
        if a.gnomad_faf95 is None:
            need_fallback.append(a)
    fallback_freqs: dict[int, float] = {}
    if (
        need_fallback
        and clinvar is not None
        and identity is not None
        and gnomad is not None
        and identity.is_ready()
        and gnomad.is_ready()
    ):
        # Filter to rows that carry the fields _clinvar_allele_keys requires.
        keyable = [
            a
            for a in need_fallback
            if is_rsid(a.rsid)
            and a.locus is not None
            and a.locus_ref is not None
            and bool(a.alt)
            and a.alt != a.locus_ref
        ]
        if keyable:
            keys = _clinvar_allele_keys(keyable, build, clinvar, identity)
            if keys:
                by_key = gnomad.bulk_lookup_faf95_by_position(set(keys.values()))
                for aid, key in keys.items():
                    if key in by_key:
                        fallback_freqs[aid] = by_key[key]
    for a in eligible:
        faf95 = a.gnomad_faf95 if a.gnomad_faf95 is not None else fallback_freqs.get(id(a))
        if faf95 is not None and faf95 >= COMMON_ALLELE_AF:
            if a.gnomad_faf95 is None:
                a.gnomad_faf95 = faf95
            a.single_submitter_common_allele = True


def _has_mane_coding_or_canonical_splice(consequence: dict | None) -> bool:
    """True when any MANE Select or MANE Plus Clinical entry carries a coding/splice SO term."""
    if consequence is None:
        return False
    entries = [consequence, *consequence.get("other_entries", ())]
    for entry in entries:
        if not isinstance(entry, dict):
            continue
        if entry.get("mane") not in {"select", "plus_clinical"}:
            continue
        terms = entry.get("terms", ())
        if any(term in _CODING_AND_CANONICAL_SPLICE_TERMS for term in terms):
            return True
    return False


def _flag_imputed_rare_calls(
    annotations: list[Annotation],
    keyed: list[tuple[Annotation, EnrichmentKey]],
    *,
    input_method: str,
    gnomad_ran: bool,
    rarity_afs: dict[int, float | None],
    gwas_genome_afs: dict[int, float | None] | None = None,
) -> None:
    """Stamp ``imputed_rare_call`` on rare non-directly-typed imputed findings (ADR-0076)."""
    if not is_imputed(input_method):
        return
    key_by_id = {id(a): key for a, key in keyed}
    for a in annotations:
        if a.info_typed:
            continue
        # Abstain on homozygous-reference 0/0 calls (unless the reference itself carries ALT).
        if (
            not a.reference_carries_alt
            and a.locus_ref is not None
            and a.carried_alleles
            and all(base == a.locus_ref for base in a.carried_alleles)
        ):
            continue
        ex_af = rarity_afs.get(id(a))
        gw_af = (
            gwas_genome_afs.get(id(a)) if (gnomad_ran and gwas_genome_afs is not None) else None
        )
        if (ex_af is not None and ex_af < _IMPUTED_RARE_AF_CUTOFF) or (
            gw_af is not None and gw_af < _IMPUTED_RARE_AF_CUTOFF
        ):
            a.imputed_rare_call = True
            continue
        if ex_af is not None or gw_af is not None:
            continue
        key = key_by_id.get(id(a))
        if (
            gnomad_ran
            and key is not None
            and key[0] != "MT"
            and _has_mane_coding_or_canonical_splice(a.consequence)
        ):
            a.imputed_rare_call = True


def _clinpgx_spanning_deletion_warning(
    star_half_variants: list[Variant],
    annotations: list[Annotation],
    pharmgkb: Annotator | None,
    transcripts: TranscriptAnnotator | None,
    build: str,
) -> ReportWarning | None:
    """Warn when abstained G/del spanning deletions overlap a ClinPGx rsID or gene (ADR-0076)."""
    if not star_half_variants or pharmgkb is None or not pharmgkb.is_ready():
        return None
    known_rsids_fn = getattr(pharmgkb, "_known_source_rsids", None)
    known_rsids: frozenset[str] | set[str] = (
        known_rsids_fn() if callable(known_rsids_fn) else frozenset()
    )
    curated_genes_fn = getattr(pharmgkb, "curated_genes", None)
    curated_genes: frozenset[str] = (
        curated_genes_fn() if callable(curated_genes_fn) else frozenset()
    )
    genes_by_record: dict[int, set[str]] = {}
    genes_by_locus: dict[Locus, set[str]] = {}
    for a in annotations:
        if not a.gene:
            continue
        toks = {g.upper() for g in gene_tokens(a.gene)}
        if not toks:
            continue
        if a.record_index is not None:
            genes_by_record.setdefault(a.record_index, set()).update(toks)
        if a.locus is not None:
            genes_by_locus.setdefault(a.locus, set()).update(toks)
    tx_cache = (
        transcripts.open(build) if transcripts is not None and build in _IDENTITY_BUILDS else None
    )
    matched = 0
    seen_sites: set[tuple[str, int, str]] = set()
    for v in star_half_variants:
        site_key = (v.chromosome, v.position, v.carried_pair[0])
        if site_key in seen_sites:
            continue
        hit = bool(v.rsid and v.rsid in known_rsids)
        if not hit and curated_genes:
            rec_genes = (
                genes_by_record.get(v.record_index, set()) if v.record_index is not None else set()
            )
            loc_genes = genes_by_locus.get((v.chromosome, v.position), set())
            if (rec_genes | loc_genes) & curated_genes:
                hit = True
        if not hit and curated_genes and tx_cache is not None and v.position > 0:
            end_pos = v.position + max(len(v.ref or ""), 1) - 1
            if any(
                t.tx_start <= end_pos
                and v.position <= t.tx_end
                and t.symbol.upper() in curated_genes
                for t in tx_cache.near(v.chromosome, v.position, end_pos)
            ):
                hit = True
        if hit:
            seen_sites.add(site_key)
            matched += 1
    if not matched:
        return None
    return ReportWarning(
        CLINPGX_SPANNING_DELETION_UNASSESSED,
        f"{matched} hemizygous spanning-deletion call(s) (ALT/del) sit at a ClinPGx rsID or "
        "pharmacogene and were not assessed by ClinPGx: single-SNP lookup cannot interpret a "
        "variant carried opposite a deletion.",
        matched,
    )


IDENTITY_LOCUS_CONFLICT = "identity_locus_conflict"


def _with_partial_conflict(variants: list[Variant], conflicts: set[int]) -> list[Variant]:
    """The calls, not whole conflicts, with an ALT that is the identity conflict on its own."""
    return [
        v
        for v in variants
        if id(v) not in conflicts
        and v.naming_conflict_alts
        and not v.naming_conflict
        and not v.rsid_view
    ]


def _conflict_alt_names(v: Variant) -> list[tuple[str, str]]:
    """Each conflict ALT with its own rsID placed at another locus (the first in rsID order)."""
    from allelix.annotators.naming_chain import rsid_order

    out: list[tuple[str, str]] = []
    for (_record, alt), n in (v.naming or {}).items():
        if alt.upper() not in v.naming_conflict_alts:
            continue
        foreign = sorted((set(n.clinvar_rejected) | set(n.rejected)) & n.foreign, key=rsid_order)
        if foreign and foreign[0] not in {r for r, _a in out}:
            out.append((foreign[0], alt.upper()))
    return out


def _partial_conflicts(variants: list[Variant]) -> int:
    """The records of joined calls that are the identity conflict on their own (ADR-0063).

    Rejection belongs to a source and an ALT: in a split site's exact pair, a record whose
    ALT's own name is placed at another locus is the conflict while the other record keeps
    the call. Each such record counts once, as a withheld call does.
    """
    return sum(
        1
        for v in variants
        if v.naming_conflict_alts and not v.naming_conflict and not v.rsid_view
        for _alt in v.naming_conflict_alts
    )


def _conflict_runs(
    runs: Iterable[list[Variant]],
) -> Iterator[tuple[list[Variant], frozenset[str]]]:
    """Each run, with a call whose record is the conflict on its own taken out as its own run.

    Such a call (``naming_conflict_alts``) is annotated alone, so the findings for its
    conflict ALTs can be told from every other call's and dropped (``_drop_conflict_alts``).
    """
    for run in runs:
        rest = [v for v in run if not (v.naming_conflict_alts and not v.naming_conflict)]
        if rest:
            yield rest, frozenset()
        for v in run:
            if v.naming_conflict_alts and not v.naming_conflict:
                yield [v], v.naming_conflict_alts


def _drop_conflict_alts(found: list[Annotation], lost: frozenset[str]) -> list[Annotation]:
    """``found`` (one call's findings) without any finding for one of its conflict ALTs."""
    if not lost:
        return found
    return [a for a in found if not (a.alt and a.alt.upper() in lost)]


def _reference_half(v: Variant) -> bool:
    """A VCF call that carries no ALT beside a missing allele (``_resolution._reference_half``)."""
    from allelix.annotators._resolution import _reference_half as half

    return half(v)


def _identity_conflicts(
    variants: list[Variant], identity: RsidIdentityAnnotator | None, build: str
) -> set[int]:
    """The named base calls whose locus contradicts their rsID's identity placements (ADR-0063).

    Only a single-base call is checked, and only against the rsID's
    single-base placements on ``build``: it contradicts when there is at
    least one such placement and the call stands at none of them, as
    written or trimmed (a padded record, ADR-0047). An indel or a chip D/I
    call, and an identity indel row, are identity unavailable: their
    positions differ by representation and in repeats, and nothing here
    left-aligns (ADR-0061). So is no cache, another build, an rsID the
    table does not hold, or no placement on this build. Returns the
    ``id()`` of each contradicting call. A no-call is not checked: no
    source reads it.
    """
    if identity is None or build not in _IDENTITY_BUILDS or not identity.is_ready():
        return set()
    # a call the naming chain named is the conflict exactly where the chain says so; a
    # reference half call is decided as the same record called 0/0 is, by this check
    chained = {
        id(v)
        for v in variants
        if v.naming is not None
        and not _is_unplaced_contig(v)
        and not _reference_half(v)
        and v.naming_conflict
        and (not v.is_no_call or v.is_half_call)
    }
    named = [
        v
        for v in variants
        if (v.naming is None or _reference_half(v))
        and not _is_unplaced_contig(v)
        and is_rsid(v.rsid)
        and v.chromosome
        and v.position > 0
        and (not v.is_no_call or v.is_half_call)
    ]
    sites = {id(v): found for v in named if (found := _base_call_sites(v))}
    if not sites:
        return chained
    rows = identity.placements({v.rsid for v in named if id(v) in sites})
    out: set[int] = set(chained)
    for v in named:
        site = sites.get(id(v))
        if site is None:
            continue
        places = _base_placements(rows.get(v.rsid, ()), build)
        if places and not places & site:
            out.add(id(v))
    return out


def _site_key(v: Variant) -> object:
    """The site a call is read at: its split site, else its locus."""
    if v.split_site is not None:
        return id(v.split_site)
    return (v.chromosome, v.position)


def _reject_misplaced(
    variants: list[Variant],
    counted: set[tuple[int, str]],
) -> tuple[int, int]:
    """Count, per call read with its site, the names the naming chain rejected (ADR-0063).

    A call read with the other records at its position (a split site's, or one
    beside a reference, no-call or filtered sibling) is named by the chain
    (``annotators.naming_chain``), which has already named every ALT without
    them; nothing is renamed here. Returns the written names rejected (not a
    listed one, counted as unbound), for ``identity_locus_conflict``, and the
    position-found names dropped (gnomAD's, or ClinVar's own row rsID, which
    still labels its row), for
    ``position_found_rsid_dropped``; each rsID once per call.

    Every call at a site carries the whole site's naming, and a site's calls
    can fall in different batches. A written name's rejection belongs to its
    own record: it is counted only by the call that carries that record, and
    once per run (``counted``, the (record, rsID) pairs counted so far, kept
    across batches). A whole-call conflict is counted once, as the call
    (``_identity_conflicts``), and its records' rejections never as dropped
    names through a sibling.
    """
    written = dropped = 0
    # every call's conflict ALTs, by site: a conflict ALT's names are never counted through any
    # call at its site (a copy of its record, a sibling half call, a no-call or filtered one)
    site_conflicts: dict[object, set[str]] = {}
    for v in variants:
        if not v.naming:
            continue
        mine = set(v.naming_conflict_alts)
        if v.naming_conflict:
            mine |= {a.upper() for a in (v.allele1, v.allele2) if a and a != NO_CALL_MARKER}
        if mine:
            site_conflicts.setdefault(_site_key(v), set()).update(mine)
    for v in variants:
        if not v.naming:
            continue
        if not any(
            a and a != NO_CALL_MARKER and a.upper() != (v.ref or "").upper()
            for a in (v.allele1, v.allele2)
        ):
            # a no-call or a reference-only record is read by no source: the names its
            # site's naming rejects are counted by the calls that are read, never by it
            continue
        own = {record for _allele, record in v.allele_records or ()}
        if not own and v.record_index is not None:
            own = {v.record_index}
        # an ALT that is the conflict on its own counts once, as the conflict, and no dropped
        # name (as a whole-call conflict); only its (record, ALT) pairs are skipped, so the
        # record's other ALT counts as in the split forms, and a sibling copy's entry for that
        # ALT names nothing either (a repeated record counts as one)
        lost = {
            (record, alt)
            for (record, alt) in v.naming
            if alt.upper() in v.naming_conflict_alts and record in own
        }
        conflict_alts = {alt.upper() for (_record, alt) in lost} | site_conflicts.get(
            _site_key(v), set()
        )
        if v.naming_conflict or lost:
            for (record, alt), named in v.naming.items():
                if record in own and (v.naming_conflict or (record, alt) in lost):
                    counted.update(
                        (record, r) for r, s in named.rejected.items() if s == "written"
                    )
            if v.naming_conflict:
                continue
        seen: dict[str, str] = {}
        # a merged record counts as its copied-ID split form: a written name rejected for one of
        # its ALTs is dropped for that ALT, though it names another ALT of the record, and only for
        # an ALT the call carries (the split form's record of an uncalled ALT is no call's own
        # record); a position-found name is counted for every ALT at the site, as the split form's
        # called record counts its uncalled sibling's
        carried = {a.upper() for a in (v.allele1, v.allele2) if a and a != NO_CALL_MARKER}
        merged = {
            r for (r, _a) in v.naming if r in own and sum(1 for (q, _b) in v.naming if q == r) > 1
        }
        for (record, alt), named in v.naming.items():
            if alt.upper() in conflict_alts:
                continue
            uncalled = record in merged and alt.upper() not in carried
            for rsid, source in named.rejected.items():
                if source != "written":
                    seen.setdefault(rsid, source)
                elif record in own and not uncalled and (record, rsid) not in counted:
                    counted.add((record, rsid))
                    written += 1
        # a listed rsID rejected for an ALT is counted as unbound, never as a
        # conflict (``listed_rsid_unbound``)
        dropped += sum(1 for s in seen.values() if s in ("gnomad", "clinvar"))
    return written, dropped


_BASES = frozenset("ACGT")


def _base_call_sites(v: Variant) -> set[tuple[str, int]]:
    """A single-base call's locus as written and trimmed; empty for any other call.

    A padded VCF call (``CG>CA``) is the single-base call ``_trimmed_snv``
    makes of it, at its trimmed site, whatever its genotype (``0/1``,
    ``1/1``). A padded call that names no ALT (a reference-only ``0/0``)
    has no single-base form and stays unchecked, as do indels.
    """
    chrom, pos = variant_locus(v)
    alleles = {a.upper() for a in (v.allele1, v.allele2) if a and a != NO_CALL_MARKER}
    if not alleles:
        return set()
    if v.ref is None or not v.ref_from_input:
        # A chip call: single bases only (never D/I).
        return {(chrom, pos)} if alleles <= _BASES else set()
    if len(v.ref) == 1:
        return {(chrom, pos)} if alleles | {v.ref.upper()} <= _BASES else set()
    trimmed = _trimmed_snv(v)
    if trimmed is None or trimmed.ref is None:
        return set()
    bases = {a.upper() for a in (trimmed.allele1, trimmed.allele2) if a and a != NO_CALL_MARKER}
    if not bases | {trimmed.ref.upper()} <= _BASES:
        return set()
    return {(chrom, pos), variant_locus(trimmed)}


def _base_placements(
    rows: Iterable[tuple[str, int, str, str, int, str, str]], build: str
) -> set[tuple[str, int]]:
    """An rsID's single-base identity placements on ``build``, as stored and trimmed."""
    places: set[tuple[str, int]] = set()
    for chrom, pos37, ref37, alt37, pos38, ref38, alt38 in rows:
        pos, ref, alt = (pos37, ref37, alt37) if build == BUILD_GRCH37 else (pos38, ref38, alt38)
        if not pos or not ref or not alt:
            continue
        at, r, a = trim_allele_pair(pos, ref.upper(), alt.upper())
        if len(r) == 1 and len(a) == 1 and {r, a} <= _BASES:
            chrom = normalize_chromosome(chrom)
            places |= {(chrom, pos), (chrom, at)}
    return places


def _identity_conflict_warning(
    withheld: int, dropped: int, build: str, *, partial: int = 0
) -> ReportWarning | None:
    """``identity_locus_conflict``: calls withheld whole, ALTs withheld alone, names dropped.

    A call whose name the identity table places at another locus reaches no source. An ALT of a
    joined or merged call whose own name it places at another locus is withheld alone; the
    call's other ALT keeps its findings. A written name dropped because the table places it on
    another ALT at the call's position leaves the call, and its findings, without it.
    """
    if not withheld and not dropped and not partial:
        return None
    parts = []
    if withheld:
        parts.append(
            f"{withheld} call(s) carry an rsID that the rsID identity table places elsewhere "
            f"on {build}, so no source annotated them."
        )
    if partial:
        parts.append(
            f"{partial} ALT(s) of a call carry an rsID that the rsID identity table places "
            f"elsewhere on {build}, so no source annotated those ALTs; the call's other ALT was "
            "still annotated."
        )
    if dropped:
        parts.append(
            f"{dropped} written rsID(s) were dropped because the rsID identity table places "
            f"them on another ALT at the same position on {build}; their calls were "
            "still annotated, without the rsID."
        )
    parts.append("A stale rsID, or coordinates converted from another build, usually causes this.")
    return ReportWarning(IDENTITY_LOCUS_CONFLICT, " ".join(parts), withheld + partial + dropped)


def _multiple_homozygous_plp(
    annotations: list[Annotation],
    thresholds: PlausibilityThresholds,
    *,
    rarity_afs: dict[int, float | None] | None = None,
) -> ReportWarning | None:
    """The ADR-0050 warning: several rare homozygous ClinVar P/LP calls (ADR-0073).

    Counts distinct autosomal variants, before any display filter, called
    homozygous for an allele whose ClinVar aggregate is Pathogenic or
    Likely pathogenic, and that gnomAD found rare by point outbred frequency
    ``max(af, af_popmax)``: below ``homozygous_max_af``, or an allele looked
    up in gnomAD and absent (``no_frequency``). Never uses FAF95, so singletons
    are evaluated on their point frequency rather than blinded into missing.
    A call gnomAD was not asked about (gnomAD not run, no identity table, or a
    GRCh37 translation that abstained) does not count: nothing says it is rare.
    """
    variants = set()
    for a in annotations:
        if not (
            a.source == "clinvar"
            and a.locus is not None
            and a.locus[0] in _AUTOSOMES
            and a.zygosity_code == HOMOZYGOUS
            and is_pathogenic_aggregate(a.clinvar_aggregate)
        ):
            continue
        rarity_af = rarity_afs.get(id(a)) if rarity_afs is not None else a.allele_frequency
        if (
            a.plausibility_reason == NO_FREQUENCY
            if rarity_af is None
            else rarity_af < thresholds.homozygous_max_af
        ):
            variants.add(a.locus)
    if len(variants) < MULTI_HOMOZYGOUS_PLP_THRESHOLD:
        return None
    return ReportWarning(
        "multiple_homozygous_plp",
        f"{len(variants)} variants are called homozygous for an allele ClinVar classifies "
        "as Pathogenic or Likely pathogenic, and are rare in gnomAD or absent from it. "
        "Several such calls in one file usually point to a genotyping or file "
        "problem rather than to findings; confirm any of them with an independent test.",
        len(variants),
    )


def _enrichment_keys(
    annotations: list[Annotation],
    build: str,
    identity: RsidIdentityAnnotator | None,
) -> list[tuple[Annotation, EnrichmentKey]]:
    """Pair each annotation with the GRCh38 key its enrichment is looked up by.

    The input-build key is ``(locus chrom, locus pos, locus_ref, allele)``.
    The allele is the annotation's ``alt``; an annotation without one (a
    GWAS row with no reported risk allele) uses the user's single carried
    non-reference allele, as the rsID-less position fallback always did,
    and gets no key when there is none or more than one. An allele equal
    to the reference has no variant to look up, except where the build's
    reference carries the variant allele (``reference_carries_alt``). GRCh38 keys are used as
    they are; GRCh37 keys go through the identity table; any other build
    gets no keys.
    """
    keyed: list[tuple[Annotation, EnrichmentKey]] = []
    for a in annotations:
        allele = _enrichment_allele(a)
        if (
            allele is None
            or a.locus is None
            or a.locus_ref is None
            or normalize_chromosome(a.locus[0]) not in _CANONICAL_CHROMOSOMES
        ):
            continue
        keyed.append((a, (a.locus[0], a.locus[1], a.locus_ref, allele)))
    if build == BUILD_GRCH38:
        return keyed
    if build == BUILD_GRCH37 and identity is not None and identity.is_ready():
        translated = identity.translate_to_grch38({key for _a, key in keyed})
        return [(a, translated[key]) for a, key in keyed if key in translated]
    return []


def _stamp_consequences(
    annotations: list[Annotation],
    transcripts: TranscriptAnnotator | None,
    build: str,
    *,
    mt_rcrs: bool,
) -> ConsequenceSummary | None:
    """Set each annotation's ``consequence`` from its own locus, REF and ALT (2.8).

    Only the findings' ALTs are looked up (the annotated VCF computes every
    record's). None, and nothing set, when the build's caches are not ready.
    """
    from allelix.consequence.report import (
        ConsequenceSummary,
        consequence,
        count_findings,
        lookup,
    )

    if transcripts is None or build not in ("GRCh38", "GRCh37"):
        return None
    cache = transcripts.open(build)
    if cache is None:
        return None
    gene_map = "MANE v1.5" if build == "GRCh38" else "MANE v1.5 / GENCODE 50lift37"
    summary = ConsequenceSummary(
        transcripts=gene_map,
        transcript_sets=[gene_map, "Ensembl 116 MT"],
        dropped_transcripts=transcripts.dropped(build),
    )
    keyed = []
    for a in annotations:
        if a.locus is None or a.locus[1] <= 0 or not a.locus_ref or not a.alt:
            continue
        ref, alt = a.locus_ref.upper(), a.alt.upper()
        if alt == ref or not set(ref) | set(alt) <= set("ACGT"):
            continue
        keyed.append((a, (a.locus[0], a.locus[1], ref, alt)))
    found = lookup(cache, (key for _a, key in keyed), summary, mt_rcrs=mt_rcrs)
    for a, key in keyed:
        entries = found.get(key)
        if entries:
            a.consequence = consequence(entries, key, a.gene)
    count_findings(cache, found, ((key, a.consequence is not None) for a, key in keyed), summary)
    return summary


def _record_csq(
    transcripts: TranscriptAnnotator | None,
    build: str,
    skip_mt: bool,
    *,
    ucsc_mito: tuple[bool, frozenset[str]] = (False, frozenset()),
    gnomad: GnomadAnnotator | None,
    alphamissense: AlphaMissenseAnnotator | None,
    cadd: CaddAnnotator | None,
    identity: RsidIdentityAnnotator | None,
    clinvar: ClinVarAnnotator | None,
) -> RecordCsq | None:
    """The annotated VCF's CSQ writer for ``build``; None when its transcript caches aren't ready.

    Its gnomAD, CADD and AlphaMissense values are looked up by the GRCh38
    key the analysis uses (ADR-0040). MT records get no CSQ where the
    file's MT is not the rCRS (``skip_mt``), nor where the parser leaves a
    record out as hg19's chrM (``ucsc_mito``: its decision and the names
    declared with the rCRS length), so the CSQ follows the analysis. The writer runs after this run
    has closed its sources, so the caller closes the writer's
    (``RecordCsq.close``) once the VCF is written.
    """
    from allelix.consequence.csq import Enricher, RecordCsq

    if transcripts is None or build not in ("GRCh38", "GRCh37"):
        return None
    cache = transcripts.open(build)
    if cache is None:
        return None
    enricher = Enricher(
        build,
        gnomad=gnomad,
        cadd=cadd,
        alphamissense=alphamissense,
        identity=identity,
        clinvar=clinvar,
    )
    return RecordCsq(
        cache,
        enricher,
        mt_rcrs=not skip_mt,
        drop_ucsc_mito=ucsc_mito[0],
        rcrs_mito_names=ucsc_mito[1],
    )


def _vcf_csq_will_query_enrichment(file_path: Path, csq: RecordCsq) -> bool:
    """Return True iff ``render_vcf``'s ``RecordCsq`` will query enrichment caches.

    Streams ALT-bearing data rows after ``#CHROM`` through
    ``csq._entries(..., count_stats=False)`` in bounded batches and stops on
    the first GRCh38-resolvable CSQ key, matching ``Enricher.lookup`` without
    mutating ``csq.stats`` or querying gnomAD/AlphaMissense/CADD.
    """
    enricher = csq.enricher
    if enricher is None:
        return False
    if enricher.build == BUILD_GRCH38:
        identity = None
    elif (
        enricher.build == BUILD_GRCH37
        and enricher.identity is not None
        and enricher.identity.is_ready()
    ):
        identity = enricher.identity
    else:
        return False

    from allelix.parsers.vcf import _open_vcf, is_data_line
    from allelix.reports.vcf import _csq_record

    batch_keys: set[tuple[str, int, str, str]] = set()
    seen_chrom = False
    record_index = 0
    with _open_vcf(file_path) as fh:
        for raw_line in fh:
            if not seen_chrom:
                if raw_line.startswith("#CHROM"):
                    seen_chrom = True
                continue
            if not is_data_line(raw_line.rstrip("\n").rstrip("\r")):
                continue
            rec = _csq_record(raw_line, record_index, {})
            record_index += 1
            if rec is None:
                continue
            entries = csq._entries(rec, count_stats=False)
            if not any(entries):
                continue
            if identity is None:
                return True
            for alt, alt_entries in zip(rec.alts, entries, strict=False):
                if alt_entries:
                    batch_keys.add((rec.chrom, rec.pos, rec.ref.upper(), alt.upper()))
            if len(batch_keys) >= 500:
                if identity.translate_to_grch38(batch_keys):
                    return True
                batch_keys.clear()
    return bool(batch_keys and identity is not None and identity.translate_to_grch38(batch_keys))


def _enrich(
    keyed: list[tuple[Annotation, EnrichmentKey]],
    gnomad: GnomadAnnotator | None,
    alphamissense: AlphaMissenseAnnotator | None,
    cadd: CaddAnnotator | None,
    *,
    rarity_afs: dict[int, float | None] | None = None,
) -> list[Annotator]:
    """Stamp gnomAD AF, AlphaMissense and CADD by GRCh38 key.

    When ``rarity_afs`` is passed, populates it with each annotation's point
    outbred frequency ``max(af, af_popmax)`` (ADR-0073) for rarity and
    plausibility checks while ``Annotation.allele_frequency`` keeps global AF.
    Returns the enrichment sources that were queried, for provenance.
    """
    from allelix.annotators.gnomad import point_outbred_af

    used: list[Annotator] = []
    if not keyed:
        return used
    keys = {key for _a, key in keyed}
    if gnomad is not None and gnomad.is_ready():
        used.append(gnomad)
        full_freqs = gnomad.bulk_lookup_enrichment_frequencies_by_position(keys)
        for a, key in keyed:
            row = full_freqs.get(key)
            if row is None:
                a.allele_frequency = None
                a.gnomad_faf95 = None
                if rarity_afs is not None:
                    rarity_afs[id(a)] = None
            else:
                af, af_popmax, faf95_max = row
                a.allele_frequency = af
                a.gnomad_faf95 = faf95_max
                if rarity_afs is not None:
                    rarity_afs[id(a)] = point_outbred_af(af, af_popmax)
    if alphamissense is not None and alphamissense.is_ready():
        used.append(alphamissense)
        scores = alphamissense.bulk_lookup_by_position(keys)
        for a, key in keyed:
            hit = scores.get(key)
            if hit is not None:
                a.am_pathogenicity, a.am_class = hit
    if cadd is not None and cadd.is_ready():
        used.append(cadd)
        phreds = cadd.bulk_lookup(keys)
        for a, key in keyed:
            a.cadd_phred = phreds.get(key)
    return used


def _with_trimmed_matches(
    stats: VcfQualityStats | None, clinvar_counts: dict[str, int]
) -> VcfQualityStats | None:
    """The VCF stats with the ClinVar annotator's trimmed matches and REF mismatches."""
    if stats is not None:
        stats.trimmed_matches = clinvar_counts.get("trimmed_matches", 0)
        stats.clinvar_ref_mismatches += clinvar_counts.get("ref_mismatches", 0)
    return stats


def _read_vendor_probe_pages(annotators: list[Annotator], parser: GenotypeParser) -> None:
    """SNPedia reads 23andMe's own i-probe pages for a file the 23andMe parser read.

    The exact parser, not a subclass: Genes for Good writes 23andMe-style
    files, but its ``i`` IDs are not 23andMe's probes.
    """
    from allelix.annotators.snpedia import SNPediaAnnotator
    from allelix.parsers.twentythreeandme import TwentyThreeAndMeParser

    for annotator in annotators:
        if isinstance(annotator, SNPediaAnnotator):
            annotator.read_vendor_probe_pages(parser.name == TwentyThreeAndMeParser.name)


def _wire_allele_evidence(
    annotators: list[Annotator], gnomad: GnomadAnnotator | None
) -> list[bool]:
    """Give ClinVar gnomAD's own-rsID alleles as evidence for this run.

    Only an enabled, ready gnomAD; its coordinates are GRCh38, so other builds
    get nothing. Each (rsID, locus) is looked up once. Returns a one-item list
    that turns True when gnomAD is first queried, hit or empty, so the report
    records gnomAD as used (ADR-0049).
    """
    from allelix.annotators.clinvar import ClinVarAnnotator

    queried = [False]
    provider = None
    if gnomad is not None and gnomad.is_ready():
        seen: dict[tuple[str, str, int], frozenset[str]] = {}

        def provider(v: Variant) -> frozenset[str]:
            if v.build != BUILD_GRCH38 or not is_rsid(v.rsid):
                return frozenset()
            chrom, pos = variant_locus(v)
            key = (v.rsid, chrom, pos)
            if key not in seen:
                queried[0] = True
                seen[key] = frozenset(
                    a.upper()
                    for c, p, ref, alt in gnomad.bulk_resolve_coordinates({v.rsid}).get(v.rsid, [])
                    if (c, p) == (chrom, pos) and len(ref) == 1 and len(alt) == 1
                    for a in (ref, alt)
                )
            return seen[key]

    reset_gnomad = getattr(gnomad, "reset_queried", None)
    if callable(reset_gnomad):
        reset_gnomad()
    for annotator in annotators:
        if isinstance(annotator, ClinVarAnnotator):
            annotator.set_allele_evidence_provider(provider)
        rare_provider = getattr(annotator, "rare_allele_provider", None)
        reset_usage = getattr(rare_provider, "reset_usage", None)
        if callable(reset_usage):
            reset_usage()
        gaf_cache = getattr(annotator, "genome_af_cache", None)
        reset_gaf = getattr(gaf_cache, "reset_queried", None)
        if callable(reset_gaf):
            reset_gaf()
    return queried


def _unchecked_calls(
    clinvar: ClinVarAnnotator | None,
    variants: list[Variant],
    conflict_ids: set[int],
    placement: PlacementStats | None,
    build: str,
    split_withheld: Sequence[SplitSiteWithheld] = (),
    split_names: Sequence[tuple[str, ...]] = (),
    *,
    partial: Sequence[Variant] = (),
    hv_vendor_probes: Sequence[Variant] = (),
) -> list[UncheckedCall]:
    """The calls the run could not check, each with its ClinVar P/LP gene if any.

    ClinVar keeps the calls it did not fully check (foreign or unknown
    alleles, vendor probes, vendor-probe D/I calls), with the gene of a P/LP
    row at the locus or None; identity conflicts and unplaced rsID-list rows
    never reach it, so their rsIDs are looked up there (``plp_genes``). An
    unplaced D/I row is left to the D/I naming, which already names it.
    ``own_plp`` (2.6.2) says ClinVar classifies the call's own rsID P/LP: the
    lookup's answer for those, and one lookup for the foreign- and
    unknown-allele calls, whose gene is a row's at the locus. A vendor probe
    has no rsID, and a D/I call named by position has no P/LP row of its own.
    A split site whose records contradict each other (``split_withheld``,
    2.7.1) carries the gene of ClinVar's P/LP row at its position for an ALT
    its records carry (``plp_at_sites``), under each rsID its records name,
    or, with none, under that row's rsID, or its locus when the row has none
    (then the row and its gene are given as evidence). The names are
    ``split_names``, one tuple per withheld site, in order: the rsIDs its
    records write, then the high-value rsIDs placed there with its REF
    (``attribution.site_names``, the rule extract uses too); a site named
    under a high-value rsID is not also named by its locus.
    """
    from allelix.annotators._placement import DI_CALL, UNPLACED_WORDS
    from allelix.reports.high_value import (
        UNCHECKED_DI_CALL,
        UNCHECKED_FOREIGN_ALLELES,
        UNCHECKED_IDENTITY_CONFLICT,
        UNCHECKED_PLACED_ELSEWHERE,
        UNCHECKED_SPLIT_SITE,
        UNCHECKED_UNKNOWN_ALLELES,
        UNCHECKED_UNPLACED,
        UNCHECKED_VENDOR_PROBE,
        UncheckedCall,
    )

    entries_fn = getattr(clinvar, "unchecked_entries", None)
    if clinvar is not None and callable(entries_fn):
        raw_entries: list[tuple[str, str, str, str | None, str, str, int]] = list(entries_fn())
    else:
        kept = clinvar.unchecked() if clinvar is not None else {}
        loci_fn = getattr(clinvar, "unchecked_loci", None)
        kept_loci: dict[tuple[str, str], tuple[str, int]] = loci_fn() if callable(loci_fn) else {}
        raw_entries = [
            (
                site,
                reason,
                call,
                gene,
                detail,
                kept_loci.get((site, reason), ("", 0))[0],
                kept_loci.get((site, reason), ("", 0))[1],
            )
            for (site, reason), (call, gene, detail) in kept.items()
        ]
    allele_reasons = {
        UNCHECKED_FOREIGN_ALLELES,
        UNCHECKED_UNKNOWN_ALLELES,
        UNCHECKED_PLACED_ELSEWHERE,
    }
    own_plp = (
        clinvar.plp_genes(
            {site for site, reason, *_rest in raw_entries if reason in allele_reasons},
            build,
        )
        if clinvar is not None
        else {}
    )
    calls = [
        UncheckedCall(
            site,
            call,
            reason,
            detail=detail,
            # The row at a placed-elsewhere call's locus is another variant's:
            # only the call's own rsID's P/LP gene counts.
            plp_gene=own_plp.get(site) if reason == UNCHECKED_PLACED_ELSEWHERE else gene,
            own_plp=reason in allele_reasons and site in own_plp,
            chromosome=chrom,
            position=pos,
        )
        for site, reason, call, gene, detail, chrom, pos in raw_entries
    ]
    conflicts = [v for v in variants if id(v) in conflict_ids]
    # an ALT withheld alone is named as the same record alone is: under its own rsID that the
    # identity table places at another locus (the first in rsID order), with that rsID's gene
    alone = [(v, rsid, alt) for v in partial for rsid, alt in _conflict_alt_names(v)]
    unplaced = placement.unplaced_rows if placement is not None else {}
    genes = (
        clinvar.plp_genes({v.rsid for v in conflicts} | {rsid for _v, rsid, _a in alone}, build)
        if clinvar is not None
        else {}
    )
    unplaced_genes = (
        clinvar.plp_genes(unplaced, placement.build)
        if clinvar is not None and placement is not None
        else {}
    )
    calls.extend(
        UncheckedCall(
            v.rsid,
            v.genotype,
            UNCHECKED_IDENTITY_CONFLICT,
            detail=f"{v.chromosome}:{v.position} on {build}",
            plp_gene=genes.get(v.rsid),
            own_plp=v.rsid in genes,
        )
        for v in conflicts
    )
    calls.extend(
        UncheckedCall(
            rsid,
            v.genotype,
            UNCHECKED_IDENTITY_CONFLICT,
            detail=f"{v.chromosome}:{v.position} on {build}",
            plp_gene=genes.get(rsid),
            own_plp=rsid in genes,
            withheld_alt=alt,
        )
        for v, rsid, alt in alone
    )
    calls.extend(
        UncheckedCall(
            rsid,
            call,
            UNCHECKED_UNPLACED,
            detail=UNPLACED_WORDS[reason],
            plp_gene=unplaced_genes.get(rsid),
            own_plp=rsid in unplaced_genes,
        )
        for rsid, (call, reason) in unplaced.items()
        if reason != DI_CALL
    )
    # A withheld site is named where ClinVar holds a P/LP row at its position
    # for an ALT its records carry, whatever rsIDs they name (2.7.1);
    # a high-value rsID is named by ``unchecked_sites`` in any case, written
    # or found by placement.
    # One answer per withheld site, in order: two groups at one position
    # never lend each other their evidence.
    evidence = (
        clinvar.plp_at_sites([(w.chromosome, w.alleles) for w in split_withheld], build)
        if clinvar is not None
        else [None for _ in split_withheld]
    )
    named = list(split_names) or [w.rsids for w in split_withheld]
    for w, found, names in zip(split_withheld, evidence, named, strict=True):
        row_rsid, gene = found if found is not None else ("", None)
        # The P/LP row named as evidence when it is not the site's own rsID's:
        # by its rsID, or by its locus when it has none, with its gene.
        row_name = row_rsid or f"{w.chromosome}:{w.position}"
        evidence_text = f"{row_name} ({gene})" if gene else row_name
        # The names after the rsIDs its records write: placed there with its REF.
        extra = [rsid for rsid in names if rsid not in w.rsids]
        for rsid in names:
            own = gene is not None and rsid == row_rsid
            calls.append(
                UncheckedCall(
                    rsid,
                    w.call,
                    UNCHECKED_SPLIT_SITE,
                    detail="" if own or gene is None else evidence_text,
                    plp_gene=gene,
                    own_plp=own,
                )
            )
        if w.rsids or gene is None or row_rsid in extra:
            continue
        if row_rsid:
            # Named under the P/LP row's own rsID: that rsID is its own P/LP.
            calls.append(
                UncheckedCall(row_rsid, w.call, UNCHECKED_SPLIT_SITE, plp_gene=gene, own_plp=True)
            )
        elif not extra:
            # A row without an rsID: the site is named by its locus, and the
            # row and its gene are the evidence, not the site's own gene. A
            # site already named under a high-value rsID is not named again.
            calls.append(
                UncheckedCall(
                    row_name, w.call, UNCHECKED_SPLIT_SITE, detail=evidence_text, plp_gene=gene
                )
            )
    if hv_vendor_probes:
        existing_idx: dict[tuple[str, str, str, int], int] = {}
        for idx, c in enumerate(calls):
            norm_c = normalize_chromosome(c.chromosome) if c.chromosome else ""
            existing_idx[(c.site, c.reason, norm_c, c.position)] = idx

        grouped_probes: dict[tuple[str, str, str, int], set[str]] = {}
        for v in hv_vendor_probes:
            reason = UNCHECKED_DI_CALL if v.is_di_call else UNCHECKED_VENDOR_PROBE
            norm_chrom = normalize_chromosome(v.chromosome) if v.chromosome else ""
            grouped_probes.setdefault((v.rsid, reason, norm_chrom, v.position), set()).add(
                v.genotype
            )

        for key, genotypes in sorted(grouped_probes.items()):
            site, reason, chrom, pos = key
            if key in existing_idx:
                prev = calls[existing_idx[key]]
                merged = set(genotypes)
                if prev.call:
                    merged.update(part.strip() for part in prev.call.split(";") if part.strip())
                merged_call = "; ".join(sorted(merged))
                if merged_call != prev.call:
                    calls[existing_idx[key]] = replace(prev, call=merged_call)
                continue
            calls.append(
                UncheckedCall(
                    site,
                    "; ".join(sorted(genotypes)),
                    reason,
                    chromosome=chrom,
                    position=pos,
                )
            )
    return calls


def _probe_classes(
    clinvar: Annotator | None, clinvar_counts: dict[str, int], build: str
) -> dict[str, int] | None:
    """ADR-0051: the array calls ClinVar never matches at aggregate-P/LP sites."""
    if clinvar is None or not clinvar.serves_build(build):
        return None
    return {
        "i_probes_at_plp_loci": clinvar_counts.get("i_probes_at_plp_loci", 0),
        "di_calls_at_plp_rsids": clinvar_counts.get("di_calls_at_plp_rsids", 0),
        "foreign_allele_calls_at_plp_loci": clinvar_counts.get(
            "foreign_allele_calls_at_plp_loci", 0
        ),
        "unknown_allele_calls_at_plp_loci": clinvar_counts.get(
            "unknown_allele_calls_at_plp_loci", 0
        ),
    }


def _record_rows(
    with_ref: list[Variant],
    recovered: list[Variant],
    annotations_by_key: dict[tuple[str, int, str, str], list[Annotation]],
    rows: dict[tuple[str, int, str, str], set[int]],
    record_recovered: dict[int, str],
    pair_records: set[int] | frozenset[int] = frozenset(),
) -> None:
    """Note, for ``--vcf-out``, what each record's own call earns it.

    A call carries the alleles its genotype names; a no-call carries none.
    A record is kept for a key that has annotations when its call carries
    that allele (the call was annotated there too). A record whose call
    carries an allele and whose rsID this batch recovered keeps that rsID,
    by record: an rsID-wide map would lend one record's alleles to another.
    Other records at the same key, such as a low-quality or hom-ref
    duplicate, get nothing.
    """
    own_keys = _split_record_keys(with_ref)
    for v in with_ref:
        if v.record_index is None:
            continue
        for allele in {v.allele1, v.allele2} - {NO_CALL_MARKER}:
            key = (v.chromosome, v.position, cast("str", v.ref), allele)
            key = own_keys.get((key, v.record_index), key)
            if key in annotations_by_key:
                rows.setdefault(key, set()).add(cast("int", _allele_record(v, allele)))
    for v in recovered:
        if v.split_site is not None and v.split_site.two_rsids:
            # Its records are named one by one, below; a merged record keeps
            # its ID, and is named by position again when read.
            continue
        # A call left with no rsID never writes an empty ID: its record keeps
        # its own ID column.
        if v.record_index is not None and v.rsid and {v.allele1, v.allele2} - {NO_CALL_MARKER}:
            record_recovered[v.record_index] = v.rsid
    # A merged split pair is one rsID's call, recovered or named by one of its
    # records: each record whose ALT that rsID names carries it (``pair_records``:
    # the pairs whose ID columns do not both name it already); the filter below
    # keeps it off a record whose ALT it does not name, and off one whose ID
    # column already is it.
    # A pair whose ALTs two rsIDs name gives each record its own ALT's rsID
    # where its ID column is not already exactly that rsID (found by
    # position, or written as another ID such as ``tag;RS1``), so the file
    # reads back as two named records of one call.
    for v in with_ref:
        records = [record for _allele, record in v.allele_records or ()]
        site = v.split_site
        if site is not None and site.two_rsids:
            if records:
                raw = {r.index: r.raw_id for r in site.records}
                for binding in site.alleles:
                    # A name the identity table rejected is never written: its
                    # record keeps its own ID.
                    if (
                        binding.rsid
                        and not binding.rejected
                        and raw.get(binding.record) != binding.rsid
                    ):
                        record_recovered[binding.record] = binding.rsid
            continue
        if v.rsid and records and set(records) <= pair_records:
            for record in records:
                record_recovered[record] = v.rsid
    # A name that is one of a record's own listed rsIDs is never recovered:
    # the record keeps its list as written.
    lists: dict[int, set[str]] = {}
    for v in [*with_ref, *recovered]:
        if v.split_site is not None:
            for r in v.split_site.records:
                if ";" in r.raw_id:
                    lists[r.index] = set(vcf_listed_rsids(r.raw_id, r.alt))
        elif v.record_index is not None and v.listed_rsids:
            lists[v.record_index] = set(v.listed_rsids)
    # A record whose own written rsID the naming chain kept is never rewritten
    # to another name, though its call is named by another ALT's; its own rsID
    # is still stamped (a pair's records, ``tag;RS1`` as ``rs1``; 2.7.1).
    kept = {r: x for v in [*with_ref, *recovered] for r, x in v.naming_kept.items()}
    # Nor is a name the identity table places at another locus ever written there as
    # recovered. ClinVar's own rsID placed only on another ALT of the site still names its
    # ALT, and is written there (ADR-0063's amendment).
    elsewhere = {
        (key[0], rsid)
        for v in [*with_ref, *recovered]
        for key, named in (v.naming or {}).items()
        for rsid in named.rejected
        if rsid in named.foreign or named.source in ("", "written", "listed")
    }
    # A recovered rsID is written only into a record one of whose own ALTs
    # the chain names by it: a pair's one name never goes onto the record of
    # an ALT it does not name.
    own: dict[int, set[str]] = {}
    for v in [*with_ref, *recovered]:
        for (record, _alt), named in (v.naming or {}).items():
            own.setdefault(record, set()).update({named.rsid} - {""})
    # A record whose ID column already is the name is not rewritten, so it gets
    # no ALLELIX_ORIGINAL_ID (nor ALLELIX_SOURCE_ID).
    raw = {
        r.index: r.raw_id
        for v in [*with_ref, *recovered]
        if v.split_site is not None
        for r in v.split_site.records
    }
    for record, name in list(record_recovered.items()):
        if (
            raw.get(record) == name
            or name in lists.get(record, ())
            or (record in kept and name != kept[record])
            or (record, name) in elsewhere
            or (record in own and name not in own[record])
        ):
            del record_recovered[record]


def _split_record_keys(
    calls: Iterable[Variant],
) -> dict[tuple[tuple[str, int, str, str], int | None], tuple[str, int, str, str]]:
    """Each split-site ALT's key in the site's frame, mapped to its record's own REF and ALT.

    A split site is read in the frame of its longest REF, but each record
    writes the REF its own ALT needs (``GAC>G`` beside ``GA>G``, ``G>A``
    beside ``GT>G``): the annotated VCF finds a record's findings by that
    record's REF and ALT as written. A merged record's ALTs are in its frame
    already and are not mapped. Each entry is keyed by the frame key and the
    split call's own record (its findings' ``call_index``), so a lone record
    at the same frame key, as an unsorted file can have, is never re-keyed.
    """
    out: dict[tuple[tuple[str, int, str, str], int | None], tuple[str, int, str, str]] = {}
    for v in calls:
        site = v.split_site
        if site is None or v.ref is None or not v.allele_records:
            continue
        own = {r.index: r for r in site.records if "," not in r.alt}
        for allele, index in v.allele_records:
            record = own.get(index)
            if record is None:
                continue
            frame = (v.chromosome, v.position, v.ref, allele)
            written = (v.chromosome, v.position, record.ref.upper(), record.alt.upper())
            if frame != written:
                out[(frame, v.record_index)] = written
    return out


def _allele_record(v: Variant, allele: str | None) -> int | None:
    """The record of ``v`` that carries ``allele``: its own, or a split site's (ADR-0062)."""
    for carried, record in v.allele_records or ():
        if carried == allele:
            return record
    return v.record_index


def _record_for(
    a: Annotation,
    by_index: dict[int, Variant],
    by_locus: dict[tuple[str, int], list[Variant]],
    by_rsid: dict[str, Variant],
) -> Variant | None:
    """The input record an annotation belongs to, for ``--vcf-out``.

    The record whose call produced it (``record_index``, ADR-0062), so the
    writer files it under that record's own REF: two records at one
    position can carry one ALT on different REFs (``G>A`` and ``GA>A``).
    Without a record number, found by the annotation's locus: among the
    records there, those that carry the annotation's allele (all of them
    when none does, as a GWAS effect allele need not be carried), then the
    one with the annotation's rsID when several remain. An annotation
    without a locus falls back to its rsID.
    """
    if a.record_index is not None and a.record_index in by_index:
        return by_index[a.record_index]
    if a.locus is None:
        return by_rsid.get(a.rsid)
    at_locus = by_locus.get(a.locus, [])
    hits = [v for v in at_locus if a.alt in (v.allele1, v.allele2)] or at_locus
    if len(hits) > 1:
        hits = [v for v in hits if v.rsid and v.rsid == a.rsid] or hits
    return hits[0] if hits else None


@contextlib.contextmanager
def _cleanup_on_exit() -> Iterator[contextlib.ExitStack]:
    """Attempt every registered cleanup without replacing a primary error."""
    stack = contextlib.ExitStack()
    try:
        yield stack
    except BaseException:
        # ExitStack still attempts every close. Cleanup must not replace the
        # computation failure (including an interrupt) already being raised.
        with contextlib.suppress(BaseException):
            stack.close()
        raise
    else:
        stack.close()


@contextlib.contextmanager
def _owned_annotators(owners: Iterable[Annotator | None]) -> Iterator[dict[int, Annotator]]:
    """Close each per-run owner once, preserving a primary computation error."""
    with _cleanup_on_exit() as stack:
        entered: dict[int, Annotator] = {}
        for owner in owners:
            if owner is not None and id(owner) not in entered:
                entered[id(owner)] = stack.enter_context(owner)
        yield entered


def run_analysis(
    file_path: Path,
    parser: GenotypeParser,
    annotators: list[Annotator],
    skipped_count_provider: Callable[[], int] = lambda: 0,
    *,
    build_override: str | None = None,
    gnomad: GnomadAnnotator | None = None,
    alphamissense: AlphaMissenseAnnotator | None = None,
    cadd: CaddAnnotator | None = None,
    identity: RsidIdentityAnnotator | None = None,
    transcripts: TranscriptAnnotator | None = None,
    clinvar_resolver: ClinVarAnnotator | None = None,
    plausibility: PlausibilityThresholds = DEFAULT_THRESHOLDS,
    high_value_rsids: set[str] | None = None,
    panel_rsids: frozenset[str] | None = None,
    collect_vcf_write_inputs: bool = False,
    resource_owners: Iterable[Annotator] = (),
    progress_callback: Callable[[int], None] | None = None,
) -> AnalysisResult:
    """Stream the file once; batch-annotate; return a fully-populated result.

    Two phases over a single pass through the parser:

      Phase 1 — Build decision (ADR-0044), before any annotation:
      ``decide_file_build`` reads the evidence the file carries (contig
      lengths, or known-SNP positions from a whole-file pre-scan) and
      either decides the build or raises ``BuildDecisionError``.

      Phase 2 — Batched annotation. Each variant, with its build set to
      the decided build, is appended to a batch buffer of `_BATCH_SIZE`
      variants.
      On every fill, the buffer is handed to each ready rsID-based
      annotator's `batch_annotate()` and cleared. EOF flushes the
      final partial batch.

    `high_value_rsids`, when supplied, collects variants whose rsID
    matches into `AnalysisResult.hv_variants` during the same pass —
    avoiding a second iteration of the parser for high-value no-call
    detection.

    Enrichment (gnomAD / AlphaMissense / CADD) runs after the streaming
    phase ends; those annotators already do bulk lookups against the
    collected annotation set.

    `plausibility` holds the allele-frequency cut-offs for the
    zygosity x gnomAD plausibility flag (ADR-0041), applied after gnomAD
    enrichment.

    `build_override` short-circuits the decision: every variant gets
    that build. When contig lengths decided, the known-SNP positions met
    during the pass are checked afterwards; a contradiction raises
    ``BuildDecisionError`` before anything is returned or written.

    All active annotators, optional providers and ``resource_owners`` are
    owned from before metadata/build work through result construction.
    Each distinct object closes once per run, including on failure.
    Ownership does not activate an annotator or acquire its resources.
    Direct callers must supply callback-only providers in ``resource_owners``;
    arbitrary callback closures are not inspected. The CLI supplies its
    complete registry, including skipped providers used by other sources.
    """
    from allelix.parsers.vcf import VcfParser

    with _owned_annotators(
        chain(
            annotators,
            (gnomad, alphamissense, cadd, identity, transcripts, clinvar_resolver),
            resource_owners,
        )
    ) as owners:
        bound = [owners[id(a)] for a in annotators]
        _read_vendor_probe_pages(bound, parser)
        # True once ClinVar's lazy evidence lookup has queried gnomAD.
        gnomad_queried = _wire_allele_evidence(
            bound, cast("GnomadAnnotator", owners[id(gnomad)]) if gnomad is not None else None
        )
        metadata = parser.get_metadata(file_path)
        decision = decide_file_build(
            parser, file_path, metadata, override=build_override, place_rows=True
        )
        placement: PlacementStats | None = None
        if decision.source == SOURCE_RSID_PLACEMENT:
            if identity is None or not identity.is_ready():
                raise NoPositionsError(
                    f"Cannot use {display_filename(file_path)}: the file has no positions, so "
                    "Allelix places its rsIDs from the rsID identity table, which is not "
                    "installed. Install it (allelix db update) and run it again."
                )
            placement = PlacementStats(build=decision.build)
        is_array = not isinstance(parser, VcfParser)
        di_calls = 0

        annotations: list[Annotation] = []
        hv_variants: list[Variant] = []
        hv_set: set[str] = high_value_rsids or set()
        # rsIDs the input file actually carries that are in the
        # supplied panel. Only collected when ``panel_rsids`` is non-empty
        # (so a normal analyze run has zero overhead). Filtered at insert
        # so a 600k-variant input contributes ~panel-size memory, not
        # 600k rsids.
        genotyped_panel: set[str] = set()
        # First-occurrence genotype for panel members. VCF explicit observations
        # replace the whole tuple below, including non-yielded reference/FILTER rows.
        panel_genotypes_map: dict[str, str] = {}
        no_call_panel: set[str] = set()
        # Per-run diagnostic totals for ref-None and
        # rsidless variants reaching the annotator phase. Used by the CLI
        # to emit the "strand-aware inactive" info line and the
        # "GRCh38 rsID-less undercount" warning.
        no_ref_total = 0
        rsidless_total = 0
        total = 0
        effective_build = decision.build
        # Known-SNP records met during the pass; only kept when contig lengths
        # decided (with or without --build), so check_late_seeds can compare
        # them with the decision.
        late_seeds: list[Variant] = []
        track_seeds = needs_late_seeds(decision)
        mt_skipped = 0
        # Coords for rsIDs the pipeline resolved on the fly (real-world VCFs from
        # variant callers emit ID=.). Only needed to populate
        # ``VcfWriteInputs.recovered_rsids`` for the annotated-VCF writer
        # (enrichment uses ``_enrichment_keys`` per ADR-0040); omitting it on
        # HTML/JSON runs avoids retaining millions of resolved entries in memory
        # on 30x WGS inputs.
        resolved_coords: dict[str, tuple[str, int, str, str]] | None = (
            {} if collect_vcf_write_inputs else None
        )
        # annotation dict keyed by (chrom, pos, ref, alt) for the
        # annotated-VCF writer. Populated per batch inside ``_flush`` when
        # ``collect_vcf_write_inputs`` is True. Values are references to the
        # Annotation objects in ``annotations`` — enrichment mutations
        # (gnomAD AF, AlphaMissense, CADD) that happen after streaming are
        # visible through these refs without a per-annotation copy.
        vcf_annotations_by_key: dict[tuple[str, int, str, str], list[Annotation]] = {}
        # For each key above, and each key whose rsID was recovered, the
        # input records (``Variant.record_index``) whose call carries that
        # allele: the writer stamps only those (2.5.2). A duplicate record
        # at the same key that gave no such call borrows nothing.
        vcf_record_rows: dict[tuple[str, int, str, str], set[int]] = {}
        # The rsID recovered for a record's own call, by record (2.5.2).
        vcf_record_recovered: dict[int, str] = {}
        # What names each split-site ALT, by (record, ALT): its binding's
        # rsID, or "" where nothing names it or the name was rejected.
        vcf_csq_bindings: dict[tuple[int, str], str] = {}
        vcf_csq_rejected: dict[tuple[int, str], str] = {}

        clinvar_active = next((a for a in bound if a.name == "clinvar"), None)
        clinvar_dep = (
            clinvar_active
            if clinvar_active is not None
            else (owners[id(clinvar_resolver)] if clinvar_resolver is not None else None)
        )
        pharmgkb_annotator = next((a for a in bound if a.name == "pharmgkb"), None)
        star_half_variants: list[Variant] = []
        unplaced_contig_calls = 0

        # The shared attribution of VCF records to panel and high-value rsIDs
        # (``allelix.attribution``): each rsID's placements on the effective
        # build and the rsIDs placed at each locus. Filled before streaming.
        attr_placements: Placements = {}
        attr_index: dict[Locus, frozenset[str]] = {}

        def _speaks_for(v: Variant, wanted: set[str] | frozenset[str]) -> set[str]:
            """The requested rsIDs a streamed call stands for (VCF: placement and REF)."""
            if not v.ref_from_input:
                # Array and text-chip input (no REF): by ID, as annotation
                # matches such files (since 2.5.2).
                return {v.rsid} if v.rsid in wanted else set()
            return attributed_rsids(
                wanted, v.chromosome, v.position, v.ref, v.rsid, attr_placements, attr_index
            )

        batch_buf: list[Variant] = []
        ploidy_contradictions = _PloidyContradictions()
        # Reference calls rebuilt at ClinVar's reference-carried sites. They
        # keep their record's number for the findings (ADR-0062), but the
        # annotated VCF stamps reference records by ``reference_rows`` only
        # (ADR-0059), never as a record's own call.
        rebuilt_calls: set[int] = set()
        # The input records those reference calls were rebuilt from.
        rebuilt_records: set[int] = set()
        identity_conflict_total = 0
        # of those, the ALTs of a joined or merged call that are the conflict alone
        identity_partial_total = 0
        # written names dropped from calls that still go on (``_reject_misplaced``)
        identity_name_dropped_total = 0
        listed_unbound_total = 0
        listed_unnamed_total = 0
        position_dropped_total = 0
        listed_seen: set[tuple] = set()
        unnamed_seen: set[tuple] = set()
        # each input record's rejected written names counted so far (``_reject_misplaced``)
        rejected_seen: set[tuple[int, str]] = set()
        # identity-conflict calls (``id()`` of the
        # conflicts in ``conflict_ids``), named later where it matters.
        unchecked_variants: list[Variant] = []
        conflict_ids: set[int] = set()
        # the joined or merged calls with an ALT withheld alone, named like their record alone
        partial_variants: list[Variant] = []

        def _flush() -> None:
            if not batch_buf:
                return
            # By object: resolution may replace a call with two (a split pair
            # whose ALTs name two rsIDs), and those new calls' rsIDs are recovered.
            # A listed call's rsID before resolution came only from its list, so
            # a name resolution gives it is recovered and stamped.
            ids_before = (
                {id(v): "" if v.listed_rsids else v.rsid for v in batch_buf}
                if collect_vcf_write_inputs
                else {}
            )
            # REF population and rsID-less resolution are one shared
            # step (ClinVar, identity table, gnomAD), the same for every
            # command that needs rsIDs. See allelix.annotators._resolution.
            resolve_targets = [v for v in batch_buf if not _is_unplaced_contig(v)]
            unplaced_listed = [
                v
                for v in batch_buf
                if _is_unplaced_contig(v)
                and (
                    v.listed_rsids
                    or (
                        v.split_site is not None
                        and any(";" in r.raw_id for r in v.split_site.records)
                    )
                )
            ]
            if resolve_targets:
                resolve_batch(
                    resolve_targets,
                    clinvar=cast("ClinVarAnnotator | None", clinvar_dep),
                    gnomad=gnomad,
                    identity=identity,
                    resolved_coords=resolved_coords,
                )
            if unplaced_listed:
                from allelix.annotators._resolution import _resolve_positions

                # Enforce shared listed-ID allele binding on unplaced contigs so
                # multi-ALT ``rs1;rs2`` records never guess by list order, while
                # keeping single-rsID unplaced calls exempt from canonical rejection.
                _resolve_positions(
                    unplaced_listed,
                    clinvar=None,
                    gnomad=None,
                    identity=identity,
                    resolved_coords=None,
                )
            # High-value rsID match runs AFTER resolution so a variant
            # entering as ID=. that resolves to a high-value rsID is still
            # caught.
            if hv_set:
                for v in batch_buf:
                    for target in _speaks_for(v, hv_set):
                        hv_variants.append(v if v.rsid == target else replace(v, rsid=target))
            if panel_rsids:
                for v in batch_buf:
                    for target in _speaks_for(v, panel_rsids):
                        genotyped_panel.add(target)
                        # The first occurrence wins: "A/G", "C/C", "A/-"
                        # or "-/-" as the file wrote it, and a VCF half
                        # call as the annotations show it ("T/."); a usable
                        # call replaces an earlier no-call.
                        if target not in panel_genotypes_map or (
                            target in no_call_panel and not v.is_no_call
                        ):
                            panel_genotypes_map[target] = display_genotype(v)
                            if v.is_no_call:
                                no_call_panel.add(target)
                            else:
                                no_call_panel.discard(target)
            # Per-batch diagnostic counters. Tallied AFTER
            # the ref-population and resolver passes so the counts
            # reflect the final state annotators see — not the raw input.
            nonlocal no_ref_total, rsidless_total
            no_ref_total += sum(1 for v in batch_buf if v.ref is None)
            rsidless_total += sum(1 for v in batch_buf if not is_rsid(v.rsid))
            # ADR-0063: a named call at a position the identity table does not
            # give for its rsID on this build reaches no source.
            nonlocal identity_conflict_total, identity_partial_total, identity_name_dropped_total
            nonlocal listed_unbound_total
            nonlocal listed_unnamed_total, position_dropped_total
            listed_unbound_total += _unbound_listed(
                batch_buf, identity, effective_build, listed_seen
            )
            written_rejected, found_dropped = _reject_misplaced(batch_buf, rejected_seen)
            identity_name_dropped_total += written_rejected
            position_dropped_total += found_dropped
            conflicts = _identity_conflicts(batch_buf, identity, effective_build)
            # Built lazily: only needed for --vcf-out CSQ bindings or split-site
            # listed records.
            alt_names_map: dict[tuple[int, str], str] | None = (
                _name_site_alts(batch_buf) if collect_vcf_write_inputs else None
            )
            # Counted on each record's final name, after the identity checks.
            # Each called listed input record left with no rsID counts once, on
            # its own final naming: a split site's record by its own ALTs' one
            # names (``alt_naming``; a named sibling, or a full call's name,
            # does not name it), any other record by its call's rsID.
            for v in batch_buf:
                if not {v.allele1, v.allele2} - {NO_CALL_MARKER} or v.naming_conflict:
                    # a whole-call conflict counts no listed counter
                    continue
                for key, _listed, _ref, alt_field, called, _own in _listed_records(v):
                    if key[0] == "site" and _record_lost(v, key[3], alt_field):
                        # nor does a record that is the conflict on its own (a merged record:
                        # each of its ALTs, as its split form)
                        continue
                    site = v.split_site
                    if site is None or not site.records:
                        named = is_rsid(v.rsid)
                    else:
                        if alt_names_map is None:
                            alt_names_map = _name_site_alts(batch_buf)
                        index = key[3]
                        named = any(
                            is_rsid(alt_names_map.get((index, a.upper()), ""))
                            for a in alt_field.split(",")
                        )
                    if called and not named and key not in unnamed_seen:
                        unnamed_seen.add(key)
                        listed_unnamed_total += 1
            partial = _partial_conflicts([v for v in batch_buf if id(v) not in conflicts])
            identity_conflict_total += len(conflicts) + partial
            identity_partial_total += partial
            partial_variants.extend(_with_partial_conflict(batch_buf, conflicts))
            # kept to name the ones at high-value or P/LP sites.
            unchecked_variants.extend(v for v in batch_buf if id(v) in conflicts)
            conflict_ids.update(conflicts)
            to_annotate = (
                [v for v in batch_buf if id(v) not in conflicts] if conflicts else batch_buf
            )
            if pharmgkb_annotator is not None:
                for v in to_annotate:
                    if v.star_half and v.is_half_call:
                        star_half_variants.append(v)
            # A full split-site call whose ALTs two rsIDs name is also read
            # under each rsID by the sources that read by rsID; the
            # views are never counted as calls.
            views = [view for v in to_annotate for view in rsid_views(v)]
            if views:
                to_annotate = [*to_annotate, *views]
            batch_new: list[Annotation] = []
            for run, lost in _conflict_runs(_record_runs(to_annotate)):
                run_new: list[Annotation] = []
                unplaced_origins: list[Variant] = []
                if any(_is_unplaced_contig(v) for v in run):
                    annot_run: list[Variant] = []
                    for v in run:
                        if _is_unplaced_contig(v):
                            if v.rsid not in ("", "."):
                                unplaced_origins.append(v)
                                annot_run.append(replace(v, chromosome="", position=0))
                        else:
                            annot_run.append(v)
                else:
                    annot_run = run
                if annot_run:
                    trimmed = _trimmed_views(annot_run)
                    for annotator in bound:
                        run_new.extend(_annotate_batch(annotator, annot_run, trimmed))
                if unplaced_origins:
                    _restore_unplaced_coordinates(run_new, unplaced_origins)
                run_new = _drop_conflict_alts(run_new, lost)
                _mark_haploid(run_new, run)
                batch_new.extend(run_new)
            annotations.extend(batch_new)
            # collect writer inputs for this batch. Only touches
            # variants whose ``ref`` is populated (VCF inputs; array
            # data with ref=None can't produce a well-formed VCF key).
            # Skips annotations with empty ``alt`` — GWAS rows keyed by
            # rsID alone can't be VCF-stamped without allele context.
            # An annotation finds its record by locus and carried ALT, so
            # records without an rsID (ADR-0046) do not collide.
            if collect_vcf_write_inputs:
                with_ref = [v for v in batch_buf if v.ref is not None]
                by_locus: dict[tuple[str, int], list[Variant]] = {}
                for v in with_ref:
                    by_locus.setdefault(variant_locus(v), []).append(v)
                by_rsid = {v.rsid: v for v in with_ref if v.rsid}
                by_index = {v.record_index: v for v in with_ref if v.record_index is not None}
                # A split site's call stands for each of its two records.
                by_index.update(
                    (record, v) for v in with_ref for _allele, record in v.allele_records or ()
                )
                own_keys = _split_record_keys(with_ref)
                for a in batch_new:
                    if not a.alt:
                        continue
                    if a.record_key is not None:
                        # ADR-0047: matched after trimming; stamp the
                        # allele as the record wrote it.
                        key = own_keys.get((a.record_key, a.call_index), a.record_key)
                        vcf_annotations_by_key.setdefault(key, []).append(a)
                        continue
                    record = _record_for(a, by_index, by_locus, by_rsid)
                    if record is None or record.ref is None:
                        continue
                    key = (record.chromosome, record.position, record.ref, a.alt)
                    key = own_keys.get((key, a.call_index), key)
                    vcf_annotations_by_key.setdefault(key, []).append(a)
                # An ALT's CSQ name is the rsID of its own finding; else its own
                # binding (found by position or from a placed listed name, or a
                # single-ALT record's written rsID); else none. A multi-ALT
                # record's one written rsID cannot say which ALT it names, so it
                # names only an ALT whose finding carries it.
                found: dict[tuple[int, str], str] = {}
                for a in batch_new:
                    if a.record_index is not None and a.alt and is_rsid(a.rsid):
                        found.setdefault((a.record_index, a.alt.upper()), a.rsid)
                for v in with_ref:
                    for key, named in (v.naming or {}).items():
                        # a ClinVar own rsID placed at another locus names its ALT nowhere
                        # in CSQ, ClinVar's row included, whatever names the call
                        if bad := named.clinvar_rejected & named.foreign:
                            had = vcf_csq_rejected.get(key, "")
                            vcf_csq_rejected[key] = "&".join(
                                sorted({*filter(None, had.split("&")), *bad})
                            )
                    if (
                        (id(v) in conflicts or v.naming_conflict)
                        and v.record_index is not None
                        and v.rsid
                    ):
                        # the rejected name names none of the record's ALTs in CSQ, a
                        # no-call's (never read by a source, so never a conflict above) too
                        for alt in (v.input_alt or "").split(","):
                            if alt:
                                had = vcf_csq_rejected.get((v.record_index, alt.upper()), "")
                                vcf_csq_rejected[(v.record_index, alt.upper())] = "&".join(
                                    sorted({*filter(None, had.split("&")), v.rsid})
                                )
                    if id(v) in conflicts or v.alt_names is not None:
                        # A conflict's ALT is left to its own ClinVar row; a site
                        # with more than one ALT is named below, whatever the call.
                        continue
                    if v.naming is not None and v.split_site is None:
                        # the chain's name for each ALT, called or not: never a
                        # finding's label, and never copied from a finding
                        for key, named in v.naming.items():
                            vcf_csq_bindings.setdefault(key, named.rsid)
                        continue
                    if v.split_site is None and v.record_index is not None:
                        carried = {v.allele1.upper(), v.allele2.upper()}
                        alts = [a for a in (v.input_alt or "").split(",") if a]
                        for alt in alts:
                            if alt.upper() not in carried:
                                continue
                            name = found.get((v.record_index, alt.upper()), "")
                            # one real ALT (beside <NON_REF>, <*> or *) is a single-ALT record
                            real = [x for x in alts if not _symbolic_alt(x)]
                            if not name and len(real) == 1 and is_rsid(v.rsid):
                                name = v.rsid
                            vcf_csq_bindings.setdefault((v.record_index, alt.upper()), name)
                        continue
                # Every ALT of a site with more than one ALT, called or not, by
                # its one name (``alt_naming``), as its ClinVar finding names it.
                assert alt_names_map is not None
                vcf_csq_bindings.update(alt_names_map)
                _record_rows(
                    # A call the identity check rejected (ADR-0063) produced
                    # no finding and is eligible for none.
                    [v for v in with_ref if id(v) not in rebuilt_calls and id(v) not in conflicts],
                    # A name that is one of the record's own listed rsIDs is
                    # not recovered: the record keeps its list as written.
                    [
                        v
                        for v in batch_buf
                        if v.rsid != ids_before.get(id(v), "")
                        and not (v.listed_rsids and v.rsid in v.listed_rsids)
                        # a name the identity check rejected is never recovered
                        and id(v) not in conflicts
                    ],
                    vcf_annotations_by_key,
                    vcf_record_rows,
                    vcf_record_recovered,
                    getattr(parser, "split_pair_records", frozenset()),
                )
            batch_buf.clear()
            if progress_callback is not None:
                progress_callback(total)

        def _accept(v: Variant) -> None:
            # A reference call rebuilt from an explicit record is counted with
            # that record (``on_reference_record``); one from a block is not.
            if id(v) not in rebuilt_calls or v.record_index is None:
                ploidy_contradictions.add(v)
            batch_buf.append(v)
            if len(batch_buf) >= _BATCH_SIZE:
                _flush()

        # watch high-value positions so gVCF reference blocks and
        # no-call records, which carry no rsIDs, can be classified.
        # A VCF says nothing at ClinVar's reference-carried sites for a
        # person homozygous for the variant allele the reference carries:
        # watch them too, and assess a hom-ref call there.
        rc_sites = (
            cast("ClinVarAnnotator", clinvar_dep).reference_carried_sites(effective_build)
            if clinvar_dep is not None and parser.name == "vcf"
            else {}
        )
        hv_placements = None
        # ADR-0064: explicit reference calls at the sites of the sources that
        # read a homozygous-reference genotype, as a chip call reaches them.
        ref_sources = [a for a in bound if a.name in _REFERENCE_CALL_SOURCES]
        ref_index: _TargetIndex | None = None
        with _cleanup_on_exit() as cleanup:
            if isinstance(parser, VcfParser):
                # Register cleanup BEFORE invoking fallible watch methods:
                # they may register state and then fail or be interrupted.
                if hv_set or rc_sites:
                    cleanup.callback(parser.watch, set(), set())
                cleanup.callback(parser.watch_panel, frozenset())
            hv_placements = watch_high_value(
                parser, hv_set, identity, set(rc_sites), rows=collect_vcf_write_inputs
            )
            if isinstance(parser, VcfParser):
                wanted_rsids = set(panel_rsids or ()) | hv_set
                panel_snv_placements: Placements | None = None
                if (
                    wanted_rsids
                    and identity is not None
                    and identity.is_ready()
                    and effective_build in _IDENTITY_BUILDS
                ):
                    # Every placement of each rsID on the build (two loci, or
                    # several alleles at one locus, are all kept).
                    raw_attr_rows = identity.placements(wanted_rsids)
                    attr_placements.update(build_placements(raw_attr_rows, effective_build))
                    attr_index.update(placement_index(attr_placements))
                    if panel_rsids:
                        panel_snv_placements = _snv_placements_from_rows(
                            raw_attr_rows, panel_rsids, effective_build
                        )
                ref_index = _reference_targets(
                    ref_sources,
                    identity,
                    effective_build,
                    rc_sites=rc_sites,
                    skip_mt=decision.skip_mt,
                )
                cleanup.callback(parser.watch_reference_targets, {})
                parser.watch_reference_targets(
                    ref_index.sites if ref_index is not None else {},
                    ref_index.rsids if ref_index is not None else array("q"),
                    ploidy_loci=frozenset(rc_sites),
                    block_loci=ref_index.block_sites if ref_index is not None else None,
                )
                cleanup.callback(parser.watch_hom_ref_loci, {})
                plp_loci_fn = getattr(clinvar_active, "plp_phase_candidate_loci", None)
                if callable(plp_loci_fn):
                    parser.watch_hom_ref_loci(plp_loci_fn(effective_build))
                # Explicit reference records at target sites count for ploidy
                # (ADR-0062 amendment, ADR-0064).
                # One site's single-base records are one genotype.
                cleanup.callback(setattr, parser, "combine_split_sites", False)
                parser.combine_split_sites = True
                cleanup.callback(setattr, parser, "on_reference_record", None)
                parser.on_reference_record = (
                    ploidy_contradictions.add_reference
                    if not decision.skip_mt
                    else _skip_mt_reference(ploidy_contradictions.add_reference)
                )
                parser.watch_panel(
                    panel_rsids or frozenset(),
                    {
                        rsid: places
                        for rsid, places in attr_placements.items()
                        if rsid in (panel_rsids or ())
                    },
                    skip_mt=decision.skip_mt,
                    snv_placements=panel_snv_placements,
                )
            records: Iterable[Variant] = parser.parse(file_path)
            if placement is not None:
                assert identity is not None
                records = place_stream(records, identity, decision.build, placement)
            dedup_non_vcf = not isinstance(parser, VcfParser)
            hv_vendor_loci: set[tuple[str, int]] = set()
            hv_vendor_probes: list[Variant] = []
            if is_array and hv_set and effective_build in (BUILD_GRCH37, BUILD_GRCH38):
                from allelix.reports.high_value import load_high_value_snps

                for hv_rsid, hv_snp in load_high_value_snps().items():
                    if hv_rsid in hv_set:
                        hv_loc = hv_snp.locus(effective_build)
                        if hv_loc is not None:
                            hv_vendor_loci.add(hv_loc)
            # Compact per-chromosome bit-packed set for rs<digits> + single-char
            # alleles keeps peak RSS low even on multi-million-row array files
            # while remaining exact (including haploid vs. diploid ploidy so
            # ADR-0062 contradictory_calls are never suppressed).
            seen_packed: dict[str, set[int]] = {}
            seen_fallback: set[tuple[str, str, int, str, str, bool]] = set()
            allele_codes = {
                "A": 0,
                "C": 1,
                "G": 2,
                "T": 3,
                "D": 4,
                "I": 5,
                NO_CALL_MARKER: 6,
            }
            duplicate_rows_collapsed = 0
            for variant in records:
                total += 1
                norm_rsid = normalize_rsid(variant.rsid)
                if norm_rsid != variant.rsid:
                    variant.rsid = norm_rsid
                if is_array and not {variant.allele1, variant.allele2}.isdisjoint(DI_ALLELES):
                    di_calls += 1
                if decision.skip_mt and variant.chromosome == "MT":
                    mt_skipped += 1
                    continue
                if dedup_non_vcf:
                    rsid = variant.rsid
                    pos = variant.position
                    a1_code = allele_codes.get(variant.allele1)
                    a2_code = allele_codes.get(variant.allele2)
                    if (
                        a1_code is not None
                        and a2_code is not None
                        and 0 <= pos < (1 << 32)
                        and rsid.startswith("rs")
                        and len(rsid) > 2
                        and (len(rsid) == 3 or rsid[2] != "0")
                        and rsid[2:].isascii()
                        and (rsid_num := readable_int(rsid[2:])) is not None
                    ):
                        packed = (
                            (rsid_num << 39)
                            | (pos << 7)
                            | (a1_code << 4)
                            | (a2_code << 1)
                            | int(variant.haploid)
                        )
                        chrom_seen = seen_packed.get(variant.chromosome)
                        if chrom_seen is None:
                            seen_packed[variant.chromosome] = {packed}
                        elif packed in chrom_seen:
                            duplicate_rows_collapsed += 1
                            continue
                        else:
                            chrom_seen.add(packed)
                    else:
                        fallback_key = (
                            rsid,
                            variant.chromosome,
                            pos,
                            variant.allele1,
                            variant.allele2,
                            variant.haploid,
                        )
                        if fallback_key in seen_fallback:
                            duplicate_rows_collapsed += 1
                            continue
                        seen_fallback.add(fallback_key)
                if (
                    hv_vendor_loci
                    and not variant.ref_from_input
                    and not variant.is_no_call
                    and variant.rsid
                    and not is_rsid(variant.rsid)
                    and variant.chromosome
                    and (normalize_chromosome(variant.chromosome), variant.position)
                    in hv_vendor_loci
                ):
                    hv_vendor_probes.append(variant)
                if (
                    variant.chromosome
                    and normalize_chromosome(variant.chromosome) not in _CANONICAL_CHROMOSOMES
                ):
                    unplaced_contig_calls += 1
                _accept(_taken(variant, effective_build, late_seeds, track_seeds=track_seeds))
            seen_packed.clear()
            seen_fallback.clear()
        rc_keys: set[tuple[str, Locus]] = set()
        rc_split: set[tuple[Locus, str, tuple[int, ...]]] = set()
        rc_block_loci_raw: set[Locus] = set()
        rc_block_call_ids: dict[int, Locus] = {}
        rc_foreign_loci: set[Locus] = set()
        rc_foreign_conflict_variants: list[Variant] = []
        pre_target_calls: list[ReferenceTargetCall] = []
        pre_ref_targets: dict[Locus, list[_Target]] = {}
        pre_foreign_loci_map: dict[str, set[Locus]] = {}
        pre_foreign_conflict_loci: set[Locus] = set()
        if ref_index is not None:
            vcf_parser_pre = cast("VcfParser", parser)
            pre_target_calls = vcf_parser_pre.reference_target_calls
            pre_ref_targets = _targets_at(
                ref_index, identity, effective_build, {c.locus for c in pre_target_calls}
            )
            pre_written_not_here = {
                c.rsid
                for c in pre_target_calls
                if c.rsid and not any(t[0] == c.rsid for t in pre_ref_targets.get(c.locus, ()))
            }
            pre_foreign_loci_map = _foreign_explicit_loci(
                identity, pre_written_not_here, effective_build
            )
            for c_pre in pre_target_calls:
                if decision.skip_mt and c_pre.locus[0] == "MT":
                    continue
                if (
                    c_pre.rsid
                    and c_pre.locus not in vcf_parser_pre.reference_target_blocked
                    and _is_foreign_reference_record(c_pre, pre_foreign_loci_map)
                ):
                    pre_foreign_conflict_loci.add(c_pre.locus)
        for call in reference_carried_calls(
            getattr(parser, "quality_stats", None),
            rc_sites,
            effective_build,
            identity,
            clinvar_loci=(
                (
                    lambda rsids: cast("ClinVarAnnotator", clinvar_dep).loci_of_rsids(
                        rsids, build=effective_build
                    )
                )
                if rc_sites and clinvar_dep is not None
                else None
            ),
            block_loci_out=rc_block_loci_raw,
            foreign_loci_blocked=pre_foreign_conflict_loci,
            conflict_loci_out=rc_foreign_loci,
            foreign_conflict_variants_out=rc_foreign_conflict_variants,
            split_keys_out=rc_split,
        ):
            if decision.skip_mt and call.chromosome == "MT":
                mt_skipped += 1
                cast("VcfParser", parser).quality_stats.reference_carried_calls -= 1
                rc_block_loci_raw.discard(variant_locus(call))
                continue
            rebuilt_calls.add(id(call))
            if call.record_index is not None:
                rebuilt_records.add(call.record_index)
            elif variant_locus(call) in rc_block_loci_raw:
                rc_block_call_ids[id(call)] = variant_locus(call)
            rc_keys.add((call.rsid, variant_locus(call)))
            _accept(call)
        _flush()
        rc_block_loci: set[Locus] = {
            loc for cid, loc in rc_block_call_ids.items() if cid not in conflict_ids
        }
        rc_foreign_conflict_records: set[tuple[str, int | None]] = set()
        if rc_foreign_conflict_variants:
            rc_fc_conflicts = _identity_conflicts(
                rc_foreign_conflict_variants, identity, effective_build
            )
            identity_conflict_total += len(rc_fc_conflicts)
            unchecked_variants.extend(
                v for v in rc_foreign_conflict_variants if id(v) in rc_fc_conflicts
            )
            conflict_ids.update(rc_fc_conflicts)
            for v_fc in rc_foreign_conflict_variants:
                if id(v_fc) in rc_fc_conflicts:
                    rc_foreign_conflict_records.add((v_fc.rsid, v_fc.record_index))
        if ref_index is not None:
            vcf_parser = cast("VcfParser", parser)
            target_calls = pre_target_calls
            ref_targets = pre_ref_targets
            named_elsewhere = {
                c.rsid
                for c in target_calls
                if c.rsid
                and c.own_site
                and not any(t[0] == c.rsid for t in ref_targets.get(c.locus, ()))
            }
            foreign_loci_map = pre_foreign_loci_map
            foreign_conflict_loci: set[Locus] = set(rc_foreign_loci)
            ref_calls = _reference_target_variants(
                target_calls,
                ref_targets,
                ref_index.rsids,
                effective_build,
                skip=rc_keys,
                blocked=vcf_parser.reference_target_blocked,
                skip_mt=decision.skip_mt,
                not_base=_not_base_rsids(identity, named_elsewhere, effective_build),
                foreign_loci=foreign_loci_map,
                conflict_loci_out=foreign_conflict_loci,
            )
            if rc_foreign_conflict_records:
                ref_calls = [
                    v
                    for v in ref_calls
                    if (v.rsid, v.record_index) not in rc_foreign_conflict_records
                ]
            emitted_ref_keys: set[tuple[str, Locus]] = set(rc_keys)
            for v in ref_calls:
                emitted_ref_keys.add((v.rsid, variant_locus(v)))
            for start in range(0, len(ref_calls), _BATCH_SIZE):
                chunk = ref_calls[start : start + _BATCH_SIZE]
                # The identity check (ADR-0063) runs as for every call: a named
                # explicit 0/0 record placed elsewhere is a counted conflict.
                conflicts = _identity_conflicts(chunk, identity, effective_build)
                partial = _partial_conflicts([v for v in chunk if id(v) not in conflicts])
                identity_conflict_total += len(conflicts) + partial
                identity_partial_total += partial
                partial_variants.extend(_with_partial_conflict(chunk, conflicts))
                unchecked_variants.extend(v for v in chunk if id(v) in conflicts)
                conflict_ids.update(conflicts)
                # One rsID can stand at two placements in a chunk: annotate in
                # runs so each finding keeps its own call (ADR-0062).
                for run, lost in _conflict_runs(
                    _record_runs([v for v in chunk if id(v) not in conflicts])
                ):
                    found: list[Annotation] = []
                    trimmed = _trimmed_views(run)
                    for annotator in ref_sources:
                        found.extend(_annotate_batch(annotator, run, trimmed))
                    found = _drop_conflict_alts(found, lost)
                    _mark_haploid(found, run)
                    annotations.extend(found)
            accepted_block_loci: set[Locus] = set(rc_block_loci)
            if (
                (vcf_parser.gvcf_block_hits or vcf_parser.gvcf_block_hits_wide)
                and identity is not None
                and effective_build in _IDENTITY_BUILDS
                and identity.is_ready()
            ):
                # ADR-0075: resolve unblocked passing gVCF SNV reference-block hits
                # in bounded batches at EOF so peak RSS remains flat.
                block_batch: list[tuple[str, int, str | None, bool]] = []

                def _flush_block_batch() -> None:
                    if not block_batch:
                        return
                    assert identity is not None
                    assert ref_index is not None
                    loci_set = {(c_, p_) for c_, p_, _a, _h in block_batch}
                    id_rows = identity.alleles_at_loci(effective_build, loci_set)
                    variants_batch: list[Variant] = []
                    for bchrom, bpos, anchor_base, bhaploid in block_batch:
                        locus_ = (bchrom, bpos)
                        if locus_ in foreign_conflict_loci:
                            continue
                        if decision.skip_mt and bchrom == "MT":
                            continue
                        rows_at = id_rows.get(locus_, ())
                        snv_refs: set[str] = set()
                        snv_rsids: list[str] = []
                        seen_rsids_here: set[str] = set()
                        non_snv_rsids_here: set[str] = set()
                        for r_ref, r_alt, r_rsid in rows_at:
                            ref_u = r_ref.upper()
                            alt_u = r_alt.upper()
                            if (
                                len(ref_u) == 1
                                and len(alt_u) == 1
                                and ref_u in _BASES
                                and alt_u in _BASES
                            ):
                                if alt_u != ref_u:
                                    snv_refs.add(ref_u)
                                    if r_rsid not in seen_rsids_here and _has_number(
                                        ref_index.block_rsids, _rsid_number(r_rsid)
                                    ):
                                        seen_rsids_here.add(r_rsid)
                                        snv_rsids.append(r_rsid)
                            else:
                                non_snv_rsids_here.add(r_rsid)
                        if non_snv_rsids_here:
                            snv_rsids = [r for r in snv_rsids if r not in non_snv_rsids_here]
                        if len(snv_refs) != 1 or not snv_rsids:
                            continue
                        ref_base = next(iter(snv_refs))
                        if anchor_base is not None and anchor_base != ref_base:
                            continue
                        if locus_ not in rc_sites:
                            ploidy_contradictions.add_reference(bchrom, bpos, bhaploid)
                        locus_accepted = False
                        for b_rsid in snv_rsids:
                            if (b_rsid, locus_) in emitted_ref_keys:
                                continue
                            emitted_ref_keys.add((b_rsid, locus_))
                            locus_accepted = True
                            bvar = Variant(
                                b_rsid,
                                bchrom,
                                bpos,
                                ref_base,
                                ref_base,
                                build=effective_build,
                                ref=ref_base,
                                ref_from_input=anchor_base is not None,
                                haploid=bhaploid,
                            )
                            bvar.record_index = None
                            variants_batch.append(bvar)
                        if locus_accepted:
                            accepted_block_loci.add(locus_)
                    block_batch.clear()
                    if not variants_batch:
                        return
                    for run, lost in _conflict_runs(_record_runs(variants_batch)):
                        found_b: list[Annotation] = []
                        for annotator in ref_sources:
                            found_b.extend(_annotate_batch(annotator, run, None))
                        found_b = _drop_conflict_alts(found_b, lost)
                        _mark_haploid(found_b, run)
                        annotations.extend(found_b)

                for hit in _iter_gvcf_block_hits(vcf_parser):
                    block_batch.append(hit)
                    if len(block_batch) >= _BLOCK_RESOLVE_BATCH:
                        _flush_block_batch()
                _flush_block_batch()
                vcf_parser.gvcf_block_hits.clear()
                vcf_parser.gvcf_block_hits_wide.clear()
            vcf_parser.quality_stats.gvcf_block_target_calls = len(accepted_block_loci)
            emitted_ref_keys.clear()
            accepted_block_loci.clear()
        elif isinstance(parser, VcfParser):
            parser.quality_stats.gvcf_block_target_calls = len(rc_block_loci)
        if isinstance(parser, VcfParser) and panel_rsids:
            # Explicit observations include rows the annotation stream intentionally
            # omits. Replace the complete first-record tuple, never just its state.
            from allelix.parsers.vcf import NO_CALL

            for rsid, observation in parser.panel_observations.items():
                genotyped_panel.add(rsid)
                if observation.genotype is None:
                    panel_genotypes_map.pop(rsid, None)
                else:
                    panel_genotypes_map[rsid] = observation.genotype
                if observation.state == NO_CALL:
                    no_call_panel.add(rsid)
                else:
                    no_call_panel.discard(rsid)
        late = detect_build(late_seeds) if track_seeds else None
        if late is not None:
            check_late_seeds(decision, late, display_filename(file_path))

        # ADR-0040: one enrichment step for every build. Each annotation gets a
        # GRCh38 ``(chrom, pos, ref, alt)`` key from its own locus (GRCh38
        # input) or through the identity table (GRCh37 input; palindromic rows
        # whose references differ between builds, and alleles that became the
        # GRCh38 reference, abstain), and gnomAD / AlphaMissense / CADD
        # are all queried by that key. No rsID-keyed or MAX lookups:
        # an annotation without an allele-specific key gets no value.
        enrichment_keys = _enrichment_keys(annotations, effective_build, identity)
        rarity_afs: dict[int, float | None] = {}
        enriched_by = _enrich(enrichment_keys, gnomad, alphamissense, cadd, rarity_afs=rarity_afs)
        # 2.8: each finding's own ALT on its gene's main transcript.
        consequence_summary = _stamp_consequences(
            annotations, transcripts, effective_build, mt_rcrs=not decision.skip_mt
        )
        # ADR-0041 / ADR-0073: zygosity x point outbred gnomAD frequency where
        # gnomAD was queried; every other annotation says why it was not assessed (ADR-0050).
        _flag_plausibility(
            annotations,
            enrichment_keys,
            plausibility,
            gnomad_ran=gnomad in enriched_by,
            rarity_afs=rarity_afs,
        )
        _score_down_common_zero_star(
            annotations,
            effective_build,
            cast("ClinVarAnnotator | None", clinvar_active),
            identity,
            gnomad,
        )
        _flag_single_submitter_common_allele(
            annotations,
            effective_build,
            cast("ClinVarAnnotator | None", clinvar_active),
            identity,
            gnomad,
        )
        gwas_genome_afs: dict[int, float | None] | None = None
        if gnomad in enriched_by and is_imputed(metadata.get("method", "")):
            gwas_ann_src = next(
                (a for a in annotators if a.name == "gwas"),
                None,
            )
            genome_af_cache = getattr(gwas_ann_src, "genome_af_cache", None)
            owned_genome_af = None
            if genome_af_cache is None and gnomad is not None:
                gnomad_dir = getattr(gnomad, "data_dir", None)
                if isinstance(gnomad_dir, Path):
                    from allelix.databases.gwas_genome_af_loader import GwasGenomeAfCache

                    owned_genome_af = GwasGenomeAfCache(gnomad_dir)
                    genome_af_cache = owned_genome_af
            try:
                if genome_af_cache is not None and genome_af_cache.is_ready():
                    candidate_keys = {key for a, key in enrichment_keys if not a.info_typed}
                    if candidate_keys:
                        from allelix.annotators.gnomad import point_outbred_af

                        wg_point = genome_af_cache.bulk_lookup_point_frequencies_by_position(
                            candidate_keys
                        )
                        gwas_genome_afs = {
                            id(a): point_outbred_af(*wg_point[key])
                            for a, key in enrichment_keys
                            if not a.info_typed and key in wg_point
                        }
            finally:
                if owned_genome_af is not None:
                    owned_genome_af.close()
        _flag_imputed_rare_calls(
            annotations,
            enrichment_keys,
            input_method=metadata.get("method", ""),
            gnomad_ran=gnomad in enriched_by,
            rarity_afs=rarity_afs,
            gwas_genome_afs=gwas_genome_afs,
        )
        ploidy_contradictions.close()
        parsed_stats = getattr(parser, "quality_stats", None)
        unreadable = set(parsed_stats.source_id_unreadable) if parsed_stats is not None else set()
        # An earlier pass's display IDs: naming that rsID again is not a recovery.
        display_ids = parsed_stats.display_ids if parsed_stats is not None else {}
        shown_ids = set(display_ids.values())
        for record, name in list(vcf_record_recovered.items()):
            if display_ids.get(record) == name:
                del vcf_record_recovered[record]
        if parsed_stats is not None and parsed_stats.source_id_foreign:
            # The file's key is another's: a record whose ID is rewritten gets no
            # provenance, and is counted (once, with any value it carries)
            unreadable |= set(vcf_record_recovered)
        source_unreadable = len(unreadable)
        warnings = [
            w
            for w in [
                _multiple_homozygous_plp(annotations, plausibility, rarity_afs=rarity_afs),
                _contradictory_calls_warning(ploidy_contradictions.count),
                _split_site_calls_warning(getattr(parser, "split_site_calls", 0)),
                _compound_haplotype_warning(getattr(parser, "compound_haplotype_sites", 0)),
                _identity_conflict_warning(
                    identity_conflict_total - identity_partial_total,
                    identity_name_dropped_total,
                    effective_build,
                    partial=identity_partial_total,
                ),
                _listed_rsid_warning(listed_unbound_total),
                _count_warning(
                    LISTED_RSID_UNNAMED,
                    listed_unnamed_total,
                    "{n} records whose ID column lists rsIDs were left with no rsID: no listed "
                    "rsID could be bound to their called ALT.",
                ),
                _count_warning(
                    POSITION_FOUND_RSID_DROPPED,
                    position_dropped_total,
                    "{n} rsIDs found by position are placed elsewhere by the rsID identity "
                    "table and were dropped; the calls were read without them.",
                ),
                _count_warning(
                    SOURCE_ID_UNREADABLE,
                    source_unreadable,
                    "{n} records have no usable ALLELIX_SOURCE_ID: the value or its header "
                    "declaration could not be read, so the ID column was read instead, or the "
                    "file declares the field in another form, so a rewritten ID column could "
                    "not be recorded.",
                ),
            ]
            if w
        ]

        annotators_used = [
            (a.name, a.version()) for a in annotators if a.serves_build(effective_build)
        ]
        if identity is not None and identity.is_ready() and effective_build in _IDENTITY_BUILDS:
            annotators_used.append((identity.name, identity.version()))
        annotators_used.extend((e.name, e.version()) for e in enriched_by)
        gnomad_used_by_rare = False
        genome_af_queried = False
        genome_af_version: str | None = None
        for a in annotators:
            rare_provider = getattr(a, "rare_allele_provider", None)
            gaf_cache = getattr(a, "genome_af_cache", None)
            if gaf_cache is not None and getattr(gaf_cache, "queried", False):
                genome_af_queried = True
                genome_af_version = gaf_cache.version()
            if rare_provider is not None and getattr(rare_provider, "used_gnomad_data", False):
                gnomad_used_by_rare = True
                if getattr(rare_provider, "used_genome_af", False) and gaf_cache is not None:
                    genome_af_version = gaf_cache.version()
        if not any(name == "gnomad" for name, _ in annotators_used) and (
            (gnomad is not None and (gnomad_queried[0] or getattr(gnomad, "queried", False)))
            or gnomad_used_by_rare
            or genome_af_queried
        ):
            # Queried via allele evidence, resolution, fallback, BA1/FAF95, or genome AF:
            # record gnomAD so ODbL v1.0 attribution is emitted across JSON, HTML, and VCF.
            gnomad_ver = (
                gnomad.version()
                if gnomad is not None and gnomad.is_ready()
                else (genome_af_version or "4.1")
            )
            annotators_used.append(("gnomad", gnomad_ver))
        if transcripts is not None and consequence_summary is not None:
            # The build's transcript caches were read for the findings' gene effects.
            annotators_used.append((transcripts.name, consequence_summary.transcripts))

        # panel coverage derives genotyped rsIDs above (state 2+3
        # boundary) and annotated rsIDs from the post-enrichment annotation
        # set (state 1 boundary). Empty frozensets vs None disambiguate
        # "no panel supplied" from "panel supplied, zero hits".
        if panel_rsids:
            result_panel = frozenset(panel_rsids)
            result_genotyped = frozenset(genotyped_panel)
            result_annotated = frozenset(a.rsid for a in annotations if a.rsid in panel_rsids)
            result_genotypes: dict[str, str] | None = dict(panel_genotypes_map)
            result_no_calls: frozenset[str] | None = frozenset(no_call_panel)
        else:
            result_panel = None
            result_genotyped = None
            result_annotated = None
            result_genotypes = None
            result_no_calls = None

        vcf_write_inputs: VcfWriteInputs | None = None
        if collect_vcf_write_inputs:
            # Import here to avoid a top-level cycle with allelix.reports.vcf
            # (which reaches into the annotator registry for attribution).
            from allelix.reports.vcf import VcfWriteInputs as _VcfWriteInputs

            assert resolved_coords is not None
            vcf_recovered_rsids = {
                (chrom, pos, ref, alt): rsid
                for rsid, (chrom, pos, ref, alt) in resolved_coords.items()
                if rsid not in shown_ids
            }
            vcf_stats = getattr(parser, "quality_stats", None)
            vcf_write_inputs = _VcfWriteInputs(
                sample_index=getattr(parser, "_sample_idx", None),
                annotations_by_key=vcf_annotations_by_key,
                recovered_rsids=vcf_recovered_rsids,
                record_rows=vcf_record_rows,
                record_recovered=vcf_record_recovered,
                reference_rows=vcf_stats.reference_rows if vcf_stats is not None else {},
                reference_records=frozenset(rebuilt_records),
                reference_split=frozenset(rc_split),
                csq=_record_csq(
                    transcripts,
                    effective_build,
                    decision.skip_mt,
                    ucsc_mito=(
                        bool(getattr(parser, "drop_ucsc_mito", False)),
                        frozenset(getattr(parser, "rcrs_mito_names", frozenset())),
                    ),
                    gnomad=gnomad,
                    alphamissense=alphamissense,
                    cadd=cadd,
                    identity=identity,
                    clinvar=cast("ClinVarAnnotator | None", clinvar_dep),
                ),
                csq_names=vcf_csq_bindings,
                csq_rejected=vcf_csq_rejected,
            )
            if (
                vcf_write_inputs.csq is not None
                and vcf_write_inputs.csq.enricher is not None
                and is_vcf_parser(parser.name)
                and file_path.is_file()
            ):
                # render_vcf() emits provenance headers before streaming records through
                # RecordCsq's Enricher. Probe the VCF only when ready CSQ enrichment
                # caches are not yet in annotators_used, and mark them used iff CSQ
                # will actually emit an enrichment-resolvable key (avoiding both false
                # positives on intergenic/untranslated VCFs and false negatives when
                # total == 0 from 0/0 or LowQual rows).
                already_used = {name for name, _ in annotators_used}
                pending_csq_sources = [
                    csq_src
                    for csq_src in (gnomad, alphamissense, cadd)
                    if csq_src is not None
                    and csq_src.is_ready()
                    and csq_src.name not in already_used
                ]
                if pending_csq_sources and _vcf_csq_will_query_enrichment(
                    file_path, vcf_write_inputs.csq
                ):
                    for csq_src in pending_csq_sources:
                        annotators_used.append((csq_src.name, csq_src.version()))

        if duplicate_rows_collapsed:
            warnings.append(
                ReportWarning(
                    "duplicate_calls_collapsed",
                    f"{duplicate_rows_collapsed:,} identical duplicate row(s) were collapsed "
                    "to their first occurrence.",
                    duplicate_rows_collapsed,
                )
            )
        clinvar_counts = clinvar_active.run_counts() if clinvar_active is not None else {}
        placed_elsewhere = _placed_elsewhere_warning(
            clinvar_counts.get("placed_elsewhere_calls", 0)
        )
        if placed_elsewhere is not None:
            warnings.append(placed_elsewhere)
        ambiguous = _clinpgx_ambiguous_warning(
            sum(
                a.run_counts().get("ambiguous_strand_calls", 0)
                for a in annotators
                if a.name == "pharmgkb"
            )
        )
        if ambiguous is not None:
            warnings.append(ambiguous)
        pgx_span_del = _clinpgx_spanning_deletion_warning(
            star_half_variants,
            annotations,
            pharmgkb_annotator,
            transcripts,
            effective_build,
        )
        if pgx_span_del is not None:
            warnings.append(pgx_span_del)
        # GWAS association rows and SNPedia sites whose strand was not settled.
        strand_abstentions = {
            a.name: a.run_counts()
            for a in annotators
            if a.name in STRAND_CHECKED_SOURCES and a.serves_build(effective_build)
        }
        array_quality: ArrayInputStats | None = None
        if is_array:
            # The parser's counts from this, its last, parse (ADR-0051).
            array_quality = parser.input_stats() or ArrayInputStats()
            array_quality.di_calls = di_calls

        return AnalysisResult(
            report_warnings=warnings,
            file_path=file_path,
            parser_name=parser.name,
            parser_display_name=parser.display_name,
            sample_id=metadata["sample_id"],
            input_method=metadata.get("method", ""),
            build=effective_build,
            total_variants=total,
            unplaced_contig_calls=unplaced_contig_calls,
            skipped_count=skipped_count_provider(),
            annotators_used=annotators_used,
            annotations=annotations,
            build_diagnostics=BuildDiagnostics.from_decision(
                decision, late, mt_skipped, getattr(parser, "ucsc_mito_dropped", 0)
            ),
            hv_variants=hv_variants,
            di_calls_at_plp=cast("ClinVarAnnotator", clinvar_active).di_calls_at_plp()
            if clinvar_active is not None
            else {},
            unchecked_calls=_unchecked_calls(
                cast("ClinVarAnnotator", clinvar_dep) if clinvar_dep is not None else None,
                unchecked_variants,
                conflict_ids,
                placement,
                effective_build,
                getattr(parser, "split_site_withheld", ()),
                [
                    site_names(
                        hv_set,
                        w.chromosome,
                        w.position,
                        w.refs,
                        w.rsids,
                        attr_placements,
                        attr_index,
                    )
                    for w in getattr(parser, "split_site_withheld", ())
                ],
                partial=partial_variants,
                hv_vendor_probes=hv_vendor_probes,
            ),
            panel_rsids=result_panel,
            genotyped_panel_rsids=result_genotyped,
            panel_annotated_rsids=result_annotated,
            panel_genotypes=result_genotypes,
            no_call_panel_rsids=result_no_calls,
            panel_reasons={
                rsid: observation.reason
                for rsid, observation in parser.panel_observations.items()
                if observation.reason is not None
            }
            if isinstance(parser, VcfParser) and panel_rsids
            else None,
            no_ref_variant_count=no_ref_total,
            rsidless_variant_count=rsidless_total,
            vcf_write_inputs=vcf_write_inputs,
            consequence_summary=consequence_summary,
            vcf_quality=_with_trimmed_matches(
                getattr(parser, "quality_stats", None), clinvar_counts
            ),
            hom_ref_alleles=_contradicting_hom_ref_alleles(
                getattr(parser, "quality_stats", None), annotations
            ),
            array_quality=array_quality,
            placement=placement,
            probe_classes=_probe_classes(clinvar_active, clinvar_counts, effective_build)
            if is_array
            else None,
            high_value_vcf_states=high_value_states(
                getattr(parser, "quality_stats", None),
                hv_placements,
                hv_set,
                effective_build,
                _decided_sites(parser),
            ),
            clinvar_scored_down=scored_down_count(annotations),
            clinvar_scored_down_variants=scored_down_variants(annotations),
            clinvar_unrecognised=clinvar_counts.get("unrecognised_rows", 0),
            clinvar_common_allele=common_allele_count(annotations),
            strand_abstentions=strand_abstentions,
        )


def _contradicting_hom_ref_alleles(
    vcf_stats: VcfQualityStats | None,
    annotations: Sequence[Annotation],
) -> frozenset[tuple[str, int, str, str]]:
    """Intersect passing VCF hom-ref alleles with emitted annotation VCF alleles."""
    if vcf_stats is None or not vcf_stats.hom_ref_alleles:
        return frozenset()
    from allelix.reports.same_gene_hets import annotation_vcf_allele_keys

    hits: set[tuple[str, int, str, str]] = set()
    ref_set = vcf_stats.hom_ref_alleles
    for a in annotations:
        for key in annotation_vcf_allele_keys(a):
            if key in ref_set:
                hits.add(key)
    return frozenset(hits)


# The pre-scan parses the file once more; its malformed-line warnings would
# repeat the ones the real pass reports. A thread-local flag (not a global
# logging switch) keeps another thread's parser warnings intact.
_PRESCAN = threading.local()


class _PrescanFilter(logging.Filter):
    def filter(self, record: logging.LogRecord) -> bool:
        return not getattr(_PRESCAN, "active", False)


_PRESCAN_FILTER = _PrescanFilter()


@contextlib.contextmanager
def _quiet_prescan() -> Iterator[None]:
    """Drop ``allelix.parsers`` log records raised by this thread inside the block."""
    for name in list(logging.Logger.manager.loggerDict):
        if name == "allelix.parsers" or name.startswith("allelix.parsers."):
            parser_logger = logging.getLogger(name)
            if _PRESCAN_FILTER not in parser_logger.filters:
                parser_logger.addFilter(_PRESCAN_FILTER)
    _PRESCAN.active = True
    try:
        yield
    finally:
        _PRESCAN.active = False


class UnusableInputError(ValueError):
    """The file cannot be used whatever its build; raised before the build decision."""


def structural_only_message(stats: VcfQualityStats) -> str:
    """The error for a VCF of structural-variant / copy-number records only."""
    kinds = ", ".join(f"<{kind}>" for kind, _n in stats.symbolic_kinds.most_common(4))
    return (
        f"This VCF contains only structural-variant / copy-number records ({kinds}; "
        f"{stats.symbolic_rows:,} record(s)). Allelix annotates SNVs and indels; "
        "for Sequencing.com, upload the snp-indel.genome.vcf.gz file."
    )


def reject_unusable_input(parser: GenotypeParser, file_path: Path, records: int) -> None:
    """Raise ``UnusableInputError`` when a read that yielded ``records`` found nothing usable.

    That is a VCF of structural-variant / copy-number records only, or a
    file with no genotype records. A VCF whose records were all dropped by
    the quality gate, or all left uncalled as a split site the parser
    counts (``split_site_calls``, ADR-0062), is not empty and passes. Used
    before the build decision (pre-scan) and after a read the build did
    not need.
    """
    if records:
        return
    if getattr(parser, "split_site_calls", 0):
        return  # valid records counted as split-site abstentions, before the structural-only test
    stats = getattr(parser, "quality_stats", None)
    if stats is not None and stats.hom_ref_calls:
        return
    if stats is not None and stats.symbolic_rows:
        raise UnusableInputError(structural_only_message(stats))
    if stats is not None and (stats.filtered_rows or stats.low_quality_calls):
        return  # records exist but the quality gate dropped them; not an empty file
    raise UnusableInputError(f"{display_filename(file_path)} contains no genotype records.")


def decide_file_build(
    parser: GenotypeParser,
    file_path: Path,
    metadata: GenotypeMetadata,
    *,
    override: str | None,
    variants: list[Variant] | None = None,
    place_rows: bool = False,
) -> BuildDecision:
    """Decide ``file_path``'s build (ADR-0044); the one entry point for every command.

    Contig lengths decide a VCF without reading its records. Otherwise the
    known-SNP positions of the whole file are collected first (a pre-scan
    through the parser, or ``variants`` when the caller already holds
    them), so evidence far into a chromosome-sorted file counts. Raises
    ``BuildDecisionError`` when the run must stop.

    "Wrong file" errors come first (ADR-0044): when the scan finds no
    genotype record at all, ``UnusableInputError`` says so (a VCF of
    structural-variant / copy-number records only, or a file with no data
    rows) instead of asking for a build the file could not use anyway.
    When the header alone stops the decision (contig lengths that are
    mixed, unsupported or against ``assembly=``), the records are read up
    to the first usable one before the stop is raised.

    A file with no positions (an rsID and genotype list) is placed on
    GRCh38 from the rsID identity table (ADR-0069) when ``place_rows`` is
    set, as ``run_analysis`` does; every other command stops on it.
    """
    if not getattr(parser, "has_positions", True):
        if not place_rows:
            raise NoPositionsError(
                f"Cannot use {display_filename(file_path)} here: the file has no positions "
                "(an rsID and genotype list). Only analyze reads it, "
                "placing its rsIDs on GRCh38 from the rsID identity table."
            )
        return decide_placement_build(file_name=display_filename(file_path), override=override)
    kind = KIND_VCF if parser.name == "vcf" else KIND_ARRAY
    if hasattr(parser, "drop_ucsc_mito"):
        parser.drop_ucsc_mito = False  # set again below, after any pre-scan
    lengths = (
        contig_length_verdict(dict(metadata.get("contig_lengths") or {}))
        if kind == KIND_VCF
        else None
    )
    file_label = normalize_build_label(metadata.get("build"))
    checked = False  # whether the records were already checked for a wrong file
    if override == BUILD_GRCH36 or (lengths is not None and lengths.status != "none"):
        # Contig lengths decide without a pre-scan; their seeds are checked
        # during the pass (needs_late_seeds). --build grch36 is never checked
        # (ADR-0025). Any other --build is checked against the seeds.
        seeds = NO_SEEDS
    elif variants is not None:
        if not override:
            reject_unusable_input(parser, file_path, len(variants))
            checked = True
        seeds = detect_build(variants)
    else:
        count = [0]

        def _counted() -> Iterator[Variant]:
            for variant in parser.parse(file_path):
                count[0] += 1
                yield variant

        with _quiet_prescan():
            seeds = detect_build(_counted())
        if not override:
            # Under --build the pre-scan only checks the forced build; a file
            # without a usable record runs as it did before the check.
            reject_unusable_input(parser, file_path, count[0])
            checked = True
    try:
        decision = decide_build(
            file_name=display_filename(file_path),
            kind=kind,
            override=override,
            file_label=file_label,
            default=DEFAULT_BUILD if kind == KIND_ARRAY else None,
            lengths=lengths,
            seeds=seeds,
        )
    except BuildDecisionError:
        if not checked:
            _reject_without_a_record(parser, file_path, variants)
        raise
    if hasattr(parser, "drop_ucsc_mito") and hasattr(parser, "rcrs_mito_names"):
        # On GRCh37, a record named as UCSC hg19 names the mitochondrion
        # (chrM, M) is the 16,571 bp sequence unless that same name is
        # declared with the rCRS length: on the pass it is left out and
        # counted. MT and chrMT records are GRCh37's own and are read. Not
        # needed when a declared hg19 length leaves out every MT record.
        parser.drop_ucsc_mito = (
            kind == KIND_VCF and decision.build == BUILD_GRCH37 and not decision.skip_mt
        )
        parser.rcrs_mito_names = frozenset(
            name
            for name, length in (metadata.get("contig_lengths") or {}).items()
            if normalize_chromosome(name) == "MT" and length == RCRS_LENGTH
        )
    return decision


def _reject_without_a_record(
    parser: GenotypeParser, file_path: Path, variants: list[Variant] | None
) -> None:
    """Before a stop on header evidence: a wrong file gets its own error.

    Reads up to the first usable genotype record (normally the first
    record); only a file without one is read to the end.
    """
    if variants is not None:
        reject_unusable_input(parser, file_path, len(variants))
        return
    stream = parser.parse(file_path)
    try:
        with _quiet_prescan():
            first = next(stream, None)
    finally:
        close = getattr(stream, "close", None)
        if close is not None:
            close()
    reject_unusable_input(parser, file_path, 0 if first is None else 1)


@dataclass
class StreamBuild:
    """What ``with_effective_build`` learnt while streaming, for the build notices.

    ``late`` is the known-SNP evidence met during the stream when contig
    lengths decided (None otherwise); ``mt_skipped`` counts dropped MT
    records; ``parser``, when given, adds the MT records a VCF parser left
    out by their UCSC name. ``diagnostics()`` gives the same record
    ``analyze`` reports.
    """

    decision: BuildDecision
    late: BuildDetectionResult | None = None
    mt_skipped: int = 0
    parser: GenotypeParser | None = None

    @property
    def ucsc_mito_dropped(self) -> int:
        """MT records the VCF parser left out by their UCSC name."""
        return getattr(self.parser, "ucsc_mito_dropped", 0)

    def diagnostics(self) -> BuildDiagnostics:
        return BuildDiagnostics.from_decision(
            self.decision, self.late, self.mt_skipped, self.ucsc_mito_dropped
        )


def with_effective_build(
    variants: Iterable[Variant],
    *,
    decision: BuildDecision,
    file_name: str,
    record: StreamBuild | None = None,
) -> Iterator[Variant]:
    """Yield ``variants`` with ``build`` set to ``decision.build`` (ADR-0044).

    For command paths that need the build before rsID-less resolution
    (``stats``, ``extract``, ``export plink``). Order is kept. MT records
    are dropped when chrM has the hg19 length. When contig lengths decided,
    the known-SNP records met on the way are checked after the last
    variant; a contradiction raises ``BuildDecisionError``, so callers must
    not finalise any output before the iterator is exhausted. ``record``, when
    given, receives the late evidence (including a tie that let the run
    proceed) and the MT count, so the caller can show the build notices.
    """
    track = needs_late_seeds(decision)
    seen: list[Variant] = []
    for variant in variants:
        if decision.skip_mt and variant.chromosome == "MT":
            if record is not None:
                record.mt_skipped += 1
            continue
        if track and known_snp_seed(variant) is not None:
            seen.append(variant)
        # A shallow copy with the build set (``copy.copy``): matches
        # ``replace(variant, build=...)`` without re-running ``__post_init__``
        # (every field is already normalized by the parser) and works cleanly
        # with ``slots=True`` on ``Variant``.
        out = copy.copy(variant)
        out.build = decision.build
        yield out
    if track:
        late = detect_build(seen)
        check_late_seeds(decision, late, file_name)
        if record is not None:
            record.late = late


__all__ = [
    "BUILD_GRCH37",
    "BUILD_GRCH38",
    "AnalysisResult",
    "BuildDiagnostics",
    "decide_file_build",
    "rollup_gwas_duplicates",
    "run_analysis",
    "with_effective_build",
]
