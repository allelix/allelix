# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""JSON report renderer.

Output schema (versioned via `schema_version`):

    {
      "schema_version": "16",
      "allelix_version": "1.1.0",
      "generated_at": "2026-05-11T12:34:56+00:00",
      "regulatory_notice": "...",
      "input": {
        "file": "genotype.txt",
        "format": "myhappygenes",
        "method": null,
        "sample_id": "MHG000001",
        "build": "GRCh37",
        "build_source": "seeds",
        "build_evidence": {"file_label": null, "seeds_matched": 10, ...},
        "total_variants": 2015,
        "skipped_lines": 0,
        "gvcf": false,
        "vcf_quality": null,
        "array_quality": {"di_calls": 0, "unreadable_genotypes": 0,
                          "not_genotyped": 0, "wrong_column_rows": 0},
        "probe_classes": {
            "i_probes_at_plp_loci": 0,
            "di_calls_at_plp_rsids": 0,
            "foreign_allele_calls_at_plp_loci": 0,
            "unknown_allele_calls_at_plp_loci": 0,
        },
        "placement": null
      },
      "annotators": [
        {"name": "clinvar", "version": "20260101"}
      ],
      "sources": [
        {"name": "clinvar", "display_name": "ClinVar", "state": "used",
         "reason": null, "version": "20260101"},
        {"name": "cadd", "display_name": "CADD", "state": "skipped",
         "reason": "disabled", "version": null}
      ],
      "report_warnings": [],
      "filters": {
        "min_magnitude": 5.0,
        "category": null,
        "genes": null
      },
      "clinvar": {"pathogenic_rows_scored_down": 0, "unrecognised_rows_hidden": 0,
                  "common_allele_rows_scored_down": 0},
      "annotations": [ ... ]
    }

Every annotation is source-attributed (ADR-0003); the renderer never adds
or strips that field.
"""

from __future__ import annotations

import json
from datetime import UTC, datetime
from typing import TYPE_CHECKING

from allelix import __version__
from allelix.models import annotation_to_public_dict
from allelix.reports import REGULATORY_NOTICE, atomic_write_text, display_filename
from allelix.reports._pipeline import rollup_gwas_duplicates
from allelix.reports._sources import ONLY_CANONICAL_SOURCES
from allelix.reports.clinvar_text import scored_down_variant_dict
from allelix.utils.allele import STRAND_ABSTAIN_REASONS, STRAND_FORWARD_CONFLICT

if TYPE_CHECKING:
    from collections.abc import Iterable
    from pathlib import Path

    from allelix.models import Annotation
    from allelix.reports._pipeline import AnalysisResult
    from allelix.reports.diff import DiffResult


SCHEMA_VERSION = "19"
# v18 -> v19 (3.0, one bump for every 3.0 report field): adds watched-target
# gVCF reference-block counters (``gvcf_block_target_calls``,
# ``gvcf_block_low_quality_targets``) to ``input.vcf_quality`` (ADR-0075,
# ADR-0077), ``input.unplaced_contig_calls``, ``hemizygous_deletion`` zygosity,
# ``single_submitter_common_allele``, and ``imputed_rare_call`` on every
# annotation (ADR-0076, ADR-0077).
# v17 -> v18 (2.11, one bump for every 2.11 report field): adds top-level
# ``same_gene_het_groups`` (genes with >= 2 distinct qualifying heterozygous
# ClinVar P/LP findings and explicit cis/trans/unknown phase status) and
# ``filters.panel`` (metadata when a built-in informational reference gene
# list such as ``--panel acmg-sf`` was applied; null otherwise).
# v16 -> v17 (2.9, one bump for every 2.9 report field): each annotation
# carries ``pvalue_mlog`` (``-log10(p)`` for GWAS Catalog rows; null on other
# sources or rows without a p-value) so extreme associations (``< 1e-308``)
# preserve significance without underflowing ``p_value`` to IEEE-754 ``0.0``.
# v15 -> v16 (2.8, one bump for every 2.8 report field): the
# ``high_value_no_calls`` reason ``split_site_half_call`` (a high-value rsID
# whose only calls at its placement are a split site's half calls, each
# allele assessed alone; ADR-0062), and the ``report_warnings`` code
# ``compound_haplotype_records`` (sites whose records change different
# reference bases, each record read on its own; ADR-0062) and
# ``listed_rsid_unbound`` (listed rsID occurrences in ID columns such as
# ``rs1;rs2`` that bind to no ALT of their record), ``listed_rsid_unnamed``
# (listed-ID records left with no rsID) and ``position_found_rsid_dropped``
# (names found by position and dropped as placed elsewhere). Each annotation
# carries ``consequence``, its own ALT's gene effect on its own gene's main
# transcript (MANE Select or the MT transcript, else the gene's MANE Plus
# Clinical) with that gene's ``other_entries``, or null. ``input.consequence``
# names the gene map, gives the cache's count of transcripts left out
# (``dropped_transcripts``) and counts unique finding ALTs (``alleles``,
# ``with_consequence``, ``no_mane_transcript``, ``hgvs_window``,
# ``ref_mismatches``, ``mt_not_rcrs``); it is null without the transcript
# caches (allelix/consequence/report.py). Every annotation
# also carries ``aggregate_review_status``, ClinVar's review status of the
# variant's aggregate classification (variant_summary ReviewStatus), from
# which the HTML panel's stars come; ``review_status`` stays the submission's
# own review status. Empty on non-ClinVar rows. ``strand_abstentions.gwas``
# gains ``forward_conflict``: this run's cached odds-raising GWAS rows left
# out because the kept rows for one variant and trait read as two different
# forward-strand alleles (apart from the release's ``direction_conflict``).
# v14 -> v15 (2.7.1, one bump for every 2.7.1 report field):
# ``input.vcf_quality.split_site_half_calls`` (the alleles given as
# ``ALT/.`` from split sites whose records agree but are not one exact pair;
# ``half_calls`` keeps counting standalone half calls only, so the two never
# overlap) and the ``high_value_unchecked`` reason ``split_site`` (a split
# site whose records contradict each other, at a high-value or P/LP site;
# ADR-0062).
# v13 -> v14 (2.7.0, one bump for every 2.7.0 report field): the
# ``report_warnings`` codes ``split_site_calls`` (records of a split site that
# is not one exact complementary pair, left uncalled; ADR-0062) and
# ``clinvar_rsid_placed_elsewhere`` (a call carrying the exact allele of a
# ClinVar row whose rsID ClinVar places only elsewhere; ADR-0051), and the
# ``high_value_unchecked`` reason ``placed_elsewhere`` for such a call at a
# high-value or own-P/LP rsID; and the ``report_warnings`` code
# ``clinpgx_ambiguous_strand`` (calls ClinPGx withheld because one row meets
# them as written and another as their complement, its
# ``ambiguous_strand_calls``; ADR-0035).
# v12 -> v13 (2.6.1, one bump for every 2.6.1 report field):
# ``input.probe_classes.foreign_allele_calls_at_plp_loci`` and
# ``unknown_allele_calls_at_plp_loci``; ``high_value_unchecked``
# adds the reasons ``unplaced``, ``identity_locus_conflict``,
# ``foreign_alleles``, ``vendor_probe`` and ``unknown_alleles``, and
# ``di_call`` entries at vendor probes; a probe's ``rsid`` is its ID.
# v11 -> v12 (2.6.0, one bump for every 2.6 report field): ``input.placement``
# and the ``input.build_source`` value ``rsid_placement`` (ADR-0069), with a
# null ``chromosome`` and ``position`` on an unplaced row's findings; the
# ``strand_abstentions`` reason ``both_fit`` (ADR-0066); the
# ``report_warnings`` codes ``contradictory_calls``, ``identity_locus_conflict``,
# ``cpic_unavailable`` and ``source_dependency_unavailable``; and a VCF call
# with a failing FORMAT ``FT`` counted in the filtered rows under its FT code
# (ADR-0060). Each is described below where it lands.
# v10 -> v11 (2.5.2): each ``diff.changed`` entry adds ``below_display_floor``,
# true when the finding is still there but scored below the display floor (so
# it is changed, not removed, and not in ``annotations``). ``--diff`` pairs
# findings by source, variant label, condition and allele.
# Also in v11: ``clinvar.scored_down_variants`` names each variant the
# Conflicting/Benign cap scored down (``{rsid, gene, alt, classification,
# submitters_same, submitters_total, clinvar_aggregate, magnitude}``), from the
# unfiltered findings. ``high_value_unchecked`` lists the high-value and
# ClinVar P/LP sites that could not be checked (``{rsid, gene, name, reason,
# call, message}``; ``reason`` is ``di_call`` or
# ``reference_carried_not_in_file``, and since v13 ``unplaced``,
# ``identity_locus_conflict``, ``foreign_alleles``, ``vendor_probe`` or
# ``unknown_alleles``), and
# ``report_warnings`` carries ``di_calls_not_checked`` naming the D/I calls
# among them.
# v9 -> v10 (2.5.1): ``input.vcf_quality`` adds the VCF genotype counts and the
# reference-source/ploidy conflict counts; each panel variant adds nullable
# ``reason`` for an explicit unusable VCF record (ADR-0055). Arrays emit null;
# annotation shape is unchanged.
# v8 -> v9 bump (one for every 2.5 report field, ADR-0045 first): every
# annotation carries ``clinvar_aggregate`` (ClinVar's own classification of
# the variant), ``submitters_same`` / ``submitters_total`` (the submitter
# split), ``aggregate_capped`` and ``outside_aggregate`` (empty / null /
# false on non-ClinVar rows). The top-level ``clinvar`` block counts the
# Pathogenic / Likely pathogenic rows scored down and the rows hidden for a
# classification Allelix does not score. The top-level ``sources`` list
# gives every registered source's part in the run (``used``,
# ``ready_not_used``, or ``skipped`` with a reason); ``annotators`` still
# lists only the sources that ran. ``report_warnings`` is a list of
# ``{code, message, count}`` (``clinvar_skipped`` when ClinVar did not run).
# Per annotation (ADR-0050): ``zygosity`` is a code (``homozygous``,
# ``heterozygous``, ``hemizygous``, ``half_call``, ``no_call``; it was the
# display string), ``plausibility`` is ``not_assessed`` where it was empty,
# and ``plausibility_reason`` says why. ``report_warnings`` may also carry
# ``multiple_homozygous_plp``, and ``forced_format`` when ``--format`` named a
# reader that does not recognise the file, and ``input_stray_characters`` when
# characters before the first ``#`` of the file's first line were ignored.
# ``build_override_unmatched`` when --build forced a build that none of the
# file's known-SNP positions match (2.5.2). ``contradictory_calls`` counts the
# records in scope at positions whose records in scope disagree on ploidy:
# every non-reference record, and an explicit reference record only at a
# target site of an enabled source (2.6.0, ADR-0062, ADR-0064).
# ``identity_locus_conflict`` counts the named calls no source read because the
# rsID identity table places their rsID elsewhere on the build (2.6.0, ADR-0063).
# ``cpic_unavailable`` when ClinPGx ran on a cache without CPIC's allele-function
# data, so normal-function rows may be shown (2.6.0, ADR-0065).
# ``source_dependency_unavailable`` when a switched-off ClinVar, gnomAD or rsID
# identity table was not consulted by the sources that depend on it (2.6.0, ADR-0067).
# ``panel_coverage`` (ADR-0051) is ``{requested, counts, variants}``: ``counts``
# has ``annotated``, ``typed_no_annotation``, ``no_call`` and
# ``not_on_chip`` (summing to ``requested``), and each ``variants`` entry
# is ``{rsid, gene, state, genotype, annotation_count, reason}``. It replaces
# ``found`` / ``missing`` / ``no_findings``.
# ``input.vcf_quality.clinvar_ref_mismatches`` counts one-base records at a
# ClinVar position whose REF is none of ClinVar's one-base REFs there.
# ``reference_carried_calls`` counts hom-ref calls made at a site where the
# build's reference carries a ClinVar variant allele, as homozygous for it
# (ClinVar's placement guard can still withhold one, counted on its own);
# ``reference_carried_not_in_file`` the sites of that kind a plain VCF has
# no record at.
# ADR-0051: ``input.array_quality`` counts what the parse of an array file
# saw (``di_calls``, ``unreadable_genotypes``, ``not_genotyped``,
# ``wrong_column_rows``), and ``input.probe_classes`` the array calls
# ClinVar never matches at an aggregate-P/LP site
# (``i_probes_at_plp_loci``, ``di_calls_at_plp_rsids``, and since v13
# ``foreign_allele_calls_at_plp_loci``: chip calls naming a base their own
# rsID does not list at the locus). Both are null for
# VCF input; ``probe_classes`` is also null when ClinVar did not run.
# ADR-0069: ``input.placement`` says how a file without positions (an rsID
# and genotype list) was placed on GRCh38 from the rsID identity table:
# ``{build, rows, placed, complemented, unplaced}``, ``unplaced`` counting
# rows by reason (``not_an_rsid``, ``not_in_table``, ``palindromic``,
# ``both_fit``, ``no_fit``, ``di_call``). Null for files with positions.
# An unplaced row's findings have a null ``chromosome`` and ``position``.
# GWAS annotations carry ``effect_direction`` (``increases``,
# ``decreases``, ``unknown``; empty on other sources), and the top-level
# ``strand_abstentions`` gives, per strand-checked source that ran
# (``gwas``, ``snpedia``), the counts not assessed by reason
# (``not_in_identity_table``, ``palindromic``, ``both_fit``, ``no_fit``;
# ``both_fit`` since 2.6.0, ADR-0066): GWAS association rows, SNPedia
# sites.
# v7 -> v8 bump (ADR-0033): ``input.build_source`` says where the build came
# from (ADR-0044 vocabulary: override, contig_lengths, seeds, assembly_header,
# file_label, default) and ``input.build_evidence`` records the evidence
# beside it (the file's own label, the contig-length verdict, the known-SNP
# counts). Both are null when the result carries no build diagnostics.
# v6 -> v7 bump (ADR-0033): every annotation carries ``plausibility``, the
# zygosity x gnomAD frequency quality-control flag (ADR-0041); the
# ``input`` block carries ``gvcf`` and ``vcf_quality`` (null for non-VCF
# input); ``high_value_no_calls`` entries carry ``reason``; ``input.method``
# names a declared genotyping method (null when none). All land in the
# same unreleased version, so one bump covers them.
# v4 → v5 bump: enters the ADR-0035 cluster contract. The cluster fields
# (variant.ref via Variant model, annotation.trait / .p_value / .phecode via
# Annotation model) all arrived under v5 in the v2.1 series. v4
# consumers reading v5 output still succeed — every v4 field is unchanged.


def _vcf_quality_dict(result: AnalysisResult) -> dict | None:
    """What the VCF quality gate did; None for non-VCF input."""
    stats = result.vcf_quality
    if stats is None:
        return None
    return {
        "filtered_rows": stats.filtered_rows,
        "filtered_by_label": dict(sorted(stats.filtered_by_label.items())),
        "kept_filtered": stats.kept_filtered,
        "low_quality_calls": stats.low_quality_calls,
        "min_gq": stats.min_gq,
        "spanning_deletion_calls": stats.spanning_deletion_calls,
        "spanning_deletion_sites": list(stats.spanning_deletion_sites),
        "symbolic_rows": stats.symbolic_rows,
        "half_calls": stats.half_calls,
        "split_site_half_calls": stats.split_site_half_calls,
        "malformed_rows": stats.malformed_rows,
        "no_genotype_rows": stats.no_genotype_rows,
        "unusable_genotype_calls": stats.unusable_genotype_calls,
        "symbolic_allele_calls": stats.symbolic_allele_calls,
        "trimmed_matches": stats.trimmed_matches,
        "clinvar_ref_mismatches": stats.clinvar_ref_mismatches,
        "reference_source_conflicts": stats.reference_source_conflicts,
        "reference_ploidy_conflicts": stats.reference_ploidy_conflicts,
        "reference_carried_calls": stats.reference_carried_calls,
        "reference_carried_not_in_file": stats.reference_carried_not_in_file,
        "genotype_records": stats.genotype_records,
        "hom_ref_calls": stats.hom_ref_calls,
        "non_reference_calls": stats.non_reference_calls,
        "gvcf_block_target_calls": stats.gvcf_block_target_calls,
        "gvcf_block_low_quality_targets": stats.gvcf_block_low_quality_targets,
    }


def _array_quality_dict(result: AnalysisResult) -> dict | None:
    """What the parse of an array file saw (ADR-0051); None for VCF input."""
    stats = result.array_quality
    if stats is None:
        return None
    return {
        "di_calls": stats.di_calls,
        "unreadable_genotypes": stats.unreadable_genotypes,
        "not_genotyped": stats.not_genotyped,
        "wrong_column_rows": stats.wrong_column_rows,
    }


def _annotation_dict(a: Annotation) -> dict:
    """Serialize an annotation, adding AM caveat for non-protein sources."""
    d = annotation_to_public_dict(a)
    d["zygosity"] = a.zygosity_code
    if a.am_pathogenicity is not None and a.source == "pharmgkb":
        d["am_caveat"] = "protein structure impact only"
    return d


__all__ = ["REGULATORY_NOTICE", "SCHEMA_VERSION", "render_json"]


def _license_attributions(
    annotators_used: list[tuple[str, str | None]],
) -> list[dict[str, str]]:
    """Return license attribution dicts from annotator LicenseDescriptors."""
    import logging

    from allelix.annotators import get_annotator_class

    logger = logging.getLogger(__name__)
    result: list[dict[str, str]] = []
    for name, _version in annotators_used:
        cls = get_annotator_class(name)
        if cls is None:
            logger.warning("No annotator class found for '%s' — attribution omitted", name)
            continue
        desc = cls.license
        entry: dict[str, str] = {
            "source": cls.display_name,
            "source_url": desc.source_url or desc.license_url,
            "license": desc.spdx,
            "license_url": desc.license_url,
            "attribution": desc.attribution_text,
        }
        if desc.citation:
            entry["citation"] = desc.citation
        result.append(entry)
    return result


def _abstain_reasons(source: str) -> tuple[str, ...]:
    """A source's ``strand_abstentions`` keys; GWAS also counts ``forward_conflict`` (2.8)."""
    return (
        (*STRAND_ABSTAIN_REASONS, STRAND_FORWARD_CONFLICT)
        if source == "gwas"
        else STRAND_ABSTAIN_REASONS
    )


def render_json(
    result: AnalysisResult,
    *,
    output_path: Path,
    min_magnitude: float = 0.0,
    category: str | None = None,
    genes: Iterable[str] | None = None,
    rsids: Iterable[str] | None = None,
    source_min_magnitudes: dict[str, float] | None = None,
    diff: DiffResult | None = None,
    high_value_no_calls: list[dict[str, str]] | None = None,
    high_value_unchecked: list[dict[str, object]] | None = None,
    panel_info: dict[str, object] | None = None,
    only_sources: Iterable[str] | None = None,
) -> int:
    """Write a JSON report to `output_path`. Returns the number of annotations included."""
    from allelix.reports.same_gene_hets import (
        compute_same_gene_het_groups,
        same_gene_het_groups_to_dicts,
    )

    only_filter: list[str] | None = None
    if only_sources is not None:
        raw_only = list(only_sources)
        if not raw_only:
            msg = "only_sources must not be empty; pass None for unrestricted scope"
            raise ValueError(msg)
        for src in raw_only:
            if not isinstance(src, str) or src not in ONLY_CANONICAL_SOURCES:
                msg = (
                    f"Invalid only_sources entry {src!r}; "
                    f"expected canonical source in {sorted(ONLY_CANONICAL_SOURCES)}"
                )
                raise ValueError(msg)
        only_filter = sorted(set(raw_only))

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
    same_gene_hets = compute_same_gene_het_groups(
        filtered,
        allowed_genes=gene_filter,
        allowed_rsids=rsid_filter,
        hom_ref_alleles=result.hom_ref_alleles,
    )
    diag = result.build_diagnostics
    payload: dict = {
        "schema_version": SCHEMA_VERSION,
        "allelix_version": __version__,
        "generated_at": datetime.now(UTC).isoformat(),
        "regulatory_notice": REGULATORY_NOTICE,
        "input": {
            "file": display_filename(result.file_path),
            "format": result.parser_name,
            "method": result.input_method or None,
            "sample_id": result.sample_id,
            "build": result.build,
            "build_source": diag.source if diag is not None else None,
            "build_evidence": diag.evidence() if diag is not None else None,
            "total_variants": result.total_variants,
            "skipped_lines": result.skipped_count,
            "unplaced_contig_calls": result.unplaced_contig_calls,
            "gvcf": result.vcf_quality is not None and result.vcf_quality.is_gvcf,
            "vcf_quality": _vcf_quality_dict(result),
            "array_quality": _array_quality_dict(result),
            "placement": result.placement.to_dict() if result.placement is not None else None,
            "probe_classes": dict(result.probe_classes)
            if result.probe_classes is not None
            else None,
            "consequence": result.consequence_summary.to_dict()
            if result.consequence_summary is not None
            else None,
        },
        "annotators": [
            {"name": name, "version": version} for name, version in result.annotators_used
        ],
        "sources": [record.to_dict() for record in result.sources],
        "report_warnings": [warning.to_dict() for warning in result.report_warnings],
        "filters": {
            "min_magnitude": min_magnitude,
            "category": category,
            "genes": sorted(gene_filter) if gene_filter is not None else None,
            "rsids": sorted(rsid_filter) if rsid_filter is not None else None,
            "panel": panel_info,
            "only": only_filter,
        },
        "clinvar": {
            "pathogenic_rows_scored_down": result.clinvar_scored_down,
            "unrecognised_rows_hidden": result.clinvar_unrecognised,
            "common_allele_rows_scored_down": result.clinvar_common_allele,
            "scored_down_variants": [
                scored_down_variant_dict(a) for a in result.clinvar_scored_down_variants
            ],
        },
        "strand_abstentions": {
            source: {reason: counts.get(reason, 0) for reason in _abstain_reasons(source)}
            for source, counts in sorted(result.strand_abstentions.items())
        },
        "same_gene_het_groups": same_gene_het_groups_to_dicts(same_gene_hets),
        "annotations": [_annotation_dict(a) for a in filtered],
    }

    license_attrs = _license_attributions(result.annotators_used)
    if license_attrs:
        payload["license_attributions"] = license_attrs

    if high_value_no_calls:
        payload["high_value_no_calls"] = high_value_no_calls
    if high_value_unchecked:
        payload["high_value_unchecked"] = high_value_unchecked

    # When --filter-file supplied a panel, every requested rsID is in one
    # of four states (ADR-0051), decided from the shown (post-filter)
    # annotations; ``variants`` is sorted by state, then rsID.
    panel_coverage = result.panel_coverage(filtered)
    if panel_coverage is not None:
        payload["panel_coverage"] = panel_coverage

    if diff is not None:
        from allelix.reports.diff import diff_annotation_to_dict, summarize_diff

        payload["diff"] = {
            "previous_report": diff.previous_generated_at,
            "summary": summarize_diff(diff),
            "new": [annotation_to_public_dict(a) for a in diff.new],
            "changed": [diff_annotation_to_dict(c) for c in diff.changed],
            "removed": diff.removed,
        }
        if diff.notes:
            payload["diff"]["notes"] = diff.notes

    atomic_write_text(
        output_path,
        json.dumps(payload, indent=2, sort_keys=False) + "\n",
        input_path=result.file_path,
    )
    return len(filtered)
