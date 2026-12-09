# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Same-gene multiple heterozygous ClinVar Pathogenic / Likely pathogenic grouping.

Groups qualifying heterozygous ClinVar P/LP findings by gene after ClinVar's
aggregate-conflict and zero-star BA1 common-allele score-down rules have run.
Reports cis/trans phase status strictly when phased VCF genotypes share an
explicit identical integer ``PS`` (phase set); all unphased, array, or
different/missing-``PS`` groups are labelled ``"unknown"`` with explicit
plain-language phasing context.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import TYPE_CHECKING

from allelix.annotators.clinvar import QUALIFYING_PLP_LABELS
from allelix.models import HEMIZYGOUS_DELETION, HETEROZYGOUS
from allelix.parsers._helpers import normalize_chromosome
from allelix.reports._pipeline import gene_tokens
from allelix.utils.allele import trim_allele_pair

if TYPE_CHECKING:
    from collections.abc import Collection, Iterable, Mapping, Sequence

    from allelix.models import Annotation

PHASE_IN_TRANS = "in_trans"
PHASE_IN_CIS = "in_cis"
PHASE_UNKNOWN = "unknown"

_QUALIFYING_SIGNIFICANCES = frozenset(f"clinvar_{label}" for label in QUALIFYING_PLP_LABELS)
_NON_SYMBOL_SENTINELS = frozenset({"-", "."})

_MSG_PHASE_UNKNOWN_UNPHASED = (
    "Phase unknown — cannot determine whether these variants are on the same "
    "chromosome (cis) or opposite chromosomes (trans) from unphased data."
)
_MSG_PHASE_UNKNOWN_SEPARATE_PS = (
    "Phase unknown — cannot determine whether these variants are on the same "
    "chromosome (cis) or opposite chromosomes (trans) across separate or missing phase sets."
)
_MSG_PHASE_UNKNOWN_CONFLICT = (
    "Phase unknown — contradictory phase observations were recorded for at least one "
    "variant in this gene."
)


def _variant_display_label(
    v: SameGeneHetVariant,
    rsid_counts: Mapping[str, int] | None = None,
) -> str:
    allele_tag = ""
    if v.chromosome and v.position is not None:
        allele_tag = (
            f"chr{v.chromosome}:{v.position} {v.ref}>{v.alt}"
            if v.ref
            else f"chr{v.chromosome}:{v.position}"
        )
    elif v.ref or v.alt:
        allele_tag = f"{v.ref}>{v.alt}" if v.ref else v.alt

    if v.rsid:
        if rsid_counts is not None and rsid_counts.get(v.rsid, 0) > 1 and allele_tag:
            return f"{v.rsid} ({allele_tag})"
        return v.rsid
    return allele_tag or "variant"


@dataclass(frozen=True)
class SameGeneHetVariant:
    """One distinct qualifying heterozygous ClinVar P/LP variant in a gene group."""

    rsid: str
    chromosome: str
    position: int | None
    ref: str
    alt: str
    genotype: str
    significance: str
    condition: str
    review_status: str
    magnitude: float
    phased: bool
    phase_set: int | None
    haplotype: int | None

    def to_dict(self) -> dict[str, object]:
        """Serialize one variant member for JSON reports."""
        return {
            "rsid": self.rsid,
            "chromosome": self.chromosome,
            "position": self.position,
            "ref": self.ref,
            "alt": self.alt,
            "genotype": self.genotype,
            "significance": self.significance,
            "condition": self.condition,
            "review_status": self.review_status,
            "magnitude": self.magnitude,
            "phased": self.phased,
            "phase_set": self.phase_set,
            "haplotype": self.haplotype,
        }


@dataclass(frozen=True)
class SameGeneHetGroup:
    """Two or more distinct heterozygous ClinVar P/LP findings in the same gene."""

    gene: str
    phase_status: str
    phase_set: int | None
    message: str
    variants: tuple[SameGeneHetVariant, ...]

    def to_dict(self) -> dict[str, object]:
        """Serialize one gene group for JSON reports."""
        return {
            "gene": self.gene,
            "variant_count": len(self.variants),
            "phase_status": self.phase_status,
            "phase_set": self.phase_set,
            "message": self.message,
            "variants": [v.to_dict() for v in self.variants],
        }


def _valid_gene_symbols(gene_field: str) -> tuple[str, ...]:
    """Extract valid uppercase HGNC gene symbols from ClinVar's gene field."""
    return tuple(
        sorted(
            tok
            for tok in gene_tokens(gene_field, source="clinvar")
            if tok and tok not in _NON_SYMBOL_SENTINELS
        )
    )


def _is_passing_clinvar_plp(a: Annotation) -> bool:
    """Whether ``a`` is an un-capped ClinVar P/LP observation (any zygosity)."""
    if a.source != "clinvar":
        return False
    if a.significance not in _QUALIFYING_SIGNIFICANCES:
        return False
    if a.aggregate_capped or a.common_allele_capped or a.outside_aggregate:
        return False
    return bool(_valid_gene_symbols(a.gene or ""))


def _variant_dedup_key(a: Annotation) -> tuple[object, ...]:
    """Distinct-variant key within a gene so multiple submissions collapse to one."""
    ref = a.locus_ref or ""
    if a.locus is not None and a.locus[1] > 0:
        return ("locus", a.locus[0], a.locus[1], ref, a.alt)
    return ("rsid", a.rsid, ref, a.alt)


def _determine_phase(
    variants: Sequence[SameGeneHetVariant],
    *,
    has_conflict: bool = False,
) -> tuple[str, int | None, str]:
    """Classify cis / trans / unknown strictly from chromosome-scoped integer ``PS``."""
    by_ps_haps: dict[tuple[str, int], set[int]] = {}
    by_ps_indices: dict[tuple[str, int], list[int]] = {}
    all_have_ps = True
    any_phased = any(v.phased for v in variants)
    for idx, v in enumerate(variants):
        if v.phased and v.chromosome and v.phase_set is not None and v.haplotype is not None:
            ps_key = (v.chromosome, v.phase_set)
            by_ps_haps.setdefault(ps_key, set()).add(v.haplotype)
            by_ps_indices.setdefault(ps_key, []).append(idx)
        else:
            all_have_ps = False

    rsid_counts = Counter(v.rsid for v in variants if v.rsid)

    # Any single chromosome-scoped phase set with opposite haplotypes proves trans.
    for ps_key in sorted(by_ps_haps):
        if by_ps_haps[ps_key] == {0, 1}:
            chrom, ps = ps_key
            proven_set = set(by_ps_indices[ps_key])
            unresolved = [v for i, v in enumerate(variants) if i not in proven_set]
            if not unresolved:
                return (
                    PHASE_IN_TRANS,
                    ps,
                    f"Phased VCF genotypes on chr{chrom} in phase set {ps} place variants on "
                    "opposite haplotypes (in trans).",
                )
            proven_labels = ", ".join(
                _variant_display_label(variants[i], rsid_counts) for i in by_ps_indices[ps_key]
            )
            unresolved_labels = ", ".join(
                _variant_display_label(v, rsid_counts) for v in unresolved
            )
            return (
                PHASE_IN_TRANS,
                ps,
                f"Phased VCF genotypes on chr{chrom} in phase set {ps} place {proven_labels} "
                f"on opposite haplotypes (in trans); phase of {unresolved_labels} is unresolved.",
            )

    # All variants in the group share one chromosome-scoped phase set and one haplotype -> in cis.
    if not has_conflict and all_have_ps and len(by_ps_haps) == 1:
        chrom, ps = next(iter(by_ps_haps))
        return (
            PHASE_IN_CIS,
            ps,
            f"Phased VCF genotypes on chr{chrom} in phase set {ps} place these variants on the "
            "same haplotype (in cis).",
        )

    if has_conflict:
        return PHASE_UNKNOWN, None, _MSG_PHASE_UNKNOWN_CONFLICT
    if any_phased:
        return PHASE_UNKNOWN, None, _MSG_PHASE_UNKNOWN_SEPARATE_PS
    return PHASE_UNKNOWN, None, _MSG_PHASE_UNKNOWN_UNPHASED


def annotation_vcf_allele_keys(a: Annotation) -> tuple[tuple[str, int, str, str], ...]:
    """Normalized ``(chrom, pos, ref, alt)`` keys of the originating VCF allele(s) for ``a``.

    For reference-carried ClinVar findings (e.g. GRCh37 F5 rs6025 where ClinVar
    scores ``REF=T, ALT=T`` on a heterozygous VCF call ``T>C``), matches the
    heterozygote's originating VCF allele pair ``(chrom, pos, REF, non_ref_alt)``
    rather than ``REF>REF``.
    """
    keys: list[tuple[str, int, str, str]] = []
    if a.record_key is not None:
        rc, rp, rr, ra = a.record_key
        if rc and rp > 0 and rr and ra and ra.upper() != rr.upper():
            tpos, tref, talt = trim_allele_pair(rp, rr.upper(), ra.upper())
            keys.append((normalize_chromosome(rc), tpos, tref, talt))
    if a.locus is not None and a.locus[1] > 0 and a.locus_ref:
        chrom = normalize_chromosome(a.locus[0])
        pos = a.locus[1]
        ref = a.locus_ref.upper()
        if a.alt and a.alt.upper() != ref:
            tpos, tref, talt = trim_allele_pair(pos, ref, a.alt.upper())
            key = (chrom, tpos, tref, talt)
            if key not in keys:
                keys.append(key)
        if a.reference_carries_alt or (a.alt and a.alt.upper() == ref):
            for carried in a.carried_alleles:
                calt = carried.upper()
                if calt and calt != ref and calt != "-":
                    tpos, tref, talt = trim_allele_pair(pos, ref, calt)
                    key = (chrom, tpos, tref, talt)
                    if key not in keys:
                        keys.append(key)
    return tuple(keys)


def compute_same_gene_het_groups(
    annotations: Sequence[Annotation],
    *,
    allowed_genes: Iterable[str] | None = None,
    allowed_rsids: Iterable[str] | None = None,
    hom_ref_alleles: Collection[tuple[str, int, str, str]] | None = None,
) -> list[SameGeneHetGroup]:
    """Group qualifying heterozygous ClinVar P/LP annotations with >= 2 distinct variants/gene.

    Reconciles all passing ClinVar P/LP observations of an allele (including
    homozygous ALT, contradictory phase, or passing allele-specific hom-ref
    VCF observations) before selecting heterozygous members, so contradictory
    observations at one allele leave its phase unresolved regardless of order.

    When ``allowed_genes`` is provided without a matching ``allowed_rsids``
    selection (e.g. ``--panel acmg-sf`` or a gene-only filter), only group
    labels inside ``allowed_genes`` are emitted while each annotation keeps its
    full source gene field intact. Annotations selected via ``allowed_rsids``
    (e.g. an rsID-only or mixed ``--filter-file``) keep all of their valid gene
    labels eligible.
    """
    gene_allowlist = (
        {g.strip().upper() for g in allowed_genes if g and g.strip()}
        if allowed_genes is not None
        else None
    )
    rsid_allowlist = (
        {r.strip().lower() for r in allowed_rsids if r and r.strip()}
        if allowed_rsids is not None
        else None
    )
    ref_allele_set: frozenset[tuple[str, int, str, str]] = (
        frozenset(
            (normalize_chromosome(c), *trim_allele_pair(p, r.upper(), alt.upper()))
            for c, p, r, alt in hom_ref_alleles
        )
        if hom_ref_alleles
        else frozenset()
    )
    by_gene: dict[str, dict[tuple[object, ...], list[Annotation]]] = {}
    for a in annotations:
        if not _is_passing_clinvar_plp(a):
            continue
        key = _variant_dedup_key(a)
        matched_by_rsid = bool(rsid_allowlist and a.rsid and a.rsid.lower() in rsid_allowlist)
        for gene in _valid_gene_symbols(a.gene or ""):
            if not matched_by_rsid and gene_allowlist is not None and gene not in gene_allowlist:
                continue
            by_gene.setdefault(gene, {}).setdefault(key, []).append(a)

    groups: list[SameGeneHetGroup] = []
    for gene in sorted(by_gene):
        reconciled: list[tuple[Annotation, bool, int | None, int | None, bool]] = []
        for bucket in by_gene[gene].values():
            het_entries = [
                a for a in bucket if a.zygosity_code in (HETEROZYGOUS, HEMIZYGOUS_DELETION)
            ]
            if not het_entries:
                continue
            rep = min(
                het_entries,
                key=lambda a: (
                    -a.magnitude,
                    a.rsid,
                    a.genotype_match,
                    a.significance,
                    a.condition,
                    a.aggregate_review_status or a.review_status,
                ),
            )
            zygosity_obs = {a.zygosity_code for a in bucket}
            phase_obs = {(a.phased, a.phase_set, a.haplotype_index) for a in bucket}
            has_ref_conflict = bool(
                ref_allele_set
                and any(
                    akey in ref_allele_set
                    for a in bucket
                    for akey in annotation_vcf_allele_keys(a)
                )
            )
            if not has_ref_conflict and len(zygosity_obs) == 1 and len(phase_obs) == 1:
                phased, phase_set, haplotype = next(iter(phase_obs))
                conflict = False
            else:
                phased, phase_set, haplotype = False, None, None
                conflict = True
            reconciled.append((rep, phased, phase_set, haplotype, conflict))

        if len(reconciled) < 2:
            continue

        reconciled.sort(
            key=lambda item: (
                -item[0].magnitude,
                item[0].locus[0] if item[0].locus else "",
                item[0].locus[1] if item[0].locus else 0,
                item[0].rsid,
                item[0].locus_ref or "",
                item[0].alt,
            )
        )
        variants = tuple(
            SameGeneHetVariant(
                rsid=a.rsid,
                chromosome=a.locus[0] if a.locus and a.locus[1] > 0 else "",
                position=a.locus[1] if a.locus and a.locus[1] > 0 else None,
                ref=a.locus_ref or "",
                alt=a.alt,
                genotype=a.genotype_match,
                significance=a.significance,
                condition=a.condition,
                review_status=a.aggregate_review_status or a.review_status,
                magnitude=a.magnitude,
                phased=phased,
                phase_set=phase_set,
                haplotype=haplotype,
            )
            for a, phased, phase_set, haplotype, _conflict in reconciled
        )
        any_conflict = any(conflict for *_rest, conflict in reconciled)
        status, ps, msg = _determine_phase(variants, has_conflict=any_conflict)
        groups.append(
            SameGeneHetGroup(
                gene=gene,
                phase_status=status,
                phase_set=ps,
                message=msg,
                variants=variants,
            )
        )
    return groups


def same_gene_het_groups_to_dicts(
    groups: Sequence[SameGeneHetGroup],
) -> list[dict[str, object]]:
    """Serialize ``SameGeneHetGroup`` entries for JSON reports."""
    return [g.to_dict() for g in groups]
