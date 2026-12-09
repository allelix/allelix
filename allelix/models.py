# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Core data models for genotype variants and reference annotations.

Trust boundary: parsers are responsible for validating raw input. Model
constructors do not enforce chromosome names, position bounds, or allele
encodings — they trust their caller. If a Variant or Annotation is
constructed by code outside the `allelix.parsers` package, the caller owns
the validation.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import TYPE_CHECKING, Protocol, runtime_checkable

if TYPE_CHECKING:
    from allelix.parsers.split_site import SplitSite

NO_CALL_MARKER = "-"
# Array codes for a deletion and an insertion allele (23andMe ``DI``), not bases.
DI_ALLELES = frozenset({"D", "I"})
_BASES = frozenset("ACGT")
DEFAULT_BUILD = "GRCh37"
# A half call's missing allele as reports show it (``T/.``), and its zygosity.
MISSING_ALLELE_DISPLAY = "."
DELETION_ALLELE_DISPLAY = "del"
HALF_CALL = "Half call"

# Zygosity: a machine code in JSON, a display string in HTML and the
# terminal. ``hemizygous`` is a call the file declares haploid (a one-index
# VCF GT, a one-letter array call): one copy of the allele.
# ``hemizygous_deletion`` is a single ALT carried opposite a spanning deletion
# allele ``*`` (e.g. ``1/2`` or ``2|1`` on ``ALT=G,*`` -> ``G/del``; ADR-0076).
HOMOZYGOUS = "homozygous"
HETEROZYGOUS = "heterozygous"
HEMIZYGOUS = "hemizygous"
HEMIZYGOUS_DELETION = "hemizygous_deletion"
HALF_CALL_CODE = "half_call"
NO_CALL_CODE = "no_call"
ZYGOSITY_DISPLAY: dict[str, str] = {
    HOMOZYGOUS: "Homozygous",
    HETEROZYGOUS: "Heterozygous",
    HEMIZYGOUS: "Hemizygous",
    HEMIZYGOUS_DELETION: "Hemizygous (over deletion)",
    HALF_CALL_CODE: HALF_CALL,
    NO_CALL_CODE: "No call",
}


@dataclass(slots=True)
class Variant:
    """A single genotype call: which alleles a sample carries at one position.

    All parsers normalize to this representation. Downstream code (annotators,
    reports) only sees Variants, never raw file formats.

    Attributes:
        rsid: dbSNP reference identifier (e.g., "rs1801133").
        chromosome: Chromosome name. "1"-"22", "X", "Y", or "MT".
        position: 1-based genomic coordinate in the given build.
        allele1: First observed allele. A/T/G/C, multi-base for indels, or "-" for no-call.
        allele2: Second observed allele. Same encoding as allele1.
        build: Reference genome build. "GRCh37" (hg19) or "GRCh38" (hg38).
        ref: Reference allele on the forward strand at this position, when
            known. VCF parsers populate from the REF column; array parsers
            currently leave it None. Required by strand-aware carrier matching
            (ADR-0035) and downstream consumers that need to identify the risk
            allele within the user's pair. None means "cannot resolve" —
            consumers degrade gracefully (return ambiguous, skip strand check,
            etc.) rather than guess.
        ref_from_input: True when ``ref`` came from the input file (a VCF
            REF column), False when it is unknown or was filled in from a
            reference table. ClinVar rows without an rsID match only calls
            whose REF came from the input (ADR-0046).
    """

    rsid: str
    chromosome: str
    position: int
    allele1: str
    allele2: str
    build: str = DEFAULT_BUILD
    ref: str | None = None
    ref_from_input: bool = False
    # pre-resolution rsID stashed when a resolver
    # (`ClinVarAnnotator.bulk_resolve_rsids` or
    # `GnomadAnnotator.bulk_resolve_rsids_from_positions`, both invoked
    # in ``_pipeline._flush()``) recovers the real ``rs...`` ID for a
    # variant that arrived without one — e.g. a DeepVariant gVCF row
    # whose ID column is ``.``, parsed as a positional pseudo-ID like
    # ``chr1:11856378:G:A``. The stamp rewrites ``rsid`` to the
    # recovered value so every downstream call site that compares
    # ``v.rsid`` against a requested set (panel coverage, high-value
    # match, extract, PLINK ref/alt, GWAS must-include) works
    # transparently; ``original_rsid`` holds the pre-stamp value
    # purely for audit / debug.
    #
    # **DEBUG-ONLY — do not branch production logic on this field.**
    # Reading ``original_rsid`` outside of logging, debugging, or
    # ``__repr__``-style introspection couples production behavior to
    # provenance metadata and turns this into an unintended API
    # surface. The serialization-guard test in
    # ``tests/test_original_rsid_never_serializes.py`` asserts this
    # field never reaches JSON / HTML / ``--diff`` output.
    original_rsid: str | None = None
    # The file declares one copy: a one-index VCF GT, or a one-letter array
    # call. The parsers still give both alleles (the called one twice), so
    # matching is unchanged; reports show the call as hemizygous.
    haploid: bool = False
    # The file names the chromosome ``25`` or ``XY`` (the pseudo-autosomal
    # region, on X coordinates). ``chromosome`` is ``X`` for every lookup;
    # only PLINK output keeps the file's 25 (2.6.3).
    par: bool = field(default=False, compare=False, repr=False)
    # A numeric or XY chromosome code as the file wrote it (``chr`` dropped,
    # case kept), set only by the readers that map it at parse time (VCF,
    # deCODEme, FTDNA Illumina, FamFinder): the generated PLINK ID of a call
    # without an rsID keeps it, as 2.6.2 wrote it (2.6.3).
    chromosome_as_read: str | None = field(default=None, compare=False, repr=False)
    # Complete literal input ALT field, independent of GT and quality masking.
    # Internal comparison identity; existing model equality remains unchanged.
    input_alt: str | None = field(default=None, compare=False)
    # The VCF data record this call was read from, numbered from 0 in file
    # order (``parsers.vcf.is_data_line``). The annotated-VCF writer stamps
    # only the records a call was read from (2.5.2). None for other inputs.
    record_index: int | None = field(default=None, compare=False, repr=False)
    # A call read from a split site's two records (one ALT each, ADR-0062):
    # each allele with the record it came from, so each finding is stamped
    # on its own allele's record. None for a call of one record.
    allele_records: tuple[tuple[str, int], ...] | None = field(
        default=None, compare=False, repr=False
    )
    # The split site this call was decided from (``parsers.split_site``),
    # which every reader takes instead of deciding again: its records, each
    # carried ALT with the rsID that names it, and its outcome. None for a
    # call of one record.
    split_site: SplitSite | None = field(default=None, compare=False, repr=False)
    # A view of a split site's full call under one of the rsIDs that name its
    # ALTs, for the sources that read by rsID only (``split_site.rsid_views``).
    # Never counted as a call of its own.
    rsid_view: bool = field(default=False, compare=False, repr=False)
    # The other VCF records at this call's CHROM and POS, as the parser read
    # them: (record index, REF, ALT field, ID text). The naming chain names a
    # call with them, a reference-only or no-call sibling too. Empty off VCF
    # input, or for a record alone at its position.
    locus_records: tuple[tuple[int, str, str, str], ...] = field(
        default=(), compare=False, repr=False
    )
    # A half call whose missing copy is a spanning deletion's ``*`` (the GT
    # named it), as the parser read it; never inferred from the ALT list.
    star_half: bool = field(default=False, compare=False, repr=False)
    # The rsIDs a VCF ID column lists (``rs1;rs2``) where the list cannot say
    # which ALT each names: each is bound to the ALT the position lookup gives
    # it. Empty for one ID, or one rsID on a single-ALT record. A call carrying
    # an ALT is named by the first entry only when the identity table places
    # it on that ALT, or, on a single-ALT record, when that first entry itself
    # has no identity placement (``listed_fallback``); a no-call keeps it.
    listed_rsids: tuple[str, ...] = field(default=(), compare=False, repr=False)
    # Exact non-rsID tokens written in a VCF ID column (e.g., vendor IDs like
    # ``VG01S1234`` or ``RSPO1``), preserved at parse time solely for
    # ``allelix extract`` matching. Never used for rsID placement, allele
    # naming, or report serialization.
    source_id_tokens: tuple[str, ...] = field(default=(), compare=False, repr=False)
    # At a site with more than one ALT, each ALT's one name (``alt_naming``),
    # keyed by the ALT as the call carries it; None elsewhere.
    alt_names: dict[str, str] | None = field(default=None, compare=False, repr=False)
    # The single naming chain's result for every real ALT of every record behind
    # this call (``annotators.naming_chain``), keyed by (record index, ALT as the
    # record writes it), each with its source and its rejections; None where the
    # chain did not run (a call not read from a VCF record).
    naming: dict | None = field(default=None, compare=False, repr=False)
    # The chain found this call to be a whole-call identity conflict (ADR-0063):
    # its own written rsID, or the position match that would name it, is placed
    # elsewhere; the identity guard withholds the call.
    naming_conflict: bool = field(default=False, compare=False, repr=False)
    # The records of a joined call (a split site's exact pair) that are the conflict on their own,
    # while another record of the call is not: rejection belongs to a source and an ALT, so
    # those records' ALTs (as the call carries them) are named by nothing and read by no
    # source, and each counts once; the other records keep their own call (as 2.7.1).
    naming_conflict_alts: frozenset[str] = field(default=frozenset(), compare=False, repr=False)
    # Each record of this call whose own written rsID the chain did not reject,
    # with that rsID: its ID column is never rewritten to another name (2.7.1's
    # input-ID rule).
    naming_kept: dict[int, str] = field(default_factory=dict, compare=False, repr=False)
    # The call kept its list's first rsID only because the identity table
    # places that first rsID nowhere on the build (or there is no table), as
    # 2.7.1 read it; a later listed rsID may be placed elsewhere. That name is
    # not evidence of placement, so it is still counted as unbound.
    listed_fallback: bool = field(default=False, compare=False, repr=False)
    # A chip call's own rsID's single-base alleles at its build and locus, as
    # the resolution step learns them while filling REF: the identity table's
    # SNV rows and gnomAD's rows of that rsID there. ClinVar adds
    # its own rows of the rsID when it matches. None when the resolution step
    # did not look (VCF input, or a call built directly with its REF); empty
    # when it looked and neither source knows the rsID there.
    allele_evidence: frozenset[str] | None = field(default=None, compare=False, repr=False)
    # True when a VCF diploid call uses the phased separator ``|``.
    phased: bool = field(default=False, compare=False, repr=False)
    # Integer VCF FORMAT ``PS`` (phase set) when phased and explicitly present;
    # None for unphased, non-VCF, missing (``.``), or non-integer values.
    phase_set: int | None = field(default=None, compare=False, repr=False)
    # True when a VCF record carries INFO flag ``TYPED`` or ``TYPED_ONLY``
    # (directly genotyped scaffold probe in an imputed VCF; ADR-0076).
    info_typed: bool = field(default=False, compare=False, repr=False)

    def __post_init__(self) -> None:
        """Normalize allele case at construction (ADR-0035).

        Reference databases (ClinVar, gnomAD, ClinPGx, etc.) all ship
        uppercase alleles, and carrier matching is raw set membership
        against ``{allele1, allele2}`` — a lowercase user allele would
        silently fail to match and zero annotations would be produced
        for a real carrier. Production parsers all emit uppercase
        today, but a user-supplied filter file (custom panel) or a
        future format variant could leak lowercase through. Normalize
        at the model boundary so the invariant is impossible to
        violate downstream. The no-call marker is left as-is;
        multi-base alleles (indels) are uppercased in place.

        ``ref`` (ADR-0035) is a sibling allele field feeding the same
        downstream matching path (strand-aware carrier matching
        compares ``ref`` against ``{allele1, allele2}`` and against
        gnomAD's uppercased REF). VCFs derived from soft-masked
        references emit lowercase bases in the REF column, so the
        same normalization applies here for the same reason.
        """
        if self.allele1 and self.allele1 != NO_CALL_MARKER:
            self.allele1 = self.allele1.upper()
        if self.allele2 and self.allele2 != NO_CALL_MARKER:
            self.allele2 = self.allele2.upper()
        if self.ref is not None and self.ref != NO_CALL_MARKER:
            self.ref = self.ref.upper()
        if self.input_alt is not None:
            self.input_alt = self.input_alt.upper()

    @property
    def is_heterozygous(self) -> bool:
        """True if the two alleles differ (and neither is a no-call)."""
        if self.is_no_call:
            return False
        return self.allele1 != self.allele2

    @property
    def is_no_call(self) -> bool:
        """True if either allele is the no-call marker.

        Typically indicates assay failure at this position, but the precise
        meaning is format-dependent (some VCFs use `-` for indel deletions).
        """
        return self.allele1 == NO_CALL_MARKER or self.allele2 == NO_CALL_MARKER

    @property
    def foreign_alleles(self) -> bool:
        """True when a single-base call names a base outside ``allele_evidence``.

        Only what the resolution step learned; ClinVar decides with its own
        rows of the rsID added (``ClinVarAnnotator._annotations_for``).
        """
        called = {a.upper() for a in (self.allele1, self.allele2) if a and a != NO_CALL_MARKER}
        evidence = self.allele_evidence or frozenset()
        if not called or not called <= _BASES or not evidence:
            return False
        return not called <= evidence

    @property
    def is_di_call(self) -> bool:
        """True for an array call with a ``D`` or ``I`` allele (ADR-0070).

        A deletion or insertion code, not a base: no source interprets it
        (ADR-0070: chip D/I calls are not interpreted). It is counted, and named
        at a high-value rsID, among the unchecked D/I calls.
        """
        return self.allele1 in DI_ALLELES or self.allele2 in DI_ALLELES

    @property
    def is_half_call(self) -> bool:
        """True for a VCF call with one allele called and the other missing.

        GT ``./1`` or ``1/.`` (ADR-0047). ``is_no_call`` is also true for
        it: sources that need both alleles (ClinPGx, SNPedia) skip it, and
        those that need only a carried allele (ClinVar, GWAS) assess the
        called one. An array call never counts: its REF does not come from
        the input.
        """
        return self.ref_from_input and (self.allele1 == NO_CALL_MARKER) != (
            self.allele2 == NO_CALL_MARKER
        )

    @property
    def carried_pair(self) -> tuple[str, str]:
        """The two alleles for allele-membership checks.

        A half call's called allele stands for both, so a check of "which
        alleles does the user carry" sees only real alleles. Never use it
        for zygosity or copy counts.
        """
        if self.is_half_call:
            called = self.allele2 if self.allele1 == NO_CALL_MARKER else self.allele1
            return called, called
        return self.allele1, self.allele2

    @property
    def hemizygous_deletion(self) -> bool:
        """True when one allele is carried opposite a spanning deletion (``*``)."""
        return self.star_half and not (
            self.allele1 == NO_CALL_MARKER and self.allele2 == NO_CALL_MARKER
        )

    @property
    def genotype(self) -> str:
        """Human-readable genotype string (e.g., "C/T")."""
        return f"{self.allele1}/{self.allele2}"


@runtime_checkable
class PublicVariant(Protocol):
    """Read-only public structural view of a normalized genotype call (ADR-0077).

    Exposes only the stable biological attributes and convenience properties
    guaranteed across Allelix 3.x; internal VCF/split-site bookkeeping fields
    on ``Variant`` are intentionally excluded.
    """

    @property
    def rsid(self) -> str:
        """Reference dbSNP rsID or positional fallback identifier."""
        ...

    @property
    def chromosome(self) -> str:
        """Normalized chromosome name (``1``-``22``, ``X``, ``Y``, ``MT``)."""
        ...

    @property
    def position(self) -> int:
        """1-based genomic position in ``build``."""
        ...

    @property
    def allele1(self) -> str:
        """First observed allele (uppercase base/indel or no-call marker)."""
        ...

    @property
    def allele2(self) -> str:
        """Second observed allele (uppercase base/indel or no-call marker)."""
        ...

    @property
    def build(self) -> str:
        """Genome assembly build (``GRCh37``, ``GRCh38``, or ``GRCh36``)."""
        ...

    @property
    def ref(self) -> str | None:
        """Forward-strand reference allele when known, else None."""
        ...

    @property
    def ref_from_input(self) -> bool:
        """True when ``ref`` came directly from the input file (VCF REF column)."""
        ...

    @property
    def haploid(self) -> bool:
        """True when the input file declared a haploid (single-copy) call."""
        ...

    @property
    def hemizygous_deletion(self) -> bool:
        """True when a single allele is carried opposite a spanning deletion (``*``)."""
        ...

    @property
    def is_no_call(self) -> bool:
        """True when either allele is the no-call marker."""
        ...

    @property
    def is_half_call(self) -> bool:
        """True for a VCF call with one called allele and one missing allele."""
        ...

    @property
    def is_heterozygous(self) -> bool:
        """True when both alleles are called and distinct."""
        ...

    @property
    def is_di_call(self) -> bool:
        """True for an array call containing a ``D`` or ``I`` indel code."""
        ...

    @property
    def carried_pair(self) -> tuple[str, str]:
        """Pair of real alleles for carrier-membership checks."""
        ...

    @property
    def genotype(self) -> str:
        """Human-readable genotype string (e.g., ``C/T``)."""
        ...


class AnnotationInvariantError(ValueError):
    """An Annotation was constructed in violation of an allele-identity invariant."""


# Sources whose ``Annotation.alt`` names a non-reference allele the user
# carries. GWAS is deliberately absent: its ``alt`` is the effect (risk)
# allele reported by the study, which may be the reference allele.
ALT_IS_NON_REFERENCE_SOURCES: frozenset[str] = frozenset({"clinvar", "pharmgkb", "snpedia"})


@dataclass(slots=True)
class Annotation:
    """A claim about a variant sourced from a specific reference database.

    Allelix never asserts variant significance directly — every Annotation is
    attributed to its source database. See README § Regulatory Posture.

    Attributes:
        source: Lowercase database identifier (e.g., "clinvar", "pharmgkb").
        rsid: The variant this annotation applies to.
        significance: Source-prefixed classification (e.g., "clinvar_pathogenic").
        category: Coarse filter bucket. Use non-diagnostic labels: "clinical",
            "pharma", "carrier", "trait", "methylation". Never bare medical terms
            like "pathogenic" — those would read as Allelix's own classification.
        magnitude: 0-10 importance score (SNPedia-style).
        description: Human-readable explanation.
        attribution: Display name of the source ("ClinVar", "ClinPGx", ...).
        genotype_match: Which genotype triggers this annotation. For SNVs this
            is a concatenated, sorted allele pair (e.g., "AG", "TT"); the slash
            form (e.g., "AT/A") appears only for indels.
        references: PubMed IDs or URLs supporting the claim.
        condition: Disease or condition name, if applicable.
        gene: Gene symbol, if known.
        review_status: The ClinVar submission's own review status (its tier),
            empty for non-ClinVar.
        alt: The allele the annotation is about. For ClinVar, ClinPGx and
            SNPedia this is a non-reference allele the user carries. For the
            GWAS Catalog it is the study's effect (risk) allele, which may be
            the reference allele; empty when the study does not report one.
        is_must_include: Internal flag for GWAS rollup; excluded from public output.
        plausibility: Quality-control flag from the call's zygosity and the
            allele's gnomAD frequency (ADR-0041, ADR-0050): "plausible",
            "suspicious", "implausible" or "not_assessed". Never suppresses
            the annotation.
        plausibility_reason: Why plausibility was not assessed (ADR-0050):
            "no_frequency", "gnomad_not_run", "chromosome", "half_call",
            "no_allele"; empty when it was assessed.
    """

    source: str
    rsid: str
    significance: str
    category: str
    magnitude: float
    description: str
    attribution: str
    genotype_match: str
    references: list[str] = field(default_factory=list)
    condition: str = ""
    gene: str = ""
    review_status: str = ""
    alt: str = ""
    # Internal flag — see ``_INTERNAL_ANNOTATION_FIELDS`` below. Excluded
    # from every public serialization path (JSON report, diff entries,
    # diff change records). If you add another internal-only field,
    # extend the frozenset; the three call sites all read from it.
    is_must_include: bool = False
    allele_frequency: float | None = None
    am_pathogenicity: float | None = None
    am_class: str = ""
    cadd_phred: float | None = None
    plausibility: str = ""
    plausibility_reason: str = ""
    # ADR-0035 cluster manifest: structured GWAS fields promoted out of
    # the rendered ``description`` prose. `description` still carries the same
    # rendered text for HTML / terminal display, but downstream code (rollup,
    # diff, future consumers) reads the structured fields directly instead of
    # regex-parsing prose. Populated by the GWAS annotator; empty / None on
    # non-GWAS rows.
    trait: str = ""
    p_value: float | None = None
    pvalue_mlog: float | None = None
    phecode: str = ""
    # GWAS rows only: what the study's effect allele does,
    # ``increases``, ``decreases`` or ``unknown``; empty on other sources.
    effect_direction: str = ""
    # ADR-0045, ClinVar rows only (empty / None / False elsewhere):
    # ``clinvar_aggregate``: ClinVar's own classification of the variant.
    # ``aggregate_review_status``: ClinVar's review status of that
    #   classification (variant_summary ReviewStatus), which its stars show;
    #   ``review_status`` stays the submission's own tier.
    # ``submitters_same`` of ``submitters_total``: how many of the
    #   submitters it counts gave this row's classification.
    # ``aggregate_capped``: the magnitude was lowered to the aggregate's.
    # ``outside_aggregate``: an outranked P/LP submission, reported because
    #   the aggregate is not a disease classification (drug response, ...).
    # ``common_allele_capped`` (ADR-0052, ADR-0073): a zero-star P/LP submission
    #   on an allele whose gnomAD outbred continental FAF95 is at least 5%,
    #   scored below the default floor.
    # ``clinvar_allele_af`` (ADR-0052, ADR-0073): gnomAD's outbred continental
    #   FAF95 (``fafmax_faf95_max``) for ClinVar's own allele, set on a
    #   zero-star P/LP row when present in gnomAD.
    # 2.8: the gene effect of the annotation's own ALT on its gene's main
    # transcript, with its other entries (``consequence.report``); None
    # where no transcript holds it or the transcript caches are not ready.
    consequence: dict | None = None
    clinvar_aggregate: str = ""
    aggregate_review_status: str = ""
    submitters_same: int | None = None
    submitters_total: int | None = None
    aggregate_capped: bool = False
    outside_aggregate: bool = False
    common_allele_capped: bool = False
    clinvar_allele_af: float | None = None
    # ADR-0076 evidence calibration flags (JSON v19 public fields, default False):
    # ``single_submitter_common_allele``: 1-star single-submitter ClinVar P/LP
    #   with gnomAD outbred continental FAF95 >= 5% (magnitude kept intact).
    # ``imputed_rare_call``: rare non-directly-typed call on an imputed input.
    single_submitter_common_allele: bool = False
    imputed_rare_call: bool = False
    # Internal allele-identity context for the construction invariants
    # below. Excluded from every public serialization via
    # ``_INTERNAL_ANNOTATION_FIELDS`` and from equality / repr, so two
    # Annotations with the same public content still compare equal.
    #
    # ``gnomad_faf95``: allele-verified gnomAD outbred continental FAF95
    #   (``fafmax_faf95_max``) from the enrichment query, kept internal so
    #   display surfaces can show FAF95 for any qualifying finding without
    #   altering ``clinvar_allele_af`` (reserved for ADR-0052 zero-star BA1).
    gnomad_faf95: float | None = field(default=None, compare=False, repr=False)
    # ``locus_ref``: forward-strand reference allele at the locus, when the
    #   annotator knows it (the ClinVar row's REF, or ``Variant.ref``).
    # ``carried_alleles``: the user's two alleles in the same orientation
    #   as ``alt`` (complemented when a strand-flipped match fired).
    locus_ref: str | None = field(default=None, compare=False, repr=False)
    carried_alleles: tuple[str, ...] = field(default=(), compare=False, repr=False)
    # ``locus``: the input variant's ``(chromosome, position)`` on the
    #   analysis build, chromosome in Allelix's bare form. Lets enrichment
    #   key every annotation by position rather than by rsID (ADR-0040).
    locus: tuple[str, int] | None = field(default=None, compare=False, repr=False)
    # ``reference_carries_alt``: ``alt`` is the reference base because this
    #   build's reference sequence carries the variant allele (F5 c.1601G>A
    #   on GRCh37): a ClinVar row written REF == ALT, or a ClinPGx / SNPedia
    #   genotype whose alt is derived against the normal allele from the
    #   other build. Exempts the annotation from invariant 2 only.
    reference_carries_alt: bool = field(default=False, compare=False, repr=False)
    # ``record_key``: ``(chromosome, position, REF, ALT)`` of the input VCF
    #   record and allele as written, when the annotation matched only after
    #   trimming that allele (ADR-0047), so ``locus`` and ``alt`` are the
    #   trimmed form. ``--vcf-out`` stamps the record by it.
    record_key: tuple[str, int, str, str] | None = field(default=None, compare=False, repr=False)
    # ``haploid``: the call is one the file declares haploid (Variant.haploid);
    #   ``genotype_match`` then holds the one allele.
    haploid: bool = field(default=False, compare=False, repr=False)
    # ``star_half``: the call carries a real ALT opposite a spanning deletion
    #   ``*`` (Variant.star_half, ADR-0076); zygosity is ``hemizygous_deletion``.
    star_half: bool = field(default=False, compare=False, repr=False)
    # ``info_typed``: True when originating VCF record carried INFO ``TYPED``
    #   or ``TYPED_ONLY`` (exempt from ``imputed_rare_call``; ADR-0076).
    info_typed: bool = field(default=False, compare=False, repr=False)
    # Internal phasing provenance stamped from ``Variant`` in ``_mark_haploid``
    # for same-gene multiple-heterozygous grouping; excluded from per-annotation
    # serialization via ``_INTERNAL_ANNOTATION_FIELDS``.
    phased: bool = field(default=False, compare=False, repr=False)
    phase_set: int | None = field(default=None, compare=False, repr=False)
    haplotype_index: int | None = field(default=None, compare=False, repr=False)
    # ``record_index``: the input VCF record the finding's call was read
    #   from (``Variant.record_index``; None for other inputs). Ploidy and
    #   genotype come from that call alone (ADR-0062). For a split site's
    #   call, the record that carries the finding's allele, so --vcf-out
    #   stamps it there.
    record_index: int | None = field(default=None, compare=False, repr=False)
    # ``call_index``: the call's own record (``Variant.record_index``), the
    #   same as ``record_index`` except for a split site's call, whose
    #   findings all share it: the HTML shows that call as one row (2.7.0).
    call_index: int | None = field(default=None, compare=False, repr=False)
    # ``effect_measure``: ``odds_ratio`` or ``beta`` when the GWAS row's
    #   effect direction was read from one, for the report's plain words.
    effect_measure: str = field(default="", compare=False, repr=False)
    # ``gwas_biallelic_alleles``: resolved two-allele forward set on a biallelic
    #   GWAS site, used by ``rollup_gwas_duplicates`` to pair opposite-allele
    #   MTAG twins on heterozygotes (ADR-0074).
    gwas_biallelic_alleles: frozenset[str] = field(
        default_factory=frozenset, compare=False, repr=False
    )

    def __post_init__(self) -> None:
        """Enforce the allele-identity invariants.

        1. An Annotation whose ``alt`` is set never names an allele the user
           carries zero copies of. Applies to every source. Checked when
           the annotator supplied ``carried_alleles``.
        2. For sources whose ``alt`` means a non-reference allele
           (``ALT_IS_NON_REFERENCE_SOURCES``), ``alt`` is never the
           reference base. GWAS is exempt: its ``alt`` is the study's
           effect (risk) allele, which is often the reference allele.
           Checked when ``locus_ref`` is known. An annotation whose alt is
           the reference base because the build's reference carries the
           variant allele is exempt (``reference_carries_alt``).

        Annotators filter offending source rows before construction; a
        violation here is a programming error, not a data condition.
        """
        if self.alt and self.carried_alleles and self.alt not in self.carried_alleles:
            raise AnnotationInvariantError(
                f"{self.source} annotation for {self.rsid}: alt {self.alt!r} is not "
                f"carried (user alleles {self.carried_alleles!r})"
            )
        if (
            self.source in ALT_IS_NON_REFERENCE_SOURCES
            and self.alt
            and self.locus_ref is not None
            and self.alt == self.locus_ref
            and not self.reference_carries_alt
        ):
            raise AnnotationInvariantError(
                f"{self.source} annotation for {self.rsid}: alt {self.alt!r} is the "
                "reference allele"
            )

    @property
    def zygosity_code(self) -> str:
        """The call's zygosity as a JSON code (homozygous, hemizygous, half_call, ...)."""
        if self.star_half or self.genotype_match.endswith(f"/{DELETION_ALLELE_DISPLAY}"):
            return HEMIZYGOUS_DELETION
        if NO_CALL_MARKER in self.genotype_match:
            return NO_CALL_CODE
        if self.haploid:
            return HEMIZYGOUS
        parts = self.genotype_match.split("/")
        if MISSING_ALLELE_DISPLAY in parts:
            return HALF_CALL_CODE
        if len(parts) != 2:
            return HOMOZYGOUS if len(set(self.genotype_match)) == 1 else HETEROZYGOUS
        return HETEROZYGOUS if parts[0] != parts[1] else HOMOZYGOUS

    @property
    def zygosity(self) -> str:
        """The call's zygosity for display (Homozygous, Hemizygous, Half call, ...)."""
        return ZYGOSITY_DISPLAY[self.zygosity_code]


# Annotation fields that are internal-only and MUST be stripped from every
# public serialization path (JSON report annotations, JSON diff entries,
# diff change records). Adding a new internal field? Extend this frozenset
# and every existing serializer picks up the exclusion automatically — no
# new "remember to strip the field" obligation across N call sites.
#
# (the v2.1.1 "is_must_include leak by omission risk"
# cleanup) eliminated the three duplicated inline filters that previously
# carried this rule. If you find yourself writing
# ``{k: v for k, v in asdict(a).items() if k != "<some_field>"}`` in a
# new public-output path, you're re-introducing the bug — add the field
# here and use ``annotation_to_public_dict`` instead.
_INTERNAL_ANNOTATION_FIELDS: frozenset[str] = frozenset(
    {
        "is_must_include",
        "gnomad_faf95",
        "locus_ref",
        "carried_alleles",
        "locus",
        "reference_carries_alt",
        "record_key",
        "haploid",
        "star_half",
        "info_typed",
        "phased",
        "phase_set",
        "haplotype_index",
        "record_index",
        "call_index",
        "effect_measure",
        "gwas_biallelic_alleles",
    }
)


def report_rank_key(annotation: Annotation) -> tuple[float, str]:
    """The order reports list rows in: highest magnitude first, then rsID.

    Sorts using it are stable, so rows that tie keep the pipeline's order.
    """
    return (-annotation.magnitude, annotation.rsid)


def half_call_genotype(variant: Variant) -> str | None:
    """A half call's genotype as reports show it (``T/.`` or ``T/del``), or None."""
    if not variant.is_half_call:
        return None
    second = DELETION_ALLELE_DISPLAY if variant.star_half else MISSING_ALLELE_DISPLAY
    return f"{variant.carried_pair[0]}/{second}"


def display_genotype(variant: Variant) -> str:
    """Human-readable genotype string preserving half calls and haploid calls.

    Shows VCF half calls as ``T/.``, file-declared haploid calls as their
    single allele (``G``, not ``G/G``), and diploid or no-call genotypes as
    ``allele1/allele2``.
    """
    half = half_call_genotype(variant)
    if half is not None:
        return half
    if variant.haploid and not variant.is_no_call:
        return variant.allele1
    return variant.genotype


def diploid_label(variant: Variant) -> str:
    """The user's call as reports show it (ADR-0023), the same for every source.

    Two one-base alleles of an SNV are sorted and joined (``("G", "A")``
    gives ``AG``). An indel's alleles keep a slash (``AC/A``), including a
    homozygous one-base deletion from a VCF record whose REF is longer
    (``AC>A`` 1/1 is ``A/A``, not an SNV-like ``AA``). A half call is
    ``T/.`` (ADR-0047).
    """
    half = half_call_genotype(variant)
    if half is not None:
        return half
    a1, a2 = variant.allele1, variant.allele2
    record_is_indel = variant.ref_from_input and len(variant.ref or "") > 1
    if len(a1) == 1 and len(a2) == 1 and not record_is_indel:
        return "".join(sorted((a1, a2)))
    return f"{a1}/{a2}"


def annotation_to_public_dict(a: Annotation) -> dict:
    """Serialize an Annotation for public output, stripping internal fields.

    Canonical helper for every public Annotation serialization path. The
    JSON report's main annotation list, JSON diff entries, and diff change
    records all route through this — so any future internal-only field
    just needs adding to ``_INTERNAL_ANNOTATION_FIELDS`` and every consumer
    inherits the exclusion.

    Does NOT add display-derived fields (``zygosity``, ``am_caveat``,
    diff-specific ``previous_*``) — those are layered by the calling
    serializer after this helper has stripped internal state.
    """
    d = {k: v for k, v in asdict(a).items() if k not in _INTERNAL_ANNOTATION_FIELDS}
    # ADR-0046: where the call sits, so a finding without an rsID still
    # names its variant. ``ref`` is the forward-strand reference allele
    # when the annotator knows it.
    if a.locus is not None and a.locus[1] > 0:
        d["chromosome"], d["position"] = a.locus
    elif a.locus is not None:
        # A row of a file without positions that could not be placed
        # (locus ("", 0), ADR-0069): neither is known.
        d["chromosome"], d["position"] = None, None
    else:
        d["chromosome"], d["position"] = "", None
    d["ref"] = a.locus_ref or ""
    return d


def variant_label(rsid: str, chromosome: str, position: int | None, ref: str, alt: str) -> str:
    """The rsID, or ``chrom:pos ref>alt`` for a variant without one (ADR-0046)."""
    if rsid or not chromosome or position is None:
        return rsid
    if ref and alt:
        return f"{chromosome}:{position} {ref}>{alt}"
    return f"{chromosome}:{position}"


def annotation_label(a: Annotation) -> str:
    """How reports name the variant of ``a``: its rsID, or its locus without one."""
    chromosome, position = a.locus if a.locus is not None else ("", None)
    return variant_label(a.rsid, chromosome, position, a.locus_ref or "", a.alt)


def annotation_site(a: Annotation) -> tuple[str, int] | None:
    """The ``(chromosome, position)`` of the input record ``a`` was read from.

    A VCF record's own position (``record_key``), else the annotation's
    locus; None when the position is not known (an rsID list, or an unplaced
    call). A trimmed ClinVar allele (ADR-0047) keeps its record's position.
    """
    if a.record_key is not None:
        chromosome, position = a.record_key[0], a.record_key[1]
    elif a.locus is not None:
        chromosome, position = a.locus
    else:
        return None
    if not chromosome or position <= 0:
        return None
    return chromosome, position


def public_dict_label(d: dict) -> str:
    """``annotation_label`` for an annotation read back from a JSON report."""
    return variant_label(
        d.get("rsid", ""),
        d.get("chromosome", ""),
        d.get("position"),
        d.get("ref", ""),
        d.get("alt", ""),
    )
