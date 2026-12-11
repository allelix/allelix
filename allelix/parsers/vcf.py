# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""VCF / gVCF parser.

Handles plain VCF 4.x and gVCF (GATK reference-confidence) files, both
``.vcf`` and ``.vcf.gz``. Streams via the standard library — no pysam
dependency for the base parser. Tabix-indexed random access is a
separate path (see ``allelix[vcf-index]`` extras and
``cli/utility.py extract``).

gVCF distinction
----------------

Plain VCF: absence at a position means reference. Lines are variants
only.

gVCF: explicit reference blocks for positions called as reference-
confident. Detected by ``##ALT=<ID=NON_REF,...>`` in the header or
by homozygous-reference block records with ``END=`` INFO tags. Reference
blocks never yield a ``Variant`` —
they match nothing in any annotation database and would push the
annotation pipeline through millions of zero-hit queries. Positions
the caller registers with ``VcfParser.watch`` (high-value SNPs)
are classified instead: a block with GQ below the floor or DP 0 makes
them no-calls, a confident block makes them reference, and on a gVCF
a position no record covers is uncovered (ADR-0042).

Quality gate (ADR-0042)
-----------------------------

Rows whose FILTER is not ``PASS`` / ``.`` are skipped unless
``keep_filtered``. A call with GQ below ``min_gq`` (default 20) or DP 0
is yielded as a no-call. The spanning-deletion allele ``*`` is
symbolic. ``VcfParser.quality_stats`` records what the gate did.

Multi-sample handling
---------------------

``VcfParser(sample=None)`` works on single-sample files. For
multi-sample VCFs, the parser must be instantiated with
``VcfParser(sample="<sample_id>")`` or ``parse()`` raises. The CLI
threads the user's ``--sample`` flag through to the constructor.
"""

from __future__ import annotations

import logging
import math
import re
from array import array
from bisect import bisect_left, bisect_right
from collections import Counter
from dataclasses import dataclass, field, replace
from functools import lru_cache
from typing import TYPE_CHECKING, ClassVar, NamedTuple, TextIO

from allelix.attribution import Placements, attributed_rsids, placement_index
from allelix.models import NO_CALL_MARKER, Variant
from allelix.parsers._helpers import (
    MAX_POSITION,
    DamagedFileError,
    is_par_code,
    is_rsid,
    normalize_chromosome,
    normalize_rsid,
    numeric_chromosome_code,
    open_genotype_text,
    open_probe_text,
    parse_position,
)
from allelix.parsers.base import GenotypeMetadata, GenotypeParser
from allelix.parsers.genesforgood import METHOD_ARRAY_IMPUTED
from allelix.parsers.split_site import (
    SiteRecord,
    SplitSite,
    SplitSiteLedger,
    SplitSiteWithheld,
    _carries_alt,
    _complementary,
    decide,
    frame,
    group_records,
)
from allelix.reports import display_filename
from allelix.utils import source_id
from allelix.utils.allele import trim_allele_pair
from allelix.utils.build_detect import is_ucsc_mito_name
from allelix.utils.numbers import readable_int

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Mapping, Sequence
    from pathlib import Path

logger = logging.getLogger(__name__)

# How many data lines to scan for END= when looking for gVCF markers.
# 100 covers any realistic header-then-data-block layout without
# requiring a full file scan.
_GVCF_SNIFF_LIMIT = 100

# Symbolic alleles indicate non-SNV/indel records (structural variants
# in plain VCF, reference blocks in gVCF). All skipped at the parser
# level — Allelix v2.0 annotates only SNVs and small indels.
_SYMBOLIC_ALT_PREFIX = "<"
# VCF 4.3 spanning-deletion allele: this haplotype's base is removed by an
# upstream deletion. It names no sequence, so it is treated as symbolic.
_SPANNING_DELETION = "*"


def _is_breakend(allele: str) -> bool:
    """VCF breakend notation (``G]chr2:321681]``, ``[chr17:198982[A``, ``G.``, ``.A``)."""
    return "[" in allele or "]" in allele or (len(allele) > 1 and "." in (allele[0], allele[-1]))


def _is_symbolic(allele: str) -> bool:
    """True for symbolic ALTs (``<NON_REF>``, ``<DEL>``, ``<*>``), ``*`` and breakends."""
    return (
        allele.startswith(_SYMBOLIC_ALT_PREFIX)
        or allele == _SPANNING_DELETION
        or _is_breakend(allele)
    )


# gVCF reference-block ALTs: symbolic, but not structural variants.
_REFERENCE_BLOCK_ALTS = frozenset({"<NON_REF>", "<*>"})


@lru_cache(maxsize=1024)
def _reference_block_alts(alt: str) -> bool:
    """Whether ALT contains only reference-block placeholders."""
    return alt == "." or all(a in _REFERENCE_BLOCK_ALTS for a in alt.split(","))


@lru_cache(maxsize=1024)
def _symbolic_ref_block_alts(alt: str) -> bool:
    """True when ALT consists solely of gVCF symbolic placeholders (``<NON_REF>``, ``<*>``)."""
    return bool(alt) and alt != "." and all(a in _REFERENCE_BLOCK_ALTS for a in alt.split(","))


@lru_cache(maxsize=1024)
def _structural_kind(alt: str) -> str | None:
    """The structural-variant kind of an all-symbolic ALT column, or None.

    ``<DEL>`` / ``<DUP:TANDEM>`` -> ``DEL`` / ``DUP:TANDEM``; breakends ->
    ``BND``. None for ALTs with a real allele, reference-only rows and
    gVCF reference blocks. Cached: ALT strings repeat.
    """
    alts = [] if alt in (".", "") else alt.split(",")
    kinds = []
    for a in alts:
        if a in _REFERENCE_BLOCK_ALTS or a == _SPANNING_DELETION:
            continue
        if a.startswith(_SYMBOLIC_ALT_PREFIX):
            kinds.append(a.strip("<>"))
        elif _is_breakend(a):
            kinds.append("BND")
        else:
            return None
    return kinds[0] if kinds else None


@lru_cache(maxsize=1024)
def _cannot_yield_call(alt: str) -> bool:
    """True when an ALT column can never produce a Variant and has no ``*``.

    Reference-only (``.``) and all-symbolic ALTs (gVCF ``<NON_REF>`` blocks,
    structural variants). Cached: a gVCF repeats the same few ALT strings
    millions of times.
    """
    alts = [] if alt in (".", "") else alt.split(",")
    return all(_is_symbolic(a) for a in alts) and _SPANNING_DELETION not in alts


@lru_cache(maxsize=1024)
def _alt_symbolic(alt: str) -> tuple[bool, ...]:
    """Whether each ALT of an ALT column is symbolic (``_is_symbolic``), in order.

    Cached: a file repeats a few ALT strings.
    """
    alts = [] if alt in (".", "") else alt.split(",")
    return tuple(_is_symbolic(a) for a in alts)


# match a ``##contig=<ID=chrN,...>`` line declaring any standard
# human chromosome with the ``chr`` prefix. Standard names only — alt
# contigs (``GL00*``, ``hs37d5``, ``NC_*``) don't disambiguate the
# build. The terminator ``[,>]`` keeps us from matching prefixes like
# ``ID=chr1_KI270706v1_random`` (an alt contig) when only chr1 is
# present as a standard contig.
_CONTIG_ID_RE = re.compile(r"[<,]\s*ID=([^,>]+)")
_CONTIG_LENGTH_RE = re.compile(r"[<,]\s*length=(\d+)")


# GATK's convention: a genotype quality below 20 is low confidence.
DEFAULT_MIN_GQ = 20

# FILTER values that mean the caller did not reject the row.
_UNFILTERED = frozenset({"PASS", ".", ""})

# what the file says about a position. A variant call is the
# strongest evidence, then a no-call, then a confident reference call; a
# position covered by several records takes the strongest.
CALLED = "called"
NO_CALL = "no_call"
REFERENCE = "reference"
_STATE_RANK = {REFERENCE: 1, NO_CALL: 2, CALLED: 3}

# Why a position is a no-call.
REASON_CALLER_NO_CALL = "no_call"  # the caller emitted a missing genotype (./.)
REASON_FILTERED = "filtered"  # the caller's FILTER rejected the record
REASON_LOW_GQ_CALL = "low_gq_call"  # a variant call below the GQ floor or with DP 0
REASON_LOW_GQ_BLOCK = "low_gq_block"  # a reference block or call below the floor or DP 0
REASON_SPANNING_DELETION = "spanning_deletion"  # a haplotype is the deletion allele *
REASON_SYMBOLIC = "symbolic_allele"  # the call is a structural / symbolic allele
REASON_NO_COVERAGE = "no_coverage"  # gVCF: no record covers the position
# A split site's records gave only half calls there: each called allele
# was assessed alone, so the genotype is not known.
REASON_SPLIT_SITE_HALF_CALL = "split_site_half_call"

Locus = tuple[str, int]
RowKey = tuple[str, ...]
LocusState = tuple[str, str]  # (state, reason); reason is "" unless NO_CALL


@dataclass(frozen=True)
class ReferenceCall:
    """Input base and declared ploidy at a watched reference position.

    ``ref`` is None inside a block beyond the bases written in its REF:
    the block's anchor base says nothing about that interior position.
    An unusable explicit base is stored as "", never as an unknown base.
    ``rsid`` is the rsID a single-base explicit record names for its own
    position, else "": a block's or a longer record's ID does not name
    the positions it covers.
    """

    ref: str | None
    haploid: bool
    rsid: str = ""
    from_block: bool = False
    represented_positions: tuple[int, ...] = ()


@dataclass(frozen=True)
class ReferenceTargetCall:
    """A confident explicit reference call at a watched source site (ADR-0064).

    ``locus`` is the watched position, ``base`` the record's REF base there,
    ``rsid`` the record's own rsID or "" and ``record_index`` its number.
    ``own_site`` is True for a single-base record, whose position is its own.
    ``record`` is the record's POS, REF and ALTs, for a target that is not
    a single-base change: such a call counts only for the variant its
    record describes.
    """

    locus: Locus
    base: str
    haploid: bool
    rsid: str
    record_index: int
    own_site: bool = False
    record: tuple[int, str, tuple[str, ...]] = (0, "", ())


@dataclass(frozen=True)
class PanelObservation:
    """One explicit panel record, kept separately from annotation and high-value state."""

    state: str
    genotype: str | None
    reason: str | None


@dataclass
class VcfQualityStats:
    """What the quality gate saw and did during one ``parse()`` run.

    ``filtered_rows``: rows whose FILTER, or whose selected sample's
    FORMAT/FT, was not ``PASS`` or ``.`` (ADR-0060), each counted once.
    ``filtered_by_label``: the same rows counted by each FILTER label and
    FT code (a row with ``LowQual;VQSRTranche…`` counts once under each; a
    code in both FILTER and FT counts once).
    ``kept_filtered``: True when those rows were kept (``keep_filtered``).
    ``low_quality_calls``: calls reported as no-calls because their GQ
    was below ``min_gq`` or their DP was 0.
    ``spanning_deletion_calls`` / ``spanning_deletion_sites``: calls with
    the deletion allele ``*`` on one or both haplotypes, which are not
    assessed, and each one as ``chrom:pos REF>ALT GT`` (ADR-0047).
    ``half_calls``: calls with one allele called and the other missing
    (GT ``./1``). ClinVar and the GWAS Catalog assess the called allele;
    ClinPGx and SNPedia, which need both, do not (ADR-0047). Counted after
    a split site's decision: a half call of a split site is counted in
    ``split_site_half_calls`` if given, and in neither if not.
    ``split_site_half_calls`` (2.7.1): the alleles given as ``ALT/.`` from
    split sites whose records agree but are not one exact pair (ADR-0062),
    one per passing record's ALT; assessed as half calls are.
    ``malformed_rows``: rows with fewer than eight columns or a POS that
    is not a number, or is below 1 or above 2^63 - 1 (2.7.1).
    ``no_genotype_rows``: rows with no GT for the sample (a sites-only file
    has nothing else). ``unusable_genotype_calls``:
    calls whose GT names an allele the record does not have (also a GT
    such as ``0/1`` on a record whose ALT is ``.``).
    ``symbolic_allele_calls``: calls whose GT names a symbolic ALT (such as
    ``<NON_REF>``) on a record that also has a real ALT. A reference block
    (``<NON_REF>`` or ``<*>`` alone) is not checked: a gVCF holds them by
    the million (ADR-0047).
    A call written as a no-call (``./.``) is yielded as a no-call, as
    before; it is not a dropped call and is not counted here.
    ``trimmed_matches``: calls ClinVar matched only after trimming an
    allele the record wrote untrimmed; set by the pipeline (ADR-0047).
    ``clinvar_ref_mismatches``: one-base records at a ClinVar position
    whose REF is none of ClinVar's one-base REFs there, the complement
    included (mis-coordinated input); set by the pipeline.
    ``reference_source_conflicts``: watched reference calls not reconstructed
    because usable same-build reference sources disagree; the input REF
    is not blamed when the sources cannot establish one reference base.
    ``reference_ploidy_conflicts``: matching reference observations left
    unassessed because they disagree about haploid versus diploid ploidy.
    ``reference_carried_calls``: hom-ref calls (a ``0/0`` call or a
    reference block) at a site where the build's reference carries a
    ClinVar variant allele, assessed with its declared ploidy.
    ``reference_carried_not_in_file``: such sites a plain VCF has no
    record at. Both set by the pipeline.
    ``symbolic_rows`` / ``symbolic_kinds``: structural-variant and
    copy-number records (all ALTs symbolic, such as ``<DEL>``, ``<DUP>``,
    ``<CNV>``, or breakends), counted whatever their FILTER, and their
    kinds. gVCF reference blocks are not counted. None of them is
    annotated; a file of nothing else is the wrong deliverable.
    ``genotype_records`` counts valid genotype records before filtering;
    ``hom_ref_calls`` counts non-structural reference genotypes, including
    haploid calls, and ``non_reference_calls`` counts genotypes naming ALT.
    ``is_gvcf``: the file has reference blocks (``<NON_REF>`` in the
    header or a hom-ref reference-block ALT with ``END=``), so every position it does not cover
    is genuinely uncovered.
    ``locus_states`` / ``rsid_states``: the ``(state, reason)`` of each
    watched position / rsID (``VcfParser.watch``) that a record covers.
    """

    filtered_rows: int = 0
    filtered_by_label: Counter[str] = field(default_factory=Counter)
    kept_filtered: bool = False
    low_quality_calls: int = 0
    min_gq: int = DEFAULT_MIN_GQ
    spanning_deletion_calls: int = 0
    spanning_deletion_sites: list[str] = field(default_factory=list)
    half_calls: int = 0
    split_site_half_calls: int = 0
    malformed_rows: int = 0
    # Records whose ALLELIX_SOURCE_ID could not be read (a bad value, or a
    # header declaring the key without its version): their ID column was read.
    # By record index: one count per record, whatever else it is counted for.
    source_id_unreadable: set[int] = field(default_factory=set)
    # The file's ALLELIX_SOURCE_ID is another's: declared in another version,
    # or carried undeclared. No value is read, and --vcf-out writes none.
    source_id_foreign: bool = False
    # The display ID column of each record read by its ALLELIX_SOURCE_ID, by
    # record index: what an earlier pass wrote there, not a written name.
    display_ids: dict[int, str] = field(default_factory=dict)
    no_genotype_rows: int = 0
    unusable_genotype_calls: int = 0
    symbolic_allele_calls: int = 0
    trimmed_matches: int = 0
    clinvar_ref_mismatches: int = 0
    reference_source_conflicts: int = 0
    reference_ploidy_conflicts: int = 0
    reference_carried_calls: int = 0
    reference_carried_not_in_file: int = 0
    # The rsIDs of those sites, so the high-value ones can be named.
    reference_carried_not_in_file_rsids: list[str] = field(default_factory=list)
    genotype_records: int = 0
    hom_ref_calls: int = 0
    non_reference_calls: int = 0
    symbolic_rows: int = 0
    symbolic_kinds: Counter[str] = field(default_factory=Counter)
    is_gvcf: bool = False
    locus_states: dict[Locus, LocusState] = field(default_factory=dict)
    rsid_states: dict[str, LocusState] = field(default_factory=dict)
    # Six base states times two ploidies bound each locus to twelve keys.
    reference_calls: dict[Locus, Counter[ReferenceCall]] = field(default_factory=dict)
    # Explicit (non-block) records that gave a usable reference base at a
    # watched position, by ``reference_row_key``, with the positions they
    # cover: the annotated VCF stamps exactly these records.
    reference_rows: dict[RowKey, set[Locus]] = field(default_factory=dict)
    # The record number of the first explicit (non-block) reference record at
    # each watched position, per base and ploidy it gave: a call rebuilt from
    # the eligible ones keeps the first of them (ADR-0062).
    reference_record_index: dict[tuple[Locus, ReferenceCall], int] = field(default_factory=dict)
    # For attribution to an rsID (``allelix.attribution``, 2.5.2): the state
    # of explicit records starting exactly at a watched position, by their
    # upper-case REF, and the state of reference blocks covering it.
    start_states: dict[Locus, dict[str, LocusState]] = field(default_factory=dict)
    block_states: dict[Locus, LocusState] = field(default_factory=dict)
    # Anchor REF bases of passing reference blocks starting exactly at a watched locus,
    # and watched loci covered as an interior site (start < pos) of a passing reference block.
    block_anchor_refs: dict[Locus, set[str]] = field(default_factory=dict)
    block_interior_loci: set[Locus] = field(default_factory=set)
    non_block_states: dict[Locus, LocusState] = field(default_factory=dict)
    non_block_rsid_states: dict[str, LocusState] = field(default_factory=dict)
    # Watched loci strictly inside a carried or uncertain deletion span
    # (symbolic <DEL>/<CN0>/<CNV CN=0> or multi-base sequence deletion) used
    # to veto overlapping 0/0 reference calls and passing 0/0 reference blocks.
    deleted_block_loci: dict[Locus, LocusState] = field(default_factory=dict)
    # Passing allele-specific hom-ref observations (normalized chrom, pos, ref, alt)
    # from explicit non-block records, used to detect phase/zygosity contradictions.
    hom_ref_alleles: set[tuple[str, int, str, str]] = field(default_factory=set)
    # Watched-target SNV counters for gVCF reference blocks (ADR-0075, ADR-0077).
    gvcf_block_target_calls: int = 0
    gvcf_block_low_quality_targets: int = 0


# ``extract`` (2.5.2): placements to watch, by normalized chromosome, as
# ``(position, upper-case REF)``.
ExtractLoci = dict[str, list[tuple[int, str]]]
# One extract candidate: (rsID or "", the placement it stands for or None,
# the call, its file-order key within the position).
ExtractCandidate = tuple[str, Locus | None, Variant]


def record_positions(pos: int, ref: str, alt_field: str | None) -> dict[int, str]:
    """The positions a record stands at, with its (trimmed) REF there (ADR-0061).

    Its own POS, and the position each non-symbolic ALT trims to against
    REF (``CG>CA`` written one base before ``G>A`` stands at that base too).
    A padded record whose call carries no ALT (a no-call, a REF-only half
    call, ``0/0``) is then still found at the site it was written for.
    """
    ref = ref.upper()
    out = {pos: ref}
    for alt in (alt_field or "").split(","):
        alt = alt.strip().upper()
        if not alt or alt in (".", "*") or alt.startswith("<") or not ref:
            continue
        at, trimmed, _alt = trim_allele_pair(pos, ref, alt)
        if at != pos and 0 <= at - pos < len(ref):
            out.setdefault(at, trimmed)
    return out


def _gt_is_haploid_ref(cols: list[str], sample_idx: int) -> bool:
    """True when the bound sample's GT is a single haploid reference allele (``0``)."""
    if len(cols) <= 9 + sample_idx:
        return False
    fmt = cols[8]
    if fmt == "GT" or (fmt.startswith("GT:") and ":GT" not in fmt):
        gt = cols[9 + sample_idx].split(":", 1)[0]
    else:
        gt = _sample_fields(cols, sample_idx).get("GT", "")
    return gt == "0"


def extract_reference_candidates(
    cols: list[str],
    state: LocusState,
    index: int,
    *,
    rsids: frozenset[str],
    loci: ExtractLoci,
    sample_idx: int = 0,
) -> list[ExtractCandidate]:
    """``extract``'s calls from a record that gave no streamed call (2.5.2).

    A confident diploid reference record (``0/0``, ``0|0``, ALT ``.``) is a
    REF/REF call; a haploid ``0`` record carries ``haploid=True`` so callers
    display its single REF allele. A rejected record (FILTER, GQ, DP 0,
    missing) is a no-call. It stands for a requested rsID when its ID is that
    rsID, and for a placement when it starts at it (an explicit record) or
    covers it (a gVCF reference block, END inclusive) and carries no other
    rsID. A block reports the placement's own REF, never its anchor base.
    ``index`` is the record's number, kept on each call as ``record_index``.
    """
    if len(cols) < 8:
        return []
    try:
        pos = parse_position(cols[1])
    except ValueError:
        return []
    record_id = _canonical_rsid(cols[2])
    # the record's own rsIDs: every listed one is its ID too (ADR-0054)
    own = list(_listed_rsids(cols[2], cols[4])) or ([record_id] if is_rsid(record_id) else [])
    chrom = normalize_chromosome(cols[0])
    par = is_par_code(cols[0])
    as_read = numeric_chromosome_code(cols[0])
    malformed_block = False
    end: int | None = None
    if _reference_block_alts(cols[4]) and (
        _symbolic_ref_block_alts(cols[4]) or _info_end_text(cols) is not None
    ):
        block_end = _gvcf_block_end(cols, cols[4], pos)
        if block_end is None:
            malformed_block = True
            state = (NO_CALL, REASON_LOW_GQ_BLOCK)
        elif _info_end_text(cols) is not None:
            end = block_end
    other_rsid = any(x not in rsids for x in own)
    stands_at = (
        record_positions(pos, cols[3], cols[4]) if (end is None and not malformed_block) else {}
    )
    haploid = state[0] == REFERENCE and _gt_is_haploid_ref(cols, sample_idx)

    def call(rsid: str, at: int, base: str) -> Variant:
        a1 = a2 = base if state[0] == REFERENCE else NO_CALL_MARKER
        variant = Variant(
            rsid=rsid,
            chromosome=chrom,
            position=at,
            allele1=a1,
            allele2=a2,
            ref=base,
            ref_from_input=True,
            haploid=haploid,
            par=par,
            chromosome_as_read=as_read,
            input_alt=cols[4],
        )
        variant.record_index = index
        return variant

    out: list[ExtractCandidate] = []
    if end is None:
        out.extend((x, None, call(x, pos, cols[3].upper())) for x in own if x in rsids)
        for token in _extract_id_tokens(cols[2]):
            if token in rsids and token not in own:
                out.append((token, None, call(token, pos, cols[3].upper())))
    if other_rsid:
        return out
    for at, ref in loci.get(chrom, ()):
        if end is None and at in stands_at and not own:
            # The call as written (its POS and REF), standing for the placement
            # at its POS or, for a padded record, at its trimmed site.
            out.append(("", (chrom, at), call("", pos, cols[3].upper())))
        elif end is not None and pos <= at <= end:
            out.append(("", (chrom, at), call("", at, ref)))
    return out


def _extract_hit(cols: list[str], rsids: frozenset[str], loci: ExtractLoci) -> bool:
    """Whether a record can give ``extract`` a call: its ID, or a placement it reaches."""
    if len(cols) < 8:
        return False
    if any(token in rsids for token in _extract_id_tokens(cols[2])):
        return True
    places = loci.get(normalize_chromosome(cols[0]))
    if not places:
        return False
    try:
        pos = parse_position(cols[1])
    except ValueError:
        return False
    if _reference_block_alts(cols[4]) and (
        _symbolic_ref_block_alts(cols[4]) or _info_end_text(cols) is not None
    ):
        end = _gvcf_block_end(cols, cols[4], pos)
        if end is None:
            return False
        return any(pos <= at <= end for at, _ref in places)
    return any(at in record_positions(pos, cols[3], cols[4]) for at, _ref in places)


def is_data_line(stripped: str) -> bool:
    """Whether a line (without its line ending) after ``#CHROM`` is a data record.

    The parser and the annotated-VCF writer number records with this one
    rule, so ``Variant.record_index`` names the same line in both passes.
    """
    return bool(stripped) and not stripped.startswith("#")


def reference_row_key(cols: list[str]) -> RowKey:
    """A data record as written, without its ID, QUAL and INFO.

    CHROM, POS, REF, ALT, FILTER, FORMAT and every sample column: what decides
    whether the record is a usable reference call. The annotated-VCF writer
    rewrites ID and INFO, so they are left out, except INFO's ``END``: a
    reference block and an explicit record otherwise alike are different
    records (2.5.2).
    """
    return (cols[0], cols[1], cols[3], cols[4], cols[6], str(_info_end(cols)), *cols[8:])


def strongest_state(current: LocusState | None, new: LocusState | None) -> LocusState | None:
    """The stronger of two position states (called > no-call > reference).

    Between two no-calls, a spanning deletion's reason wins over the
    caller's own no-call, whatever the record order: a copy the deletion
    covers is why the position has no genotype (``G>A 1/.`` beside ``G>*
    ./1``). Any other reason (``filtered``, ``low_gq_call``, ...) keeps its
    place as in 2.7.1, first record first: it names an option the user can
    change.
    """
    if new is None:
        return current
    if current is None or _STATE_RANK[new[0]] > _STATE_RANK[current[0]]:
        return new
    if (
        new[0] == current[0] == NO_CALL
        and new[1] == REASON_SPANNING_DELETION
        and current[1] == REASON_CALLER_NO_CALL
    ):
        return new
    return current


class MultiSampleError(ValueError):
    """Raised when a multi-sample VCF is parsed without a sample selection."""


class SampleNotFoundError(ValueError):
    """Raised when ``--sample <ID>`` does not match any column in the VCF."""


def format_sample_list(samples: list[str], max_shown: int = 10) -> str:
    """Render a sample-ID list for an error message, truncating beyond max_shown.

    1000 Genomes multi-sample VCFs carry 3,202 sample columns. Dumping
    every ID into a SampleNotFoundError / MultiSampleError message
    floods the terminal with screens of useless output before the user
    can scroll up to see the actual error. Show the first ``max_shown``
    IDs followed by an "...and N more" tail.
    """
    if len(samples) <= max_shown:
        return ", ".join(samples)
    return ", ".join(samples[:max_shown]) + f", ... and {len(samples) - max_shown} more"


# how many leading non-blank lines ``can_parse`` will scan for
# ``##fileformat=VCF`` before giving up. 10 covers every real-world
# preamble shape we've encountered (BOM-on-its-own-line edge cases,
# tool banners, blank-line prefixes) without making the negative-case
# cost meaningful — non-VCF inputs reject after reading ~10 short
# lines (a handful of KB).
_PREAMBLE_SCAN_LINES = 10


class VcfParser(GenotypeParser):
    """Streaming parser for VCF 4.x and gVCF files.

    Stateless except for the optional ``sample`` constructor argument
    (the chosen sample column for multi-sample VCFs). Reusable across
    files; the same instance can ``parse`` and ``get_metadata`` any
    number of files.

    **Registry singleton vs. constructor state.** Every other parser
    in ``PARSERS`` is fully stateless and used as a singleton via
    ``get_parser_by_name`` / ``detect_parser``. ``VcfParser`` breaks
    that pattern: the registered instance has ``sample=None`` and
    will raise ``MultiSampleError`` on multi-sample VCFs. The CLI
    works around this in ``cli/_helpers._resolve_parser`` by
    constructing a new ``VcfParser(sample=...)`` instance when the
    user's ``--sample`` value applies.

    Callers reaching for the registry directly (``get_parser_by_name
    ("vcf")``) get the sample-less singleton — fine for single-sample
    VCFs, fails loudly for multi-sample. Programmatic callers that
    handle multi-sample VCFs should construct ``VcfParser(sample=...)``
    explicitly rather than going through the registry.
    """

    name: ClassVar[str] = "vcf"
    display_name: ClassVar[str] = "VCF / gVCF"
    file_extensions: ClassVar[list[str]] = [".vcf", ".vcf.gz"]
    url: ClassVar[str] = "https://samtools.github.io/hts-specs/"
    # 2.7.1: the split-site pass decides by position first. False runs the
    # 2.7.0 per-record pass, kept as the reference that the equivalence test
    # compares the two on (identical calls and counts).
    _POSITION_FIRST: ClassVar[bool] = True

    def __init__(
        self,
        sample: str | None = None,
        *,
        keep_filtered: bool = False,
        min_gq: int = DEFAULT_MIN_GQ,
    ) -> None:
        """``sample``: which sample column to read in a multi-sample VCF.

        ``None`` is fine for single-sample files (the lone sample is
        used automatically). For multi-sample files, ``parse()`` raises
        ``MultiSampleError`` when ``sample`` is None. Use
        ``list_samples(file_path)`` to discover available IDs before
        constructing a sample-bound parser.

        Quality gate: rows the caller filtered (FILTER not ``PASS`` or
        ``.``) are skipped unless ``keep_filtered``. A call whose GQ is
        below ``min_gq`` (or whose DP is 0) is yielded as a no-call;
        ``min_gq=0`` turns the GQ floor off. ``quality_stats`` records
        what the gate did during the most recent ``parse()``.
        """
        self._sample = sample
        self._keep_filtered = keep_filtered
        self._min_gq = min_gq
        self.quality_stats = VcfQualityStats(kept_filtered=keep_filtered, min_gq=min_gq)
        self._watch_loci: dict[str, list[int]] = {}
        self._watch_rsids: frozenset[str] = frozenset()
        self._watch_rows = False
        self._panel_rsids: frozenset[str] = frozenset()
        self._panel_placements: Placements = {}
        self._panel_loci: dict[Locus, frozenset[str]] = {}
        self._panel_skip_mt = False
        self._panel_snv_by_locus: dict[Locus, list[tuple[str, str]]] = {}
        self._panel_non_snv_by_locus: dict[Locus, list[str]] = {}
        self._panel_block_loci: dict[str, array[int]] = {}
        self.panel_observations: dict[str, PanelObservation] = {}
        # ``extract`` only (2.5.2): requested rsIDs and placements whose
        # reference and rejected records become calls, and the header's
        # contig order.
        self._extract_rsids: frozenset[str] = frozenset()
        self._extract_loci: ExtractLoci = {}
        self.extract_candidates: list[ExtractCandidate] = []
        self._reference_targets: Mapping[str, Sequence[int]] = {}
        self._block_reference_targets: dict[str, array[int]] = {}
        self._reference_rsids: Sequence[int] = ()
        self._ploidy_loci: frozenset[Locus] = frozenset()
        self.reference_target_calls: list[ReferenceTargetCall] = []
        self.reference_target_blocked: set[Locus] = set()
        self.gvcf_block_hits: dict[str, array[int]] = {}
        self.gvcf_block_hits_wide: list[tuple[str, int, str | None, bool]] = []
        # The (first, last) positions a symbolic deletion the selected sample
        # carries or may carry would remove, by chromosome: kept as spans, not
        # one entry per base.
        self._deleted_spans: dict[str, list[tuple[int, int]]] = {}
        # Read a site's single-base records as one genotype: set by the
        # analysis pipeline, ``extract`` and ``export plink``. Off, every record
        # gives its own call, as ``compare`` and ``stats`` read them.
        self.combine_split_sites = False
        # With ``combine_split_sites``: each decided site also gives a copy of
        # every record's own call, as the per-record read gives it, after the
        # site's calls, and is kept here. ``export plink`` writes the copies as
        # its rows and names them from the site's calls, in one pass. None (the
        # default) gives no copies.
        self.decided_sites: list[SplitSite] | None = None
        # The split sites of the last parse, each decided once
        # (``parsers.split_site``), and their counts (ADR-0062).
        self.split_sites = SplitSiteLedger(self.quality_stats)
        self._sample_idx = 0
        # Called with ``(chrom, pos, haploid)`` for every explicit reference
        # record at a target site that passes the quality gate (ADR-0062,
        # ADR-0064).
        self.on_reference_record: Callable[[str, int, bool], None] | None = None
        self.contig_order: list[str] = []
        # Set by the build decision (GRCh37): records named as UCSC hg19
        # names the mitochondrion (chrM, M) are left out and counted in
        # ``ucsc_mito_dropped``, unless that name is declared with the rCRS
        # length (``rcrs_mito_names``).
        self.drop_ucsc_mito = False
        self.rcrs_mito_names: frozenset[str] = frozenset()
        self.ucsc_mito_dropped = 0
        # Sorted per-chromosome candidate clinical positions for passing
        # allele-specific hom-ref contradiction tracking (opt-in by pipeline).
        self._hom_ref_watch_loci: dict[str, array[int]] = {}

    def watch_hom_ref_loci(self, loci: Mapping[str, array[int] | Sequence[int]]) -> None:
        """Watch candidate ``{chrom: sorted positions}`` for passing hom-ref ALT rows.

        When empty (default on ``stats``, ``compare``, ``extract``, ``export``),
        ``quality_stats.hom_ref_alleles`` retains zero entries.
        """
        self._hom_ref_watch_loci = {
            normalize_chromosome(chrom): (
                pos_list if isinstance(pos_list, array) else array("q", sorted(set(pos_list)))
            )
            for chrom, pos_list in loci.items()
            if pos_list
        }

    def watch(self, loci: set[Locus], rsids: set[str], *, rows: bool = False) -> None:
        """Record what the file says at these positions and rsIDs.

        ``loci`` are ``(chromosome, position)`` in Allelix's bare form; a
        record covers a position from POS through its ``END`` (reference
        blocks) or the end of its REF. Results land in
        ``quality_stats.locus_states`` / ``rsid_states`` after ``parse()``.
        ``rows`` also keeps ``quality_stats.reference_rows`` for the
        annotated-VCF writer; it grows with the records at those positions,
        so only a run that writes a VCF asks for it. Pass empty sets to stop
        watching.
        """
        by_chrom: dict[str, list[int]] = {}
        for chrom, pos in loci:
            by_chrom.setdefault(chrom, []).append(pos)
        self._watch_loci = {chrom: sorted(set(p)) for chrom, p in by_chrom.items()}
        self._watch_rsids = frozenset(rsids)
        self._watch_rows = rows

    def watch_panel(
        self,
        rsids: frozenset[str],
        placements: Placements | None = None,
        *,
        skip_mt: bool = False,
        snv_placements: Placements | None = None,
    ) -> None:
        """Observe explicit panel rows and gVCF SNV reference blocks (ADR-0055, ADR-0075).

        ``placements`` (``allelix.attribution``) must be on the already-decided
        build. A record counts for an rsID by the shared attribution predicate:
        at one of its placements with that placement's REF, or by ID when the
        rsID has none. Passing, unblocked gVCF reference blocks covering an SNV
        placement in ``snv_placements`` establish ``REFERENCE`` coverage
        (buffered until EOF so overlapping variants or deletions override
        earlier blocks); blocks covering non-SNV placements record
        ``NO_CALL`` (``reference_block_or_symbolic``). Results reset on every
        parse and contain at most the requested rsIDs. Empty rsIDs remove the
        observer without erasing the last parse's results.
        """
        self._panel_rsids = rsids
        self._panel_placements = placements or {}
        self._panel_loci = placement_index(self._panel_placements)
        self._panel_skip_mt = skip_mt
        snv_by_locus: dict[Locus, list[tuple[str, str]]] = {}
        non_snv_by_locus: dict[Locus, list[str]] = {}
        by_chrom: dict[str, set[int]] = {}
        if rsids and self._panel_placements:
            for rsid, places in self._panel_placements.items():
                if rsid not in rsids:
                    continue
                snv_set = (
                    snv_placements.get(rsid, frozenset()) if snv_placements is not None else None
                )
                for chrom, pos, ref in places:
                    norm = normalize_chromosome(chrom)
                    locus = (norm, pos)
                    by_chrom.setdefault(norm, set()).add(pos)
                    is_snv = (
                        (chrom, pos, ref) in snv_set
                        if snv_set is not None
                        else (len(ref) == 1 and ref.upper() in _SINGLE_BASES)
                    )
                    if is_snv:
                        snv_by_locus.setdefault(locus, []).append((rsid, ref.upper()))
                    else:
                        non_snv_by_locus.setdefault(locus, []).append(rsid)
        self._panel_snv_by_locus = snv_by_locus
        self._panel_non_snv_by_locus = non_snv_by_locus
        self._panel_block_loci = {
            chrom: array("q", sorted(positions)) for chrom, positions in by_chrom.items()
        }

    def watch_extract(self, rsids: frozenset[str], loci: ExtractLoci | None = None) -> None:
        """For ``extract``: keep the calls of reference and rejected records too.

        Only this command calls it; analysis and export streams are unchanged.
        The calls go to ``extract_candidates`` (``extract_reference_candidates``),
        reset on every parse.
        """
        self._extract_rsids = rsids
        self._extract_loci = loci or {}

    def watch_reference_targets(
        self,
        loci: Mapping[str, Sequence[int]],
        rsids: Sequence[int] = (),
        *,
        ploidy_loci: frozenset[Locus] = frozenset(),
        block_loci: Mapping[str, array[int] | Sequence[int]] | None = None,
    ) -> None:
        """Keep confident explicit and gVCF-block reference calls (ADR-0064, ADR-0075).

        ``loci`` maps a normalized chromosome to its sorted positions, and
        ``rsids`` holds the sorted rsID numbers (``rs123`` is 123). ``block_loci``
        holds sorted ref-actionable SNV target positions watched inside gVCF
        reference blocks (compact ``array('q')`` per chromosome). Calls go in
        ``reference_target_calls`` / ``gvcf_block_hits`` (reset on every parse),
        and positions changed by another record go in ``reference_target_blocked``.
        """
        self._reference_targets = loci
        self._reference_rsids = rsids
        self._ploidy_loci = ploidy_loci
        if block_loci:
            self._block_reference_targets = {
                normalize_chromosome(chrom): (
                    pos_list if isinstance(pos_list, array) else array("q", sorted(set(pos_list)))
                )
                for chrom, pos_list in block_loci.items()
                if pos_list
            }
        else:
            self._block_reference_targets = {}

    # ── Public API ──────────────────────────────────────────────

    def can_parse(self, file_path: Path) -> bool:
        """True if a leading non-blank line is ``##fileformat=VCF...``.

        catches ``UnicodeDecodeError`` and ``DamagedFileError`` (corrupt
        gzip / truncated BGZF) on top of ``OSError`` so format sniffing
        never raises through into ``detect_parser``. A real-world
        ``.vcf.gz`` shouldn't reach the decode path's replacement
        substitution (``_open_vcf`` uses ``errors="replace"``), but
        binary garbage or a truncated tabix index masquerading as a
        ``.vcf.gz`` would otherwise still leak a traceback at the
        ``read`` boundary of the gzip reader.

        scan multiple leading non-blank lines (capped at
        :data:`_PREAMBLE_SCAN_LINES`) instead of insisting
        ``##fileformat=VCF`` appears on line 1. Real-world VCF
        producers occasionally prepend a non-standard line — a
        tool-banner comment, a blank line wrapped by a downstream
        post-processor, an editor's "edited by …" annotation — and
        rejecting the file on first-line-mismatch read as broken
        when the actual format was fine. The scan terminates the
        moment a line starts with ``##fileformat=VCF`` (success) or
        we've consumed the cap without finding it (failure). A line
        starting with ``#CHROM`` (the data-header line) also
        terminates the scan as failure — we're past the metadata
        block and ``##fileformat`` clearly never appeared.

        The UTF-8 BOM that prompted the original bug report is
        stripped structurally by ``_open_vcf``'s ``utf-8-sig`` codec
        (also ), so the BOM never reaches this loop. The
        multi-line scan complements that by covering the other class
        of preamble quirks the BOM hypothesis doesn't explain.
        """
        try:
            with open_probe_text(file_path, errors="replace") as handle:
                scanned = 0
                for line in handle:
                    stripped = line.strip()
                    if not stripped:
                        continue
                    if stripped.startswith("##fileformat=VCF"):
                        return True
                    # ``#CHROM`` is the data-header line; if we hit it
                    # before ``##fileformat`` we know the metadata
                    # block doesn't contain the declaration and the
                    # file isn't a VCF we can claim.
                    if stripped.startswith("#CHROM"):
                        return False
                    scanned += 1
                    if scanned >= _PREAMBLE_SCAN_LINES:
                        return False
        except (OSError, UnicodeDecodeError, DamagedFileError):
            return False
        return False

    def parse(self, file_path: Path) -> Iterator[Variant]:
        """Yield ``Variant`` objects from the VCF, one per non-reference site (``_parse_calls``).

        Each call at a position with several records carries the others in
        ``locus_records``: every record read there, called or not, for the
        naming chain. A call is given only once every record at its position
        has been read: one the reading gives early (a record beside a
        ``<NON_REF>`` ALT, released by the next record at its position) waits
        for the first record at another position, or the end of the file.
        """
        self._locus_rows: dict[tuple[str, int], list[tuple[int, str, str, str]]] = {}
        # the number of the first record at the position being read, and the
        # positions of the calls waiting for it to end, whose records are kept
        self._locus_first = 0
        self._locus_waiting: set[tuple[str, int]] = set()
        waiting: list[Variant] = []
        waiting_from = 0
        for variant in self._parse_calls(file_path):
            if waiting and self._locus_first != waiting_from:
                if self._locus_rows:
                    for held in waiting:
                        self._add_locus_records(held)
                yield from waiting
                waiting = []
                self._locus_waiting.clear()
            index = variant.record_index
            if waiting or index is None or index >= self._locus_first:
                # a call at the position still being read, or after one, in order
                waiting.append(variant)
                waiting_from = self._locus_first
                self._locus_waiting.add((variant.chromosome, variant.position))
                continue
            if self._locus_rows:
                self._add_locus_records(variant)
            yield variant
        if self._locus_rows:
            for held in waiting:
                self._add_locus_records(held)
        yield from waiting

    def _add_locus_records(self, variant: Variant) -> None:
        """Give ``variant`` the other records at its position (``locus_records``)."""
        rows = self._locus_rows.get((variant.chromosome, variant.position))
        if rows is not None and len(rows) > 1:
            variant.locus_records = tuple(
                r for r in rows if r[0] != variant.record_index or variant.split_site
            )

    def _parse_calls(self, file_path: Path) -> Iterator[Variant]:
        """Yield ``Variant`` objects from the VCF, one per non-reference site.

        Reference blocks (gVCF), reference-only lines (plain VCF with
        ALT='.'), symbolic-allele records (``<NON_REF>``, ``<DEL>``,
        ``<CNV>``, ``<*>``), and malformed rows are silently skipped.
        Malformed rows are also logged at WARNING level (counted by the
        CLI's parser-logging wire-up). Build is **not** filled in here;
        the pipeline overrides every variant's build with the detected
        effective build (ADR-0021).
        """
        stats = VcfQualityStats(kept_filtered=self._keep_filtered, min_gq=self._min_gq)
        self.quality_stats = stats
        self.panel_observations = {}
        drop_mito = self.drop_ucsc_mito
        keep_mito = self.rcrs_mito_names
        self.ucsc_mito_dropped = 0
        watch_rsids = self._watch_rsids
        watch_rows = self._watch_rows
        empty_panel_ids: frozenset[str] = frozenset()
        watcher = _LocusWatcher(self._watch_loci) if self._watch_loci else None
        # Re-classifying a watched row must not count it twice.
        scratch = VcfQualityStats(kept_filtered=self._keep_filtered, min_gq=self._min_gq)
        with _open_vcf(file_path) as handle:
            header = _read_header(handle)
            stats.is_gvcf = header.has_non_ref_alt
            stats.source_id_foreign = header.source_id_v1 is False
            sample_idx = self._resolve_sample_index(header, file_path)
            self.contig_order = list(header.contig_lengths)
            self.extract_candidates = []
            extract_rsids, extract_loci = self._extract_rsids, self._extract_loci
            self.reference_target_calls = []
            self.reference_target_blocked = set()
            self.gvcf_block_hits = {}
            self.gvcf_block_hits_wide = []
            self._deleted_spans = {}
            targets = self._reference_targets
            block_targets = self._block_reference_targets
            reference_rsids = self._reference_rsids
            has_panel = bool(self._panel_rsids)
            watch_references = bool(targets or block_targets or len(reference_rsids))
            track_changed = watch_references or has_panel
            on_reference = self.on_reference_record
            note_records = track_changed or on_reference is not None
            # Positions each non-reference record changes, by chromosome.
            changed: dict[str, array[int] | list[int]] = {}
            chrom_names: dict[str, str] = {}
            bt_sweep = _BlockTargetSweep(block_targets) if block_targets else None
            panel_sweep = (
                _BlockTargetSweep(self._panel_block_loci) if self._panel_block_loci else None
            )
            raw_block_hits: dict[str, array[int]] = {}
            raw_block_hits_wide: list[tuple[str, int, str | None, bool]] = []
            panel_block_passing: list[tuple[str, int, str, str, bool]] = []
            panel_block_nocalls: dict[str, PanelObservation] = {}
            panel_ref_loci: dict[str, set[Locus]] = {}
            panel_snv_by_locus = self._panel_snv_by_locus
            panel_non_snv_by_locus = self._panel_non_snv_by_locus
            panel_skip_mt = self._panel_skip_mt
            anchor_codes = _ANCHOR_CODE

            def record_block_targets(
                cols_: list[str],
                chrom_: str,
                pos_: int,
                arr_: Sequence[int],
                j_start_: int,
                j_end_: int,
                haploid_: bool,
                filtered_: bool,
                low_: bool,
            ) -> None:
                if drop_mito and is_ucsc_mito_name(cols_[0]) and cols_[0] not in keep_mito:
                    return
                if filtered_:
                    return
                if low_:
                    stats.gvcf_block_low_quality_targets += j_end_ - j_start_
                    return
                hits_arr = raw_block_hits.get(chrom_)
                if hits_arr is None:
                    hits_arr = raw_block_hits[chrom_] = array("q")
                hap_bit = 1 if haploid_ else 0
                for k_ in range(j_start_, j_end_):
                    tpos = arr_[k_]
                    if tpos == pos_:
                        b0 = cols_[3][0].upper() if cols_[3] else ""
                        acode = anchor_codes.get(b0, 0)
                        if acode == 0:
                            # Unusable anchor REF base at target == POS: abstain.
                            continue
                    else:
                        acode = 0
                    if tpos <= _MAX_PACKED_BLOCK_POS:
                        hits_arr.append((tpos << 4) | (acode << 1) | hap_bit)
                    else:
                        raw_block_hits_wide.append((chrom_, tpos, _CODE_ANCHOR[acode], haploid_))

            def record_panel_block(
                cols_: list[str],
                chrom_: str,
                pos_: int,
                arr_: Sequence[int],
                j_start_: int,
                j_end_: int,
                haploid_: bool,
                filtered_: bool,
                low_: bool,
            ) -> None:
                excl_mt = panel_skip_mt and chrom_ == "MT"
                excl_ucsc = drop_mito and is_ucsc_mito_name(cols_[0]) and cols_[0] not in keep_mito
                for k_ in range(j_start_, j_end_):
                    tpos = arr_[k_]
                    locus_ = (chrom_, tpos)
                    snv_entries = panel_snv_by_locus.get(locus_)
                    if snv_entries:
                        for prsid, pref in snv_entries:
                            if excl_mt:
                                panel_block_nocalls.setdefault(
                                    prsid, PanelObservation(NO_CALL, None, "excluded_mt")
                                )
                                continue
                            if excl_ucsc:
                                panel_block_nocalls.setdefault(
                                    prsid, PanelObservation(NO_CALL, None, "excluded_ucsc_mito")
                                )
                                continue
                            if tpos == pos_:
                                b0 = cols_[3][0].upper() if cols_[3] else ""
                                if b0 != pref:
                                    continue
                            if filtered_:
                                panel_block_nocalls.setdefault(
                                    prsid, PanelObservation(NO_CALL, None, REASON_FILTERED)
                                )
                            elif low_:
                                panel_block_nocalls.setdefault(
                                    prsid, PanelObservation(NO_CALL, None, REASON_LOW_GQ_BLOCK)
                                )
                            else:
                                panel_block_passing.append((chrom_, tpos, prsid, pref, haploid_))
                    non_snv_entries = panel_non_snv_by_locus.get(locus_)
                    if non_snv_entries:
                        for prsid in non_snv_entries:
                            if excl_mt:
                                panel_block_nocalls.setdefault(
                                    prsid, PanelObservation(NO_CALL, None, "excluded_mt")
                                )
                            elif excl_ucsc:
                                panel_block_nocalls.setdefault(
                                    prsid, PanelObservation(NO_CALL, None, "excluded_ucsc_mito")
                                )
                            else:
                                panel_block_nocalls.setdefault(
                                    prsid,
                                    PanelObservation(NO_CALL, None, "reference_block_or_symbolic"),
                                )

            def record(covering: list[tuple[list[str], list[Locus]]]) -> None:
                for row, loci in covering:
                    state = _parse_record(row, "", sample_idx, scratch, want_state=True)[1]
                    if state is None:
                        continue
                    excluded_mito = (
                        drop_mito and is_ucsc_mito_name(row[0]) and row[0] not in keep_mito
                    )
                    if state[0] == REFERENCE and excluded_mito:
                        self.ucsc_mito_dropped += 1
                    block = _is_reference_block(row, sample_idx)
                    # The state above means POS parsed; compare it as a number
                    # (``01000`` is position 1000).
                    start = int(row[1])
                    del_span: tuple[int, int] | None = None
                    seq_del_spans: list[tuple[int, int]] = []
                    if not block:
                        if _has_deletion_symbol(row[4]):
                            # Past its REF, a symbolic deletion covers a position
                            # only where the selected sample carries it or may
                            # carry it (``_deletion_span_for``).
                            last = start + max(len(row[3]), 1) - 1
                            del_span = _deletion_span_for(row, start, sample_idx, scratch)
                            if del_span is None:
                                loci = [locus for locus in loci if locus[1] <= last]
                        if (len(row[3]) > 1 or "*" in row[4]) and state[0] != REFERENCE:
                            if state[0] == NO_CALL:
                                seq_alleles = ["."]
                            else:
                                seq_gt = _sample_fields(row, sample_idx).get("GT", "")
                                seq_alleles = seq_gt.replace("|", "/").split("/")
                            seq_del_spans = _sequence_deletion_spans(
                                start, row[3].upper(), row[4].upper(), seq_alleles
                            )
                    for locus in loci:
                        merged = strongest_state(stats.locus_states.get(locus), state)
                        stats.locus_states[locus] = merged or state
                        if block:
                            prev_block = stats.block_states.get(locus)
                            if (
                                prev_block is not None
                                and prev_block[0] == REFERENCE
                                and state[0] == NO_CALL
                            ):
                                pass
                            elif (
                                prev_block is not None
                                and prev_block[0] == NO_CALL
                                and state[0] == REFERENCE
                            ):
                                stats.block_states[locus] = state
                            else:
                                stats.block_states[locus] = (
                                    strongest_state(prev_block, state) or state
                                )
                            if state[0] == REFERENCE and not excluded_mito:
                                if start == locus[1]:
                                    stats.block_anchor_refs.setdefault(locus, set()).add(
                                        row[3][0].upper() if row[3] else ""
                                    )
                                else:
                                    stats.block_interior_loci.add(locus)
                        else:
                            stats.non_block_states[locus] = (
                                strongest_state(stats.non_block_states.get(locus), state) or state
                            )
                            if del_span is not None and del_span[0] <= locus[1] <= del_span[1]:
                                stats.deleted_block_loci[locus] = (NO_CALL, REASON_SYMBOLIC)
                            elif seq_del_spans and any(
                                s <= locus[1] <= e for s, e in seq_del_spans
                            ):
                                stats.deleted_block_loci.setdefault(
                                    locus, (NO_CALL, REASON_SPANNING_DELETION)
                                )
                            if start == locus[1]:
                                by_ref = stats.start_states.setdefault(locus, {})
                                ref_key = row[3].upper()
                                by_ref[ref_key] = (
                                    strongest_state(by_ref.get(ref_key), state) or state
                                )
                        if state[0] == REFERENCE and not excluded_mito:
                            offset = locus[1] - int(row[1])
                            base = row[3][offset].upper() if offset < len(row[3]) else None
                            if offset == 0 and not row[3]:
                                base = ""
                            if base is not None and base not in {"A", "C", "G", "T"}:
                                base = ""
                            gt = _sample_fields(row, sample_idx)["GT"]
                            named = ""
                            rep_positions: tuple[int, ...] = ()
                            if not block:
                                record_id = _canonical_rsid(row[2])
                                if is_rsid(record_id):
                                    if offset == 0 and len(row[3]) == 1:
                                        named = record_id
                                    elif len(row[3]) > 1:
                                        rec_pos_map = record_positions(start, row[3], row[4])
                                        if locus[1] in rec_pos_map:
                                            named = record_id
                                            rep_positions = tuple(sorted(rec_pos_map))
                            source = ReferenceCall(
                                base, "/" not in gt and "|" not in gt, named, block, rep_positions
                            )
                            stats.reference_calls.setdefault(locus, Counter())[source] += 1
                            number = watcher.record_number(row) if watcher is not None else -1
                            if not block and number >= 0:
                                # The first explicit reference record there (ADR-0062).
                                stats.reference_record_index.setdefault((locus, source), number)
                            if watch_rows and base and not block:
                                key = reference_row_key(row)
                                stats.reference_rows.setdefault(key, set()).add(locus)

            index = -1
            locus_key: tuple[str, str] | None = None
            first_row: tuple[int, str, str, str] = (-1, "", "", "")
            at_rows: list[tuple[int, str, str, str]] | None = None
            locus_names: dict[str, str] = {}
            # The calls of single-base records at the current site, held until
            # the site ends: a split multi-allelic call is decided as a whole.
            site: list[tuple[Variant | None, int, list[str]]] = []
            site_key: tuple[str, str] | None = None
            # Position first: the record read last, not yet decided.
            held: tuple[Variant | None, int, list[str]] | None = None
            combine = self.combine_split_sites
            self.split_sites = SplitSiteLedger(stats)
            if self.decided_sites is not None:
                # only this parse's sites
                self.decided_sites.clear()
            self._sample_idx = sample_idx
            has_extract = bool(extract_rsids or extract_loci)
            hom_ref_watch = self._hom_ref_watch_loci
            position_first = combine and self._POSITION_FIRST
            source_field = source_id.FIELD
            unfiltered = _UNFILTERED
            ref_gt_prefixes = _REFERENCE_GT_PREFIXES
            fast_block_alts = _FAST_REF_BLOCK_ALTS
            min_gq = stats.min_gq
            for line in handle:
                stripped = line.rstrip("\r\n")
                if not stripped or stripped[0] == "#":
                    continue
                index += 1
                cols = stripped.split("\t")
                n_cols = len(cols)
                if n_cols >= 10:
                    alt0 = cols[4]
                    # Fast path for plain gVCF reference blocks (most rows of a
                    # whole-genome gVCF): END=<n> (bare or multi-tag INFO),
                    # PASS/., hom-ref GT, no FT, no written rsID, no extract, new locus.
                    if (
                        alt0 in fast_block_alts
                        and 0 <= sample_idx < n_cols - 9
                        and cols[2] == "."
                        and cols[6] in unfiltered
                        and not has_extract
                    ):
                        info0 = cols[7]
                        end_str: str | None
                        if info0.startswith("END="):
                            semi = info0.find(";")
                            if semi < 0:
                                end_str = info0[4:]
                            elif source_field not in info0 and "END" not in info0[semi + 1 :]:
                                end_str = info0[4:semi]
                            elif source_field not in info0:
                                end_str = _info_end_text(cols)
                            else:
                                end_str = None
                        elif "END=" in info0 and source_field not in info0:
                            end_str = _info_end_text(cols)
                        else:
                            end_str = None
                        if (
                            end_str is not None
                            and cols[8].startswith("GT:")
                            and ":GT" not in cols[8]
                            and "FT" not in cols[8]
                            and cols[9 + sample_idx].startswith(ref_gt_prefixes)
                        ):
                            pos_str = cols[1]
                            if (
                                1 <= len(pos_str) <= 18
                                and pos_str.isascii()
                                and pos_str.isdigit()
                                and 1 <= len(end_str) <= 18
                                and end_str.isascii()
                                and end_str.isdigit()
                            ):
                                pos = int(pos_str)
                                end = int(end_str)
                                row_key = (cols[0], pos_str)
                                if pos >= 1 and end >= pos and row_key != locus_key:
                                    if self._locus_rows:
                                        waiting = self._locus_waiting
                                        self._locus_rows = {
                                            k: v
                                            for k, v in self._locus_rows.items()
                                            if v is at_rows or k in waiting
                                        }
                                    locus_key = row_key
                                    first_row = (index, cols[3], alt0, ".")
                                    at_rows = None
                                    self._locus_first = index
                                    if not stats.is_gvcf:
                                        stats.is_gvcf = True
                                    stats.genotype_records += 1
                                    stats.hom_ref_calls += 1
                                    block_haploid = cols[9 + sample_idx][1] == ":"
                                    block_low_cached: bool | None = None
                                    if bt_sweep is not None:
                                        if (
                                            bt_sweep._sorted
                                            and cols[0] == bt_sweep._raw_chrom
                                            and pos >= bt_sweep._last_start
                                        ):
                                            bt_sweep._last_start = pos
                                            b_arr = bt_sweep._arr
                                            b_n = bt_sweep._n
                                            b_idx = bt_sweep._idx
                                            while b_idx < b_n and b_arr[b_idx] < pos:
                                                b_idx += 1
                                            bt_sweep._idx = b_idx
                                            if b_idx < b_n and b_arr[b_idx] <= end:
                                                b_end = b_idx + 1
                                                while b_end < b_n and b_arr[b_end] <= end:
                                                    b_end += 1
                                                block_low_cached = _block_low_confidence_fast(
                                                    cols, sample_idx, min_gq, block_haploid
                                                )
                                                record_block_targets(
                                                    cols,
                                                    bt_sweep._chrom,
                                                    pos,
                                                    b_arr,
                                                    b_idx,
                                                    b_end,
                                                    block_haploid,
                                                    False,
                                                    block_low_cached,
                                                )
                                        else:
                                            b_chrom, b_arr, b_idx, b_end = bt_sweep.find_range(
                                                cols[0], pos, end
                                            )
                                            if b_idx < b_end:
                                                block_low_cached = _block_low_confidence_fast(
                                                    cols, sample_idx, min_gq, block_haploid
                                                )
                                                record_block_targets(
                                                    cols,
                                                    b_chrom,
                                                    pos,
                                                    b_arr,
                                                    b_idx,
                                                    b_end,
                                                    block_haploid,
                                                    False,
                                                    block_low_cached,
                                                )
                                    if panel_sweep is not None:
                                        if (
                                            panel_sweep._sorted
                                            and cols[0] == panel_sweep._raw_chrom
                                            and pos >= panel_sweep._last_start
                                        ):
                                            panel_sweep._last_start = pos
                                            p_arr = panel_sweep._arr
                                            p_n = panel_sweep._n
                                            p_idx = panel_sweep._idx
                                            while p_idx < p_n and p_arr[p_idx] < pos:
                                                p_idx += 1
                                            panel_sweep._idx = p_idx
                                            if p_idx < p_n and p_arr[p_idx] <= end:
                                                p_end = p_idx + 1
                                                while p_end < p_n and p_arr[p_end] <= end:
                                                    p_end += 1
                                                if block_low_cached is None:
                                                    block_low_cached = _block_low_confidence_fast(
                                                        cols, sample_idx, min_gq, block_haploid
                                                    )
                                                record_panel_block(
                                                    cols,
                                                    panel_sweep._chrom,
                                                    pos,
                                                    p_arr,
                                                    p_idx,
                                                    p_end,
                                                    block_haploid,
                                                    False,
                                                    block_low_cached,
                                                )
                                        else:
                                            p_chrom, p_arr, p_idx, p_end = panel_sweep.find_range(
                                                cols[0], pos, end
                                            )
                                            if p_idx < p_end:
                                                if block_low_cached is None:
                                                    block_low_cached = _block_low_confidence_fast(
                                                        cols, sample_idx, min_gq, block_haploid
                                                    )
                                                record_panel_block(
                                                    cols,
                                                    p_chrom,
                                                    pos,
                                                    p_arr,
                                                    p_idx,
                                                    p_end,
                                                    block_haploid,
                                                    False,
                                                    block_low_cached,
                                                )
                                    if watcher is not None:
                                        if (
                                            watcher._sorted
                                            and cols[0] == watcher._raw_chrom
                                            and (
                                                not watcher._positions
                                                or (
                                                    pos > watcher._last_start
                                                    and not watcher._held
                                                    and (
                                                        watcher._idx >= len(watcher._positions)
                                                        or end < watcher._positions[watcher._idx]
                                                    )
                                                )
                                            )
                                        ):
                                            if watcher._positions:
                                                watcher._last_start = pos
                                        else:
                                            covering = watcher.feed(cols, index)
                                            if covering:
                                                record(covering)
                                    if site:
                                        yield from self._split_site_calls(site, sample_idx)
                                        site = []
                                    if held is not None:
                                        held_variant, held_index, held_cols = held
                                        held = None
                                        if held_variant is not None:
                                            yield from self._release(
                                                held_variant,
                                                held_index,
                                                held_cols,
                                                drop_mito,
                                                keep_mito,
                                            )
                                    continue
                if n_cols >= 8 and source_field in cols[7]:
                    # A record an earlier pass rewrote: every reader takes its
                    # input IDs from ALLELIX_SOURCE_ID, never the display ID.
                    present, source = source_id.read(cols[7], header.source_id_v1 is True)
                    if source is not None:
                        stats.display_ids[index] = cols[2]
                        cols[2] = source
                    elif present:
                        stats.source_id_unreadable.add(index)
                        stats.source_id_foreign |= header.source_id_v1 is not True
                parsed_pos: int | None = None
                if n_cols >= 8:
                    # every record at this position, for the calls given here
                    # (``parse``); the previous position's are kept while its
                    # site's calls are still to be given, as are those of a
                    # position whose calls wait for it to end. A position with
                    # one record, nearly every one, keeps no list.
                    pos_s = cols[1]
                    row_key = (cols[0], pos_s)
                    row = (index, cols[3], cols[4], cols[2])
                    if row_key == locus_key:
                        if at_rows is None:
                            at = _locus_of(cols, locus_names)
                            if at is not None:
                                at_rows = self._locus_rows.setdefault(at, [first_row])
                        if at_rows is not None:
                            at_rows.append(row)
                    else:
                        if self._locus_rows:
                            waiting = self._locus_waiting
                            self._locus_rows = {
                                k: v
                                for k, v in self._locus_rows.items()
                                if v is at_rows or k in waiting
                            }
                        locus_key, first_row, at_rows = row_key, row, None
                        self._locus_first = index
                    if (
                        1 <= len(pos_s) <= 18
                        and pos_s.isascii()
                        and pos_s.isdigit()
                        and pos_s[0] != "0"
                    ):
                        parsed_pos = int(pos_s)
                        bad_pos = False
                    else:
                        bad_pos = _position_out_of_range(pos_s)
                    alt_col = cols[4]
                    bad_block = (alt_col == "." or "<" in alt_col) and _malformed_block_bound(cols)
                    if bad_pos or bad_block:
                        # A position no base or cache can have (below 1, above
                        # 2^63 - 1): a malformed row, skipped before any use of
                        # it, as a position that is not a number is (2.7.1). It
                        # still ends a pending split site, as any other record
                        # does: only its own call is dropped.
                        # A reference block whose POS or END ``int`` refuses (2.8) is
                        # refused here too, before any state is taken from it.
                        logger.warning("Invalid VCF position %r (malformed row)", pos_s[:40])
                        stats.malformed_rows += 1
                        # A record held by the position-first pass is a site of
                        # its own here: the malformed row ends it, as any other
                        # record does, before a pending site's calls are given.
                        if held is not None:
                            if held[0] is not None:
                                yield from self._release(*held, drop_mito, keep_mito)
                            held = None
                        if site:
                            yield from self._split_site_calls(site, sample_idx)
                            site = []
                        continue
                if (
                    not stats.is_gvcf
                    and n_cols >= 8
                    and (cols[4] == "." or "<" in cols[4])
                    and _is_reference_block(cols, sample_idx)
                ):
                    stats.is_gvcf = True
                rsid = ""
                panel_ids = empty_panel_ids
                if has_panel and n_cols >= 8:
                    record_pos = parsed_pos
                    if record_pos is None:
                        try:
                            record_pos = int(cols[1])
                        except ValueError:
                            record_pos = None
                    if record_pos is not None:
                        panel_ids = frozenset(
                            attributed_rsids(
                                self._panel_rsids,
                                _chrom_meta(cols[0])[0],
                                record_pos,
                                cols[3],
                                _canonical_rsid(cols[2]),
                                self._panel_placements,
                                self._panel_loci,
                            )
                        )
                if watch_rsids and n_cols > 2 and cols[2] != ".":
                    rsid = _canonical_rsid(cols[2])
                    rsid = rsid if rsid in watch_rsids else ""
                extract_hit = has_extract and _extract_hit(cols, extract_rsids, extract_loci)
                variant, state = _parse_record(
                    cols,
                    stripped,
                    sample_idx,
                    stats,
                    want_state=bool(rsid or panel_ids or extract_hit),
                    parsed_pos=parsed_pos,
                )
                if (
                    hom_ref_watch
                    and variant is None
                    and state == (REFERENCE, "")
                    and n_cols >= 5
                    and not _cannot_yield_call(cols[4])
                    and not (drop_mito and is_ucsc_mito_name(cols[0]) and cols[0] not in keep_mito)
                ):
                    _record_hom_ref_alleles(
                        cols, parsed_pos, stats.hom_ref_alleles, chrom_names, hom_ref_watch
                    )
                if (
                    extract_hit
                    and variant is None
                    and state is not None
                    # The main stream's mitochondrial exclusion applies too.
                    and not (drop_mito and is_ucsc_mito_name(cols[0]) and cols[0] not in keep_mito)
                ):
                    self.extract_candidates.extend(
                        extract_reference_candidates(
                            cols,
                            state,
                            index,
                            rsids=extract_rsids,
                            loci=extract_loci,
                            sample_idx=sample_idx,
                        )
                    )
                if panel_ids:
                    is_block_for_panel = False
                    if (
                        n_cols >= 10
                        and 0 <= sample_idx < n_cols - 9
                        and _reference_block_alts(cols[4])
                    ):
                        bp = parsed_pos if parsed_pos is not None else readable_int(cols[1])
                        if bp is not None and bp >= 1 and _hom_ref_gt_info(cols, sample_idx)[0]:
                            is_block_for_panel = _gvcf_block_end(cols, cols[4], bp) is not None
                    explicit_panel_ids = (
                        [pid for pid in panel_ids if pid not in self._panel_placements]
                        if is_block_for_panel
                        else panel_ids
                    )
                    if explicit_panel_ids:
                        observation = self._panel_observation(cols, variant, state, sample_idx)
                        if observation is not None:
                            obs_pos = (
                                parsed_pos if parsed_pos is not None else readable_int(cols[1])
                            )
                            obs_chrom = _chrom_meta(cols[0])[0] if obs_pos is not None else ""
                            obs_sites: tuple[Locus, ...] = (
                                ()
                                if obs_pos is None
                                else (
                                    ((obs_chrom, obs_pos),)
                                    if len(cols[3]) == 1
                                    else tuple(
                                        (obs_chrom, p)
                                        for p in range(obs_pos, obs_pos + len(cols[3]))
                                    )
                                )
                            )
                            for panel_id in explicit_panel_ids:
                                earlier = self.panel_observations.get(panel_id)
                                if earlier is None or (
                                    earlier.state == NO_CALL and observation.state != NO_CALL
                                ):
                                    self.panel_observations[panel_id] = observation
                                    if observation.state == REFERENCE and obs_sites:
                                        panel_ref_loci.setdefault(panel_id, set()).update(
                                            obs_sites
                                        )
                                    else:
                                        panel_ref_loci.pop(panel_id, None)
                                elif (
                                    earlier.state == REFERENCE
                                    and observation.state == REFERENCE
                                    and obs_sites
                                ):
                                    panel_ref_loci.setdefault(panel_id, set()).update(obs_sites)
                if (
                    (bt_sweep is not None or panel_sweep is not None)
                    and n_cols >= 10
                    and 0 <= sample_idx < n_cols - 9
                    and _reference_block_alts(cols[4])
                ):
                    bpos = parsed_pos if parsed_pos is not None else readable_int(cols[1])
                    if bpos is not None and bpos >= 1:
                        is_href, bhaploid = _hom_ref_gt_info(cols, sample_idx)
                        if is_href:
                            bend = _gvcf_block_end(cols, cols[4], bpos)
                            if bend is not None:
                                bt_hit = (
                                    bt_sweep.find_range(cols[0], bpos, bend)
                                    if bt_sweep is not None
                                    else ("", (), 0, 0)
                                )
                                p_hit = (
                                    panel_sweep.find_range(cols[0], bpos, bend)
                                    if panel_sweep is not None
                                    else ("", (), 0, 0)
                                )
                                if bt_hit[2] < bt_hit[3] or p_hit[2] < p_hit[3]:
                                    bstate = (
                                        state
                                        if state is not None
                                        else _parse_record(
                                            cols, "", sample_idx, scratch, want_state=True
                                        )[1]
                                    )
                                    if bstate is not None:
                                        b_filtered = bstate == (NO_CALL, REASON_FILTERED)
                                        b_low = bstate == (NO_CALL, REASON_LOW_GQ_BLOCK)
                                        if b_filtered or b_low or bstate[0] == REFERENCE:
                                            if bt_hit[2] < bt_hit[3]:
                                                record_block_targets(
                                                    cols,
                                                    bt_hit[0],
                                                    bpos,
                                                    bt_hit[1],
                                                    bt_hit[2],
                                                    bt_hit[3],
                                                    bhaploid,
                                                    b_filtered,
                                                    b_low,
                                                )
                                            if p_hit[2] < p_hit[3]:
                                                record_panel_block(
                                                    cols,
                                                    p_hit[0],
                                                    bpos,
                                                    p_hit[1],
                                                    p_hit[2],
                                                    p_hit[3],
                                                    bhaploid,
                                                    b_filtered,
                                                    b_low,
                                                )
                if rsid and state is not None:
                    merged = strongest_state(stats.rsid_states.get(rsid), state)
                    stats.rsid_states[rsid] = merged or state
                    is_block_like = (
                        n_cols >= 10
                        and 0 <= sample_idx < n_cols - 9
                        and _reference_block_alts(cols[4])
                        and (_symbolic_ref_block_alts(cols[4]) or _info_end_text(cols) is not None)
                        and _hom_ref_gt_info(cols, sample_idx)[0]
                    )
                    if not is_block_like:
                        nb_merged = strongest_state(stats.non_block_rsid_states.get(rsid), state)
                        stats.non_block_rsid_states[rsid] = nb_merged or state
                if watcher is not None:
                    if (
                        n_cols >= 8
                        and parsed_pos is not None
                        and watcher._sorted
                        and cols[0] == watcher._raw_chrom
                        and (
                            not watcher._positions
                            or (
                                parsed_pos > watcher._last_start
                                and not watcher._held
                                and "<" not in cols[4]
                                and cols[4] != "."
                                and (
                                    watcher._idx >= len(watcher._positions)
                                    or (
                                        parsed_pos + (len(cols[3]) - 1 if cols[3] else 0)
                                        < watcher._positions[watcher._idx]
                                    )
                                )
                            )
                        )
                    ):
                        if watcher._positions:
                            watcher._last_start = parsed_pos
                    else:
                        covering = watcher.feed(cols, index)
                        if covering:
                            record(covering)
                if (
                    note_records
                    and 0 <= sample_idx < n_cols - 9
                    and not (
                        # A reference block (``_is_reference_block``) the
                        # parse passed over, read from the raw columns:
                        # nothing to note, and most gVCF records are one.
                        variant is None
                        and state is None
                        and cols[9 + sample_idx].startswith(ref_gt_prefixes)
                        and cols[8].startswith("GT")
                        and _reference_block_alts(cols[4])
                        and (_symbolic_ref_block_alts(cols[4]) or _block_passed_over(cols))
                    )
                ):
                    chrom = chrom_names.get(cols[0])
                    if chrom is None:
                        chrom = chrom_names[cols[0]] = _chrom_meta(cols[0])[0]
                    self._note_record(
                        cols,
                        chrom,
                        sample_idx,
                        index,
                        scratch,
                        changed if track_changed else None,
                        variant,
                        state,
                    )
                if position_first:
                    # Position first (2.7.1): a record is held until the next
                    # one is read; only a run of records at one CHROM and POS
                    # goes through the component checks, so a one-record site,
                    # nearly every site, costs one comparison. Records at the
                    # held one's position decide it as the per-record pass
                    # below does; any other record releases it unchanged.
                    key = (cols[0], cols[1]) if n_cols >= 8 else None
                    if site and key != site_key:
                        yield from self._split_site_calls(site, sample_idx)
                        site = []
                    if held is not None:
                        held_variant, held_index, held_cols = held
                        held = None
                        if key is not None and (held_cols[0], held_cols[1]) == key:
                            if self._component(held_cols, sample_idx, drop_mito, keep_mito):
                                if held_variant is not None:
                                    held_variant.record_index = held_index
                                site.append((held_variant, held_index, held_cols))
                                site_key = key
                            elif held_variant is not None:
                                yield from self._release(
                                    held_variant, held_index, held_cols, drop_mito, keep_mito
                                )
                        elif held_variant is not None:
                            yield from self._release(
                                held_variant, held_index, held_cols, drop_mito, keep_mito
                            )
                    if site:
                        if self._component(cols, sample_idx, drop_mito, keep_mito):
                            if variant is not None:
                                variant.record_index = index
                            site.append((variant, index, cols))
                            continue
                    elif key is not None:
                        held = (variant, index, cols)
                        continue
                elif combine:
                    # A split site is the consecutive records at one position
                    # in the file as written: any record elsewhere ends it,
                    # whether or not it gives a call; so does a malformed row,
                    # which then takes its usual skip and count below.
                    malformed = len(cols) < 8
                    if site and (
                        malformed or (site[0][2][0], site[0][2][1]) != (cols[0], cols[1])
                    ):
                        yield from self._split_site_calls(site, sample_idx)
                        site = []
                    excluded = (
                        drop_mito and is_ucsc_mito_name(cols[0]) and cols[0] not in keep_mito
                    )
                    if (
                        not malformed
                        # A record the mitochondrial exclusion drops is never a
                        # component; it is dropped and counted below, as before.
                        and not excluded
                        and _plain_record(cols)
                        and _carries_an_alt(cols, sample_idx)
                        and _readable_position(cols[1])
                    ):
                        # A component, even one the gate rejects (no call):
                        # it still says this site has that ALT (``None``).
                        if variant is not None:
                            variant.record_index = index
                        site.append((variant, index, cols))
                        continue
                if variant is None:
                    continue
                if drop_mito and is_ucsc_mito_name(cols[0]) and cols[0] not in keep_mito:
                    self.ucsc_mito_dropped += 1
                    continue
                variant.record_index = index
                if (
                    combine
                    and len(cols) >= 8
                    and not _plain_record(cols)
                    and _merged_in_bases(cols, sample_idx)
                ):
                    # A merged call beside an uncalled symbolic or '*' ALT is
                    # named per ALT, as the position-first pass names it.
                    decide_split_site([(variant, index, cols)], sample_idx, self.split_sites)
                yield variant
            if held is not None:
                yield from self._release(*held, drop_mito, keep_mito)
            if site:
                yield from self._split_site_calls(site, sample_idx)
            if watcher is not None:
                record(watcher.finish())
            if (
                self.reference_target_calls
                or raw_block_hits
                or raw_block_hits_wide
                or panel_block_passing
            ) and (changed or self._deleted_spans):
                self._block_changed_sites(
                    changed, raw_block_hits, raw_block_hits_wide, panel_block_passing
                )
            if raw_block_hits or raw_block_hits_wide:
                blocked = self.reference_target_blocked
                unique_loci = 0
                for bchrom, packed_arr in raw_block_hits.items():
                    filtered_arr = array("q")
                    seen_packed_hits: set[int] = set()
                    seen_pos_hits: set[int] = set()
                    for packed in packed_arr:
                        tpos = packed >> 4
                        if (bchrom, tpos) in blocked:
                            continue
                        if packed not in seen_packed_hits:
                            seen_packed_hits.add(packed)
                            filtered_arr.append(packed)
                        seen_pos_hits.add(tpos)
                    if filtered_arr:
                        self.gvcf_block_hits[bchrom] = filtered_arr
                    unique_loci += len(seen_pos_hits)
                seen_wide: set[tuple[str, int, str | None, bool]] = set()
                seen_wide_loci: set[Locus] = set()
                for entry in raw_block_hits_wide:
                    wchrom, wpos, _wbase, _whap = entry
                    if (wchrom, wpos) in blocked:
                        continue
                    if entry not in seen_wide:
                        seen_wide.add(entry)
                        self.gvcf_block_hits_wide.append(entry)
                    seen_wide_loci.add((wchrom, wpos))
                stats.gvcf_block_target_calls = unique_loci + len(seen_wide_loci)
            if panel_ref_loci and self._deleted_spans:
                for prsid, obs_loci in panel_ref_loci.items():
                    current_obs = self.panel_observations.get(prsid)
                    if current_obs is None or current_obs.state != REFERENCE:
                        continue
                    for lchrom, lpos in obs_loci:
                        spans = self._deleted_spans.get(lchrom)
                        if spans and _within_spans({lpos}, spans):
                            self.panel_observations[prsid] = PanelObservation(
                                NO_CALL, None, "reference_block_or_symbolic"
                            )
                            break
            if panel_block_passing or panel_block_nocalls:
                blocked = self.reference_target_blocked
                for pchrom, ppos, prsid, pref, phaploid in panel_block_passing:
                    if (pchrom, ppos) in blocked:
                        panel_block_nocalls.setdefault(
                            prsid,
                            PanelObservation(NO_CALL, None, "reference_block_or_symbolic"),
                        )
                        continue
                    obs = PanelObservation(REFERENCE, pref if phaploid else f"{pref}/{pref}", None)
                    earlier = self.panel_observations.get(prsid)
                    if earlier is None or earlier.state == NO_CALL:
                        self.panel_observations[prsid] = obs
                for prsid, nocall_obs in panel_block_nocalls.items():
                    if prsid not in self.panel_observations:
                        self.panel_observations[prsid] = nocall_obs

    def _component(
        self, cols: list[str], sample_idx: int, drop_mito: bool, keep_mito: frozenset[str]
    ) -> bool:
        """Whether a record of a one-position run is a split-site component (ADR-0062).

        Single-base, carrying an ALT, at a readable POS, and not dropped by
        the mitochondrial exclusion: as the per-record pass decides.
        """
        excluded = drop_mito and is_ucsc_mito_name(cols[0]) and cols[0] not in keep_mito
        return (
            not excluded
            and _plain_record(cols)
            and _carries_an_alt(cols, sample_idx)
            and _readable_position(cols[1])
        )

    def _release(
        self,
        variant: Variant | None,
        index: int,
        cols: list[str],
        drop_mito: bool,
        keep_mito: frozenset[str],
    ) -> Iterator[Variant]:
        """A held record that is a site of its own: its call, as the per-record pass gives it.

        A merged ``1/2`` record of two single-base ALTs is decided as one
        split site, so each ALT is named on its own.
        """
        if variant is None:
            return
        if drop_mito and is_ucsc_mito_name(cols[0]) and cols[0] not in keep_mito:
            self.ucsc_mito_dropped += 1
            return
        variant.record_index = index
        if (
            self.combine_split_sites
            and "," in cols[4]
            and _merged_in_bases(cols, self._sample_idx)
        ):
            decide_split_site([(variant, index, cols)], self._sample_idx, self.split_sites)
        yield variant

    @property
    def split_site_calls(self) -> int:
        """The records of split sites that were not one exact pair (the last parse)."""
        return self.split_sites.records

    @property
    def compound_haplotype_sites(self) -> int:
        """Sites whose records describe one haplotype, each read on its own (the last parse)."""
        return self.split_sites.compound_sites

    @property
    def split_site_withheld(self) -> list[SplitSiteWithheld]:
        """The sites whose records contradict each other, so no call was given there."""
        return self.split_sites.withheld()

    @property
    def split_pair_records(self) -> set[int]:
        """The records of pairs whose ID columns do not both name the call's rsID (2.7.1)."""
        return self.split_sites.stamp_records()

    def _split_site_calls(
        self, site: list[tuple[Variant | None, int, list[str]]], sample_idx: int
    ) -> Iterator[Variant]:
        """The calls of one site's single-base records, read as one person's (ADR-0062).

        The site is decided once, by ``parsers.split_site.decide``, and kept
        in ``split_sites``; records that are no split site give their calls
        as before.
        """
        for part, decided in decide_split_site_groups(site, sample_idx, self.split_sites):
            if decided is None:
                decide_merged_alone(part, sample_idx, self.split_sites)
                yield from (variant for variant, _i, _cols in part if variant is not None)
                continue
            if self.decided_sites is not None:
                # kept before its calls are given, so a reader sees it with them
                self.decided_sites.append(decided)
            yield from decided.calls
            if self.decided_sites is not None:
                for variant, _i, _cols in part:
                    if variant is not None:
                        yield replace(variant, split_site=None)

    def _note_record(
        self,
        cols: list[str],
        chrom: str,
        sample_idx: int,
        index: int,
        scratch: VcfQualityStats,
        changed: dict[str, array[int] | list[int]] | None,
        variant: Variant | None = None,
        state: LocusState | None = None,
    ) -> None:
        """Note an explicit record for reference calls and ploidy (ADR-0062, ADR-0064).

        A record whose genotype carries an ALT, or leaves an allele unknown,
        adds the positions it changes to ``changed``. A record the quality
        gate makes a no-call adds the positions of every ALT, as for an
        unknown allele, whatever its genotype. ``variant`` is the main
        stream's call for the record, when it made one, and ``state`` what
        the main stream's parse said: a record that parse classified needs
        no second quality decision. A
        confident reference record is reported to ``on_reference_record`` at
        its ploidy site and, at a watched site, kept as a
        ``ReferenceTargetCall``.
        """
        if (
            self.drop_ucsc_mito
            and is_ucsc_mito_name(cols[0])
            and cols[0] not in self.rcrs_mito_names
        ):
            return
        try:
            pos = int(cols[1])
        except ValueError:
            return
        if changed is not None:
            span = _deletion_span_for(cols, pos, sample_idx, scratch)
            if span is not None:
                self._deleted_spans.setdefault(chrom, []).append(span)
        if (
            variant is None
            and state is not None
            and state[0] == REFERENCE
            and not self._at_target_site(cols, chrom, pos, changed is not None)
        ):
            # A confident reference record away from every target site:
            # nothing to keep or count (ADR-0064).
            return
        if cols[8] == "GT" or (cols[8].startswith("GT:") and ":GT" not in cols[8]):
            gt = cols[9 + sample_idx].split(":", 1)[0]
        else:
            gt = _sample_fields(cols, sample_idx).get("GT", "")
        alleles = gt.replace("|", "/").split("/")
        ref, alt_field = cols[3].upper(), cols[4].upper()
        if not ref:
            return
        if variant is None and state is None and _cannot_yield_call(cols[4]):
            # The main parse passed over the record (a block, ALT ``.`` or a
            # structural variant): classify it here, when it matters.
            state = _UNCLASSIFIED
        if any(allele != "0" for allele in alleles):
            if changed is not None:
                if "." not in alleles and (variant is None or variant.is_no_call):
                    if state is _UNCLASSIFIED:
                        state = _parse_record(cols, "", sample_idx, scratch, want_state=True)[1]
                    if state is not None and state[0] == NO_CALL:
                        # The quality gate's no-call: any ALT is possible (ADR-0064).
                        alleles = ["."]
                _add_changed(changed, chrom, _changed_positions(pos, ref, alt_field, alleles))
                if len(ref) > 1 or "*" in alt_field:
                    for dspan in _sequence_deletion_spans(pos, ref, alt_field, alleles):
                        self._deleted_spans.setdefault(chrom, []).append(dspan)
            return
        if (
            len(alleles) <= 2
            and _reference_block_alts(cols[4])
            and (_symbolic_ref_block_alts(cols[4]) or _info_end_text(cols) is not None)
        ):
            # A reference block (``<NON_REF>``/``<*>`` or ``ALT=.`` with ``END=``):
            # valid blocks are handled by the gVCF block sweep; blocks with corrupt
            # or inverted ``END=`` fail closed and never emit explicit targets.
            return
        if state is _UNCLASSIFIED:
            state = _parse_record(cols, "", sample_idx, scratch, want_state=True)[1]
        if state is None:
            return
        if state[0] != REFERENCE:
            # The quality gate's no-call: its alleles are unknown (ADR-0064).
            if changed is not None:
                _add_changed(changed, chrom, _changed_positions(pos, ref, alt_field, ["."]))
                if len(ref) > 1 or "*" in alt_field:
                    for dspan in _sequence_deletion_spans(pos, ref, alt_field, ["."]):
                        self._deleted_spans.setdefault(chrom, []).append(dspan)
            return
        haploid = len(alleles) == 1
        hits: list[int] = []
        rsid = ""
        if changed is not None and (self._reference_targets or len(self._reference_rsids)):
            at = self._reference_targets.get(chrom, ())
            start = bisect_left(at, pos)
            while start < len(at) and at[start] < pos + len(ref):
                hits.append(at[start] - pos)
                start += 1
            record_id = _canonical_rsid(cols[2])
            rsid = record_id if is_rsid(record_id) else ""
            if not hits and rsid and _sorted_has(self._reference_rsids, rsid):
                if len(ref) == 1:
                    hits = [0]
                else:
                    trimmed_offsets = [
                        at_pos - pos
                        for at_pos in record_positions(pos, ref, alt_field)
                        if at_pos != pos and 0 <= at_pos - pos < len(ref)
                    ]
                    hits = [trimmed_offsets[0]] if trimmed_offsets else [0]
        if self.on_reference_record is not None and (
            hits or any((chrom, site) in self._ploidy_loci for site in range(pos, pos + len(ref)))
        ):
            # Only a record at a target site counts for ploidy (ADR-0064).
            self.on_reference_record(chrom, _ploidy_site(pos, ref, alt_field), haploid)
        if not hits:
            return
        alts = tuple(alt_field.split(","))
        for offset in hits:
            base = ref[offset]
            if base in "ACGT":
                self.reference_target_calls.append(
                    ReferenceTargetCall(
                        (chrom, pos + offset),
                        base,
                        haploid,
                        rsid,
                        index,
                        own_site=len(ref) == 1,
                        record=(pos, ref, alts),
                    )
                )

    def _at_target_site(self, cols: list[str], chrom: str, pos: int, watched: bool) -> bool:
        """Whether a reference record covers a target site or a ploidy site.

        The sites ``_note_record`` keeps a reference record at: a watched
        placement within REF, or a record naming a source rsID
        (when ``watched``), or a ploidy site within REF.
        """
        size = len(cols[3])
        if watched and (self._reference_targets or len(self._reference_rsids)):
            at = self._reference_targets.get(chrom, ())
            start = bisect_left(at, pos)
            if start < len(at) and at[start] < pos + size:
                return True
            record_id = _canonical_rsid(cols[2]) if cols[2] != "." else ""
            if is_rsid(record_id) and _sorted_has(self._reference_rsids, record_id):
                return True
        if self.on_reference_record is None:
            return False
        if size == 1:
            return (chrom, pos) in self._ploidy_loci
        return any((chrom, site) in self._ploidy_loci for site in range(pos, pos + size))

    def _block_changed_sites(
        self,
        changed: dict[str, array[int] | list[int]],
        raw_block_hits: Mapping[str, array[int]] | None = None,
        raw_block_hits_wide: Sequence[tuple[str, int, str | None, bool]] = (),
        panel_block_passing: Sequence[tuple[str, int, str, str, bool]] = (),
    ) -> None:
        """Block each position of a reference call or block hit that another record changes.

        A position changes when a record's genotype changes its base
        (``changed``), or when it lies in the span a symbolic deletion the
        sample carries or may carry would remove, through its INFO ``END``
        (``_deleted_spans``).
        """
        wanted: dict[str, set[int]] = {}
        for call in self.reference_target_calls:
            at = wanted.setdefault(call.locus[0], set())
            start, ref, _alts = call.record
            at.add(call.locus[1])
            if len(ref) > 1:
                at.update(range(start, start + len(ref)))
        if raw_block_hits:
            for bchrom, packed_arr in raw_block_hits.items():
                at = wanted.setdefault(bchrom, set())
                at.update(packed >> 4 for packed in packed_arr)
        for wchrom, wpos, _wbase, _whap in raw_block_hits_wide:
            wanted.setdefault(wchrom, set()).add(wpos)
        for pchrom, ppos, _prsid, _pref, _phap in panel_block_passing:
            wanted.setdefault(pchrom, set()).add(ppos)
        for chrom, positions in wanted.items():
            sites = changed.get(chrom)
            if sites:
                hit = positions.intersection(sites)
                self.reference_target_blocked.update((chrom, pos) for pos in hit)
            spans = self._deleted_spans.get(chrom)
            if spans:
                self.reference_target_blocked.update(
                    (chrom, pos) for pos in _within_spans(positions, spans)
                )

    def _panel_observation(
        self,
        cols: list[str],
        variant: Variant | None,
        state: LocusState | None,
        sample_idx: int = 0,
    ) -> PanelObservation | None:
        """Describe this explicit record using the parser's existing quality decision."""
        try:
            int(cols[1])
        except ValueError:
            return None
        if self._panel_skip_mt and normalize_chromosome(cols[0]) == "MT":
            return PanelObservation(NO_CALL, None, "excluded_mt")
        if (
            self.drop_ucsc_mito
            and is_ucsc_mito_name(cols[0])
            and cols[0] not in self.rcrs_mito_names
        ):
            return PanelObservation(NO_CALL, None, "excluded_ucsc_mito")
        if state is None:
            return PanelObservation(NO_CALL, None, "unusable_record")
        if state[0] == REFERENCE:
            # A block's REF describes its start, not the requested interior bases.
            # Structural/symbolic rows and blocks with corrupt/inverted END do not
            # establish an ordinary typed SNP.
            if cols[4] not in (".", "") and _cannot_yield_call(cols[4]):
                return PanelObservation(NO_CALL, None, "reference_block_or_symbolic")
            if cols[4] == "." and _info_end_text(cols) is not None:
                obs_p = readable_int(cols[1])
                if obs_p is None or _gvcf_block_end(cols, cols[4], obs_p) is None:
                    return PanelObservation(NO_CALL, None, "reference_block_or_symbolic")
            ref = cols[3].upper()
            if not ref or ref == ".":
                return PanelObservation(NO_CALL, None, "unusable_record")
            gt_label = ref if _gt_is_haploid_ref(cols, sample_idx) else f"{ref}/{ref}"
            return PanelObservation(REFERENCE, gt_label, None)
        genotype = None
        if variant is not None:
            from allelix.models import display_genotype

            genotype = display_genotype(variant)
        return PanelObservation(state[0], genotype, state[1] or None)

    def get_metadata(self, file_path: Path) -> GenotypeMetadata:
        """Return the canonical header-derivable metadata.

        VCF-specific extras (``vcf_type``, ``samples``) are exposed via
        ``vcf_type()`` and ``list_samples()`` respectively, since
        ``GenotypeMetadata`` is a fixed TypedDict shared by all parsers.

        For multi-sample files, ``sample_id`` is the bound sample (if
        any). For single-sample files it is the only sample's name.
        Returns ``""`` if the bound sample isn't in the file or the
        file is multi-sample with no binding — let the caller decide
        how to handle it; this method never raises.
        """
        with _open_vcf(file_path) as handle:
            header = _read_header(handle)
            samples = header.samples
            if self._sample is not None and self._sample in samples:
                sample_id = self._sample
            elif len(samples) == 1:
                sample_id = samples[0]
            else:
                sample_id = ""
            imputed = (
                header.genes_for_good
                and bool(sample_id)
                and _all_phased(handle, samples.index(sample_id))
            )
        meta = GenotypeMetadata(
            format=self.name,
            sample_id=sample_id,
            build=header.build,
            contig_lengths=dict(header.contig_lengths),
        )
        if imputed:
            # Genes for Good's imputed VCF: marked as its text file is.
            meta["method"] = METHOD_ARRAY_IMPUTED
        elif header.imputation_fields:
            meta["method"] = METHOD_VCF_IMPUTED
        return meta

    def validate_sample(self, file_path: Path) -> None:
        """Raise on an unusable sample binding without consuming variant data.

        Runs the same :class:`MultiSampleError` / :class:`SampleNotFoundError`
        checks as :meth:`parse` but stops after reading the header. The CLI's
        pre-flight calls this so the error surfaces before the analysis
        pipeline starts streaming.

        Single-sample files (sites-only files included) never raise.
        """
        with _open_vcf(file_path) as handle:
            header = _read_header(handle)
        self._resolve_sample_index(header, file_path)

    def list_samples(self, file_path: Path) -> list[str]:
        """Return the sample IDs from the ``#CHROM`` column header line.

        Empty list if the file has no column header line (an unusual
        but possible corner of the VCF spec). Single-element list for
        single-sample files. Multi-element list for multi-sample.
        """
        with _open_vcf(file_path) as handle:
            header = _read_header(handle)
        return list(header.samples)

    def vcf_type(self, file_path: Path) -> str:
        """``"gvcf"`` if reference-block markers are present, else ``"plain"``.

        Detection: ``##ALT=<ID=NON_REF,...>`` in the header is a
        strong gVCF signal. As a fallback, the first
        :data:`_GVCF_SNIFF_LIMIT` data lines are scanned for an
        homozygous-reference block with ``END=`` and ALT ``<NON_REF>``,
        ``<*>`` or ``.``. Structural-variant spans are not reference blocks.
        """
        with _open_vcf(file_path) as handle:
            header = _read_header(handle)
            if header.has_non_ref_alt:
                return "gvcf"
            sample_idx = self._resolve_sample_index(header, file_path)
            for i, line in enumerate(handle):
                if i >= _GVCF_SNIFF_LIMIT:
                    break
                if line.startswith("#") or not line.strip():
                    continue
                if _is_reference_block(line.rstrip().split("\t"), sample_idx):
                    return "gvcf"
        return "plain"

    # ── Internals ───────────────────────────────────────────────

    def _resolve_sample_index(self, header: _VcfHeader, file_path: Path) -> int:
        """Pick which sample column to read; raise on ambiguity or mismatch."""
        if not header.samples:
            # No samples — sites-only VCF. Yield no genotype calls.
            # Treat as no sample selected; data-line parsing returns None.
            return -1
        if self._sample is not None:
            try:
                return header.samples.index(self._sample)
            except ValueError as exc:
                msg = (
                    f"Sample {self._sample!r} not found in {display_filename(file_path)}. "
                    f"Available samples: {format_sample_list(header.samples)}"
                )
                raise SampleNotFoundError(msg) from exc
        if len(header.samples) > 1:
            msg = (
                f"Multi-sample VCF {display_filename(file_path)}: pass --sample <ID> to "
                f"select. Available samples: {format_sample_list(header.samples)}"
            )
            raise MultiSampleError(msg)
        return 0


# ── Header parsing ─────────────────────────────────────────────


class _VcfHeader:
    """Parsed VCF header — what the pipeline needs from the ``##`` lines."""

    __slots__ = (
        "build",
        "contig_lengths",
        "genes_for_good",
        "has_non_ref_alt",
        "imputation_fields",
        "samples",
        "source_id_v1",
    )

    def __init__(self) -> None:
        self.samples: list[str] = []
        self.build: str | None = None
        self.has_non_ref_alt: bool = False
        # ``##contig`` ID -> declared length. The build decision reads the
        # lengths (ADR-0044); contig naming (``chr1`` vs ``1``) is not
        # evidence of a build.
        self.contig_lengths: dict[str, int] = {}
        # A ``##Genes_for_Good_version`` line: Genes for Good's own VCF.
        self.genes_for_good: bool = False
        # The imputation fields the header declares (``IMPUTATION_INFO_IDS``).
        self.imputation_fields: set[str] = set()
        # ``ALLELIX_SOURCE_ID``: None undeclared, True declared in v1 only,
        # False declared otherwise (no value of it is then read).
        self.source_id_v1: bool | None = None


def _read_header(handle: TextIO) -> _VcfHeader:
    """Consume lines from ``handle`` up to and including the ``#CHROM`` row.

    Returns parsed metadata. After this call the handle is positioned
    at the first data line (or EOF).

    tolerates a small preamble of single-``#`` comment lines
    BEFORE the first ``##fileformat`` declaration, symmetric with
    :meth:`VcfParser.can_parse`'s scan. Some upstream tools and
    post-processors prepend a banner (e.g. ``# Generated by …``)
    that's not a VCF metadata line but is also not the data block.
    The scan caps at :data:`_PREAMBLE_SCAN_LINES` non-blank lines —
    if no ``##`` declaration appears within that window we treat the
    first non-comment / non-blank line as the start of data,
    preserving the original behavior on inputs that genuinely lack
    a header.
    """
    header = _VcfHeader()
    preamble_scanned = 0
    saw_meta = False
    for line in handle:
        stripped = line.rstrip("\n").rstrip("\r")
        if not stripped:
            continue
        if stripped.startswith("##"):
            saw_meta = True
            _absorb_meta_line(stripped, header)
            continue
        if stripped.startswith("#CHROM"):
            cols = stripped.split("\t")
            # Standard layout: 9 fixed columns then sample columns.
            # FORMAT (col 8) is only present when samples exist; allow
            # sites-only files with 8 cols and no FORMAT.
            if len(cols) > 9:
                header.samples = cols[9:]
            return header
        # Single-``#`` comment lines before any ``##`` metadata are treated as
        # preamble (banner / post-processor annotation) up to the scan cap. Once
        # at least one ``##`` line has been seen, the header block has started
        # and a stray single-``#`` line before ``#CHROM`` raises DamagedFileError.
        if not saw_meta and stripped.startswith("#"):
            preamble_scanned += 1
            if preamble_scanned < _PREAMBLE_SCAN_LINES:
                continue
        if saw_meta and stripped.startswith("#"):
            raise DamagedFileError(
                f"Malformed VCF header: stray comment line before #CHROM ({stripped[:80]!r}). "
                "VCF metadata lines must start with '##'."
            )
        # Reaching a data line before #CHROM means no column header.
        # Return what we have; samples is empty.
        return header
    return header


# Genes for Good writes this line in the header of its VCF downloads. Its
# imputed VCF has no imputation field, but every call in it is phased; its
# measured calls are not (the text download says which file is which).
GENES_FOR_GOOD_LINE = "##Genes_for_Good_version"
# The fields imputation tools declare in the VCFs they write: the ``##INFO``
# fields of Minimac (IMPUTED, TYPED, R2) and Beagle (DR2, IMP), and the
# ``##FORMAT`` dosage ``DS`` (Minimac, Beagle, GLIMPSE) and GLIMPSE's ``HS``.
# A header that declares one marks the file imputed; the values are never
# read. FORMAT ``GP`` alone does not count (a variant caller can add it), nor
# does GATK's INFO ``DS`` ("downsampled"), which is another field.
IMPUTATION_INFO_IDS = frozenset({"IMPUTED", "TYPED", "R2", "DR2", "IMP"})
IMPUTATION_FORMAT_IDS = frozenset({"DS", "HS"})
# The ``method`` of a VCF whose header declares one of them.
METHOD_VCF_IMPUTED = "vcf-imputed"
# How many records with a called GT decide whether a file's calls are phased.
_PHASE_CHECK_CALLS = 1000


def _all_phased(handle: TextIO, sample_idx: int) -> bool:
    """True when the first called diploid GTs of the sample are all phased (``|``).

    Reads from the first data line on, up to ``_PHASE_CHECK_CALLS`` such
    calls. False when any is unphased (``/``) or none is found. A haploid
    GT and a GT with a missing allele say nothing and are passed over.
    """
    phased = 0
    for line in handle:
        cols = line.rstrip("\n").rstrip("\r").split("\t")
        if len(cols) <= 9 + sample_idx or cols[0].startswith("#"):
            continue
        keys = cols[8].split(":")
        if not keys or keys[0] != "GT":
            continue
        gt = cols[9 + sample_idx].split(":")[0]
        if "." in re.split(r"[/|]", gt) or ("/" not in gt and "|" not in gt):
            continue
        if "/" in gt:
            return False
        phased += 1
        if phased >= _PHASE_CHECK_CALLS:
            break
    return phased > 0


def _absorb_meta_line(line: str, header: _VcfHeader) -> None:
    """Extract contig lengths, the assembly label and the gVCF marker from a ``##`` line."""
    if line.startswith("##ALT=") and "ID=NON_REF" in line:
        header.has_non_ref_alt = True
        return
    if line.startswith(GENES_FOR_GOOD_LINE):
        header.genes_for_good = True
        return
    if source_id.info_header_id(line) == source_id.FIELD:
        header.source_id_v1 = source_id.is_v1(line) and header.source_id_v1 is not False
        return
    for prefix, ids in (("##INFO=", IMPUTATION_INFO_IDS), ("##FORMAT=", IMPUTATION_FORMAT_IDS)):
        if line.startswith(prefix):
            field_id = _CONTIG_ID_RE.search(line)
            if field_id and field_id.group(1).strip() in ids:
                header.imputation_fields.add(prefix + field_id.group(1).strip())
            return
    if line.startswith("##contig="):
        contig_id = _CONTIG_ID_RE.search(line)
        length = _CONTIG_LENGTH_RE.search(line)
        if contig_id and length:
            value = readable_int(length.group(1))
            if value is not None:
                # A length ``int`` refuses is no length (2.8).
                header.contig_lengths[contig_id.group(1).strip()] = value
        if "assembly=" in line and header.build is None:
            # First explicit assembly wins.
            header.build = _extract_assembly(line)


def _extract_assembly(contig_line: str) -> str | None:
    """Pull assembly identifier from a ``##contig`` line, normalized."""
    marker = "assembly="
    start = contig_line.find(marker)
    if start == -1:
        return None
    start += len(marker)
    # assembly value runs until ',', '>', or end-of-line
    end = start
    while end < len(contig_line) and contig_line[end] not in (",", ">"):
        end += 1
    raw = contig_line[start:end].strip()
    upper = raw.upper().replace("HG19", "GRCH37").replace("HG38", "GRCH38")
    if upper.startswith("GRCH37"):
        return "GRCh37"
    if upper.startswith("GRCH38"):
        return "GRCh38"
    return None


# ── Data-line parsing ─────────────────────────────────────────


def _parse_data_line(
    line: str, sample_idx: int, stats: VcfQualityStats | None = None
) -> Variant | None:
    """Parse one tab-separated data line into a ``Variant`` or ``None``.

    See ``_parse_record``; this wrapper drops the position state.
    """
    if stats is None:
        stats = VcfQualityStats()
    variant, _state = _parse_record(line.split("\t"), line, sample_idx, stats)
    return variant


_VCF_BASES = frozenset("ACGTN")
# A sample column whose GT (the first FORMAT key) is diploid or haploid reference.
_REFERENCE_GT_PREFIXES = ("0/0:", "0|0:", "0:")
# A record the main parse passed over without classifying it.
_UNCLASSIFIED: LocusState = (NO_CALL, "unclassified")


def _malformed_block_bound(cols: list[str]) -> bool:
    """Whether a reference block's POS or INFO ``END`` is a number ``int`` refuses (2.8).

    Such a block is a malformed row, counted once and skipped before any
    watcher, locus or named-rsID state is taken from it, whatever its GT
    field, and whether or not positions are watched.
    """
    if not _reference_block_alts(cols[4]):
        return False
    if cols[1].isdigit() and readable_int(cols[1]) is None:
        return True
    info = cols[7]
    # ``END=<n>`` alone, as gVCF blocks write it, without searching INFO.
    end_text = info[4:] if info.startswith("END=") and ";" not in info else _info_end_text(cols)
    return end_text is not None and end_text.isdigit() and readable_int(end_text) is None


def _block_passed_over(cols: list[str]) -> bool:
    """Whether a reference block's INFO ``END`` is at or after its POS, so it is passed over.

    ``END=<n>`` alone, as gVCF blocks write it, is read without searching
    INFO. Bounds ``int`` refuses were handled by `_malformed_block_bound`.
    """
    info = cols[7]
    pos = readable_int(cols[1])
    if pos is None:
        return False
    if info.startswith("END=") and ";" not in info:
        end = readable_int(info[4:])
        if end is not None:
            return end >= pos
    end = _info_end(cols)
    return end is not None and end >= pos


def _sorted_has(numbers: Sequence[int], rsid: str) -> bool:
    """Whether ``rsid``'s number is in the sorted ``numbers``."""
    number = readable_int(rsid[2:])
    if number is None:
        return False
    at = bisect_left(numbers, number)
    return at < len(numbers) and numbers[at] == number


def _add_changed(
    changed: dict[str, array[int] | list[int]], chrom: str, sites: Sequence[int]
) -> None:
    if not sites:
        return
    store = changed.get(chrom)
    if store is None:
        # Four bytes a position; a larger one falls back to plain ints.
        store = changed[chrom] = array("i")
    try:
        if (
            isinstance(store, array)
            and isinstance(sites, array)
            and store.typecode != sites.typecode
        ):
            for site in sites:
                store.append(site)
        else:
            store.extend(sites)
    except OverflowError:
        # A position past the compact range keeps plain ints.
        changed[chrom] = [*store, *sites]


def _deletion_span_for(
    cols: list[str], pos: int, sample_idx: int, gate: VcfQualityStats
) -> tuple[int, int] | None:
    """POS + 1 through the deletion's last base, where the selected sample may lack those bases.

    For a record with a symbolic deletion ALT (``<DEL>``, ``<DEL:...>``,
    ``<CN0>``, or ``<CNV>`` at copy number 0) whose span ends after POS
    (``_deletion_end``), when the selected sample's genotype carries the
    deletion, or may carry it: an allele is unknown (``.``), or the
    quality gate rejects the call (FILTER or FT unless ``--keep-filtered``,
    GQ below ``--min-gq``, DP 0; ``gate`` holds those settings), so any of
    its ALTs is possible (ADR-0064). Otherwise None: a deletion the
    genotype confidently does not carry, beside a symbolic or ``*`` allele
    it does carry, says nothing about these bases. A ``<CNV>``'s copy
    number is the selected sample's FORMAT ``CN``, else INFO ``CN``. POS is
    the padding base, which ``_changed_positions`` already counts.
    """
    if "<" not in cols[4]:
        # No angle-bracket ALT, so no symbolic deletion: most records.
        return None
    alts = cols[4].upper().split(",")
    deleting = [i for i, alt in enumerate(alts, 1) if _deletion_symbol(alt)]
    if _deletion_end(cols, pos, deleting) is None:
        # No deletion ALT spans past POS (no usable END or SVLEN): nothing the
        # genotype could add, so it is not read.
        return None
    fields = _sample_fields(cols, sample_idx)
    gt = fields.get("GT")
    if not gt:
        return None
    alleles = gt.replace("|", "/").split("/")
    filtered = cols[6].strip() not in _UNFILTERED or bool(_sample_filter_labels(fields))
    rejected = (filtered and not gate.kept_filtered) or _low_confidence(fields, gate.min_gq)
    if rejected or "." in alleles:
        carried = list(range(1, len(alts) + 1))
    else:
        named: set[int] = set()
        for allele in alleles:
            # An index ``int`` refuses (``²``, or past the digit limit) is
            # skipped as ``x`` is; the readable ones keep their meaning.
            index = readable_int(allele)
            if index is not None and 0 < index <= len(alts):
                named.add(index)
        carried = sorted(named)
    copy_number = fields.get("CN", _info_value(cols, "CN"))
    end = _deletion_end(cols, pos, [i for i in carried if _deletes(alts[i - 1], copy_number)])
    return None if end is None else (pos + 1, end)


def _within_spans(positions: set[int], spans: list[tuple[int, int]]) -> list[int]:
    """The ``positions`` inside any (first, last) span, both ends included."""
    ordered = sorted(spans)
    starts = [first for first, _last in ordered]
    reach: list[int] = []
    furthest = 0
    for _first, last in ordered:
        furthest = max(furthest, last)
        reach.append(furthest)
    out = []
    for pos in positions:
        i = bisect_right(starts, pos)
        if i and reach[i - 1] >= pos:
            out.append(pos)
    return out


_SINGLE_BASES = frozenset("ACGT")


def _carries_an_alt(cols: list[str], sample_idx: int) -> bool:
    """Whether the selected sample's GT names anything but REF (an ALT or ``.``)."""
    gt = _sample_fields(cols, sample_idx).get("GT", "")
    alleles = gt.replace("|", "/").split("/")
    return bool(gt) and any(allele != "0" for allele in alleles)


def _rs_id(raw: str) -> str:
    """The record's canonical rsID, or ``""`` for a missing, positional or other ID."""
    rsid = _canonical_rsid(raw)
    return rsid if is_rsid(rsid) else ""


def _listed_rsids(raw: str, alt_field: str) -> tuple[str, ...]:
    """The rsIDs an ID column lists with ``;``, where the list cannot say which ALT each names.

    That is a record of several real ALTs (``rs1;rs2`` or ``rs1;.`` on
    ``A,T``), or any record listing two different rsIDs. In order and once
    each; empty otherwise, so a single-ALT record's one rsID among other IDs
    (``COSV1;rs1``) still names it. A symbolic ALT (``<NON_REF>``, ``<*>``)
    or ``*`` is not an ALT here: a gVCF variant record ``A,<NON_REF>`` is the
    single-ALT record ``A``.
    """
    if ";" not in raw:
        return ()
    names = (_canonical_rsid(part) for part in raw.split(";"))
    listed = tuple(dict.fromkeys(n for n in names if is_rsid(n)))
    real = [a for a in alt_field.split(",") if a and not _is_symbolic(a) and a != "*"]
    if not listed or (len(listed) == 1 and len(real) <= 1):
        return ()
    return listed


def _locus_of(cols: list[str], names: dict[str, str]) -> tuple[str, int] | None:
    """A record's (normalized chromosome, POS), as its calls carry them; None: unreadable POS."""
    try:
        pos = parse_position(cols[1])
    except ValueError:
        return None
    chrom = names.get(cols[0])
    if chrom is None:
        chrom = names[cols[0]] = normalize_chromosome(cols[0])
    return chrom, pos


def split_site_component(cols: list[str], sample_idx: int) -> bool:
    """Whether a record is a split-site component (ADR-0062): plain alleles, carrying an ALT."""
    return (
        len(cols) >= 8
        and _plain_record(cols)
        and _carries_an_alt(cols, sample_idx)
        and _readable_position(cols[1])
    )


def _readable_position(text: str) -> bool:
    """Whether POS parses (``parse_position``).

    A record whose POS does not is a malformed row, counted by
    ``_parse_record``, and never part of a split site.
    """
    try:
        parse_position(text)
    except ValueError:
        return False
    return True


def decide_split_site_groups(
    site: list[tuple[Variant | None, int, list[str]]],
    sample_idx: int,
    ledger: SplitSiteLedger,
) -> list[tuple[list[tuple[Variant | None, int, list[str]]], SplitSite | None]]:
    """The decision for each group of a position's records that change overlapping bases.

    Each group (``split_site.group_records``) is decided on its own; a group decided as no
    split site gives its records' own calls, a record the rest leave out included (a no-call
    beside a disjoint call answers as a record of its own). A position whose groups give two
    or more passing ALT-carrying calls is one compound haplotype (``compound_sites``), counted
    once, whatever the encoding.
    """
    records = _site_records(site, sample_idx)
    ref = frame([r.ref for r in records]) if records is not None and len(records) > 1 else None
    if records is None or ref is None:
        return [(site, decide_split_site(site, sample_idx, ledger))]
    groups = group_records(records, ref)
    if len(groups) == 1 or (len(records) == 2 and _complementary(records[0], records[1], ref)):
        # one group, or the exact pair, which is decided first whatever bases its records
        # change (ADR-0062): one decision for the position
        return [(site, decide_split_site(site, sample_idx, ledger))]
    by_index = {index: (variant, index, cols) for variant, index, cols in site}
    if sum(1 for g in groups if any(r.passing and _carries_alt(r) for r in g)) > 1:
        ledger.compound_sites += 1
    out = []
    for g in groups:
        part = [by_index[r.index] for r in g]
        out.append((part, decide_split_site(part, sample_idx, ledger)))
    return out


def _site_records(
    site: list[tuple[Variant | None, int, list[str]]], sample_idx: int
) -> list[SiteRecord] | None:
    """The site's records as ``decide`` reads them, or None where they are no split site."""
    if len(site) == 1:
        if "," not in site[0][2][4]:
            return None
    elif frame([cols[3] for _v, _i, cols in site]) is None or (
        len({(cols[3].upper(), cols[4].upper()) for _v, _i, cols in site}) == 1
    ):
        return None
    records = []
    for variant, index, cols in site:
        fields = _sample_fields(cols, sample_idx)
        records.append(
            SiteRecord(
                index=index,
                ref=cols[3],
                alt=cols[4],
                gt=fields.get("GT", ""),
                phase_set=_site_phase_set(cols, sample_idx),
                raw_id=cols[2],
                written_id="" if _listed_rsids(cols[2], cols[4]) else _rs_id(cols[2]),
                variant=variant,
            )
        )
    return records


def decide_split_site(
    site: list[tuple[Variant | None, int, list[str]]],
    sample_idx: int,
    ledger: SplitSiteLedger,
) -> SplitSite | None:
    """The one decision for a group of a site's records (``parsers.split_site``).

    ``site`` holds each record's call (None where the quality gate rejected
    it), its record number and its columns. None when the records are no
    split site, so each gives its own call.
    """
    # Most sites are one record of one ALT, or records of one ALT field or
    # of REFs that share no frame: no split site, decided from the columns.
    records = _site_records(site, sample_idx)
    if records is None:
        return None
    first = site[0][2]
    return decide(records, normalize_chromosome(first[0]), int(first[1]), ledger)


def decide_merged_alone(
    site: list[tuple[Variant | None, int, list[str]]],
    sample_idx: int,
    ledger: SplitSiteLedger,
) -> None:
    """Decide each merged ``1/2`` record of records read one by one, as it would be alone.

    Records at one position that are no split site together (repeats of one
    ALT field, or different REFs) each give their own call; a merged record
    of two ALTs among them still gets its own per-ALT decision.
    """
    if len(site) < 2:
        return
    for record in site:
        cols = record[2]
        if record[0] is not None and _merged_in_bases(cols, sample_idx):
            decide_split_site([record], sample_idx, ledger)


def split_site_calls(
    site: list[tuple[Variant | None, int, list[str]]],
    sample_idx: int,
    stats: VcfQualityStats,
    withheld: list[SplitSiteWithheld] | None = None,
) -> list[Variant]:
    """The calls of one site's components, as the analysis reads them (2.7.1).

    For a reader that fetches records itself (``extract``'s indexed path):
    the same decision ``VcfParser`` makes with ``combine_split_sites`` set,
    counted on ``stats``. A site withheld because its records contradict
    each other is appended to ``withheld`` when given.
    """
    ledger = SplitSiteLedger(stats)
    out: list[Variant] = []
    for part, decided in decide_split_site_groups(site, sample_idx, ledger):
        if decided is None:
            decide_merged_alone(part, sample_idx, ledger)
            out.extend(variant for variant, _i, _cols in part if variant is not None)
            continue
        if withheld is not None and decided.withheld is not None:
            withheld.append(decided.withheld)
        out.extend(decided.calls)
    return out


def _position_out_of_range(text: str) -> bool:
    """Whether a numeric POS is below 1 or above ``MAX_POSITION`` (not a non-number)."""
    try:
        position = int(text)
    except ValueError:
        return False
    return not 1 <= position <= MAX_POSITION


def _merged_in_bases(cols: list[str], sample_idx: int) -> bool:
    """A record of several ALTs whose GT names two ALTs, both written in bases.

    Such a call is named per ALT (``split_site.decide``), whatever other
    ALTs the record lists: an uncalled ``<NON_REF>`` (every multi-allelic
    call of a GATK gVCF) or ``*`` takes no part. REF must be in bases too.
    """
    if "," not in cols[4]:
        return False
    ref = cols[3].upper()
    if not ref or not set(ref) <= _SINGLE_BASES:
        return False
    alts = cols[4].split(",")
    gt = _sample_fields(cols, sample_idx).get("GT", "")
    named = []
    for index in gt.replace("|", "/").split("/"):
        # A GT index is read as everywhere else (``readable_int``): digits
        # ``int`` reads keep their value, and an index it refuses names no ALT.
        number = readable_int(index)
        if number is None or not 1 <= number <= len(alts):
            return False
        named.append(alts[number - 1].upper())
    return (
        len(named) == 2
        and named[0] != named[1]
        and all(alt and set(alt) <= _SINGLE_BASES for alt in named)
    )


def _plain_record(cols: list[str]) -> bool:
    """A record whose REF and ALTs are all written in bases: no symbolic, ``*`` or ``.`` ALT.

    Single-base records and indels alike: records at one position
    whose REFs share one frame are one split site (``split_site.frame``).
    """
    ref = cols[3].upper()
    if not ref or not set(ref) <= _SINGLE_BASES:
        return False
    return all(alt and set(alt.upper()) <= _SINGLE_BASES for alt in cols[4].split(","))


def _ploidy_site(pos: int, ref: str, alt_field: str) -> int:
    """A reference record's ploidy site: where a call of it would stand (ADR-0062).

    A padded record whose every ALT trims to one base at one position is
    at that position, as its calls are (``CG>CA`` at ``P-1`` is at ``P``).
    Otherwise (an indel, ALT ``.``, a single-base REF) it is at POS.
    """
    if len(ref) == 1:
        return pos
    sites = set()
    for alt in alt_field.split(","):
        if not alt or not set(alt) <= _VCF_BASES or not set(ref) <= _VCF_BASES:
            return pos
        site, trimmed_ref, trimmed_alt = trim_allele_pair(pos, ref, alt)
        if len(trimmed_ref) != 1 or len(trimmed_alt) != 1:
            return pos
        sites.add(site)
    return sites.pop() if len(sites) == 1 else pos


def _sequence_deletion_spans(
    pos: int, ref: str, alt_field: str, alleles: list[str]
) -> list[tuple[int, int]]:
    """Inclusive deleted spans ``(first, last)`` for carried sequence deletions (``CGA>C``)."""
    alts = alt_field.split(",")
    if "." in alleles:
        carried = alts
    else:
        carried = []
        for allele in alleles:
            index = readable_int(allele)
            if index is not None and 0 < index <= len(alts):
                carried.append(alts[index - 1])
    spans: list[tuple[int, int]] = []
    ref_ok = set(ref) <= _VCF_BASES
    for alt in carried:
        if alt == _SPANNING_DELETION:
            spans.append((pos, pos + max(len(ref), 1) - 1))
            continue
        if not ref_ok or not alt or len(alt) >= len(ref) or not set(alt) <= _VCF_BASES:
            continue
        start = 0
        while start < len(alt) and ref[start] == alt[start]:
            start += 1
        end = 0
        while end < len(alt) - start and ref[-1 - end] == alt[-1 - end]:
            end += 1
        if start < len(ref) - end:
            spans.append((pos + start, pos + len(ref) - end - 1))
    return spans


def _changed_positions(pos: int, ref: str, alt_field: str, alleles: list[str]) -> list[int]:
    """The reference positions a record's genotype changes (ADR-0064).

    Each ALT the genotype carries counts, and every ALT when an allele is
    unknown (``.``). Shared padding is not a change (ADR-0047, ADR-0061):
    an equal-length ALT changes the bases that differ, a deletion the
    bases it removes after the shared ones. An insertion changes its
    anchor base: the base survives, but the allele there is not the
    reference allele. A symbolic, ``*`` or unreadable ALT changes every
    base of REF.
    """
    alts = alt_field.split(",")
    if "." in alleles:
        carried = alts
    else:
        carried = []
        for allele in alleles:
            index = readable_int(allele)
            if index is not None and 0 < index <= len(alts):
                carried.append(alts[index - 1])
    out: list[int] = []
    for alt in carried:
        if len(alt) == 1 == len(ref):
            # A single-base record: its base changes unless the ALT is it.
            if alt != ref or ref not in _VCF_BASES:
                out.append(pos)
        elif not alt or not set(alt) <= _VCF_BASES or not set(ref) <= _VCF_BASES:
            out.extend(range(pos, pos + max(len(ref), 1)))
        elif len(alt) == len(ref):
            out.extend(pos + i for i, (r, a) in enumerate(zip(ref, alt, strict=True)) if r != a)
        else:
            start = 0
            while start < min(len(ref), len(alt)) and ref[start] == alt[start]:
                start += 1
            end = 0
            while end < min(len(ref), len(alt)) - start and ref[-1 - end] == alt[-1 - end]:
                end += 1
            if start < len(ref) - end:
                out.extend(range(pos + start, pos + len(ref) - end))
            else:
                out.append(trim_allele_pair(pos, ref, alt)[0])
    return out


_FAST_SINGLE_BASES = frozenset("ACGTacgt")
_FAST_REF_BLOCK_ALTS = frozenset({"<NON_REF>", "<*>", "."})
_FAST_BIALLELIC_NONREF_GTS = frozenset({"0/1", "1/0", "0|1", "1|0", "1/1", "1|1", "1"})
_FAST_HOM_REF_GTS = frozenset({"0/0", "0|0", "0"})

# FORMAT string -> (gt_idx, ft_idx, gq_idx, dp_idx, ps_idx), each -1 when absent;
# None if any of those five keys repeats in the FORMAT string.
_FORMAT_LAYOUT: dict[str, tuple[int, int, int, int, int] | None] = {}
_FORMAT_LAYOUT_MAX = 1024

# Raw chromosome string -> (normalized_chrom, is_par, numeric_code).
_CHROM_META: dict[str, tuple[str, bool, str | None]] = {}
_CHROM_META_MAX = 4096


def _format_layout(fmt: str) -> tuple[int, int, int, int, int] | None:
    """Column indices of GT, FT, GQ, DP, PS within ``fmt``, or None on duplicate keys."""
    if fmt in _FORMAT_LAYOUT:
        return _FORMAT_LAYOUT[fmt]
    gt_i = ft_i = gq_i = dp_i = ps_i = -1
    dup = False
    for i, key in enumerate(fmt.split(":")):
        if key == "GT":
            if gt_i >= 0:
                dup = True
            gt_i = i
        elif key == "FT":
            if ft_i >= 0:
                dup = True
            ft_i = i
        elif key == "GQ":
            if gq_i >= 0:
                dup = True
            gq_i = i
        elif key == "DP":
            if dp_i >= 0:
                dup = True
            dp_i = i
        elif key == "PS":
            if ps_i >= 0:
                dup = True
            ps_i = i
    layout: tuple[int, int, int, int, int] | None = None if dup else (gt_i, ft_i, gq_i, dp_i, ps_i)
    if len(_FORMAT_LAYOUT) < _FORMAT_LAYOUT_MAX:
        _FORMAT_LAYOUT[fmt] = layout
    return layout


_MAX_VCF_PS = 2**31 - 1


def _parse_ps_raw(raw: str | None) -> int | None:
    """Parse an explicit 32-bit VCF FORMAT ``PS`` integer; None for missing or invalid."""
    if not raw or raw == ".":
        return None
    if raw.isascii() and raw.isdigit():
        try:
            val = int(raw)
        except ValueError:
            return None
        return val if 0 <= val <= _MAX_VCF_PS else None
    return None


def _sample_ps(cols: list[str], sample_idx: int) -> tuple[int | None, bool]:
    """Extract ``(phase_set, ambiguous)`` from the chosen sample's FORMAT ``PS`` entries.

    A single missing/absent ``PS`` returns ``(None, False)``. An out-of-range
    or non-integer ``PS``, or duplicate ``PS`` keys in FORMAT whose values
    disagree (e.g. ``GT:PS:PS`` with ``0|1:7:8``), returns ``(None, True)`` so
    callers clear ambiguous phase instead of letting dictionary overwrite pick
    one arbitrary value.
    """
    if sample_idx < 0 or len(cols) < 10 or sample_idx + 9 >= len(cols):
        return None, False
    keys = _FORMAT_KEYS.get(cols[8])
    if keys is None:
        keys = tuple(cols[8].split(":"))
        if len(_FORMAT_KEYS) < _FORMAT_KEYS_MAX:
            _FORMAT_KEYS[cols[8]] = keys
    ps_indices = [i for i, k in enumerate(keys) if k == "PS"]
    if not ps_indices:
        return None, False
    svals = cols[9 + sample_idx].split(":")
    n_svals = len(svals)
    parsed_vals: set[int] = set()
    saw_missing = False
    for idx in ps_indices:
        raw = svals[idx] if idx < n_svals else "."
        if not raw or raw == ".":
            saw_missing = True
            continue
        val = _parse_ps_raw(raw)
        if val is None:
            return None, True
        parsed_vals.add(val)
    if len(parsed_vals) > 1 or (parsed_vals and saw_missing):
        return None, True
    if not parsed_vals:
        return None, False
    return next(iter(parsed_vals)), False


def _site_phase_set(cols: list[str], sample_idx: int) -> str:
    """Split-site phase-set token: integer string, ``'.'`` if absent, or ``''`` if ambiguous."""
    ps_val, ambiguous = _sample_ps(cols, sample_idx)
    if ambiguous:
        return ""
    return "." if ps_val is None else str(ps_val)


def _parse_int_raw(raw: str) -> int | None:
    """Parse a numeric FORMAT/INFO token as int; long/non-ASCII tokens use finite float."""
    if not raw or raw == ".":
        return None
    if len(raw) <= 18 and raw.isascii() and raw.isdigit():
        return int(raw)
    try:
        value = float(raw)
    except ValueError:
        return None
    return int(value) if math.isfinite(value) else None


def _chrom_meta(chrom: str) -> tuple[str, bool, str | None]:
    """Cached ``(normalize_chromosome, is_par_code, numeric_chromosome_code)``."""
    meta = _CHROM_META.get(chrom)
    if meta is None:
        meta = (normalize_chromosome(chrom), is_par_code(chrom), numeric_chromosome_code(chrom))
        if len(_CHROM_META) < _CHROM_META_MAX:
            _CHROM_META[chrom] = meta
    return meta


def _parse_record(
    cols: list[str],
    line: str,
    sample_idx: int,
    stats: VcfQualityStats,
    *,
    want_state: bool = False,
    parsed_pos: int | None = None,
) -> tuple[Variant | None, LocusState | None]:
    """Parse one data row: the ``Variant`` it yields and what it says about its span.

    The Variant is ``None`` for: malformed rows, rows the caller filtered
    (FILTER, or the sample's FORMAT/FT, not ``PASS`` / ``.``, unless
    ``stats.kept_filtered``; ADR-0060),
    reference-only rows (ALT='.'), symbolic-allele rows (``<NON_REF>``,
    ``<DEL>``, ``<*>``, ``*``, etc.), rows without a genotype, and
    homozygous-reference calls (the user carries only REF — no actionable
    variant). A call below the GQ floor, or with DP 0, is returned as a
    no-call. QUAL is not consulted.

    The state is ``(CALLED | REFERENCE | NO_CALL, reason)``, or None when
    the row says nothing about the sample (malformed, no genotype). A
    reference block or hom-ref call below the GQ floor (or DP 0) is a
    no-call, by the same rule as a variant call. Reference
    blocks and other rows that cannot yield a call are only classified
    when ``want_state`` (they cover a watched position): a gVCF has
    millions of them.
    """
    n_cols = len(cols)
    if n_cols < 8:
        logger.warning("Malformed VCF line (fewer than 8 columns): %s", line[:80])
        stats.malformed_rows += 1
        return None, None
    chrom = cols[0]
    pos_str = cols[1]
    rsid = cols[2]
    ref = cols[3]
    alt = cols[4]
    filt = cols[6]
    if filt not in _UNFILTERED:
        filt = filt.strip()

    # Fast path for the overwhelming majority of real VCF calls: single-base
    # biallelic SNV with a standard FORMAT layout and common diploid/haploid GT.
    if (
        alt in _FAST_SINGLE_BASES
        and alt != ref
        and ref != NO_CALL_MARKER
        and sample_idx >= 0
        and sample_idx + 9 < n_cols
    ):
        layout = _format_layout(cols[8])
        if layout is not None:
            gt_i, ft_i, gq_i, dp_i, ps_i = layout
            svals = cols[9 + sample_idx].split(":")
            n_svals = len(svals)
            gt_field = svals[gt_i] if 0 <= gt_i < n_svals else None
            if gt_field in _FAST_BIALLELIC_NONREF_GTS:
                stats.genotype_records += 1
                stats.non_reference_calls += 1
                ft_raw = svals[ft_i] if 0 <= ft_i < n_svals else "."
                ft_stripped = ft_raw if ft_raw in _UNFILTERED else ft_raw.strip()
                sample_labels = (
                    []
                    if ft_stripped in _UNFILTERED
                    else list(
                        dict.fromkeys(
                            label for label in ft_stripped.split(";") if label and label != "PASS"
                        )
                    )
                )
                if filt not in _UNFILTERED or sample_labels:
                    site_labels = (
                        [label for label in filt.split(";") if label]
                        if filt not in _UNFILTERED
                        else []
                    )
                    stats.filtered_rows += 1
                    stats.filtered_by_label.update(site_labels)
                    stats.filtered_by_label.update(
                        code for code in sample_labels if code not in site_labels
                    )
                    if not stats.kept_filtered:
                        return None, (NO_CALL, REASON_FILTERED)
                if parsed_pos is not None:
                    position = parsed_pos
                else:
                    try:
                        position = int(pos_str)
                    except ValueError:
                        logger.warning("Invalid VCF position %r", pos_str)
                        stats.malformed_rows += 1
                        return None, None
                gq = _parse_int_raw(svals[gq_i]) if 0 <= gq_i < n_svals else None
                dp = _parse_int_raw(svals[dp_i]) if 0 <= dp_i < n_svals else None
                low = (gq is not None and gq < stats.min_gq) or dp == 0
                if low:
                    stats.low_quality_calls += 1
                    fa1 = fa2 = NO_CALL_MARKER
                    fstate: LocusState = (NO_CALL, REASON_LOW_GQ_CALL)
                    haploid = False
                    phased = False
                    phase_set: int | None = None
                else:
                    fstate = (CALLED, "")
                    if gt_field in ("0/1", "0|1"):
                        fa1, fa2, haploid = ref, alt, False
                    elif gt_field in ("1/0", "1|0"):
                        fa1, fa2, haploid = alt, ref, False
                    elif gt_field in ("1/1", "1|1"):
                        fa1, fa2, haploid = alt, alt, False
                    else:
                        fa1, fa2, haploid = alt, alt, True
                    if "|" in gt_field:
                        raw_ps = svals[ps_i] if 0 <= ps_i < n_svals else ""
                        if raw_ps and raw_ps != ".":
                            phase_set = _parse_ps_raw(raw_ps)
                            phased = phase_set is not None
                        else:
                            phase_set = None
                            phased = True
                    else:
                        phased = False
                        phase_set = None
                norm_chrom, par_flag, num_code = _chrom_meta(chrom)
                if rsid == "." or not rsid:
                    canon_rsid = ""
                    listed: tuple[str, ...] = ()
                    vendor_tokens: tuple[str, ...] = ()
                else:
                    canon_rsid = _canonical_rsid(rsid)
                    listed = _listed_rsids(rsid, alt)
                    vendor_tokens = _exact_vendor_tokens(rsid)
                variant = Variant(
                    rsid=canon_rsid,
                    chromosome=norm_chrom,
                    position=position,
                    allele1=fa1,
                    allele2=fa2,
                    ref=ref,
                    ref_from_input=True,
                    haploid=haploid,
                    par=par_flag,
                    chromosome_as_read=num_code,
                    input_alt=alt,
                    phased=phased,
                    phase_set=phase_set,
                )
                variant.star_half = False
                variant.info_typed = _info_is_typed(cols[7])
                variant.listed_rsids = listed
                variant.source_id_tokens = vendor_tokens
                return variant, fstate
            if gt_field in _FAST_HOM_REF_GTS:
                stats.genotype_records += 1
                stats.hom_ref_calls += 1
                ft_raw = svals[ft_i] if 0 <= ft_i < n_svals else "."
                ft_stripped = ft_raw if ft_raw in _UNFILTERED else ft_raw.strip()
                sample_labels = (
                    []
                    if ft_stripped in _UNFILTERED
                    else list(
                        dict.fromkeys(
                            label for label in ft_stripped.split(";") if label and label != "PASS"
                        )
                    )
                )
                if filt not in _UNFILTERED or sample_labels:
                    site_labels = (
                        [label for label in filt.split(";") if label]
                        if filt not in _UNFILTERED
                        else []
                    )
                    stats.filtered_rows += 1
                    stats.filtered_by_label.update(site_labels)
                    stats.filtered_by_label.update(
                        code for code in sample_labels if code not in site_labels
                    )
                    if not stats.kept_filtered:
                        return None, (NO_CALL, REASON_FILTERED)
                if parsed_pos is None:
                    try:
                        int(pos_str)
                    except ValueError:
                        logger.warning("Invalid VCF position %r", pos_str)
                        stats.malformed_rows += 1
                        return None, None
                gq = _parse_int_raw(svals[gq_i]) if 0 <= gq_i < n_svals else None
                dp = _parse_int_raw(svals[dp_i]) if 0 <= dp_i < n_svals else None
                low = (gq is not None and gq < stats.min_gq) or dp == 0
                return None, ((NO_CALL, REASON_LOW_GQ_BLOCK) if low else (REFERENCE, ""))

    kind = None if alt in _FAST_SINGLE_BASES else _structural_kind(alt)
    if kind is not None:
        stats.symbolic_rows += 1
        stats.symbolic_kinds[kind] += 1

    fields = _sample_fields(cols, sample_idx)
    gt = _gt_indices(fields)
    alts = [] if alt in (".", "") else ([alt] if alt in _FAST_SINGLE_BASES else alt.split(","))
    shape = _gt_shape(fields["GT"], gt, len(alts)) if gt is not None else None
    if gt is not None and (
        shape.valid
        if shape is not None
        else all(
            i == "." or ((n := readable_int(i)) is not None and 0 <= n <= len(alts)) for i in gt
        )
    ):
        stats.genotype_records += 1
        if (shape.hom_ref if shape is not None else all(i == "0" for i in gt)) and kind is None:
            stats.hom_ref_calls += 1
        elif shape.names_alt if shape is not None else any(i not in ("0", ".") for i in gt):
            stats.non_reference_calls += 1

    site_labels = [label for label in filt.split(";") if label] if filt not in _UNFILTERED else []
    sample_labels = _sample_filter_labels(fields)
    if filt not in _UNFILTERED or sample_labels:
        # The site's FILTER and the selected sample's FT are one gate
        # (ADR-0060): the record is counted once, under every label.
        stats.filtered_rows += 1
        stats.filtered_by_label.update(site_labels)
        stats.filtered_by_label.update(code for code in sample_labels if code not in site_labels)
        if not stats.kept_filtered:
            return None, (NO_CALL, REASON_FILTERED)

    if parsed_pos is not None:
        position = parsed_pos
    else:
        try:
            position = int(pos_str)
        except ValueError:
            logger.warning("Invalid VCF position %r", pos_str)
            stats.malformed_rows += 1
            return None, None

    if not want_state and _cannot_yield_call(alt) and not _reference_half_call(alt, gt, cols):
        # Reference block, reference-only row or SV: no Variant, and no
        # one is asking what it says. A reference-only row (ALT '.')
        # whose GT names an ALT is counted (ADR-0047).
        if alt in (".", ""):
            _count_alt_less_call(gt, stats)
        return None, None
    if kind is not None:
        return None, (NO_CALL, REASON_SYMBOLIC)
    if gt is None:
        # Sites-only file, no sample columns, or no GT in FORMAT; or a GT
        # that is neither haploid nor diploid.
        if "GT" in fields:
            stats.unusable_genotype_calls += 1
        else:
            stats.no_genotype_rows += 1
        return None, None
    if shape.hom_ref if shape is not None else all(i == "0" for i in gt):
        # Homozygous reference: symbolic reference blocks (<NON_REF>, <*>) and
        # ALT=. rows with END= must pass the fail-closed block bound & quality
        # gates (ADR-0075); malformed/inverted END= fails closed, never falling
        # through to the non-block gate.
        if _symbolic_ref_block_alts(alt) or (alt == "." and _info_end_text(cols) is not None):
            if _gvcf_block_end(cols, alt, position) is None:
                return None, (NO_CALL, REASON_LOW_GQ_BLOCK)
            low = _block_low_confidence(
                fields, stats.min_gq, cols[7], alt, fields.get("GT") == "0"
            )
        else:
            low = _low_confidence(fields, stats.min_gq)
        return None, ((NO_CALL, REASON_LOW_GQ_BLOCK) if low else (REFERENCE, ""))
    low = _low_confidence(fields, stats.min_gq)

    symbolic = _alt_symbolic(alt)
    star_half = False
    if shape is not None:
        named = [alts[n - 1] for n in shape.alt_numbers]
        stars = named.count(_SPANNING_DELETION)
        points_symbolic = any(symbolic[n - 1] for n in shape.alt_numbers)
    else:
        stars = sum(1 for i in gt if _points_at(i, alts, _SPANNING_DELETION))
        points_symbolic = any(_points_at(i, alts) for i in gt)
    if stars:
        # a haplotype is the deletion allele '*': counted and listed so the
        # report can say so (ADR-0047). The star allele itself is not
        # assessed.
        stats.spanning_deletion_calls += 1
        stats.spanning_deletion_sites.append(f"{chrom}:{position} {ref}>{alt} {fields['GT']}")
        if stars == 1 and any(_names_real_alt(i, alts) for i in gt):
            # A real ALT beside '*' (1/2 on A,*): the real ALT is kept as a
            # half call, as the split form ``1/.`` plus ``./1`` gives it.
            # The deleted haplotype is unknown, never REF.
            fields = {**fields, "GT": _star_as_no_call(fields["GT"], alts)}
            gt = ["." if _points_at(i, alts, _SPANNING_DELETION) else i for i in gt]
            stars = 0
            points_symbolic = False
            star_half = True
    if points_symbolic:
        if not stars and not all(symbolic):
            # ADR-0047: a call on a symbolic ALT (0/2 on A,<NON_REF>) of a
            # record that also has a real ALT. Structural-variant records
            # are counted as symbolic rows above; a reference block
            # (<NON_REF> or <*> alone) is not checked (ADR-0047).
            stats.symbolic_allele_calls += 1
        reason = REASON_SPANNING_DELETION if stars else REASON_SYMBOLIC
        return None, (NO_CALL, reason)
    if not alts or all(symbolic):
        # Reference-only or symbolic-only record (gVCF block, SV) with a
        # genotype that is not hom-ref. Nothing to annotate.
        if all(i == "." for i in gt):
            return None, (NO_CALL, REASON_CALLER_NO_CALL)
        if not _reference_half_call(alt, gt, cols):
            if not alts:
                _count_alt_less_call(gt, stats)
            return None, None
        # A single-position reference-only record with one allele called
        # (``0/.``): a half call of REF, as on a record with an ALT (2.5.2).

    a1, a2 = _resolve_genotype(fields, ref, alts)
    if a1 is None or a2 is None:
        # a GT index that names no allele of this record.
        stats.unusable_genotype_calls += 1
        return None, None
    state: LocusState = (CALLED, "")
    half = (a1 == NO_CALL_MARKER) != (a2 == NO_CALL_MARKER)
    if NO_CALL_MARKER in (a1, a2) and not half:
        state = (NO_CALL, REASON_CALLER_NO_CALL)
    elif low:
        # the caller's own genotype quality says this call is not
        # trustworthy. Report it as a no-call, not as the genotype.
        stats.low_quality_calls += 1
        a1 = a2 = NO_CALL_MARKER
        star_half = False
        state = (NO_CALL, REASON_LOW_GQ_CALL)
    elif half:
        # ADR-0047 / ADR-0076: one allele called, the other missing (./1) or a
        # spanning deletion's '*' (star_half). Spanning deletions are already
        # counted in ``spanning_deletion_calls`` and not double-counted here.
        if not star_half:
            stats.half_calls += 1
        state = (NO_CALL, REASON_SPANNING_DELETION if star_half else REASON_CALLER_NO_CALL)

    # A one-index GT (``1`` on a male X, Y or MT): the file declares one
    # copy. ``_resolve_genotype`` doubles it for matching (ADR-0050).
    gt_field = fields.get("GT", "")
    haploid = "/" not in gt_field and "|" not in gt_field and NO_CALL_MARKER not in (a1, a2)
    raw_phased = "|" in gt_field and not haploid and (NO_CALL_MARKER not in (a1, a2) or star_half)
    if raw_phased:
        phase_set, ps_ambiguous = _sample_ps(cols, sample_idx)
        phased = not ps_ambiguous
    else:
        phased = False
        phase_set = None
    norm_chrom, par_flag, num_code = _chrom_meta(chrom)
    variant = Variant(
        rsid="" if rsid == "." or not rsid else _canonical_rsid(rsid),
        chromosome=norm_chrom,
        position=position,
        allele1=a1,
        allele2=a2,
        # build is overridden by the pipeline (ADR-0021); leave default.
        ref=ref,
        ref_from_input=True,
        haploid=haploid,
        par=par_flag,
        chromosome_as_read=num_code,
        input_alt=alt,
        phased=phased,
        phase_set=phase_set,
    )
    variant.star_half = star_half
    variant.info_typed = _info_is_typed(cols[7])
    variant.listed_rsids = () if rsid == "." or not rsid else _listed_rsids(rsid, alt)
    variant.source_id_tokens = () if rsid == "." or not rsid else _exact_vendor_tokens(rsid)
    return variant, state


def _reference_half_call(alt: str, gt: list[str] | None, cols: list[str]) -> bool:
    """A reference-only record (ALT ``.``, no ``END``) whose GT is ``0/.`` or ``.|0``."""
    return (
        alt in (".", "")
        and gt is not None
        and sorted(gt) == [".", "0"]
        and _info_end_text(cols) is None
    )


def _sorted_has_pos(positions: array[int], pos: int) -> bool:
    idx = bisect_left(positions, pos)
    return idx < len(positions) and positions[idx] == pos


def _record_hom_ref_alleles(
    cols: list[str],
    parsed_pos: int | None,
    out: set[tuple[str, int, str, str]],
    chrom_names: dict[str, str],
    watch_loci: Mapping[str, array[int]],
) -> None:
    """Record normalized ``(chrom, pos, ref, alt)`` for watched passing hom-ref real-ALT rows."""
    pos = parsed_pos if parsed_pos is not None else readable_int(cols[1])
    if pos is None or pos < 1:
        return
    ref = cols[3].upper()
    if not ref or ref == ".":
        return
    chrom = chrom_names.get(cols[0])
    if chrom is None:
        chrom = chrom_names[cols[0]] = _chrom_meta(cols[0])[0]
    watch_pos = watch_loci.get(chrom)
    if watch_pos is None:
        return
    alt_field = cols[4]
    if len(ref) == 1 and alt_field in _FAST_SINGLE_BASES:
        if _sorted_has_pos(watch_pos, pos):
            out.add((chrom, pos, ref, alt_field))
        return
    for raw_alt in alt_field.split(","):
        alt_u = raw_alt.upper()
        if (
            not alt_u
            or alt_u in (".", _SPANNING_DELETION)
            or "<" in alt_u
            or ">" in alt_u
            or "[" in alt_u
            or "]" in alt_u
        ):
            continue
        tpos, tref, talt = trim_allele_pair(pos, ref, alt_u)
        if _sorted_has_pos(watch_pos, tpos):
            out.add((chrom, tpos, tref, talt))


def _count_alt_less_call(gt: list[str] | None, stats: VcfQualityStats) -> None:
    """Count a call on a reference-only record (ALT '.') whose GT names an ALT."""
    if gt is not None and any(i not in ("0", ".") for i in gt):
        stats.unusable_genotype_calls += 1


def _gt_indices(fields: dict[str, str]) -> list[str] | None:
    """The GT field's allele indices (haploid calls doubled), or None."""
    gt = fields.get("GT")
    if gt is None:
        return None
    parts = gt.split("|") if "|" in gt else gt.split("/")
    if len(parts) == 1:
        parts = [parts[0], parts[0]]
    return parts if len(parts) == 2 else None


class _GtShape(NamedTuple):
    """What a call's GT indices say, for one GT string and ALT count."""

    valid: bool  # every index is "." or names REF or an ALT
    hom_ref: bool  # every index is "0"
    names_alt: bool  # an index other than "0" and "."
    alt_numbers: tuple[int, ...]  # the indices that name an ALT (1 to the ALT count), in order


# A file has a few dozen distinct GT strings; the bound keeps one that writes a new GT on every
# line from growing the cache.
_GT_SHAPES: dict[tuple[str, int], _GtShape] = {}
_GT_SHAPES_MAX = 4096


def _gt_shape(gt_field: str, gt: list[str], n_alts: int) -> _GtShape | None:
    """The GT checks of ``_parse_record``, kept per (GT string, ALT count).

    None when ``int`` refuses an index: a non-ASCII digit (``²``, which
    ``str.isdigit`` accepts) or one longer than Python's digit limit. Such
    a record keeps the per-record checks, which convert only the indices
    they reach, so its early returns and its errors stay where they were.
    """
    key = (gt_field, n_alts)
    shape = _GT_SHAPES.get(key)
    if shape is None:
        if not gt_field.isascii():
            return None
        try:
            shape = _GtShape(
                all(i == "." or (i.isdigit() and int(i) <= n_alts) for i in gt),
                all(i == "0" for i in gt),
                any(i not in ("0", ".") for i in gt),
                tuple(int(i) for i in gt if i.isdigit() and 1 <= int(i) <= n_alts),
            )
        except ValueError:
            return None
        if len(_GT_SHAPES) < _GT_SHAPES_MAX:
            _GT_SHAPES[key] = shape
    return shape


def _points_at(gt_index: str, alts: list[str], allele: str | None = None) -> bool:
    """True when a GT index names ``allele`` among the ALTs, or any symbolic ALT."""
    index = readable_int(gt_index)
    if index is None or not 1 <= index <= len(alts):
        return False
    named = alts[index - 1]
    return named == allele if allele is not None else _is_symbolic(named)


def _names_real_alt(gt_index: str, alts: list[str]) -> bool:
    """True when a GT index names an ALT with a sequence (not symbolic, not ``*``)."""
    return (
        gt_index.isascii()
        and (index := readable_int(gt_index)) is not None
        and 1 <= index <= len(alts)
        and not _is_symbolic(alts[index - 1])
    )


def _star_as_no_call(gt_field: str, alts: list[str]) -> str:
    """The GT with its ``*`` index written as a missing allele, phasing kept."""
    sep = "|" if "|" in gt_field else "/"
    return sep.join(
        "." if _points_at(i, alts, _SPANNING_DELETION) else i for i in gt_field.split(sep)
    )


def _info_end(cols: list[str]) -> int | None:
    """The INFO ``END`` of a record (gVCF reference blocks), or None."""
    text = _info_end_text(cols)
    if text is None:
        return None
    try:
        return int(text)
    except ValueError:
        return None


def _info_end_text(cols: list[str]) -> str | None:
    """The INFO ``END`` value as written, or None when INFO has no ``END``.

    Returns ``""`` (malformed sentinel) for bare ``END`` (flag without ``=``)
    or duplicate ``END`` tags (e.g. ``END=110;END=abc``) so block parsing fails
    closed rather than ignoring malformed tags.
    """
    if len(cols) < 8:
        return None
    info = cols[7]
    if info == "." or not info or "END" not in info:
        return None
    if info.startswith("END=") and ";" not in info:
        return info[4:]
    found: str | None = None
    for token in info.split(";"):
        if token == "END":
            return ""
        if token.startswith("END="):
            if found is not None:
                return ""
            found = token[4:]
    return found


def _row_stop(cols: list[str], start: int) -> int:
    """Reference-block or symbolic-deletion END, otherwise the end of the explicit REF.

    A symbolic deletion's END is held whichever sample carries it; the
    positions after its REF count only for a sample that carries it or may
    carry it (``_deletion_span_for``).
    """
    if _reference_block_alts(cols[4]):
        end_text = _info_end_text(cols)
        if end_text is not None:
            end = _gvcf_block_end(cols, cols[4], start)
            return end if end is not None else start - 1
        end = _gvcf_block_end(cols, cols[4], start)
    elif _has_deletion_symbol(cols[4]):
        alts = cols[4].upper().split(",")
        end = _deletion_end(
            cols, start, [i for i, alt in enumerate(alts, 1) if _deletion_symbol(alt)]
        )
    else:
        end = None
    return end if end is not None else start + max(len(cols[3]), 1) - 1


def _deletion_symbol(alt: str) -> bool:
    """Whether an upper-cased ALT may delete bases: ``<DEL>``, ``<DEL:...>``, ``<CN0>``, ``<CNV>``.

    A ``<CNV>`` deletes them only at copy number 0 (``_deletes``).
    """
    return alt in ("<DEL>", "<CN0>", "<CNV>") or alt.startswith("<DEL:")


def _deletes(alt: str, copy_number: str | None) -> bool:
    """Whether an upper-cased ALT deletes the bases it spans, given the copy number."""
    if alt == "<CNV>":
        return copy_number is not None and copy_number.strip() == "0"
    return _deletion_symbol(alt)


@lru_cache(maxsize=1024)
def _has_deletion_symbol(alt_field: str) -> bool:
    """Whether a record's ALTs include a symbolic deletion (``_deletion_symbol``)."""
    return any(_deletion_symbol(a) for a in alt_field.upper().split(","))


def _deletion_end(cols: list[str], pos: int, alleles: Sequence[int]) -> int | None:
    """The last base the deletion ALTs ``alleles`` (1-based) span, if after POS.

    Takes the conservative maximum across numeric INFO ``END`` values and POS
    plus the longest absolute ``SVLEN`` among ``alleles`` (``SVLEN`` holds one
    value per ALT). None without either, or for no ALT.
    """
    if not alleles or len(cols) < 8:
        return None
    ends: list[int] = []
    for token in cols[7].split(";"):
        if token.startswith("END="):
            val = _plain_int(token[4:])
            if val is not None:
                ends.append(val)
        elif token.startswith("SVLEN="):
            lengths = token[6:].split(",")
            for i in alleles:
                text = lengths[i - 1].strip() if i <= len(lengths) else ""
                length = _plain_int(text)
                if length is not None:
                    ends.append(pos + abs(length))
    end = max(ends) if ends else None
    return end if end is not None and end > pos else None


def _plain_int(text: str) -> int | None:
    """``text`` as an integer when it is ASCII digits after one optional sign, else None.

    ``str.isdigit`` alone accepts digits ``int`` refuses (``²``) or reads
    (``٣``), and a value past Python's digit limit raises: neither is a
    length a VCF writes.
    """
    digits = text[1:] if text[:1] in ("+", "-") else text
    if not (digits.isascii() and digits.isdigit()):
        return None
    try:
        return int(text)
    except ValueError:
        return None


def _info_is_typed(info: str) -> bool:
    """True when VCF INFO carries exact flag ``TYPED`` or ``TYPED_ONLY`` (ADR-0076)."""
    if "TYPED" not in info:
        return False
    return any(token in ("TYPED", "TYPED_ONLY") for token in info.split(";"))


def _info_value(cols: list[str], key: str) -> str | None:
    """The value of INFO ``key`` (``KEY=value``), or None."""
    if len(cols) < 8:
        return None
    prefix = key + "="
    for item in cols[7].split(";"):
        if item.startswith(prefix):
            return item[len(prefix) :]
    return None


def _is_reference_block(cols: list[str], sample_idx: int) -> bool:
    """Canonical hom-ref gVCF reference-block classifier (ADR-0075)."""
    if len(cols) < 8 or not _reference_block_alts(cols[4]):
        return False
    try:
        pos = int(cols[1])
    except ValueError:
        return False
    if not _is_gvcf_ref_block(cols, cols[4], pos):
        return False
    gt = _gt_indices(_sample_fields(cols, sample_idx))
    return gt is not None and all(i == "0" for i in gt)


_NOTHING: list[tuple[list[str], list[Locus]]] = []  # shared; never mutated


class _LocusWatcher:
    """Find the records covering watched positions at low per-row cost.

    In a position-sorted file the records covering a watched position P all
    start at or before P. The watcher holds the rows that can still cover
    the current position: the rows sharing the latest start, plus earlier
    records whose REF or reference-block END still reaches it. Reference
    blocks can overlap later records; each covering observation is held
    until its span expires. Expired rows are released at each new start.
    Matching held rows to watched positions is deferred until the stream
    moves past those positions. A file that is not
    sorted (a position goes backwards, or a chromosome comes back) switches
    to checking every row's span against every watched position.
    """

    def __init__(self, loci: dict[str, list[int]]) -> None:
        self._loci = loci
        self._names: dict[str, str] = {}
        self._seen: set[str] = set()
        self._raw_chrom: str | None = None
        self._chrom = ""
        self._positions: list[int] = []
        self._idx = 0
        self._held: list[tuple[list[str], int]] = []
        self._last_start = 0
        self._sorted = True
        # Record numbers of the held rows (by ``id``), and of the row fed last.
        self._numbers: dict[int, int] = {}
        # The numbers of rows this feed released, until the next feed.
        self._released: dict[int, int] = {}
        self._fed: tuple[int, int] = (0, -1)

    def record_number(self, row: list[str]) -> int:
        """The record number ``feed`` was given with ``row`` (-1 when unknown)."""
        if self._fed[0] == id(row):
            return self._fed[1]
        return self._numbers.get(id(row), self._released.get(id(row), -1))

    def feed(self, cols: list[str], number: int = -1) -> list[tuple[list[str], list[Locus]]]:
        """Rows (this one or earlier) that cover watched positions, with those positions.

        ``number`` is the row's record number (``record_number``).
        """
        self._fed = (id(cols), number)
        self._released = {}
        if len(cols) < 8:
            return _NOTHING
        out = _NOTHING
        if cols[0] != self._raw_chrom:
            out = self.finish()
            self._enter(cols[0])
        positions = self._positions
        if not positions:
            return out
        try:
            start = int(cols[1])
        except ValueError:
            return out
        if (
            self._sorted
            and start > self._last_start
            and (self._idx >= len(positions) or positions[self._idx] >= start)
        ):
            # The common row: nothing watched lies behind it.
            self._new_start(cols, start)
            return out
        out = list(out)
        if self._sorted and start < self._last_start:
            self._sorted = False
            out += self._advance(None)
        if not self._sorted:
            stop = _row_stop(cols, start)
            lo, hi = bisect_left(positions, start), bisect_right(positions, stop)
            if lo < hi:
                out.append((cols, [(self._chrom, pos) for pos in positions[lo:hi]]))
            return out
        if start > self._last_start:
            out += self._advance(start)
            self._new_start(cols, start)
        else:
            self._held.append((cols, start))
            self._numbers[id(cols)] = self._fed[1]
        return out

    def finish(self) -> list[tuple[list[str], list[Locus]]]:
        """Resolve the watched positions left on the current chromosome."""
        if not self._sorted or self._idx >= len(self._positions):
            return _NOTHING
        return self._advance(None)

    def _new_start(self, cols: list[str], start: int) -> None:
        """Let go of held rows that cannot reach ``start``; hold ``cols`` if it can matter.

        Every watched position before ``start`` is already matched, so a row
        that ends before the next watched position can never cover one, and
        is not held. Most rows of a file are such rows, with nothing held.
        """
        if self._held:
            self._release_before(start)
        positions = self._positions
        if self._idx < len(positions) and _row_stop(cols, start) >= positions[self._idx]:
            self._held.append((cols, start))
            self._numbers[id(cols)] = self._fed[1]
        self._last_start = start

    def _release_before(self, start: int) -> None:
        """Let go of held rows whose REF or reference-block END ends before ``start``."""
        held = self._held
        kept = [h for h in held if _row_stop(h[0], h[1]) >= start]
        if len(kept) != len(held):
            live = {id(h[0]) for h in kept}
            numbers, self._numbers = self._numbers, {}
            for k, v in numbers.items():
                # A row ``_advance`` just returned is read after this feed.
                (self._numbers if k in live else self._released)[k] = v
            self._held = kept

    def _enter(self, raw_chrom: str) -> None:
        chrom = self._names.get(raw_chrom)
        if chrom is None:
            chrom = self._names[raw_chrom] = normalize_chromosome(raw_chrom)
        if chrom in self._seen:
            self._sorted = False
        self._seen.add(chrom)
        self._raw_chrom = raw_chrom
        self._chrom = chrom
        self._positions = self._loci.get(chrom, [])
        self._idx = 0
        self._held = []
        self._released.update(self._numbers)
        self._numbers = {}
        self._last_start = 0

    def _advance(self, upto: int | None) -> list[tuple[list[str], list[Locus]]]:
        """Match watched positions before ``upto`` (all, if None) to the held rows."""
        covering: dict[int, tuple[list[str], list[Locus]]] = {}
        positions = self._positions
        while self._idx < len(positions) and (upto is None or positions[self._idx] < upto):
            pos = positions[self._idx]
            self._idx += 1
            for row, row_start in self._held:
                if row_start <= pos <= _row_stop(row, row_start):
                    covering.setdefault(id(row), (row, []))[1].append((self._chrom, pos))
        return list(covering.values())


def _extract_id_tokens(raw: str) -> tuple[str, ...]:
    """Normalized ID tokens from a VCF ID column for ``extract`` matching.

    Genuine ASCII ``rs<digits>`` tokens are canonicalized to lowercase; other
    non-empty, non-``.`` tokens (vendor/external IDs such as ``VG01S1234`` or
    ``RSPO1``) preserve exact case. Deduplicated in file order.
    """
    if not raw or raw == ".":
        return ()
    if ";" not in raw:
        part = raw.strip()
        if not part or part == ".":
            return ()
        return (normalize_rsid(part),)
    out: list[str] = []
    seen: set[str] = set()
    for raw_part in raw.split(";"):
        part = raw_part.strip()
        if not part or part == ".":
            continue
        token = normalize_rsid(part)
        if token not in seen:
            seen.add(token)
            out.append(token)
    return tuple(out)


def _exact_vendor_tokens(raw: str) -> tuple[str, ...]:
    """Exact non-rsID tokens written in a VCF ID column, for ``extract`` matching only."""
    if not raw or raw == ".":
        return ()
    if ";" not in raw:
        part = raw.strip()
        if not part or part == "." or is_rsid(part, case_sensitive=False):
            return ()
        return (part,)
    out: list[str] = []
    seen: set[str] = set()
    for raw_part in raw.split(";"):
        part = raw_part.strip()
        if not part or part == "." or is_rsid(part, case_sensitive=False):
            continue
        if part not in seen:
            seen.add(part)
            out.append(part)
    return tuple(out)


def _canonical_rsid(raw: str) -> str:
    r"""Pick a usable rsID from the ID column; first genuine ``rs<digits>`` if present.

    VCF ID column may be ``.`` (no ID), a single ID, or a list separated
    by ``;`` (multiple cross-references). Returns the first genuine ASCII
    ``^rs[0-9]+$`` token (case-insensitive), normalized to lowercase ``rs``
    prefix so downstream SQL lookups match correctly. Non-rs IDs (e.g.,
    COSMIC ``COSV12345``, gene-like tokens ``RSPO1``, vendor IDs) pass
    through with original case preserved — their own case conventions apply.

    Positional synthetic IDs (1000 Genomes pipelines emit
    ``"22:10519265:CA:C"``) are not real identifiers — return ``""``
    so the variant flows through rsID resolution downstream rather than
    carrying a meaningless string in its rsid field.

    Empty rsID is a real thing — variants not catalogued in dbSNP have
    no rsID — and downstream annotators simply find no matches, which is
    correct.
    """
    if raw == "." or not raw:
        return ""
    parts = [part.strip() for part in raw.split(";") if part.strip() and part.strip() != "."]
    if not parts:
        return ""
    for part in parts:
        if is_rsid(part, case_sensitive=False):
            return part.lower()
    first = parts[0]
    # Colons are reserved as field separators in VCF/BCF spec, so they
    # only appear in non-identifier strings — positional synthetics,
    # internal pipeline tags. External database IDs (COSMIC, RCV, etc.)
    # don't contain them.
    if ":" in first:
        return ""
    return first


def _sample_fields(cols: list[str], sample_idx: int) -> dict[str, str]:
    """The chosen sample's FORMAT values by key (``{"GT": "0/1", "GQ": "99"}``).

    Empty for sites-only files, rows without sample columns, or an
    out-of-range sample index. Keys past the end of a truncated sample
    field are absent.
    """
    if sample_idx < 0 or len(cols) < 10 or sample_idx + 9 >= len(cols):
        return {}
    keys = _FORMAT_KEYS.get(cols[8])
    if keys is None:
        keys = tuple(cols[8].split(":"))
        if len(_FORMAT_KEYS) < _FORMAT_KEYS_MAX:
            _FORMAT_KEYS[cols[8]] = keys
    return dict(zip(keys, cols[9 + sample_idx].split(":"), strict=False))


# A FORMAT column's keys by its string: a file has a handful of distinct FORMAT strings, and
# the bound keeps one that writes a new FORMAT on every line from growing the cache.
_FORMAT_KEYS: dict[str, tuple[str, ...]] = {}
_FORMAT_KEYS_MAX = 1024


def _sample_filter_labels(fields: dict[str, str]) -> list[str]:
    """The selected sample's failed FT codes; empty when FT is absent, ``.`` or ``PASS``.

    FT is the per-sample genotype filter (VCF 4.3, 1.6.2): ``PASS``, or the
    semicolon-separated codes of the filters the call failed.
    """
    ft = fields.get("FT", ".").strip()
    if ft in _UNFILTERED:
        return []
    return list(dict.fromkeys(label for label in ft.split(";") if label and label != "PASS"))


def _int_field(fields: dict[str, str], key: str) -> int | None:
    """An integer FORMAT value, or None when absent, ``.``, non-numeric, or non-finite."""
    return _parse_int_raw(fields.get(key, "."))


_ANCHOR_CODE: dict[str, int] = {"A": 1, "C": 2, "G": 3, "T": 4}
_CODE_ANCHOR: tuple[str | None, ...] = (None, "A", "C", "G", "T")
_MAX_PACKED_BLOCK_POS = (1 << 58) - 1

# FORMAT string -> (gq_idx, gqx_idx, min_dp_idx, dp_idx, pl_idx), each -1 when absent;
# None if any of GT/GQ/GQX/MIN_DP/DP/PL repeats in the FORMAT string.
_BLOCK_FORMAT_LAYOUT: dict[str, tuple[int, int, int, int, int] | None] = {}
_BLOCK_FORMAT_LAYOUT_MAX = 1024


def _block_format_layout(fmt: str) -> tuple[int, int, int, int, int] | None:
    """Column indices of GQ, GQX, MIN_DP, DP, PL within ``fmt``, or None on duplicates."""
    if fmt in _BLOCK_FORMAT_LAYOUT:
        return _BLOCK_FORMAT_LAYOUT[fmt]
    gt_seen = False
    gq_i = gqx_i = mdp_i = dp_i = pl_i = -1
    dup = False
    for i, key in enumerate(fmt.split(":")):
        if key == "GT":
            if gt_seen:
                dup = True
            gt_seen = True
        elif key == "GQ":
            if gq_i >= 0:
                dup = True
            gq_i = i
        elif key == "GQX":
            if gqx_i >= 0:
                dup = True
            gqx_i = i
        elif key == "MIN_DP":
            if mdp_i >= 0:
                dup = True
            mdp_i = i
        elif key == "DP":
            if dp_i >= 0:
                dup = True
            dp_i = i
        elif key == "PL":
            if pl_i >= 0:
                dup = True
            pl_i = i
    layout: tuple[int, int, int, int, int] | None = (
        None if dup else (gq_i, gqx_i, mdp_i, dp_i, pl_i)
    )
    if len(_BLOCK_FORMAT_LAYOUT) < _BLOCK_FORMAT_LAYOUT_MAX:
        _BLOCK_FORMAT_LAYOUT[fmt] = layout
    return layout


def _gvcf_block_end(cols: list[str], alt: str, pos: int) -> int | None:
    """Validated inclusive ``END`` for a gVCF reference block, or ``None`` if invalid (ADR-0075).

    Symbolic blocks (``<NON_REF>`` / ``<*>``) default to ``pos`` only when
    INFO omits ``END=``; corrupt ``END=`` (e.g. ``END=abc``) or ``END < pos``
    fails closed. ``ALT=.`` blocks require a valid ``END >= pos``.
    """
    is_sym = alt in ("<NON_REF>", "<*>") or _symbolic_ref_block_alts(alt)
    if not is_sym and alt != ".":
        return None
    info = cols[7] if len(cols) >= 8 else ""
    end_text = info[4:] if info.startswith("END=") and ";" not in info else _info_end_text(cols)
    if end_text is None:
        return pos if is_sym else None
    if end_text.isascii() and len(end_text) <= 18 and end_text.isdigit():
        end: int | None = int(end_text)
    else:
        end = readable_int(end_text)
    return end if end is not None and end >= pos else None


def _is_gvcf_ref_block(cols: list[str], alt: str, pos: int) -> bool:
    """True when a hom-ref record is a gVCF reference block (ADR-0075)."""
    return _gvcf_block_end(cols, alt, pos) is not None


def _hom_ref_gt_info(cols: list[str], sample_idx: int) -> tuple[bool, bool]:
    """Return ``(is_hom_ref, haploid)`` for the bound sample, avoiding dict lookup if GT leads."""
    if cols[8] == "GT" or (cols[8].startswith("GT:") and ":GT" not in cols[8]):
        raw_gt = cols[9 + sample_idx].split(":", 1)[0]
    else:
        raw_gt = _sample_fields(cols, sample_idx).get("GT", "")
    if raw_gt in ("0/0", "0|0"):
        return True, False
    if raw_gt == "0":
        return True, True
    return False, False


def _info_min_dp(info: str) -> int | None:
    """Parse bcftools gVCF ``INFO/MIN_DP`` or ``INFO/MinDP`` integer; fail closed on errors."""
    if "MinDP" not in info and "MIN_DP" not in info:
        return None
    found: str | None = None
    for tok in info.split(";"):
        if tok in ("MinDP", "MIN_DP"):
            return None
        if tok.startswith(("MinDP=", "MIN_DP=")):
            if found is not None:
                return None
            found = tok.split("=", 1)[1]
    return _parse_int_raw(found) if found is not None else None


def _pl_derived_gq(pl_raw: str, alt: str, haploid: bool) -> int | None:
    """Derive hom-ref GQ from ``FORMAT/PL`` when ``GQ`` and ``GQX`` are absent (ADR-0078).

    Follows the VCF ``Number=G`` specification for ``0/0`` (diploid) or ``0``
    (haploid) reference blocks: verifies ``ALT`` lists at least one valid allele,
    checks exact ``PL`` cardinality (``A`` for haploid, ``A*(A+1)//2`` for diploid
    where ``A = 1 + n_alt``), requires every entry to be a non-negative ASCII
    integer, requires ``PL[0] == 0`` (confirming hom-ref is most likely), and
    returns ``min(PL[1:])``. Returns ``None`` (fail-closed) on any missing,
    truncated, unnormalized, or malformed input.
    """
    if not pl_raw or pl_raw == "." or not alt or alt == ".":
        return None
    alts = alt.split(",")
    if any(not a or a == "." for a in alts):
        return None
    n_alleles = 1 + len(alts)
    expected = n_alleles if haploid else (n_alleles * (n_alleles + 1)) // 2
    parts = pl_raw.split(",")
    if len(parts) != expected:
        return None
    vals: list[int] = []
    for tok in parts:
        if not (1 <= len(tok) <= 18 and tok.isascii() and tok.isdigit()):
            return None
        vals.append(int(tok))
    if vals[0] != 0:
        return None
    return min(vals[1:])


def _block_low_confidence(
    fields: dict[str, str],
    min_gq: int,
    info: str = "",
    alt: str = "",
    haploid: bool = False,
) -> bool:
    """Fail-closed quality gate for gVCF reference blocks (ADR-0075, ADR-0078).

    ``effective_gq = min(GQ, GQX)`` when both are present and finite, else
    whichever is present; when both ``GQ`` and ``GQX`` are absent or ``.``,
    falls back to ``FORMAT/PL``-derived GQ (``min(PL[1:])`` with ``PL[0] == 0``
    and exact ``Number=G`` length). Missing or below ``min_gq`` fails closed
    when ``min_gq > 0``. Depth uses ``FORMAT/MIN_DP``, falling back to
    ``FORMAT/DP``, then bcftools ``INFO/MinDP``; missing all three or ``<= 0``
    fails closed.
    """
    if min_gq > 0:
        gq_raw = fields.get("GQ", ".")
        gqx_raw = fields.get("GQX", ".")
        if gq_raw == "." and gqx_raw == ".":
            effective_gq: int | None = _pl_derived_gq(fields.get("PL", "."), alt, haploid)
        else:
            gq = _parse_int_raw(gq_raw)
            gqx = _parse_int_raw(gqx_raw)
            if gq is not None and gqx is not None:
                effective_gq = gq if gq <= gqx else gqx
            else:
                effective_gq = gq if gq is not None else gqx
        if effective_gq is None or effective_gq < min_gq:
            return True
    if "MIN_DP" in fields and fields["MIN_DP"] != ".":
        dp = _parse_int_raw(fields["MIN_DP"])
    elif "DP" in fields and fields["DP"] != ".":
        dp = _parse_int_raw(fields["DP"])
    else:
        dp = _info_min_dp(info)
    return dp is None or dp <= 0


def _block_low_confidence_fast(
    cols: list[str], sample_idx: int, min_gq: int, haploid: bool = False
) -> bool:
    """Fast-path equivalent of ``_block_low_confidence`` using cached FORMAT indices."""
    layout = _block_format_layout(cols[8])
    if layout is None:
        return _block_low_confidence(
            _sample_fields(cols, sample_idx), min_gq, cols[7], cols[4], haploid
        )
    gq_i, gqx_i, mdp_i, dp_i, pl_i = layout
    svals = cols[9 + sample_idx].split(":")
    n_svals = len(svals)
    if min_gq > 0:
        gq_raw = svals[gq_i] if 0 <= gq_i < n_svals else "."
        gqx_raw = svals[gqx_i] if 0 <= gqx_i < n_svals else "."
        if gq_raw == "." and gqx_raw == ".":
            pl_raw = svals[pl_i] if 0 <= pl_i < n_svals else "."
            effective_gq: int | None = _pl_derived_gq(pl_raw, cols[4], haploid)
        else:
            gq = _parse_int_raw(gq_raw)
            gqx = _parse_int_raw(gqx_raw)
            if gq is not None and gqx is not None:
                effective_gq = gq if gq <= gqx else gqx
            else:
                effective_gq = gq if gq is not None else gqx
        if effective_gq is None or effective_gq < min_gq:
            return True
    if 0 <= mdp_i < n_svals and svals[mdp_i] != ".":
        dp = _parse_int_raw(svals[mdp_i])
    elif 0 <= dp_i < n_svals and svals[dp_i] != ".":
        dp = _parse_int_raw(svals[dp_i])
    else:
        dp = _info_min_dp(cols[7])
    return dp is None or dp <= 0


class _BlockTargetSweep:
    """O(1) amortized sorted-cursor sweep of gVCF blocks against per-chrom target arrays.

    Falls back to ``bisect_left`` when blocks arrive out of position order or a
    chromosome reappears, keeping sorted and unsorted gVCFs identical.
    """

    __slots__ = (
        "_arr",
        "_chrom",
        "_idx",
        "_last_start",
        "_n",
        "_names",
        "_raw_chrom",
        "_seen",
        "_sorted",
        "_targets",
    )

    def __init__(self, targets: Mapping[str, array[int]]) -> None:
        self._targets = targets
        self._names: dict[str, str] = {}
        self._raw_chrom: str | None = None
        self._chrom = ""
        self._arr: Sequence[int] = ()
        self._n = 0
        self._idx = 0
        self._last_start = 0
        self._seen: set[str] = set()
        self._sorted = True

    def _enter(self, raw_chrom: str) -> None:
        chrom = self._names.get(raw_chrom)
        if chrom is None:
            chrom = self._names[raw_chrom] = _chrom_meta(raw_chrom)[0]
        if chrom in self._seen:
            self._sorted = False
        self._seen.add(chrom)
        self._raw_chrom = raw_chrom
        self._chrom = chrom
        arr = self._targets.get(chrom)
        self._arr = arr if arr is not None else ()
        self._n = len(self._arr)
        self._idx = 0
        self._last_start = 0

    def find_range(
        self, raw_chrom: str, pos: int, end: int
    ) -> tuple[str, Sequence[int], int, int]:
        """Return ``(chrom, arr, start_idx, end_idx)`` for targets inside ``[pos, end]``."""
        if raw_chrom != self._raw_chrom:
            self._enter(raw_chrom)
        n = self._n
        if n == 0:
            return self._chrom, self._arr, 0, 0
        arr = self._arr
        if self._sorted:
            if pos >= self._last_start:
                self._last_start = pos
                idx = self._idx
                while idx < n and arr[idx] < pos:
                    idx += 1
                self._idx = idx
                if idx >= n or arr[idx] > end:
                    return self._chrom, arr, 0, 0
                j = idx + 1
                while j < n and arr[j] <= end:
                    j += 1
                return self._chrom, arr, idx, j
            self._sorted = False
        j_start = bisect_left(arr, pos)
        if j_start >= n or arr[j_start] > end:
            return self._chrom, arr, 0, 0
        j_end = j_start + 1
        while j_end < n and arr[j_end] <= end:
            j_end += 1
        return self._chrom, arr, j_start, j_end


def _low_confidence(fields: dict[str, str], min_gq: int) -> bool:
    """True when GQ is below ``min_gq`` or DP is 0 (the call has no reads)."""
    gq = _int_field(fields, "GQ")
    return (gq is not None and gq < min_gq) or _int_field(fields, "DP") == 0


def _resolve_genotype(
    fields: dict[str, str], ref: str, alts: list[str]
) -> tuple[str | None, str | None]:
    """Pick the user's two alleles from the GT field of the chosen sample.

    Returns ``(allele1, allele2)`` or ``(None, None)`` to signal "skip
    this record." Hom-ref calls return ``(None, None)`` because the
    user doesn't carry a non-reference allele — there's nothing for
    the annotators to bind to.

    Handles: phased (``0|1``), unphased (``0/1``), missing (``.`` or
    ``./.``), multi-allelic (``1/2``), haploid (``0`` or ``1`` for
    MT/Y).
    """
    gt = fields.get("GT")
    if gt is None:
        # Sites-only file, no sample columns, or no GT in FORMAT.
        return None, None

    # Split on either '/' (unphased) or '|' (phased); semantics identical
    # for our purposes.
    gt_parts = gt.split("|") if "|" in gt else gt.split("/")
    if len(gt_parts) == 1:
        # Haploid call. Duplicate to make a homozygous diploid for the
        # rest of the pipeline, same convention as MT/Y array parsers.
        gt_parts = [gt_parts[0], gt_parts[0]]
    if len(gt_parts) != 2:
        return None, None

    a1 = _lookup_allele(gt_parts[0], ref, alts)
    a2 = _lookup_allele(gt_parts[1], ref, alts)
    if a1 is None or a2 is None:
        return None, None

    # Hom-ref → skip (user carries no ALT).
    if a1 == ref and a2 == ref:
        return None, None

    return a1, a2


def _lookup_allele(gt_index: str, ref: str, alts: list[str]) -> str | None:
    """Map a GT index (``"0"``, ``"1"``, ...) to an allele string.

    ``"0"`` is REF; ``"1+N"`` is the Nth ALT (0-indexed within ``alts``).
    ``"."`` is no-call (returned as NO_CALL_MARKER). Anything else
    returns None.
    """
    if gt_index == ".":
        return NO_CALL_MARKER
    try:
        idx = int(gt_index)
    except ValueError:
        return None
    if idx == 0:
        return ref
    if 1 <= idx <= len(alts):
        allele = alts[idx - 1]
        if _is_symbolic(allele):
            # GT picked a symbolic allele (e.g. <NON_REF>, or the
            # spanning deletion *). It names no sequence, so the call
            # is not actionable: _resolve_genotype drops the record when
            # either haplotype is symbolic. A '*' therefore never reaches
            # a genotype string, an annotator or an exporter.
            return None
        return allele
    return None


# ── File handling ─────────────────────────────────────────────


def _open_vcf(file_path: Path) -> TextIO:
    r"""Open a ``.vcf`` or ``.vcf.gz`` file in text mode.

    Sniffs the gzip magic bytes ``1f 8b`` so the parser works on any
    extension (e.g., files named ``foo.txt`` containing valid VCF
    gzipped content still parse). The caller is responsible for closing
    the returned handle (it's a context manager).

    ``errors="replace"`` on the text decode. Real-world VCFs
    routinely carry non-UTF-8 bytes in tool headers — a ``©`` (latin-1
    ``0xa9``) in a ``##CL=`` line is extremely common (GATK / DeepVariant
    / bcftools all do it). A strict decode would raise ``UnicodeDecodeError``
    mid-iteration, leaking a Python traceback through ``can_parse`` and
    ``parse``. Replacement renders the bad byte as U+FFFD inside the
    header block — VCF data lines are pure ASCII tab-separated values
    and never reach the substitution path, so genotype fidelity is
    preserved. ``can_parse`` also catches ``UnicodeDecodeError`` as a
    belt-and-braces guard for the case where ``errors="replace"`` is
    ever lifted.

    ``encoding="utf-8-sig"`` (was ``utf-8``). The ``-sig``
    variant transparently strips a leading UTF-8 BOM (``\\xef\\xbb\\xbf``)
    when present and behaves identically to plain ``utf-8`` on
    unprefixed input. Real-world Sequencing.com / DRAGEN VCFs are
    reported to ship with a UTF-8 BOM under some download flows, and
    the BOM defeated ``can_parse``'s ``startswith("##fileformat=VCF")``
    check: ``\\ufeff##fileformat=VCFv4.2`` does not start with
    ``##fileformat=VCF``. Switching the codec is zero-risk on
    BOM-less input (the codec falls through to standard utf-8) and
    fixes the BOM case structurally — no per-call lstrip, no
    encoding-detection guess. Same swap on both the gzip and plain
    text paths so the fix applies regardless of how the file was
    delivered.

    The gzip path is the shared ``open_genotype_text`` reader: a cut or
    corrupt stream raises ``DamagedFileError`` and a BGZF file without its
    end-of-file block is warned about.

    Returns ``typing.TextIO`` rather than the concrete ``io.TextIOBase``
    so mypy-strict callers see the ``__enter__`` / ``__exit__`` protocol
    on the returned handle.
    """
    return open_genotype_text(file_path, errors="replace")
