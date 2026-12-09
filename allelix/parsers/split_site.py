# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""One decision per split site (ADR-0062).

A split site is one person's site written over several VCF records at one
position, each with its own ALT: single-base records, or indels whose REFs
share one frame (``frame``). ``decide`` reads the
site's records once and gives a ``SplitSite``: its shape, its outcome,
each carried ALT with the record that carries it and the rsID that names
it (``AlleleBinding``), and the calls the sources get. ``bind_alleles``
then names each ALT a record does not name, by position, at resolution
time. Every reader (``analyze``, ``extract`` on both paths, ``--vcf-out``)
takes the site from these two functions, and every split-site count is
kept by the site's ``SplitSiteLedger``, so no reader decides or counts on
its own.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from enum import Enum
from typing import TYPE_CHECKING

from allelix.models import NO_CALL_MARKER
from allelix.utils.allele import trim_allele_pair

if TYPE_CHECKING:
    from collections.abc import Callable

    from allelix.models import Variant
    from allelix.parsers.vcf import VcfQualityStats


class Outcome(Enum):
    """What a split site gives the sources."""

    # One diploid call of two ALTs: the exact complementary pair, or a merged
    # ``1/2`` record of two ALTs.
    FULL = "full"
    # The one passing record's own call, a homozygote (``1/1``) or haploid
    # ``1``, where the quality gate rejected every other record.
    FULL_KEPT = "full_kept"
    # Each passing record's ALT as a half call ``ALT/.``: records that agree
    # but are not one genotype.
    HALVES = "halves"
    # No call to any source: records that contradict each other.
    WITHHELD = "withheld"


@dataclass(frozen=True)
class SiteRecord:
    """One record of a split site, as read for the decision."""

    index: int
    # REF and ALT as written.
    ref: str
    alt: str
    # The selected sample's GT as written, and its phase set.
    gt: str
    phase_set: str
    # The ID column as written, and the canonical rsID it names, or "".
    raw_id: str
    written_id: str
    # The record's call, or None where the quality gate rejected it.
    variant: Variant | None

    @property
    def passing(self) -> bool:
        """Whether the record gives an allele: called, or a half call."""
        v = self.variant
        return v is not None and (not v.is_no_call or v.is_half_call)


@dataclass
class AlleleBinding:
    """A carried ALT, the record that carries it, and the rsID that names it."""

    alt: str
    record: int
    # The record's written rsID, else the one found for this ALT alone by
    # position, else "".
    rsid: str
    # "written", "position", or "" when nothing names the ALT.
    source: str
    # The identity table places this rsID elsewhere (ADR-0063, 2.8): the name
    # stays the ALT's, but nothing looks it up or writes it.
    rejected: bool = False


@dataclass(frozen=True)
class SplitSiteWithheld:
    """A split site whose records contradict each other, so no source read it (ADR-0062).

    ``rsids`` are the canonical rsIDs its records name, in file order (none
    for an unnamed site); ``ref`` is the site's REF, the longest REF of
    its frame, and ``refs`` each record's own REF, in file order, by which
    the site is placed (``attribution.site_names``); ``alleles`` each ALT
    its passing records carry, as ``(position, REF, ALT)`` against its own
    record's REF, so evidence is looked up at that allele's own key;
    ``call`` is the records as written
    (``G>A 1/1 + G>T 0/1``).
    """

    chromosome: str
    position: int
    rsids: tuple[str, ...]
    call: str
    ref: str = ""
    refs: tuple[str, ...] = ()
    alleles: frozenset[tuple[int, str, str]] = frozenset()
    source_id_tokens: tuple[str, ...] = ()


@dataclass(eq=False)
class SplitSite:
    """The one decision for a split site, read by every reader."""

    chromosome: str
    position: int
    ref: str
    records: tuple[SiteRecord, ...]
    # exact_pair, merged_1_2, one_passing, agree, contradict or no_passing.
    shape: str
    outcome: Outcome
    alleles: list[AlleleBinding]
    calls: list[Variant]
    withheld: SplitSiteWithheld | None = None
    # What the site adds to the counts (kept by its ledger):
    # ``split_site_calls`` and ``split_site_half_calls``.
    counted_records: int = 0
    half_calls: int = 0
    # Pair records whose ID columns do not both name the call's rsID, for
    # ``--vcf-out`` to stamp it on both.
    stamp_records: frozenset[int] = frozenset()
    ledger: SplitSiteLedger | None = field(default=None, repr=False)

    @property
    def rejected(self) -> tuple[SiteRecord, ...]:
        """The records the quality gate rejected."""
        return tuple(r for r in self.records if not r.passing)

    @property
    def rsids(self) -> tuple[str, ...]:
        """The distinct rsIDs that name the site's ALTs, in allele order."""
        return tuple(dict.fromkeys(b.rsid for b in self.alleles if b.rsid))

    @property
    def two_rsids(self) -> bool:
        """Whether a full call's two ALTs are named by two different rsIDs.

        A name the identity table rejected still counts: the site is a
        two-name site whatever the guard says about one of them.
        """
        return self.outcome is Outcome.FULL and len(self.rsids) == 2

    @property
    def usable_rsids(self) -> tuple[str, ...]:
        """The names no identity check rejected, in allele order."""
        return tuple(dict.fromkeys(b.rsid for b in self.alleles if b.rsid and not b.rejected))


@dataclass
class SplitSiteLedger:
    """The decided sites of one read, and every split-site count, kept in one place."""

    stats: VcfQualityStats
    sites: list[SplitSite] = field(default_factory=list)
    records: int = 0
    # Sites whose records change disjoint reference bases: one compound
    # haplotype, each record read on its own (``compound_haplotype_records``).
    compound_sites: int = 0

    def add(self, site: SplitSite) -> None:
        """Keep a decided site and add its counts."""
        site.ledger = self
        self.sites.append(site)
        self.records += site.counted_records
        self.stats.split_site_half_calls += site.half_calls

    def withheld(self) -> list[SplitSiteWithheld]:
        """The withheld sites, in file order."""
        return [s.withheld for s in self.sites if s.withheld is not None]

    def stamp_records(self) -> set[int]:
        """Every pair record ``--vcf-out`` stamps with the call's rsID."""
        return {i for s in self.sites for i in s.stamp_records}


def contradicts(records: list[SiteRecord]) -> bool:
    """Whether the passing records of one split site cannot be one person's genotype.

    More than two ALT copies across them, a haploid call beside any other
    call, or an ALT on the same haplotype of one phase set in two calls
    (since 2.7.1; ADR-0062).
    """
    indices = [r.gt.replace("|", "/").split("/") for r in records]
    if sum(1 for gt in indices for i in gt if i not in ("0", ".")) > 2:
        return True
    if any(len(gt) == 1 for gt in indices) and len(records) > 1:
        return True
    phased: dict[str, set[int]] = {}
    for r in records:
        if "|" not in r.gt or not r.phase_set:
            continue
        held = phased.setdefault(r.phase_set, set())
        for haplotype, i in enumerate(r.gt.split("|")):
            if i in ("0", "."):
                continue
            if haplotype in held:
                return True
            held.add(haplotype)
    return False


def decide(
    records: list[SiteRecord], chromosome: str, position: int, ledger: SplitSiteLedger
) -> SplitSite | None:
    """The one decision for a site's records (ADR-0062), kept in ``ledger``.

    None for records that are no split site: all of one ALT field (one
    record, repeats, or calls that disagree, which ADR-0062 keeps and
    counts), or records whose REFs share no frame; each then gives its own
    call. Indel records count as single-base ones do: their ALTs are
    compared in the frame of the longest REF, as a merged record writes them.

    Where records of one frame name different ALTs (since 2.7.1; ADR-0062):

    - The exact pair gives one two-ALT call, as the merged record would:
      two records, both called, one different ALT each, on
      different haplotypes: ``1/0`` and ``0/1``, or ``1/.`` and ``./1`` (as
      vt writes ``1/2``), unphased, or the same phased in one phase set.
      Each ALT keeps the rsID its record names, or none, to be found by
      position (``bind_alleles``); two different rsIDs keep the full call
      too. Each allele keeps its own record (``Variant.allele_records``).
    - A merged ``1/2`` record of two ALTs is the same site in one
      record: one full call whose ALTs are named one by one.
    - One passing record that is homozygous for its ALT (``1/1``, ``1|1``)
      or a haploid ``1``, where the quality gate rejected every other
      record, keeps its own call for every source, as a record of its own
      would. The site is not counted in
      ``split_site_calls``; the rejected records are counted as the gate
      counts them. A passing heterozygote beside a rejected record is
      still a half call (below).
    - Records that contradict each other (more than two ALT copies across
      the passing ones, a haploid with a diploid call or two haploid calls,
      or an ALT on the same haplotype of one phase set twice) give no call
      to any source; the site is kept as ``withheld`` for naming.
    - Any other mix agrees but is not one genotype: each passing record
      gives each ALT it carries as a half call ``ALT/.``, for the sources
      that read an allele (ClinVar, the GWAS Catalog); a rejected record
      gives nothing and cancels nothing.

    Records that change different reference bases are no split site
    either (``changed_bases``): where every two passing ALT-carrying
    records of a non-pair site are disjoint, they describe one haplotype
    together, and each gives its own call, as 2.7.1 read it; the site is
    counted in ``compound_sites``, not as a split site, and a record's own
    half call keeps its ordinary ``half_calls`` count. In a repeat a record
    read alone can misstate the haplotype; repeats are not realigned.

    Every record of a site that is not the exact pair is counted in
    ``split_site_calls``, except a site whose one passing whole call is kept
    (its genotype is known) and a site whose records change different
    reference bases (each read on its own). Half calls are counted after the decision: the
    site's are taken out of ``half_calls``, and those given here are
    counted in ``split_site_half_calls``.
    """
    if len(records) == 1:
        merged = _merged(records[0], chromosome, position)
        if merged is not None:
            ledger.add(merged)
        return merged
    ref = frame([r.ref for r in records])
    if ref is None or len({in_frame(r, ref) for r in records}) == 1:
        return None
    carrying = [r for r in records if r.passing and _carries_alt(r)]
    if carrying:
        # A record that carries no passing ALT and changes other bases than every passing
        # record that does (an uncalled or filtered indel beside an SNV) says nothing about
        # their bases: it takes no part in the decision, and the rest are decided alone.
        relevant = [
            r
            for r in records
            if r in carrying or not all(_disjoint([r, c], ref) for c in carrying)
        ]
        if len(relevant) < len(records):
            return decide(relevant, chromosome, position, ledger)
    stats = ledger.stats
    # Decided here, so the parse-time count of the site's half calls is undone.
    undone = sum(1 for r in records if r.variant is not None and r.variant.is_half_call)
    stats.half_calls -= undone
    site = _exact_pair(records, chromosome, position, ref)
    if site is not None:
        ledger.add(site)
        return site
    if len(carrying) > 1 and len(carrying) == len(records) and _disjoint(carrying, ref):
        # One compound haplotype: no record contradicts another, so each
        # record gives its own call, as 2.7.1 read it. In a repeat a record
        # read alone can still misstate the haplotype; repeats are not
        # realigned. A record's own half call keeps its ordinary count.
        stats.half_calls += undone
        ledger.compound_sites += 1
        return None
    passing = [r for r in records if r.passing]
    kept_het = _het_beside_ref_and_missing(records)
    if kept_het is not None:
        assert kept_het.variant is not None
        kept_het.variant.split_site = site = SplitSite(
            chromosome=chromosome,
            position=position,
            ref=ref,
            records=tuple(records),
            shape="ref_and_missing_sibling",
            outcome=Outcome.FULL_KEPT,
            alleles=[
                AlleleBinding(
                    kept_het.alt.upper(),
                    kept_het.index,
                    kept_het.written_id,
                    "written" if kept_het.written_id else "",
                )
            ],
            calls=[kept_het.variant],
        )
        ledger.add(site)
        return site
    if len(passing) == 1 and _whole_alt(passing[0]):
        (kept,) = passing
        assert kept.variant is not None
        kept.variant.split_site = site = SplitSite(
            chromosome=chromosome,
            position=position,
            ref=ref,
            records=tuple(records),
            shape="one_passing",
            outcome=Outcome.FULL_KEPT,
            alleles=[
                AlleleBinding(
                    # the ALT its GT carries (``_whole_index``), never a merged
                    # record's whole ALT field
                    kept.alt.split(",")[(_whole_index(kept) or 1) - 1].upper(),
                    kept.index,
                    kept.written_id,
                    "written" if kept.written_id else "",
                )
            ],
            calls=[kept.variant],
        )
        ledger.add(site)
        return site
    site = SplitSite(
        chromosome=chromosome,
        position=position,
        ref=ref,
        records=tuple(records),
        shape="agree" if passing else "no_passing",
        outcome=Outcome.HALVES,
        alleles=[],
        calls=[],
        counted_records=len(records),
    )
    if passing and contradicts(passing):
        from allelix.parsers._helpers import is_rsid
        from allelix.parsers.vcf import _exact_vendor_tokens, _extract_id_tokens

        site.shape, site.outcome = "contradict", Outcome.WITHHELD
        site.withheld = SplitSiteWithheld(
            chromosome=chromosome,
            position=position,
            rsids=tuple(
                dict.fromkeys(
                    tok
                    for r in records
                    for tok in (
                        (r.written_id,)
                        if r.written_id and not r.raw_id
                        else (t for t in _extract_id_tokens(r.raw_id) if is_rsid(t))
                    )
                )
            ),
            call=" + ".join(f"{r.ref}>{r.alt} {r.gt}" for r in records),
            ref=ref,
            refs=tuple(dict.fromkeys(r.ref.upper() for r in records)),
            alleles=frozenset(
                (position, r.ref.upper(), a.upper())
                for r in passing
                if r.variant is not None
                for a in (r.variant.allele1, r.variant.allele2)
                if a not in (NO_CALL_MARKER, r.ref.upper())
            ),
            source_id_tokens=tuple(
                dict.fromkeys(tok for r in records for tok in _exact_vendor_tokens(r.raw_id))
            ),
        )
        ledger.add(site)
        return site
    for r in passing:
        v = r.variant
        assert v is not None
        # Each half call is its own record's allele, in that record's frame.
        for allele in dict.fromkeys((v.allele1, v.allele2)):
            if allele in (NO_CALL_MARKER, r.ref.upper()):
                continue
            half = replace(v, allele1=allele, allele2=NO_CALL_MARKER, haploid=False)
            half.split_site = site
            site.calls.append(half)
            site.alleles.append(
                AlleleBinding(allele, r.index, r.written_id, "written" if r.written_id else "")
            )
    site.half_calls = len(site.calls)
    ledger.add(site)
    return site


def group_records(records: list[SiteRecord], ref: str) -> list[list[SiteRecord]]:
    """A position's records in groups that change overlapping reference bases, in file order.

    Two records share a group where they change a common base (``_disjoint``), directly or
    through another record of the group. Each group is decided on its own (``decide``), and a
    group that overlaps no other is read on its own, as 2.7.1 reads it: the split-site rules
    reach only the records whose bases overlap.
    """
    groups: list[list[SiteRecord]] = []
    for r in records:
        touching = [g for g in groups if any(not _disjoint([r, o], ref) for o in g)]
        merged = [x for g in touching for x in g] + [r]
        groups = [g for g in groups if g not in touching] + [merged]
    order = {id(r): i for i, r in enumerate(records)}
    return sorted(
        (sorted(g, key=lambda r: order[id(r)]) for g in groups), key=lambda g: order[id(g[0])]
    )


def changed_bases(record: SiteRecord, ref: str) -> tuple[float, float]:
    """The reference bases a record's ALT changes, as offsets from POS (0 is POS).

    The ALT is read in the frame of ``ref``; the bases it shares with the
    frame REF are trimmed, the leading ones (the VCF padding) first, then
    the trailing ones. An SNV at POS changes (0, 0); a deletion of the base
    after the padding (1, 1); an insertion after the padding changes no base
    and sits between them, at (0.5, 0.5).
    """
    alt, base = in_frame(record, ref).upper(), ref.upper()
    lead = 0
    while lead < min(len(alt), len(base)) and alt[lead] == base[lead]:
        lead += 1
    trail = 0
    while (
        trail < min(len(alt), len(base)) - lead
        and alt[len(alt) - 1 - trail] == base[len(base) - 1 - trail]
    ):
        trail += 1
    start, end = lead, len(base) - trail
    if start == end:
        return (start - 0.5, start - 0.5)
    return (start, end - 1)


def disjoint_records(first: tuple[str, str], second: tuple[str, str]) -> bool:
    """Whether two records, each ``(REF, ALT field)`` at one position, change different bases.

    A record of several ALTs changes the union of its ALTs' bases. Records that
    do are one compound haplotype (``decide``): each is read, and named, on its
    own.
    """
    ref = frame([first[0], second[0]])
    if ref is None:
        return False
    pair = [SiteRecord(0, r, a, "", "", "", "", None) for r, a in (first, second)]
    return _disjoint(pair, ref)


def _disjoint(records: list[SiteRecord], ref: str) -> bool:
    """Whether every two of ``records`` change different reference bases.

    Two insertions at one point overlap; an insertion just before a deleted
    base does not.
    """
    footprints = [_footprint(r, ref) for r in records]
    return all(
        a[1] < b[0] or b[1] < a[0]
        for i, first in enumerate(footprints)
        for second in footprints[i + 1 :]
        for a in first
        for b in second
    )


def _footprint(record: SiteRecord, ref: str) -> list[tuple[float, float]]:
    """The reference bases a record changes: each of its ALTs' ``changed_bases``, the union.

    Not one interval: padded ALTs that change bases 0 and 2 leave base 1 to a
    sibling that changes it.
    """
    return [changed_bases(replace(record, alt=alt), ref) for alt in record.alt.split(",") if alt]


def _carries_alt(record: SiteRecord) -> bool:
    """Whether the record's GT names its ALT at least once."""
    return any(i not in ("0", ".") for i in record.gt.replace("|", "/").split("/"))


def frame(refs: list[str]) -> str | None:
    """The REF of the frame the records at one position share, or None.

    Records split from one merged record write the REF their own ALT needs,
    so their REFs are prefixes of the longest one: ``G>GA`` and ``GA>GAT``
    are ``GA>GAA,GAT``. Records whose REFs are not prefixes of one REF are
    no split site.
    """
    longest = max((r.upper() for r in refs), key=len)
    return longest if all(longest.startswith(r.upper()) for r in refs) else None


def in_frame(record: SiteRecord, ref: str) -> str:
    """A record's ALT field in the site's frame: each ALT with the rest of the frame's REF."""
    tail = ref[len(record.ref) :]
    return ",".join(alt + tail for alt in record.alt.upper().split(","))


def _het_beside_ref_and_missing(records: list[SiteRecord]) -> SiteRecord | None:
    """The one passing heterozygote whose every sibling names only REF and missing, or None.

    vt writes ``0/1`` on ``G A,T`` as ``0/1`` plus ``0/.``: a sibling whose GT
    is REF and missing (``0/.``, ``./0``, ``0|.``, ``.|0``) says one copy is
    REF and the other is not its ALT, so the call is the passing record's own
    genotype. Each sibling must pass the quality gate. A fully missing
    ``./.`` sibling, or a rejected one, says nothing about the other copy,
    which could hold its ALT: the heterozygote stays a half call.
    """
    carriers = [r for r in records if r.passing and _carries_alt(r)]
    if len(carriers) != 1:
        return None
    (kept,) = carriers
    v = kept.variant
    if v is None or v.is_no_call or v.allele1 == v.allele2 or "," in kept.alt:
        return None
    if sorted(kept.gt.replace("|", "/").split("/")) != ["0", "1"]:
        return None
    others = [r for r in records if r is not kept]
    # Each sibling must pass the quality gate itself: a rejected one says
    # nothing, so the heterozygote beside it stays a half call.
    if not others or not all(r.passing and _ref_and_missing(r.gt) for r in others):
        return None
    if not all(_phase_agrees(kept, r) for r in others):
        return None
    return kept


def _phase_agrees(kept: SiteRecord, sibling: SiteRecord) -> bool:
    """Whether a phased sibling puts its REF on the phased heterozygote's REF copy.

    Only where both are phased in one phase set: ``0|1`` with ``0|.``, and
    ``1|0`` with ``.|0``. ``0|1`` with ``.|0`` says the ALT's copy is REF, so it
    contradicts itself. Unphased records, or different phase sets, say nothing
    about which copy is which.
    """
    if (
        "|" not in kept.gt
        or "|" not in sibling.gt
        or not kept.phase_set
        or not sibling.phase_set
        or kept.phase_set != sibling.phase_set
    ):
        return True
    return kept.gt.split("|").index("0") == sibling.gt.split("|").index("0")


def _ref_and_missing(gt: str) -> bool:
    """Whether a GT names only REF and one missing allele: ``0/.``, ``./0``, ``0|.``, ``.|0``."""
    return sorted(gt.replace("|", "/").split("/")) == [".", "0"]


def _whole_alt(record: SiteRecord) -> bool:
    """Whether a record's call is one of its real ALTs on every haplotype.

    ``1/1``, ``1|1`` or a haploid ``1``, and on a merged record ``2/2``,
    ``2|2`` or ``2`` alike, so the answer does not depend on the ALT order.
    """
    return _whole_index(record) is not None


def _whole_index(record: SiteRecord) -> int | None:
    """The ALT index a whole call (``_whole_alt``) carries, else None."""
    slots = record.gt.replace("|", "/").split("/")
    if len(set(slots)) != 1 or not slots[0].isdigit() or slots[0] == "0":
        return None
    alts = record.alt.split(",")
    index = int(slots[0])
    if index > len(alts) or alts[index - 1].startswith("<") or alts[index - 1] == "*":
        return None
    return index


def _complementary(first: SiteRecord, second: SiteRecord, ref: str) -> bool:
    """Whether two called records of one different ALT each are one exact pair's GTs."""
    if not (first.passing and second.passing):
        return False
    if "," in first.alt or "," in second.alt or in_frame(first, ref) == in_frame(second, ref):
        return False
    shapes = sorted((first.gt, second.gt))
    return shapes in (["0/1", "1/0"], ["./1", "1/."]) or (
        shapes in (["0|1", "1|0"], [".|1", "1|."])
        and bool(first.phase_set)
        and first.phase_set == second.phase_set
    )


def _merged(record: SiteRecord, chromosome: str, position: int) -> SplitSite | None:
    """A merged ``1/2`` record of two ALTs, as one full call to name per ALT."""
    v = record.variant
    alts = record.alt.upper().split(",")
    if v is None or v.is_no_call or len(alts) < 2:
        return None
    ref = record.ref.upper()
    carried = (v.allele1, v.allele2)
    if v.allele1 == v.allele2 or any(a == ref or a not in alts for a in carried):
        return None
    source = "written" if record.written_id else ""
    site = SplitSite(
        chromosome=chromosome,
        position=position,
        ref=ref,
        records=(record,),
        shape="merged_1_2",
        outcome=Outcome.FULL,
        alleles=[AlleleBinding(a, record.index, record.written_id, source) for a in carried],
        calls=[v],
    )
    v.split_site = site
    return site


def _exact_pair(
    records: list[SiteRecord], chromosome: str, position: int, ref: str
) -> SplitSite | None:
    """The site of an exact complementary pair, with its one two-ALT call, or None."""
    if len(records) != 2 or not _complementary(records[0], records[1], ref):
        return None
    one, two = records
    # The first haplotype's ALT first, as the merged record has it; each ALT
    # in the site's frame, as the merged record writes it.
    first, second = (one, two) if one.gt[0] == "1" else (two, one)
    a1, a2 = in_frame(first, ref), in_frame(second, ref)
    r1, r2 = one.written_id, two.written_id
    v1 = one.variant
    assert v1 is not None
    site = SplitSite(
        chromosome=chromosome,
        position=position,
        ref=ref,
        records=tuple(records),
        shape="exact_pair",
        outcome=Outcome.FULL,
        alleles=[
            AlleleBinding(a, r.index, r.written_id, "written" if r.written_id else "")
            for a, r in ((a1, first), (a2, second))
        ],
        calls=[],
        stamp_records=(
            frozenset()
            if r1 and one.raw_id == two.raw_id == r1
            else frozenset((one.index, two.index))
        ),
    )
    both_phased = "|" in first.gt and "|" in second.gt
    if both_phased and first.phase_set and first.phase_set == second.phase_set:
        if first.phase_set == ".":
            pair_phased = True
            pair_ps: int | None = None
        elif first.phase_set.isascii() and first.phase_set.isdigit():
            val = int(first.phase_set)
            if 0 <= val <= 2**31 - 1:
                pair_phased = True
                pair_ps = val
            else:
                pair_phased = False
                pair_ps = None
        else:
            pair_phased = False
            pair_ps = None
    else:
        pair_phased = False
        pair_ps = None
    merged_vendor_tokens = tuple(
        dict.fromkeys(
            (
                *v1.source_id_tokens,
                *(two.variant.source_id_tokens if two.variant is not None else ()),
            )
        )
    )
    pair_info_typed = bool(v1.info_typed and two.variant is not None and two.variant.info_typed)
    call = replace(
        v1,
        rsid=r1 or r2,
        ref=ref,
        allele1=a1,
        allele2=a2,
        haploid=False,
        phased=pair_phased,
        phase_set=pair_ps,
        info_typed=pair_info_typed,
        input_alt=f"{a1},{a2}",
        record_index=min(one.index, two.index),
        allele_records=((a1, first.index), (a2, second.index)),
        source_id_tokens=merged_vendor_tokens,
    )
    call.split_site = site
    site.calls.append(call)
    return site


def bind_alleles(variants: list[Variant], resolve: Callable[[list[Variant]], None]) -> None:
    """Name, in place, each ALT of the full split-site calls in ``variants``.

    Each ALT keeps the rsID its record names; an ALT whose record names none
    is looked up alone, by position (``resolve``). The call stays the
    person's full two-ALT genotype whatever the names: exactly one rsID
    names the call, as when a record names it; two different rsIDs name
    one ALT each (``SplitSite.two_rsids``), and the call takes the
    lower-numbered one, whatever the ALT order; none leaves the call for
    the ordinary resolution, unchanged.
    """
    full = [
        v
        for v in variants
        if v.split_site is not None
        and v.split_site.outcome is Outcome.FULL
        and len(v.split_site.alleles) == 2
        and not v.rsid_view
    ]
    if not full:
        return
    alone = {id(v): _alleles_alone(v) for v in full}
    unnamed = [a for views in alone.values() for a in views if not a.rsid.startswith("rs")]
    if unnamed:
        resolve(unnamed)
    # An ALT its trimmed form names nothing for is looked up again as its own
    # record writes it (``GA>GTA`` beside ``G>GC``), as an ordinary record is
    # looked up as written before it is trimmed.
    as_written = {
        id(view): written
        for v in full
        for binding, view in zip(v.split_site.alleles, alone[id(v)], strict=True)  # type: ignore[union-attr]
        if not binding.rsid
        and not view.rsid.startswith("rs")
        and (written := _as_its_record_writes(v, binding, view)) is not None
    }
    if as_written:
        resolve(list(as_written.values()))
    for v in full:
        site = v.split_site
        assert site is not None
        for binding, view in zip(site.alleles, alone[id(v)], strict=True):
            found = view.rsid
            if not found.startswith("rs") and id(view) in as_written:
                found = as_written[id(view)].rsid
            if not binding.rsid and found.startswith("rs"):
                binding.rsid, binding.source = found, "position"
        names = site.rsids
        # Two names: the call takes the lower-numbered one, so nothing that
        # reads the call's own rsID depends on which ALT is written first.
        name = min(names, key=_rsid_number) if names else ""
        if name and v.rsid != name:
            v.original_rsid = v.rsid
            v.rsid = name


def _rsid_number(rsid: str) -> tuple[int, str]:
    """An rsID's sort key: its number, or after every number when it has no readable one.

    Only ASCII digits are read, as ``int`` reads them, so readable numbers of
    any length keep their numeric order. A number ``int`` refuses (``rs²``, or
    more digits than Python reads) sorts last, as a name with no number does,
    and never raises.
    """
    digits = rsid[2:]
    if digits.isascii() and digits.isdigit():
        try:
            return (int(digits), rsid)
        except ValueError:
            pass
    return (2**63, rsid)


def _as_its_record_writes(call: Variant, binding: AlleleBinding, view: Variant) -> Variant | None:
    """``view`` as the record carrying its ALT writes it, where that differs; else None."""
    site = call.split_site
    assert site is not None
    record = next((r for r in site.records if r.index == binding.record), None)
    if record is None or "," in record.alt:
        return None
    ref, alt = record.ref.upper(), record.alt.upper()
    if (view.position, view.ref, view.allele1) == (call.position, ref, alt):
        return None
    return replace(view, position=call.position, ref=ref, allele1=alt, input_alt=alt)


def _alleles_alone(call: Variant) -> list[Variant]:
    """A full call's ALTs as half calls, each under its record's written rsID, for lookup.

    Each ALT is looked up in its own trimmed form (ADR-0047), as ClinVar
    and gnomAD key it: a merged deletion's ``GAC>GC`` is ``GA>G``. A
    single-base ALT is its own trimmed form.
    """
    site = call.split_site
    assert site is not None
    views = []
    for binding in site.alleles:
        position, ref, alt = call.position, call.ref, binding.alt
        if ref is not None:
            position, ref, alt = trim_allele_pair(position, ref, alt)
        views.append(
            replace(
                call,
                rsid=binding.rsid if binding.source == "written" else "",
                position=position,
                ref=ref,
                allele1=alt,
                allele2=NO_CALL_MARKER,
                input_alt=alt,
                record_index=binding.record,
                allele_records=None,
                split_site=None,
            )
        )
    return views


# The sources that read a call by its rsID, and of those the ones that need
# one rsID to explain the whole genotype.
_RSID_ALLELE_SOURCES = frozenset({"gwas"})
_RSID_GENOTYPE_SOURCES = frozenset({"pharmgkb", "snpedia"})


def rsid_views(call: Variant) -> list[Variant]:
    """One view of a full call per rsID that names one of its ALTs.

    For a call whose two ALTs two rsIDs name, each view is the person's full
    genotype under one of them, so a source that reads by rsID (the GWAS
    Catalog) finds each and counts each risk allele against the whole
    genotype. A name the identity table rejected gets no view. Empty for any
    other call.
    """
    site = call.split_site
    if site is None or not site.two_rsids or call.rsid_view:
        return []
    views = []
    for rsid in site.usable_rsids:
        view = replace(call, rsid=rsid)
        view.rsid_view = True
        views.append(view)
    return views


def source_reads(source: str, call: Variant) -> bool:
    """Whether ``source`` is given ``call``.

    A full call whose two ALTs two rsIDs name goes once to the sources that
    read it by position; the GWAS Catalog reads its per-rsID views instead
    (``rsid_views``); ClinPGx and SNPedia, which need one rsID to explain
    the genotype, get neither. Every other call goes to every source.
    """
    if call.rsid_view:
        return source in _RSID_ALLELE_SOURCES
    site = call.split_site
    if site is not None and site.two_rsids:
        return source not in _RSID_ALLELE_SOURCES | _RSID_GENOTYPE_SOURCES
    return True
