# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""rsID-less resolution: one step for every command.

Variant callers emit ``ID=.`` (GATK, DeepVariant, DRAGEN), positional
pseudo-IDs (``22:10519265:CA:C``) or vendor IDs. Everything keyed by rsID
(the annotators, the high-value list, PLINK allele coding, extract) needs
the rsID first. This module is the only place that recovers it, so
``analyze``, ``stats``, ``extract`` and ``export plink`` all see the same
result.

``resolve_batch`` runs, in order, on variants whose ``build`` is already
the effective build:

1. ``Variant.ref`` from the identity table, for rsID-carrying calls only
   (ADR-0040). This runs first so ClinVar's REF check can confirm array
   calls. A vendor probe without an rsID never gets a REF from position
   alone, so it stays under ClinVar's no-REF, no-rsID guard.
2. ClinVar position resolution (selected build).
3. Identity-table position resolution (GRCh37 and GRCh38).
4. gnomAD position resolution (GRCh38): the full dbSNP rsID universe for
   pharmacogenomic / GWAS / SNPedia rsIDs ClinVar does not hold.
5. ``Variant.ref`` from gnomAD's rsID coordinates (GRCh38), accepted only
   when the coordinate is the variant's own locus.

An rsID-less call written with padding bases (``GC>AC``) that these steps
leave unnamed goes through them again in its trimmed form (``G>A``, no
left-alignment) and takes only the rsID; the call keeps its spelling
(ADR-0061). A cache row stored in the padded spelling still matches first.

Every resolver applies ``resolve_rsid_at_locus``: exactly one rsID whose
rows explain the user's alleles, abstain otherwise. A resolved variant
keeps its pre-resolution ID in ``Variant.original_rsid`` (debug only).
Variants no resolver can place pass through unchanged.

Build detection cannot use this step (resolution needs the build); it
votes on rsID-less records by position instead (``utils.build_detect``).
"""

from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING, Any, cast

from allelix.annotators.base import variant_locus
from allelix.models import NO_CALL_MARKER
from allelix.parsers.split_site import bind_alleles
from allelix.utils.allele import resolve_rsid_at_locus, trim_allele_pair
from allelix.utils.build_detect import BUILD_GRCH37, BUILD_GRCH38

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Iterator, Mapping

    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.naming_chain import Named, RecordIn
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.models import Variant

# Resolved rsID -> the (chrom, pos, ref, alt) it was resolved at, for the
# annotated-VCF writer's ALLELIX_ORIGINAL_ID and position-keyed lookups.
ResolvedCoords = dict[str, tuple[str, int, str, str]]

_IDENTITY_BUILDS: frozenset[str] = frozenset({BUILD_GRCH37, BUILD_GRCH38})

# Variants per resolver round trip when streaming.
_BATCH_SIZE = 1000


class BatchLookups:
    """One source's answers for one batch, so each key is read from the source once.

    Each memoized lookup is keyed per item (a locus, a position, an rsID, a
    variant key) and returns exactly the source's answer for the items asked:
    the source answers each item alone (its rows for a locus do not depend on
    the other loci of a query), so the answer for a set is the union of the
    answers for its items. Readiness is read once per batch. Every other
    attribute is the source's own.
    """

    def __init__(self, source: object) -> None:
        self._source: Any = source
        self._ready: bool | None = None
        self._build_ready: dict[str, bool] = {}
        self._memo: dict[str, tuple[set, dict]] = {}

    @classmethod
    def of(cls, source: object) -> object:
        """``source`` wrapped for one batch (None stays None, a wrapped source stays as it is)."""
        if source is None or isinstance(source, BatchLookups):
            return source
        return cls(source)

    def __getattr__(self, name: str) -> object:
        return getattr(self._source, name)

    def is_ready(self) -> bool:
        if self._ready is None:
            self._ready = bool(self._source.is_ready())
        return self._ready

    def build_ready(self, build: str) -> bool:
        if build not in self._build_ready:
            self._build_ready[build] = bool(self._source.build_ready(build))
        return self._build_ready[build]

    def _each(
        self, method: str, items: set, ask: Callable[[set], dict], tag: object = None
    ) -> dict:
        asked, answers = self._memo.setdefault(f"{method}:{tag}", (set(), {}))
        if not asked:
            # the batch's first ask of this kind: the source's own answer, kept
            got = ask(items)
            asked |= items
            answers.update(got)
            return dict(got)
        missing = items - asked
        if missing:
            answers.update(ask(missing))
            asked |= missing
        return {x: answers[x] for x in items if x in answers}

    def alleles_at_loci(self, build: str, loci: set) -> dict:
        return self._each(
            "alleles_at_loci",
            loci,
            lambda m: self._source.alleles_at_loci(build, m),
            build,
        )

    def placements(self, rsids: set) -> dict:
        return self._each("placements", rsids, self._source.placements)

    def bulk_resolve_rsids_from_positions(self, positions: set) -> dict:
        return self._each(
            "positions",
            positions,
            self._source.bulk_resolve_rsids_from_positions,
        )

    def alleles_at(self, keys: set, build: str) -> dict:
        return self._each("alleles_at", keys, lambda m: self._source.alleles_at(m, build), build)


def resolve_batch(
    variants: list[Variant],
    *,
    clinvar: ClinVarAnnotator | None,
    gnomad: GnomadAnnotator | None,
    identity: RsidIdentityAnnotator | None = None,
    resolved_coords: ResolvedCoords | None = None,
) -> None:
    """Populate ``ref`` and stamp ``rsid`` in place on one batch (see module docstring).

    ``variants`` must already carry their effective ``build``. Sources
    that are None or not ready are skipped. Resolved coordinates are
    added to ``resolved_coords`` when given.

    A split site's full call (an exact pair, or a merged ``1/2`` record) is
    named per ALT by ``parsers.split_site.bind_alleles``: each record keeps
    the rsID it names, and an ALT whose record names none is looked up alone.
    The call stays the person's full genotype; two different rsIDs name one
    ALT each.
    """
    if not variants:
        return
    # One batch reads each position from each source once: resolution and the
    # naming chain share the answers (``BatchLookups``).
    clinvar = cast("ClinVarAnnotator | None", BatchLookups.of(clinvar))
    gnomad = cast("GnomadAnnotator | None", BatchLookups.of(gnomad))
    identity = cast("RsidIdentityAnnotator | None", BatchLookups.of(identity))
    # Each call's rsID as the file gave it, before any lookup, for the naming chain;
    # and, read once per call, whether the chain alone sets it and its plain ALT.
    before: dict[int, str] = {}
    final: list[Variant] = []
    rest: list[Variant] = []
    alone: dict[int, str] = {}
    for v in variants:
        before[id(v)] = v.rsid
        alt, chain_final = _plain_call(v, v.rsid)
        if alt is not None:
            alone[id(v)] = alt
        (final if chain_final and CHAIN_FINAL else rest).append(v)
    # A plain VCF call that carries an ALT is named by the naming chain alone,
    # which sets its rsID whatever the position lookups below would give it:
    # they are skipped for it. One the chain finds to be the whole-call conflict
    # keeps its read rsID there, so it takes the position lookups after the
    # chain, as it took them before it (``_plain_call``).
    plain = alone if FAST_PATH else {}
    if final:
        _resolve_positions(rest, clinvar, gnomad, identity, resolved_coords)
        name_by_chain(
            variants, before, clinvar=clinvar, gnomad=gnomad, identity=identity, alone=plain
        )
        conflicts = [v for v in final if v.naming_conflict]
        if conflicts:
            _resolve_positions(conflicts, clinvar, gnomad, identity, resolved_coords)
        if resolved_coords is not None:
            # the chain's final name of a plain call that had none is a recovered
            # rsID at the call's site, as the position lookups would record it
            for v in final:
                alt = alone.get(id(v))
                if (
                    alt is not None
                    and not v.naming_conflict
                    and v.rsid.startswith("rs")
                    and not before[id(v)].startswith("rs")
                ):
                    resolved_coords.setdefault(
                        v.rsid, (v.chromosome, v.position, (v.ref or "").upper(), alt)
                    )
        return
    _resolve_positions(variants, clinvar, gnomad, identity, resolved_coords)
    name_by_chain(variants, before, clinvar=clinvar, gnomad=gnomad, identity=identity, alone=plain)


# The naming chain alone names a plain VCF call that carries an ALT (``resolve_batch``);
# False runs every call through the position lookups first, as the differential check does.
CHAIN_FINAL = True


def _plain_call(v: Variant, written0: str) -> tuple[str | None, bool]:
    """A call's plain ALT, and whether the naming chain alone sets its rsID, before any lookup.

    The plain ALT: a plain VCF call (no split site, no other record at its
    position, no listed rsIDs) of one record with one real ALT and no written
    rsID, which ``name_plain`` names as the general path would name a site of
    that one record; else None.

    The chain alone sets the rsID of a plain VCF call (one record, no split
    site, not an rsID view, no listed rsIDs) that carries an ALT, unless it is
    the whole-call conflict, which ``resolve_batch`` sends through the position
    lookups afterwards. A no-call, a reference-only call, a split site's call
    and a listed call keep the lookups' rsID where the chain leaves it, so they
    take every step.
    """
    if (
        v.split_site is not None
        or v.rsid_view
        or v.listed_rsids
        or v.record_index is None
        or not v.input_alt
        or v.ref is None
    ):
        return None, False
    ref = v.ref.upper()
    a1, a2 = v.allele1, v.allele2
    final = bool(
        (a1 and a1 != NO_CALL_MARKER and a1.upper() != ref)
        or (a2 and a2 != NO_CALL_MARKER and a2.upper() != ref)
    )
    if v.locus_records or written0.startswith("rs"):
        return None, final
    alt = v.input_alt
    if "," in alt or alt == "*" or alt.startswith("<") or "[" in alt or "]" in alt:
        from allelix.annotators.naming_chain import _real

        alts = _real(alt)
        return (alts[0] if len(alts) == 1 else None), final
    return alt.upper(), final


def _resolve_positions(
    variants: list[Variant],
    clinvar: ClinVarAnnotator | None,
    gnomad: GnomadAnnotator | None,
    identity: RsidIdentityAnnotator | None,
    resolved_coords: ResolvedCoords | None,
) -> None:
    """``resolve_batch``'s position steps, before the naming chain, on ``variants``."""
    if not variants:
        return
    # An ID column listing rsIDs names nothing on its own: a call carrying an
    # ALT (or each ALT of a split site's call) is named by position, as one
    # with no ID is. Where that leaves it unnamed, ``_name_listed`` and
    # ``_name_listed_alleles`` take the first listed rsID the identity table
    # places on the ALT, or, on a single-ALT record whose first listed rsID
    # has no placement itself, that first rsID. A no-call carries no ALT to
    # bind, and keeps the record's first rsID.
    for v in variants:
        if (
            v.listed_rsids
            and v.rsid in v.listed_rsids
            and {v.allele1, v.allele2} - {NO_CALL_MARKER}
        ):
            v.original_rsid = v.original_rsid or v.rsid
            v.rsid = ""
    listed = [v for v in variants if v.listed_rsids and not v.rsid and v.split_site is None]
    bind_alleles(
        variants,
        lambda alone: _resolve_as_written(
            alone,
            clinvar=clinvar,
            gnomad=gnomad,
            identity=identity,
            resolved_coords=resolved_coords,
        ),
    )
    _name_listed_alleles(variants, identity)
    _resolve_as_written(
        variants,
        clinvar=clinvar,
        gnomad=gnomad,
        identity=identity,
        resolved_coords=resolved_coords,
    )
    # A padded record still without an rsID (``GC>AC``, ``CG>CA``) is looked
    # up again in its trimmed form (ADR-0061); the record itself keeps its
    # spelling and takes only the recovered rsID.
    views = {i: view for i, v in enumerate(variants) if (view := _trimmed_view(v)) is not None}
    if not views:
        _name_listed(listed, identity)
        return
    _resolve_as_written(
        list(views.values()),
        clinvar=clinvar,
        gnomad=gnomad,
        identity=identity,
        resolved_coords=resolved_coords,
    )
    for i, view in views.items():
        if view.rsid != variants[i].rsid:
            variants[i].original_rsid = variants[i].rsid
            variants[i].rsid = view.rsid
    _name_listed(listed, identity)


def _name_by_lowest_placement(
    variants: list[Variant],
    identity: RsidIdentityAnnotator | None,
    resolved_coords: ResolvedCoords | None,
) -> None:
    """Name, in place, a call still without an rsID whose ALT the identity table places several on.

    The last step of the order: where no written, listed or single placed
    rsID named the carried ALT, and the identity table places more than one
    rsID on that same ALT, the lowest-numbered of them names it, so the
    choice does not depend on the table's row order. A split site's ALTs are
    named by ``alt_naming``, which applies the same order.
    """
    if identity is None or not identity.is_ready():
        return
    pending = [
        v
        for v in variants
        if not v.rsid.startswith("rs")
        and v.split_site is None
        and not v.rsid_view
        and v.ref is not None
        and (not v.is_no_call or v.is_half_call)
        and v.chromosome
        and v.position > 0
        and v.build in _IDENTITY_BUILDS
    ]
    coords: ResolvedCoords = resolved_coords if resolved_coords is not None else {}
    for build in {v.build for v in pending}:
        group = [v for v in pending if v.build == build]
        rows_at = identity.alleles_at_loci(build, {variant_locus(v) for v in group})
        for v in group:
            rows = rows_at.get(variant_locus(v))
            if not rows:
                continue
            hit = resolve_rsid_at_locus(v.ref, *v.carried_pair, rows, lowest_on_tie=True)
            if hit is None:
                continue
            rsid, pair = hit
            v.original_rsid = v.original_rsid or v.rsid
            v.rsid = rsid
            if pair is not None:
                coords[rsid] = (v.chromosome, v.position, *pair)


def _name_listed_alleles(variants: list[Variant], identity: RsidIdentityAnnotator | None) -> None:
    """Name, in place, each unnamed ALT of a split-site call whose record lists rsIDs.

    The per-ALT form of ``_name_listed``: where the position lookup left an
    ALT unnamed because several listed rsIDs explain it, the first listed rsID
    the identity table places on that ALT names it. Each ALT is chosen on its
    own; one listed name never names both ALTs unless the table places it on
    both. A FULL call then takes the lower-numbered of its names, as
    ``bind_alleles`` does; a HALF call takes only its own record's binding.
    """
    from allelix.parsers.split_site import Outcome, _rsid_number
    from allelix.parsers.vcf import _listed_rsids

    sites = [v for v in variants if v.split_site is not None and not v.rsid_view]
    wanted: dict[int, tuple[str, ...]] = {}
    for v in sites:
        site = v.split_site
        assert site is not None
        raw = {r.index: (r.raw_id, r.alt) for r in site.records}
        for binding in site.alleles:
            if not binding.rsid and binding.record in raw:
                listed = _listed_rsids(*raw[binding.record])
                if listed:
                    wanted[id(binding)] = listed
    if not wanted or identity is None or not identity.is_ready():
        return
    rows = identity.placements({r for names in wanted.values() for r in names})
    for v in sites:
        site = v.split_site
        assert site is not None
        chrom, pos = variant_locus(v)
        ref = (v.ref or "").upper()
        named = False
        for binding in site.alleles:
            names = wanted.get(id(binding), ())
            if not names:
                continue
            target = trim_allele_pair(pos, ref, binding.alt.upper())
            for name in names:
                if any(
                    str(c) == chrom
                    and at
                    and r
                    and a
                    and trim_allele_pair(at, r.upper(), a.upper()) == target
                    for c, at, r, a in (
                        (row[0], *(row[1:4] if v.build == BUILD_GRCH37 else row[4:7]))
                        for row in rows.get(name, ())
                    )
                ):
                    binding.rsid, binding.source = name, "position"
                    named = True
                    break
        if not named or not site.rsids:
            continue
        if site.outcome is Outcome.HALVES:
            # A half call is its own record's: only that record's binding on
            # its own ALT names it, never the site's other names. A merged
            # record carries a binding per ALT, so its half call takes the one
            # on its own ALT.
            on_record = [b for b in site.alleles if b.record == v.record_index]
            if len(on_record) > 1:
                mine = {a.upper() for a in (v.allele1, v.allele2)}
                on_record = [b for b in on_record if b.alt.upper() in mine]
            own = [b.rsid for b in on_record if b.rsid.startswith("rs") and not b.rejected]
            name = own[0] if own else ""
        else:
            name = min(site.rsids, key=_rsid_number)
        if name and v.rsid != name:
            v.original_rsid = v.original_rsid or v.rsid
            v.rsid = name


def _name_listed(calls: list[Variant], identity: RsidIdentityAnnotator | None) -> None:
    """Name, in place, a listed-ID call that the position lookup left without an rsID.

    Two cases, and only these:

    - listed rsIDs the identity table places on the called ALT, where the
      lookup could not choose one: the first of them (list order);
    - none placed on the called ALT, on a single-ALT record read on its own
      (not a split site), and the first
      listed rsID itself has no identity placement on this build (or there
      is no identity table): that first rsID, as 2.7.1 read it
      (``Variant.listed_fallback``). The table placing the first rsID
      elsewhere proves it wrong, and the call then stays without a name; a
      later listed rsID placed elsewhere proves nothing about the first.

    Any other call stays without a name (``listed_rsid_unnamed``), a
    multi-ALT record or a split site's call among them: nothing says which
    listed rsID belongs to which ALT, and the first for every ALT is the
    old wrong binding.
    """
    calls = [v for v in calls if not v.rsid.startswith("rs")]
    if not calls:
        return
    ready = identity is not None and identity.is_ready()
    rows = (
        identity.placements({r for v in calls for r in v.listed_rsids})
        if ready and identity is not None
        else {}
    )
    for v in calls:
        chrom, pos = variant_locus(v)
        ref = (v.ref or "").upper()
        # the record's real ALTs: a symbolic ALT (<NON_REF>, <*>) or * is not one
        record_alts = [
            a.upper()
            for a in (v.input_alt or "").split(",")
            if a and not a.startswith("<") and a != "*"
        ]
        called = {a.upper() for a in (v.allele1, v.allele2)} - {NO_CALL_MARKER, ref}
        placed_on_called, placed = [], set()
        for name in v.listed_rsids:
            for row_chrom, pos37, ref37, alt37, pos38, ref38, alt38 in rows.get(name, ()):
                at, r, a = (
                    (pos37, ref37, alt37) if v.build == BUILD_GRCH37 else (pos38, ref38, alt38)
                )
                if not at or not r or not a:
                    continue
                placed.add(name)
                if str(row_chrom) != chrom:
                    continue
                site = trim_allele_pair(at, r.upper(), a.upper())
                if any(site == trim_allele_pair(pos, ref, x) for x in called):
                    placed_on_called.append(name)
                    break
        if placed_on_called:
            v.rsid = placed_on_called[0]
        elif (
            len(record_alts) == 1
            and v.listed_rsids[0] == v.original_rsid
            and v.original_rsid not in placed
        ):
            v.rsid = v.original_rsid
            v.listed_fallback = True


def _resolve_as_written(
    variants: list[Variant],
    *,
    clinvar: ClinVarAnnotator | None,
    gnomad: GnomadAnnotator | None,
    identity: RsidIdentityAnnotator | None,
    resolved_coords: ResolvedCoords | None,
) -> None:
    """``resolve_batch``'s steps 1-5 on the calls as given."""
    coords: ResolvedCoords = resolved_coords if resolved_coords is not None else {}
    identity_ready = identity is not None and identity.is_ready()
    gnomad_ready = gnomad is not None and gnomad.is_ready()
    if identity_ready:
        assert identity is not None
        _populate_ref_from_identity(identity, variants)
    if clinvar is not None:
        # bulk_resolve_rsids skips any build whose cache is missing or not
        # ready for this version.
        rsidless = [v for v in variants if not v.rsid.startswith("rs")]
        if rsidless:
            for (chrom, pos, ref, alt), rsid in clinvar.bulk_resolve_rsids(rsidless).items():
                coords[rsid] = (chrom, pos, ref, alt)
    if identity_ready:
        assert identity is not None
        _resolve_from_identity(identity, variants, coords)
    if gnomad_ready:
        assert gnomad is not None
        _resolve_from_gnomad(gnomad, variants, coords, identity if identity_ready else None)
        _populate_ref_from_gnomad(gnomad, variants)


def resolve_rsidless(
    variants: Iterable[Variant],
    *,
    clinvar: ClinVarAnnotator | None,
    gnomad: GnomadAnnotator | None,
    identity: RsidIdentityAnnotator | None = None,
    resolved_coords: ResolvedCoords | None = None,
    batch_size: int = _BATCH_SIZE,
) -> Iterator[Variant]:
    """Stream ``variants`` through ``resolve_batch`` in batches, preserving order.

    For command paths that consume a parser iterator (``stats``, ``extract``,
    ``export plink``). Each variant must carry its effective ``build``.
    """
    batch: list[Variant] = []
    for variant in variants:
        batch.append(variant)
        if len(batch) >= batch_size:
            resolve_batch(
                batch,
                clinvar=clinvar,
                gnomad=gnomad,
                identity=identity,
                resolved_coords=resolved_coords,
            )
            yield from batch
            batch = []
    resolve_batch(
        batch, clinvar=clinvar, gnomad=gnomad, identity=identity, resolved_coords=resolved_coords
    )
    yield from batch


def _trimmed_view(v: Variant) -> Variant | None:
    """An rsID-less VCF call without its padding bases, for lookup only (ADR-0061).

    Each carried non-reference allele is trimmed against REF
    (``trim_allele_pair``: shared suffix, then prefix, keeping an indel's
    anchor; no left-alignment). The view exists when they all land on one
    position and REF that differs from the record's, so ``GC>AC``,
    ``CG>CA`` and ``CGC>CAC`` are looked up as ``G>A``. A named call, a
    call whose REF did not come from the input, a reference-only call and
    a call mixing two frames give None.
    """
    if v.rsid.startswith("rs") or not v.ref_from_input or v.ref is None or len(v.ref) == 1:
        return None
    frames: set[tuple[int, str]] = set()
    trimmed: dict[str, str] = {}
    for allele in {v.allele1, v.allele2} - {NO_CALL_MARKER, v.ref}:
        position, ref, alt = trim_allele_pair(v.position, v.ref, allele)
        frames.add((position, ref))
        trimmed[allele] = alt
    if len(frames) != 1:
        return None
    ((position, ref),) = frames
    if (position, ref) == (v.position, v.ref):
        return None
    trimmed[v.ref] = ref
    return replace(
        v,
        position=position,
        ref=ref,
        allele1=trimmed.get(v.allele1, v.allele1),
        allele2=trimmed.get(v.allele2, v.allele2),
    )


def _populate_ref_from_identity(identity: RsidIdentityAnnotator, variants: list[Variant]) -> None:
    """Set ``Variant.ref`` from the identity table's REF for the call's own rsID.

    Only for calls that carry an rsID, only from the identity rows of that
    rsID at the variant's locus, and only when those rows give a single REF
    of the call's shape: single-base for single-base calls (an indel row's
    anchor REF can share the position), any length otherwise.

    A call whose rsID the identity table does not hold (a withdrawn or
    merged ID) gets no REF, even when another rsID's rows sit at the same
    position: nothing confirms that the other rsID is the same variant.
    Such a call keeps ``ref`` None, and ClinVar matches it by locus only
    when ClinVar holds its rsID.

    The alleles of those rows that are SNVs (REF and ALT one base each) are
    added to the call's ``allele_evidence``; an indel row's
    one-base side says nothing about SNV alleles. ClinVar uses that evidence,
    with its own rows of the rsID, to decide whether another rsID's row at
    the locus may match the call. REF is filled as before.

    A call without an rsID (array vendor probes such as 23andMe
    ``i5000123``) never gets a REF from position alone. The REF at a locus
    says nothing about which strand the vendor reported the probe's alleles
    on, so with an inferred REF the strand-aware ClinVar match would accept
    the complement of a homozygous-reference call as a homozygous
    pathogenic genotype. Keeping ``ref`` None leaves such probes under
    ClinVar's no-REF, no-rsID guard and out of every position resolver.
    """
    pending = [
        v
        for v in variants
        if v.ref is None
        and v.rsid.startswith("rs")
        and v.chromosome
        and v.position > 0
        and v.build in _IDENTITY_BUILDS
    ]
    for build in {v.build for v in pending}:
        group = [v for v in pending if v.build == build]
        rows_at = identity.alleles_at_loci(build, {variant_locus(v) for v in group})
        for v in group:
            own = [
                (ref, alt)
                for ref, alt, rsid in rows_at.get(variant_locus(v), [])
                if rsid == v.rsid
            ]
            refs = {ref for ref, _alt in own}
            if len(v.allele1) <= 1 and len(v.allele2) <= 1:
                refs = {r for r in refs if len(r) == 1}
                v.allele_evidence = (v.allele_evidence or frozenset()) | _snv_alleles(own)
            if len(refs) == 1:
                v.ref = next(iter(refs))


def _snv_alleles(rows: Iterable[tuple[str, str]]) -> frozenset[str]:
    """The bases of the (REF, ALT) rows that are SNVs; an indel row is no evidence."""
    return frozenset(
        a.upper() for ref, alt in rows if len(ref) == 1 and len(alt) == 1 for a in (ref, alt)
    )


def _resolve_from_identity(
    identity: RsidIdentityAnnotator, variants: list[Variant], coords: ResolvedCoords
) -> None:
    """Stamp rsIDs on rsID-less calls from the identity table (ADR-0040)."""
    pending = [
        v
        for v in variants
        if not v.rsid.startswith("rs")
        and v.ref is not None
        and (not v.is_no_call or v.is_half_call)
        and v.chromosome
        and v.position > 0
        and v.build in _IDENTITY_BUILDS
    ]
    for build in {v.build for v in pending}:
        group = [v for v in pending if v.build == build]
        rows_at = identity.alleles_at_loci(build, {variant_locus(v) for v in group})
        for v in group:
            rows = rows_at.get(variant_locus(v))
            if not rows:
                continue
            hit = resolve_rsid_at_locus(v.ref, *v.carried_pair, rows)
            if hit is None:
                continue
            rsid, pair = hit
            # Same audit stash as the ClinVar resolver. Debug-only.
            v.original_rsid = v.rsid
            v.rsid = rsid
            if pair is not None:
                coords[rsid] = (v.chromosome, v.position, *pair)


def _resolve_from_gnomad(
    gnomad: GnomadAnnotator,
    variants: list[Variant],
    coords: ResolvedCoords,
    identity: RsidIdentityAnnotator | None = None,
) -> None:
    """Stamp rsIDs from gnomAD's position index on GRCh38 calls still rsID-less.

    A call with no REF is skipped: nothing would confirm that the gnomAD
    row at the position is the same variant (array vendor probes). A row
    holding several rsIDs (``rs1;rs2``) names its ALT by one of them: an rsID
    the identity table places elsewhere is dropped, then the call's first
    listed rsID among the rest names it, else the lowest-numbered.
    """
    pending = [
        v
        for v in variants
        if v.build == BUILD_GRCH38 and not v.rsid.startswith("rs") and v.ref is not None
    ]
    positions = {
        (v.chromosome, v.position)
        for v in pending
        if (not v.is_no_call or v.is_half_call) and v.chromosome and v.position > 0
    }
    if not positions:
        return
    gnomad_rows = gnomad.bulk_resolve_rsids_from_positions(positions)
    shared = {
        rsid
        for rows in gnomad_rows.values()
        for ref, alt, rsid in rows
        if sum(1 for r, a, _x in rows if (r, a) == (ref, alt)) > 1
    }
    places: Mapping[str, frozenset[tuple[str, int, str, str]]] = {}
    if identity is not None and shared:
        from allelix.annotators.naming_chain import _placements

        places = _placements(identity, shared, BUILD_GRCH38)
    for v in pending:
        rows = gnomad_rows.get((v.chromosome, v.position))
        if not rows:
            continue
        rows = _one_name_per_row(v, rows, places)
        hit = resolve_rsid_at_locus(v.ref, *v.carried_pair, rows, lowest_on_tie=True)
        if hit is None:
            continue
        rsid, pair = hit
        # Same audit stash as the ClinVar resolver
        # (clinvar.py:bulk_resolve_rsids). Debug-only.
        v.original_rsid = v.rsid
        v.rsid = rsid
        if pair is not None:
            coords[rsid] = (v.chromosome, v.position, *pair)


def _one_name_per_row(
    v: Variant,
    rows: list[tuple[str, str, str]],
    places: Mapping[str, frozenset[tuple[str, int, str, str]]],
) -> list[tuple[str, str, str]]:
    """``rows`` with each gnomAD row that held several rsIDs reduced to its usable ones.

    An rsID the identity table places elsewhere is dropped; where the call
    lists rsIDs, the first listed among the rest is kept alone. The lowest of
    what remains is taken by ``resolve_rsid_at_locus`` (``lowest_on_tie``).
    """
    from allelix.annotators.naming_chain import placed_elsewhere

    by_allele: dict[tuple[str, str], list[str]] = {}
    for ref, alt, rsid in rows:
        by_allele.setdefault((ref, alt), []).append(rsid)
    out: list[tuple[str, str, str]] = []
    for (ref, alt), names in by_allele.items():
        if len(names) > 1:
            at, t_ref, t_alt = trim_allele_pair(v.position, ref.upper(), alt.upper())
            allele = (v.chromosome, at, t_ref, t_alt)
            names = [x for x in names if not placed_elsewhere(places.get(x), allele, {allele})]
            listed = [x for x in v.listed_rsids if x in names]
            if listed:
                names = listed[:1]
        out.extend((ref, alt, x) for x in names)
    return out


def _populate_ref_from_gnomad(gnomad: GnomadAnnotator, variants: list[Variant]) -> None:
    """GRCh38 ``Variant.ref`` fallback from gnomAD's rsID coordinates.

    Accepted only when the coordinate is the variant's own locus and its
    REF is unique there. gnomAD's SNV alleles of the rsID at the locus are
    added to ``allele_evidence``, after the identity step. Variants
    no source covers keep ``ref=None`` and degrade gracefully (direct match,
    no strand flip).
    """
    need_ref = {
        v.rsid
        for v in variants
        if v.build == BUILD_GRCH38 and v.ref is None and v.rsid.startswith("rs")
    }
    if not need_ref:
        return
    coord_map = gnomad.bulk_resolve_coordinates(need_ref)
    for v in variants:
        if v.build != BUILD_GRCH38 or v.ref is not None:
            continue
        here = [
            (ref, alt)
            for chrom, pos, ref, alt in coord_map.get(v.rsid, [])
            if (chrom, pos) == variant_locus(v)
        ]
        # gnomAD's rows of the call's own rsID are allele evidence too.
        if len(v.allele1) <= 1 and len(v.allele2) <= 1:
            v.allele_evidence = (v.allele_evidence or frozenset()) | _snv_alleles(here)
        refs = {ref for ref, _alt in here}
        if len(refs) == 1:
            v.ref = refs.pop()


def _records_of(v: Variant, written0: str) -> list:
    """The input records behind a VCF call, as the naming chain reads them.

    [] for any other call.
    """
    from allelix.annotators.naming_chain import RecordIn, _real
    from allelix.parsers.vcf import _listed_rsids

    chrom, _pos = variant_locus(v)
    site = v.split_site
    if site is not None and site.records:
        out = []
        for r in site.records:
            listed = _listed_rsids(r.raw_id, r.alt)
            out.append(
                RecordIn(
                    r.index,
                    chrom,
                    site.position,
                    r.ref,
                    _real(r.alt),
                    "" if listed else r.written_id,
                    tuple(listed),
                )
            )
        return out
    if v.record_index is None or not v.input_alt or v.ref is None:
        return []
    listed = tuple(v.listed_rsids)
    return [
        RecordIn(
            v.record_index,
            chrom,
            v.position,
            v.ref,
            _real(v.input_alt),
            "" if listed else (written0 if written0.startswith("rs") else ""),
            listed,
        )
    ]


def _reference_half(v: Variant) -> bool:
    """A VCF call that carries no ALT beside a missing allele (``0/.``, ``.|0``)."""
    ref = (v.ref or "").upper()
    return v.is_half_call and not any(
        a and a != NO_CALL_MARKER and a.upper() != ref for a in (v.allele1, v.allele2)
    )


def name_by_chain(
    variants: list[Variant],
    before: dict[int, str],
    *,
    clinvar: ClinVarAnnotator | None,
    gnomad: GnomadAnnotator | None,
    identity: RsidIdentityAnnotator | None,
    alone: dict[int, str] | None = None,
) -> None:
    """Name, in place, every VCF call's ALTs by the single naming chain (``naming_chain``).

    ``before`` holds each call's rsID as the file gave it, before any lookup.
    Each call gets ``naming`` (every real ALT of every record behind it); a
    split-site call's bindings and ``alt_names``, a multi-ALT record's
    ``alt_names``, and the call's ``rsid`` follow from it: a plain call's rsID
    is its ALT's name; a full call's, of its carried ALTs' names, the one, or
    the lower-numbered of two; a half call's, its own record's ALT's name. A
    call with no name keeps the ID it was read with. ``alone`` holds, by
    ``id``, each plain call's ALT as ``resolve_batch`` read it; without it,
    each call is read here.
    """
    from allelix.annotators.naming_chain import name_plain, name_records

    plain: dict[str, list[tuple[Variant, str]]] = {}
    calls = []
    for v in variants:
        if v.rsid_view:
            continue
        if _reference_half(v):
            # a VCF call that carries no ALT beside a missing allele is named as the same record
            # called 0/0 is: by the rsID its ID column gives (the first, for a list), never by the
            # chain; its genotype stays a half call
            if not v.rsid.startswith("rs") and v.listed_rsids:
                v.rsid = v.listed_rsids[0]
            continue
        written0 = before.get(id(v), "")
        if alone is not None:
            alt = alone.get(id(v))
        else:
            alt = _alone_alt(v, written0) if FAST_PATH else None
        if alt is not None:
            plain.setdefault(v.build, []).append((v, alt))
        elif recs := _records_of(v, written0):
            calls.append((v, recs))
    for build, singles in plain.items():
        items = [
            (v.record_index, variant_locus(v)[0], v.position, v.ref, alt) for v, alt in singles
        ]
        names = name_plain(
            items,  # type: ignore[arg-type]  # _alone_alt checked the index and REF
            build,
            clinvar=clinvar,
            identity=identity,
            gnomad=gnomad,
        )
        for (w, alt), name in zip(singles, names, strict=True):
            w.naming = {(w.record_index, alt): name}
            _apply_alone(w, alt, name, before.get(id(w), w.rsid))
    by_build: dict[str, list] = {}
    for v, recs in calls:
        by_build.setdefault(v.build, []).append((v, recs))
    for build, group in by_build.items():
        # a call of one merged record is also named as its copied-ID split form, one one-ALT
        # record per ALT at one site, as bcftools and vt write it: the identity guard judges
        # each split record by that form's names (``_whole_call_conflict``)
        lone = {i: r for i, (v, recs) in enumerate(group) if (r := _merged_own(v, recs))}
        merged = list(lone)
        results = name_records(
            [_with_siblings(v, recs) for v, recs in group]
            + [_with_siblings(group[i][0], _split_form(lone[i])) for i in merged],
            build,
            clinvar=clinvar,
            identity=identity,
            gnomad=gnomad,
        )
        split_named = dict(zip(merged, (n for _f, n in results[len(group) :]), strict=True))
        for i, ((v, recs), (_facts, named)) in enumerate(zip(group, results, strict=False)):
            v.naming = named
            _apply_names(v, recs, named, before.get(id(v), v.rsid), split_named.get(i))


# The one-record fast path (``name_alone``); False names every call by the general path, as
# the equality check of the two does.
FAST_PATH = True


def _alone_alt(v: Variant, written0: str) -> str | None:
    """The ALT of a call ``name_plain`` names, else None (``_plain_call``)."""
    if v.rsid_view:
        return None
    return _plain_call(v, written0)[0]


def _apply_alone(v: Variant, alt: str, named: Named, before: str) -> None:
    """``_apply_names`` for a call ``name_alone`` named: one record and ALT, no rsID of its own."""
    carried = [a.upper() for a in (v.allele1, v.allele2) if a and a != NO_CALL_MARKER]
    # the whole-call conflict, as ``_whole_call_conflict`` reads a plain call with no written
    # rsID: ClinVar's own or a recovered (gnomAD) rsID for the ALT foreign to the call (placed,
    # and at no placement its locus); the table's own placement of another rsID on the ALT does
    # not save it
    conflict = alt in carried and _found_name_foreign(named)
    v.naming_conflict = conflict
    v.naming_kept = {}
    if conflict:
        # a conflict call's ALT is named by nothing, on any surface
        v.naming = {(v.record_index, alt): _unnamed(named)}
        return
    if not any(a != (v.ref or "").upper() for a in carried):
        return
    new = named.rsid or ("" if before.startswith("rs") else before)
    if v.rsid != new:
        v.original_rsid = v.original_rsid or v.rsid
        v.rsid = new


def _with_siblings(v: Variant, recs: list) -> list:
    """``recs`` and every other record the parser read at the call's position (``locus_records``).

    A call is named with every record at its position, a reference-only or
    no-call sibling too, so its ALTs' names do not depend on another record's
    genotype; CSQ names an uncalled record the same way. A record that changes
    other reference bases than the call's (a compound haplotype, whatever its
    genotype) is named on its own, as 2.7.1 named it.
    """
    if not v.locus_records or not recs:
        return recs
    from allelix.annotators.naming_chain import RecordIn, _real
    from allelix.parsers.split_site import disjoint_records
    from allelix.parsers.vcf import _listed_rsids, _rs_id

    seen = {r.index for r in recs}
    out = list(recs)
    own = [(r.ref, ",".join(r.alts)) for r in recs if r.alts]
    for index, ref, alt_field, raw_id in v.locus_records:
        alts = _real(alt_field)
        if index in seen or not alts:
            continue
        if own and all(disjoint_records(o, (ref, ",".join(alts))) for o in own):
            continue
        seen.add(index)
        listed = tuple(_listed_rsids(raw_id, alt_field))
        written = "" if listed else _rs_id(raw_id)
        out.append(
            RecordIn(
                index,
                recs[0].chromosome,
                recs[0].position,
                ref,
                alts,
                written if written.startswith("rs") else "",
                listed,
            )
        )
    return sorted(out, key=lambda r: r.index)


def _merged_own(v: Variant, recs: list) -> RecordIn | None:
    """The call's record where the call is one merged record of several ALTs, else None."""
    return recs[0] if len(recs) == 1 and len(recs[0].alts) > 1 else None


def _apply_names(
    v: Variant, recs: list, named: dict, before: str, split_named: dict | None = None
) -> None:
    from allelix.annotators.naming_chain import rsid_order
    from allelix.parsers.split_site import Outcome

    carried = [a.upper() for a in (v.allele1, v.allele2) if a and a != NO_CALL_MARKER]
    conflict, partial = _whole_call_conflict(v, recs, named, split_named)
    # a record that is the conflict names nothing for the ALTs the call carries, on any surface
    # (CSQ included); a rejected rsID it carried stays on its binding, marked rejected
    whole = {r.index for r in recs} if conflict else set()
    lost = {(record, alt.upper()) for record, alt in partial}
    for key in [
        k
        for k in named
        if (k[0] in whole or (k[0], k[1].upper()) in lost) and k[1].upper() in carried
    ]:
        named[key] = _unnamed(named[key])
    v.naming_conflict_alts = frozenset(alt for (_record, alt) in lost if alt in carried)
    site = v.split_site
    if site is not None and site.records:
        by_record = {r.index: r for r in recs}
        for b in site.alleles:
            r = by_record.get(b.record)
            if r is None:
                continue
            if site.outcome is Outcome.HALVES and b.record != v.record_index:
                # the site's bindings are shared: a half call binds only its own
                # record's ALT, so one half call's conflict never clears another's
                continue
            alt = r.alts[0] if len(r.alts) == 1 else b.alt.upper()
            n = named.get((b.record, alt))
            if n is None:
                continue
            if (b.record, alt.upper()) in lost:
                # the record is the conflict on its own: its ALT's rejected rsID stays on the
                # binding, marked rejected, so the site is still a two-name site (the guard
                # keeps ClinPGx and SNPedia off) and the name is never looked up or stamped
                foreign = sorted(
                    (n.clinvar_rejected | set(n.rejected)) & n.foreign, key=rsid_order
                )
                b.rsid, b.source, b.rejected = (
                    (foreign[0], "position", True) if foreign else ("", "", False)
                )
            elif n.rsid and not conflict:
                # ClinVar's own rsID placed only on another ALT of the site still names its
                # ALT (ADR-0063's amendment); only its position-found binding is dropped
                b.rsid, b.source, b.rejected = (
                    n.rsid,
                    "written" if n.source in ("written", "listed") else "position",
                    n.rsid in n.foreign,
                )
            elif r.written and n.rejected.get(r.written) == "written":
                # the record's rejected written rsID: kept on its binding, marked
                # rejected, so it is never looked up or stamped; the ALT's name
                # (``alt_names``) is the chain's, here none
                b.rsid, b.source, b.rejected = r.written, "written", True
            else:
                b.rsid, b.source, b.rejected = "", "", False
        v.alt_names = {
            b.alt.upper(): named[
                (
                    b.record,
                    by_record[b.record].alts[0]
                    if len(by_record[b.record].alts) == 1
                    else b.alt.upper(),
                )
            ].rsid
            for b in site.alleles
            if b.record in by_record
        }
        if site.outcome is Outcome.HALVES:
            mine = [
                b.rsid
                for b in site.alleles
                if b.record == v.record_index
                and b.alt.upper() in carried
                and b.rsid
                and not b.rejected
            ]
            name = mine[0] if mine else ""
        else:
            names = sorted(
                {
                    b.rsid
                    for b in site.alleles
                    if b.rsid and not b.rejected and b.alt.upper() in carried
                },
                key=rsid_order,
            )
            name = names[0] if names else ""
    else:
        (r,) = recs
        if len(r.alts) > 1:
            v.alt_names = {alt: named[(r.index, alt)].rsid for alt in r.alts}
            names = sorted(
                {
                    named[(r.index, a)].rsid
                    for a in carried
                    if (r.index, a) in named and named[(r.index, a)].rsid
                },
                key=rsid_order,
            )
            name = names[0] if names else ""
        else:
            name = named[(r.index, r.alts[0])].rsid if r.alts else ""
    v.naming_conflict = conflict
    # A written rsID is valid, and kept in the ID column, unless it is rejected
    # for every ALT the record calls (every ALT, where it calls none): placed on
    # another called ALT of the record is still that ALT's name
    v.naming_kept = {
        rec.index: rec.written
        for rec in recs
        if rec.written
        and not all(
            (n := named.get((rec.index, alt))) is not None and rec.written in n.rejected
            for alt in ([a for a in rec.alts if a in carried] or rec.alts)
        )
    }
    if conflict:
        # the whole call is the conflict (ADR-0063, ``_whole_call_conflict``): the identity
        # guard withholds it, and its carried ALTs are named by nothing, CSQ included
        return
    if not any(a != (v.ref or "").upper() for a in carried):
        # a call carrying no ALT (a no-call, REF only) has nothing to name: it keeps
        # the ID it was read with, as extract reads it (ADR-0054)
        return
    new = name or ("" if before.startswith("rs") else before)
    if v.rsid != new:
        v.original_rsid = v.original_rsid or v.rsid
        v.rsid = new


def _found_name_foreign(n: Named) -> bool:
    """Whether a found name makes the call the conflict.

    It does where ClinVar's own rsID for the ALT is placed at another locus, or where none of a
    recovered (gnomAD) row's rsIDs survives and one of them is placed at another locus.
    ClinVar's own rsID is judged by its own placement (ADR-0063); a recovered row by the list
    rule every source follows: its first rsID not rejected names the call, and only where none
    survives is the call the conflict. Foreign is the one locus rule: placed, and at no placement
    the call's locus.
    """
    clinvar = set(n.clinvar_rejected) & n.foreign
    gnomad = {r for r, s in n.rejected.items() if s == "gnomad"} & n.foreign
    # a recovered row is the conflict only where no other name (the table's placement, ClinVar's
    # own valid rsID) names the call, as 2.7.1
    return bool(clinvar) or (
        bool(gnomad) and not n.gnomad and n.source not in ("identity", "clinvar")
    )


def _unnamed(n: Named) -> Named:
    """``n`` with no name: a conflict record's ALT, its rejections kept for the counts."""
    return replace(n, rsid="", source="")


def _conflict_alts(r: RecordIn, named: dict, carried: set[str]) -> set[str]:
    """The ALTs of a record whose call each is the identity conflict alone (ADR-0063, as 2.7.1).

    Rejection belongs to a source and an ALT: each ALT the call carries (every ALT where it carries
    none of the record's) is judged alone, as its split form's record would be:
    - its single written rsID is placed at another locus and rejected for each of its ALTs (then
      every ALT is the conflict);
    - every rsID of its ID column, written or listed, is rejected for the ALT, one of them placed
      at another locus;
    - ClinVar's own rsID for the ALT is placed at another locus, and no written or listed rsID
      survives to name the call, or it is one of the record's own rejected rsIDs; the identity
      table's own placement of another rsID on the ALT does not save the call;
    - a recovered (gnomAD) row for the ALT, none of whose rsIDs survives, has one placed at
      another locus, and no other name (a surviving written or listed rsID, the table's
      placement, ClinVar's own valid rsID) names the call.
    A written or listed rsID that names another ALT of the record (its chain name, or not rejected
    for it) names that ALT only: it is no rejection of this one, and it never saves this ALT where
    its own name fails, as in the record's split forms, which copy the ID column to each record. A
    name rejected only because it is placed on another ALT of the site (a sibling record's) drops
    the name and keeps the call.
    """
    alts = [a for a in r.alts if a in carried] or list(r.alts)
    if r.written and all(
        (n := named.get((r.index, alt))) is not None
        and n.rejected.get(r.written) == "written"
        and r.written in n.foreign
        for alt in r.alts
    ):
        return set(alts)
    ids = [x for x in (r.written, *r.listed) if x]
    out = set()
    for alt in alts:
        n = named.get((r.index, alt))
        if n is None:
            continue

        if ids and all(x in n.rejected for x in ids) and any(x in n.foreign for x in ids):
            out.add(alt)
            continue
        if set(n.clinvar_rejected) & n.foreign & set(ids):
            # ClinVar's own rsID placed at another locus is one of the record's rejected rsIDs
            out.add(alt)
            continue
        survives = any(x not in n.rejected for x in ids)
        if not survives and _found_name_foreign(n):
            out.add(alt)
    return out


def _split_form(r: RecordIn) -> list[RecordIn]:
    """A record's copied-ID split form, as ``bcftools norm -m-`` and ``vt decompose`` write it.

    One record per real ALT, each with the record's index and ID column; a record of one real ALT
    is its own split form.
    """
    if len(r.alts) <= 1:
        return [r]
    return [replace(r, alts=(a,)) for a in r.alts]


def _judged(one: RecordIn, carried: set[str], r: RecordIn) -> bool:
    """Whether a record ``r``'s split record ``one`` is judged for the call.

    It is where it carries an ALT the call carries, or where the call carries none of ``r``'s
    ALTs (then every ALT is judged, as for the record itself).
    """
    return bool(set(one.alts) & carried) or not set(r.alts) & carried


def _record_conflict(r: RecordIn, named: dict, carried: set[str]) -> bool:
    """Whether any ALT the record's call carries is the identity conflict (``_conflict_alts``)."""
    return bool(_conflict_alts(r, named, carried))


def _whole_call_conflict(
    v: Variant, recs: list, named: dict, split_named: dict | None = None
) -> tuple[bool, set[tuple[int, str]]]:
    """The whole-call conflict (ADR-0063), and the (record, ALT) pairs that are the conflict alone.

    Rejection belongs to a source and an ALT. A joined call (a split site's exact pair, or a
    merged record of several ALTs) is the conflict whole where every ALT it carries is the
    conflict (``_conflict_alts``); where only some are, those ALTs are named by nothing and read
    by no source, and the others keep the call (returned as the second item), so a merged record
    reads as its split form. A half call, or one record's call kept whole, is read as its own
    record alone, at any site. A call that carries no ALT beside a missing allele (``0/.``,
    ``.|0``) is not decided here: as the same record called ``0/0``, the identity check on its
    rsID's placements decides it.
    """
    from allelix.parsers.split_site import Outcome

    carried = {a.upper() for a in (v.allele1, v.allele2) if a and a != NO_CALL_MARKER}
    if not carried:
        # a no-call is no call: no source reads it, so no conflict reaches it
        return False, set()
    real = {a.upper() for r in recs for a in r.alts}
    if NO_CALL_MARKER in (v.allele1, v.allele2) and not carried & real:
        # a reference half call carries no ALT: the chain does not decide it; it is decided as
        # the same record called 0/0 is, by the identity check on its rsID's placements
        # (``reports._pipeline._identity_conflicts``)
        return False, set()
    site = v.split_site
    if site is not None and site.outcome not in (Outcome.HALVES, Outcome.FULL_KEPT):
        # every record by its copied-ID split form, as a merged record alone: a merged record
        # judged by that form's names (``split_named``)
        form = split_named if split_named is not None else named
        bad = {
            (r.index, a)
            for r in recs
            if r.alts
            for one in _split_form(r)
            if _judged(one, carried, r)
            for a in _conflict_alts(one, form, carried)
        }
        calls = {(r.index, a) for r in recs for a in r.alts if a in carried}
        if not bad:
            return False, set()
        if calls and calls <= bad:
            return True, set()
        return False, bad & calls
    own = [r for r in recs if r.index == v.record_index] or recs
    r = own[0]
    # a merged record is decided by deciding its copied-ID split form: each ALT as its own
    # one-ALT record with the same ID column, named as that form names it (``split_named``),
    # read back per ALT
    form = split_named if split_named is not None else named
    failing = {
        a
        for one in _split_form(r)
        if _judged(one, carried, r)
        for a in _conflict_alts(one, form, carried)
    }
    # the ALTs judged: those the call carries, or every ALT where it carries none (a 0/0 call);
    # the call is the conflict whole where each of them fails, as every split record would
    judged = [a for a in r.alts if a in carried] or list(r.alts)
    if not failing:
        return False, set()
    if set(judged) <= failing:
        return True, set()
    return False, {(r.index, a) for a in failing}
