# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The normal allele at a reference-carried site without the input build's ClinVar.

ClinPGx and SNPedia treat a homozygous-reference call as a non-finding, and
derive their ``alt`` against the normal allele (ADR-0023). Where the build's
reference itself carries a variant allele (T at F5 rs6025 on GRCh37), the
normal allele is not the REF, and ClinVar's cache for that build says so.
Without that cache, this module answers for those sites only: rsIDs whose
GRCh37 and GRCh38 single-base REFs differ in the rsID identity table. Every
other site is left as it was (no suppression without ClinVar).

REFs that differ are not always a changed reference allele: where the
reference strand was inverted between the assemblies, the two REFs can be
one allele written on opposite strands. Every allele taken from the other
build is therefore written on the input build's strand, through the
identity table's strand relation for the rsID (``strand_relation``), before
it is compared with a call. Where that relation cannot be told (a row
flagged palindromic, or allele sets that fit both readings or neither),
nothing is carried across: GRCh37 input abstains, and GRCh38 input asks
gnomAD (GRCh38's own reading), which is still vetoed whenever co-located
other-build ClinVar evidence contradicts the nomination under both strand
orientations.

The normal allele comes from, in order:

1. the other build's ClinVar, when the two REFs are different alleles and
   it classifies the input build's REF as the variant allele (a row REF =
   other build's REF, ALT = this build's REF as the other build writes
   it): the other build's REF is normal;
2. gnomAD's frequencies at the site: the major allele, among the REF and
   every ALT gnomAD lists, is normal (a tie decides nothing). gnomAD is
   keyed on GRCh38; for GRCh37 input the allele is written on GRCh37's
   strand;
3. otherwise nothing: the site abstains, nothing is suppressed, and the
   abstention is counted.

Which caches the run reads is decided once, at the first call: a chip
makes this call for every rsID, and a readiness check opens the cache.
``prefetch`` decides a batch's sites with one chunked query per source.

GRCh38's REF is never taken as normal on its own evidence: hiding a real
pharmacogenomic finding is worse than showing a normal genotype's row.
"""

from __future__ import annotations

import contextlib
from typing import TYPE_CHECKING, cast

from allelix.annotators.rsid_identity import on_other_strand
from allelix.utils.build_detect import BUILD_GRCH37, BUILD_GRCH38

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator

    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.rsid_identity import ReferenceSite, RsidIdentityAnnotator
    from allelix.models import Variant


class ReferenceCarriedFallback:
    """The ``reference_at`` / ``normal_allele_for`` pair ClinPGx and SNPedia use.

    ClinVar answers whenever it has a readable cache for the call's build;
    otherwise the fallback above does, at reference-carried sites only.
    """

    def __init__(
        self,
        clinvar: ClinVarAnnotator,
        identity: RsidIdentityAnnotator,
        gnomad: GnomadAnnotator,
    ) -> None:
        """Bind the sources; nothing is read until a call needs it."""
        self._clinvar = clinvar
        self._identity = identity
        self._gnomad = gnomad
        self._sites: dict[str, ReferenceSite] | None = None
        self._reads: dict[str, bool] = {}
        self._gnomad_ready: bool | None = None
        self._normal: dict[tuple[str, str], str | None] = {}
        self._abstained: set[tuple[str, str]] = set()
        self._clinvar_generation: int | None = None
        self._batch_depth: int = 0

    @contextlib.contextmanager
    def batch_scope(self) -> Iterator[None]:
        """Check ``ClinVarAnnotator.cache_generation()`` once for the enclosing batch."""
        self._sync_clinvar_generation()
        self._batch_depth += 1
        try:
            yield
        finally:
            self._batch_depth -= 1

    def _sync_clinvar_generation(self) -> None:
        """Invalidate memoized answers whenever ClinVar closes or its backing caches change."""
        if self._batch_depth > 0:
            return
        gen_fn = getattr(self._clinvar, "cache_generation", None)
        if callable(gen_fn):
            gen = gen_fn()
            if self._clinvar_generation != gen:
                self._clinvar_generation = gen
                self._reads.clear()
                self._normal.clear()
                self._abstained.clear()
                self._sites = None
                self._gnomad_ready = None

    def reference_at(self, rsid: str, build: str, locus: tuple[str, int]) -> str | None:
        """The allele a homozygous non-finding call carries at ``locus``, or None."""
        self._sync_clinvar_generation()
        if self._reads_build(build):
            answer = self._clinvar.reference_at(rsid, build, locus)
            vetoed_fn = getattr(self._clinvar, "reference_vetoed_at", None)
            if answer is None and callable(vetoed_fn) and vetoed_fn(rsid, build, locus):
                self._abstained.add((rsid, build))
            return answer
        if not self._placed(rsid, build, locus):
            return None
        return self._normal_for(rsid, build)

    def normal_allele_for(
        self, rsid: str, build: str, locus: tuple[str, int] | None = None
    ) -> str | None:
        """The normal allele where ``build``'s reference carries a variant, or None.

        Without the build's ClinVar, only a call at the reference-differing
        placement itself gets one: the rsID's other placements, and a call
        with no position, keep deriving their ``alt`` against their REF.
        """
        self._sync_clinvar_generation()
        if self._reads_build(build):
            answer = self._clinvar.normal_allele_for(rsid, build, locus)
            vetoed_fn = getattr(self._clinvar, "reference_vetoed_at", None)
            if (
                answer is None
                and locus is not None
                and callable(vetoed_fn)
                and vetoed_fn(rsid, build, locus)
            ):
                self._abstained.add((rsid, build))
            return answer
        if locus is None or not self._placed(rsid, build, locus):
            return None
        return self._normal_for(rsid, build)

    def _placed(self, rsid: str, build: str, locus: tuple[str, int]) -> bool:
        """True when ``locus`` is the rsID's reference-differing placement on ``build``."""
        site = self._site(rsid, build)
        return site is not None and locus == (
            site[0],
            site[1] if build == BUILD_GRCH37 else site[3],
        )

    def prefetch(self, variants: Iterable[Variant]) -> None:
        """Decide every reference-carried site among ``variants`` in bulk.

        ``reference_at`` and ``normal_allele_for`` then answer those sites
        from memory; a site not prefetched is still decided on its own.
        Where ClinVar answers, it reads the batch's loci in bulk too.
        """
        variants = list(variants)
        self._sync_clinvar_generation()
        read = [variant for variant in variants if self._reads_build(variant.build)]
        if read:
            self._clinvar.prefetch_rows_at(read)
        wanted: dict[str, set[str]] = {}
        for variant in variants:
            build = variant.build
            key = (variant.rsid, build)
            if key in self._normal or self._reads_build(build):
                continue
            if self._site(variant.rsid, build) is not None:
                wanted.setdefault(build, set()).add(variant.rsid)
        for build, rsids in wanted.items():
            self._decide_many(sorted(rsids), build)

    def abstentions(self) -> int:
        """Reference-carried sites whose normal allele could not be told, per build."""
        self._sync_clinvar_generation()
        return len(self._abstained)

    def _reads_build(self, build: str) -> bool:
        if build not in self._reads:
            self._reads[build] = self._clinvar.reads_build(build)
        return self._reads[build]

    def _site(self, rsid: str, build: str) -> ReferenceSite | None:
        if build not in (BUILD_GRCH37, BUILD_GRCH38):
            return None
        if self._sites is None:
            ready = self._identity.is_ready()
            self._sites = self._identity.reference_differing_sites() if ready else {}
        return self._sites.get(rsid)

    def _normal_for(self, rsid: str, build: str) -> str | None:
        key = (rsid, build)
        if key not in self._normal:
            self._decide_many([rsid], build)
        return self._normal[key]

    def _gnomad_reads(self) -> bool:
        if self._gnomad_ready is None:
            self._gnomad_ready = self._gnomad.is_ready()
        return self._gnomad_ready

    def _decide_many(self, rsids: list[str], build: str) -> None:
        """Decide ``rsids`` (reference-carried sites on ``build``) with one query per source."""
        assert self._sites is not None
        other_build = BUILD_GRCH38 if build == BUILD_GRCH37 else BUILD_GRCH37
        rows: dict[str, set[tuple[str, str, str, int]]] = {}
        if self._reads_build(other_build):
            other_loci = {
                rsid: (
                    self._sites[rsid][0],
                    self._sites[rsid][3] if build == BUILD_GRCH37 else self._sites[rsid][1],
                )
                for rsid in rsids
            }
            rows = self._clinvar.snv_alleles_at_loci(other_loci, other_build)
        undecided: list[str] = []
        for rsid in rsids:
            _chrom, _pos37, ref37, _pos38, ref38, same = self._sites[rsid]
            locus_rows = rows.get(rsid, set())
            if same is None:
                # No strand relation: no allele can be carried across. gnomAD
                # is GRCh38's own reading, so GRCh38 input still asks it while
                # any orientation-invariant ClinVar veto still applies below.
                if build == BUILD_GRCH38:
                    undecided.append(rsid)
                else:
                    self._record(rsid, build, None)
                continue
            here, other = (ref37, ref38) if build == BUILD_GRCH37 else (ref38, ref37)
            # This build's REF as the other build writes it.
            here_there = on_other_strand(here, same)
            all_alleles = {(ref, alt, normal) for _row_rsid, ref, alt, normal in locus_rows}
            explicit_normals = {alt for _ref, alt, normal in all_alleles if normal == 1}
            if here_there == other:
                # One allele on opposite strands: the reference did not change,
                # so other-build ClinVar does not positively authorize suppression,
                # while its co-located rows still veto conflicting gnomAD proposals.
                clinvar_variant_raw = {alt for _ref, alt, normal in all_alleles if normal == 0}
                if explicit_normals and (
                    len(explicit_normals) > 1 or (explicit_normals & clinvar_variant_raw)
                ):
                    self._record(rsid, build, None)
                else:
                    undecided.append(rsid)
                continue
            # Positive suppressive support requires an allele-specific row
            # carrying this rsID (or an empty rsID at the exact mapped locus):
            # a foreign rsID row at a multi-allelic site can never positively
            # authorize suppression for ``rsid``.
            support_alleles = {
                (ref, alt, normal)
                for row_rsid, ref, alt, normal in locus_rows
                if row_rsid in (rsid, "")
            }
            has_variant_here = (other, here_there, 0) in support_alleles
            has_carried_other = (other, other, 0) in support_alleles
            any_variant_here = (other, here_there, 0) in all_alleles
            any_carried_other = (other, other, 0) in all_alleles
            if (has_variant_here and any_carried_other) or (
                has_carried_other and any_variant_here
            ):
                self._record(rsid, build, None)
            elif has_variant_here:
                candidate = on_other_strand(other, same)
                if _clinvar_vetoes_candidate(candidate, locus_rows, same):
                    self._record(rsid, build, None)
                else:
                    self._record(rsid, build, candidate)
            elif has_carried_other:
                if _clinvar_vetoes_candidate(here, locus_rows, same):
                    self._record(rsid, build, None)
                else:
                    self._record(rsid, build, here)
            elif explicit_normals:
                self._record(rsid, build, None)
            else:
                undecided.append(rsid)
        frequencies: dict[tuple[str, int, str], dict[str, float | None]] = {}
        if undecided and self._gnomad_reads():
            frequencies = self._gnomad.sites_frequencies(
                {(s[0], s[3], s[4]) for s in (self._sites[r] for r in undecided)}
            )
        for rsid in undecided:
            chrom, _pos37, _ref37, pos38, ref38, same = self._sites[rsid]
            major = _major_allele(ref38, frequencies.get((chrom, pos38, ref38), {}))
            if major is not None and build == BUILD_GRCH37:
                # gnomAD writes GRCh38's strand; ``same`` is set for GRCh37
                # input here (checked above).
                major = on_other_strand(major, cast("bool", same))
            if major is not None and _clinvar_vetoes_candidate(major, rows.get(rsid, set()), same):
                major = None
            self._record(rsid, build, major)

    def _record(self, rsid: str, build: str, normal: str | None) -> None:
        self._normal[(rsid, build)] = normal
        if normal is None:
            self._abstained.add((rsid, build))


def _clinvar_vetoes_candidate(
    candidate: str,
    locus_rows: set[tuple[str, str, str, int]],
    same_strand: bool | None,
) -> bool:
    """Return True if co-located other-build ClinVar rows contradict ``candidate`` (input strand).

    When ``same_strand`` is resolved, projects every co-located row at the exact
    mapped other-build locus into input-build orientation regardless of row REF
    or rsID: any ``normal_allele == 0`` row naming ``candidate`` as a variant or
    any ``normal_allele == 1`` row naming a different (or multiple conflicting)
    normal allele vetoes ``candidate``. When ``same_strand is None`` (unresolved
    strand), vetoes ``candidate`` whenever it conflicts under BOTH possible
    strand orientations (direct and complement).
    """
    if not locus_rows:
        return False
    raw_var_alleles = {alt for _row_rsid, _ref, alt, normal in locus_rows if normal == 0}
    raw_exp_normals = {alt for _row_rsid, _ref, alt, normal in locus_rows if normal == 1}
    if not raw_var_alleles and not raw_exp_normals:
        return False
    orientations: tuple[bool, ...] = (same_strand,) if same_strand is not None else (True, False)
    for is_same in orientations:
        projected = on_other_strand(candidate, is_same)
        conflicts = projected in raw_var_alleles or (
            bool(raw_exp_normals) and raw_exp_normals != {projected}
        )
        if not conflicts:
            return False
    return True


# Frequencies closer than this are a tie: gnomAD's AFs are decimals, and the
# REF's, computed as what the ALTs leave, carries floating-point error.
_TIE = 1e-9


def _major_allele(ref: str, alts: dict[str, float | None]) -> str | None:
    """The allele gnomAD shows most often at a site, or None when that is not known.

    ``alts`` holds every ALT gnomAD lists at the site (keyed on GRCh38) with
    its frequency; the REF's is what they leave. Nothing is decided when the
    site is not listed, when any ALT's frequency is unknown (it is not zero),
    when the frequencies sum past one, or when the two highest are within
    ``_TIE``. One ALT's low frequency does not make the REF major: another
    ALT can be.
    """
    if not alts or any(af is None for af in alts.values()):
        return None
    known = {alt: float(af) for alt, af in alts.items() if af is not None}
    total = sum(known.values())
    if total > 1.0 + _TIE:
        return None
    frequencies = {**known, ref: max(0.0, 1.0 - total)}
    ranked = sorted(frequencies.items(), key=lambda item: item[1], reverse=True)
    if len(ranked) > 1 and ranked[0][1] - ranked[1][1] <= _TIE:
        return None
    return ranked[0][0]
