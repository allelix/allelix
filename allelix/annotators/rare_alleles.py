# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The rare third ALTs gnomAD measures at a GWAS site, for reading risk alleles.

A GWAS risk allele is read on the forward strand against the site's REF and
every ALT in the rsID identity table (ADR-0066). At a site with three or
more alleles, an ALT that almost nobody carries can be all that makes both
readings fit: at G/T/A, a T risk allele fits as written and, through A's
complement, reversed. Such an ALT is set aside for the reading when gnomAD
measures it below 1 in 1,000 (`RARE_ALT_FREQUENCY`).

The frequency of an ALT in ``gwas_genome_af.sqlite`` (gnomAD v4.1 whole
genomes) is ``max_group_af`` — the highest of ``AF_grpmax`` and the nine
ancestry groups (afr, ami, amr, asj, eas, fin, mid, nfe, sas), falling back
to global ``AF`` only when all group frequencies are absent (ADR-0074). When
an ALT is absent from both whole genomes and exomes, it is also set aside if
``site_an`` at GRCh38 ``(chrom, pos, ref)`` meets the chromosome-aware floor
(50,000 on autosomes and X/Y PAR, 37,500 on non-PAR X, 15,000 on non-PAR Y;
MT and sites without ``site_an`` always abstain). When ``gwas_genome_af.sqlite``
is absent or lacks a valid frequency for an ALT, ``RareThirdAlleles`` falls
back to exome-only ``gnomad.sqlite`` (highest of ``af_popmax`` and its seven
ancestry groups, falling back to global ``af``). A value that is not a
frequency (negative, above 1, not finite, not a number) or a present ALT with
NULL frequency makes the ALT's frequency unknown and is never set aside (even
via ``site_an``). gnomAD is keyed on GRCh38: a GRCh37 site is looked up at
the identity table's one GRCh38 placement of the rsID, only when every row
there has the same REF and ALT on both builds. Several GRCh38 placements, an
allele that differs between the builds, or no GRCh38 placement leave the
whole site unknown.

Which ALTs are taken out of a call's reading is decided by the GWAS
annotator (`prune_rare_alleles`): never the REF, never an allele the call
carries, and never down to fewer than two alleles or to an A/T or C/G pair.
Only GWAS reads these; ClinPGx and SNPedia keep their own rules.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

from allelix.utils.allele import is_strand_ambiguous

if TYPE_CHECKING:
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases.gwas_genome_af_loader import GwasGenomeAfCache
    from allelix.models import Variant

# An ALT measured strictly below this is rare; exactly 1 in 1,000 is not.
RARE_ALT_FREQUENCY = 0.001

_BUILDS = ("GRCh37", "GRCh38")
_AUTOSOMES = frozenset(str(i) for i in range(1, 23))

# GRCh38 pseudo-autosomal regions (1-based inclusive) for chromosome-aware site_an floors.
_GRCH38_X_PAR = ((10_001, 2_781_479), (155_701_383, 156_030_895))
_GRCH38_Y_PAR = ((10_001, 2_781_479), (56_887_903, 57_217_415))

SITE_AN_FLOOR_AUTOSOME = 50_000
SITE_AN_FLOOR_X_NON_PAR = 37_500
SITE_AN_FLOOR_Y_NON_PAR = 15_000


def _site_an_floor(chrom: str, pos: int) -> int | None:
    """Minimum gnomAD v4.1 genome ``site_an`` required to prune an absent ALT (ADR-0074)."""
    if chrom in _AUTOSOMES:
        return SITE_AN_FLOOR_AUTOSOME
    if chrom == "X":
        if any(lo <= pos <= hi for lo, hi in _GRCH38_X_PAR):
            return SITE_AN_FLOOR_AUTOSOME
        return SITE_AN_FLOOR_X_NON_PAR
    if chrom == "Y":
        if any(lo <= pos <= hi for lo, hi in _GRCH38_Y_PAR):
            return SITE_AN_FLOOR_AUTOSOME
        return SITE_AN_FLOOR_Y_NON_PAR
    return None


class RareThirdAlleles:
    """``(rsids, build) -> {rsid: rare ALTs}`` from identity, genomes, and exomes.

    Wired into GWAS only (`get_annotators`). Queries ``gwas_genome_af.sqlite``
    first when available (with chromosome-aware ``site_an`` absence pruning)
    and falls back to exome-only ``gnomad.sqlite``. An rsID with no rare ALT,
    or whose site is unknown, is absent.
    """

    def __init__(
        self,
        identity: RsidIdentityAnnotator,
        gnomad: GnomadAnnotator,
        genome_af: GwasGenomeAfCache | None = None,
    ) -> None:
        """Read placements from ``identity`` and frequencies from ``genome_af`` / ``gnomad``."""
        self._identity = identity
        self._gnomad = gnomad
        self._genome_af = genome_af
        self._used_gnomad_data = False
        self._used_genome_af = False

    @property
    def used_gnomad_data(self) -> bool:
        """True when at least one query against gwas_genome_af.sqlite or gnomad.sqlite ran."""
        return self._used_gnomad_data

    @property
    def used_genome_af(self) -> bool:
        """True when at least one query against a ready gwas_genome_af.sqlite ran."""
        return self._used_genome_af

    def reset_usage(self) -> None:
        """Reset per-run gnomAD query tracking before a new analysis run."""
        self._used_gnomad_data = False
        self._used_genome_af = False

    def __call__(self, rsids: set[str], build: str) -> dict[str, frozenset[str]]:
        """The rare ALTs of each rsID's site on ``build``."""
        if not rsids or build not in _BUILDS:
            return {}
        sites: dict[str, tuple[tuple[str, int, str], frozenset[str]]] = {}
        for rsid, rows in self._identity.placements(rsids).items():
            placed = _grch38_site(rows, build)
            if placed is not None:
                sites[rsid] = placed
        if not sites:
            return {}

        all_sites = {site for site, _ in sites.values()}
        wg_freqs: dict[tuple[str, int, str], dict[str, object]] = {}
        wg_an: dict[tuple[str, int, str], int] = {}
        if self._genome_af is not None and self._genome_af.is_ready():
            self._used_gnomad_data = True
            self._used_genome_af = True
            wg_freqs, wg_an = self._genome_af.sites_max_group_frequencies(all_sites)

        # Query exomes for any site with at least one ALT lacking a valid whole-genome
        # frequency (absent or NULL/invalid), so an exome-common ALT is never pruned by
        # genome site_an absence, a genome row with NULL max_group_af still falls back
        # to exomes, and offline runs without gwas_genome_af.sqlite degrade cleanly.
        # Tie absence pruning directly to a completed exome lookup (non-None result)
        # so an unavailable or disappearing exome cache can never authorize pruning.
        exome_needed = {
            site
            for site, alts in sites.values()
            if any(_valid(wg_freqs.get(site, {}).get(alt)) is None for alt in alts)
        }
        exome_lookup = (
            self._gnomad.sites_group_frequencies(exome_needed)
            if exome_needed and self._gnomad is not None
            else None
        )
        exome_completed = exome_lookup is not None
        if exome_completed:
            self._used_gnomad_data = True
        exome_freqs = exome_lookup if exome_lookup is not None else {}

        out: dict[str, frozenset[str]] = {}
        for rsid, (site, alts) in sites.items():
            wg_measured = wg_freqs.get(site, {})
            exome_measured = exome_freqs.get(site, {})
            an = wg_an.get(site)
            floor = _site_an_floor(site[0], site[1])
            an_covered = an is not None and floor is not None and an >= floor

            rare_alts: set[str] = set()
            for alt in alts:
                if alt in wg_measured:
                    wg_freq = _valid(wg_measured[alt])
                    if wg_freq is not None:
                        if wg_freq < RARE_ALT_FREQUENCY:
                            rare_alts.add(alt)
                        continue
                ex_freq = _frequency(exome_measured.get(alt))
                if ex_freq is not None:
                    if ex_freq < RARE_ALT_FREQUENCY:
                        rare_alts.add(alt)
                elif (
                    exome_completed
                    and alt not in wg_measured
                    and alt not in exome_measured
                    and an_covered
                ):
                    rare_alts.add(alt)
            if rare_alts:
                out[rsid] = frozenset(rare_alts)
        return out


def _grch38_site(
    rows: list[tuple[str, int, str, str, int, str, str]], build: str
) -> tuple[tuple[str, int, str], frozenset[str]] | None:
    """The rsID's one GRCh38 ``(chrom, pos, ref)`` and its ALTs, or None when unknown.

    ``rows`` are the identity rows ``(chrom, pos37, ref37, alt37, pos38,
    ref38, alt38)``. For GRCh37, each row must hold the same REF and ALT on
    both builds.
    """
    places = {(chrom, pos38, ref38) for chrom, _, _, _, pos38, ref38, _ in rows}
    if len(places) != 1:
        return None
    chrom, pos38, ref38 = next(iter(places))
    if not pos38 or len(ref38) != 1:
        return None
    if build == "GRCh37" and any(
        (ref37, alt37) != (ref38_, alt38) for _, _, ref37, alt37, _, ref38_, alt38 in rows
    ):
        return None
    alts = frozenset(alt38 for *_, alt38 in rows if len(alt38) == 1 and alt38 != ref38)
    return (chrom, pos38, ref38), alts


def _frequency(values: tuple[object, ...] | None) -> float | None:
    """An ALT's frequency for the rarity test, or None when unknown.

    ``values`` is ``(af, af_popmax, af_afr, ..., af_sas)`` as stored.
    """
    if values is None:
        return None
    af, *groups = values
    present = [value for value in groups if value is not None]
    if not present:
        return _valid(af)
    checked = [_valid(value) for value in present]
    if any(value is None for value in checked):
        return None
    return max(value for value in checked if value is not None)


def _valid(value: object) -> float | None:
    """``value`` as a frequency in [0, 1], or None."""
    if isinstance(value, bool) or not isinstance(value, int | float):
        return None
    frequency = float(value)
    if not math.isfinite(frequency) or not 0.0 <= frequency <= 1.0:
        return None
    return frequency


def prune_rare_alleles(
    forward: frozenset[str] | None, rare: frozenset[str], variant: Variant
) -> frozenset[str] | None:
    """The call's forward alleles without the rare ALTs it neither carries nor names as REF.

    Unchanged at a site of fewer than three alleles, and wherever setting
    them aside would leave fewer than two alleles or an A/T or C/G pair.
    ``rare`` never holds the identity table's REF (`RareThirdAlleles`); the
    call's own REF is kept as well, since a call need not carry its REF
    (``1/1``) and its REF can differ from the table's.
    """
    if forward is None or len(forward) < 3 or not rare:
        return forward
    kept = forward - (rare - {variant.allele1, variant.allele2, variant.ref})
    if len(kept) < 2 or (len(kept) == 2 and is_strand_ambiguous(*kept)):
        return forward
    return kept
