# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The rare third ALTs gnomAD measures at a GWAS site, for reading risk alleles.

A GWAS risk allele is read on the forward strand against the site's REF and
every ALT in the rsID identity table (ADR-0066). At a site with three or
more alleles, an ALT that almost nobody carries can be all that makes both
readings fit: at G/T/A, a T risk allele fits as written and, through A's
complement, reversed. Such an ALT is set aside for the reading when gnomAD
measures it below 1 in 1,000 (`RARE_ALT_FREQUENCY`).

The frequency of an ALT is the highest of ``af_popmax`` and the seven group
frequencies (afr, amr, asj, eas, fin, nfe, sas); the global ``af`` is used
only when all of those are missing. A value that is not a frequency
(negative, above 1, not finite, not a number) makes the ALT's frequency
unknown, as does a site or ALT gnomAD does not list, and an unknown ALT is
never set aside. gnomAD is keyed on GRCh38: a GRCh37 site is looked up at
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
    from allelix.models import Variant

# An ALT measured strictly below this is rare; exactly 1 in 1,000 is not.
RARE_ALT_FREQUENCY = 0.001

_BUILDS = ("GRCh37", "GRCh38")


class RareThirdAlleles:
    """``(rsids, build) -> {rsid: rare ALTs}`` from the identity table and gnomAD.

    Wired into GWAS only (`get_annotators`). An rsID with no rare ALT, or
    whose site is unknown, is absent.
    """

    def __init__(self, identity: RsidIdentityAnnotator, gnomad: GnomadAnnotator) -> None:
        """Read placements from ``identity`` and frequencies from ``gnomad``."""
        self._identity = identity
        self._gnomad = gnomad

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
        frequencies = self._gnomad.sites_group_frequencies({site for site, _ in sites.values()})
        out: dict[str, frozenset[str]] = {}
        for rsid, (site, alts) in sites.items():
            measured = frequencies.get(site, {})
            rare = frozenset(
                alt
                for alt in alts
                if (frequency := _frequency(measured.get(alt))) is not None
                and frequency < RARE_ALT_FREQUENCY
            )
            if rare:
                out[rsid] = rare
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
