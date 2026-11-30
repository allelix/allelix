# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A parsed call takes the run's build in place; only a build-detection seed is copied.

``run_analysis`` used to accept a copy of every call the parser gave (``replace(variant,
build=...)``). No parser keeps a call it gave, so the call itself now takes the build. The one
consumer that keeps the parser's call is the late build check: resolution later changes the
accepted call's rsID and REF in place, so the seed list keeps a copy as the parser gave it,
and an rsID-less seed still votes by its position.
"""

from __future__ import annotations

from allelix.models import Variant
from allelix.reports import _pipeline
from allelix.utils.build_detect import KNOWN_SNP_POSITIONS, known_snp_seed


def _seed_locus() -> tuple[str, str, int]:
    rsid, places = next(iter(KNOWN_SNP_POSITIONS.items()))
    chrom, pos = places["GRCh37"]
    return rsid, chrom, pos


def test_the_call_itself_takes_the_build():
    call = Variant(rsid="rs1", chromosome="1", position=5, allele1="A", allele2="G")
    seeds: list[Variant] = []
    taken = _pipeline._taken(call, "GRCh38", seeds, track_seeds=True)
    assert taken is call
    assert call.build == "GRCh38"
    assert seeds == []


def test_a_seed_is_kept_as_the_parser_gave_it():
    rsid, chrom, pos = _seed_locus()
    unnamed = Variant(rsid="", chromosome=chrom, position=pos, allele1="A", allele2="G")
    before = unnamed.build
    seeds: list[Variant] = []
    taken = _pipeline._taken(unnamed, "GRCh37", seeds, track_seeds=True)
    assert taken is unnamed and taken.build == "GRCh37"
    assert len(seeds) == 1 and seeds[0] is not unnamed
    taken.rsid = "rs999999999"  # resolution names the accepted call
    assert seeds[0].rsid == "" and seeds[0].build == before
    assert known_snp_seed(seeds[0]) == rsid


def test_seeds_are_not_kept_when_the_build_needs_no_late_check():
    rsid, chrom, pos = _seed_locus()
    call = Variant(rsid=rsid, chromosome=chrom, position=pos, allele1="A", allele2="G")
    seeds: list[Variant] = []
    assert _pipeline._taken(call, "GRCh37", seeds, track_seeds=False) is call
    assert seeds == []
