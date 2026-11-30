# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A run's padded calls are trimmed once, and every source that does not trim reads that view.

``_annotate_batch`` gives sources that do not trim their own alleles (all but ClinVar) a padded
VCF call (``GC>AC``) as its single-base form. The form depends on the call alone and no source
changes the calls it reads, so the views are made once per run of calls and shared. Each
source still receives equal calls in the same order, and its findings keep the call's genotype
as written and its record key.
"""

from __future__ import annotations

import dataclasses

import pytest

from allelix.models import Annotation, Variant
from allelix.reports import _pipeline


def _call(pos: int, ref: str, a1: str, a2: str, rsid: str = "") -> Variant:
    return Variant(
        rsid=rsid,
        chromosome="1",
        position=pos,
        allele1=a1,
        allele2=a2,
        ref=ref,
        ref_from_input=True,
    )


RUN = [
    _call(100, "G", "G", "A", "rs1"),  # plain SNV
    _call(200, "GC", "GC", "AC"),  # padded after: G>A
    _call(300, "CG", "CA", "CA", "rs3"),  # padded before: G>A, hom
    _call(400, "GCT", "G", "GCT"),  # deletion: not a single-base form
    _call(500, "AT", "AT", "GC"),  # two changed bases: not a single-base form
    _call(600, "TG", "TA", "TC"),  # padded, two ALTs at one base: G>A and G>C
    _call(700, "A", "A", "A"),
    _call(800, "GC", ".", "AC"),  # half call
]


class _Source:
    def __init__(self, name: str) -> None:
        self.name = name
        self.seen: list[Variant] = []

    def batch_annotate(self, variants: list[Variant]) -> list[Annotation]:
        self.seen.extend(dataclasses.replace(v) for v in variants)
        return [
            Annotation(
                source=self.name, rsid=v.rsid, significance="x", category="c", magnitude=1.0,
                description="d", attribution="a", genotype_match="", alt=v.allele2,
            )
            for v in variants
        ]  # fmt: skip


def _findings(found: list[Annotation]) -> list[tuple]:
    return [(a.source, a.rsid, a.alt, a.genotype_match, a.record_key) for a in found]


@pytest.mark.parametrize("names", [["gwas"], ["gwas", "pharmgkb", "snpedia", "gnomad"]])
def test_shared_views_give_each_source_the_same_calls_and_findings(names: list[str]):
    alone = {name: _Source(name) for name in names}
    shared = {name: _Source(name) for name in names}
    want = {name: _findings(_pipeline._annotate_batch(alone[name], RUN)) for name in names}
    views = _pipeline._trimmed_views(RUN)
    for name in names:
        got = _findings(_pipeline._annotate_batch(shared[name], RUN, views))
        assert got == want[name]
        assert shared[name].seen == alone[name].seen


def test_the_views_are_made_once_per_call_whatever_the_number_of_sources(monkeypatch):
    calls = []
    real = _pipeline._trimmed_snv
    monkeypatch.setattr(_pipeline, "_trimmed_snv", lambda v: calls.append(id(v)) or real(v))
    views = _pipeline._trimmed_views(RUN)
    for name in ("gwas", "pharmgkb", "snpedia", "gnomad", "cadd"):
        _pipeline._annotate_batch(_Source(name), RUN, views)
    assert sorted(calls) == sorted(id(v) for v in RUN)
    assert set(views) == {id(v) for v in RUN if real(v) is not None}
