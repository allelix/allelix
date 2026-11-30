# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A GT string's checks are read once per distinct string and ALT count, with the same answers.

``_parse_record`` asks four things of a call's GT indices: whether each is ``.`` or names REF or
an ALT, whether all are ``0``, whether any names an ALT, and which ALTs they name. A file has a
few dozen distinct GT strings, so the answers are kept per (GT string, ALT count). The reference
expressions below are the per-record checks they replace. A non-ASCII GT is not cached: its
digits can be ones ``int()`` refuses, and it keeps the per-record checks.
"""

from __future__ import annotations

import itertools

import pytest

from allelix.parsers import vcf

TOKENS = ["0", "1", "2", "3", "9", "10", ".", "01", "00", "-1", "a", "", "+1", " 1"]
GTS = sorted(
    set(TOKENS)
    | {a + s + b for a, b in itertools.product(TOKENS, repeat=2) for s in "/|"}
    | {"0/1/1", "0|1|2", "0/1|1", "1/", "/1", "0//1"}
)


def _reference(gt: list[str], n_alts: int) -> tuple[bool, bool, bool, tuple[int, ...]]:
    valid = all(i == "." or (i.isdigit() and 0 <= int(i) <= n_alts) for i in gt)
    hom_ref = all(i == "0" for i in gt)
    names_alt = any(i not in ("0", ".") for i in gt)
    named = tuple(int(i) for i in gt if i.isdigit() and 1 <= int(i) <= n_alts)
    return valid, hom_ref, names_alt, named


@pytest.mark.parametrize("n_alts", [0, 1, 2, 3, 10])
def test_every_ascii_gt_gets_the_per_record_answers(n_alts: int):
    for gt_field in GTS:
        gt = vcf._gt_indices({"GT": gt_field})
        if gt is None:
            continue
        shape = vcf._gt_shape(gt_field, gt, n_alts)
        assert shape is not None, gt_field
        assert (shape.valid, shape.hom_ref, shape.names_alt, shape.alt_numbers) == _reference(
            gt, n_alts
        ), gt_field
        again = vcf._gt_shape(gt_field, gt, n_alts)
        assert again == shape, gt_field


def test_the_named_alts_are_the_ones_points_at_finds():
    alts = ["A", "*", "<NON_REF>", "C"]
    for gt_field in GTS:
        gt = vcf._gt_indices({"GT": gt_field})
        if gt is None:
            continue
        shape = vcf._gt_shape(gt_field, gt, len(alts))
        named = [alts[n - 1] for n in shape.alt_numbers]
        assert named.count("*") == sum(1 for i in gt if vcf._points_at(i, alts, "*")), gt_field
        assert any(vcf._is_symbolic(a) for a in named) == any(
            vcf._points_at(i, alts) for i in gt
        ), gt_field


# Superscript two, Arabic-Indic three and one: str.isdigit() is true for each.
@pytest.mark.parametrize(
    "gt_field", [chr(0xB2) + "/1", "0/" + chr(0x663), chr(0x661) + "|" + chr(0x661)]
)
def test_a_non_ascii_gt_is_not_cached(gt_field: str):
    gt = vcf._gt_indices({"GT": gt_field})
    assert vcf._gt_shape(gt_field, gt, 1) is None


def test_the_cache_is_bounded():
    vcf._GT_SHAPES.clear()
    for n in range(vcf._GT_SHAPES_MAX + 2000):
        gt_field = f"0/{n}"
        vcf._gt_shape(gt_field, vcf._gt_indices({"GT": gt_field}), 1)
    assert len(vcf._GT_SHAPES) <= vcf._GT_SHAPES_MAX
    assert vcf._gt_shape("0/1", ["0", "1"], 1).names_alt
