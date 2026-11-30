# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A FORMAT column's keys are split once per distinct FORMAT string, with the same fields.

``_sample_fields`` maps the chosen sample's values to the FORMAT keys for every record; a file
has a handful of distinct FORMAT strings, so their keys are kept, in a bounded cache. The
reference below is the per-record split it replaces.
"""

from __future__ import annotations

import itertools

import pytest

from allelix.parsers import vcf

FORMATS = [
    "GT",
    "GT:GQ",
    "GT:GQ:DP",
    "GT:AD:DP:GQ:PL",
    "GQ:GT",
    "GT:FT",
    "",
    ".",
    "GT::DP",
    "GT:GT",
]
SAMPLES = [
    "0/1",
    "0/1:99",
    "0/1:99:10",
    "1|1:5,6:11:50:0,1,2",
    "",
    ".",
    "0/1:",
    "::",
    "0/1:99:10:extra",
]


def _reference(cols: list[str], sample_idx: int) -> dict[str, str]:
    if sample_idx < 0 or len(cols) < 10 or sample_idx + 9 >= len(cols):
        return {}
    return dict(zip(cols[8].split(":"), cols[9 + sample_idx].split(":"), strict=False))


@pytest.mark.parametrize("sample_idx", [-1, 0, 1, 2])
def test_every_format_and_sample_shape_gives_the_per_record_fields(sample_idx: int):
    base = ["1", "100", ".", "A", "G", ".", "PASS", "."]
    for fmt, a, b in itertools.product(FORMATS, SAMPLES, SAMPLES):
        for cols in (base, [*base, fmt], [*base, fmt, a], [*base, fmt, a, b]):
            for _ in range(2):  # cold, then from the cache
                assert vcf._sample_fields(cols, sample_idx) == _reference(cols, sample_idx), cols


def test_the_fields_of_one_record_do_not_leak_into_the_next():
    cols = ["1", "100", ".", "A", "G", ".", "PASS", ".", "GT:GQ", "0/1:99"]
    first = vcf._sample_fields(cols, 0)
    first["GQ"] = "1"
    first["XX"] = "2"
    assert vcf._sample_fields(cols, 0) == {"GT": "0/1", "GQ": "99"}


def test_the_key_cache_is_bounded():
    vcf._FORMAT_KEYS.clear()
    for n in range(vcf._FORMAT_KEYS_MAX + 500):
        cols = ["1", "100", ".", "A", "G", ".", "PASS", ".", f"GT:K{n}", "0/1:7"]
        assert vcf._sample_fields(cols, 0) == {"GT": "0/1", f"K{n}": "7"}
    assert len(vcf._FORMAT_KEYS) <= vcf._FORMAT_KEYS_MAX
