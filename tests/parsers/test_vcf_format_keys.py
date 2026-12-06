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


def test_format_layout_duplicate_keys_and_cache_bound():
    vcf._FORMAT_LAYOUT.clear()
    assert vcf._format_layout("GT:GQ:DP:FT") == (0, 3, 1, 2, -1)
    assert vcf._format_layout("GT:GQ:DP:FT:PS") == (0, 3, 1, 2, 4)
    assert vcf._format_layout("GT:GT") is None
    assert vcf._format_layout("GT:FT:FT") is None
    assert vcf._format_layout("GT:PS:PS") is None
    for n in range(vcf._FORMAT_LAYOUT_MAX + 200):
        assert vcf._format_layout(f"GT:K{n}:GQ") == (0, -1, 2, -1, -1)
    assert len(vcf._FORMAT_LAYOUT) <= vcf._FORMAT_LAYOUT_MAX


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        (None, None),
        ("", None),
        (".", None),
        ("0", 0),
        ("12345", 12345),
        ("-1", None),
        ("12.5", None),
        ("abc", None),
        (" 42 ", None),
    ],
)
def test_parse_ps_raw_strict_integer(raw: str | None, expected: int | None) -> None:
    assert vcf._parse_ps_raw(raw) == expected


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        (".", None),
        ("", None),
        ("0", 0),
        ("20", 20),
        ("20.9", 20),
        (" 42 ", 42),
        ("-5", -5),
        ("inf", None),
        ("nan", None),
        ("bad", None),
        ("9" * 5000, None),
    ],
)
def test_parse_int_raw_matches_int_field(raw: str, expected: int | None):
    assert vcf._parse_int_raw(raw) == expected
    assert vcf._int_field({"GQ": raw}, "GQ") == expected


@pytest.mark.parametrize(
    ("gt", "filt", "ft", "gq", "dp", "want_state", "expect_variant", "expect_state"),
    [
        ("0/1", "PASS", ".", "30", "15", True, True, (vcf.CALLED, "")),
        ("1/0", ".", "PASS", "30", "15", True, True, (vcf.CALLED, "")),
        ("0|1", "PASS", ".", "30", "15", True, True, (vcf.CALLED, "")),
        ("1|1", "PASS", ".", "30", "15", True, True, (vcf.CALLED, "")),
        ("1", "PASS", ".", "30", "15", True, True, (vcf.CALLED, "")),
        ("0/1", "LowQual", ".", "30", "15", True, False, (vcf.NO_CALL, vcf.REASON_FILTERED)),
        ("0/1", "PASS", "SampleFail", "30", "15", True, False, (vcf.NO_CALL, vcf.REASON_FILTERED)),
        ("0/1", "PASS", ".", "10", "15", True, True, (vcf.NO_CALL, vcf.REASON_LOW_GQ_CALL)),
        ("0/1", "PASS", ".", "30", "0", True, True, (vcf.NO_CALL, vcf.REASON_LOW_GQ_CALL)),
        ("0/0", "PASS", ".", "30", "15", False, False, (vcf.REFERENCE, "")),
        ("0/0", "PASS", ".", "30", "15", True, False, (vcf.REFERENCE, "")),
        ("0|0", "PASS", ".", "10", "15", True, False, (vcf.NO_CALL, vcf.REASON_LOW_GQ_BLOCK)),
        ("0", "LowQual", ".", "30", "15", True, False, (vcf.NO_CALL, vcf.REASON_FILTERED)),
    ],
)
def test_fast_biallelic_snv_path_edge_cases(
    gt: str,
    filt: str,
    ft: str,
    gq: str,
    dp: str,
    want_state: bool,
    expect_variant: bool,
    expect_state,
):
    stats = vcf.VcfQualityStats(min_gq=20)
    cols = ["chr1", "1000", ".", "A", "G", ".", filt, ".", "GT:FT:GQ:DP", f"{gt}:{ft}:{gq}:{dp}"]
    variant, state = vcf._parse_record(cols, "\t".join(cols), 0, stats, want_state=want_state)
    assert (variant is not None) is expect_variant
    assert state == expect_state
    assert stats.genotype_records == 1
    if variant is not None and gt == "1" and expect_state == (vcf.CALLED, ""):
        assert variant.haploid is True


def test_fast_path_skips_ref_equals_alt_and_counts_unusable():
    stats = vcf.VcfQualityStats(min_gq=20)
    cols = ["chr1", "1000", ".", "A", "A", ".", "PASS", ".", "GT:GQ:DP", "0/1:30:15"]
    variant, state = vcf._parse_record(cols, "\t".join(cols), 0, stats, want_state=True)
    assert variant is None
    assert state is None
    assert stats.unusable_genotype_calls == 1
