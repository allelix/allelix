# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A GWAS beta whose CI text says "decrease" decreases, whatever sign the beta is written with.

The Catalog usually writes a beta unsigned and puts the direction in the CI
text, but a row can carry both a negative beta and "unit decrease". Negating
the written value then read that row as increasing. The "increase" text, a
bare negative beta and the odds-ratio path are unchanged.

All values here are synthetic.
"""

from __future__ import annotations

import pytest

from allelix.annotators.gwas import _effect_direction


@pytest.mark.parametrize(
    ("value", "ci"),
    [
        (-0.05, "unit decrease"),
        (-0.05, "[0.03-0.07] unit decrease"),
        (-2.1, "[1.5-2.7] mg/dL decrease"),
    ],
)
def test_a_negative_beta_with_decrease_text_decreases(value: float, ci: str) -> None:
    assert _effect_direction("A", value, ci) == ("decreases", "beta")


@pytest.mark.parametrize("ci", ["unit decrease", "[0.03-0.07] unit decrease"])
def test_a_positive_beta_with_decrease_text_still_decreases(ci: str) -> None:
    assert _effect_direction("A", 0.05, ci) == ("decreases", "beta")


def test_a_zero_beta_with_decrease_text_stays_unknown() -> None:
    assert _effect_direction("A", 0.0, "unit decrease") == ("unknown", "")


@pytest.mark.parametrize(
    ("value", "ci", "expected"),
    [
        (0.05, "[0.03-0.07] unit increase", ("increases", "beta")),
        (-0.05, "[0.03-0.07] unit increase", ("decreases", "beta")),
        (-0.05, None, ("decreases", "beta")),
        (0.05, None, ("unknown", "")),
        (0.05, "NR", ("unknown", "")),
    ],
)
def test_the_increase_text_and_a_bare_beta_are_unchanged(
    value: float, ci: str | None, expected: tuple[str, str]
) -> None:
    assert _effect_direction("A", value, ci) == expected


@pytest.mark.parametrize(
    ("value", "ci", "expected"),
    [
        (1.5, "[1.2-1.8]", ("increases", "odds_ratio")),
        (0.3, "[0.2-0.4]", ("decreases", "odds_ratio")),
        (1.0, "[0.9-1.1]", ("unknown", "")),
    ],
)
def test_the_odds_ratio_path_is_unchanged(
    value: float, ci: str, expected: tuple[str, str]
) -> None:
    assert _effect_direction("A", value, ci) == expected
