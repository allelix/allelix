"""Defensive non-base vote keys cannot collide with complement-class keys."""

import pytest

from allelix.databases.gwas_loader import _vote_candidate


@pytest.mark.parametrize("text,base", [("AT", "A"), ("CG", "C")])
def test_exact_string_candidate_is_not_a_base_class(text, base):
    assert _vote_candidate(text) != _vote_candidate(base)


@pytest.mark.parametrize("left,right", [("A", "T"), ("C", "G")])
def test_complementary_single_bases_share_a_candidate(left, right):
    assert _vote_candidate(left) == _vote_candidate(right)
