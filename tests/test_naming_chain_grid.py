"""The split-site naming grid's cases, judged by the naming-chain model on every surface.

``naming_chain_grid`` builds each of the grid's 1,048 cases, and the key list is pinned by its
hash, so no case is lost or added unnoticed. Each runs through
``test_naming_chain_sweep.run_case``: both reads, every surface, extract and plink on the input
and on the annotated file read bare.
"""

import hashlib
from collections import Counter

import pytest
from naming_chain_grid import CASES as MAIN_PARAMS
from naming_chain_grid import CLINVAR, ENCODINGS, IDENTITY, SIBLING, grid_cases, grid_keys
from test_naming_chain_sweep import run_case

CASES = grid_cases()
# the hash of repr(grid_keys()): the grid's 1,048 keys, in order
KEYS_SHA256 = "70f5c631ac140fd03a800ebe060fb740e053bdecc771b647e03ff9b1a5fcd444"


def test_every_grid_case_is_a_model_case_once():
    keys = grid_keys()
    assert len(keys) == len(set(keys)) == len(CASES) == 1048
    assert hashlib.sha256(repr(keys).encode()).hexdigest() == KEYS_SHA256
    assert [(name, c) for name, c, _case in CASES] == keys
    assert len({case.key for *_k, case in CASES}) == len(CASES)
    assert Counter(case.cell for *_k, case in CASES) == {
        "grid main": 1016,
        "grid merged read as half calls": 8,
        "grid one called real ALT": 18,
        "grid listed single-ALT record": 6,
    }


def test_the_main_grid_covers_every_shape():
    assert len(MAIN_PARAMS) == len(set(MAIN_PARAMS)) > 300
    for enc in ENCODINGS:
        for ident in IDENTITY:
            assert any(c[1] == enc and c[3] == ident for c in MAIN_PARAMS)
    for sib in SIBLING:
        assert any(c[1] == "halves" and c[4] == sib for c in MAIN_PARAMS)
    for rows in CLINVAR:
        for enc in ENCODINGS:
            assert any(c[1] == enc and c[6] == rows for c in MAIN_PARAMS)
    assert any(c[0] == "GRCh37" for c in MAIN_PARAMS)


@pytest.mark.parametrize("case", [c for *_k, c in CASES], ids=[c.key for *_k, c in CASES])
def test_a_grid_case_has_one_name_per_alt_on_every_surface(tmp_path, monkeypatch, case):
    assert run_case(tmp_path, monkeypatch, case) == []
