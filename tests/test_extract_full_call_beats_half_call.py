"""extract shows a full call before a half call of the same ALT at one placement."""

import pytest
from test_extract_duplicate_placements import RSID, _both, _cache, _input, _row

from allelix.models import NO_CALL_MARKER


@pytest.mark.parametrize(
    ("half", "full", "expected"),
    [("./1", "0/1", ("A", "G")), ("1/.", "0/1", ("A", "G")), ("./1", "1/1", ("A", "A"))],
    ids=["dot_first_het", "dot_second_het", "dot_first_hom"],
)
@pytest.mark.parametrize("half_first", [True, False], ids=["half_first", "full_first"])
def test_full_call_beats_half_call_at_placement(
    tmp_path, monkeypatch, half, full, expected, half_first
):
    rows = [_row(100, half), _row(100, full)]
    source = _input(tmp_path, rows if half_first else rows[::-1])
    # Indexed and sequential, each the same.
    for found in _both(tmp_path, monkeypatch, _cache(tmp_path, 100), source):
        chrom, pos, a1, a2, *_ = found[RSID]
        assert (chrom, pos) == ("1", 100)
        assert sorted((a1, a2)) == sorted(expected), (
            f"{full} names both alleles; the {half} half call must not hide it, "
            "whatever the record order"
        )


def test_half_call_still_beats_full_no_call(tmp_path, monkeypatch):
    source = _input(tmp_path, [_row(100, "./."), _row(100, "./1")])
    for found in _both(tmp_path, monkeypatch, _cache(tmp_path, 100), source):
        assert sorted(found[RSID][2:4]) == sorted(("A", NO_CALL_MARKER))


def test_half_call_at_placement_still_beats_full_call_elsewhere(tmp_path, monkeypatch):
    source = _input(tmp_path, [_row(100, "./1"), _row(300, "0/1")])
    for found in _both(tmp_path, monkeypatch, _cache(tmp_path, 100), source):
        assert found[RSID][:2] == ("1", 100)
