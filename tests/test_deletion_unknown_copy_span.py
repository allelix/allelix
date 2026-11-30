"""A missing copy can carry a deletion even beside an unreadable index."""

import pytest

from allelix.parsers.vcf import VcfQualityStats, _deletion_span_for


@pytest.mark.parametrize("info", ["END=150", "SVLEN=-50"])
@pytest.mark.parametrize("bad", ["²", "9" * 4301], ids=["superscript", "overlong"])
@pytest.mark.parametrize(
    "gt,possible", [("./{bad}", True), ("{bad}|.", True), ("1/{bad}", True), ("{bad}", False)]
)
def test_missing_copy_keeps_possible_span(info, bad, gt, possible):
    cols = ["1", "100", ".", "G", "<DEL>", ".", "PASS", info, "GT", gt.format(bad=bad)]
    span = _deletion_span_for(cols, 100, 0, VcfQualityStats())
    assert span == ((101, 150) if possible else None)
