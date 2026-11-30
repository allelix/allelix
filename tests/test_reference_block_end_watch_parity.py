"""Unreadable reference-block bounds are malformed with or without a watch."""

import pytest
from test_file_integer_refusals import row, write_vcf

from allelix.parsers.vcf import VcfParser


@pytest.mark.parametrize(
    "end",
    ["²", "9" * 5000, "150", "\u0661\u0665\u0660"],
    ids=["superscript", "overlong", "ascii", "readable"],
)
@pytest.mark.parametrize("prefix", ["", "DP=3;"])
@pytest.mark.parametrize("gt", ["0/0", "./.", "0/1"])
@pytest.mark.parametrize("watched", [False, True])
def test_block_bound_refusal_precedes_all_record_states(tmp_path, end, prefix, gt, watched):
    block = row(pos="100", rid="rs5", alt="<NON_REF>", info=prefix + "END=" + end, gt=gt)
    source = write_vcf(tmp_path / "in.vcf", [block, row(pos="200", rid="rs6")])
    parser = VcfParser()
    if watched:
        parser.watch_reference_targets({"1": [100, 125]}, [5])
        parser.watch({("1", 100)}, {"rs5"}, rows=True)
    calls = list(parser.parse(source))
    assert [v.position for v in calls] == [200]
    stats = parser.quality_stats
    bad = end not in ("150", "\u0661\u0665\u0660")
    assert stats.malformed_rows == int(bad)
    if bad:
        assert "rs5" not in stats.rsid_states
        for states in (stats.locus_states, stats.block_states, stats.reference_calls):
            assert ("1", 100) not in states
        assert not parser.reference_target_calls
