"""A malformed block cannot enter the locus watch before its bounds are refused."""

import pytest
from test_file_integer_refusals import row, write_vcf

from allelix.parsers.vcf import VcfParser


@pytest.mark.parametrize(
    "end", ["\u00b2", "9" * 5000, "150"], ids=["superscript", "overlong", "valid"]
)
@pytest.mark.parametrize("fmt", ["GT", "GT:GQ:DP"])
@pytest.mark.parametrize("named", [False, True])
def test_block_bound_is_checked_before_reference_states(tmp_path, end, fmt, named):
    block = row(
        pos="100", rid="rs5" if named else ".", alt="<NON_REF>", info="END=" + end, gt="0/0"
    )
    if fmt == "GT":
        block[8:10] = ["GT", "0/0"]
    else:
        block[8:10] = ["GT:GQ:DP", "0/0:50:20"]
    source = write_vcf(tmp_path / "in.vcf", [block, row(pos="200", rid="rs6")])
    parser = VcfParser()
    parser.watch_reference_targets({"1": [100]}, [5])
    parser.watch({("1", 100)}, {"rs5"} if named else set(), rows=True)
    assert [v.position for v in parser.parse(source)] == [200]
    stats = parser.quality_stats
    if end == "150":
        assert stats.malformed_rows == 0
        if fmt == "GT":
            assert stats.locus_states[("1", 100)] == ("no_call", "low_gq_block")
        else:
            assert stats.locus_states[("1", 100)][0] == "reference"
            assert sum(stats.reference_calls[("1", 100)].values()) == 1
    else:
        assert stats.malformed_rows == 1
        assert ("1", 100) not in stats.locus_states
        assert ("1", 100) not in stats.block_states
        assert ("1", 100) not in stats.reference_calls
        assert "rs5" not in stats.rsid_states
    assert not parser.reference_target_calls
