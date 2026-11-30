"""An unreadable block endpoint is malformed on every reference-target reading path."""

import pytest
from test_file_integer_refusals import row, write_vcf

from allelix.parsers.vcf import VcfParser


@pytest.mark.parametrize("bad", ["²", "9" * 5000], ids=["superscript", "overlong"])
@pytest.mark.parametrize("fmt", ["GT", "GT:DP"])
@pytest.mark.parametrize("gt", ["0/0", "0|0", "0"])
@pytest.mark.parametrize("named_watch", [False, True])
def test_unreadable_block_end_never_makes_a_reference_call(tmp_path, bad, fmt, gt, named_watch):
    block = row(
        pos="100", rid="rs5" if named_watch else ".", alt="<NON_REF>", info="END=" + bad, gt=gt
    )
    if fmt == "GT":
        block[8:10] = ["GT", gt]
    source = write_vcf(tmp_path / "in.vcf", [block, row(pos="200")])
    parser = VcfParser()
    parser.watch_reference_targets({"1": [100]}, [5])
    if named_watch:
        parser.watch({("1", 100)}, {"rs5"}, rows=True)
    assert [v.position for v in parser.parse(source)] == [200]
    assert parser.quality_stats.malformed_rows == 1
    assert not parser.reference_target_calls


@pytest.mark.parametrize("fmt", ["GT", "GT:DP"])
@pytest.mark.parametrize("end", ["150", "+150", " 150", "1_50", "\u0661\u0665\u0660"])
def test_readable_end_keeps_the_reference_block_reading(tmp_path, fmt, end):
    block = row(pos="100", rid=".", alt="<NON_REF>", info="END=" + end, gt="0/0")
    if fmt == "GT":
        block[8:10] = ["GT", "0/0"]
    source = write_vcf(tmp_path / "in.vcf", [block, row(pos="200")])
    parser = VcfParser()
    parser.watch_reference_targets({"1": [100]}, [5])
    assert [v.position for v in parser.parse(source)] == [200]
    assert parser.quality_stats.malformed_rows == 0
    assert not parser.reference_target_calls
