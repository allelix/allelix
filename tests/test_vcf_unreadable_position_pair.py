"""Records sharing a POS that is not a number are malformed rows, never one site.

Two records in a row at one unreadable POS (``1e3``, empty, ``1,000``,
``0x10``) are each counted as malformed and skipped, as 2.7.1 counted them;
the valid records around them keep their calls, and no command stops.
"""

import pytest
from single_locus_source_caches import P38, R1, caches, invoke, vcf

from allelix.parsers.vcf import VcfParser

BAD = ["1e3", "", "1,000", "0x10"]


@pytest.mark.parametrize("position_first", [True, False])
@pytest.mark.parametrize("bad", BAD)
def test_two_records_at_one_unreadable_pos_are_two_malformed_rows(
    tmp_path, monkeypatch, bad, position_first
):
    monkeypatch.setattr(VcfParser, "_POSITION_FIRST", position_first)
    src = vcf(
        tmp_path / "in.vcf",
        [(bad, ".", "G", "A", "0/1"), (bad, ".", "G", "T", "1/0"), (P38, ".", "G", "A", "0/1")],
    )
    parser = VcfParser()
    parser.combine_split_sites = True
    calls = [(v.position, v.allele1, v.allele2) for v in parser.parse(src)]
    assert (P38, "G", "A") in calls
    assert len(calls) == 3  # the two flanks and the valid record
    assert parser.quality_stats.malformed_rows == 2
    assert parser.split_site_calls == 0


@pytest.mark.parametrize("bad", BAD)
def test_no_command_stops_on_two_records_at_one_unreadable_pos(tmp_path, bad):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")], identity=[(R1, P38, "G", "A")])
    src = vcf(
        tmp_path / "in.vcf",
        [(bad, ".", "G", "A", "0/1"), (bad, ".", "G", "T", "1/0"), (P38, ".", "G", "A", "0/1")],
    )
    for args in (
        [
            "analyze",
            src,
            "--data-dir",
            data,
            "--no-update",
            "--build",
            "GRCh38",
            "--output",
            tmp_path / "o.json",
        ],
        ["extract", src, "--data-dir", data, "--build", "GRCh38", "--snps", R1],
        [
            "analyze",
            src,
            "--panel",
            "methylation",
            "--data-dir",
            data,
            "--no-update",
            "--build",
            "GRCh38",
        ],
        [
            "analyze",
            src,
            "--only",
            "clinvar",
            "--data-dir",
            data,
            "--no-update",
            "--build",
            "GRCh38",
        ],
    ):
        result = invoke(args)
        assert result.exception is None or isinstance(result.exception, SystemExit), (
            args[0],
            repr(result.exception),
        )
        assert result.exit_code == 0, (args[0], result.output[-800:])
