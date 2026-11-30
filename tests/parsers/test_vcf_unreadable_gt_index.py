"""A GT index Python cannot read is unusable, on any record, and never raises.

``str.isdigit`` accepts digits ``int`` refuses: a non-ASCII digit (``²``) and
one longer than Python's digit limit. Such an index names no allele, as
``x`` does: an ordinary record is counted in ``unusable_genotype_calls`` and
gives no call; a ``<DEL>`` record stays a symbolic row with no span; the
watcher reads the record without converting it; the rest of the file is
read.
"""

from __future__ import annotations

import sys
from typing import TYPE_CHECKING

import pytest

from allelix.parsers import vcf

if TYPE_CHECKING:
    from pathlib import Path


@pytest.fixture
def long_index():
    previous = sys.get_int_max_str_digits()
    sys.set_int_max_str_digits(640)
    vcf._GT_SHAPES.clear()
    try:
        yield "9" * 641
    finally:
        sys.set_int_max_str_digits(previous)
        vcf._GT_SHAPES.clear()


SUP2 = chr(0xB2)
UNREADABLE = [f"0/{SUP2}", f"1/{SUP2}", SUP2, f"./{SUP2}", f"{SUP2}/1", f"{SUP2}|0"]


def _cols(gt: str, *, alt: str = "A", info: str = ".", filt: str = "PASS") -> list[str]:
    return ["1", "100", ".", "G", alt, ".", filt, info, "GT", gt]


@pytest.mark.parametrize("want_state", [False, True])
@pytest.mark.parametrize("gt", UNREADABLE)
def test_an_ordinary_record_is_an_unusable_call(gt: str, want_state: bool):
    stats = vcf.VcfQualityStats()
    cols = _cols(gt)
    result = vcf._parse_record(cols, "\t".join(cols), 0, stats, want_state=want_state)
    assert result == (None, None)
    assert stats.unusable_genotype_calls == 1
    assert stats.genotype_records == 0
    assert stats.malformed_rows == 0


@pytest.mark.parametrize("gt", ["0/{long}", "{long}/x", "x/{long}", "{long}"])
def test_an_index_past_the_digit_limit_is_an_unusable_call(long_index: str, gt: str):
    stats = vcf.VcfQualityStats()
    cols = _cols(gt.format(long=long_index))
    assert vcf._parse_record(cols, "\t".join(cols), 0, stats) == (None, None)
    assert stats.unusable_genotype_calls == 1
    assert stats.malformed_rows == 0


@pytest.mark.parametrize("gt", UNREADABLE)
def test_a_filtered_record_is_filtered_first(gt: str):
    stats = vcf.VcfQualityStats()
    cols = _cols(gt, filt="LowQual")
    assert vcf._parse_record(cols, "\t".join(cols), 0, stats) == (
        None,
        (vcf.NO_CALL, vcf.REASON_FILTERED),
    )
    assert stats.filtered_rows == 1
    assert stats.unusable_genotype_calls == 0


@pytest.mark.parametrize("info", ["END=150", "SVLEN=-50", "SVTYPE=DEL;END=150;SVLEN=-50"])
@pytest.mark.parametrize("gt", UNREADABLE)
def test_a_deletion_record_is_a_symbolic_row_with_no_span(gt: str, info: str):
    stats = vcf.VcfQualityStats()
    cols = _cols(gt, alt="<DEL>", info=info)
    gate = vcf.VcfQualityStats(kept_filtered=False, min_gq=20)
    # An unreadable index is skipped as x is: an unknown allele (``./²``, ADR-0064) or a
    # readable index naming the deletion (``1/²``, ``²/1``) keeps the span; ``0/²``,
    # ``²`` and ``²|0`` name no deletion.
    span = vcf._deletion_span_for(cols, 100, 0, gate)
    assert span == ((101, 150) if "." in gt or "1" in gt else None)
    assert vcf._parse_record(cols, "\t".join(cols), 0, stats, want_state=True) == (
        None,
        (vcf.NO_CALL, vcf.REASON_SYMBOLIC),
    )
    assert stats.symbolic_rows == 1
    assert stats.unusable_genotype_calls == 0


@pytest.mark.parametrize("ref,alt", [("G", "A"), ("GAT", "G"), ("G", "GTT"), ("G", "<DEL>")])
@pytest.mark.parametrize("gt", UNREADABLE)
def test_the_watcher_reads_the_changed_bases_without_converting(gt: str, ref: str, alt: str):
    alleles = [a for a in gt.replace("|", "/").split("/") if a]
    known = [a for a in alleles if a == "." or (a.isascii() and a.isdigit())]
    assert vcf._changed_positions(100, ref, alt, alleles) == vcf._changed_positions(
        100, ref, alt, known
    )


def test_points_at_and_names_real_alt_refuse_an_unreadable_index(long_index: str):
    for index in (SUP2, long_index):
        assert vcf._points_at(index, ["A", "*"]) is False
        assert vcf._points_at(index, ["A", "*"], "*") is False
        assert vcf._names_real_alt(index, ["A", "*"]) is False


@pytest.mark.parametrize("alt,info", [("A", "."), ("<DEL>", "END=1200"), ("<DEL>", "SVLEN=-200")])
@pytest.mark.parametrize("gt", UNREADABLE)
def test_a_file_is_read_to_the_end(tmp_path: Path, gt: str, alt: str, info: str):
    path = tmp_path / "in.vcf"
    rows = [
        ["1", "1000", ".", "G", alt, ".", "PASS", info, "GT", gt],
        ["1", "1100", "rs1", "C", "T", ".", "PASS", ".", "GT", "0/1"],
        ["1", "2000", "rs2", "A", "G", ".", "PASS", ".", "GT", "1/1"],
    ]
    header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    path.write_text(header + "".join("\t".join(r) + "\n" for r in rows), encoding="utf-8")
    parser = vcf.VcfParser()
    parser.watch({("1", 1000), ("1", 1100), ("1", 1150), ("1", 2000)}, set())
    calls = list(parser.parse(path))
    read = [(v.position, v.allele1, v.allele2) for v in calls]
    assert read == [(1100, "C", "T"), (2000, "G", "G")]
    assert parser.quality_stats.unusable_genotype_calls == int(alt == "A")


@pytest.mark.parametrize("gt", ["0/" + chr(0x661), chr(0x661) + "|0", "0/" + chr(0x6F1)])
def test_a_digit_int_reads_keeps_its_call(gt: str):
    """Arabic-Indic digits are decimal digits ``int`` reads: the index names its ALT, as before."""
    stats = vcf.VcfQualityStats()
    cols = _cols(gt)
    variant, _state = vcf._parse_record(cols, "\t".join(cols), 0, stats)
    assert variant is not None
    assert sorted((variant.allele1, variant.allele2)) == ["A", "G"]
    assert stats.unusable_genotype_calls == 0


@pytest.mark.parametrize("want_state", [False, True])
@pytest.mark.parametrize("bad", [*UNREADABLE, "x/1", "0/x"])
@pytest.mark.parametrize("alt", ["<NON_REF>", "<*>"])
def test_a_symbolic_only_record_counts_nothing_as_x_does(bad: str, alt: str, want_state: bool):
    """A reference block's GT names no sequence: unreadable or ``x``, no unusable call."""
    stats = vcf.VcfQualityStats()
    cols = _cols(bad, alt=alt)
    vcf._parse_record(cols, "\t".join(cols), 0, stats, want_state=want_state)
    assert stats.unusable_genotype_calls == 0
    assert stats.malformed_rows == 0


@pytest.mark.parametrize("info", ["END=150", "SVLEN=-50"])
@pytest.mark.parametrize(
    "gt,span",
    [
        (f"1/{SUP2}", (101, 150)),  # 1 is the deletion; the unreadable index is skipped, as x is
        (f"{SUP2}/1", (101, 150)),
        (f"1|{SUP2}", (101, 150)),
        ("1/x", (101, 150)),
        (f"0/{SUP2}", None),  # no readable index names the deletion
        (SUP2, None),
        ("0/x", None),
    ],
)
def test_an_unreadable_index_is_skipped_and_the_readable_one_keeps_the_deletion(gt, span, info):
    gate = vcf.VcfQualityStats(kept_filtered=False, min_gq=20)
    assert vcf._deletion_span_for(_cols(gt, alt="<DEL>", info=info), 100, 0, gate) == span


@pytest.mark.parametrize("info", ["END=²", "DP=3;END=²", "END=" + "9" * 5000])
@pytest.mark.parametrize("watched", [False, True])
def test_a_block_with_an_unreadable_end_is_one_malformed_row_watched_or_not(
    tmp_path: Path, info: str, watched: bool, long_index: str
):
    info = info.replace("9" * 5000, long_index)
    path = tmp_path / "in.vcf"
    rows = [
        ["1", "100", ".", "G", "<NON_REF>", ".", "PASS", info, "GT", "0/0"],
        ["1", "200", "rs2", "A", "G", ".", "PASS", ".", "GT", "0/1"],
    ]
    header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    path.write_text(header + "".join("\t".join(r) + "\n" for r in rows), encoding="utf-8")
    parser = vcf.VcfParser()
    if watched:
        parser.watch_reference_targets({"1": [120]}, [5])
    assert [v.position for v in parser.parse(path)] == [200]
    assert parser.quality_stats.malformed_rows == 1
