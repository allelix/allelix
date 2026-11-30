"""GT memoization preserves early returns and refuses unreadable integer indexes."""

import sys

import pytest

from allelix.parsers import vcf


@pytest.fixture
def long_index():
    previous = sys.get_int_max_str_digits()
    sys.set_int_max_str_digits(640)
    cache = getattr(vcf, "_GT_SHAPES", {})
    cache.clear()
    try:
        yield "9" * 641
    finally:
        sys.set_int_max_str_digits(previous)
        cache.clear()


def _read(gt, *, filt="PASS", ft="PASS", alt="A", pos="100"):
    cols = ["1", pos, ".", "G", alt, ".", filt, ".", "GT:FT", f"{gt}:{ft}"]
    stats = vcf.VcfQualityStats()
    result = vcf._parse_record(cols, "\t".join(cols), 0, stats)
    return result, stats


@pytest.mark.parametrize("first", ["x", "9"])
@pytest.mark.parametrize("early", ["filter", "sample_filter", "symbolic", "position"])
def test_uncacheable_gt_preserves_an_earlier_rejection(long_index, first, early):
    kwargs = {
        "filter": {"filt": "LowQual"},
        "sample_filter": {"ft": "LowQual"},
        "symbolic": {"alt": "<DEL>"},
        "position": {"pos": "bad"},
    }[early]
    result, stats = _read(first + "/" + long_index, **kwargs)
    assert stats.genotype_records == 0
    if early in ("filter", "sample_filter"):
        assert result == (None, (vcf.NO_CALL, vcf.REASON_FILTERED))
        assert stats.filtered_rows == 1
        assert stats.filtered_by_label == {"LowQual": 1}
    else:
        assert result == (None, None)
        assert stats.filtered_rows == 0
    assert stats.malformed_rows == int(early == "position")
    assert stats.symbolic_rows == int(early == "symbolic")
    assert stats.unusable_genotype_calls == 0


@pytest.mark.parametrize("first_long,filt", [(True, "PASS"), (True, "LowQual"), (False, "PASS")])
def test_unreadable_integer_is_unusable_or_filtered_when_reached(long_index, first_long, filt):
    gt = long_index + "/x" if first_long else "x/" + long_index
    result, stats = _read(gt, filt=filt)
    assert stats.genotype_records == 0
    assert stats.malformed_rows == 0
    if filt == "PASS":
        assert result == (None, None)
        assert stats.unusable_genotype_calls == 1
    else:
        assert result == (None, (vcf.NO_CALL, vcf.REASON_FILTERED))
        assert stats.filtered_rows == 1
        assert stats.unusable_genotype_calls == 0
