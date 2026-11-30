"""Sibling preference is local to a mapped locus, not a shared position number."""

import pytest

from allelix.cli.utility import _extract_choice
from allelix.models import Variant


def _call(chrom, pos, alt, gt, line):
    return Variant(
        rsid="rs5",
        chromosome=chrom,
        position=pos,
        allele1=gt[0],
        allele2=gt[1],
        ref="G",
        input_alt=alt,
        record_index=line,
    )


@pytest.mark.parametrize("other_chrom", ["2", "X"])
def test_an_alt_at_another_chromosome_is_not_a_sibling_without_a_contig_list(other_chrom):
    first = _call("1", 100, "T", "GG", 0)
    other = _call(other_chrom, 100, "A", "GA", 1)
    assert _extract_choice([first, other], {("1", 100): "G", (other_chrom, 100): "G"}, {}) is first


def test_an_unmapped_alt_does_not_change_the_order_of_two_mapped_calls():
    first = _call("1", 100, "T", "GG", 0)
    later = _call("1", 200, "A", "GA", 1)
    elsewhere = _call("2", 100, "C", "GC", 2)
    assert (
        _extract_choice([first, later, elsewhere], {("1", 100): "G", ("1", 200): "G"}, {}) is first
    )


@pytest.mark.parametrize("rank", [{}, {"1": 0}])
def test_a_true_sibling_alt_still_beats_its_reference_record(rank):
    first = _call("1", 100, "T", "GG", 0)
    sibling = _call("1", 100, "A", "GA", 1)
    assert _extract_choice([first, sibling], {("1", 100): "G"}, rank) is sibling


def test_a_repeated_alt_field_still_keeps_line_order():
    first = _call("1", 100, "A", "GG", 0)
    later = _call("1", 100, "A", "AA", 1)
    assert _extract_choice([first, later], {("1", 100): "G"}, {}) is first
