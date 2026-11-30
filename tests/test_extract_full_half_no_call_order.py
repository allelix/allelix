"""At one placement: full call, then half call, then full no-call; stable ties."""

from dataclasses import replace

import pytest
from synthetic_call_fixtures import POS, RS, caches, extracted, write_vcf

from allelix.cli.utility import _extract_choice
from allelix.models import Variant


@pytest.mark.parametrize("build,indexed", [("GRCh37", False), ("GRCh38", False), ("GRCh38", True)])
@pytest.mark.parametrize("gt,expected", [("0/1", "A/G"), ("1/1", "A/A"), ("1", "A/A")])
@pytest.mark.parametrize("half_first", [True, False])
def test_extract_full_call_beats_half_of_same_alt_at_the_same_placement(
    tmp_path, monkeypatch, build, indexed, gt, expected, half_first
):
    data = caches(tmp_path / "data", [], [(RS, "A")], [(RS, "A")], [])
    rows = [dict(alt="A", gt="./1"), dict(alt="A", gt=gt)]
    if not half_first:
        rows.reverse()
    source = write_vcf(tmp_path / "input.vcf", build, rows)
    row = extracted(data, source, build, [RS], monkeypatch, indexed=indexed)[RS]
    # The renderer may order a heterozygote either way; missing alleles are never full.
    assert "/".join(sorted(row[3].split("/"))) == expected
    assert row[2].replace(",", "") == str(POS[build])


@pytest.mark.parametrize("with_ref", [True, False])
@pytest.mark.parametrize("reverse", [True, False])
def test_full_half_and_no_call_ranking_with_and_without_input_ref(with_ref, reverse):
    empty = Variant(RS, "1", 100, "-", "-", ref="G" if with_ref else None, record_index=0)
    half = replace(empty, allele1="A", record_index=1)
    full = replace(empty, allele1="A", allele2="G", record_index=2)
    calls = [empty, half, full]
    if reverse:
        calls.reverse()
    assert _extract_choice(calls, {("1", 100): "G"}, {"1": 0}) is full
    assert _extract_choice([empty, half], {("1", 100): "G"}, {"1": 0}) is half


def test_placement_priority_and_same_completeness_file_order_are_kept():
    empty = Variant(RS, "1", 100, "-", "-", ref="G", record_index=0)
    elsewhere_full = replace(empty, position=200, allele1="A", allele2="G", record_index=1)
    assert _extract_choice([elsewhere_full, empty], {("1", 100): "G"}, {"1": 0}) is empty
    for a1, a2 in (("A", "G"), ("A", "-"), ("-", "-")):
        earlier = replace(empty, allele1=a1, allele2=a2, record_index=3)
        later = replace(earlier, record_index=4)
        assert _extract_choice([later, earlier], {("1", 100): "G"}, {"1": 0}) is earlier


@pytest.mark.parametrize("with_ref", [True, False])
def test_half_call_still_beats_rejected_or_full_no_call(with_ref):
    empty = Variant(RS, "1", 100, "-", "-", ref="G" if with_ref else None, record_index=0)
    half = replace(empty, allele1="A", record_index=1)
    assert _extract_choice([empty, half], {("1", 100): "G"}, {"1": 0}) is half
