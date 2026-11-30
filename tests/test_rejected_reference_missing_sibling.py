"""A rejected sibling cannot supply the missing reference copy."""

import pytest
from split_site_contract_helpers import BUILDS, record, write_vcf

from allelix.parsers.vcf import VcfParser


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("gt", ["0/.", "./0", "0|.", ".|0"])
@pytest.mark.parametrize("rejection", [{"filt": "q10"}, {"ft": "LowQual"}])
def test_rejected_reference_missing_sibling_keeps_the_other_call_half(
    tmp_path, build, reverse, gt, rejection
):
    rows = [record("A", "0/1"), record("T", gt, **rejection)]
    parser = VcfParser()
    parser.combine_split_sites = True
    calls = list(
        parser.parse(write_vcf(tmp_path / "input.vcf", build, rows[::-1] if reverse else rows))
    )
    assert len(calls) == 1
    assert calls[0].is_half_call
    assert {calls[0].allele1, calls[0].allele2} == {"A", "-"}
    assert parser.split_site_calls == 2


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("gt", ["0/.", "./0", "0|.", ".|0"])
def test_passing_reference_missing_sibling_keeps_the_other_call_whole(tmp_path, build, gt):
    parser = VcfParser()
    parser.combine_split_sites = True
    calls = list(
        parser.parse(
            write_vcf(tmp_path / "input.vcf", build, [record("A", "0/1"), record("T", gt)])
        )
    )
    assert len(calls) == 1
    assert {calls[0].allele1, calls[0].allele2} == {"G", "A"}
    assert not calls[0].is_half_call
    assert parser.split_site_calls == 0
