"""A call is named only once every record at its position has been read.

Three records at one position: a called ``G>A`` that writes R1, then ``G>T``
and ``G>C`` at ``0/0``. The identity table places R1 on ``G>C``, so R1 is
rejected for A and the call goes on unnamed. A gVCF's ``A,<NON_REF>`` record
is no split-site component, and the reading gives its call as soon as the
second record is read; the C record read third still decides its name, as it
does for a plain ``A`` and with C read second. The same on both builds, on
the shipped naming path and on the general one.
"""

from __future__ import annotations

from dataclasses import replace

import pytest
from test_one_alt_naming_and_id_column_rules import P38, R1, caches, vcf

from allelix.annotators import _resolution
from allelix.annotators.rsid_identity import RsidIdentityAnnotator
from allelix.parsers.vcf import VcfParser


def _calls(tmp_path, build, alt_field, late_c, *, combine=True):
    pos = P38 if build == "GRCh38" else P38 - 100
    neighbors = [(pos, ".", "G", "T", "0/0"), (pos, ".", "G", "C", "0/0")]
    if not late_c:
        neighbors.reverse()
    source = vcf(tmp_path / "input.vcf", [(pos, R1, "G", alt_field, "0/1"), *neighbors], build)
    parser = VcfParser()
    parser.combine_split_sites = combine
    return pos, [replace(v, build=build) for v in parser.parse(source)]


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("alt_field", ["A", "A,<NON_REF>"])
@pytest.mark.parametrize("late_c", [False, True])
@pytest.mark.parametrize("optimized", [False, True])
def test_the_third_record_can_reject_the_first_records_name(
    tmp_path, monkeypatch, build, alt_field, late_c, optimized
):
    data = caches(tmp_path / "data", identity=[(R1, P38, "G", "C")])
    pos, calls = _calls(tmp_path, build, alt_field, late_c)
    monkeypatch.setattr(_resolution, "FAST_PATH", optimized)
    monkeypatch.setattr(_resolution, "CHAIN_FINAL", optimized)
    with RsidIdentityAnnotator(data) as identity:
        _resolution.resolve_batch(calls, clinvar=None, gnomad=None, identity=identity)
    (own,) = [v for v in calls if v.position == pos]
    assert own.rsid == "", (own.rsid, own.locus_records, own.naming)
    assert not own.naming_conflict, "a sibling-only rejection keeps the call"


@pytest.mark.parametrize("combine", [False, True])
@pytest.mark.parametrize("alt_field", ["A", "A,<NON_REF>"])
def test_each_call_carries_every_other_record_at_its_position(tmp_path, combine, alt_field):
    # as given, before any naming: whichever pass reads the file
    pos, calls = _calls(tmp_path, "GRCh38", alt_field, True, combine=combine)
    (own,) = [v for v in calls if v.position == pos]
    assert sorted(r[2] for r in own.locus_records) == ["C", "T"], own.locus_records
    # the flanks, one record each, keep none, and the order is the file's
    assert [v.position for v in calls] == [100001, pos, 999991]
    assert [v.locus_records for v in calls if v.position != pos] == [(), ()]
