"""A record's rejected written name counts once per run, whatever the batching and the sibling.

Calls are annotated in batches of ``_BATCH_SIZE``; a site's two records can
fall in two batches, and each half call carries the whole site's naming. A
rejection belongs to its own record: it is counted once in the run, by the
call that carries that record, never again in a later batch or through a
sibling. ``C>G`` writes R1 beside a ``C>T`` record:

- R1 placed on ``C>T``: R1 is dropped from G, whose ClinVar finding is kept
  without an rsID, and ``identity_locus_conflict`` counts one dropped name;
- R1 placed off the site: the ``C>G`` half call is withheld whole, its sibling
  ``C>T`` is still annotated, and the warning counts one withheld call and no
  dropped name.

Each in either record order, with a batch of one call, the default batch, and
the site's two records at the default batch boundary (calls 5,000 and 5,001).
"""

from __future__ import annotations

import pytest
from test_one_alt_naming_and_id_column_rules import (
    P38,
    R1,
    analyze,
    caches,
    findings,
    vcf,
    warning,
)

from allelix.reports import _pipeline

ELSEWHERE = 555000
# the helper writes one flank first: 4,998 unrelated calls put the site at calls 5,000 and 5,001
FILL = [(100002 + i, ".", "G", "T", "0/1") for i in range(4998)]


def _message(report):
    return next(
        w["message"] for w in report["report_warnings"] if w["code"] == "identity_locus_conflict"
    )


def _site(build, sibling_gt, reverse):
    pos = P38 if build == "GRCh38" else P38 - 100
    rows = [(pos, R1, "C", "G", "0/1"), (pos, ".", "C", "T", sibling_gt)]
    return rows[::-1] if reverse else rows


def _run(tmp_path, rows, placed, build="GRCh38"):
    data = caches(
        tmp_path / "data",
        identity=[(R1, placed, "C", "T" if placed == P38 else "G")],
        clinvar=[("", P38, "C", "G"), ("", P38, "C", "T")],
    )
    return analyze(data, vcf(tmp_path / "in.vcf", rows, build), tmp_path / "out.json", build=build)


def _one_dropped_name(report):
    assert ("", "G") in findings(report, "clinvar")
    assert (R1, "G") not in findings(report, "clinvar")
    assert warning(report, "identity_locus_conflict") == 1, report["report_warnings"]
    message = _message(report)
    assert "1 written rsID(s) were dropped" in message and "call(s) carry" not in message, message


def _one_withheld_call(report):
    assert findings(report, "clinvar") == {("", "T")}
    assert warning(report, "identity_locus_conflict") == 1, report["report_warnings"]
    message = _message(report)
    assert "1 call(s) carry an rsID" in message, message
    assert "written rsID(s) were dropped" not in message, message


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("sibling_gt", ["0/0", "0/1"])
@pytest.mark.parametrize("batch_size", [1, 5000])
@pytest.mark.parametrize("reverse", [False, True])
def test_one_rejected_record_is_counted_once_across_batches(
    tmp_path, monkeypatch, build, sibling_gt, batch_size, reverse
):
    monkeypatch.setattr(_pipeline, "_BATCH_SIZE", batch_size)
    _one_dropped_name(_run(tmp_path, _site(build, sibling_gt, reverse), P38, build))


@pytest.mark.parametrize("reverse", [False, True])
def test_the_default_batch_boundary_counts_the_record_once(tmp_path, reverse):
    assert _pipeline._BATCH_SIZE == 5000
    _one_dropped_name(_run(tmp_path, FILL + _site("GRCh38", "0/1", reverse), P38))


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("batch_size", [1, 5000])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_withheld_sibling_is_not_counted_again_as_a_dropped_name(
    tmp_path, monkeypatch, build, batch_size, reverse
):
    monkeypatch.setattr(_pipeline, "_BATCH_SIZE", batch_size)
    _one_withheld_call(_run(tmp_path, _site(build, "0/1", reverse), ELSEWHERE, build))


@pytest.mark.parametrize("reverse", [False, True])
def test_a_withheld_sibling_at_the_default_batch_boundary(tmp_path, reverse):
    _one_withheld_call(_run(tmp_path, FILL + _site("GRCh38", "0/1", reverse), ELSEWHERE))


def test_two_sites_each_count_their_own_record(tmp_path, monkeypatch):
    # one dropped name at each of two sites, in batches of one: two, not one and not four
    monkeypatch.setattr(_pipeline, "_BATCH_SIZE", 1)
    other = P38 + 50
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "C", "T"), ("rs880271205", other, "C", "T")],
        clinvar=[("", P38, "C", "G"), ("", other, "C", "G")],
    )
    rows = [
        (P38, R1, "C", "G", "0/1"),
        (P38, ".", "C", "T", "0/1"),
        (other, "rs880271205", "C", "G", "0/1"),
        (other, ".", "C", "T", "0/1"),
    ]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json")
    assert warning(report, "identity_locus_conflict") == 2, report["report_warnings"]
    assert "2 written rsID(s) were dropped" in _message(report)
