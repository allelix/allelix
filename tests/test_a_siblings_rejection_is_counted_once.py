"""A written name dropped for a sibling's placement is counted once, and the warning says so.

``C>G`` writes R1; the identity table places R1 on the ``C>T`` record beside
it. R1 is dropped from G, whose ClinVar finding is kept without an rsID, and
``identity_locus_conflict`` counts it once, whether the sibling is a ``0/0``
record (no split site) or a ``0/1`` half call (one), in either record order,
on either build. The warning tells a dropped name, whose call was still
annotated, apart from a call withheld whole, which no source read.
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

ELSEWHERE = 555000


def _message(report):
    return next(
        w["message"] for w in report["report_warnings"] if w["code"] == "identity_locus_conflict"
    )


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("sibling_gt", ["0/0", "0/1"])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_reference_siblings_rejection_is_counted_once(tmp_path, build, sibling_gt, reverse):
    pos = P38 if build == "GRCh38" else P38 - 100
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "C", "T")],
        clinvar=[("", P38, "C", "G"), ("", P38, "C", "T")],
    )
    rows = [(pos, R1, "C", "G", "0/1"), (pos, ".", "C", "T", sibling_gt)]
    if reverse:
        rows.reverse()
    report = analyze(
        data, vcf(tmp_path / "input.vcf", rows, build), tmp_path / "out.json", build=build
    )
    assert ("", "G") in findings(report, "clinvar")
    assert (R1, "G") not in findings(report, "clinvar")
    assert warning(report, "identity_locus_conflict") == 1, report["report_warnings"]
    message = _message(report)
    assert "so no source annotated them" not in message, (message, findings(report, "clinvar"))
    assert "1 written rsID(s) were dropped" in message, message
    assert "still annotated" in message


def test_a_call_withheld_whole_is_told_apart(tmp_path):
    # a lone call whose own rsID the table places elsewhere: no source reads it
    data = caches(
        tmp_path / "data", identity=[(R1, ELSEWHERE, "C", "G")], clinvar=[("", P38, "C", "G")]
    )
    report = analyze(
        data, vcf(tmp_path / "input.vcf", [(P38, R1, "C", "G", "0/1")]), tmp_path / "out.json"
    )
    assert findings(report, "clinvar") == set()
    assert warning(report, "identity_locus_conflict") == 1
    message = _message(report)
    assert "1 call(s) carry an rsID" in message and "so no source annotated them" in message
    assert "dropped" not in message, message


def test_both_kinds_in_one_file_are_counted_apart(tmp_path):
    other = P38 + 50
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "C", "T"), ("rs880271205", ELSEWHERE, "C", "G")],
        clinvar=[("", P38, "C", "G"), ("", other, "C", "G")],
    )
    rows = [
        (P38, R1, "C", "G", "0/1"),
        (P38, ".", "C", "T", "0/0"),
        (other, "rs880271205", "C", "G", "0/1"),
    ]
    report = analyze(data, vcf(tmp_path / "input.vcf", rows), tmp_path / "out.json")
    assert warning(report, "identity_locus_conflict") == 2
    message = _message(report)
    assert "1 call(s) carry an rsID" in message, message
    assert "1 written rsID(s) were dropped" in message, message
