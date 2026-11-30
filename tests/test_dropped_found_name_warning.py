"""A conflict and a dropped name have separate counts.

ClinVar's own rsID that the identity table places at another locus, on a call that no written
or listed rsID names, makes the call the whole-call conflict, for a record of one real ALT or
several (ADR-0063): it is counted once in ``identity_locus_conflict`` and counts no dropped name.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, found, vcf, warning


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("written", [False, True])
def test_warning_distinguishes_a_dropped_name_from_a_rejected_call(tmp_path, build, pos, written):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A")],
        identity=[(R1, P38 + 500, "C", "A")],
        gwas=[(R1, "A")],
    )
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [(pos, R1 if written else ".", "G", "A,C", "1/2")]),
        tmp_path / "out.json",
        build=build,
    )
    # written or found by ClinVar's own row, R1 placed elsewhere makes the merged call the
    # conflict, counted once with no dropped name
    assert warning(report, "identity_locus_conflict") == 1
    assert warning(report, "position_found_rsid_dropped") == 0
    assert not report["annotations"]


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
def test_mixed_recovered_and_written_conflicts_keep_both_counts(tmp_path, build, pos):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, P38 + 100, "G", "T")],
        identity=[(R1, P38 + 500, "C", "A"), (R2, P38 + 600, "C", "T")],
    )
    source = vcf(
        tmp_path / "in.vcf",
        [
            (pos, ".", "G", "A,C", "1/2"),
            (pos + 100, R2, "G", "T", "0/1"),
        ],
    )
    report = analyze(data, source, tmp_path / "out.json", build=build)
    # the merged call (ClinVar's own R1 placed elsewhere) and the written R2 placed elsewhere
    # are each a conflict
    assert found(report, "clinvar") == set()
    assert warning(report, "identity_locus_conflict") == 2
    assert warning(report, "position_found_rsid_dropped") == 0


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
def test_two_dropped_bindings_on_one_call_count_as_two(tmp_path, build, pos):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, "G", "C")],
        identity=[(R1, P38 + 500, "G", "A"), (R2, P38 + 600, "G", "C")],
    )
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [(pos, ".", "G", "A,C", "1/2")]),
        tmp_path / "out.json",
        build=build,
    )
    # both ALTs' ClinVar rsIDs placed elsewhere: one call, one conflict, no dropped name
    assert found(report, "clinvar") == set()
    assert warning(report, "identity_locus_conflict") == 1
    assert warning(report, "position_found_rsid_dropped") == 0
