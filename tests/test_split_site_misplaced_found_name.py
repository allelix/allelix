"""A position-found name that the identity table places elsewhere: the conflict of its record.

A merged ``G A,C 1/2`` with no ID is named per ALT by position. Where ClinVar's own rsID for A is
placed by the identity table at another locus, the record is the whole-call conflict (ADR-0063):
no finding, counted once in ``identity_locus_conflict``, no dropped name. At an exact pair the
conflict belongs to A's record; C's record keeps its own call.
"""

from single_locus_source_caches import P38, R2, analyze, caches, found, vcf

STALE = "rs880271501"


def _data(path):
    return caches(
        path,
        clinvar=[(STALE, "G", "A")],
        identity=[(STALE, P38 + 500, "C", "A"), (R2, P38, "G", "T")],
        gnomad=[(R2, "G", "T")],
        gwas=[(R2, "T")],
    )


def test_a_merged_call_is_the_conflict_when_its_found_name_is_placed_elsewhere(tmp_path):
    report = analyze(
        _data(tmp_path / "data"),
        vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A,C", "1/2")]),
        tmp_path / "o.json",
    )
    assert found(report, "clinvar") == set()
    codes = {w["code"]: w.get("count") for w in report["report_warnings"]}
    assert codes.get("identity_locus_conflict") == 1, codes
    assert "position_found_rsid_dropped" not in codes, codes


C_NAME = "rs880271502"  # placed on the pair's G>C


def test_a_split_pairs_record_is_the_conflict_when_its_found_name_is_placed_elsewhere(tmp_path):
    # the conflict belongs to A's record: C's record keeps its own call and its ClinVar finding
    data = caches(
        tmp_path / "data",
        clinvar=[(STALE, "G", "A"), (C_NAME, "G", "C")],
        identity=[(STALE, P38 + 500, "C", "A"), (C_NAME, P38, "G", "C"), (R2, P38, "G", "T")],
        gnomad=[(R2, "G", "T")],
        gwas=[(R2, "T")],
    )
    rows = [(P38, ".", "G", "A", "1/0"), (P38, ".", "G", "C", "0/1")]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json")
    assert found(report, "clinvar") == {(C_NAME, "C", "heterozygous")}
    codes = {w["code"]: w.get("count") for w in report["report_warnings"]}
    assert codes.get("identity_locus_conflict") == 1, codes
    assert "position_found_rsid_dropped" not in codes, codes
