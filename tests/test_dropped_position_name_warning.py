"""ClinVar's own rsID placed elsewhere on a merged call is the conflict, never a dropped name.

ADR-0063: for a record of one real ALT or several, ClinVar's own rsID that the identity table
places at another locus makes the call the whole-call conflict where no written or listed rsID
names it; the conflict counts no dropped name.
"""

from single_locus_source_caches import P38, analyze, caches, found, vcf

STALE = "rs880271501"


def test_a_position_found_name_placed_elsewhere_makes_the_merged_call_the_conflict(tmp_path):
    data = caches(
        tmp_path / "data",
        clinvar=[(STALE, "G", "A")],
        identity=[(STALE, P38 + 500, "C", "A")],
        gwas=[(STALE, "A")],
    )
    report = analyze(
        data, vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A,C", "1/2")]), tmp_path / "o.json"
    )
    assert found(report, "clinvar") == set()
    warnings = {w["code"]: w for w in report["report_warnings"]}
    assert warnings["identity_locus_conflict"]["count"] == 1
    assert "position_found_rsid_dropped" not in warnings, warnings
