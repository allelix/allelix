"""The split form of a real ALT beside ``*`` keeps the spanning-deletion reason in any order."""

import pytest
from single_locus_source_caches import HV, P38, analyze, caches, vcf


@pytest.mark.parametrize("reverse", [False, True])
def test_the_split_star_form_is_a_spanning_deletion_in_any_order(tmp_path, reverse):
    data = caches(
        tmp_path / "data",
        clinvar=[(HV, "G", "A")],
        identity=[(HV, P38, "G", "A")],
        gwas=[(HV, "A")],
    )
    rows = [(P38, ".", "G", "A", "1/."), (P38, ".", "G", "*", "./1")]
    if reverse:
        rows.reverse()
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json")
    reasons = {e["rsid"]: e["reason"] for e in report.get("high_value_no_calls", [])}
    assert reasons.get(HV) == "spanning_deletion", reasons
