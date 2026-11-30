"""A merged real ALT + ``*`` call at a high-value placement keeps the spanning-deletion reason.

``G A,* 1/2`` is a half call of A (the deleted copy unknown); at a high-value
placement it is listed in ``high_value_no_calls`` as overlapped by a deletion on
one copy (``spanning_deletion``), as 2.7.1 listed it, never as "no genotype called".
"""

import pytest
from single_locus_source_caches import HV, P38, analyze, caches, vcf


@pytest.mark.parametrize(("alts", "gt"), [("A,*", "1/2"), ("*,A", "1/2"), ("A,*", "2|1")])
def test_a_real_alt_beside_a_star_keeps_the_spanning_deletion_reason(tmp_path, alts, gt):
    data = caches(
        tmp_path / "data",
        clinvar=[(HV, "G", "A")],
        identity=[(HV, P38, "G", "A")],
        gwas=[(HV, "A")],
    )
    report = analyze(
        data, vcf(tmp_path / "in.vcf", [(P38, ".", "G", alts, gt)]), tmp_path / "o.json"
    )
    reasons = {e["rsid"]: e["reason"] for e in report.get("high_value_no_calls", [])}
    assert reasons.get(HV) == "spanning_deletion", reasons
