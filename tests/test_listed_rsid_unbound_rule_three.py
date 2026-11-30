"""A listed rsID is bound only by a placement or a source other than the list.

A plain single-ALT record listing ``R1;R2`` is named by rule 3 with its first listed rsID, R1.
That name comes from the list alone, so R1 is still counted in ``listed_rsid_unbound`` whether or
not the identity table places the other listed rsID (here R2 on the record's own ALT, which binds
R2).
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf

POS = {"GRCh38": P38, "GRCh37": P37}


def _count(report, code):
    return next((w["count"] for w in report["report_warnings"] if w["code"] == code), 0)


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize(
    "identity,unbound",
    [((), 2), (((R2, P38, "G", "A"),), 1)],
    ids=["nothing placed", "the second placed on the ALT"],
)
def test_rule_three_first_listed_name_is_unbound(tmp_path, build, identity, unbound):
    data = caches(
        tmp_path / "data", clinvar=[("", "G", "A")], identity=list(identity), gwas=[(R1, "A")]
    )
    source = vcf(tmp_path / "in.vcf", [(POS[build], f"{R1};{R2}", "G", "A", "0/1")])
    for n in range(2):
        out = tmp_path / f"pass{n}.vcf"
        report = analyze(data, source, tmp_path / f"pass{n}.json", "--vcf-out", out, build=build)
        assert {a["rsid"] for a in report["annotations"] if a["source"] == "clinvar"} == {R1}
        assert _count(report, "listed_rsid_unbound") == unbound, n
        assert _count(report, "listed_rsid_unnamed") == 0, n
        source = out
