"""Reference and missing copies contribute no called-ALT listed-name counts."""

from collections import Counter

import pytest
from allele_naming_contract_helpers import findings
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf, warning


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("sibling_gt", ["0/.", "./0", "0|.", ".|0", "0/0", "./."])
def test_reference_or_missing_sibling_does_not_enter_listed_call_counters(
    tmp_path, build, pos, reverse, sibling_gt
):
    data = caches(tmp_path / "data", identity=[(R1, P38, "G", "A")], gwas=[(R1, "A")])
    rid = f"{R1};{R2}"
    rows = [(pos, rid, "G", "A", "0/1"), (pos, rid, "G", "T", sibling_gt)]
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "input.vcf", rows)
    report = analyze(data, source, tmp_path / "report.json", build=build)
    assert findings(report, "gwas") == Counter({(R1, "A"): 1})
    assert warning(report, "listed_rsid_unnamed") == 0
    assert warning(report, "listed_rsid_unbound") == 1
    # A reference-plus-missing record alone likewise contributes neither counter.
    alone = vcf(tmp_path / "alone.vcf", [(pos, rid, "G", "T", sibling_gt)])
    control = analyze(data, alone, tmp_path / "alone.json", build=build)
    assert warning(control, "listed_rsid_unnamed") == 0
    assert warning(control, "listed_rsid_unbound") == 0
