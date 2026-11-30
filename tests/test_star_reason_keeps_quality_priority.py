"""A spanning deletion upgrades caller no_call, not a user's quality-gate reason."""

import pytest
from revision_contract_helpers import HV, P37, P38, analyze, caches, vcf

from allelix.parsers.vcf import strongest_state


@pytest.mark.parametrize(
    "reason", ["filtered", "low_gq_call", "low_dp_call", "unclassified", "no_call"]
)
@pytest.mark.parametrize("star_first", [False, True])
def test_star_changes_only_the_caller_no_call_reason(reason, star_first):
    other = ("no_call", reason)
    star = ("no_call", "spanning_deletion")
    first, second = (star, other) if star_first else (other, star)
    expected = star if reason == "no_call" else first
    assert strongest_state(first, second) == expected


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reason", ["filtered", "low_gq_call", "no_call"])
@pytest.mark.parametrize("star_first", [False, True])
def test_high_value_reason_preserves_quality_options_beside_a_star(
    tmp_path, build, pos, reason, star_first
):
    data = caches(
        tmp_path / "data",
        clinvar=[(HV, "G", "A")],
        identity=[(HV, P38, "G", "A")],
        gwas=[(HV, "A")],
    )
    gt = "./." if reason == "no_call" else "0/1"
    rows = [(pos, ".", "G", "A", gt), (pos, ".", "G", "*", "0/1")]
    if star_first:
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    lines = source.read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if cols[1] == str(pos) and cols[4] == "A":
            if reason == "filtered":
                cols[6] = "LowQual"
            elif reason == "low_gq_call":
                cols[9] = "0/1:5:30"
            lines[i] = "\t".join(cols)
    source.write_text("\n".join(lines) + "\n")
    report = analyze(data, source, tmp_path / "out.json", "--min-gq", 20, build=build)
    reasons = {r["rsid"]: r["reason"] for r in report["high_value_no_calls"]}
    expected = "spanning_deletion" if star_first or reason == "no_call" else reason
    assert reasons[HV] == expected
