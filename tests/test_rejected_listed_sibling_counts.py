"""Only records that give a call enter the listed-name counters."""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf, warning


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("rejection", ["FILTER", "FT", "GQ", "DP"])
@pytest.mark.parametrize("passing_listed", [False, True])
def test_rejected_sibling_does_not_enter_called_record_counters(
    tmp_path, build, pos, reverse, rejection, passing_listed
):
    data = caches(tmp_path / "data", clinvar=[("", "G", "A")])
    listed = f"{R1};{R2}"
    rows = [
        (pos, listed if passing_listed else ".", "G", "A", "0/1"),
        (pos, listed, "G", "T", "0/1"),
    ]
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "input.vcf", rows)
    lines = source.read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if cols[1] != str(pos) or cols[4] != "T":
            continue
        if rejection == "FILTER":
            cols[6] = "LowQual"
        elif rejection == "FT":
            cols[8] += ":FT"
            cols[9] += ":LowQual"
        elif rejection == "GQ":
            cols[9] = "0/1:5:30"
        else:
            cols[9] = "0/1:99:0"
        lines[i] = "\t".join(cols)
    source.write_text("\n".join(lines) + "\n")
    report = analyze(data, source, tmp_path / "report.json", "--min-gq", 20, build=build)
    # the passing record's list names its ALT, by R1; its two rsIDs, unplaced, are unbound
    assert warning(report, "listed_rsid_unnamed") == 0
    assert warning(report, "listed_rsid_unbound") == 2 * int(passing_listed)
    # The exact same rejected row, without a passing sibling, contributes zero.
    alone = tmp_path / "alone.vcf"
    alone.write_text(
        "\n".join(
            line
            for line in lines
            if line.startswith("#")
            or line.split("\t")[1] != str(pos)
            or line.split("\t")[4] == "T"
        )
        + "\n"
    )
    rejected = analyze(data, alone, tmp_path / "alone.json", "--min-gq", 20, build=build)
    assert warning(rejected, "listed_rsid_unnamed") == 0
    assert warning(rejected, "listed_rsid_unbound") == 0
