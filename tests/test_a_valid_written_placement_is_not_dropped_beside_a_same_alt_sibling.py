"""A valid written placement is not dropped when a ClinVar name outranks it.

A passing record has the same findings and counters alone and beside an
uncalled or filtered copy of its ALT. Rule 2a may choose R2 instead of the
written R3; identity still places R3 on that record's T. The empty ClinVar
name is the control.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf

R3 = "rs880271203"


def counts(report):
    answer = {"identity_locus_conflict": 0, "position_found_rsid_dropped": 0}
    for warning in report["report_warnings"]:
        if warning["code"] in answer:
            answer[warning["code"]] += warning.get("count") or 0
    return answer


@pytest.mark.parametrize("build,pos", [("GRCh38", P38), ("GRCh37", P37)])
@pytest.mark.parametrize("gt", ["0/2", "2/2"])
@pytest.mark.parametrize("first", [False, True])
@pytest.mark.parametrize("filtered", [False, True])
@pytest.mark.parametrize("clinvar_name", ["", R2])
def test_valid_written_placement_is_not_dropped_when_another_name_wins(
    tmp_path, build, pos, gt, first, filtered, clinvar_name
):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A"), (clinvar_name, "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "G", "T")],
    )
    call = (pos, R3, "G", "A,T", gt)
    sibling = (pos, ".", "G", "T", "0/1" if filtered else "./.")
    alone = analyze(
        data, vcf(tmp_path / "alone.vcf", [call]), tmp_path / "alone.json", build=build
    )
    source = vcf(tmp_path / "beside.vcf", [sibling, call] if first else [call, sibling])
    if filtered:
        lines = []
        for line in source.read_text().splitlines():
            cells = line.split("\t")
            if not line.startswith("#") and cells[1] == str(pos) and cells[4] == "T":
                cells[6] = "LowQual"
                line = "\t".join(cells)
            lines.append(line)
        source.write_text("\n".join(lines) + "\n")
    beside = analyze(data, source, tmp_path / "beside.json", build=build)

    def labels(report):
        return sorted(
            (row["rsid"], row.get("alt"))
            for row in report["annotations"]
            if row["source"] == "clinvar" and row["position"] == pos
        )

    expected = clinvar_name or R3
    assert (expected, "T") in labels(alone)
    assert labels(beside) == labels(alone)
    assert counts(alone) == {"identity_locus_conflict": 0, "position_found_rsid_dropped": 0}
    assert counts(beside) == counts(alone), (counts(beside), counts(alone))
