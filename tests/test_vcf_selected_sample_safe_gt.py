"""VCF recovery reads only the selected sample with the parser's safe GT rules."""

import pytest
from revision_contract_helpers import P38, R1, analyze, caches, records, vcf


def input_samples(path, gts):
    vcf(path, [(P38, ".", "G", "A,T", gts[0])])
    lines = path.read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("#CHROM"):
            lines[i] = (
                line.rsplit("\t", 1)[0] + "\t" + "\t".join(f"S{n + 1}" for n in range(len(gts)))
            )
        elif not line.startswith("#"):
            fields = line.split("\t")
            sample_gts = gts if int(fields[1]) == P38 else ["0/1"] * len(gts)
            lines[i] = "\t".join(fields[:9] + [f"{gt}:99:30" for gt in sample_gts])
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.mark.parametrize(
    "gts",
    [("1/²",), ("0/²",), ("1/" + "1" * 5000,), ("0/1", "0/²")],
    ids=["superscript-half", "superscript-reference", "long-index", "other-sample"],
)
def test_vcf_output_survives_an_unreadable_gt_index(tmp_path, gts):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    source = input_samples(tmp_path / "input.vcf", gts)
    output = tmp_path / "written.vcf"
    analyze(data, source, tmp_path / "report.json", "--sample", "S1", "--vcf-out", output)
    assert len(records(output)) == len(records(source))
    assert [r[:2] + r[3:7] + r[8:] for r in records(output)] == [
        r[:2] + r[3:7] + r[8:] for r in records(source)
    ]


@pytest.mark.parametrize("selected", [0, 1])
@pytest.mark.parametrize(
    "selected_gt,other_gt,recovered", [("0/1", "0/2", True), ("1/2", "0/1", False)]
)
def test_only_the_selected_samples_called_alts_decide_id_recovery(
    tmp_path, selected, selected_gt, other_gt, recovered
):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    gts = [other_gt, other_gt]
    gts[selected] = selected_gt
    source = input_samples(tmp_path / "input.vcf", gts)
    output = tmp_path / "written.vcf"
    analyze(
        data,
        source,
        tmp_path / "report.json",
        "--sample",
        f"S{selected + 1}",
        "--vcf-out",
        output,
    )
    (row,) = [r for r in records(output) if int(r[1]) == P38]
    assert row[2] == (R1 if recovered else ".")
    assert ("ALLELIX_ORIGINAL_ID=." in row[7]) == recovered
    assert row[9:] == [f"{gt}:99:30" for gt in gts]
