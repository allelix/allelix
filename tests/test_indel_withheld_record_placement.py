"""A shared-frame contradiction retains each input record's high-value placement."""

import pytest
from split_site_28_helpers import extract
from split_site_contract_helpers import LENGTH, POS, run
from test_split_site_attribution_parity import _data
from test_split_site_high_value_placement import HV

CASES = {
    "short_record_ref": ("G", 0, False, True),
    "long_record_ref": ("GA", 0, False, True),
    "wrong_ref": ("T", 0, False, False),
    "other_position": ("G", 1, False, False),
    "written_wrong_ref": ("T", 0, True, True),
    "written_other_position": ("G", 1, True, True),
}


def _source(path, build, *, reverse, written, alone=False):
    rid = HV if written else "."
    rows = [("G", "A", "1/1"), ("GA", "A", "0/1")]
    if alone:
        rows = rows[:1]
    elif reverse:
        rows.reverse()
    text = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=1,length={LENGTH[build]}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "1\t100001\t.\tG\tT\t99\tPASS\t.\tGT\t0/1\n"
    )
    for ref, alt, gt in rows:
        text += f"1\t{POS[build]}\t{rid}\t{ref}\t{alt}\t99\tPASS\t.\tGT\t{gt}\n"
    path.write_text(text + "1\t999991\t.\tG\tT\t99\tPASS\t.\tGT\t0/1\n")
    return path


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize(
    "build,surface",
    [
        ("GRCh37", "analyze"),
        ("GRCh38", "analyze"),
        ("GRCh37", "sequential"),
        ("GRCh38", "sequential"),
        ("GRCh38", "indexed"),
    ],
)
def test_withheld_shared_frame_uses_each_records_ref_for_placement(
    tmp_path, monkeypatch, case, reverse, build, surface
):
    ref, shift, written, expected = CASES[case]
    root = _data(tmp_path / "data", ref=ref, shift=shift)
    path = _source(tmp_path / "input.vcf", build, reverse=reverse, written=written)
    if surface == "analyze":
        report, _ = run(root, path, tmp_path / "report.json", build)
        assert report["annotations"] == [], "The contradictory genotype stays withheld"
        assert report["input"]["total_variants"] == 2, "Only the flanks are calls"
        assert [
            w["count"] for w in report["report_warnings"] if w["code"] == "split_site_calls"
        ] == [2]
        entries = [
            r for r in report.get("high_value_unchecked", []) if r["reason"] == "split_site"
        ]
        assert [r["rsid"] for r in entries] == ([HV] if expected else [])
        if expected:
            assert entries[0]["gene"] == "COMT"
    else:
        if case == "short_record_ref":
            # Prove this identity placement reaches the short record on its own.
            single = _source(
                tmp_path / "single.vcf", build, reverse=False, written=False, alone=True
            )
            control, text = extract(
                root, single, build, [HV], monkeypatch, indexed=surface == "indexed"
            )
            assert control[HV][3] == "A/A", text
        cells, text = extract(root, path, build, [HV], monkeypatch, indexed=surface == "indexed")
        withheld = (
            cells[HV][3] == "-/-"
            and "contradict each other" in text
            and cells[HV][2].replace(",", "") == str(POS[build])
        )
        assert withheld is expected, text
