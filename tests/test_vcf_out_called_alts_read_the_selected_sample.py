"""--vcf-out counts a multi-ALT record's called real ALTs in the selected sample only.

It reads each GT index with the parser's own reading.

An index Python cannot read (a superscript digit, or one longer than its
digit limit) names no allele there, as in the parser, and never stops the
run. Another sample's GT does not decide whether the record's ID column takes
the call's rsID: the rule is about the person's call.
"""

from __future__ import annotations

import pytest
from revision_contract_helpers import P38, analyze, caches, records

SUP2 = chr(0xB2)
FLANKS = [(100001, ".", "G", "T"), (999991, ".", "G", "T")]


def _vcf(path, rows, samples):
    """rows: (pos, id, ref, alt, gts) with one GT per sample; flanks keep the file analyzable."""
    text = (
        "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
        '##ALT=<ID=NON_REF,Description="Any other allele">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
    )
    full = [(p, i, r, a, ("0/1",) * len(samples)) for p, i, r, a in FLANKS[:1]]
    full += rows
    full += [(p, i, r, a, ("0/1",) * len(samples)) for p, i, r, a in FLANKS[1:]]
    for pos, rid, ref, alt, gts in full:
        text += f"1\t{pos}\t{rid}\t{ref}\t{alt}\t99\tPASS\t.\tGT\t" + "\t".join(gts) + "\n"
    path.write_text(text)
    return path


@pytest.mark.parametrize(
    ("gts", "samples"),
    [
        ((f"1/{SUP2}",), ("S",)),
        ((f"0/{SUP2}",), ("S",)),
        (("1/" + "1" * 5000,), ("S",)),  # longer than Python's 4,300-digit limit
        (("0/1", f"0/{SUP2}"), ("S1", "S2")),  # only the other sample's index is unreadable
    ],
)
def test_an_unreadable_gt_index_on_a_multi_alt_record_never_stops_vcf_out(tmp_path, gts, samples):
    data = caches(tmp_path / "data", clinvar=[("rs111", "G", "A")])
    source = _vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A,C", gts)], samples)
    extra = ("--sample", samples[0]) if len(samples) > 1 else ()
    out = tmp_path / "out.vcf"
    analyze(data, source, tmp_path / "out.json", "--vcf-out", out, *extra)
    written = records(out)
    assert [(r[1], r[3], r[4]) for r in written] == [
        ("100001", "G", "T"),
        (str(P38), "G", "A,C"),
        ("999991", "G", "T"),
    ]


def test_only_the_selected_sample_decides_a_multi_alt_record_s_id(tmp_path):
    # S1 calls one real ALT (A); S2 calls both. Read as S1, the record has one called real
    # ALT, so its "." ID takes the rsID its call is named by.
    data = caches(
        tmp_path / "data", clinvar=[("rs111", "G", "A")], identity=[("rs111", P38, "G", "A")]
    )
    source = _vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A,C", ("0/1", "1/2"))], ("S1", "S2"))
    out = tmp_path / "out.vcf"
    analyze(data, source, tmp_path / "out.json", "--vcf-out", out, "--sample", "S1")
    (row,) = [r for r in records(out) if r[1] == str(P38)]
    assert row[2] == "rs111", row[:8]
    assert "ALLELIX_ORIGINAL_ID=." in row[7], row[7]
