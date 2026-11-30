"""Records at one position are decided by groups that change the same reference bases.

Each group of records that overlap is decided on its own by the split-site rules, and a group that
overlaps no other is read on its own, as 2.7.1 reads it. So a 1/2 SNV site beside a deletion of the
next base reads the same split (bcftools norm -m-, vt decompose) as merged: A, T and the deletion
each give their own call. A record that does not pass and overlaps a passing carrier puts that
group under the split-site rules: a heterozygote beside a filtered or fully missing record of
another ALT stays the documented half call, whatever a disjoint record beside them holds.
"""

import pytest
from revision_contract_helpers import HEADER, P38, analyze, caches, warning

R1, R2, R3 = "rs880271201", "rs880271202", "rs880271203"


def _vcf(path, rows):
    """rows: (ref, alt, gt[, filter]) at P38, IDs '.', between two unrelated flanks."""
    text = HEADER + "1\t100001\t.\tG\tT\t99\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n"
    for row in rows:
        ref, alt, gt = row[:3]
        filt = row[3] if len(row) > 3 else "PASS"
        text += f"1\t{P38}\t.\t{ref}\t{alt}\t99\t{filt}\t.\tGT:GQ:DP\t{gt}:99:30\n"
    path.write_text(text + "1\t999991\t.\tG\tT\t99\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n")
    return path


def _found(report, source):
    return {(a["alt"], a["rsid"]) for a in report["annotations"] if a["source"] == source}


SITE = {
    "clinvar": [("", "G", "A"), ("", "G", "T"), ("", P38, "GA", "G"), ("", "G", "C")],
    "identity": [(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "GA", "G")],
}
SPLIT = {
    "bcftools split 1/0 0/1": [("G", "A", "1/0"), ("G", "T", "0/1"), ("GA", "G", "0/1")],
    "the deletion written first": [("GA", "G", "0/1"), ("G", "A", "1/0"), ("G", "T", "0/1")],
    "vt split 1/. ./1": [("G", "A", "1/."), ("G", "T", "./1"), ("GA", "G", "0/1")],
    "phased, one phase set": [("G", "A", "1|0"), ("G", "T", "0|1"), ("GA", "G", "1|0")],
}


@pytest.mark.parametrize("case", list(SPLIT))
def test_a_split_snv_site_beside_a_disjoint_deletion_reads_as_its_merged_form(tmp_path, case):
    data = caches(tmp_path / "data", **SITE)
    split = analyze(data, _vcf(tmp_path / "s.vcf", SPLIT[case]), tmp_path / "s.json")
    merged = analyze(
        data,
        _vcf(tmp_path / "m.vcf", [("G", "A,T", "1/2"), ("GA", "G", "0/1")]),
        tmp_path / "m.json",
    )
    assert {alt for alt, _ in _found(split, "clinvar")} >= {"A", "T", "G"}, (
        _found(split, "clinvar"),
        warning(split, "split_site_calls"),
    )
    assert {alt for alt, _ in _found(merged, "clinvar")} >= {"A", "T", "G"}


HALF = {
    "beside a filtered other ALT": [("G", "A", "0/1"), ("G", "T", "0/1", "LowQual")],
    "beside an uncalled other ALT": [("G", "A", "0/1"), ("G", "T", "./.")],
    "a multi-ALT het beside an uncalled other ALT": [("G", "A,C", "0/1"), ("G", "T", "./.")],
}


@pytest.mark.parametrize("case", list(HALF))
def test_a_disjoint_deletion_does_not_make_a_documented_half_call_whole(tmp_path, case):
    data = caches(tmp_path / "data", **SITE, pharmgkb=[(R1, g) for g in ("AG", "GA", "AA")])
    rows = HALF[case]
    without = analyze(data, _vcf(tmp_path / "a.vcf", rows), tmp_path / "a.json")
    beside = analyze(
        data, _vcf(tmp_path / "b.vcf", [*rows, ("GA", "G", "0/1")]), tmp_path / "b.json"
    )
    assert _found(without, "pharmgkb") == set()
    assert _found(beside, "pharmgkb") == set(), _found(beside, "pharmgkb")
