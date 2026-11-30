"""A merged multi-ALT record is decided per ALT, exactly as its split form.

Equivalent encodings read the same, and rejection belongs to a source and an ALT: an ALT whose
name fails is the conflict on its own (no finding, counted), and the record's other ALT keeps its
name and findings, as the bcftools and vt split forms of the call already do; the joined call stays
a two-name call, so ClinPGx and SNPedia do not read it. A written or listed rsID that names another
carried ALT names that ALT only, and never saves a different ALT whose own name fails. A call that
carries no ALT (0/., .|0) reads as the same record called 0/0.
"""

from pathlib import Path

import pytest
from revision_contract_helpers import P38, analyze, caches, invoke, records, vcf, warning

R1, R2, R3 = "rs880271201", "rs880271202", "rs880271203"
ELSEWHERE = 555000

# the identity table places R1 on this G>A, R3 only at another locus; T's found name is R3:
# gnomAD's exact G>T row, or ClinVar's own G>T row
TABLE = [(R1, P38, "G", "A"), (R3, ELSEWHERE, "G", "A")]
FOUND_ON_T = {
    "gnomad": dict(
        clinvar=[("", "G", "A"), ("", "G", "T")], gnomad=[(R3, "G", "T")], identity=TABLE
    ),
    "clinvar": dict(clinvar=[("", "G", "A"), (R3, "G", "T")], identity=TABLE),
    # tests/fixtures/mock_vcf.vcf's 1:100000 shape: the written R1 is placed on A here and on T at
    # another locus; ClinVar's A row carries R2
    "written_two_loci": dict(
        clinvar=[(R2, "G", "A"), (R1, "G", "T")],
        identity=[(R1, P38, "G", "A"), (R1, ELSEWHERE, "G", "T")],
    ),
}


def _clinvar(report):
    return {(a["alt"], a["rsid"]) for a in report["annotations"] if a["source"] == "clinvar"}


def _found(report, source):
    return {a["rsid"] for a in report["annotations"] if a["source"] == source}


@pytest.mark.parametrize(
    "found,alts,gt",
    [
        ("gnomad", "A,T", "1/2"),
        ("gnomad", "T,A", "2/1"),
        ("clinvar", "A,T", "1/2"),
        ("written_two_loci", "A,T", "1/2"),
    ],
)
def test_a_written_rsid_that_names_another_carried_alt_names_that_alt_only(
    tmp_path, found, alts, gt
):
    # the written R1 names A; it is no rejection of the call and never saves T, whose own name
    # fails: T is the conflict, counted once, as in the split forms, and A keeps its finding
    data = caches(tmp_path / "data", **FOUND_ON_T[found])
    report = analyze(
        data, vcf(tmp_path / "in.vcf", [(P38, R1, "G", alts, gt)]), tmp_path / "o.json"
    )
    if found == "written_two_loci":
        # R1 is placed on A here and on T at another locus: placed at the call's locus, it is not
        # foreign to T, so T is kept; R1 is dropped for T and counted once
        assert {alt for alt, _ in _clinvar(report)} == {"A", "T"}, _clinvar(report)
    else:
        assert {alt for alt, _ in _clinvar(report)} == {"A"}, _clinvar(report)
    assert warning(report, "identity_locus_conflict") == 1


SPLIT = {
    "merged": [(P38, ".", "G", "A,T", "1/2")],
    "bcftools": [(P38, ".", "G", "A", "1/0"), (P38, ".", "G", "T", "0/1")],
    "vt": [(P38, ".", "G", "A", "1/."), (P38, ".", "G", "T", "./1")],
}


@pytest.mark.parametrize("found", ["gnomad", "clinvar"])
def test_a_merged_records_failing_alt_is_its_own_conflict_as_in_the_split_forms(tmp_path, found):
    # nothing written: T's only name is placed at another locus, so T is the conflict on its own;
    # A keeps the table's R1 and its finding, and the two-name call keeps ClinPGx off
    data = caches(tmp_path / "data", **FOUND_ON_T[found], pharmgkb=[(R1, g) for g in ("AT", "TA")])
    seen = {}
    for form, rows in SPLIT.items():
        report = analyze(data, vcf(tmp_path / f"{form}.vcf", rows), tmp_path / f"{form}.json")
        seen[form] = (_clinvar(report), warning(report, "identity_locus_conflict"))
        assert ("A", R1) in seen[form][0], (form, seen[form])
        assert "T" not in {alt for alt, _ in seen[form][0]}, (form, seen[form])
        assert R3 not in {a["rsid"] for a in report["annotations"]}, form
        assert seen[form][1] == 1, (form, seen[form])
        assert not _found(report, "pharmgkb"), form
    assert seen["merged"] == seen["bcftools"] == seen["vt"], seen


@pytest.mark.parametrize("gt,shown", [("0/.", "G/-"), (".|0", "-/G")])
def test_a_call_that_carries_no_alt_is_never_the_conflict(tmp_path, gt, shown):
    data = caches(tmp_path / "data", **FOUND_ON_T["gnomad"])
    src = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A,T", gt)])
    result = invoke(["extract", src, "--data-dir", data, "--build", "GRCh38", "--snps", R1])
    assert result.exit_code == 0, result.output
    row = [line for line in result.output.splitlines() if R1 in line]
    assert row and shown in row[0], result.output
    report = analyze(data, src, tmp_path / "o.json")
    assert warning(report, "identity_locus_conflict") == 0


@pytest.mark.parametrize("idcol,gt", [(R1, "0/1"), (R1, "1/2"), (f"{R1};{R2}", "0/1")])
def test_a_foreign_clinvar_rsid_never_labels_a_multi_alt_records_finding(tmp_path, idcol, gt):
    # ClinVar's own A row carries R3, placed only at another locus; R1 is placed nowhere: the
    # finding takes the ALT's name, never R3, in the report and in ALLELIX_CLINVAR
    data = caches(
        tmp_path / "data",
        clinvar=[(R3, "G", "A"), ("", "G", "T")],
        identity=[(R3, ELSEWHERE, "G", "A")],
    )
    out = tmp_path / "o.vcf"
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [(P38, idcol, "G", "A,T", gt)]),
        tmp_path / "o.json",
        "--vcf-out",
        out,
    )
    labels = {rsid for alt, rsid in _clinvar(report) if alt == "A"}
    assert R3 not in labels, labels
    (row,) = [r for r in records(out) if r[1] == str(P38)]
    assert R3 not in row[7], row[7]
    if idcol == R1:
        assert labels == {R1}, labels


def _bed_codes(prefix, n):
    raw = Path(f"{prefix}.bed").read_bytes()
    assert raw[:3] == b"\x6c\x1b\x01"
    return [
        {0: "hom_a1", 1: "missing", 2: "het", 3: "hom_a2"}[raw[3 + i] & 0b11] for i in range(n)
    ]


@pytest.mark.parametrize(
    "rows",
    [
        [(P38, ".", "G", "A,C", "0/1")],
        [(P38, ".", "G", "A", "1/0"), (P38, ".", "G", "C", "0/1")],
    ],
    ids=["merged_0_1", "bcftools_pair"],
)
def test_a_plink_row_named_by_clinvars_rsid_codes_the_records_own_alleles(tmp_path, rows):
    # the person is G/A; ClinVar's G>A row carries R1, which the table and gnomAD place only on G>C
    # here: the A row named R1 codes G/A, a called heterozygote, never gnomAD's G/C pair
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A")],
        identity=[(R1, P38, "G", "C")],
        gnomad=[(R1, "G", "C")],
    )
    src = vcf(tmp_path / "in.vcf", rows)
    result = invoke(
        ["export", "plink", src, "-o", tmp_path / "pl", "--data-dir", data, "--build", "GRCh38"]
    )
    assert result.exit_code == 0, result.output
    bim = [line.split("\t") for line in (tmp_path / "pl.bim").read_text().splitlines()]
    codes = _bed_codes(tmp_path / "pl", len(bim))
    a_rows = [i for i, b in enumerate(bim) if b[3] == str(P38) and "A" in (b[4], b[5])]
    assert a_rows, bim
    assert all(codes[i] == "het" for i in a_rows), (bim, codes)


def test_the_conflict_warning_counts_an_alt_withheld_alone_apart_from_whole_calls(tmp_path):
    # the merged call's T is the conflict alone; its A is still annotated, so the warning never
    # says no source annotated the call
    data = caches(tmp_path / "data", **FOUND_ON_T["gnomad"])
    report = analyze(data, vcf(tmp_path / "in.vcf", SPLIT["merged"]), tmp_path / "o.json")
    (w,) = [w for w in report["report_warnings"] if w["code"] == "identity_locus_conflict"]
    assert w["count"] == 1, w
    assert (
        "1 ALT(s) of a call carry an rsID that the rsID identity table places elsewhere"
        in (w["message"])
    ), w["message"]
    assert "the call's other ALT was still annotated" in w["message"], w["message"]
    assert "call(s) carry an rsID" not in w["message"], w["message"]
