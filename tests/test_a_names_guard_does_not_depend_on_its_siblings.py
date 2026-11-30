"""A name the identity guard rejects is never the call's rsID, whether or not a sibling is there.

``1:777201 G>A 0/1``: its ClinVar row (or its own ID column) names R1, which
the identity table places at 1:555000, another locus. Alone, the call is
withheld whole (``identity_locus_conflict``): no source reads it, extract
says "not in file" for R1 and the PLINK row keeps its generated ID, as in
2.7.1. Another record at the same position changes none of that: a ``0/0``,
``./.`` or filtered record of another ALT, or an indel that starts there
(a compound haplotype). The call gets the same findings, counters, extract
answer and PLINK ID as alone, and no rsID-keyed source (ClinPGx here) reports
the rejected name.
"""

from __future__ import annotations

import pytest
from sibling_naming_caches import (
    P38,
    R1,
    analyze,
    caches,
    extract_genotypes,
    findings,
    plink_rows,
    vcf,
)

ELSEWHERE = 555000
SIBLINGS = {
    "a_0_0_record_of_another_alt": ("1", P38, ".", "G", "T", "0/0"),
    "a_no_call_of_another_alt": ("1", P38, ".", "G", "T", "./."),
    "a_filtered_record_of_another_alt": ("1", P38, ".", "G", "T", "0/1", "LowQual"),
    "a_deletion_compound_haplotype": ("1", P38, ".", "GA", "G", "0/1"),
    "an_insertion_compound_haplotype": ("1", P38, ".", "G", "GTT", "0/1"),
}
# how the call comes by the rejected name: its ClinVar row, or its own ID column
SHAPES = {
    "clinvar_row_names_it": dict(written=".", clinvar=[(R1, "1", P38, "G", "A")]),
    "the_call_writes_it": dict(written=R1, clinvar=[("", "1", P38, "G", "A")]),
}


def _warnings(report):
    out = {}
    for w in report["report_warnings"]:
        out[w["code"]] = out.get(w["code"], 0) + (w.get("count") or 0)
    return {k: out.get(k, 0) for k in ("identity_locus_conflict", "position_found_rsid_dropped")}


def _read(tmp_path, data, name, rows):
    src = vcf(tmp_path / f"{name}.vcf", rows)
    report = analyze(data, src, tmp_path / f"{name}.json")
    bim = plink_rows(data, src, tmp_path / f"{name}-pl")
    # the A record's row: G/A for a heterozygote, A/0 for a homozygote or haploid call
    (row,) = [b for b in bim if b[3] == str(P38) and "A" in (b[4], b[5])]
    return {
        "clinvar": findings(report, "clinvar"),
        "clinpgx": findings(report, "pharmgkb"),
        "warnings": _warnings(report),
        "extract": extract_genotypes(data, src, [R1]).get(R1),
        "plink_id": row[1],
    }


def _data(tmp_path, clinvar):
    return caches(
        tmp_path / "data",
        clinvar=clinvar,
        identity=[(R1, "1", ELSEWHERE, "G", "A")],
        pharmgkb=[(R1, "AG"), (R1, "GA")],
    )


@pytest.mark.parametrize("sibling", list(SIBLINGS))
def test_a_clinvar_name_placed_elsewhere_reaches_no_source_beside_a_sibling(tmp_path, sibling):
    data = _data(tmp_path, SHAPES["clinvar_row_names_it"]["clinvar"])
    call = ("1", P38, ".", "G", "A", "0/1")
    alone = _read(tmp_path, data, "alone", [call])
    beside = _read(tmp_path, data, "beside", [call, SIBLINGS[sibling]])
    # alone: the whole-call conflict, as in 2.7.1
    assert alone["clinpgx"] == set() and (R1, "A") not in alone["clinvar"], alone
    assert alone["warnings"]["identity_locus_conflict"] == 1, alone
    assert alone["plink_id"] == f"1:{P38}:G:A", alone
    assert alone["extract"] == "not in file", alone
    assert beside == alone, (sibling, beside, alone)


@pytest.mark.parametrize("sibling", list(SIBLINGS))
@pytest.mark.parametrize("shape", list(SHAPES))
@pytest.mark.parametrize("sibling_first", [False, True])
def test_each_shape_alone_and_beside_each_sibling_kind(tmp_path, shape, sibling, sibling_first):
    spec = SHAPES[shape]
    data = _data(tmp_path, spec["clinvar"])
    call = ("1", P38, spec["written"], "G", "A", "0/1")
    alone = _read(tmp_path, data, "alone", [call])
    rows = [SIBLINGS[sibling], call] if sibling_first else [call, SIBLINGS[sibling]]
    beside = _read(tmp_path, data, "beside", rows)
    assert R1 not in {rsid for rsid, _alt in beside["clinpgx"] | beside["clinvar"]}, beside
    assert beside == alone, (shape, sibling, sibling_first, beside, alone)


@pytest.mark.parametrize("gt", ["0/1", "1/1", "1|1", "1"])
@pytest.mark.parametrize(
    "sibling", ["a_no_call_of_another_alt", "a_filtered_record_of_another_alt"]
)
@pytest.mark.parametrize("first", [False, True])
def test_a_kept_whole_call_is_guarded_as_its_record_alone(tmp_path, gt, sibling, first):
    # a passing homozygote or haploid call beside a no-call or filtered record is kept
    # whole (one record's call): the same guard as the same record alone
    data = _data(tmp_path, SHAPES["clinvar_row_names_it"]["clinvar"])
    call = ("1", P38, ".", "G", "A", gt)
    alone = _read(tmp_path, data, "alone", [call])
    other = SIBLINGS[sibling]
    beside = _read(tmp_path, data, "beside", [other, call] if first else [call, other])
    assert alone["warnings"]["identity_locus_conflict"] == 1, alone
    assert beside == alone, (gt, sibling, first, alone, beside)


@pytest.mark.parametrize("gt", ["2/2", "2|2", "0/2"])
@pytest.mark.parametrize("sibling_gt,filt", [("./.", "PASS"), ("0/1", "LowQual")])
@pytest.mark.parametrize("first", [False, True])
def test_an_uncalled_sibling_of_the_same_alt_takes_no_name_from_the_call(
    tmp_path, gt, sibling_gt, filt, first
):
    # G A,T writing R3, which the identity table places on its T: named R3 beside a no-call
    # or filtered record of the same ALT T, as alone, in either record order
    r3, r2 = "rs880271203", "rs880271202"
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
        identity=[(R1, "1", P38, "G", "A"), (r3, "1", P38, "G", "T"), (r2, "1", P38, "G", "T")],
    )
    call = ("1", P38, r3, "G", "A,T", gt)
    sibling = ("1", P38, ".", "G", "T", sibling_gt, filt)
    alone = analyze(data, vcf(tmp_path / "alone.vcf", [call]), tmp_path / "alone.json")
    rows = [sibling, call] if first else [call, sibling]
    beside = analyze(data, vcf(tmp_path / "beside.vcf", rows), tmp_path / "beside.json")
    assert (r3, "T") in findings(alone, "clinvar"), findings(alone, "clinvar")
    assert findings(beside, "clinvar") == findings(alone, "clinvar"), findings(beside, "clinvar")
    # and the same counters: R3 placed on the record's own T names nothing dropped for its A
    assert _warnings(beside) == _warnings(alone), (_warnings(beside), _warnings(alone))
