"""One identity decision at the end of naming, and disjoint records read on their own.

A name the identity table places at a foreign locus is never used, whichever source
carried it first and whatever the record's number of ALTs: ClinVar's own row's rsID or a
recovered name gives the whole call the identity conflict, as in 2.7.1 (no source reads it,
counted in ``identity_locus_conflict``); a written name is dropped and the call is read under
a surviving name. Extract answers no genotype under such a name, and PLINK writes the generated
ID for the row. A record's own written ID on a no-call or filtered record is still answered
``-/-``, which states no genotype.

Records at one position whose changed bases are disjoint each give their own call, a
multi-ALT record's changed bases being the union over its ALTs. A no-call or reference sibling
counts no dropped name. Extract ranks a call carrying an ALT above a reference record of another
allele at the same locus, before the full or half tier, so it answers what analyze reads.

All rsIDs and loci are synthetic; GRCh37 positions are the GRCh38 ones less 100.
"""

import re
from pathlib import Path

import pytest
from sibling_naming_caches import P38, R1, R2, analyze, caches, invoke, plink_rows, vcf

R3 = "rs880271203"
ELSEWHERE = 555000
_PGX = [(R1, g) for g in ("AG", "GA", "AA", "A")]


def _findings(report, source):
    return {
        (a["rsid"], a.get("alt"))
        for a in report["annotations"]
        if a["source"] == source and a.get("position", P38) == P38
    }


def _warnings(report, codes):
    out = dict.fromkeys(codes, 0)
    for w in report.get("report_warnings", []):
        if w["code"] in out:
            out[w["code"]] += w.get("count") or 0
    return out


def _extract(data, source, snps, *extra):
    """{rsid: genotype cell} from extract's table ('not in file' where it says so)."""
    result = invoke(
        ["extract", source, "--data-dir", data, "--snps", ",".join(snps), "--build", "grch38"]
        + [str(e) for e in extra]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    out = {}
    for line in result.output.splitlines():
        cells = [c.strip() for c in re.split(r"[│|]", line)]
        for s in snps:
            if s in cells:
                rest = [c for c in cells[cells.index(s) + 1 :] if c]
                out[s] = rest[2] if len(rest) >= 3 else ""
    return out


# ----- a ClinVar rsID placed elsewhere names nothing, whichever source carried it first -----

_SIBLINGS = {
    "alone": [],
    "beside_a_0_0_record_of_another_alt": [("1", P38, ".", "G", "T", "0/0")],
    "beside_a_no_call_of_the_same_alt": [("1", P38, ".", "G", "A", "./.")],
    "beside_a_deletion_compound_haplotype": [("1", P38, ".", "GA", "G", "0/1")],
}


@pytest.mark.parametrize("gt", ["0/1", "1/1"])
@pytest.mark.parametrize("sibling", list(_SIBLINGS))
def test_a_clinvar_rsid_placed_elsewhere_that_gnomad_also_carries_reaches_no_source(
    tmp_path, sibling, gt
):
    # ClinVar's own G>A row and gnomAD's both carry the rsID the identity table places at 1:555000
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "1", P38, "G", "A")],
        identity=[(R1, "1", ELSEWHERE, "G", "A")],
        gnomad=[("1", P38, "G", "A", R1)],
        pharmgkb=_PGX,
    )
    src = vcf(tmp_path / "in.vcf", [("1", P38, ".", "G", "A", gt), *_SIBLINGS[sibling]])
    report = analyze(data, src, tmp_path / "o.json")
    assert not _findings(report, "pharmgkb"), _findings(report, "pharmgkb")
    assert (R1, "A") not in _findings(report, "clinvar"), _findings(report, "clinvar")


@pytest.mark.parametrize("gt", ["0/1", "1/1", "1|1", "1"])
@pytest.mark.parametrize("alts", ["A,C", "A,T"])
def test_a_multi_alt_records_clinvar_rsid_placed_elsewhere_reaches_no_source(tmp_path, alts, gt):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "1", P38, "G", "A"), ("", "1", P38, "G", alts[-1])],
        identity=[(R1, "1", ELSEWHERE, "G", "A")],
        pharmgkb=_PGX,
    )
    src = vcf(tmp_path / "in.vcf", [("1", P38, ".", "G", alts, gt)])
    report = analyze(data, src, tmp_path / "o.json")
    assert not _findings(report, "pharmgkb"), _findings(report, "pharmgkb")
    counts = _warnings(report, ("identity_locus_conflict", "position_found_rsid_dropped"))
    assert sum(counts.values()) >= 1, counts


# ----- disjoint records each give their own call -----

_SNV_DEL = dict(
    clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T"), ("", "1", P38, "GA", "G")],
    identity=[(R1, "1", P38, "G", "A"), (R2, "1", P38, "G", "T"), (R3, "1", P38, "GA", "G")],
    pharmgkb=[
        (r, g) for r in (R1, R2, R3) for g in ("AG", "GA", "AT", "TA", "GT", "TG", "AA", "TT")
    ],
)


@pytest.mark.parametrize("gt", ["1/2", "1/1", "0/1"])
def test_a_multi_alt_snv_record_beside_a_disjoint_deletion_is_read_on_its_own(tmp_path, gt):
    # G A,T changes base 0; GA>G deletes base 1: the union of the SNV record's bases is disjoint
    data = caches(tmp_path / "data", **_SNV_DEL)
    snv = ("1", P38, ".", "G", "A,T", gt)
    dele = ("1", P38, ".", "GA", "G", "0/1")
    alone_snv = analyze(data, vcf(tmp_path / "snv.vcf", [snv]), tmp_path / "snv.json")
    alone_del = analyze(data, vcf(tmp_path / "del.vcf", [dele]), tmp_path / "del.json")
    beside = analyze(data, vcf(tmp_path / "both.vcf", [snv, dele]), tmp_path / "both.json")
    for source in ("clinvar", "pharmgkb"):
        want = _findings(alone_snv, source) | _findings(alone_del, source)
        assert _findings(beside, source) == want, (source, _findings(beside, source), want)


_DISJOINT_SIBLING = {
    "deletion_not_called": ("1", P38, ".", "GA", "G", "./."),
    "deletion_filtered": ("1", P38, ".", "GA", "G", "0/1", "LowQual"),
    "insertion_not_called": ("1", P38, ".", "G", "GTT", "./."),
}


@pytest.mark.parametrize("case", [*_DISJOINT_SIBLING, "two_sample_merge_with_sample"])
def test_an_snv_beside_an_uncalled_or_filtered_disjoint_indel_keeps_its_genotype(tmp_path, case):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "1", P38, "G", "A")],
        identity=[(R1, "1", P38, "G", "A")],
        pharmgkb=[(R1, "AG"), (R1, "GA")],
    )
    snv = ("1", P38, R1, "G", "A", "0/1")
    if case == "two_sample_merge_with_sample":
        src = tmp_path / "cohort.vcf"
        src.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=1,length=248956422>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
            "1\t100001\t.\tG\tT\t99\tPASS\t.\tGT:GQ\t0/1:99\t0/1:99\n"
            f"1\t{P38}\t{R1}\tG\tA\t99\tPASS\t.\tGT:GQ\t0/1:99\t0/0:99\n"
            f"1\t{P38}\t.\tGA\tG\t99\tPASS\t.\tGT:GQ\t./.:99\t0/1:99\n"
            "1\t999991\t.\tG\tT\t99\tPASS\t.\tGT:GQ\t0/1:99\t0/1:99\n"
        )
        extra = ["--sample", "S1"]
    else:
        src = vcf(tmp_path / "in.vcf", [snv, _DISJOINT_SIBLING[case]])
        extra = []
    report = analyze(data, src, tmp_path / "o.json", *extra)
    assert (R1, "A") in _findings(report, "pharmgkb"), _findings(report, "pharmgkb")
    assert _extract(data, src, [R1], *extra)[R1] == "G/A"


# ----- extract answers no genotype under a rejected name -----


def test_extract_shows_no_sibling_genotype_under_a_gnomad_name_the_identity_table_rejects(
    tmp_path,
):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A")],
        identity=[(R1, "1", ELSEWHERE, "G", "A")],
        gnomad=[("1", P38, "G", "A", R1)],
    )
    call = ("1", P38, ".", "G", "A", "0/1")
    alone = _extract(data, vcf(tmp_path / "alone.vcf", [call]), [R1])[R1]
    beside = _extract(
        data, vcf(tmp_path / "beside.vcf", [call, ("1", P38, ".", "G", "T", "0/0")]), [R1]
    )[R1]
    assert beside == alone, (alone, beside)
    assert beside != "G/G"


def test_extract_answers_nothing_under_a_rejected_written_name_on_a_reference_record(tmp_path):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A")],
        identity=[(R1, "1", ELSEWHERE, "G", "A")],
        gnomad=[("1", P38, "G", "A", R1)],
    )
    src = vcf(tmp_path / "in.vcf", [("1", P38, R1, "G", "A", "0/0")])
    assert _extract(data, src, [R1])[R1] == "not in file"


@pytest.mark.parametrize("gt,filt", [("./.", "PASS"), ("0/1", "LowQual")])
def test_a_no_call_or_filtered_record_still_answers_its_own_written_id_with_no_genotype(
    tmp_path, gt, filt
):
    # the documented exception the gate keeps: -/- states no genotype
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A")],
        identity=[(R1, "1", ELSEWHERE, "G", "A")],
        gnomad=[("1", P38, "G", "A", R1)],
    )
    src = vcf(tmp_path / "in.vcf", [("1", P38, R1, "G", "A", gt, filt)])
    assert _extract(data, src, [R1])[R1] == "-/-"


# ----- a no-call sibling counts no dropped name -----


@pytest.mark.parametrize("call_gt", ["0/1", "1/1"])
@pytest.mark.parametrize("order", ["call_first", "no_call_first"])
def test_a_withheld_call_beside_a_same_alt_no_call_counts_as_alone(tmp_path, call_gt, order):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "1", P38, "G", "A")],
        identity=[(R1, "1", ELSEWHERE, "G", "A")],
    )
    codes = ("identity_locus_conflict", "position_found_rsid_dropped")
    call = ("1", P38, ".", "G", "A", call_gt)
    no_call = ("1", P38, ".", "G", "A", "./.")
    rows = [call, no_call] if order == "call_first" else [no_call, call]
    alone = analyze(data, vcf(tmp_path / "alone.vcf", [call]), tmp_path / "alone.json")
    beside = analyze(data, vcf(tmp_path / "beside.vcf", rows), tmp_path / "beside.json")
    assert _warnings(beside, codes) == _warnings(alone, codes), (
        _warnings(alone, codes),
        _warnings(beside, codes),
    )


# ----- extract answers the call analyze reads -----

_HALF_BEHIND_A_REFERENCE = {
    "0_0_then_0_1_beside_a_filtered_third_alt": [
        ("G", "A", "0/0"),
        ("G", "T", "0/1"),
        ("G", "C", "0/1", "LowQual"),
    ],
    "0_0_then_a_half_call": [("G", "A", "0/0"), ("G", "T", "./1")],
}


@pytest.mark.parametrize("placed", [False, True], ids=["unplaced", "placed"])
@pytest.mark.parametrize("case", list(_HALF_BEHIND_A_REFERENCE))
def test_extract_does_not_hide_the_half_call_analyze_reads_behind_a_reference_record(
    tmp_path, case, placed
):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", a) for a in "ATC"],
        identity=[(R1, "1", P38, "G", "T")] if placed else [],
        identity_on=True,
    )
    src = vcf(tmp_path / "in.vcf", [("1", P38, R1, *r) for r in _HALF_BEHIND_A_REFERENCE[case]])
    report = analyze(data, src, tmp_path / "o.json")
    assert (R1, "T") in _findings(report, "clinvar"), _findings(report, "clinvar")
    assert _extract(data, src, [R1])[R1] in ("T/-", "-/T")


@pytest.mark.parametrize("order", ["alt_first", "reference_first"])
def test_extract_answers_the_same_call_in_either_file_order(tmp_path, order):
    # one position: 0|1 of one ALT and .|0 of the other, the ID copied to both (bcftools
    # norm -m-); the call carrying the ALT is answered whichever record comes first
    data = caches(
        tmp_path / "data", clinvar=[("", "1", P38, "G", a) for a in "AT"], identity_on=True
    )
    rows = [("1", P38, R1, "G", "A", "0|1"), ("1", P38, R1, "G", "T", ".|0")]
    if order == "reference_first":
        rows.reverse()
    assert _extract(data, vcf(tmp_path / "in.vcf", rows), [R1])[R1] == "A/-"


# ----- a half call's order: a split site's known allele first, a phased record's own order -----


@pytest.mark.parametrize(
    "rows,shown",
    [
        ([("G", "A", "0|1"), ("G", "T", ".|0")], "A/-"),  # a split site's half call
        ([("G", "T", ".|1")], "-/T"),  # a standalone phased half call, as phased
        ([("G", "T", "1|.")], "T/-"),
    ],
    ids=["split_site_known_first", "standalone_missing_first", "standalone_known_first"],
)
def test_a_half_calls_order_is_the_split_sites_known_allele_first_else_its_phase(
    tmp_path, rows, shown
):
    data = caches(
        tmp_path / "data", clinvar=[("", "1", P38, "G", a) for a in "AT"], identity_on=True
    )
    src = vcf(tmp_path / "in.vcf", [("1", P38, R1, *r) for r in rows])
    assert _extract(data, src, [R1])[R1] == shown


# ----- PLINK takes the generated ID under a rejected name, at a withheld site too -----


def test_plink_keeps_no_written_rsid_placed_elsewhere_at_a_withheld_site(tmp_path):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
        identity=[(R1, "1", ELSEWHERE, "G", "A")],
    )
    src = vcf(
        tmp_path / "in.vcf",
        [("1", P38, R1, "G", "A", "1/1"), ("1", P38, ".", "G", "T", "0/1")],
    )
    (row,) = [
        b for b in plink_rows(data, src, tmp_path / "pl") if b[3] == str(P38) and "A" in b[4:6]
    ]
    assert row[1] != R1, row


# ----- the docs state the write-back only for a conflict or rejection -----


def _flat(path):
    return " ".join((Path(__file__).resolve().parents[1] / path).read_text().split())


def test_the_docs_say_a_reread_writes_back_only_where_naming_rejects_or_conflicts():
    for path in ("CHANGELOG.md", "docs/formats.md"):
        text = _flat(path)
        assert "unknown current naming" in text, path


def test_the_docs_state_the_foreign_clinvar_name_indel_placements_and_half_call_orders():
    formats = _flat("docs/formats.md")
    assert "places at another locus names nothing, judged by that placement" in formats
    assert "still names its ALT where the identity table places it elsewhere" not in formats
    assert "places only as indels leaves every call unchecked" in formats
    assert "A split site's half call shows its known allele first" in formats
    assert "a standalone phased half call keeps its phase's order" in formats
    adr = _flat("docs/adr/0063-identity-contradiction-rejects-a-call.md")
    assert "## Amendment 2.8 (2026-11-28): one identity decision at the end of naming" in adr
