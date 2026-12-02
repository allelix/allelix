"""Merged records and reference half calls are decided by construction, on both builds.

An rsID is foreign to a call only where none of its placements is at the call's locus: placed
here on another allele, it is dropped for this ALT and the call is kept. A merged record is
decided by deciding its copied-ID split form, so the merged, bcftools and vt encodings read alike;
a call that carries no ALT beside a missing allele is decided as the same record called 0/0. A
conflict ALT's names are never counted as dropped, through any call at the site; an ALT withheld
alone is named as not checked in words of its own; extract's filter for a call that carries no
ALT applies only to such a VCF record, and a chip call answers as its other genotypes do.
"""

import json
import re

import pytest
from markdown_it import MarkdownIt
from test_merged_record_reads_as_its_split_forms import caches, invoke

P38 = 777201
ELSEWHERE = 555000
R1, R2, R3 = "rs880271201", "rs880271202", "rs880271203"
BUILDS = ("GRCh37", "GRCh38")
SHIFT = {"GRCh37": -100, "GRCh38": 0}  # the caches write GRCh37 at the GRCh38 position - 100
LENGTHS = {
    "GRCh37": {"1": 249250621, "11": 135006516},
    "GRCh38": {"1": 248956422, "11": 135086622},
}


def vcf(path, rows, build):
    """rows: (chrom, GRCh38 pos, id, ref, alt, gt[, filter]), written at the build's position."""
    text = "##fileformat=VCFv4.2\n" + "".join(
        f"##contig=<ID={c},length={n}>\n" for c, n in LENGTHS[build].items()
    )
    text += (
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    full = [("1", 100001, ".", "G", "T", "0/1"), *rows, ("1", 999991, ".", "G", "T", "0/1")]
    for chrom, pos, rid, ref, alt, gt, *filt in full:
        f = filt[0] if filt else "PASS"
        at = pos + SHIFT[build]
        text += f"{chrom}\t{at}\t{rid}\t{ref}\t{alt}\t99\t{f}\t.\tGT:GQ:DP\t{gt}:99:30\n"
    path.write_text(text, encoding="utf-8")
    return path


def analyze(data, source, out, build):
    result = invoke(
        [
            "analyze",
            source,
            "--data-dir",
            data,
            "--no-update",
            "--build",
            build,
            "--gwas-all",
            "--gwas-min-magnitude",
            "0",
            "--min-magnitude",
            "0",
            "--include-benign",
            "--output",
            out,
        ]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    return json.loads(out.read_text())


def answered(data, source, snps, build):
    """{rsid: whether extract answers it}."""
    result = invoke(
        ["extract", source, "--data-dir", data, "--snps", ",".join(snps), "--build", build.lower()]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    out = {}
    for line in result.output.splitlines():
        cells = [c.strip() for c in re.split(r"[│|]", line)]
        for s in snps:
            if s in cells:
                rest = [c for c in cells[cells.index(s) + 1 :] if c]
                out[s] = (rest[2] if len(rest) >= 3 else "") != "not in file"
    return out


def clinvar_alts(report, pos38=P38, build="GRCh38"):
    pos = pos38 + SHIFT[build]
    return sorted(
        {
            a.get("alt")
            for a in report["annotations"]
            if a["source"] == "clinvar" and a.get("position", pos) == pos
        }
    )


def count(report, code):
    return sum(w.get("count") or 0 for w in report.get("report_warnings", []) if w["code"] == code)


# R1 placed on G>A here and on G>T at 1:555000; or, listed, R1 on G>A here and R2 on G>T there
TWO_LOCI = dict(
    clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
    identity=[(R1, "1", P38, "G", "A"), (R1, "1", ELSEWHERE, "G", "T")],
)
LISTED = dict(
    clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
    identity=[(R1, "1", P38, "G", "A"), (R2, "1", ELSEWHERE, "G", "T")],
)
FORMS = {
    "het": {
        "merged": ("A,T", "1/2"),
        "bcftools": (("A", "1/0"), ("T", "0/1")),
        "vt": (("A", "1/."), ("T", "./1")),
    },
    "hom_T": {
        "merged": ("A,T", "2/2"),
        "bcftools": (("A", "0/0"), ("T", "1/1")),
        "vt": (("A", "./."), ("T", "1/1")),
    },
}


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize(
    "shape,idcol,gt",
    [("two_loci", R1, "het"), ("two_loci", R1, "hom_T"), ("listed", f"{R1};{R2}", "het")],
)
def test_a_merged_record_reads_as_its_copied_id_split_forms(tmp_path, shape, idcol, gt, build):
    data = caches(tmp_path / "data", **(TWO_LOCI if shape == "two_loci" else LISTED))
    seen = {}
    for form, spec in FORMS[gt].items():
        if form == "merged":
            rows = [("1", P38, idcol, "G", spec[0], spec[1])]
        else:
            rows = [("1", P38, idcol, "G", alt, g) for alt, g in spec]
        report = analyze(
            data, vcf(tmp_path / f"{form}.vcf", rows, build), tmp_path / f"{form}.json", build
        )
        seen[form] = (clinvar_alts(report, build=build), count(report, "identity_locus_conflict"))
    assert seen["merged"] == seen["bcftools"] == seen["vt"], seen


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("gt", ["0/.", ".|0"])
def test_a_reference_half_call_reads_as_0_0_when_its_rsid_is_placed_here_and_elsewhere(
    tmp_path, gt, build
):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "T")],
        identity=[(R1, "1", P38, "G", "A"), (R1, "1", ELSEWHERE, "G", "T")],
    )

    def reading(g, tag):
        src = vcf(tmp_path / f"{tag}.vcf", [("1", P38, R1, "G", "T", g)], build)
        report = analyze(data, src, tmp_path / f"{tag}.json", build)
        return answered(data, src, [R1], build)[R1], count(report, "identity_locus_conflict")

    hom = reading("0/0", "hom")
    assert hom == (True, 0), hom
    assert reading(gt, "half") == hom


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("elsewhere_alt", ["A", "T"])
@pytest.mark.parametrize("gt", ["0/1", "1/1"])
@pytest.mark.parametrize("with_foreign_gnomad", [False, True])
def test_a_one_alt_record_whose_rsid_is_placed_at_its_locus_keeps_its_name_and_clinvar(
    tmp_path, gt, elsewhere_alt, build, with_foreign_gnomad
):
    # A placement at the call's locus on another allele (not on another ALT of the site)
    # means the rsID is not foreign there: an additional placement elsewhere neither drops
    # the written name nor lets a foreign gnomAD rsID withhold the call's ClinVar finding.
    foreign_id = "rs99000999"
    identity = [(R1, "1", P38, "G", "A"), (R1, "1", ELSEWHERE, "G", elsewhere_alt)]
    gnomad = []
    if with_foreign_gnomad:
        identity.append((foreign_id, "1", ELSEWHERE + 50, "G", "T"))
        gnomad.append(("1", P38, "G", "T", foreign_id))
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "T")],
        identity=identity,
        gnomad=gnomad,
    )
    src = vcf(tmp_path / "in.vcf", [("1", P38, R1, "G", "T", gt)], build)
    report = analyze(data, src, tmp_path / "o.json", build)
    assert clinvar_alts(report, build=build) == ["T"]
    assert [a["rsid"] for a in report["annotations"] if a["source"] == "clinvar"] == [R1]
    assert count(report, "identity_locus_conflict") == 0, report["report_warnings"]
    assert answered(data, src, [R1], build)[R1] is True


@pytest.mark.parametrize("build", BUILDS)
def test_a_written_name_on_a_sibling_alt_at_same_site_warns_accurately(tmp_path, build):
    # When a written rsID IS placed on a sibling ALT at the same site, it is dropped for the
    # other ALT with the warning naming another ALT at the same position.
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "T")],
        identity=[(R1, "1", P38, "G", "A")],
    )
    src = vcf(
        tmp_path / "in.vcf",
        [("1", P38, ".", "G", "A", "0/0"), ("1", P38, R1, "G", "T", "0/1")],
        build,
    )
    report = analyze(data, src, tmp_path / "o.json", build)
    assert clinvar_alts(report, build=build) == ["T"]
    assert count(report, "identity_locus_conflict") == 1, report["report_warnings"]
    (w,) = [w for w in report["report_warnings"] if w["code"] == "identity_locus_conflict"]
    assert "on another ALT at the same position" in w["message"], w["message"]
    assert "so no source annotated" not in w["message"], w["message"]


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize(
    "rows",
    [
        [("1", P38, ".", "G", "A,T", "1/2"), ("1", P38, ".", "G", "T", "./.")],
        [("1", P38, ".", "G", "A,T", "1/2"), ("1", P38, ".", "G", "T", "0/1", "LowQual")],
        [("1", P38, ".", "G", "A", "0/1"), ("1", P38, ".", "G", "T", "0/1")],
    ],
    ids=["merged_beside_nocall", "merged_beside_filtered", "two_half_calls"],
)
def test_a_conflict_alts_name_is_never_counted_as_dropped_through_any_call_at_the_site(
    tmp_path, rows, build
):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A"), (R3, "1", P38, "G", "T")],
        identity=[(R3, "1", ELSEWHERE, "G", "A")],
    )
    report = analyze(data, vcf(tmp_path / "in.vcf", rows, build), tmp_path / "o.json", build)
    assert "T" not in clinvar_alts(report, build=build)
    assert count(report, "position_found_rsid_dropped") == 0, report["report_warnings"]


HV, HV_POS = "rs1801133", 11796321  # MTHFR, a high-value rsID; G>A on GRCh38


@pytest.mark.parametrize("build", BUILDS)
def test_the_not_checked_entry_of_an_alt_withheld_alone_names_that_allele_and_the_annotated_other(
    tmp_path, build
):
    data = caches(
        tmp_path / "data",
        clinvar=[(HV, "1", HV_POS, "G", "A"), ("", "1", HV_POS, "G", "C")],
        identity=[(HV, "1", ELSEWHERE, "G", "A"), (R1, "1", HV_POS, "G", "C")],
    )
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [("1", HV_POS, ".", "G", "A,C", "1/2")], build),
        tmp_path / "o.json",
        build,
    )
    assert "C" in clinvar_alts(report, pos38=HV_POS, build=build)
    (entry,) = [u for u in report.get("high_value_unchecked") or [] if u.get("rsid") == HV]
    msg = entry["message"]
    assert "no source read it" not in msg, msg
    assert "the A allele" in msg and "other ALT" in msg and "annotated" in msg, msg


HDR_23 = (
    "# This data file generated by 23andMe at: Mon Jun 01 00:00:00 2020\n"
    "# We are using reference human assembly build 37 (also known as Annotation Release 104).\n"
    "# rsid\tchromosome\tposition\tgenotype\n"
)


def test_extract_answers_a_chip_reference_call_as_it_answers_the_other_genotypes(tmp_path):
    # GRCh38 only: the chip calls' REF comes from gnomAD, which is read on GRCh38 alone
    ra, rb, rc = "rs880271211", "rs880271212", "rs880271213"
    pos = {ra: 777201, rb: 778201, rc: 779201}
    gt = {ra: "GG", rb: "AG", rc: "AA"}
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", pos[r], "G", "A") for r in pos],
        identity=[(r, "1", ELSEWHERE + i * 1000, "G", "A") for i, r in enumerate(pos)],
        gnomad=[("1", pos[r], "G", "A", r) for r in pos],
    )
    src = tmp_path / "genome.txt"
    src.write_text(HDR_23 + "".join(f"{r}\t1\t{pos[r]}\t{gt[r]}\n" for r in pos))
    assert answered(data, src, list(pos), "GRCh38") == {ra: True, rb: True, rc: True}


@pytest.mark.parametrize(
    "path,marker",
    [
        ("CHANGELOG.md", "The identity guard checks each record's name"),
        (
            "docs/adr/0063-identity-contradiction-rejects-a-call.md",
            "ClinVar's own rsID that the table places only on another ALT at the same position",
        ),
    ],
)
def test_the_docs_paragraphs_render_as_their_own_paragraphs(path, marker):
    from pathlib import Path

    text = (Path(__file__).resolve().parents[1] / path).read_text(encoding="utf-8")
    if path == "CHANGELOG.md":
        text = text.split("## [2.7.1]")[0]
    hits = [
        " ".join(t.content.split())
        for t in MarkdownIt("commonmark").parse(text)
        if t.type == "inline" and marker in " ".join(t.content.split())
    ]
    assert hits, marker
    assert any(h.startswith(marker) for h in hits), [h[:160] for h in hits]


@pytest.mark.parametrize("build", BUILDS)
def test_a_merged_record_counts_a_dropped_name_only_for_an_alt_its_call_carries(tmp_path, build):
    # 1/1 on G A,T carries only A: R1, placed on A here and on T elsewhere, is dropped for T, an
    # ALT the call does not carry; the split forms' T record (0/0, or a no-call) is read by no
    # source, so nothing is counted there, nor for the merged record
    data = caches(
        tmp_path / "data",
        clinvar=[(R3, "1", P38, "G", "A"), (R1, "1", P38, "G", "T")],
        identity=[(R1, "1", P38, "G", "A"), (R1, "1", ELSEWHERE, "G", "T")],
    )
    seen = {}
    for form, rows in {
        "merged": [("1", P38, R1, "G", "A,T", "1/1")],
        "bcftools": [("1", P38, R1, "G", "A", "1/1"), ("1", P38, R1, "G", "T", "0/0")],
        "vt": [("1", P38, R1, "G", "A", "1/1"), ("1", P38, R1, "G", "T", "./.")],
    }.items():
        report = analyze(
            data, vcf(tmp_path / f"{form}.vcf", rows, build), tmp_path / f"{form}.json", build
        )
        seen[form] = (clinvar_alts(report, build=build), count(report, "identity_locus_conflict"))
    assert seen["merged"] == seen["bcftools"] == seen["vt"] == (["A"], 0), seen


@pytest.mark.parametrize("build", BUILDS)
def test_a_merged_record_counts_position_found_names_as_its_split_forms(tmp_path, build):
    # 0/1 on G A,T carries only A; T's gnomAD rsID R2, placed here on A, is dropped for T: the
    # split forms' called A record counts its uncalled sibling's position-found drop, and so does
    # the merged record (only a written name of an uncalled ALT is left uncounted)
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "T")],
        identity=[(R2, "1", P38, "G", "A"), (R3, "1", ELSEWHERE, "G", "T")],
        gnomad=[("1", P38, "G", "A", R3), ("1", P38, "G", "T", R2)],
    )
    seen = {}
    for form, rows in {
        "merged": [("1", P38, ".", "G", "A,T", "0/1")],
        "bcftools": [("1", P38, ".", "G", "A", "0/1"), ("1", P38, ".", "G", "T", "0/0")],
        "vt": [("1", P38, ".", "G", "A", "0/1"), ("1", P38, ".", "G", "T", "0/.")],
    }.items():
        report = analyze(
            data, vcf(tmp_path / f"{form}.vcf", rows, build), tmp_path / f"{form}.json", build
        )
        seen[form] = tuple(
            count(report, c) for c in ("identity_locus_conflict", "position_found_rsid_dropped")
        )
    assert seen["merged"] == seen["bcftools"] == seen["vt"], seen


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("gt", ["0/.", ".|0"])
def test_a_reference_half_call_is_named_and_guarded_as_the_same_record_called_0_0(
    tmp_path, gt, build
):
    # the listed R2;R3 on G T: R2, the rsID the record is read under, is placed only elsewhere, so
    # the 0/0 record is the conflict, named as not checked under R2; the half call takes the same
    # name and the same decision (its genotype stays a half call)
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A"), (R2, "1", P38, "G", "T")],
        identity=[(R2, "1", ELSEWHERE, "G", "T"), (R3, "1", ELSEWHERE, "G", "A")],
        gwas=[(R1, "G"), (R2, "A"), (R3, "G")],
    )

    def reading(g, tag):
        src = vcf(tmp_path / f"{tag}.vcf", [("1", P38, f"{R2};{R3}", "G", "T", g)], build)
        report = analyze(data, src, tmp_path / f"{tag}.json", build)
        unchecked = sorted(
            (u["rsid"], u["reason"]) for u in report.get("high_value_unchecked") or []
        )
        return (
            count(report, "identity_locus_conflict"),
            unchecked,
            answered(data, src, [R2, R3], build),
        )

    hom = reading("0/0", "hom")
    assert hom[0] == 1 and hom[1] == [(R2, "identity_locus_conflict")], hom
    assert reading(gt, "half") == hom


# G A,T at P38, no ID column: A's ClinVar rsID R1 is placed only at 1:555000; T has no ClinVar
# rsID, gnomAD gives it R1, and the table places both R2 and R3 here on T
TWO_ON_T = dict(
    identity=[(R1, "1", ELSEWHERE, "G", "T"), (R2, "1", P38, "G", "T"), (R3, "1", P38, "G", "T")],
)


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize(
    "gt,clinvar,gnomad",
    [
        (
            "2/1",
            [(R1, "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
            [("1", P38, "G", "A", f"{R3};{R1}"), ("1", P38, "G", "T", R1)],
        ),
        ("1/2", [(R1, "1", P38, "G", "A")], [("1", P38, "G", "T", R1)]),
    ],
)
def test_a_merged_record_without_an_id_is_the_conflict_where_its_split_form_is(
    tmp_path, gt, clinvar, gnomad, build
):
    # the split form names each ALT as its own one-ALT record does; where that form's T record
    # is the conflict through a name it finds by position, the merged record's T is too, so the
    # whole call is the conflict in every encoding and nothing is reported
    data = caches(tmp_path / "data", clinvar=clinvar, gnomad=gnomad, **TWO_ON_T)
    a, t = ("1/0", "0/1") if gt == "1/2" else ("0/1", "1/0")
    va, vt_ = ("1/.", "./1") if gt == "1/2" else ("./1", "1/.")
    seen = {}
    for form, rows in {
        "merged": [("1", P38, ".", "G", "A,T", gt)],
        "bcftools": [("1", P38, ".", "G", "A", a), ("1", P38, ".", "G", "T", t)],
        "vt": [("1", P38, ".", "G", "A", va), ("1", P38, ".", "G", "T", vt_)],
    }.items():
        report = analyze(
            data, vcf(tmp_path / f"{form}.vcf", rows, build), tmp_path / f"{form}.json", build
        )
        seen[form] = (
            clinvar_alts(report, build=build),
            count(report, "identity_locus_conflict"),
            count(report, "position_found_rsid_dropped"),
        )
    assert seen["merged"] == seen["bcftools"] == seen["vt"], seen


@pytest.mark.parametrize("conflict_first", [True, False], ids=["conflict-first", "sibling-first"])
def test_conflict_listed_record_beside_half_call_counts_no_listed_warnings(
    tmp_path, conflict_first
):
    """A conflict record with listed rsIDs beside a sibling half call counts
    neither listed_rsid_unbound nor listed_rsid_unnamed in either record order."""
    rx1, rx2 = "rs880271291", "rs880271292"
    r_ok = "rs880271293"
    data = caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
        identity=[
            (rx1, "1", ELSEWHERE, "G", "A"),
            (rx2, "1", ELSEWHERE + 10, "G", "A"),
            (r_ok, "1", P38, "G", "T"),
        ],
    )
    # Non-complementary split site (both 0/1 -> Outcome.HALVES): the A record
    # lists two foreign rsIDs (whole-call conflict on its own), while the T
    # record is a valid half call sharing the split site.
    conflict_rec = ("1", P38, f"{rx1};{rx2}", "G", "A", "0/1")
    sibling_rec = ("1", P38, r_ok, "G", "T", "0/1")
    rows = [conflict_rec, sibling_rec] if conflict_first else [sibling_rec, conflict_rec]
    report = analyze(
        data, vcf(tmp_path / "halves.vcf", rows, "GRCh38"), tmp_path / "out.json", "GRCh38"
    )
    assert count(report, "identity_locus_conflict") == 1, report["report_warnings"]
    assert count(report, "listed_rsid_unbound") == 0, report["report_warnings"]
    assert count(report, "listed_rsid_unnamed") == 0, report["report_warnings"]
    assert clinvar_alts(report, build="GRCh38") == ["T"]
