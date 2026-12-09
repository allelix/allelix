"""A real ALT carried beside a spanning deletion keeps only its known half."""

import json
import sqlite3
from contextlib import closing

import pytest
from synthetic_call_fixtures import (
    POS,
    RS,
    analyze,
    caches,
    diploid_sources,
    extracted,
    write_vcf,
)

from allelix.annotators.clinvar import clinvar_db_filename
from allelix.parsers.vcf import VcfParser

STAR_NOTE = (
    "1 call(s) with a spanning deletion (*): the star allele is not assessed; "
    "a passing real ALT paired with it is assessed as hemizygous over a deletion (e.g. G/del): "
    "ClinVar and the GWAS Catalog assessed the called allele; "
    "ClinPGx and SNPedia, which need both alleles, did not. "
    "The JSON report lists their positions."
)


def source(path, build, *, shape="merged", reverse=False, phased=False, ref="G", real="A", **kw):
    sep = "|" if phased else "/"
    if shape == "merged":
        alts = f"*,{real}" if reverse else f"{real},*"
        rows = [dict(alt=alts, gt=sep.join(("2", "1") if reverse else ("1", "2")), **kw)]
    elif shape == "split":
        rows = [dict(alt=real, gt=f"1{sep}.", **kw), dict(alt="*", gt=f".{sep}1", **kw)]
        if reverse:
            rows.reverse()
    else:
        rows = [dict(alt=real, gt=f"1{sep}.", **kw)]
    path = write_vcf(path, build, rows)
    # Only the target's REF changes; unrelated flanks remain ordinary SNVs.
    path.write_text(
        path.read_text().replace(f"\t{POS[build]}\t{RS}\tG\t", f"\t{POS[build]}\t{RS}\t{ref}\t")
    )
    return path


def data(path, *, benign=False):
    d = caches(path, [(RS, "A")], [(RS, "A")], [(RS, "A")], [(RS, "A")])
    diploid_sources(d, RS)
    # A definite direct G/A source, so the full-call control is not ambiguous.
    with closing(sqlite3.connect(d / "pharmgkb.sqlite")) as c, c:
        c.execute("DELETE FROM pharmgkb_annotations WHERE genotype NOT IN ('AA','AG','GG')")
    if benign:
        for build in POS:
            with closing(sqlite3.connect(d / clinvar_db_filename(build))) as c, c:
                c.execute(
                    "UPDATE clinvar_variants SET clinical_significance='Benign', "
                    "aggregate='Benign'"
                )
    return d


def signature(report):
    return sorted(json.dumps(a, sort_keys=True) for a in report["annotations"])


def calls(path):
    return [v for v in VcfParser().parse(path) if v.rsid == RS]


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("ref,real", [("G", "A"), ("G", "GA"), ("GA", "G")])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("phased", [False, True])
def test_parser_keeps_the_same_known_half_as_split(tmp_path, build, ref, real, reverse, phased):
    control = calls(
        source(
            tmp_path / "split.vcf",
            build,
            shape="split",
            reverse=reverse,
            phased=phased,
            ref=ref,
            real=real,
        )
    )
    assert len(control) == 1 and control[0].is_half_call
    actual = calls(
        source(tmp_path / "merged.vcf", build, reverse=reverse, phased=phased, ref=ref, real=real)
    )
    assert len(actual) == 1, "The called real ALT beside * must survive as one half call"
    for field in ("rsid", "chromosome", "position", "allele1", "allele2", "ref", "haploid"):
        assert getattr(actual[0], field) == getattr(control[0], field), field
    assert actual[0].is_half_call


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("auto", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("benign", [False, True])
def test_analysis_preserves_findings_counts_and_source_scope(
    tmp_path, build, auto, reverse, benign
):
    d = data(tmp_path / "db", benign=benign)
    arg = "auto" if auto else build
    split = source(tmp_path / "split.vcf", build, shape="split", reverse=reverse)
    expected, _ = analyze(d, split, tmp_path / "split.json", arg)
    assert {a["source"] for a in expected["annotations"]} == {"clinvar", "gwas"}
    assert len(expected["annotations"]) == 2
    assert all(
        a["genotype_match"] == "A/." and a["zygosity"] == "half_call"
        for a in expected["annotations"]
    )
    actual, _ = analyze(
        d, source(tmp_path / "merged.vcf", build, reverse=reverse), tmp_path / "merged.json", arg
    )
    assert {a["source"] for a in actual["annotations"]} == {"clinvar", "gwas"}
    assert len(actual["annotations"]) == 2
    assert all(
        a["genotype_match"] == "A/del" and a["zygosity"] == "hemizygous_deletion"
        for a in actual["annotations"]
    )
    # Aside from hemizygous_deletion display & zygosity (and copies=1 plausibility
    # assessment vs skipped half_call), merged spanning deletion keeps the exact
    # same ClinVar/GWAS findings as the split half-call control.
    assert [
        (a["source"], a["rsid"], a["alt"], a["significance"], a["magnitude"])
        for a in actual["annotations"]
    ] == [
        (a["source"], a["rsid"], a["alt"], a["significance"], a["magnitude"])
        for a in expected["annotations"]
    ]
    assert actual["input"]["build"] == build
    assert actual["input"]["total_variants"] == 3  # two flanks plus one spanning-deletion call
    q = actual["input"]["vcf_quality"]
    assert (q["half_calls"], q["split_site_half_calls"], q["spanning_deletion_calls"]) == (0, 0, 1)
    assert len(q["spanning_deletion_sites"]) == 1
    assert "*" in q["spanning_deletion_sites"][0]
    assert not any(w["code"] == "split_site_calls" for w in actual.get("report_warnings", []))


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("gt", ["1/2", "2/1", "1|2", "2|1"])
def test_genotype_order_does_not_change_the_known_allele(tmp_path, build, gt):
    p = write_vcf(tmp_path / "input.vcf", build, [dict(alt="A,*", gt=gt)])
    actual = calls(p)
    assert len(actual) == 1 and actual[0].is_half_call
    assert {actual[0].allele1, actual[0].allele2} == {"A", "-"}


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("reverse", [False, True])
def test_vcf_output_stamps_only_real_alt_and_round_trips(tmp_path, build, reverse):
    d = data(tmp_path / "db")
    p = source(tmp_path / "input.vcf", build, reverse=reverse)
    out = tmp_path / "annotated.vcf"
    report, _ = analyze(d, p, tmp_path / "report.json", build, extra=("--vcf-out", out))
    rows = [r.split("\t") for r in out.read_text().splitlines() if not r.startswith("#")]
    row = next(r for r in rows if int(r[1]) == POS[build])
    original = next(
        r.split("\t")
        for r in p.read_text().splitlines()
        if not r.startswith("#") and int(r.split("\t")[1]) == POS[build]
    )
    assert row[3:7] == original[3:7] and row[8:] == original[8:]
    info = dict(item.split("=", 1) for item in row[7].split(";") if "=" in item)
    values = info.get("ALLELIX_CLINVAR", "").split(",")
    assert len(values) == 2, "The known ALT needs its own Number=A finding slot"
    real_index = 1 if reverse else 0
    assert values[real_index] not in ("", ".")
    assert values[1 - real_index] == "."
    reread, _ = analyze(d, out, tmp_path / "reread.json", build)
    assert signature(reread) == signature(report)
    assert len(report["annotations"]) == 2
    for key in ("half_calls", "split_site_half_calls", "spanning_deletion_calls"):
        assert reread["input"]["vcf_quality"][key] == report["input"]["vcf_quality"][key]


@pytest.mark.parametrize("build,indexed", [("GRCh37", False), ("GRCh38", False), ("GRCh38", True)])
@pytest.mark.parametrize("reverse", [False, True])
def test_extract_matches_split_half_on_actual_reader(
    tmp_path, monkeypatch, build, indexed, reverse
):
    d = data(tmp_path / "db")
    split = source(tmp_path / "split.vcf", build, shape="split", reverse=reverse)
    expected = extracted(d, split, build, [RS], monkeypatch, indexed=indexed)
    assert "A/-" in expected[RS]
    merged = source(tmp_path / "merged.vcf", build, reverse=reverse)
    actual = extracted(d, merged, build, [RS], monkeypatch, indexed=indexed)
    assert "A/del" in actual[RS]
    assert [c.replace("A/del", "A/-") for c in actual[RS]] == expected[RS]


@pytest.mark.parametrize("build", POS)
def test_notice_distinguishes_deleted_allele_from_retained_half(tmp_path, build):
    d = data(tmp_path / "db")
    _, text = analyze(d, source(tmp_path / "input.vcf", build), tmp_path / "report.json", build)
    assert STAR_NOTE in text
    assert "ClinVar and the GWAS Catalog assessed the called allele" in text
    assert "ClinPGx and SNPedia, which need both alleles, did not" in text


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize(
    "change", [dict(filter="LowQual"), dict(ft="LowQual"), dict(gq=5), dict(dp=0)]
)
def test_quality_rejection_never_resurrects_a_real_alt(tmp_path, build, change):
    d = data(tmp_path / "db")
    report, _ = analyze(
        d, source(tmp_path / "input.vcf", build, **change), tmp_path / "report.json", build
    )
    assert report["annotations"] == []
    assert report["input"]["vcf_quality"]["half_calls"] == 0


@pytest.mark.parametrize(
    "alt,gt",
    [
        ("*", "1/1"),
        ("A,*", "0/2"),
        ("A,*", "./2"),
        ("A,*", "2"),
        ("A,<NON_REF>", "1/2"),
        ("A,<DEL>", "1/2"),
    ],
)
def test_no_known_real_alt_and_other_symbolics_stay_unassessed(tmp_path, alt, gt):
    p = write_vcf(tmp_path / "input.vcf", "GRCh38", [dict(alt=alt, gt=gt)])
    assert not calls(p)


@pytest.mark.parametrize("gt,alleles", [("0/1", {"G", "A"}), ("1/1", {"A"})])
def test_uncarried_star_keeps_full_call(tmp_path, gt, alleles):
    p = write_vcf(tmp_path / "input.vcf", "GRCh38", [dict(alt="A,*", gt=gt)])
    actual = calls(p)
    assert len(actual) == 1 and not actual[0].is_half_call
    assert {actual[0].allele1, actual[0].allele2} == alleles


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("auto", [False, True])
@pytest.mark.parametrize("ref,real", [("G", "GA"), ("GA", "G")])
def test_sequence_allele_clinvar_finding_matches_its_split_half(tmp_path, build, auto, ref, real):
    d = caches(tmp_path / "db", [(RS, real)], [], [], [])
    for b in POS:
        with closing(sqlite3.connect(d / clinvar_db_filename(b))) as c, c:
            c.execute("UPDATE clinvar_variants SET ref=?", (ref,))
    arg = "auto" if auto else build
    split = source(tmp_path / "split.vcf", build, shape="split", ref=ref, real=real)
    expected, _ = analyze(d, split, tmp_path / "split.json", arg)
    assert len(expected["annotations"]) == 1
    assert expected["annotations"][0]["source"] == "clinvar"
    assert expected["annotations"][0]["zygosity"] == "half_call"
    merged = source(tmp_path / "merged.vcf", build, ref=ref, real=real)
    actual, _ = analyze(d, merged, tmp_path / "merged.json", arg)
    assert len(actual["annotations"]) == 1
    assert actual["annotations"][0]["source"] == "clinvar"
    assert actual["annotations"][0]["zygosity"] == "hemizygous_deletion"
    assert actual["annotations"][0]["genotype_match"] == f"{real}/del"
    assert actual["annotations"][0]["alt"] == expected["annotations"][0]["alt"]
    assert actual["annotations"][0]["rsid"] == expected["annotations"][0]["rsid"]


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("selected", ["S", "OTHER"])
def test_selected_sample_alone_decides_star_half(tmp_path, build, selected):
    p = source(tmp_path / "input.vcf", build)
    lines = p.read_text().splitlines()
    updated = []
    for line in lines:
        if line.startswith("#CHROM"):
            line += "\tOTHER"
        elif not line.startswith("#"):
            line += "\t0/1:99:30:.:PASS"
        updated.append(line)
    p.write_text("\n".join(updated) + "\n")
    parser = VcfParser(sample=selected)
    actual = [v for v in parser.parse(p) if v.rsid == RS]
    assert len(actual) == 1
    assert actual[0].is_half_call == (selected == "S")
    assert {actual[0].allele1, actual[0].allele2} == (
        {"A", "-"} if selected == "S" else {"G", "A"}
    )
    assert parser.quality_stats.spanning_deletion_calls == int(selected == "S")


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("label,keep", [(".", False), ("LowQual", True)])
def test_dot_filter_and_explicit_keep_filtered_allow_the_half(tmp_path, build, label, keep):
    p = source(tmp_path / "input.vcf", build, filter=label)
    parser = VcfParser(keep_filtered=keep)
    actual = [v for v in parser.parse(p) if v.rsid == RS]
    assert len(actual) == 1 and actual[0].is_half_call and actual[0].star_half
    assert parser.quality_stats.spanning_deletion_calls == 1
    assert parser.quality_stats.half_calls == 0


@pytest.mark.parametrize("build", POS)
def test_full_genotype_control_reaches_all_four_sources(tmp_path, build):
    d = data(tmp_path / "db")
    p = write_vcf(tmp_path / "input.vcf", build, [dict(alt="A,*", gt="0/1")])
    report, _ = analyze(d, p, tmp_path / "report.json", build)
    assert {a["source"] for a in report["annotations"]} == {
        "clinvar",
        "gwas",
        "pharmgkb",
        "snpedia",
    }


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("auto", [False, True])
def test_unnamed_real_alt_is_resolved_by_position_as_a_half(tmp_path, build, auto):
    d = data(tmp_path / "db")
    arg = "auto" if auto else build
    expected, _ = analyze(
        d,
        source(tmp_path / "split.vcf", build, shape="split", id="."),
        tmp_path / "split.json",
        arg,
    )
    assert len(expected["annotations"]) == 2
    assert {a["rsid"] for a in expected["annotations"]} == {RS}
    actual, _ = analyze(
        d, source(tmp_path / "merged.vcf", build, id="."), tmp_path / "merged.json", arg
    )
    assert len(actual["annotations"]) == 2
    assert {a["rsid"] for a in actual["annotations"]} == {RS}
    assert all(a["zygosity"] == "hemizygous_deletion" for a in actual["annotations"])
    assert all(a["genotype_match"] == "A/del" for a in actual["annotations"])
