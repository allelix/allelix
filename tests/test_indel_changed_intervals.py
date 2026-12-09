"""Changed bases, not a shared VCF padding base, determine compound sites."""

import json
import sqlite3
from contextlib import closing

import pytest
from indel_split_helpers import POS, analyze, findings, minimal, source
from split_site_28_helpers import extract
from synthetic_call_fixtures import OTHER, RS, caches

IDS = (RS, OTHER, "rs880271203")
NOTE = "compound_haplotype_records"
DISJOINT = {
    "snv_deletion": (("G", "T"), ("GA", "G")),
    "snv_insertion": (("G", "T"), ("G", "GA")),
    "same_ref_padding_snv": (("GA", "TA"), ("GA", "G")),
    "insertion_at_deletion_boundary": (("A", "AT"), ("AC", "A")),
    "prefix_first_repeat": (("A", "G"), ("AAT", "AT")),
    "three_disjoint": (("G", "T"), ("G", "GA"), ("GA", "G")),
}
OVERLAP = {
    "same_insertion_point": (("G", "GA"), ("G", "GT")),
    "nested_deletions": (("GAC", "G"), ("GA", "G")),
    "partially_shared_deletions": (("GAC", "G"), ("GAC", "GA")),
}
# an SNV beside two deletions that overlap each other: the SNV changes no base they change
THREE_ONE_OVERLAP = (("G", "T"), ("GAC", "G"), ("GA", "G"))


def _data(path, changes):
    bindings = list(zip(IDS[: len(changes)], ("A", "C", "T"), strict=False))
    root = caches(path, bindings, [], bindings, [(rid, None) for rid, _ in bindings])
    for build in POS:
        with closing(sqlite3.connect(root / f"clinvar.{build}.sqlite")) as conn, conn:
            for rid, (ref, alt) in zip(IDS, changes, strict=False):
                pos, ref, alt = minimal(POS[build], ref, alt)
                conn.execute(
                    "UPDATE clinvar_variants SET position=?, ref=?, alt=? WHERE rsid=?",
                    (pos, ref, alt, rid),
                )
    with closing(sqlite3.connect(root / "gnomad.sqlite")) as conn, conn:
        conn.execute("DELETE FROM gnomad_frequencies")
        for rid, (ref, alt) in zip(IDS, changes, strict=False):
            pos, ref, alt = minimal(POS["GRCh38"], ref, alt)
            conn.execute(
                "INSERT INTO gnomad_frequencies(chrom,pos,ref,alt,rsid,af) "
                "VALUES ('1',?,?,?,?,0.01)",
                (pos, ref, alt, rid),
            )
    return root


def _source(path, build, changes, gts, *, reverse=False):
    rows = [
        (ref, alt, rid, gt, "PASS", "7" if "|" in gt else ".")
        for rid, (ref, alt), gt in zip(IDS, changes, gts, strict=False)
    ]
    if reverse:
        rows.reverse()
    return source(path, build, "G", ("A", "T"), rows=rows)


def _signature(report):
    # Public finding values, with multiplicity, independent of record number.
    keys = (
        "source",
        "rsid",
        "alt",
        "genotype_match",
        "zygosity",
        "significance",
        "magnitude",
        "gene",
        "condition",
    )
    return sorted(
        json.dumps({key: a.get(key) for key in keys}, sort_keys=True)
        for a in report["annotations"]
    )


def _compound(report, sites=1):
    warnings = [w for w in report["report_warnings"] if w["code"] == NOTE]
    assert len(warnings) == 1
    assert warnings[0]["count"] == sites, "Count sites, not records or findings"
    assert warnings[0]["message"] == (
        f"{sites} sites have records that together describe one haplotype; "
        "each record was read on its own."
    )
    assert not any(w["code"] == "split_site_calls" for w in report["report_warnings"])
    quality = report["input"]["vcf_quality"]
    assert quality["half_calls"] == quality["split_site_half_calls"] == 0
    assert report["schema_version"] == "19", "No further schema bump"


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("shape", DISJOINT)
@pytest.mark.parametrize("gt", ["1|0", "0|1", "0/1", "1/1"])
@pytest.mark.parametrize("reverse", [False, True])
def test_disjoint_changes_keep_each_whole_call_and_own_findings(
    tmp_path, build, shape, gt, reverse
):
    changes = DISJOINT[shape]
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, [gt] * len(changes), reverse=reverse)
    report = analyze(root, path, tmp_path / "out.json", build)
    assert report["input"]["total_variants"] == 2 + len(changes)
    cv = findings(report, "clinvar")
    assert len(cv) == len(changes)
    assert {a["rsid"] for a in cv} == set(IDS[: len(changes)])
    assert all(a["zygosity"] != "half_call" for a in cv)
    alone = []
    for i, (ref, alt) in enumerate(changes):
        single = source(
            tmp_path / f"alone-{i}.vcf",
            build,
            "G",
            ("A", "T"),
            rows=[(ref, alt, IDS[i], gt, "PASS", "7" if "|" in gt else ".")],
        )
        control = analyze(root, single, tmp_path / f"alone-{i}.json", build)
        assert len(findings(control, "clinvar")) == 1
        alone.extend(_signature(control))
    assert _signature(report) == sorted(alone), "Each record retains its standalone genotype"
    _compound(report)


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("shape", OVERLAP)
@pytest.mark.parametrize("gt", ["1|0", "0|1", "1/1"])
def test_overlapping_changes_on_one_haplotype_withhold_the_whole_site(tmp_path, build, shape, gt):
    changes = OVERLAP[shape]
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, [gt] * len(changes))
    report = analyze(root, path, tmp_path / "out.json", build)
    assert not report["annotations"]
    assert report["input"]["total_variants"] == 2
    warnings = [w for w in report["report_warnings"] if w["code"] == "split_site_calls"]
    assert len(warnings) == 1 and warnings[0]["count"] == len(changes)
    assert not any(w["code"] == NOTE for w in report["report_warnings"])
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0
    assert any(x["reason"] == "split_site" for x in report.get("high_value_unchecked", []))


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("gt", ["1|0", "0|1", "1/1"])
def test_overlapping_deletions_are_withheld_and_a_disjoint_snv_beside_them_is_read(
    tmp_path, build, gt
):
    # records are decided in groups that change overlapping bases: the deletions' group is
    # withheld under the split-site rules, and the SNV's group, which overlaps no other, is
    # read on its own, as 2.7.1 reads it; two carrier groups make one compound site
    changes = THREE_ONE_OVERLAP
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, [gt] * len(changes))
    report = analyze(root, path, tmp_path / "out.json", build)
    zygosity = "homozygous" if gt == "1/1" else "heterozygous"
    assert {
        (a["source"], a["rsid"], a.get("alt") or "", a.get("zygosity"))
        for a in report["annotations"]
    } == {("clinvar", RS, "T", zygosity), ("gwas", RS, "", zygosity)}
    assert report["input"]["total_variants"] == 3
    warnings = {w["code"]: w.get("count") for w in report["report_warnings"]}
    assert warnings["split_site_calls"] == 2
    assert warnings[NOTE] == 1
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 0
    assert {(x.get("rsid"), x["reason"]) for x in report.get("high_value_unchecked", [])} == {
        (OTHER, "split_site"),
        (IDS[2], "split_site"),
    }


@pytest.mark.parametrize("build", POS)
def test_disjoint_homozygote_and_het_are_both_whole_calls(tmp_path, build):
    changes = DISJOINT["snv_deletion"]
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, ["1/1", "0/1"])
    report = analyze(root, path, tmp_path / "out.json", build)
    assert report["input"]["total_variants"] == 4
    cv = findings(report, "clinvar")
    assert len(cv) == 2
    assert all(a["zygosity"] != "half_call" for a in cv)
    assert len({a["zygosity"] for a in cv}) == 2
    _compound(report)


@pytest.mark.parametrize("build", POS)
def test_unphased_overlapping_hets_keep_the_existing_half_call_rule(tmp_path, build):
    changes = OVERLAP["same_insertion_point"]
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, ["0/1", "0/1"])
    report = analyze(root, path, tmp_path / "out.json", build)
    assert len(findings(report, "clinvar")) == 2
    assert {a["zygosity"] for a in findings(report, "clinvar")} == {"half_call"}
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 2
    assert not any(w["code"] == NOTE for w in report["report_warnings"])


@pytest.mark.parametrize("build", POS)
def test_disjoint_records_keep_separate_vcf_ownership_and_roundtrip(tmp_path, build):
    changes = DISJOINT["snv_deletion"]
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, ["1|0", "1|0"])
    annotated = tmp_path / "annotated.vcf"
    first = analyze(root, path, tmp_path / "first.json", build, extra=("--vcf-out", annotated))
    rows = [r.split("\t") for r in annotated.read_text().splitlines() if not r.startswith("#")]
    at_site = [r for r in rows if r[1] == str(POS[build])]
    assert [r[2] for r in at_site] == [RS, OTHER]
    for i, row in enumerate(at_site):
        assert row[3:5] == list(changes[i])
        assert IDS[i] in row[7]
        assert IDS[1 - i] not in row[7], "Findings belong to the record read on its own"
        assert row[9].split(":")[0] == "1|0"
    second = analyze(root, annotated, tmp_path / "second.json", build)
    assert _signature(first) == _signature(second)
    assert first["input"]["total_variants"] == second["input"]["total_variants"] == 4
    _compound(first)
    _compound(second)


@pytest.mark.parametrize("build,indexed", [("GRCh37", False), ("GRCh38", False), ("GRCh38", True)])
def test_extract_disjoint_site_matches_each_record_alone(tmp_path, monkeypatch, build, indexed):
    changes = DISJOINT["snv_deletion"]
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, ["1|0", "1|0"])
    cells, _ = extract(root, path, build, [RS, OTHER], monkeypatch, indexed=indexed)
    for i, (ref, alt) in enumerate(changes):
        single = source(
            tmp_path / f"alone-{i}.vcf",
            build,
            "G",
            ("A", "T"),
            rows=[(ref, alt, IDS[i], "1|0", "PASS", "7")],
        )
        control, _ = extract(root, single, build, [IDS[i]], monkeypatch, indexed=indexed)
        assert cells[IDS[i]][3] == control[IDS[i]][3]
        assert cells[IDS[i]][3] not in {"-/-", "not in file"}


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("gts", [("1|0", "0|1"), ("1/.", "./1"), ("1/0", "0/1")])
def test_exact_complementary_pair_still_precedes_disjoint_interval_rule(tmp_path, build, gts):
    changes = (("GAC", "GTC"), ("GAC", "GAT"))
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, gts)
    report = analyze(root, path, tmp_path / "out.json", build)
    cv = findings(report, "clinvar")
    assert len(cv) == 2
    assert {a["genotype_match"] for a in cv} == {"GTC/GAT"}
    assert {a["zygosity"] for a in cv} == {"heterozygous"}
    assert report["input"]["total_variants"] == 3
    assert not any(w["code"] in {NOTE, "split_site_calls"} for w in report["report_warnings"])


@pytest.mark.parametrize("build", POS)
def test_note_counts_two_disjoint_sites_not_four_records(tmp_path, build):
    changes = DISJOINT["snv_deletion"]
    root = _data(tmp_path / "data", changes)
    path = _source(tmp_path / "in.vcf", build, changes, ["1|0", "1|0"])
    lines = path.read_text().splitlines(keepends=True)
    extra = []
    for line in lines:
        if line.startswith(f"1\t{POS[build]}\t"):
            cols = line.split("\t")
            cols[1], cols[2] = str(POS[build] + 100), "."
            extra.append("\t".join(cols))
    lines[-1:-1] = extra
    path.write_text("".join(lines))
    report = analyze(root, path, tmp_path / "out.json", build)
    assert report["input"]["total_variants"] == 6
    _compound(report, sites=2)
