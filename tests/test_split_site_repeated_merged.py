"""A repeated merged 1/2 record gets the per-ALT decision it would get alone.

Records at one position that are no split site together (repeats of one ALT
field, or different REFs) are read one by one, as before. A merged ``1/2``
record of two single-base ALTs among them still has each ALT bound to its
own rsID, as when it stands alone: in analyze, in extract on both paths,
in the counts and in the annotated VCF read back.
"""

import pytest
from split_site_28_helpers import analyze, data, extract
from synthetic_call_fixtures import OTHER, POS, RS, findings, warning, write_vcf

BUILDS = ("GRCh37", "GRCh38")
MERGED = dict(id=".", alt="A,T", gt="1/2")


def _write(tmp_path, build, repeats, *, other_ref=False, only_c=False):
    path = write_vcf(tmp_path / "in.vcf", build, [dict(MERGED) for _ in range(repeats)])
    if other_ref or only_c:
        lines = path.read_text().splitlines(keepends=True)
        at = [i for i, line in enumerate(lines) if f"\t{POS[build]}\t" in line]
        cols = lines[at[-1]].split("\t")
        cols[3] = "C"
        lines[at[-1]] = "\t".join(cols)
        path.write_text("".join(lines))
    return path


def _site_findings(report, build):
    """The findings at the site, one per record, in a list (flank findings left out)."""
    return sorted(
        (a["source"], a["rsid"], a["alt"], a["genotype_match"])
        for a in report["annotations"]
        if a.get("position") == POS[build]
    )


def _records(out, build):
    """Each record at the site in the annotated VCF: (REF, ID, its Allelix INFO fields)."""
    rows = [r.split("\t") for r in out.read_text().splitlines() if not r.startswith("#")]
    return [
        (r[3], r[2], sorted(f for f in r[7].split(";") if f.startswith("ALLELIX_")))
        for r in rows
        if r[1] == str(POS[build])
    ]


def _bound(report):
    return {(a["source"], a["rsid"], a["alt"]) for a in report["annotations"]}


def _each(report):
    """Every finding, one per record it came from: a list, so a lost or doubled one shows."""
    return sorted(
        (a["source"], a["rsid"], a["alt"], a["genotype_match"]) for a in report["annotations"]
    )


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("shape", ["identical", "other_ref"])
def test_each_repeated_merged_record_is_bound_as_alone(tmp_path, build, shape):
    root = data(tmp_path / "data", [(RS, "A"), (OTHER, "T")])
    for d in ("1", "2"):
        (tmp_path / d).mkdir()
    alone, _ = analyze(root, _write(tmp_path / "1", build, 1), tmp_path / "alone.json", build)
    assert {a["rsid"] for a in findings(alone, "gwas")} == {RS, OTHER}
    path = _write(tmp_path / "2", build, 2, other_ref=shape == "other_ref")
    out = tmp_path / "annotated.vcf"
    report, _ = analyze(root, path, tmp_path / "repeat.json", build, extra=("--vcf-out", out))
    assert {a["rsid"] for a in findings(report, "gwas")} == {RS, OTHER}, "Both ALTs bound"
    assert _bound(alone) <= _bound(report)
    # Two flank calls, then each merged record's own call.
    assert alone["input"]["total_variants"] == 3
    assert report["input"]["total_variants"] == 4
    alone_out = tmp_path / "alone.vcf"
    analyze(
        root,
        _write(tmp_path / "1", build, 1),
        tmp_path / "a2.json",
        build,
        extra=("--vcf-out", alone_out),
    )
    (g_record,) = _records(alone_out, build)
    if shape == "identical":
        assert _site_findings(report, build) == sorted(_site_findings(alone, build) * 2)
        # Each record carries its own findings: the same as the record alone, on both.
        assert _records(out, build) == [g_record, g_record]
    else:
        (tmp_path / "c").mkdir()
        c_out = tmp_path / "c_alone.vcf"
        c_alone, _ = analyze(
            root,
            _write(tmp_path / "c", build, 1, only_c=True),
            tmp_path / "c.json",
            build,
            extra=("--vcf-out", c_out),
        )
        (c_record,) = _records(c_out, build)
        assert _site_findings(report, build) == sorted(
            _site_findings(alone, build) + _site_findings(c_alone, build)
        ), "The G record's findings and the C record's, each once"
        assert _records(out, build) == [g_record, c_record], "Each record owns its own"
    quality = report["input"]["vcf_quality"]
    assert quality["split_site_half_calls"] == 0 and not warning(report, "split_site_calls")
    reread, _ = analyze(root, out, tmp_path / "reread.json", build)
    assert _each(reread) == _each(report)
    assert reread["input"]["total_variants"] == report["input"]["total_variants"]
    assert reread["input"]["vcf_quality"] == report["input"]["vcf_quality"]


@pytest.mark.parametrize("build,indexed", [("GRCh37", False), ("GRCh38", False), ("GRCh38", True)])
@pytest.mark.parametrize("shape", ["identical", "other_ref"])
def test_extract_finds_both_names_of_a_repeated_merged_record(
    tmp_path, monkeypatch, build, indexed, shape
):
    root = data(tmp_path / "data", [(RS, "A"), (OTHER, "T")])
    (tmp_path / "in").mkdir()
    path = _write(tmp_path / "in", build, 2, other_ref=shape == "other_ref")
    cells, _ = extract(root, path, build, [RS, OTHER], monkeypatch, indexed=indexed)
    assert {cells[r][3] for r in (RS, OTHER)} <= {"A/T", "T/A"}
