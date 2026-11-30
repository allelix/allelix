"""Each name of a two-rsID split-site call is checked by the identity guard (ADR-0063).

The rulings: the guard applies per binding, and a rejected name stays a
rejected name. A name the identity table places only elsewhere:
- gets no lookup under it (no GWAS view) and is counted in
  ``identity_locus_conflict`` when written, or
  ``position_found_rsid_dropped`` when found by position;
- is never written: its record keeps its own ID in ``--vcf-out``, so reading
  the annotated file finds the same conflict again;
- still makes the site a two-name site, so ClinPGx and SNPedia do not read
  the call, while ClinVar's positional findings stay.

The call goes on under its other name. Where both names are placed
elsewhere, the whole call is the conflict, as for any named call. The
result does not depend on which ALT is written first.
"""

import contextlib
import sqlite3

import pytest
from split_site_28_helpers import analyze as analyze28
from split_site_28_helpers import data as data28
from synthetic_call_fixtures import OTHER, POS, RS, analyze, caches, findings, warning, write_vcf

BUILDS = ("GRCh37", "GRCh38")


def _misplace(root, names):
    with contextlib.closing(sqlite3.connect(root / "rsid_identity.sqlite")) as c, c:
        for rid in names:
            c.execute(
                "UPDATE rsid_identity SET pos37=pos37+500, pos38=pos38+500 WHERE rsid=?", (rid,)
            )


def _data(tmp_path, *, misplaced=(OTHER,), riskless=True):
    # Riskless GWAS rows match by rsID alone, with no strand reading, so
    # only the guard can keep a lookup under the misplaced name away.
    risks = [(RS, None), (OTHER, None)] if riskless else [(RS, "A"), (OTHER, "T")]
    root = caches(
        tmp_path / "data", [(RS, "A"), (OTHER, "T")], [(RS, "A"), (OTHER, "T")], [], risks
    )
    _misplace(root, misplaced)
    return root


def _rows(ids, reverse, merged=False):
    if merged:
        return [dict(id=ids[0], alt="A,T", gt="1/2")]
    rows = [dict(id=ids[0], alt="A", gt="1/0"), dict(id=ids[1], alt="T", gt="0/1")]
    return rows[::-1] if reverse else rows


def _conflicts(report):
    return [w["count"] for w in warning(report, "identity_locus_conflict")]


def _dropped(report):
    return [w["count"] for w in warning(report, "position_found_rsid_dropped")]


def _site(out, build):
    """Each record at the site: (ALT, ID, its ALLELIX_ORIGINAL_ID value or None, ClinVar rsIDs)."""
    rows = [r.split("\t") for r in out.read_text().splitlines() if not r.startswith("#")]
    out_rows = []
    for r in rows:
        if r[1] != str(POS[build]):
            continue
        info = dict(f.split("=", 1) for f in r[7].split(";") if "=" in f)
        clinvar = info.get("ALLELIX_CLINVAR", "")
        # an ALT's slot is "." where that ALT has no finding (a merged record's conflict ALT)
        named = sorted(
            {entry.split("|")[1] for entry in clinvar.split(",") if entry not in ("", ".")}
        )
        out_rows.append((r[4], r[2], info.get("ALLELIX_ORIGINAL_ID"), named))
    return sorted(out_rows)


# ClinVar's positional rows keep their own rsIDs after a position-found name
# is dropped. A rejected written name is removed from the finding too.
CLINVAR = [(RS, "A", "AT"), (OTHER, "T", "AT")]


def _owned(report, source):
    return sorted((a["rsid"], a["alt"], a["genotype_match"]) for a in findings(report, source))


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("ids", [(RS, OTHER), (".", ".")], ids=["written", "recovered"])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_rejected_name_is_kept_unwritten_and_found_again(tmp_path, build, ids, reverse):
    root = _data(tmp_path)
    out = tmp_path / "annotated.vcf"
    report, _ = analyze(
        root,
        write_vcf(tmp_path / "in.vcf", build, _rows(ids, reverse)),
        tmp_path / "report.json",
        build,
        extra=("--vcf-out", out),
    )
    assert _owned(report, "gwas") == [(RS, "", "AT")], "No lookup under the rejected name"
    # T's own rsID (written, or ClinVar's own row) is placed at another locus: T's record is
    # the whole-call conflict, as in 2.7.1, counted once with no dropped name, and gives no
    # finding; rejection belongs to a source and an ALT, so A keeps RS
    expected_clinvar = [(RS, "A", "AT")]
    assert _owned(report, "clinvar") == sorted(expected_clinvar)
    expected_conflicts = [1]
    expected_dropped = []
    assert _conflicts(report) == expected_conflicts
    assert _dropped(report) == expected_dropped
    if ids == (RS, OTHER):
        assert _site(out, build) == [("A", RS, None, [RS]), ("T", OTHER, None, [])], (
            "Input IDs stay as written; T's record, the conflict, has no finding"
        )
    else:
        assert _site(out, build) == [("A", RS, ".", [RS]), ("T", ".", None, [])], (
            "The kept name stamped with the original '.'; the conflict record keeps '.'"
        )
    again, _ = analyze(root, out, tmp_path / "again.json", build)
    assert _conflicts(again) == expected_conflicts
    assert _dropped(again) == expected_dropped
    assert _owned(again, "gwas") == [(RS, "", "AT")]
    assert _owned(again, "clinvar") == sorted(expected_clinvar)
    for retained in (report, again):
        # T's record is the conflict: no ClinVar finding for T, whatever label it would take
        assert not [a for a in findings(retained, "clinvar") if a["alt"] == "T"]


@pytest.mark.parametrize("build", BUILDS)
def test_a_merged_record_keeps_its_rejection_on_rereading(tmp_path, build):
    root = _data(tmp_path)
    out = tmp_path / "annotated.vcf"
    report, _ = analyze(
        root,
        write_vcf(tmp_path / "in.vcf", build, _rows((".",), False, merged=True)),
        tmp_path / "report.json",
        build,
        extra=("--vcf-out", out),
    )
    # one record of both ALTs, T's ClinVar rsID OTHER placed at another locus: decided per ALT,
    # as its split form, T is the conflict alone, counted once with no dropped name, and A keeps
    # RS for ClinVar and the GWAS Catalog
    assert _owned(report, "gwas") == [(RS, "", "AT")]
    assert _owned(report, "clinvar") == [(RS, "A", "AT")]
    assert _conflicts(report) == [1]
    assert _dropped(report) == []
    assert OTHER not in {a["rsid"] for a in report["annotations"]}
    assert _site(out, build) == [("A,T", ".", None, [RS])], (
        "A merged record keeps its ID; A's ClinVar slot carries RS, T's slot is empty"
    )
    again, _ = analyze(root, out, tmp_path / "again.json", build)
    assert _conflicts(again) == [1]
    assert _dropped(again) == []
    assert _owned(again, "gwas") == _owned(report, "gwas") == [(RS, "", "AT")]
    assert _owned(again, "clinvar") == _owned(report, "clinvar") == [(RS, "A", "AT")]


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize(
    "ids,merged,reverse",
    [
        ((RS, OTHER), False, False),
        ((RS, OTHER), False, True),
        ((".", "."), False, False),
        ((".", "."), False, True),
        ((".",), True, False),
    ],
    ids=["written", "written_reversed", "recovered", "recovered_reversed", "merged"],
)
def test_a_rejected_name_keeps_the_genotype_sources_off(tmp_path, build, ids, merged, reverse):
    root = data28(tmp_path / "data", [(RS, "A"), (OTHER, "T")])
    _misplace(root, (OTHER,))
    rows = _rows(ids, reverse, merged=merged)
    report, _ = analyze28(
        root, write_vcf(tmp_path / "in.vcf", build, rows), tmp_path / "r.json", build
    )
    assert not findings(report, "pharmgkb") and not findings(report, "snpedia"), (
        "Still a two-name site: no one rsID explains the genotype"
    )
    # rejection belongs to a source and an ALT: T is the conflict, and A keeps RS, in the pairs
    # and in the merged record alike (decided per ALT, as its split form)
    assert {a["rsid"] for a in findings(report, "gwas")} == {RS}, (
        "No lookup under the rejected name"
    )
    assert _conflicts(report) == [1]
    assert OTHER not in {a["rsid"] for a in report["annotations"]}


@pytest.mark.parametrize("build", BUILDS)
def test_the_genotype_sources_have_a_row_when_one_name_explains_the_genotype(tmp_path, build):
    """Positive control: the same sources do read the full call when one rsID names both ALTs."""
    root = data28(tmp_path / "data", [(RS, "A"), (RS, "T")])
    report, _ = analyze28(
        root,
        write_vcf(tmp_path / "in.vcf", build, _rows((".", "."), False)),
        tmp_path / "r.json",
        build,
    )
    assert findings(report, "pharmgkb") and findings(report, "snpedia")
    assert all(
        a["rsid"] == RS and a["genotype_match"] == "AT" for a in findings(report, "pharmgkb")
    )


@pytest.mark.parametrize("build", BUILDS)
def test_the_result_does_not_depend_on_alt_order(tmp_path, build):
    reports = []
    for reverse in (False, True):
        root = tmp_path / ("reversed" if reverse else "as_written")
        root.mkdir()
        report, _ = analyze(
            _data(root),
            write_vcf(root / "in.vcf", build, _rows((".", "."), reverse)),
            root / "report.json",
            build,
        )
        reports.append(
            (
                sorted((a["source"], a["rsid"], a["alt"]) for a in report["annotations"]),
                _conflicts(report),
                _dropped(report),
            )
        )
    assert reports[0] == reports[1]


@pytest.mark.parametrize("build", BUILDS)
def test_both_names_misplaced_withhold_the_whole_call(tmp_path, build):
    report, _ = analyze(
        _data(tmp_path, misplaced=(RS, OTHER)),
        write_vcf(tmp_path / "in.vcf", build, _rows((RS, OTHER), False)),
        tmp_path / "report.json",
        build,
    )
    assert not report["annotations"]
    assert _conflicts(report) == [1], "One call, counted once, as any named call"


@pytest.mark.parametrize("build", BUILDS)
def test_no_misplaced_name_keeps_both_views(tmp_path, build):
    report, _ = analyze(
        _data(tmp_path, misplaced=()),
        write_vcf(tmp_path / "in.vcf", build, _rows((".", "."), False)),
        tmp_path / "report.json",
        build,
    )
    assert {a["rsid"] for a in findings(report, "gwas")} == {RS, OTHER}
    assert not _conflicts(report)
    assert not _dropped(report)
