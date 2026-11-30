"""A record of one real ALT is named by rule 3 at a site of several ALTs too; CSQ shows the name.

Beside a sibling record at its position, such a record is named exactly as
alone: its written rsID, or its first listed rsID, that is not rejected; else
ClinVar's own rsID; else exactly one identity placement; else gnomAD's; else
none. Its ALT has that one name in the ID column, CSQ and the GWAS Catalog;
only its ClinVar finding (in the report and ALLELIX_CLINVAR) is labelled by
2.7.1's row rule: under the row's own rsID where the call's name is among
ClinVar's rsIDs at the locus. A merged record of several ALTs keeps rule 2.
"""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, vcf, warning
from test_alt_name_identity_precedence import R3, _info, _names

W = "rs880271311"  # a record's written rsID
C = "rs880271312"  # ClinVar's own rsID for G>A
POS = {"GRCh38": P38, "GRCh37": P37}
FIELD = "ALLELIX_SOURCE_ID"


def _data(root, monkeypatch, build="GRCh38", **sources):
    data = caches(root / "data", **sources)
    transcripts(data, root / "tx", monkeypatch, build, POS[build], "GC")
    return data


def _passes(data, source, root, build="GRCh38", count=3):
    """``count`` analyses, each reading the one before's --vcf-out."""
    observed = []
    for number in range(count):
        out = root / f"pass-{number}.vcf"
        report = analyze(data, source, root / f"pass-{number}.json", "--vcf-out", out, build=build)
        observed.append((out, report, [r for r in records(out) if r[1] == str(POS[build])]))
        source = out
    return observed


def _by_alt(out, rows):
    """Each ALT's (ID column, CSQ name) at the site."""
    seen = {}
    for row in rows:
        for alt, name in _names(out, row).items():
            seen[alt] = (row[2], name)
    return seen


def _findings(report, source):
    return {(a.get("alt"), a["rsid"]) for a in report["annotations"] if a["source"] == source}


def test_a_listed_one_alt_record_is_named_by_its_first_listed_rsid_on_every_pass(
    tmp_path, monkeypatch
):
    # R3 is placed nowhere, R2 on A, and ClinVar's own row for A is R1: alone, the
    # record is named R3, its first listed rsID; beside the T record it is too
    data = _data(tmp_path, monkeypatch, identity=[(R2, P38, "G", "A")], clinvar=[(R1, "G", "A")])
    written = f"{R3};{R2}"
    rows = [(P38, written, "G", "A", "1/."), (P38, ".", "G", "T", "./1")]
    observed = _passes(data, vcf(tmp_path / "in.vcf", rows), tmp_path)
    for out, report, site in observed:
        seen = _by_alt(out, site)
        # as on a plain record, the ID column keeps the list as written, whose first rsID names A
        assert seen["A"] == (written, R3), seen
        (a_row,) = [r for r in site if r[4] == "A"]
        assert FIELD not in _info(a_row), "an ID kept as written gets no field"
        # R3 is not among ClinVar's rsIDs at the locus: A's row is under R3, as 2.7.1 shows it
        assert _findings(report, "clinvar") == {("A", R3)}
        # R3, named by the list alone, binds nothing; R2 is placed on A
        assert warning(report, "listed_rsid_unbound") == 1
        assert warning(report, "listed_rsid_unnamed") == 0
    assert records(observed[1][0]) == records(observed[2][0])


def test_a_merged_listed_record_keeps_rule_two(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch, identity=[(R2, P38, "G", "A")], clinvar=[(R1, "G", "A")])
    rows = [(P38, f"{R3};{R2}", "G", "A,T", "1/2")]
    for out, _report, site in _passes(data, vcf(tmp_path / "in.vcf", rows), tmp_path):
        (row,) = site
        assert _names(out, row)["A"] == R1, "ClinVar's own rsID names A at a site of several ALTs"


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("shape", ["split", "plain"])
def test_csq_shows_the_name_and_only_the_clinvar_finding_its_row_label(
    tmp_path, monkeypatch, build, shape
):
    # ClinVar's G>A row is C; its G>C row is W, so W is among ClinVar's rsIDs at the
    # locus and the A finding is labelled C by 2.7.1's row rule. The ALT's name is W.
    pos = POS[build]
    data = _data(
        tmp_path,
        monkeypatch,
        build,
        clinvar=[(C, "G", "A"), (W, P38, "G", "C")],
        gwas=[(W, None)],
    )
    rows = [(pos, W, "G", "A", "1/.")]
    rows += [(pos, ".", "G", "T", "./1")] if shape == "split" else []
    if shape == "plain":
        rows = [(pos, W, "G", "A", "0/1")]
    ((out, report, site),) = _passes(data, vcf(tmp_path / "in.vcf", rows), tmp_path, build, 1)
    assert _by_alt(out, site)["A"] == (W, W)
    assert ("A", C) in _findings(report, "clinvar"), _findings(report, "clinvar")
    assert W in {r for _a, r in _findings(report, "gwas")}


@pytest.mark.parametrize("shape", ["split", "plain"])
def test_two_placements_and_no_id_leave_a_one_alt_record_unnamed(tmp_path, monkeypatch, shape):
    data = _data(tmp_path, monkeypatch, identity=[(R1, P38, "G", "A"), (R2, P38, "G", "A")])
    rows = [(P38, ".", "G", "A", "1/." if shape == "split" else "0/1")]
    rows += [(P38, ".", "G", "T", "./1")] if shape == "split" else []
    ((out, _report, site),) = _passes(data, vcf(tmp_path / "in.vcf", rows), tmp_path, count=1)
    assert _by_alt(out, site).get("A", (".", ""))[1] == "", _by_alt(out, site)
