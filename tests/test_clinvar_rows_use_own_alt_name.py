"""ClinVar's row name takes precedence; unnamed rows use their own ALT's binding."""

from collections import Counter

import pytest
from allele_naming_contract_helpers import at, findings, names, stamp_names
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf

R3 = "rs880271203"


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("shape", ["merged", "written_pair", "unnamed_pair", "listed_vt"])
@pytest.mark.parametrize("row_name", ["", R2, R3])
@pytest.mark.parametrize("reverse", [False, True])
def test_full_call_clinvar_row_never_uses_another_alts_primary_name(
    tmp_path, monkeypatch, build, pos, shape, row_name, reverse
):
    data = caches(
        tmp_path / "data",
        clinvar=[(row_name, "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    if shape == "merged":
        rows = [(pos, ".", "G", "T,A" if reverse else "A,T", "1/2")]
    else:
        ids = (R1, R2) if shape == "written_pair" else (".", ".")
        gts = ("1/0", "0/1")
        if shape == "listed_vt":
            ids, gts = (f"{R1};{R2}",) * 2, ("1/.", "./1")
        rows = [(pos, ids[i], "G", alt, gts[i]) for i, alt in enumerate(("A", "T"))]
        if reverse:
            rows.reverse()
    source = vcf(tmp_path / "input.vcf", rows)
    # a record of one real ALT is named by its written, or first usable listed, rsID (R1 is
    # placed on A, so the list names T by R2), and its ClinVar row is shown under that name
    # unless it is among ClinVar's rsIDs at the locus, as 2.7.1 showed it
    wanted = R2 if shape in ("written_pair", "listed_vt") else row_name or R2
    for attempt in range(2):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        assert findings(report, "clinvar") == Counter({(wanted, "T"): 1})
        for row in at(output, pos):
            csq = names(output, row)
            for i, alt in enumerate(row[4].split(","), 1):
                assert csq[i] == (wanted if alt == "T" else R1)
            if "T" in row[4].split(","):
                assert stamp_names(row)["T"] == wanted
        source = output


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("shape", ["merged", "split"])
@pytest.mark.parametrize("row_name", ["", R2])
def test_one_named_multi_alt_call_does_not_lend_that_name_to_another_bound_alt(
    tmp_path, monkeypatch, build, pos, shape, row_name
):
    data = caches(
        tmp_path / "data", clinvar=[(row_name, "G", "T")], identity=[(R1, P38, "G", "A")]
    )
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    rows = (
        [(pos, R1, "G", "A,T", "1/2")]
        if shape == "merged"
        else [(pos, R1, "G", "A", "1/0"), (pos, ".", "G", "T", "0/1")]
    )
    source = vcf(tmp_path / "input.vcf", rows)
    for attempt in range(2):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        assert findings(report, "clinvar") == Counter({(row_name, "T"): 1})
        row = next(r for r in at(output, pos) if "T" in r[4].split(","))
        index = row[4].split(",").index("T") + 1
        assert names(output, row)[index] == row_name
        assert stamp_names(row)["T"] == (row_name or ".")
        source = output


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("written_at_clinvar_locus", [False, True])
def test_plain_single_alt_record_keeps_the_existing_clinvar_name_rule(
    tmp_path, monkeypatch, build, pos, written_at_clinvar_locus
):
    cv = [(R2, "G", "A")]
    if written_at_clinvar_locus:
        cv.append((R1, "G", "T"))
    data = caches(tmp_path / "data", clinvar=cv)
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    source = vcf(tmp_path / "input.vcf", [(pos, R1, "G", "A", "0/1")])
    expected = R2 if written_at_clinvar_locus else R1
    for attempt in range(2):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        assert findings(report, "clinvar") == Counter({(expected, "A"): 1})
        (row,) = at(output, pos)
        assert row[2] == R1
        # CSQ shows the ALT's name; only the finding and ALLELIX_CLINVAR take the row's label
        assert names(output, row) == {1: R1}
        assert stamp_names(row)["A"] == expected
        source = output
