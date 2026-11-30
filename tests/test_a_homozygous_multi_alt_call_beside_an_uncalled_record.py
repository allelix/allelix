"""A homozygous, phased or haploid call on a record of two real ALTs never stops a run.

``G A,T 1/1`` (also ``1|1``, haploid ``1`` and ``G GA,GT 1/1``) beside
another record at its position that is a no-call or filtered: analyze,
extract and export plink read the file, as 2.7.1 did, and name the call by
the ALT it carries. A merged record's names are keyed by its called ALT, not
by its whole ALT field.
"""

from __future__ import annotations

import pytest
from sibling_naming_caches import (
    P38,
    R1,
    R2,
    analyze,
    caches,
    extract_genotypes,
    findings,
    invoke,
    plink_rows,
    vcf,
)

SHAPES = {
    "1_1_beside_a_no_call_of_the_first_alt": [
        ("1", P38, ".", "G", "A", "./."),
        ("1", P38, ".", "G", "A,T", "1/1"),
    ],
    "haploid_1_beside_a_no_call_with_ids": [
        ("1", P38, "rs880271209", "G", "A", "./."),
        ("1", P38, f"{R2};{R1}", "G", "A,T", "1"),
    ],
    "1_1_first_beside_a_filtered_record": [
        ("1", P38, ".", "G", "A,T", "1/1"),
        ("1", P38, ".", "G", "C", "0/1", "LowQual"),
    ],
    "insertions_1_1_beside_a_no_call": [
        ("1", P38, ".", "G", "GA", "./."),
        ("1", P38, ".", "G", "GA,GT", "1/1"),
    ],
}


def _data(tmp_path):
    return caches(
        tmp_path / "data",
        clinvar=[("", "1", P38, "G", "A"), ("", "1", P38, "G", "T")],
        identity=[(R1, "1", P38, "G", "A"), (R2, "1", P38, "G", "T")],
    )


@pytest.mark.parametrize("command", ["analyze", "extract", "export_plink"])
@pytest.mark.parametrize("shape", list(SHAPES))
def test_the_command_reads_the_file(tmp_path, shape, command):
    data = _data(tmp_path)
    src = vcf(tmp_path / "in.vcf", SHAPES[shape])
    if command == "analyze":
        args = ["analyze", src, "--data-dir", data, "--no-update", "--build", "GRCh38"]
        args += ["--output", tmp_path / "o.json", "--vcf-out", tmp_path / "o.vcf"]
    elif command == "extract":
        args = ["extract", src, "--data-dir", data, "--snps", f"{R1},{R2}", "--build", "grch38"]
    else:
        args = ["export", "plink", src, "--data-dir", data, "-o", tmp_path / "pl"]
        args += ["--build", "grch38"]
    result = invoke(args)
    assert result.exit_code == 0 and result.exception is None, repr(result.exception)


@pytest.mark.parametrize("gt,alt", [("2/2", "T"), ("2|2", "T"), ("2", "T"), ("1|1", "A")])
@pytest.mark.parametrize("sibling", [("G", "A", "./.", "PASS"), ("G", "C", "0/1", "LowQual")])
def test_the_call_is_named_by_the_alt_it_carries(tmp_path, gt, alt, sibling):
    data = _data(tmp_path)
    ref, sib_alt, sib_gt, filt = sibling
    rows = [("1", P38, ".", ref, sib_alt, sib_gt, filt), ("1", P38, ".", "G", "A,T", gt)]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json")
    name = R1 if alt == "A" else R2
    assert (name, alt) in findings(report, "clinvar"), findings(report, "clinvar")


def _data_for(path, pair):
    a, t = pair
    return caches(
        path,
        clinvar=[("", "1", P38, "G", a), ("", "1", P38, "G", t)],
        identity=[(R1, "1", P38, "G", a), (R2, "1", P38, "G", t)],
    )


def _observe(tmp_path, name, alts, gt, sibling, pair):
    data = _data_for(tmp_path / name / "data", pair)
    ref, sib_alt, sib_gt, filt = sibling
    rows = [("1", P38, ".", ref, sib_alt, sib_gt, filt), ("1", P38, ".", "G", alts, gt)]
    src = vcf(tmp_path / f"{name}.vcf", rows)
    report = analyze(data, src, tmp_path / f"{name}.json")
    shown = extract_genotypes(data, src, [R1, R2])
    bim = plink_rows(data, src, tmp_path / f"{name}-pl")
    row = sorted((b[1], frozenset(b[4:6])) for b in bim if b[3] == str(P38))
    return findings(report, "clinvar"), shown, row


@pytest.mark.parametrize("slots", ["{}/{}", "{}|{}", "{}"])
@pytest.mark.parametrize("which", [0, 1])
@pytest.mark.parametrize("pair", [("A", "T"), ("GA", "GT")], ids=["snvs", "insertions"])
@pytest.mark.parametrize("sibling", [("G", "C", "./.", "PASS"), ("G", "C", "0/1", "LowQual")])
def test_a_homozygote_of_either_alt_is_kept_whole_in_either_alt_order(
    tmp_path, slots, which, pair, sibling
):
    # G A,T at the carried ALT's index, and G T,A at its index there: one answer
    carried = pair[which]
    answers = []
    for alts in (f"{pair[0]},{pair[1]}", f"{pair[1]},{pair[0]}"):
        index = alts.split(",").index(carried) + 1
        gt = slots.format(index, index)
        answers.append(_observe(tmp_path, alts.replace(",", "_"), alts, gt, sibling, pair))
    assert answers[0] == answers[1], answers
    found, shown, row = answers[0]
    name, other = (R1, R2) if which == 0 else (R2, R1)
    assert found == {(name, carried)}, found  # never the uncalled ALT's finding
    assert "-" not in shown[name] and set(shown[name].split("/")) == {carried}, shown
    # the other ALT's rsID, placed at the site, is answered by the no-call or filtered
    # record (ADR-0054), never by the homozygote's genotype
    assert shown[other] == "-/-", shown
    if len(carried) == 1:
        assert len(row) == 1 and row[0][0] == name and carried in row[0][1], row
    else:
        assert row == [], row  # export plink skips indels, as for the record alone
