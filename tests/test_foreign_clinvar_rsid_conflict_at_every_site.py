"""A ClinVar or recovered rsID the identity table places at another locus: the whole-call conflict.

ClinVar's own rsID that the identity table places only at another locus is judged by that
placement, whichever source carried it first. Where no written or listed rsID the check does not
reject names the call, or ClinVar's rsID is one of the record's own rejected rsIDs, the whole call
is the identity conflict, as in 2.7.1: no finding for it, its ID column not rewritten to that
rsID, the generated PLINK ID, extract answers nothing under the rsID, and CSQ names nothing. This
holds for a record of one real ALT or several, alone or beside other records at its position, a
split site included. The table's own placement of another rsID on the ALT does not save the call.
A name recovered by position (gnomAD's exact row) placed elsewhere makes the call the conflict only
where no other name names it.

ClinVar's own rsID that the table places only on another ALT of the same site still names its ALT
on every surface; only its position-found binding is dropped and counted.
"""

import re

import pytest
from revision_contract_helpers import HEADER, P38, analyze, caches, invoke, records, warning

R1, R2, R3 = "rs880271201", "rs880271202", "rs880271203"
RX = "rs880271209"
ELSEWHERE = 555555


def _vcf(path, rows):
    """rows: (id, ref, alt, gt[, filter]) at P38; unrelated flanks keep the file analyzable."""
    text = HEADER + "1\t100001\t.\tG\tT\t99\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n"
    for row in rows:
        rid, ref, alt, gt = row[:4]
        filt = row[4] if len(row) > 4 else "PASS"
        text += f"1\t{P38}\t{rid}\t{ref}\t{alt}\t99\t{filt}\t.\tGT:GQ:DP\t{gt}:99:30\n"
    path.write_text(text + "1\t999991\t.\tG\tT\t99\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n")
    return path


def _surfaces(tmp_path, data, rows, rsids):
    """The report, the site's output rows, extract's genotypes and the .bim IDs at the site."""
    src = _vcf(tmp_path / "in.vcf", rows)
    out = tmp_path / "out.vcf"
    report = analyze(data, src, tmp_path / "out.json", "--vcf-out", out)
    site = [r for r in records(out) if r[1] == str(P38)]
    result = invoke(
        ["extract", src, "--data-dir", data, "--build", "GRCh38", "--snps", ",".join(rsids)]
    )
    assert result.exit_code == 0, result.output
    shown = {}
    for line in result.output.splitlines():
        cells = [c.strip() for c in re.split(r"[│|]", line) if c.strip()]
        if cells and cells[0] in rsids:
            shown[cells[0]] = cells[3] if len(cells) > 3 else ""
    prefix = tmp_path / "plink"
    result = invoke(
        ["export", "plink", src, "-o", prefix, "--data-dir", data, "--build", "GRCh38"]
    )
    assert result.exit_code == 0, result.output
    bim = [
        f[1]
        for f in (x.split("\t") for x in prefix.with_suffix(".bim").read_text().splitlines())
        if f[3] == str(P38)
    ]
    return report, site, shown, bim


def _clinvar(report):
    return {(a["alt"], a["rsid"]) for a in report["annotations"] if a["source"] == "clinvar"}


def _assert_conflict(report, site, shown, bim, foreign, alt, rows):
    assert warning(report, "identity_locus_conflict") >= 1
    assert not {f for f in _clinvar(report) if f[0] == alt}, _clinvar(report)
    assert foreign not in {a["rsid"] for a in report["annotations"]}
    # the conflicting record's ID column as written: the foreign rsID is never written in
    ids = [(r[2], row[0]) for r, row in zip(site, rows, strict=True) if alt in r[4].split(",")]
    assert ids and all(got == written for got, written in ids), ids
    assert all(foreign not in r[7] for r in site), [r[7] for r in site]
    assert shown[foreign] == "not in file", shown
    assert foreign not in bim, bim


# the table places R1 on G>A and R3 on G>T here and RX only elsewhere; ClinVar's T row carries RX
TABLE = [(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, ELSEWHERE, "G", "T")]
CLINVAR_RX_ON_T = [("", "G", "A"), (RX, "G", "T")]

CONFLICTS = {
    # one real ALT, nothing written, beside a record that calls nothing
    "unnamed T beside G A 0/0": [(".", "G", "T", "0/1"), (".", "G", "A", "0/0")],
    "unnamed T beside G A ./.": [(".", "G", "T", "0/1"), (".", "G", "A", "./.")],
    "unnamed T beside a filtered G A": [(".", "G", "T", "0/1"), (".", "G", "A", "0/1", "LowQual")],
    # the table's own placement of R3 on T does not save the call
    "unnamed T alone": [(".", "G", "T", "0/1")],
    # a listed R3 left after the rejected RX does not save it either
    "listed RX;R3 on T alone": [(f"{RX};{R3}", "G", "T", "0/1")],
    "listed RX;R3 on a merged A,T 0/2": [(f"{RX};{R3}", "G", "A,T", "0/2")],
    "unnamed merged A,T 0/2": [(".", "G", "A,T", "0/2")],
}

# every listed rsID rejected: the whole-call conflict, as in 2.7.1, even where the table places
# another rsID on the ALT; ClinVar's T row has no rsID of its own
R8 = "rs880271208"
LISTED_TABLE = [(RX, ELSEWHERE, "G", "T"), (R8, ELSEWHERE + 1, "G", "T")]
LISTED = {
    "one ALT, nothing else names it": ([(f"{RX};{R8}", "G", "T", "0/1")], []),
    "one ALT, the table placing R3 on T": (
        [(f"{RX};{R8}", "G", "T", "0/1")],
        [(R3, P38, "G", "T")],
    ),
    "merged A,T 0/2": ([(f"{RX};{R8}", "G", "A,T", "0/2")], []),
    "merged A,T 0/2, the table placing R3 on T": (
        [(f"{RX};{R8}", "G", "A,T", "0/2")],
        [(R3, P38, "G", "T")],
    ),
}


@pytest.mark.parametrize("case", list(LISTED))
def test_a_call_whose_every_listed_rsid_is_rejected_is_the_whole_call_conflict(tmp_path, case):
    rows, extra = LISTED[case]
    data = caches(
        tmp_path / "data", clinvar=[("", "G", "A"), ("", "G", "T")], identity=LISTED_TABLE + extra
    )
    report, site, shown, bim = _surfaces(tmp_path, data, rows, [RX, R8, R3])
    _assert_conflict(report, site, shown, bim, RX, "T", rows)
    assert R3 not in bim and shown[R3] == "not in file", (bim, shown)
    # a whole-call conflict counts no dropped name: no listed counters either
    assert warning(report, "identity_locus_conflict") == 1
    assert warning(report, "listed_rsid_unbound") == 0
    assert warning(report, "listed_rsid_unnamed") == 0


@pytest.mark.parametrize("case", list(CONFLICTS))
def test_a_foreign_clinvar_rsid_on_the_call_is_the_whole_call_conflict(tmp_path, case):
    data = caches(tmp_path / "data", clinvar=CLINVAR_RX_ON_T, identity=TABLE)
    report, site, shown, bim = _surfaces(tmp_path, data, CONFLICTS[case], [RX, R3])
    _assert_conflict(report, site, shown, bim, RX, "T", CONFLICTS[case])


@pytest.mark.parametrize(
    "rows",
    [[(R3, "G", "T", "0/1")], [(R3, "G", "T", "0/1"), (".", "G", "A", "0/0")]],
    ids=["alone", "beside G A 0/0"],
)
def test_a_surviving_written_rsid_keeps_the_call(tmp_path, rows):
    data = caches(tmp_path / "data", clinvar=CLINVAR_RX_ON_T, identity=TABLE)
    report, _site, shown, bim = _surfaces(tmp_path, data, rows, [RX, R3])
    assert warning(report, "identity_locus_conflict") == 0
    assert ("T", R3) in _clinvar(report)
    assert shown[R3] == "G/T" and shown[RX] == "not in file", shown
    assert R3 in bim and RX not in bim


# ClinVar's G>A row carries R1, placed only elsewhere; the table places R2 on G>T here
PAIR_TABLE = [(R1, ELSEWHERE, "G", "A"), (R2, P38, "G", "T")]
PAIRS = {
    "bcftools pair": [(".", "G", "A", "1/0"), (".", "G", "T", "0/1")],
    "vt pair": [(".", "G", "A", "1/."), (".", "G", "T", "./1")],
    "merged 1/2": [(".", "G", "A,T", "1/2")],
    "half calls": [(".", "G", "A", "0/1"), (".", "G", "T", "0/1")],
}


@pytest.mark.parametrize("case", list(PAIRS))
def test_a_split_sites_foreign_clinvar_rsid_is_the_conflict_and_keeps_genotype_sources_off(
    tmp_path, case
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), ("", "G", "T")],
        identity=PAIR_TABLE,
        pharmgkb=[(r, g) for r in (R1, R2) for g in ("AT", "TA", "AG", "GA", "TG", "GT")],
    )
    report, site, shown, bim = _surfaces(tmp_path, data, PAIRS[case], [R1, R2])
    _assert_conflict(report, site, shown, bim, R1, "A", PAIRS[case])
    assert not [a for a in report["annotations"] if a["source"] == "pharmgkb"]
    # rejection belongs to a source and an ALT: A is the conflict, T keeps R2, in the pairs and in
    # the merged record alike (decided per ALT, as its split form)
    assert ("T", R2) in _clinvar(report), _clinvar(report)


@pytest.mark.parametrize(
    ("rows", "expected_dropped"),
    [
        ([(".", "G", "A", "0/1"), (".", "G", "T", "0/0")], 1),
        ([(".", "G", "A", "0/1"), (".", "G", "C", "0/0")], 0),
        ([(".", "G", "A", "0/1")], 0),
    ],
    ids=["beside G T 0/0", "beside G C 0/0", "alone"],
)
def test_a_clinvar_rsid_placed_on_another_alt_of_the_site_still_names_its_alt(
    tmp_path, rows, expected_dropped
):
    # ClinVar's G>A row carries R3, which the table places on G>T at this locus:
    # when G>T is another ALT on the site its position-found binding is dropped
    # and counted once; when G>T is absent from the site (alone or beside G>C
    # 0/0), R3 is not rejected and counts zero dropped names.
    data = caches(tmp_path / "data", clinvar=[(R3, "G", "A")], identity=[(R3, P38, "G", "T")])
    report, site, shown, bim = _surfaces(tmp_path, data, rows, [R3])
    assert warning(report, "identity_locus_conflict") == 0
    assert _clinvar(report) == {("A", R3)}
    a_row = next(r for r in site if r[4] == "A")
    assert a_row[2] == R3, a_row[:5]
    assert bim == [R3] and shown[R3] == "G/A", (bim, shown)
    assert warning(report, "position_found_rsid_dropped") == expected_dropped


@pytest.mark.parametrize("gt", ["0/1", "1/1"])
def test_a_recovered_gnomad_rsid_placed_elsewhere_is_the_conflict(tmp_path, gt):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A")],
        identity=[(R1, ELSEWHERE, "G", "A")],
        gnomad=[(R1, "G", "A")],
    )
    rows = [(".", "G", "A", gt)]
    report, site, shown, bim = _surfaces(tmp_path, data, rows, [R1])
    _assert_conflict(report, site, shown, bim, R1, "A", rows)


def test_a_recovered_names_counters_are_the_same_beside_a_reference_sibling(tmp_path):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A")],
        identity=[(R1, ELSEWHERE, "G", "A")],
        gnomad=[(R1, "G", "A")],
    )
    codes = ("identity_locus_conflict", "position_found_rsid_dropped")
    call = (".", "G", "A", "0/1")
    alone = analyze(data, _vcf(tmp_path / "a.vcf", [call]), tmp_path / "a.json")
    beside = analyze(
        data, _vcf(tmp_path / "b.vcf", [call, (".", "G", "T", "0/0")]), tmp_path / "b.json"
    )
    assert {c: warning(beside, c) for c in codes} == {c: warning(alone, c) for c in codes}


WRITTEN = "rs880271277"  # in no source


@pytest.mark.parametrize(
    "rows",
    [[(WRITTEN, "G", "T", "0/1")], [(WRITTEN, "G", "T", "0/1"), (".", "G", "A", "0/0")]],
    ids=["alone", "beside G A 0/0"],
)
def test_a_surviving_written_rsid_labels_the_finding_and_the_dropped_binding_counts_once(
    tmp_path, rows
):
    # ClinVar's T row carries RX, placed only elsewhere: the written rsID names the call and
    # labels its finding (2.7.1's row rule); ClinVar's position-found binding is dropped
    data = caches(
        tmp_path / "data", clinvar=[(RX, "G", "T")], identity=[(RX, ELSEWHERE, "G", "T")]
    )
    report, site, shown, bim = _surfaces(tmp_path, data, rows, [RX, WRITTEN])
    assert warning(report, "identity_locus_conflict") == 0
    assert _clinvar(report) == {("T", WRITTEN)}
    assert site[0][2] == WRITTEN and RX not in site[0][7]
    assert bim == [WRITTEN] and shown == {RX: "not in file", WRITTEN: "G/T"}, (bim, shown)
    assert warning(report, "position_found_rsid_dropped") == 1


@pytest.mark.parametrize(
    "rows",
    [[(".", "G", "A", "0/1")], [(".", "G", "A", "0/1"), (".", "G", "T", "0/0")]],
    ids=["alone", "beside G T 0/0"],
)
def test_a_recovered_row_with_one_foreign_and_one_valid_rsid_is_named_by_the_valid_one(
    tmp_path, rows
):
    # gnomAD's exact row joins R2 (placed nowhere) and R1 (placed at another locus): the first
    # name not rejected names the call, no conflict; R1's binding is dropped and counted once
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A")],
        identity=[(R1, ELSEWHERE, "G", "A")],
        gnomad=[(f"{R2};{R1}", "G", "A")],
    )
    report, site, shown, bim = _surfaces(tmp_path, data, rows, [R1, R2])
    assert warning(report, "identity_locus_conflict") == 0
    assert _clinvar(report) == {("A", R2)}
    assert site[0][2] == R2 and R1 not in bim and R2 in bim, (site[0][2], bim)
    assert shown[R1] == "not in file", shown
    assert warning(report, "position_found_rsid_dropped") == 1


def test_a_recovered_row_whose_rsids_are_all_placed_elsewhere_is_the_whole_call_conflict(
    tmp_path,
):
    # gnomAD's row joins R1 and RX, both placed at other loci: none survives, so the call is
    # the whole-call conflict, counted once with no dropped name
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A")],
        identity=[(R1, ELSEWHERE, "G", "A"), (RX, ELSEWHERE + 7, "G", "A")],
        gnomad=[(f"{RX};{R1}", "G", "A")],
    )
    rows = [(".", "G", "A", "0/1")]
    report, site, shown, bim = _surfaces(tmp_path, data, rows, [R1, RX])
    _assert_conflict(report, site, shown, bim, R1, "A", rows)
    assert RX not in bim and shown[RX] == "not in file", (bim, shown)
    assert warning(report, "identity_locus_conflict") == 1
    assert warning(report, "position_found_rsid_dropped") == 0


def test_a_foreign_clinvar_rsid_is_the_conflict_beside_a_recovered_row_with_a_survivor(tmp_path):
    # ClinVar's own A row carries RX, placed at another locus; gnomAD's row joins R2 (placed
    # nowhere) and RX: ClinVar's own rsID is judged by its own placement, so the call is the
    # whole-call conflict though R2 survives on gnomAD's row
    data = caches(
        tmp_path / "data",
        clinvar=[(RX, "G", "A")],
        identity=[(RX, ELSEWHERE, "G", "A")],
        gnomad=[(f"{R2};{RX}", "G", "A")],
    )
    rows = [(".", "G", "A", "0/1")]
    report, site, shown, bim = _surfaces(tmp_path, data, rows, [RX, R2])
    _assert_conflict(report, site, shown, bim, RX, "A", rows)
    assert R2 not in bim and shown[R2] == "not in file", (bim, shown)
    assert warning(report, "identity_locus_conflict") == 1


# a surviving written or listed rsID, the table's placement or ClinVar's own valid rsID names the
# call; a foreign ClinVar rsID beside a surviving name is no conflict unless it is one of the
# record's own rejected rsIDs (case 3), and a foreign recovered row is the conflict only where no
# other name names the call
R5, RY = "rs880271205", "rs880271208"
NAMED = {
    # 2.7.1 names R3 here: a surviving first-listed rsID, as a written one
    "listed R3;R2, ClinVar's own RX": (f"{R3};{R2}", [(RX, "G", "T")], [], R3),
    "listed R3;R2, a foreign recovered RX": (f"{R3};{R2}", [("", "G", "T")], [(RX, "G", "T")], R3),
    # the first listed RX placed elsewhere: the next listed R3 names the call (2.8, formats.md)
    "listed RX;R3, a foreign recovered RY": (
        f"{RX};{R3}",
        [("", "G", "T")],
        [(RY, "G", "T")],
        R3,
    ),
    # 2.7.1 names the call by the table's R3 and by ClinVar's own valid R5
    "nothing written, the table's R3, a foreign recovered RX": (
        ".",
        [("", "G", "T")],
        [(RX, "G", "T")],
        R3,
    ),
    "nothing written, ClinVar's own R5, a foreign recovered RX": (
        ".",
        [(R5, "G", "T")],
        [(RX, "G", "T")],
        R5,
    ),
}


@pytest.mark.parametrize("case", list(NAMED))
def test_another_name_names_the_call_beside_a_foreign_clinvar_or_recovered_rsid(tmp_path, case):
    rid, clinvar, gnomad, name = NAMED[case]
    table = [(R3, P38, "G", "T"), (RX, ELSEWHERE, "G", "T"), (RY, ELSEWHERE + 2, "G", "T")]
    data = caches(tmp_path / "data", clinvar=clinvar, identity=table, gnomad=gnomad)
    rows = [(rid, "G", "T", "0/1")]
    report, site, shown, bim = _surfaces(tmp_path, data, rows, [R2, R3, R5, RX, RY])
    assert warning(report, "identity_locus_conflict") == 0
    assert _clinvar(report) == {("T", name)}, _clinvar(report)
    assert shown[name] == "G/T", shown
    assert all(shown[x] == "not in file" for x in (RX, RY)), shown
    assert name in bim and RX not in bim and RY not in bim, bim
    assert site[0][2] == (name if rid == "." else rid), site[0][2]


@pytest.mark.parametrize("gt", ["1/2", "0/1"])
def test_a_listed_rsid_placed_on_another_alt_of_the_record_leaves_the_other_alt_the_conflict(
    tmp_path, gt
):
    # the record is decided as its split form: each ALT a one-ALT record with the same ID column;
    # A's record lists R3, placed only elsewhere, and R2, placed here on T, so every listed rsID
    # is rejected for A and one is placed at another locus: A is the conflict (the whole call at
    # 0/1), while T's record keeps R2
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A"), ("", "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, ELSEWHERE, "G", "T")],
    )
    rows = [(f"{R3};{R2}", "G", "A,T", gt)]
    report, _site, shown, bim = _surfaces(tmp_path, data, rows, [R1, R2, R3])
    assert warning(report, "identity_locus_conflict") == 1
    expected = {("T", R2)} if gt == "1/2" else set()
    assert _clinvar(report) == expected, _clinvar(report)
    assert shown[R3] == "not in file" and R3 not in bim, (shown, bim)
