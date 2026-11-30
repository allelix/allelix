"""export plink names each record's row by its own record's name, never another record's there.

The naming chain names a call with every record read at its CHROM and POS, so
its naming holds the other records' ALTs too. Two deletions of different
lengths end in the same ALT base (``GAA>G`` beside ``GA>G``). A row's name
is looked up by its own record and ALT, so a sibling's name for the same ALT
base can neither replace the called record's name nor stand in for a name it
lacks. Each row is checked against the ID ``--vcf-out`` writes for its record:
the same rsID where the record has one, else the generated ID, never an rsID.
The sibling records are ``0/0``, as 1000 Genomes writes them beside a call.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, invoke, records, vcf

R3 = "rs880271203"
POS = {"GRCh38": P38, "GRCh37": P37}


def _run(tmp_path, build, rows, identity):
    pos = POS[build]
    source = vcf(tmp_path / "in.vcf", [(pos, rid, ref, alt, gt) for rid, ref, alt, gt in rows])
    data = caches(tmp_path / "data", identity=[(r, P38, ref, alt) for r, ref, alt in identity])
    prefix = tmp_path / "out"
    result = invoke(
        ["export", "plink", source, "-o", prefix, "--data-dir", data, "--build", build]
    )
    assert result.exit_code == 0, result.output[-800:]
    bim = [f.split("\t") for f in prefix.with_suffix(".bim").read_text().splitlines()]
    out = tmp_path / "out.vcf"
    analyze(data, source, tmp_path / "out.json", "--vcf-out", out, build=build)
    written = {(r[3], r[4]): r[2] for r in records(out) if r[1] == str(pos)}
    rows_here = [r for r in bim if r[3] == str(pos)]
    return rows_here, written


def _called_row(rows_here):
    (row,) = rows_here  # the 0/0 siblings call no ALT, so give no row
    return row[1]


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("sibling_first", [False, True])
def test_a_named_call_keeps_its_name_beside_an_unnamed_sibling_of_the_same_alt(
    tmp_path, build, sibling_first
):
    rows = [(R1, "GAA", "G", "1/1"), (".", "GA", "G", "0/0")]
    if sibling_first:
        rows.reverse()
    rows_here, written = _run(tmp_path, build, rows, [(R1, "GAA", "G")])
    assert written[("GAA", "G")] == R1
    assert _called_row(rows_here) == R1


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("sibling_first", [False, True])
def test_an_unnamed_call_never_takes_a_siblings_name_for_the_same_alt(
    tmp_path, build, sibling_first
):
    rows = [(".", "GAA", "G", "1/1"), (".", "GA", "G", "0/0")]
    if sibling_first:
        rows.reverse()
    rows_here, written = _run(tmp_path, build, rows, [(R3, "GA", "G")])
    assert not written[("GAA", "G")].startswith("rs")
    name = _called_row(rows_here)
    assert not name.startswith("rs"), name


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_call_beside_two_siblings_of_the_same_alt_keeps_its_own_name(tmp_path, build):
    rows = [(".", "GA", "G", "0/0"), (R1, "GAAA", "G", "1/1"), (".", "GAA", "G", "0/0")]
    rows_here, written = _run(
        tmp_path, build, rows, [(R1, "GAAA", "G"), (R2, "GA", "G"), (R3, "GAA", "G")]
    )
    assert written[("GAAA", "G")] == R1
    assert _called_row(rows_here) == R1
