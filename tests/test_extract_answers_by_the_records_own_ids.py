"""extract answers an rsID from a record as ADR-0054 says, and where that differs from 2.7.1.

A no-call, filtered or reference record counts for a requested rsID when its
ID column holds that rsID (a listed rsID included), or when it stands at one
of the rsID's placements and carries no other rsID. A call carrying an ALT
counts only for the name its ALT is given, so a written rsID the identity
table places elsewhere answers nothing. Such a name is answered only by a record
that reports no genotype for it: a no-call, or a filtered record shown as one
(``-/-``); a reference call never answers it. A usable call ranks before a
rejected record. Each case notes what 2.7.1 answered. Each is read on the
sequential path and, from a bgzipped and indexed file, on the indexed one.
"""

import pysam
import pytest
from revision_contract_helpers import HEADER, P37, P38, R1, R2, caches, extract

from allelix.cli import utility

R3 = "rs880271203"
RX = "rs880271209"  # placed elsewhere only
POS = {"GRCh38": P38, "GRCh37": P37}
NOT = "not in file"


def _vcf(path, records):
    text = HEADER
    flank = "\t99\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n"
    text += f"1\t100001\t.\tG\tT{flank}"
    for pos, rid, alt, gt, filt in records:
        text += f"1\t{pos}\t{rid}\tG\t{alt}\t99\t{filt}\t.\tGT:GQ:DP\t{gt}:99:30\n"
    text += f"1\t999991\t.\tG\tT{flank}"
    path.write_text(text)
    return path


def _answers(text, rsids):
    """Each queried rsID's genotype as extract's table shows it, or NOT."""
    out = {}
    for line in text.splitlines():
        cells = [c.strip() for c in line.split("│")[1:-1]]
        if cells and cells[0] in rsids:
            out[cells[0]] = cells[3] if cells[1] != "—" else NOT
    return out


@pytest.fixture(params=["sequential", "indexed"])
def path(request, monkeypatch):
    if request.param == "indexed":
        real = utility._execute_tabix_extract
        used = []

        def spy(*args, **kwargs):
            used.append(True)
            return real(*args, **kwargs)

        monkeypatch.setattr(utility, "_execute_tabix_extract", spy)
        yield used
        assert used, "the indexed path was not taken"
    else:
        yield None


def _run(path, tmp_path, build, records, *, identity, clinvar=(), identity_on=True):
    data = caches(tmp_path / "data", identity=identity, clinvar=clinvar)
    if not identity_on:
        config = data / "config.toml"
        config.write_text(config.read_text().replace("rsid_identity=true", "rsid_identity=false"))
    source = _vcf(tmp_path / "in.vcf", [(POS[build], *r) for r in records])
    if path is not None:
        compressed = tmp_path / "in.vcf.gz"
        pysam.tabix_compress(str(source), str(compressed))
        pysam.tabix_index(str(compressed), preset="vcf")
        source = compressed
    rsids = [R1, R2, R3, RX]
    return _answers(extract(data, source, build, rsids), rsids)


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_no_call_answers_its_own_rsid_where_no_record_passes(path, tmp_path, build):
    # 2.7.1: R1 "not in file"
    got = _run(
        path,
        tmp_path,
        build,
        [(R1, "A", "./.", "PASS"), (".", "T", "./.", "PASS")],
        identity=[(R1, P38, "G", "A")],
    )
    assert got == {R1: "-/-", R2: NOT, R3: NOT, RX: NOT}, got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_no_call_carrying_another_rsid_answers_only_its_own(path, tmp_path, build):
    # 2.7.1 answered the same: R3 "-/-", R1 "not in file" (R1 is placed on A, but the
    # record carries R3)
    got = _run(path, tmp_path, build, [(R3, "A,T", "./.", "PASS")], identity=[(R1, P38, "G", "A")])
    assert got == {R1: NOT, R2: NOT, R3: "-/-", RX: NOT}, got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_reference_record_answers_every_rsid_it_lists(path, tmp_path, build):
    # 2.7.1: R3 "G/G" (the first listed rsID only), R2 "not in file"
    got = _run(
        path,
        tmp_path,
        build,
        [(f"{R3};{R2}", "A,T", "0/0", "PASS")],
        identity=[(R1, P38, "G", "A")],
    )
    assert got == {R1: NOT, R2: "G/G", R3: "G/G", RX: NOT}, got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_rejected_written_rsid_never_answers(path, tmp_path, build):
    # 2.7.1: RX "G/A". RX is rejected for the one ALT the record calls, so the call is the
    # whole-call conflict: no name, and nothing answers from it
    got = _run(
        path,
        tmp_path,
        build,
        [(RX, "A,T", "0/1", "PASS")],
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, 555555, "C", "G")],
    )
    assert got == {R1: NOT, R2: NOT, R3: NOT, RX: NOT}, got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_passing_half_call_ranks_before_a_rejected_listed_sibling(path, tmp_path, build):
    # 2.7.1: R1 "-/-" (the rejected T record written first), R2 "not in file". The passing
    # A half call is R1's (ClinVar's own row; the identity table is off), and the rejected
    # record, which lists R2, is R2's no-call
    got = _run(
        path,
        tmp_path,
        build,
        [(f"{R1};{R2}", "T", "0/1", "LowQual"), (f"{R1};{R2}", "A", "1/0", "PASS")],
        identity=[("rs880271299", 555555, "C", "T")],  # an unrelated row; the table is off
        clinvar=[(R1, "G", "A"), (R2, "G", "T")],
        identity_on=False,
    )
    assert got == {R1: "A/-", R2: "-/-", R3: NOT, RX: NOT}, got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_no_call_answers_its_own_rejected_rsid(path, tmp_path, build):
    # The record writes RX, which the identity table places elsewhere: a call carrying an ALT
    # would answer nothing under it, but a no-call answers its own ID (2.7.1 did too)
    got = _run(
        path,
        tmp_path,
        build,
        [(RX, "A,T", "./.", "PASS")],
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, 555555, "C", "G")],
    )
    assert got == {R1: NOT, R2: NOT, R3: NOT, RX: "-/-"}, got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_filtered_record_answers_its_own_rejected_rsid_as_a_no_call(path, tmp_path, build):
    # A filtered record is shown as a no-call: it reports no genotype, so it answers its own RX
    # with -/- though the identity table places RX elsewhere, as a no-call does (and 2.7.1 did)
    got = _run(
        path,
        tmp_path,
        build,
        [(RX, "A,T", "0/1", "LowQual")],
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, 555555, "C", "G")],
    )
    assert got[RX] == "-/-", got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_reference_record_never_answers_a_rejected_rsid(path, tmp_path, build):
    # 2.7.1: RX "G/G". A reference call reports a genotype: G/G under RX would claim RX's
    # genotype at a locus the identity table does not place it at, so it answers nothing
    got = _run(
        path,
        tmp_path,
        build,
        [(RX, "A,T", "0/0", "PASS")],
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, 555555, "C", "G")],
    )
    assert got[RX] == NOT, got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("placed_alt", ["A", "C"], ids=["on_its_alt", "on_another_allele"])
def test_a_reference_record_at_the_rsids_placement_answers_it(path, tmp_path, build, placed_alt):
    # 2.7.1: RX "G/G", as here. The record stands at a placement of RX (on one of its own
    # ALTs, or on another allele at its locus), so its G/G is RX's genotype there
    got = _run(
        path,
        tmp_path,
        build,
        [(RX, "A,T", "0/0", "PASS")],
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, P38, "G", placed_alt)],
    )
    assert got[RX] == "G/G", got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_ref_and_missing_sibling_answers_the_rsids_it_lists(path, tmp_path, build):
    # A 0/1 beside a passing 0/. sibling is A's own full call (ADR-0062); the sibling gives no
    # call of its own, but it is in the file and lists R2, placed on its T: it answers R2 with
    # its REF-and-missing call
    got = _run(
        path,
        tmp_path,
        build,
        [(f"{R1};{R2}", "A", "0/1", "PASS"), (f"{R1};{R2}", "T", "0/.", "PASS")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
    )
    assert got[R2] == "G/-", got
    assert "A" in got[R1], got


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_an_uncalled_sibling_answers_a_placement_no_call_of_the_site_answers(
    path, tmp_path, build
):
    # A's 1/0 beside a T no-call is A's half call, named R1; the T record gives no call of its
    # own, carries no rsID and stands at R2's placement: it answers R2, which no call of the
    # site answers, and never R1, which A's call answers
    got = _run(
        path,
        tmp_path,
        build,
        [(".", "A", "1/0", "PASS"), (".", "T", "./.", "PASS")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
    )
    assert got == {R1: "A/-", R2: "-/-", R3: NOT, RX: NOT}, got
