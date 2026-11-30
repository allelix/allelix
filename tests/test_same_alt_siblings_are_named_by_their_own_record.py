"""Every consumer names a record by its own record beside a sibling deletion of the same ALT base.

``GAA>G`` (called ``1/1``) and ``GA>G`` (``0/0``) stand at one position, and the
identity table places one rsID on each. The naming chain names the call with
both records, so its naming holds both records' ``G``. Each consumer looks a
name up by record and ALT, never by ALT alone: the report's ClinVar finding for
the called deletion, its ``--vcf-out`` ID, ``extract``'s answers and CSQ's
``Existing_variation`` all carry the called record's rsID, and the sibling's
only where the sibling is the record. Either record order.
"""

import pytest
from revision_contract_helpers import P37, P38, analyze, caches, extract, records, vcf
from test_csq_writer_contract import _data, _entries, _line, _run

R_CALL, R_SIB = "rs880290101", "rs880290102"
POS = {"GRCh38": P38, "GRCh37": P37}


def _rows(build, sibling_first):
    pos = POS[build]
    rows = [(pos, ".", "GAA", "G", "1/1"), (pos, ".", "GA", "G", "0/0")]
    return rows[::-1] if sibling_first else rows


def _setup(tmp_path, build, sibling_first):
    data = caches(
        tmp_path / "data",
        identity=[(R_CALL, P38, "GAA", "G"), (R_SIB, P38, "GA", "G")],
        clinvar=[("", P38, "GAA", "G"), ("", P38, "GA", "G")],
    )
    return data, vcf(tmp_path / "in.vcf", _rows(build, sibling_first))


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("sibling_first", [False, True])
def test_the_report_and_vcf_out_name_the_called_deletion_by_its_own_record(
    tmp_path, build, sibling_first
):
    data, source = _setup(tmp_path, build, sibling_first)
    out = tmp_path / "out.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", out, build=build)
    pos = str(POS[build])
    written = {(r[3], r[4]): r[2] for r in records(out) if r[1] == pos}
    assert written[("GAA", "G")] == R_CALL
    assert written[("GA", "G")] != R_CALL
    labels = {
        a["rsid"]
        for a in report["annotations"]
        if a["source"] == "clinvar"
        and a.get("ref") in ("GAA", "AA")
        and a["position"] in (int(pos), int(pos) + 1)
    }
    assert labels == {R_CALL}, report["annotations"]


def _answers(text):
    out = {}
    for line in text.splitlines():
        cells = [c.strip() for c in line.strip("│ ").split("│")]
        if cells and cells[0].startswith("rs"):
            out[cells[0]] = tuple(cells[1:4])
    return out


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("sibling_first", [False, True])
def test_extract_answers_each_rsid_from_its_own_record(tmp_path, build, sibling_first):
    data, source = _setup(tmp_path, build, sibling_first)
    both = _answers(extract(data, source, build, [R_CALL, R_SIB]))
    pos = POS[build]
    # each rsID's answer is the one its own record gives in a file holding that record alone
    alone_call = _answers(
        extract(data, vcf(tmp_path / "call.vcf", [(pos, ".", "GAA", "G", "1/1")]), build, [R_CALL])
    )
    alone_sib = _answers(
        extract(data, vcf(tmp_path / "sib.vcf", [(pos, ".", "GA", "G", "0/0")]), build, [R_SIB])
    )
    assert both[R_CALL] == alone_call[R_CALL], (both, alone_call)
    assert both[R_SIB] == alone_sib[R_SIB], (both, alone_sib)


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("sibling_first", [False, True])
def test_csq_names_each_deletion_by_its_own_record(tmp_path, monkeypatch, build, sibling_first):
    from allelix.databases.rsid_identity_loader import write_identity_db

    data = _data(tmp_path, monkeypatch, build)
    write_identity_db(
        [
            (R_CALL, "1", 104, "GAA", "G", 104, "GAA", "G", 0),
            (R_SIB, "1", 104, "GA", "G", 104, "GA", "G", 0),
        ],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="synthetic",
        downloaded_at="2026-01-01",
    )
    lines = [_line(alt="G", ref="GAA", gt="1/1"), _line(alt="G", ref="GA", gt="0/0")]
    text, rows, _report, _out = _run(
        tmp_path / "run", data, build, lines[::-1] if sibling_first else lines
    )
    by_ref = {r[3]: r for r in rows if r[1] == "104"}
    names = {
        ref: {e["Existing_variation"] for e in _entries(text, row)} for ref, row in by_ref.items()
    }
    assert names["GAA"] == {R_CALL}, names
    assert R_CALL not in names["GA"], names
