"""Source-owned rejection and ties cannot change another ALT's valid name."""

import pytest
from revision_contract_helpers import P38, R1, R2, vcf
from test_alt_name_identity_precedence import R3, _finding_names, _names, _run, _slot
from test_alt_name_source_order import _data


@pytest.mark.parametrize("gt", ["0/2", "0/0", "./."])
def test_gnomad_name_on_a_sibling_is_rejected_only_for_its_own_alt(tmp_path, monkeypatch, gt):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A")],
        gnomad=[(R1, "G", "T")],
        clinvar=[("", "G", "A"), ("", "G", "T")],
    )
    source = vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A,T", gt)])
    for attempt in range(2):
        out, report, rows = _run(data, source, tmp_path, f"pass-{attempt}")
        (row,) = rows
        assert _names(out, row) == {"A": R1, "T": ""}
        if gt == "0/2":
            assert _finding_names(report, "clinvar", "T") == {""}
            assert _slot(row, "T") == ""
        assert row[2] == "."
        source = out


@pytest.mark.parametrize("mode", ["written", "listed", "lowest", "reject_lowest"])
def test_gnomad_ties_use_written_then_listed_then_numeric_order(tmp_path, monkeypatch, mode):
    # Distinct cache keys describe the same exact trimmed REF/ALT. The padded
    # row is not a second allele: GC>TC trims to G>T at the same position.
    identity = [(R1, P38, "G", "A")]
    if mode == "reject_lowest":
        identity.append((R2, 555555, "G", "T"))
    written = {"written": R3, "listed": f"{R3};{R2}"}.get(mode, ".")
    expected = R2 if mode == "lowest" else R3
    data = _data(
        tmp_path,
        monkeypatch,
        identity=identity,
        gnomad=[(R2, "G", "T"), (R3, "GC", "TC")],
        clinvar=[("", "G", "T")],
    )
    source = vcf(tmp_path / "in.vcf", [(P38, written, "G", "A,T", "0/2")])
    for attempt in range(2):
        out, report, rows = _run(data, source, tmp_path, f"pass-{attempt}")
        (row,) = rows
        assert _finding_names(report, "clinvar", "T") == {expected}
        assert _slot(row, "T") == expected
        assert _names(out, row)["T"] == expected
        assert row[2] == (written if mode == "listed" else expected)
        source = out


def test_plain_list_keeps_first_unplaced_name_that_was_not_rejected(tmp_path, monkeypatch):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R2, P38, "G", "T")],
        clinvar=[("", "G", "T")],
        gnomad=[(R2, "G", "T")],
    )
    written = f"{R3};{R2}"
    source = vcf(tmp_path / "in.vcf", [(P38, written, "G", "T", "0/1")])
    for attempt in range(2):
        out, report, rows = _run(data, source, tmp_path, f"pass-{attempt}")
        (row,) = rows
        assert _finding_names(report, "clinvar", "T") == {R3}
        assert _slot(row, "T") == R3
        assert _names(out, row) == {"T": R3}
        assert row[2] == written
        source = out


@pytest.mark.parametrize("gt", ["0/2", "0/0"])
def test_own_clinvar_name_precedes_a_different_written_placed_name(tmp_path, monkeypatch, gt):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "G", "T")],
        clinvar=[(R3, "G", "T")],
        gwas=[(R2, "T"), (R3, "T")],
    )
    source = vcf(tmp_path / "in.vcf", [(P38, R2, "G", "A,T", gt)])
    out, report, rows = _run(data, source, tmp_path, "first")
    (row,) = rows
    assert _names(out, row) == {"A": R1, "T": R3}
    if gt == "0/2":
        assert _finding_names(report, "clinvar", "T") == {R3}
        assert _finding_names(report, "gwas", "T") == {R3}
        assert _slot(row, "T") == R3
    else:
        assert row[2] == R2
