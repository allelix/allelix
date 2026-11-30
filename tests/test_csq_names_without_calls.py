"""Source bindings and identity rejection name CSQ even without a passing call."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, R1, R2, caches, vcf
from test_alt_name_identity_precedence import R3, RX, _info, _names, _run


@pytest.mark.parametrize("other", [("0/0", "PASS"), ("0/1", "LowQual")])
@pytest.mark.parametrize("shape", ["gnomad", "rejected"])
def test_multialt_names_do_not_depend_on_reference_calls_or_filter(
    tmp_path, monkeypatch, shape, other
):
    expected = {"A": "", "C": R1 if shape == "gnomad" else ""}
    for label, (gt, filt) in [
        ("called", ("0/2" if shape == "gnomad" else "0/1", "PASS")),
        ("other", other),
    ]:
        root = tmp_path / label
        data = caches(
            root / "data",
            clinvar=[("", "T", "A"), ("", "T", "C")] if shape == "gnomad" else [(RX, "T", "A")],
            gnomad=[(R1, "T", "C")] if shape == "gnomad" else (),
            identity=[(RX, 555555, "C", "G")] if shape == "rejected" else (),
        )
        transcripts(data, root / "tx", monkeypatch, "GRCh38", P38, "TC")
        written = "." if shape == "gnomad" else RX
        source = vcf(root / "in.vcf", [(P38, written, "T", "A,C", gt)])
        source.write_text(source.read_text().replace("\tA,C\t99\tPASS\t", f"\tA,C\t99\t{filt}\t"))
        for attempt in range(2):
            out, _, rows = _run(data, source, root, f"pass-{attempt}")
            (row,) = rows
            assert _names(out, row) == expected
            assert row[6] == filt
            if label == "other":
                assert row[2] == written
                assert "ALLELIX_ORIGINAL_ID" not in _info(row)
            source = out


def test_single_alt_reference_call_keeps_its_gnomad_csq_name(tmp_path, monkeypatch):
    data = caches(tmp_path / "data", clinvar=[("", "T", "C")], gnomad=[(R1, "T", "C")])
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "TC")
    for gt in ("0/1", "0/0"):
        source = vcf(tmp_path / f"in-{gt[-1]}.vcf", [(P38, ".", "T", "C", gt)])
        for attempt in range(2):
            out, _, rows = _run(data, source, tmp_path, f"pass-{gt[-1]}-{attempt}")
            (row,) = rows
            assert _names(out, row) == {"C": R1}
            if gt == "0/0":
                assert row[2] == "."
                assert "ALLELIX_ORIGINAL_ID" not in _info(row)
            source = out


@pytest.mark.parametrize("gt,filt", [("0/0", "PASS"), ("0/2", "LowQual")])
def test_uncalled_listed_record_keeps_its_first_placed_name(tmp_path, monkeypatch, gt, filt):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "T", "A"), ("", "T", "C")],
        identity=[(R1, P38, "T", "A"), (R2, P38, "T", "C"), (R3, P38, "T", "C")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "TC")
    written = f"{R3};{R2};{R1}"
    source = vcf(tmp_path / "in.vcf", [(P38, written, "T", "A,C", gt)])
    source.write_text(source.read_text().replace("\tA,C\t99\tPASS\t", f"\tA,C\t99\t{filt}\t"))
    for attempt in range(2):
        out, _, rows = _run(data, source, tmp_path, f"pass-{attempt}")
        (row,) = rows
        assert _names(out, row) == {"A": R1, "C": R3}
        assert row[2] == written and row[6] == filt
        assert "ALLELIX_ORIGINAL_ID" not in _info(row)
        source = out
