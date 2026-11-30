"""Naming boundaries of source placement and identity rejection."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, R1, R2, caches, vcf
from test_alt_name_identity_precedence import RX, _names, _run, _slot


@pytest.mark.parametrize("reverse", [False, True])
def test_trimmed_gnomad_placement_names_only_its_own_alt(tmp_path, monkeypatch, reverse):
    data = caches(tmp_path / "data", gnomad=[(R1, "G", "A")], clinvar=[(R2, P38 + 10, "G", "T")])
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38 - 1, "CGC")
    alts = "CT,CA" if reverse else "CA,CT"
    source = vcf(tmp_path / "in.vcf", [(P38 - 1, ".", "CG", alts, "0/2" if reverse else "0/1")])
    # Use direct analysis: helper _run selects P38, this padded record starts one base earlier.
    from revision_contract_helpers import analyze, records

    observed = []
    for i in range(2):
        out = tmp_path / f"out-{i}.vcf"
        analyze(data, source, tmp_path / f"out-{i}.json", "--vcf-out", out)
        row = next(r for r in records(out) if r[1] == str(P38 - 1))
        observed.append((row[2], _names(out, row)))
        source = out
    assert observed == [(R1, {"CA": R1, "CT": ""})] * 2


@pytest.mark.parametrize("row_rsid", [RX, "", R2])
def test_rejected_split_binding_cannot_reappear_from_a_source_row(tmp_path, monkeypatch, row_rsid):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A"), (row_rsid, "G", "T")],
        identity=[(R1, P38, "G", "A"), (RX, 555555, "G", "T"), (R2, P38, "G", "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    source = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A", "1/0"), (P38, RX, "G", "T", "0/1")])
    observed = []
    for i in range(2):
        out, report, rows = _run(data, source, tmp_path, f"out-{i}")
        observed.append((report, [(r, _names(out, r)) for r in rows]))
        source = out
    for report, rows in observed:
        assert RX not in {a["rsid"] for a in report["annotations"]}
        # T's record has a single written rsID placed elsewhere: that record is the conflict
        # (ADR-0063, per record at a split site), so nothing names T, ClinVar's R2 row included
        assert {
            a["rsid"]
            for a in report["annotations"]
            if a["source"] == "clinvar" and a.get("alt") == "T"
        } == set()
        assert all(RX not in n.values() for _, n in rows)
        assert all(_slot(r, "T") != RX for r, _ in rows if r[4] == "T")


@pytest.mark.parametrize("shape", ["merged", "split", "halves"])
def test_tied_placement_fallback_names_only_a_merged_records_alt(tmp_path, monkeypatch, shape):
    from test_alt_name_identity_precedence import R3, _finding_names

    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "G", "T")],
        gwas=[(R1, "A"), (R2, "T"), (R3, "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    inp = {
        "merged": [(P38, ".", "G", "A,T", "1/2")],
        "split": [(P38, ".", "G", "A", "1/0"), (P38, ".", "G", "T", "0/1")],
        "halves": [(P38, ".", "G", "A", "0/1"), (P38, ".", "G", "T", "0/1")],
    }[shape]
    source = vcf(tmp_path / "in.vcf", inp)
    observed = []
    for attempt in range(2):
        out, report, rows = _run(data, source, tmp_path, f"out-{attempt}")
        observed.append((report, rows, {r[4]: _names(out, r) for r in rows}))
        source = out
    # the lowest-numbered of two placements names an ALT of a merged record only; T's own
    # record of one real ALT, with no ID, stays unnamed, as it would be read on its own
    wanted = R2 if shape == "merged" else ""
    for report, rows, names in observed:
        assert _finding_names(report, "clinvar", "T") == {wanted}
        assert _finding_names(report, "gwas", "T") == ({R2} if wanted else set())
        row = next(r for r in rows if "T" in r[4].split(","))
        assert names[row[4]]["T"] == wanted
        assert (_slot(row, "T") or "") == wanted
        assert [r[2] for r in rows] == (["."] if shape == "merged" else [R1, "."])
