"""One ALT name across sources, with plain-record and positional-row contracts."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, R1, R2, caches, extract, invoke, vcf, warning
from test_alt_name_identity_precedence import (
    R3,
    RX,
    _finding_names,
    _info,
    _names,
    _run,
    _slot,
)

G0 = "rs880271207"


def _data(root, monkeypatch, *, identity=(), gnomad=(), clinvar=(), gwas=()):
    data = caches(root / "data", identity=identity, gnomad=gnomad, clinvar=clinvar, gwas=gwas)
    transcripts(data, root / "tx", monkeypatch, "GRCh38", P38, "GC")
    return data


@pytest.mark.parametrize(
    "alts,gt",
    [
        ("A,<NON_REF>", "\u0660/\u0661"),
        ("A,T", "\u0660/\u0661"),
        ("A,*", "\u0660/\u0661"),
        ("A,T", "\u0661"),
    ],
)
def test_id_recovery_reads_the_same_unicode_genotype_as_the_parser(
    tmp_path, monkeypatch, alts, gt
):
    data = _data(tmp_path, monkeypatch, identity=[(R1, P38, "G", "A")], clinvar=[(R1, "G", "A")])
    source = vcf(tmp_path / "in.vcf", [(P38, ".", "G", alts, gt)])
    out, report, rows = _run(data, source, tmp_path, "first")
    assert _finding_names(report, "clinvar", "A") == {R1}
    (row,) = rows
    assert row[2] == R1
    assert _info(row)["ALLELIX_ORIGINAL_ID"] == "."
    assert _names(out, row)["A"] == R1


@pytest.mark.parametrize("shape", ["single", "merged"])
def test_first_usable_listed_name_precedes_gnomad(tmp_path, monkeypatch, shape):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "G", "T")],
        gnomad=[(R2, "G", "T")],
        clinvar=[("", "G", "T")],
        gwas=[(R2, "T"), (R3, "T")],
    )
    written = f"{R3};{R2}"
    alts, gt = ("T", "0/1") if shape == "single" else ("A,T", "0/2")
    source = vcf(tmp_path / "in.vcf", [(P38, written, "G", alts, gt)])
    for attempt in range(2):
        out, report, rows = _run(data, source, tmp_path, f"pass-{attempt}")
        (row,) = rows
        assert _finding_names(report, "clinvar", "T") == {R3}
        assert _finding_names(report, "gwas", "T") == {R3}
        assert _slot(row, "T") == R3
        assert _names(out, row)["T"] == R3
        assert row[2] == written
        assert "ALLELIX_ORIGINAL_ID" not in _info(row)
        source = out


@pytest.mark.parametrize("shape", ["merged_one", "merged_both", "pair"])
def test_identity_precedes_gnomad_on_each_alt(tmp_path, monkeypatch, shape):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T")],
        gnomad=[(R2, "G", "T")],
        clinvar=[("", "G", "T")],
        gwas=[(R1, "A"), (R2, "T"), (R3, "T")],
    )
    rows = (
        [(P38, ".", "G", "A", "1/0"), (P38, ".", "G", "T", "0/1")]
        if shape == "pair"
        else [(P38, ".", "G", "A,T", "0/2" if shape == "merged_one" else "1/2")]
    )
    source = vcf(tmp_path / "in.vcf", rows)
    for attempt in range(2):
        out, report, written = _run(data, source, tmp_path, f"pass-{attempt}")
        row = next(r for r in written if "T" in r[4].split(","))
        assert _finding_names(report, "clinvar", "T") == {R3}
        assert _finding_names(report, "gwas", "T") == {R3}
        assert _slot(row, "T") == R3
        assert _names(out, row)["T"] == R3
        assert row[2] == ("." if shape == "merged_both" else R3)
        source = out


@pytest.mark.parametrize("case", ["gnomad", "rejected_gnomad", "listed"])
def test_multialt_csq_source_order_is_independent_of_genotype(tmp_path, monkeypatch, case):
    identity = [(R1, P38, "G", "A")]
    gnomad = [(G0, "G", "T")]
    written, expected = ".", G0
    if case == "rejected_gnomad":
        identity.append((RX, 555555, "G", "T"))
        gnomad, expected = [(RX, "G", "T")], ""
    elif case == "listed":
        identity += [(R2, P38, "G", "T"), (R3, P38, "G", "T")]
        gnomad, written, expected = [], f"{R3};{R2}", R3
    data = _data(
        tmp_path,
        monkeypatch,
        identity=identity,
        gnomad=gnomad,
        clinvar=[("", "G", "A"), ("", "G", "T")],
    )
    for i, (gt, filt) in enumerate(
        [("0/1", "PASS"), ("0/0", "PASS"), ("./.", "PASS"), ("0/2", "LowQual")]
    ):
        source = vcf(tmp_path / f"in-{i}.vcf", [(P38, written, "G", "A,T", gt)])
        source.write_text(source.read_text().replace("\tA,T\t99\tPASS\t", f"\tA,T\t99\t{filt}\t"))
        for attempt in range(2):
            out, _, rows = _run(data, source, tmp_path, f"pass-{i}-{attempt}")
            (row,) = rows
            assert _names(out, row) == {"A": R1, "T": expected}
            assert row[6] == filt
            if i:
                assert row[2] == written
                assert "ALLELIX_ORIGINAL_ID" not in _info(row)
            source = out


@pytest.mark.parametrize("alts", ["T", "T,<NON_REF>"])
def test_single_real_alt_csq_names_reference_and_missing_genotypes(tmp_path, monkeypatch, alts):
    data = _data(tmp_path, monkeypatch, identity=[(G0, P38, "G", "T")], clinvar=[("", "G", "T")])
    for i, gt in enumerate(["0/1", "0/0", "./."]):
        source = vcf(tmp_path / f"in-{i}.vcf", [(P38, ".", "G", alts, gt)])
        for attempt in range(2):
            out, _, rows = _run(data, source, tmp_path, f"pass-{i}-{attempt}")
            (row,) = rows
            assert _names(out, row) == {"T": G0}
            if gt != "0/1":
                assert row[2] == "."
                assert "ALLELIX_ORIGINAL_ID" not in _info(row)
            source = out


@pytest.mark.parametrize("first_id", [R1, "."])
def test_a_rejected_written_name_on_a_pairs_record_is_that_records_conflict(
    tmp_path, monkeypatch, first_id
):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, 555555, "G", "T")],
        clinvar=[("", "G", "A"), ("", "G", "T")],
        gwas=[(R3, "T")],
    )
    source = vcf(
        tmp_path / "in.vcf", [(P38, first_id, "G", "A", "1/0"), (P38, RX, "G", "T", "0/1")]
    )
    for attempt in range(2):
        out, report, rows = _run(data, source, tmp_path, f"pass-{attempt}")
        row = next(r for r in rows if r[4] == "T")
        # T's single written rsID is placed at another locus: T's record is the whole-call
        # conflict, as in 2.7.1, and the table's own R3 on T does not save it; rejection
        # belongs to a source and an ALT, so A's record keeps its own call
        assert warning(report, "identity_locus_conflict") == 1
        assert not _finding_names(report, "clinvar", "T")
        assert not _finding_names(report, "gwas", "T")
        assert _slot(row, "T") not in (R3, RX)
        assert _names(out, row)["T"] == ""
        assert row[2] == RX
        assert RX not in {a["rsid"] for a in report["annotations"]}
        source = out


@pytest.mark.parametrize("shape", ["merged", "pair"])
def test_a_foreign_clinvar_rsid_on_a_sites_alt_is_the_whole_call_conflict(
    tmp_path, monkeypatch, shape
):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A"), (RX, 555555, "G", "T")],
        clinvar=[("", "G", "A"), (RX, "G", "T")],
    )
    rows = (
        [(P38, ".", "G", "A,T", "1/2")]
        if shape == "merged"
        else [(P38, ".", "G", "A", "1/0"), (P38, ".", "G", "T", "0/1")]
    )
    source = vcf(tmp_path / "in.vcf", rows)
    out, report, written = _run(data, source, tmp_path, "first")
    row = next(r for r in written if "T" in r[4].split(","))
    # ClinVar's own RX, placed at another locus, names nothing for T: the whole-call
    # conflict, as in 2.7.1; a whole-call conflict counts no dropped name
    assert warning(report, "identity_locus_conflict") >= 1
    assert warning(report, "position_found_rsid_dropped") == 0
    assert not _finding_names(report, "clinvar", "T")
    assert _slot(row, "T") != RX
    assert _names(out, row)["T"] != RX
    assert RX not in {a["rsid"] for a in report["annotations"]}


def test_plain_single_alt_with_two_placements_stays_unnamed(tmp_path, monkeypatch):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R3, P38, "G", "T"), (R2, P38, "G", "T")],
        clinvar=[("", "G", "T")],
        gwas=[(R2, "T"), (R3, "T")],
    )
    source = vcf(tmp_path / "in.vcf", [(P38, ".", "G", "T", "0/1")])
    out, report, rows = _run(data, source, tmp_path, "first")
    (row,) = rows
    assert _finding_names(report, "clinvar", "T") == {""}
    assert not _finding_names(report, "gwas", "T")
    assert _slot(row, "T") == ""
    assert _names(out, row) == {"T": ""}
    assert row[2] == "." and "ALLELIX_ORIGINAL_ID" not in _info(row)
    text = extract(data, source, "GRCh38", [R2, R3])
    assert text.count("not in file") == 2, text
    prefix = tmp_path / "plink"
    result = invoke(
        ["export", "plink", source, "-o", prefix, "--data-dir", data, "--build", "grch38"]
    )
    assert result.exit_code == 0, (result.output, result.exception)
    (bim,) = [
        r.split()
        for r in prefix.with_suffix(".bim").read_text().splitlines()
        if r.split()[3] == str(P38)
    ]
    assert bim[1] == f"1:{P38}:G:T"
