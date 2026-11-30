"""ALT names honour rejected identities, own bindings and real-ALT domains."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, R1, R2, analyze, caches, records, vcf, warning

R3 = "rs880271203"
RX = "rs880271209"
FEATURE = "ENST00000888001.1"


def _info(row):
    return dict(cell.split("=", 1) for cell in row[7].split(";") if "=" in cell)


def _names(path, row):
    header = next(s for s in path.read_text().splitlines() if s.startswith("##INFO=<ID=CSQ,"))
    fields = header.split("Format: ", 1)[1].removesuffix('">').split("|")
    result = {}
    for raw in _info(row).get("CSQ", "").split(","):
        parts = raw.split("|")
        assert len(parts) == len(fields), raw
        entry = dict(zip(fields, parts, strict=True))
        if entry["Feature"] == FEATURE:
            number = int(entry["ALLELE_NUM"])
            assert number not in result
            result[number] = entry["Existing_variation"]
    real = {
        i + 1 for i, alt in enumerate(row[4].split(",")) if alt != "*" and not alt.startswith("<")
    }
    assert set(result) == real, (result, real)
    return {row[4].split(",")[i - 1]: name for i, name in result.items()}


def _slot(row, alt):
    raw = _info(row).get("ALLELIX_CLINVAR")
    if raw is None:
        return None
    parts = raw.split(",")
    assert len(parts) == len(row[4].split(","))
    cell = parts[row[4].split(",").index(alt)]
    if cell in ("", "."):
        return None
    return cell.split("|")[1].replace(".", "")


def _finding_names(report, source, alt):
    return {
        a["rsid"] for a in report["annotations"] if a["source"] == source and a.get("alt") == alt
    }


def _run(data, source, root, label):
    out = root / f"{label}.vcf"
    report = analyze(data, source, root / f"{label}.json", "--vcf-out", out)
    rows = [r for r in records(out) if r[1] == str(P38)]
    assert rows
    return out, report, rows


@pytest.mark.parametrize("shape", ["split", "merged"])
def test_a_rejected_written_identity_never_names_csq(tmp_path, monkeypatch, shape):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A"), ("", "G", "T")],
        identity=[(R1, P38, "G", "A"), (RX, 555555, "G", "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    rows = (
        [(P38, R1, "G", "A", "1/0"), (P38, RX, "G", "T", "0/1")]
        if shape == "split"
        else [(P38, RX, "G", "A,T", "0/2")]
    )
    source = vcf(tmp_path / "input.vcf", rows)
    observations = []
    for attempt in range(2):
        out, report, written = _run(data, source, tmp_path, f"pass-{attempt}")
        observations.append((report, [_names(out, r) for r in written], written))
        source = out
    for report, names, written in observations:
        assert warning(report, "identity_locus_conflict") == 1
        assert RX not in {a["rsid"] for a in report["annotations"]}
        assert all(RX not in per_alt.values() for per_alt in names), names
        assert all(_slot(r, "T") != RX for r in written if "T" in r[4].split(","))
        assert all("ALLELIX_ORIGINAL_ID" not in _info(r) for r in written)
        if shape == "split":
            # T's record is the conflict: no finding for T (A's record keeps R1)
            assert not _finding_names(report, "clinvar", "T")
            assert _finding_names(report, "clinvar", "A") == {R1}


@pytest.mark.parametrize(
    "shape", ["merged_heterozygous", "merged_both", "split", "listed_binding", "lowest"]
)
@pytest.mark.parametrize("reverse_identity", [False, True])
def test_colocated_names_prefer_written_then_own_binding_then_numeric_order(
    tmp_path, monkeypatch, shape, reverse_identity
):
    identity = [(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "G", "T")]
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "T")],
        identity=identity[::-1] if reverse_identity else identity,
        gwas=[(R1, "A"), (R2, "T"), (R3, "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    rows = {
        "merged_heterozygous": [(P38, R3, "G", "A,T", "0/2")],
        "merged_both": [(P38, R3, "G", "A,T", "1/2")],
        "split": [(P38, R1, "G", "A", "1/0"), (P38, R3, "G", "T", "0/1")],
        "listed_binding": [(P38, R1, "G", "A", "1/0"), (P38, f"{R3};{R2}", "G", "T", "0/1")],
        "lowest": [(P38, ".", "G", "A,T", "0/2")],
    }[shape]
    expected = R2 if shape == "lowest" else R3
    source = vcf(tmp_path / "input.vcf", rows)
    observed = []
    for attempt in range(2):
        out, report, written = _run(data, source, tmp_path, f"pass-{attempt}")
        observed.append((report, [(r, _names(out, r)) for r in written]))
        source = out
    for report, written in observed:
        assert _finding_names(report, "clinvar", "T") == {expected}
        assert _finding_names(report, "gwas", "T") == {expected}
        row, names = next((r, n) for r, n in written if "T" in r[4].split(","))
        assert names["T"] == expected
        assert _slot(row, "T") == expected
        expected_id = f"{R3};{R2}" if shape == "listed_binding" else expected
        assert row[2] == expected_id


@pytest.mark.parametrize("symbol", ["<NON_REF>", "<*>", "*"])
@pytest.mark.parametrize("idcol", [f"{R1};{R2}", f"COSV1;{R1}", f"{R1};."])
def test_a_symbolic_sibling_preserves_the_plain_records_listed_name(
    tmp_path, monkeypatch, symbol, idcol
):
    data = caches(tmp_path / "data", clinvar=[("", "G", "A")], identity=[(RX, 555555, "C", "T")])
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    observations = []
    for label, alt in [("plain", "A"), ("symbolic", f"A,{symbol}")]:
        source = vcf(tmp_path / f"{label}-input.vcf", [(P38, idcol, "G", alt, "0/1")])
        out, report, rows = _run(data, source, tmp_path, label)
        observations.append((report, rows[0], _names(out, rows[0])))
    for report, row, names in observations:
        assert _finding_names(report, "clinvar", "A") == {R1}
        assert names["A"] == R1
        assert _slot(row, "A") == R1
        assert row[2] == idcol
        assert "ALLELIX_ORIGINAL_ID" not in _info(row)
        assert warning(report, "listed_rsid_unnamed") == 0


@pytest.mark.parametrize("symbol", ["<NON_REF>", "<*>", "*"])
@pytest.mark.parametrize("idcol", [f"COSV1;{R1}", f"{R1};."])
def test_symbolic_sibling_csq_name_is_independent_of_genotype(
    tmp_path, monkeypatch, symbol, idcol
):
    data = caches(tmp_path / "data", clinvar=[("", "G", "A")], identity=[(RX, 555555, "C", "T")])
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    names = {}
    for i, gt in enumerate(("0/1", "1/1", "0/0", "./.")):
        source = vcf(tmp_path / f"input-{i}.vcf", [(P38, idcol, "G", f"A,{symbol}", gt)])
        out, _, rows = _run(data, source, tmp_path, f"pass-{i}")
        assert rows[0][2] == idcol
        names[gt] = _names(out, rows[0])["A"]
    assert names == dict.fromkeys(names, R1)


@pytest.mark.parametrize("alts", ["A", "A,<NON_REF>", "A,T"])
@pytest.mark.parametrize("written", [".", RX])
def test_identity_rejection_never_creates_a_recovered_stamp(tmp_path, monkeypatch, alts, written):
    data = caches(tmp_path / "data", clinvar=[(RX, "G", "A")], identity=[(RX, 555555, "G", "A")])
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    source = vcf(tmp_path / "input.vcf", [(P38, written, "G", alts, "0/1")])
    observed = []
    for attempt in range(2):
        out, report, rows = _run(data, source, tmp_path, f"pass-{attempt}")
        observed.append((report, rows[0], _names(out, rows[0])))
        source = out
    # ClinVar's own RX, which the identity table places at another locus, names
    # nothing: the call is the whole-call conflict on a record of one real ALT or
    # several, as in 2.7.1.
    for report, row, names in observed:
        assert warning(report, "identity_locus_conflict") == 1
        assert not _finding_names(report, "clinvar", "A")
        assert RX not in names.values()
        assert _slot(row, "A") != RX
        # Never stamped: a name the identity table places elsewhere is never
        # written into the ID column as recovered.
        assert row[2] == written
        assert "ALLELIX_ORIGINAL_ID" not in _info(row)


def test_vcf_output_survives_an_unreadable_index_beside_nonref(tmp_path):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    source = vcf(tmp_path / "input.vcf", [(P38, ".", "G", "A,<NON_REF>", "1/²")])
    out, _, rows = _run(data, source, tmp_path, "written")
    assert rows[0][4] == "A,<NON_REF>"
    assert rows[0][9] == "1/²:99:30"
    assert len(records(out)) == len(records(source))
