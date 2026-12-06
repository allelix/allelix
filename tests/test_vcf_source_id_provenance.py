"""ALLELIX_SOURCE_ID keeps a rewritten record's original ID, and every pass names from it."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, R1, R2, analyze, caches, records, vcf, warning
from test_alt_name_identity_precedence import R3, RX, _finding_names, _info, _names, _slot

R98, R99 = "rs880271298", "rs880271299"
FAR = P38 + 500
FIELD = "ALLELIX_SOURCE_ID"
UNREADABLE = "source_id_unreadable"
# The v1 declaration, pinned here on its own: a valid file from any v1 writer.
V1_HEADER = (
    f'##INFO=<ID={FIELD},Number=1,Type=String,Description="Allelix source ID v1: '
    "the record's ID column as its input wrote it, percent-encoded (%, ;, =, comma, space and "
    'non-ASCII); . for none">'
)


def _encoded(text):
    """The field's v1 encoding, written here on its own: %, ;, =, comma, space and non-ASCII."""
    return "".join(
        c if c.isascii() and c not in "%;=, " else "".join(f"%{b:02X}" for b in c.encode())
        for c in text
    )


def _data(root, monkeypatch, *, identity, clinvar=(("", "G", "A"), ("", "G", "T"))):
    data = caches(root / "data", identity=identity, clinvar=clinvar)
    transcripts(data, root / "tx", monkeypatch, "GRCh38", P38, "GC")
    return data


def _passes(data, source, root, count=3):
    """``count`` analyses, each reading the one before's --vcf-out."""
    observed = []
    for number in range(count):
        out = root / f"pass-{number}.vcf"
        report = analyze(data, source, root / f"pass-{number}.json", "--vcf-out", out)
        observed.append((out, report, [r for r in records(out) if r[1] == str(P38)]))
        source = out
    return observed


def _header(path):
    return [s for s in path.read_text().splitlines() if s.startswith(f"##INFO=<ID={FIELD},")]


def test_the_encoding_control():
    assert _encoded("rs880271203;rs880271202") == "rs880271203%3Brs880271202"
    assert _encoded("rs880271203_rs880271202") == "rs880271203_rs880271202"
    assert _encoded("a%3Bb=c, dé") == "a%253Bb%3Dc%2C%20d%C3%A9"
    assert _encoded(".") == "."


@pytest.mark.parametrize(
    "written,t_name",
    [(f"{R3};{R2}", R3), (f"{R3}_{R2}", R2)],
    ids=["list", "literal"],
)
def test_a_list_and_its_underscored_literal_stay_apart_on_every_pass(
    tmp_path, monkeypatch, written, t_name
):
    # The list names T by its first placed rsID; the underscored literal is not
    # a genuine rs<digits> ID, so T takes the lowest placement. Both sanitize to
    # the same ALLELIX_ORIGINAL_ID text and both rewrite the ID column to the
    # called ALT's recovered rsID, while percent-encoded ALLELIX_SOURCE_ID keeps
    # them distinct across re-reads.
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "G", "T")],
    )
    source = vcf(tmp_path / "in.vcf", [(P38, written, "G", "A,T", "0/1")])
    observed = _passes(data, source, tmp_path)
    for out, _report, rows in observed:
        (row,) = rows
        assert _names(out, row) == {"A": R1, "T": t_name}
        assert row[2] == R1
        assert _info(row)[FIELD] == _encoded(written)
        assert _header(out) == [V1_HEADER], "the first write declares exactly v1"
    assert records(observed[1][0]) == records(observed[2][0]), "every data line, not the run date"


def test_a_rejected_written_name_never_returns_on_rereading(tmp_path, monkeypatch):
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A"), (RX, 555555, "G", "T"), (R2, P38, "G", "T")],
        clinvar=[("", "G", "A"), (RX, "G", "T")],
    )
    source = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A", "1/0"), (P38, RX, "G", "T", "0/1")])
    for out, report, rows in _passes(data, source, tmp_path):
        assert RX not in {a["rsid"] for a in report["annotations"]}
        # T's record's single written RX is placed elsewhere: that record is the conflict, so
        # nothing names T and its ID column stays as written, on every pass
        assert {
            a["rsid"]
            for a in report["annotations"]
            if a["source"] == "clinvar" and a.get("alt") == "T"
        } == set(), "T's record is the conflict"
        a_row, t_row = sorted(rows, key=lambda r: r[4])
        assert a_row[2] == R1 and FIELD not in _info(a_row), "an ID kept as written has no field"
        assert t_row[2] == RX and FIELD not in _info(t_row), "the conflict keeps its ID as written"
        assert all(RX not in _names(out, r).values() for r in rows)
        assert _slot(t_row, "T") != RX


def test_listed_counters_read_the_source_ids_on_every_pass(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch, identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T")])
    written = f"{R3};{R99}"
    source = vcf(tmp_path / "in.vcf", [(P38, written, "G", "A,T", "0/1")])
    observed = _passes(data, source, tmp_path)
    counts = [
        (warning(report, "listed_rsid_unbound"), warning(report, "listed_rsid_unnamed"))
        for _out, report, _rows in observed
    ]
    assert counts == [(1, 0)] * 3, "R99 binds to no ALT of its record; the call is named"
    for out, _report, rows in observed:
        (row,) = rows
        assert row[2] == R1 and _info(row)[FIELD] == _encoded(written)
        assert _names(out, row) == {"A": R1, "T": R3}


@pytest.mark.parametrize(
    "written",
    [".", f"{R3}%3B{R2};{R99}", f"COSV1;{R3}", "COSV1;café,x=1"],
    ids=["dot", "percent-text", "mixed-list", "non-ascii"],
)
def test_any_original_id_text_round_trips_unchanged(tmp_path, monkeypatch, written):
    data = _data(tmp_path, monkeypatch, identity=[(R1, P38, "G", "A")])
    source = vcf(tmp_path / "in.vcf", [(P38, written, "G", "A,T", "0/1")])
    observed = _passes(data, source, tmp_path)
    for _out, report, rows in observed:
        (row,) = rows
        assert row[2] == R1
        assert _info(row)[FIELD] == _encoded(written)
        assert warning(report, UNREADABLE) == 0


def test_an_id_kept_as_written_gets_no_field(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch, identity=[(R1, P38, "G", "A")])
    source = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A", "0/1")])
    for out, _report, rows in _passes(data, source, tmp_path, count=2):
        (row,) = rows
        assert row[2] == R1
        assert FIELD not in _info(row)
        assert not _header(out)


def test_a_listed_record_left_unnamed_is_counted_on_every_pass(tmp_path, monkeypatch):
    # Nothing places R98 or R99, and nothing else names A: the called record is
    # left unnamed, keeps its ID as written, and needs no field.
    data = _data(tmp_path, monkeypatch, identity=[(R3, P38, "G", "T")])
    source = vcf(tmp_path / "in.vcf", [(P38, f"{R98};{R99}", "G", "A,T", "0/1")])
    observed = _passes(data, source, tmp_path)
    counts = [
        (warning(report, "listed_rsid_unbound"), warning(report, "listed_rsid_unnamed"))
        for _out, report, _rows in observed
    ]
    assert counts == [(2, 1)] * 3
    for _out, _report, rows in observed:
        (row,) = rows
        assert row[2] == f"{R98};{R99}" and FIELD not in _info(row)


def _input(path, rows, header=None):
    """A VCF of ``rows`` (as ``vcf``), with ``header`` declared before #CHROM."""
    vcf(path, rows)
    if header is not None:
        path.write_text(path.read_text().replace("#CHROM", header + "\n#CHROM", 1))
    return path


def _row_at(path, pos):
    (row,) = [r for r in records(path) if r[1] == str(pos)]
    return row


def _raw(row):
    (token,) = [c for c in row[7].split(";") if c.split("=", 1)[0] == FIELD]
    return token


TWO_T = [(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "G", "T")]


@pytest.mark.parametrize(
    "raw",
    ["rs88%", "rs88%4", "rs88%G1", "rs88%FF", "%C3%28"],
    ids=["trailing", "short", "nonhex", "lone-byte", "bad-utf8"],
)
def test_a_malformed_v1_value_is_copied_unchanged_and_the_display_id_read(
    tmp_path, monkeypatch, raw
):
    header = V1_HEADER
    data = _data(tmp_path, monkeypatch, identity=TWO_T)
    token = f"{FIELD}={raw}"
    source = _input(tmp_path / "in.vcf", [(P38, f"{R3};{R2}", "G", "A,T", "0/1", token)], header)
    observed = _passes(data, source, tmp_path)
    # Pass 1 reads the display list (T = R3) and rewrites the ID to R1 without
    # provenance; the record is counted once, every pass. Later passes read R1.
    names = [{"A": R1, "T": R3}, {"A": R1, "T": R2}, {"A": R1, "T": R2}]
    for (out, report, rows), expected, count in zip(observed, names, [1, 1, 1], strict=True):
        (row,) = rows
        assert _raw(row) == token
        assert row[2] == R1
        assert _names(out, row) == expected
        assert _header(out) == [header]
        assert warning(report, UNREADABLE) == count


def test_an_undeclared_key_is_never_read_as_v1(tmp_path, monkeypatch):
    # "." is valid v1 syntax; undeclared, it is another's and the display reads.
    data = _data(tmp_path, monkeypatch, identity=TWO_T)
    token = f"{FIELD}=."
    source = _input(tmp_path / "in.vcf", [(P38, f"{R3};{R2}", "G", "A,T", "0/1", token)])
    observed = _passes(data, source, tmp_path, count=2)
    names = [{"A": R1, "T": R3}, {"A": R1, "T": R2}]
    for (out, report, rows), expected, count in zip(observed, names, [1, 1], strict=True):
        (row,) = rows
        assert _raw(row) == token and row[2] == R1
        assert _names(out, row) == expected
        assert not _header(out)
        assert warning(report, UNREADABLE) == count


@pytest.mark.parametrize(
    "description",
    [
        "Another tool, v2",
        "Another tool. Allelix source ID v1: the record's ID column",
        "Allelix source ID v1: the record's ID column, base64-encoded",
    ],
    ids=["other", "marker-later", "other-encoding"],
)
def test_a_foreign_declaration_is_kept_and_no_value_is_written_in_its_file(
    tmp_path, monkeypatch, description
):
    foreign = f'##INFO=<ID={FIELD},Number=1,Type=String,Description="{description}">'
    data = caches(
        tmp_path / "data",
        identity=[*TWO_T, (R99, FAR, "C", "T")],
        clinvar=[("", "G", "A"), ("", "G", "T"), (R99, FAR, "C", "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    token = f"{FIELD}=rs880271203%3Brs880271202"
    source = _input(
        tmp_path / "in.vcf",
        [(P38, f"{R3};{R2}", "G", "A,T", "0/1", token), (FAR, ".", "C", "T", "0/1")],
        foreign,
    )
    observed = _passes(data, source, tmp_path, count=2)
    # Pass 1 rewrites both records' IDs without provenance: each record is
    # counted once, the near one for its value and rewrite together. Pass 2
    # reads the display IDs and rewrites none; the near value is still counted.
    names = [{"A": R1, "T": R3}, {"A": R1, "T": R2}]
    for (out, report, _rows), expected, count in zip(observed, names, [2, 1], strict=True):
        text = out.read_text()
        assert _header(out) == [foreign]
        assert text.count(f"##INFO=<ID={FIELD},") == 1
        near, far = _row_at(out, P38), _row_at(out, FAR)
        assert _raw(near) == token and near[2] == R1
        assert _names(out, near) == expected
        assert far[2] == R99 and FIELD not in _info(far)
        assert warning(report, UNREADABLE) == count


def test_a_valid_v1_value_wins_over_its_display_id_and_reads_current_sources(
    tmp_path, monkeypatch
):
    header = V1_HEADER
    # Another v1 writer's lower-case escape: decoded once to the list R3;R2.
    token = f"{FIELD}=rs880271203%3brs880271202"
    # Both ALTs called: the ID column is the current result, and two called ALTs
    # have no one name, so it is the field's decoded IDs; every consumer names
    # from the field.
    source = _input(tmp_path / "in.vcf", [(P38, R99, "G", "A,T", "1/2", token)], header)
    data = _data(tmp_path, monkeypatch, identity=TWO_T)
    observed = _passes(data, source, tmp_path)
    for out, report, rows in observed:
        (row,) = rows
        assert _raw(row) == token, "the raw text, escapes and case, is kept"
        assert row[2] == f"{R3};{R2}"
        assert _names(out, row) == {"A": R1, "T": R3}, "the display R99 would give T = R2"
        assert _finding_names(report, "clinvar", "A") == {R1}
        assert _finding_names(report, "clinvar", "T") == {R3}
        assert R99 not in {a["rsid"] for a in report["annotations"]}
        assert _slot(row, "T") == R3
        assert warning(report, UNREADABLE) == 0
    # The identity table changes: R3 is now placed elsewhere. The stored source
    # IDs are facts, not a cached answer: T is named again, by R2, and A, whose
    # split record lists only R3 (elsewhere) and R2 (here on T), is the conflict.
    moved = caches(
        tmp_path / "moved",
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, 555555, "G", "T")],
        clinvar=[("", "G", "A"), ("", "G", "T")],
    )
    transcripts(moved, tmp_path / "tx2", monkeypatch, "GRCh38", P38, "GC")
    out = tmp_path / "moved.vcf"
    report = analyze(moved, observed[2][0], tmp_path / "moved.json", "--vcf-out", out)
    row = _row_at(out, P38)
    assert _raw(row) == token
    assert _names(out, row) == {"A": "", "T": R2}
    assert _finding_names(report, "clinvar", "T") == {R2}
    assert _finding_names(report, "clinvar", "A") == set()
    assert warning(report, "identity_locus_conflict") == 1
    assert R3 not in {a["rsid"] for a in report["annotations"]}


def test_a_value_is_decoded_exactly_once(tmp_path, monkeypatch):
    header = V1_HEADER
    # %253B decodes once to the literal text "%3B": one unplaced ID, not a list.
    token = f"{FIELD}=rs880271203%253Brs880271202"
    source = _input(tmp_path / "in.vcf", [(P38, R99, "G", "A,T", "0/1", token)], header)
    data = _data(tmp_path, monkeypatch, identity=TWO_T)
    for out, report, rows in _passes(data, source, tmp_path):
        (row,) = rows
        assert _raw(row) == token
        assert _names(out, row) == {"A": R1, "T": R2}, "a list would name T by R3"
        assert warning(report, UNREADABLE) == 0


def test_uppercase_listed_rsids_on_split_site_preserve_list_without_recovery_overwrite(
    tmp_path, monkeypatch
):
    """Uppercase listed rsIDs on a split-site record match lowercase behavior on --vcf-out."""
    data = _data(
        tmp_path,
        monkeypatch,
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
    )
    upper_list = f"{R1.upper()};{R2.upper()}"
    source = vcf(
        tmp_path / "in.vcf",
        [
            (P38, upper_list, "G", "A", "1/0"),
            (P38, upper_list, "G", "T", "0/1"),
        ],
    )
    out = tmp_path / "out.vcf"
    analyze(data, source, tmp_path / "report.json", "--vcf-out", out)
    rows = [r for r in records(out) if r[1] == str(P38)]
    assert len(rows) == 2
    for row in rows:
        # Both R1 and R2 are in the record's own listed rsIDs, so neither is overwritten.
        assert row[2] == upper_list
        assert FIELD not in _info(row)
