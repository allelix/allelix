"""Unplaced listed names are not guessed onto the ALTs of a multi-ALT record.

A record of one real ALT, read on its own or one record of a split site, keeps
the first-name fallback. The listed warnings count original input records, not
combined calls.
"""

import pytest
from revision_contract_helpers import (
    P37,
    P38,
    R1,
    R2,
    analyze,
    caches,
    found,
    invoke,
    records,
    vcf,
    warning,
)

from allelix.reports import _pipeline


def _data(path, identity_mode):
    data = caches(
        path,
        identity=[("rs880271299", P38 + 500, "C", "T")],
        pharmgkb=[(R1, "AG"), (R1, "AT")],
    )
    if identity_mode == "off":
        cfg = data / "config.toml"
        cfg.write_text(cfg.read_text().replace("rsid_identity=true", "rsid_identity=false"))
    return data


def _rows(pos, shape):
    ids = f"{R1};{R2}"
    if shape == "single":
        return [(pos, ids, "G", "A", "0/1")]
    if shape == "one_called":
        return [(pos, ids, "G", "A,T", "0/1")]
    if shape == "merged":
        return [(pos, ids, "G", "A,T", "1/2")]
    return [(pos, ids, "G", "A", "1/0"), (pos, ids, "G", "T", "0/1")]


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("identity_mode", ["off", "unplaced"])
@pytest.mark.parametrize("shape", ["single", "one_called", "merged", "split", "split_reversed"])
def test_unplaced_listed_names_use_only_the_one_alt_fallback(
    tmp_path, build, pos, identity_mode, shape
):
    data = _data(tmp_path / "data", identity_mode)
    rows = _rows(pos, shape)
    if shape == "split_reversed":
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    written = tmp_path / "written.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", written, build=build)
    expected = len(rows) if shape in ("one_called", "merged") else 0
    assert warning(report, "listed_rsid_unnamed") == expected
    assert warning(report, "listed_rsid_unbound") > 0
    assert warning(report, "identity_locus_conflict") == 0
    assert warning(report, "position_found_rsid_dropped") == 0
    if expected:
        note = next(w for w in report["report_warnings"] if w["code"] == "listed_rsid_unnamed")
        assert note["message"].startswith(f"{expected} records whose ID column lists rsIDs")
        assert not found(report, "pharmgkb")
        assert all(r[2] == f"{R1};{R2}" for r in records(written) if r[1] == str(pos))
    else:
        assert {r for r, _a, _z in found(report, "pharmgkb")} == {R1}
    result = invoke(["extract", source, "--data-dir", data, "--build", build, "--snps", R1])
    assert result.exit_code == 0, result.output
    assert ("not in file" in result.output) == bool(expected)
    reread = analyze(data, written, tmp_path / "reread.json", build=build)
    assert warning(reread, "listed_rsid_unnamed") == expected
    assert found(reread, "pharmgkb") == found(report, "pharmgkb")


@pytest.mark.parametrize("batch", [1, 5000])
@pytest.mark.parametrize("reverse", [False, True])
def test_split_record_counts_survive_batches_and_a_revisited_locus(
    tmp_path, monkeypatch, batch, reverse
):
    monkeypatch.setattr(_pipeline, "_BATCH_SIZE", batch)
    data = _data(tmp_path / "data", "off")
    pair = _rows(P38, "split")
    if reverse:
        pair.reverse()
    rows = [*pair, (P38 + 300, ".", "C", "T", "0/1"), *pair]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json")
    # each record's list names its ALT; its two rsIDs, unplaced, are unbound once per record
    assert warning(report, "listed_rsid_unnamed") == 0
    assert warning(report, "listed_rsid_unbound") == 8
    assert {r for r, _a, _z in found(report, "pharmgkb")} == {R1}


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("kind", ["one_list", "missing_sibling", "all_missing"])
def test_only_called_listed_records_contribute_to_the_unnamed_count(tmp_path, build, pos, kind):
    data = _data(tmp_path / "data", "off")
    rows = _rows(pos, "split")
    if kind == "one_list":
        rows[1] = (pos, ".", "G", "T", "0/1")
    elif kind == "missing_sibling":
        rows = [(pos, f"{R1};{R2}", "G", "A", "1/1"), (pos, f"{R1};{R2}", "G", "T", "./.")]
    else:
        rows = [(p, rid, ref, alt, "./.") for p, rid, ref, alt, _gt in rows]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json", build=build)
    assert warning(report, "listed_rsid_unnamed") == 0
    assert warning(report, "listed_rsid_unbound") == (0 if kind == "all_missing" else 2)
