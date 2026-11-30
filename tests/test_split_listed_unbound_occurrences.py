"""Listed-name occurrences belong to each original record of a combined call."""

import pytest
from revision_contract_helpers import P37, P38, analyze, vcf, warning
from test_listed_unnamed_input_records import _data, _rows

from allelix.reports import _pipeline


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("batch", [1, 5000])
def test_unbound_occurrences_include_both_records_of_a_split_pair(
    tmp_path, monkeypatch, build, pos, reverse, batch
):
    monkeypatch.setattr(_pipeline, "_BATCH_SIZE", batch)
    data = _data(tmp_path / "data", "off")
    rows = _rows(pos, "split")
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    written = tmp_path / "written.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", written, build=build)
    # each record's list names its own ALT; both rsIDs, unplaced, are unbound on each record
    assert warning(report, "listed_rsid_unbound") == 4
    assert warning(report, "listed_rsid_unnamed") == 0
    reread = analyze(data, written, tmp_path / "reread.json", build=build)
    assert warning(reread, "listed_rsid_unbound") == 4
    assert warning(reread, "listed_rsid_unnamed") == 0
