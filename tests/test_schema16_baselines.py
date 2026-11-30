"""One schema bump for 2.8: accept 1-16, refuse 17 and later."""

import json

import pytest

from allelix.reports.diff import load_previous_report


@pytest.mark.parametrize("version", [str(n) for n in range(1, 17)])
def test_diff_reads_all_supported_versions_through_16(tmp_path, version):
    payload = {"schema_version": version, "annotations": []}
    path = tmp_path / "base.json"
    path.write_text(json.dumps(payload))
    assert load_previous_report(path) == payload


@pytest.mark.parametrize("version", ["17", "99"])
def test_diff_still_refuses_future_schema_versions(tmp_path, version):
    path = tmp_path / "future.json"
    path.write_text(json.dumps({"schema_version": version, "annotations": []}))
    with pytest.raises(ValueError, match="schema version"):
        load_previous_report(path)
