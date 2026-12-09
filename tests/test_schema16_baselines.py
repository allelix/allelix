"""Accept schema versions 1-19 and refuse 20 and later."""

import json

import pytest

from allelix.reports.diff import load_previous_report


@pytest.mark.parametrize("version", [str(n) for n in range(1, 20)])
def test_diff_reads_all_supported_versions_through_18(tmp_path, version):
    payload: dict[str, object] = {"schema_version": version, "annotations": []}
    if int(version) >= 19:
        payload["filters"] = {"only": None}
        payload["sources"] = []
    path = tmp_path / "base.json"
    path.write_text(json.dumps(payload))
    assert load_previous_report(path) == payload


@pytest.mark.parametrize("version", ["20", "99"])
def test_diff_still_refuses_future_schema_versions(tmp_path, version):
    path = tmp_path / "future.json"
    path.write_text(json.dumps({"schema_version": version, "annotations": []}))
    with pytest.raises(ValueError, match="schema version"):
        load_previous_report(path)
