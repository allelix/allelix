"""A high-value no-call from split-site half calls says why on the console.

``high_value_no_calls`` gives reason ``split_site_half_call``. The console's
no-call line names it in plain words, as it does every other reason, not by
the raw code.
"""

import pytest
from synthetic_call_fixtures import analyze, write_vcf
from test_split_half_high_value_disclosure import BUILDS, HV, _data, _rows

from allelix.reports.high_value import _REASON_TEXT

TEXT = "written over several records; each allele assessed alone"


def test_the_reason_has_its_own_words():
    assert _REASON_TEXT["split_site_half_call"] == TEXT


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("kind", ["rejected", "agreeing"])
def test_the_console_names_the_reason_in_words(tmp_path, build, kind):
    report, console = analyze(
        _data(tmp_path),
        write_vcf(tmp_path / "split.vcf", build, _rows(kind, HV)),
        tmp_path / "split.json",
        build,
    )
    assert [r["reason"] for r in report["high_value_no_calls"]] == ["split_site_half_call"]
    assert f"{HV} (COMT)" in console and f"[{TEXT}]" in console
    assert "[split_site_half_call]" not in console
