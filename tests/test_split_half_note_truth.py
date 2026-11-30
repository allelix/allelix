"""A two-rsID exact pair must not be described as a non-exact pair by its note."""

import pytest
from split_site_contract_helpers import BUILDS, OTHER, RSID, data_dir, record
from test_split_pair_two_position_rsids import _pair, _two_rsid_data
from test_split_site_two_rsid_warning import _split_message, _surfaces


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("ids", ["written", "position", "mixed"])
@pytest.mark.parametrize("surface", ["terminal", "html"])
def test_two_rsid_pair_half_note_agrees_with_known_genotype_warning(tmp_path, build, ids, surface):
    data = _two_rsid_data(tmp_path / "data")
    names = {"written": (RSID, OTHER), "position": (".", "."), "mixed": (RSID, ".")}[ids]
    report, console, page = _surfaces(tmp_path, data, _pair(names), build, "pair")
    assert not any(w["code"] == "split_site_calls" for w in report["report_warnings"])
    quality = report["input"]["vcf_quality"]
    assert quality["half_calls"] == 0
    assert quality["split_site_half_calls"] == 0
    text = console if surface == "terminal" else page
    assert "split-site half call(s)" not in text, (surface, text)
    assert "not one exact pair" not in text, (
        surface,
        "These records are an exact pair; only their distinct rsIDs split the assessment",
    )


@pytest.mark.parametrize("build", BUILDS)
def test_agreeing_nonpair_retains_its_count_and_source_eligibility_note(tmp_path, build):
    data = data_dir(tmp_path / "data", identity=True, alts="AC")
    report, console, page = _surfaces(
        tmp_path, data, [record("A", "0/1"), record("C", "0/1")], build, "agree"
    )
    assert _split_message(report)["count"] == 2
    assert "cannot be told" in _split_message(report)["message"]
    assert report["input"]["vcf_quality"]["split_site_half_calls"] == 2
    for text in (console, page):
        assert "2 split-site half call(s)" in text
        assert "ClinVar" in text and "GWAS" in text
        assert "ClinPGx" in text and "SNPedia" in text
