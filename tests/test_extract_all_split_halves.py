"""Q6: extract shows the site's half calls together, not an invented genotype."""

import pytest
from split_site_28_helpers import data, extract
from synthetic_call_fixtures import POS, RS, write_vcf

PATHS = [("GRCh37", False), ("GRCh38", False), ("GRCh38", True)]


def _rows(shape):
    values = {
        "two_hets": ("0/1", "0/1", ".", "."),
        "different_ps_halves": ("1|.", ".|1", "10", "11"),
        "mixed_phase": ("1|0", "0/1", "10", "."),
        "rejected": ("0/1", "0/1", ".", "."),
    }
    a, c, ps1, ps2 = values[shape]
    rows = [dict(id=RS, alt="A", gt=a, ps=ps1), dict(id=RS, alt="C", gt=c, ps=ps2)]
    if shape == "rejected":
        rows[1]["ft"] = "LowAD"
    return rows


@pytest.mark.parametrize("build,indexed", PATHS)
@pytest.mark.parametrize("shape", ["two_hets", "different_ps_halves", "mixed_phase", "rejected"])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("auto", [False, True])
def test_extract_lists_all_passing_halves_in_record_order(
    tmp_path, monkeypatch, build, indexed, shape, reverse, auto
):
    root = data(tmp_path / "data", [(RS, "A"), (RS, "C")], genotype="AC")
    rows = _rows(shape)
    if reverse:
        rows.reverse()
    path = write_vcf(tmp_path / "in.vcf", build, rows)
    cells, text = extract(root, path, build, [RS], monkeypatch, indexed=indexed, auto=auto)
    expected = "A/-" if shape == "rejected" else ("C/- + A/-" if reverse else "A/- + C/-")
    assert cells[RS][3] == expected, "One combined row in file order; neither AG nor CG nor AC"
    assert "written over several VCF records that are not one genotype" in text
    assert "each allele is assessed alone" in text
    assert "contradict each other" not in text


@pytest.mark.parametrize("build,indexed", PATHS)
@pytest.mark.parametrize("shape", ["pair", "withheld", "single"])
def test_full_withheld_and_single_record_controls_are_not_combined_half_rows(
    tmp_path, monkeypatch, build, indexed, shape
):
    root = data(tmp_path / "data", [(RS, "A"), (RS, "C")], genotype="AC")
    rows = {
        "pair": [dict(id=RS, alt="A", gt="1/0"), dict(id=RS, alt="C", gt="0/1")],
        "withheld": [dict(id=RS, alt="A", gt="1/1"), dict(id=RS, alt="C", gt="0/1")],
        "single": [dict(id=RS, alt="A", gt="0/1")],
    }[shape]
    cells, text = extract(
        root,
        write_vcf(tmp_path / "in.vcf", build, rows),
        build,
        [RS],
        monkeypatch,
        indexed=indexed,
    )
    assert (
        cells[RS][3]
        in {"pair": {"A/C", "C/A"}, "withheld": {"-/-"}, "single": {"A/G", "G/A"}}[shape]
    )
    assert "each allele is assessed alone" not in text
    assert ("contradict each other" in text) == (shape == "withheld")


@pytest.mark.parametrize("build,indexed", PATHS)
def test_a_full_call_at_the_selected_placement_beats_an_agreeing_half_site(
    tmp_path, monkeypatch, build, indexed
):
    root = data(tmp_path / "data", [(RS, "A"), (RS, "C")], genotype="AC")
    # Full and half records of one ALT are not a split site, preserving the rank contract.
    rows = [dict(id=RS, alt="A", gt="./1"), dict(id=RS, alt="A", gt="1/1")]
    cells, text = extract(
        root,
        write_vcf(tmp_path / "in.vcf", build, rows),
        build,
        [RS],
        monkeypatch,
        indexed=indexed,
    )
    assert cells[RS][3] == "A/A"
    assert "each allele is assessed alone" not in text


@pytest.mark.parametrize("build,indexed", PATHS)
def test_placement_not_file_order_selects_the_site(tmp_path, monkeypatch, build, indexed):
    root = data(tmp_path / "data", [(RS, "A"), (RS, "C")], genotype="AC")
    rows = [dict(id=RS, alt="A", gt="1/1", pos=POS[build] - 20), *_rows("two_hets")]
    cells, _ = extract(
        root,
        write_vcf(tmp_path / "in.vcf", build, rows),
        build,
        [RS],
        monkeypatch,
        indexed=indexed,
    )
    assert cells[RS][2].replace(",", "") == str(POS[build])
    assert cells[RS][3] == "A/- + C/-"
