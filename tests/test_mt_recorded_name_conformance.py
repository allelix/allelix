"""MT protein names require a faithful reference reading before comparison."""

import json
from pathlib import Path

import pytest
from test_mt_start_indels_and_name_paths import MODELS, public_values
from test_partial_stop_crossing_gene_end import model_reference

from allelix.consequence import hgvs
from allelix.consequence.caller import call

CASES = json.loads(
    (Path(__file__).parent / "fixtures/mt_recorded_name_conformance.json").read_text()
)["cases"]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("row", CASES, ids=lambda r: r["symbol"])
def test_a_reference_name_that_is_false_or_absent_is_not_replaced(row, output):
    tx, genome = model_reference(MODELS[row["symbol"]])
    assert tx.transcript == row["transcript"]
    assert genome.sequence("MT", row["pos"], row["pos"] + len(row["ref"]) - 1) == row["ref"]
    (entry,) = call(row["pos"], row["ref"], row["alt"], [tx], genome)
    terms, name = public_values(entry, ("MT", row["pos"], row["ref"], row["alt"]), output)
    assert terms == set(row["terms"])
    assert name == ""


@pytest.mark.parametrize("row", CASES, ids=lambda r: r["symbol"])
def test_the_reference_reading_matches_the_recorded_name_before_the_code_check(row, monkeypatch):
    tx, genome = model_reference(MODELS[row["symbol"]])
    readings = []
    original = hgvs._two_codes

    def capture(table2, vep):
        readings.append((table2, vep))
        return original(table2, vep)

    monkeypatch.setattr(hgvs, "_two_codes", capture)
    call(row["pos"], row["ref"], row["alt"], [tx], genome)
    assert readings
    assert {vep.replace("%3D", "=") for _, vep in readings} == {
        row["vep_hgvsp"].replace("%3D", "=")
    }
