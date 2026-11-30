"""An MT insertion is named only where VEP 116's own reading of it gives the same name.

VEP 116 reads a frameshift insertion's protein from its 3'-shifted place. On the minus strand,
a two-base insertion shifted one base carries its bases rotated, as the shift moves them; one
shifted three or more (an odd count) carries VEP's own inserted bases unrotated, so VEP's name
is of another sequence, and the entry has none. The recorded names are VEP 116's replies.
"""

import json
from pathlib import Path

import pytest
from test_mt_start_indels_and_name_paths import public_values
from test_partial_stop_crossing_gene_end import model_reference

from allelix.consequence import hgvs
from allelix.consequence.caller import call

MODELS = json.loads(
    (Path(__file__).parent / "fixtures/mt_start_and_stop_models.json").read_text()
)["models"]
CASES = json.loads(
    (Path(__file__).parent / "fixtures/mt_minus_strand_insertion_names.json").read_text()
)


def _ids(row):
    return f"{row['symbol']}-{row['pos']}{row['ref']}>{row['alt']}"


def _call(row):
    tx, genome = model_reference(MODELS[row["symbol"]])
    assert tx.transcript == row["transcript"]
    assert genome.sequence("MT", row["pos"], row["pos"] + len(row["ref"]) - 1) == row["ref"]
    return call(row["pos"], row["ref"], row["alt"], [tx], genome)


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("row", CASES["unnamed"], ids=_ids)
def test_a_name_vep_reads_from_other_bases_is_not_written(row, output):
    (entry,) = _call(row)
    terms, name = public_values(entry, ("MT", row["pos"], row["ref"], row["alt"]), output)
    assert terms == set(row["terms"])
    assert name == ""


@pytest.mark.parametrize("row", CASES["unnamed"], ids=_ids)
def test_the_vep_reading_is_vep_s_own_name(row, monkeypatch):
    readings = []
    original = hgvs._two_codes

    def capture(table2, vep):
        readings.append(vep)
        return original(table2, vep)

    monkeypatch.setattr(hgvs, "_two_codes", capture)
    _call(row)
    assert {r.replace("%3D", "=") for r in readings} == {row["vep_hgvsp"]}


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("row", CASES["named"], ids=_ids)
def test_a_name_vep_reads_from_the_same_bases_is_kept(row, output):
    (entry,) = _call(row)
    terms, name = public_values(entry, ("MT", row["pos"], row["ref"], row["alt"]), output)
    assert terms == set(row["terms"])
    assert name == row["vep_hgvsp"]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("row", CASES["start_kept_by_the_code"], ids=_ids)
def test_a_name_vep_writes_beside_its_own_start_lost_is_not_written(row, output):
    # VEP 116 reads the insertion as start_lost (``p.Phe2?``); codon 1 stays ATG, a start
    # of the mitochondrial code, so the entry has no start_lost and no name.
    (entry,) = _call(row)
    terms, name = public_values(entry, ("MT", row["pos"], row["ref"], row["alt"]), output)
    assert terms == set(row["terms"])
    assert name == ""


@pytest.mark.parametrize("row", CASES["start_kept_by_the_code"], ids=_ids)
def test_the_vep_reading_beside_its_start_lost_is_vep_s_own_name(row, monkeypatch):
    readings = []
    original = hgvs._two_codes

    def capture(table2, vep):
        readings.append(vep)
        return original(table2, vep)

    monkeypatch.setattr(hgvs, "_two_codes", capture)
    _call(row)
    assert {r.replace("%3D", "=") for r in readings} == {row["vep_hgvsp"]}
