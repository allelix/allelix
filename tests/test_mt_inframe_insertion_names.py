"""An MT in-frame insertion is named only where VEP 116's own reading of it gives the same name.

VEP 116 names an insertion from its codon peptides in the mitochondrial code, moves it 3'
along the peptide and calls it a duplication only where the residues before it, read by the
standard code, repeat it. Where VEP writes another form (an insertion of a Met read as Ile by
the standard code, or one at the last whole residue of a partial-stop gene), its name is not
the table-2 one and the entry has none. The recorded names are VEP 116's replies.
"""

import json
from pathlib import Path

import pytest
from test_mt_start_indels_and_name_paths import public_values
from test_partial_stop_crossing_gene_end import model_reference

from allelix.consequence import hgvs
from allelix.consequence.caller import call

FIXTURES = Path(__file__).parent / "fixtures"
MODELS = {
    m["model"]["transcript"]: m
    for f in ("mt_partial_stop_vep116.json", "mt_start_and_stop_models.json")
    for m in json.loads((FIXTURES / f).read_text())["models"].values()
}
CASES = json.loads((FIXTURES / "mt_inframe_insertion_names.json").read_text())


def _ids(row):
    return f"{row['symbol']}-{row['pos']}{row['ref']}>{row['alt']}"


def _call(row):
    tx, genome = model_reference(MODELS[row["transcript"]])
    assert genome.sequence("MT", row["pos"], row["pos"] + len(row["ref"]) - 1) == row["ref"]
    return call(row["pos"], row["ref"], row["alt"], [tx], genome)


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("row", CASES["unnamed"], ids=_ids)
def test_an_insertion_vep_names_in_another_form_has_no_name(row, output):
    (entry,) = _call(row)
    terms, name = public_values(entry, ("MT", row["pos"], row["ref"], row["alt"]), output)
    assert terms == set(row["terms"])
    assert name == ""


@pytest.mark.parametrize("row", CASES["unnamed"], ids=_ids)
def test_the_vep_reading_of_an_insertion_is_vep_s_own_name(row, monkeypatch):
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
def test_an_in_frame_name_vep_gives_is_kept(row, output):
    (entry,) = _call(row)
    terms, name = public_values(entry, ("MT", row["pos"], row["ref"], row["alt"]), output)
    assert terms == set(row["terms"])
    assert name == row["vep_hgvsp"]
