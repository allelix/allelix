"""A same-length change over several codons is named as VEP 116 writes it, on every transcript.

VEP 116's protein format (``_get_hgvs_protein_format``) ends an inserted peptide at its first
stop (``p.Trp113_Thr114delinsTer``, not ``...delinsTerPro``) and writes a synonymous change
over several codons with every reference residue before ``=`` (``p.PheSer457=``). On the
mitochondrial code an insertion VEP's 3' shift moves into a partial stop codon is not read:
VEP names some such insertions and not others, so the entry has no name. The recorded names
are VEP 116's replies.
"""

import json
from pathlib import Path

import pytest
from test_mt_start_indels_and_name_paths import public_values
from test_partial_stop_crossing_gene_end import model_reference
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence import hgvs
from allelix.consequence.caller import call
from allelix.consequence.model import Exon, Transcript

FIXTURES = Path(__file__).parent / "fixtures"
MT_MODELS = {
    m["model"]["transcript"]: m
    for m in json.loads((FIXTURES / "mt_partial_stop_vep116.json").read_text())["models"].values()
}
MT = json.loads((FIXTURES / "mt_same_length_names.json").read_text())
NUCLEAR = json.loads((FIXTURES / "nuclear_same_length_names.json").read_text())


def _ids(row):
    return f"{row.get('symbol', row['transcript'])}-{row['pos']}{row['ref']}>{row['alt']}"


def _nuclear_reference(row):
    item = NUCLEAR["models"][row["transcript"]]
    model = dict(item["model"])
    model["exons"] = tuple(Exon(**e) for e in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    return Transcript(**model), Genome(row["chrom"], item["windows"])


def _call(row, nuclear=False):
    if nuclear:
        tx, genome = _nuclear_reference(row)
    else:
        tx, genome = model_reference(MT_MODELS[row["transcript"]])
    chrom = row["chrom"] if nuclear else "MT"
    assert genome.sequence(chrom, row["pos"], row["pos"] + len(row["ref"]) - 1) == row["ref"]
    (entry,) = call(row["pos"], row["ref"], row["alt"], [tx], genome)
    return entry, (chrom, row["pos"], row["ref"], row["alt"])


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("row", MT["vep_name"] + MT["kept"], ids=_ids)
def test_a_mitochondrial_same_length_change_takes_vep_s_name(row, output):
    entry, key = _call(row)
    terms, name = public_values(entry, key, output)
    assert terms == set(row["terms"])
    assert name == row["vep_hgvsp"]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("row", MT["unmodelled"] + MT["suppressed"], ids=_ids)
def test_an_insertion_shifted_into_a_partial_stop_has_no_name(row, output):
    entry, key = _call(row)
    terms, name = public_values(entry, key, output)
    assert terms == set(row["terms"])
    assert name == ""


@pytest.mark.parametrize("row", MT["unmodelled"] + MT["suppressed"], ids=_ids)
def test_the_reading_of_an_insertion_shifted_into_a_partial_stop_is_unread(row, monkeypatch):
    readings = []
    original = hgvs._two_codes

    def capture(table2, vep):
        readings.append(vep)
        return original(table2, vep)

    monkeypatch.setattr(hgvs, "_two_codes", capture)
    _call(row)
    # where a reading runs, it is the not-modelled marker (or none): never a name
    assert set(readings) <= {hgvs._UNREAD, ""}
    assert hgvs._UNREAD in readings or not any(readings)


NUCLEAR_ROWS = [dict(r, kind=k) for k, rs in sorted(NUCLEAR["rows"].items()) for r in rs]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("row", NUCLEAR_ROWS, ids=_ids)
def test_a_nuclear_same_length_change_takes_vep_s_name(row, output):
    entry, key = _call(row, nuclear=True)
    terms, name = public_values(entry, key, output)
    assert terms == set(row["terms"])
    assert name == row["vep_hgvsp"]
