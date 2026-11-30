"""An MT in-frame deletion is in the codon-1 class only where it deletes whole codons from codon 1.

The class (``start_lost`` and ``inframe_deletion``, no HGVSp) is a deletion
whose edited CDS is the reference CDS less whole codons from codon 1. A
start-losing deletion that keeps codon 1's first base and joins it to later
bases (``c.2_4del`` where ``c.4`` is not ``c.1``: ATG GCA becomes ACA) is not
in it, and keeps ``p.Met1?`` on the mitochondrial code, as every other
``start_lost`` change does.
"""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest
from consequence_shape_helpers import PROTEIN, Scene
from test_partial_stop_crossing_gene_end import model_reference

from allelix.consequence.caller import call

MODELS = json.loads(
    (Path(__file__).parent / "fixtures/mt_start_and_stop_models.json").read_text()
)["models"]


@pytest.mark.parametrize(
    "symbol,pos,ref,alt",
    [
        ("MT-ND4L", 10470, "ATGC", "A"),  # c.2_4del, codon 1 joined to later bases
        ("MT-CO1", 5904, "ATGTTCG", "A"),  # c.2_7del: ATG TTC GCC -> ACC
    ],
)
def test_a_real_gene_deletion_keeping_part_of_codon_one_keeps_met1(symbol, pos, ref, alt):
    tx, genome = model_reference(MODELS[symbol])
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    assert {"start_lost", "inframe_deletion"} <= set(entry.terms), entry
    assert entry.hgvsp == f"{tx.protein}:p.Met1?", entry


def _scene(cds, strand):
    body = "C" * 20 + cds + "C" * 30
    scene = Scene([(101, body)], [(101, 100 + len(body))], (121, 120 + len(cds)), strand)
    scene.tx = replace(scene.tx, codon_table=2)
    return scene


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    "cds,gone,named",
    [
        ("ATGGCAAAGGCTGGTTAA", "TGG", True),  # c.2_4del, ATG GCA -> ACA: not whole codons
        ("ATGGCAGAGGCTGGTTAA", "TGGCAG", True),  # c.2_7del, ATG GCA GAG -> AAG: not whole
        ("ATGAAAGCTGGTTAA", "TGA", False),  # c.2_4del where c.4 is c.1: codon 1 whole
    ],
)
def test_only_a_whole_codon_deletion_from_codon_one_loses_its_name(strand, cds, gone, named):
    entry = _scene(cds, strand).entry(122, gone, "")
    assert {"start_lost", "inframe_deletion"} <= set(entry.terms), entry
    assert entry.hgvsp == (f"{PROTEIN}:p.Met1?" if named else ""), entry
