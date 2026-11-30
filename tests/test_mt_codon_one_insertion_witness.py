"""An MT insertion that leaves codon 1 a mitochondrial start: VEP 116's answer beside ours.

MT-CO1 ``m.5906G>ATTC``: codon 1 ATG becomes ATA, a start (Met) in the vertebrate
mitochondrial code, followed by an inserted copy of codon 2 (TTC, Phe). VEP 116
names it as this code does, ``c.3delinsATTC`` and ``p.Phe2dup``, MODERATE, but gives
``inframe_insertion`` alone. Allelix adds ``start_retained_variant``, as its
codon-1 rule gives for any change that leaves codon 1 a start of the transcript's
code: a departure from VEP 116's terms that formats.md documents.
"""

import json
from pathlib import Path

import pytest
from test_mt_start_indels_and_name_paths import public_values
from test_partial_stop_crossing_gene_end import model_reference

from allelix.consequence.caller import call

FIXTURES = Path(__file__).parent / "fixtures"
MODELS = json.loads((FIXTURES / "mt_codon_one_start_vep116.json").read_text())["models"]

# VEP 116, GRCh38, one REST reply, its transcript entry as recorded:
# vep.jsonl 6fef777b3640b95282afc13604629cbe41901085cc737207b9ffd8bf034a5a39
# reply c25c9265c366ce1f6f66036fdf48349730ccf61a09d5ebc7137dbfa48b35fe4f
VEP = {
    "transcript_id": "ENST00000361624.2",
    "consequence_terms": ["inframe_insertion"],
    "impact": "MODERATE",
    "hgvsc": "ENST00000361624.2:c.3delinsATTC",
    "hgvsp": "ENSP00000354499.2:p.Phe2dup",
    "codons": "atG/atATTC",
    "amino_acids": "M/MF",
}
SITE = ("MT", 5906, "G", "ATTC")


def _entry():
    tx, genome = model_reference(MODELS[VEP["transcript_id"]])
    assert genome.sequence("MT", 5904, 5909) == "ATGTTC"  # codon 1 ATG, codon 2 TTC (Phe)
    (entry,) = call(SITE[1], SITE[2], SITE[3], [tx], genome)
    return entry


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_the_insertion_keeps_veps_name_and_adds_start_retained(output):
    entry = _entry()
    terms, name = public_values(entry, SITE, output)
    assert terms == {"inframe_insertion", "start_retained_variant"}
    assert terms - {"start_retained_variant"} == set(VEP["consequence_terms"])
    assert entry.impact == VEP["impact"]
    assert entry.hgvsc == VEP["hgvsc"]
    assert name == VEP["hgvsp"]


def test_formats_md_gives_veps_contrast_for_the_insertion():
    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    rule = text.split("- **Codon 1.**", 1)[1][:2500]
    assert (
        "VEP 116 gives an in-frame insertion that leaves codon 1 a start `inframe_insertion` "
        "alone (`p.Phe2dup` for MT-CO1 `m.5906G>ATTC`, ATG to ATA)"
    ) in rule, rule
