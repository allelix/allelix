"""Stop-region substitutions name changed residues and anchor extensions on the stop."""

import pytest
from consequence_shape_helpers import PROTEIN, Scene
from recorded_consequence_helpers import assert_recorded, cases

from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

RECORDED = [c for c in cases("stop_region") if c["family"] == "stop_mnv"]


@pytest.mark.parametrize("case", RECORDED, ids=lambda c: c["label"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_stop_region_mnv_has_its_recorded_vep_protein_name(case, output):
    assert_recorded(case, output)


def _protein(entry, output):
    if output == "json":
        return entry_dict(entry, ("1", 121, "A", "T"))["hgvsp"] or ""
    if output == "csq":
        return dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))[
            "HGVSp"
        ]
    return entry.hgvsp


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("prefix", [0, 3])
@pytest.mark.parametrize("shape", ["sense_changed", "sense_unchanged", "stop_only"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_the_preceding_sense_codon_is_never_named_as_ter(strand, prefix, shape, output):
    last = prefix + 2
    stop = last + 1
    before = "ATG" + "GCA" * prefix
    if shape == "sense_changed":
        cds = before + "CACTAA"
        utr = "CAAGCTGCTTAA"
        offset, ref, alt = len(before) + 2, "CT", "GC"
        expected = f"p.His{last}_Ter{stop}delinsGlnGln"
    elif shape == "sense_unchanged":
        cds = before + "CTTTAG"
        utr = "AGAGCAGCATAA"
        offset, ref, alt = len(before) + 2, "TT", "AA"
        expected = f"p.Ter{stop}LysextTer4"
    else:
        cds = before + "CACTAA"
        utr = "AGAGCAGCATAA"
        offset, ref, alt = len(before) + 3, "T", "C"
        expected = f"p.Ter{stop}GlnextTer4"
    scene = Scene([(101, "C" * 20 + cds + utr)], [(101, 200)], (121, 120 + len(cds)), strand)
    entry = scene.entry(121 + offset, ref, alt)
    assert "stop_lost" in entry.terms
    assert _protein(entry, output) == f"{PROTEIN}:{expected}"
