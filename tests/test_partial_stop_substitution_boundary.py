"""Whole-codon substitutions keep protein names; partial-codon substitutions do not."""

import pytest
from consequence_shape_helpers import PROTEIN
from test_cds_start_and_partial_stop_departures import _scene

from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize(
    "pos,ref,alt,terms,hgvsc,protein",
    [
        (135, "A", "G", {"synonymous_variant"}, "c.15A>G", "p.Gln5="),
        (133, "C", "T", {"stop_gained"}, "c.13C>T", "p.Gln5Ter"),
        (133, "CAA", "GCT", {"missense_variant"}, "c.13_15delinsGCT", "p.Gln5Ala"),
        (
            136,
            "T",
            "C",
            {"incomplete_terminal_codon_variant", "stop_lost"},
            "c.16T>C",
            "",
        ),
    ],
)
def test_substitutions_on_either_side_of_the_partial_stop_boundary(
    strand, output, pos, ref, alt, terms, hgvsc, protein
):
    scene = _scene(strand, True)
    entry = scene.entry(pos, ref, alt)
    assert entry.terms == frozenset(terms)
    assert entry.hgvsc.endswith(hgvsc)
    expected = f"{PROTEIN}:{protein}" if protein else ""
    if output == "caller":
        assert entry.hgvsp.replace("%3D", "=") == expected
    elif output == "json":
        result = entry_dict(entry, ("1", pos, ref, alt))
        assert result["hgvsp"] == (expected or None)
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        assert result["HGVSp"] == expected.replace("=", "%3D")
