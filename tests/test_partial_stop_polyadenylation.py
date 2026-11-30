"""Mitochondrial partial stops are completed with As after the allele is applied."""

from dataclasses import replace
from pathlib import Path

import pytest
from consequence_shape_helpers import Scene

from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

# The final column is the completed new terminal codon, worked from the edit.
# TGA is Trp in table 2; AGA is a stop. No genomic UTR base supplies completion.
CASES = [
    ("TA", 1, "A", "G", "TGA", False),
    ("TA", 1, "A", "C", "TCA", False),
    ("TA", 1, "A", "T", "TTA", False),
    ("TA", 0, "T", "C", "CAA", False),
    ("TA", 1, "A", "", "TAA", True),
    ("TA", 0, "T", "", "AAA", False),
    ("TA", 0, "TA", "", "AAA", False),
    ("TA", 1, "", "A", "TAA", True),
    ("TA", 1, "", "C", "TCA", False),
    ("TA", 0, "TA", "AG", "AGA", True),
    ("TA", 0, "TA", "TG", "TGA", False),
    ("TA", 0, "TA", "CT", "CTA", False),
    ("T", 0, "T", "A", "AAA", False),
    ("T", 0, "T", "G", "GAA", False),
    ("T", 0, "T", "", "AAA", False),
]


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("partial,offset,ref,alt,completed,retained", CASES)
def test_partial_codon_terms_read_the_edited_polyadenylated_codon(
    strand, output, partial, offset, ref, alt, completed, retained
):
    cds = "ATGAAAGCTGGTCAA" + partial
    scene = Scene(
        [(101, "C" * 20 + cds + "GCGCGCGCGC")], [(101, 170)], (121, 120 + len(cds)), strand
    )
    scene.tx = replace(scene.tx, codon_table=2, flags=frozenset({"incomplete_stop"}))
    edited = partial[:offset] + alt + partial[offset + len(ref) :]
    assert (edited + "AAA")[:3] == completed
    assert (completed in {"TAA", "TAG", "AGA", "AGG"}) == retained
    entry = scene.entry(136 + offset, ref, alt)
    expected = "stop_retained_variant" if retained else "stop_lost"
    excluded = "stop_lost" if retained else "stop_retained_variant"
    if output == "caller":
        terms, impact, protein = entry.terms, entry.impact, entry.hgvsp
    elif output == "json":
        result = entry_dict(entry, ("MT", 136 + offset, ref, alt))
        terms, impact, protein = set(result["terms"]), result["impact"], result["hgvsp"]
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        terms, impact, protein = (
            set(result["Consequence"].split("&")),
            result["IMPACT"],
            result["HGVSp"],
        )
    assert {expected, "incomplete_terminal_codon_variant"} <= set(terms)
    assert excluded not in terms
    assert "frameshift_variant" not in terms
    assert "stop_gained" not in terms
    assert impact == ("LOW" if retained else "HIGH")
    assert not protein


def test_polyadenylation_terms_are_documented_as_a_vep_departure():
    text = " ".join(
        (Path(__file__).resolve().parents[1] / "docs" / "formats.md").read_text().split()
    )
    assert "polyadenylation" in text
    assert "stop_retained_variant" in text
    assert "stop_lost" in text
    assert "incomplete_terminal_codon_variant" in text
    assert "TGA" in text and "Trp" in text
