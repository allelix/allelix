"""Each merged ALT's HGVS uses its own single-ALT codons and protein terms.

The merged entry keeps its VEP record-level consequence and allele fields.
A sibling ALT must not lend start_lost, or an absent CDS mapping, to the
protein name of an ALT whose single-ALT form has a usable coding effect.
"""

import pytest
from consequence_shape_helpers import MIRROR, PROTEIN, TX, Scene

from allelix.consequence.caller import call_record
from allelix.consequence.codons import complement
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

CASES = {
    "start_padding": (101, "ATGG", "ATG", "G", "c.4del", "p.Ala2LeufsTer?"),
    "utr_padding": (98, "CCCA", "CCC", "G", "c.1del", "p.Met1?"),
    "intron_padding": (106, "TCAAC", "CAAC", "G", "c.6del", "p.Gln3LysfsTer?"),
    "internal_control": (104, "G", "A", "T", "c.4G>A", "p.Ala2Thr"),
}
# These are the merged record's existing VEP fields, not the single-ALT fields.
MERGED_FIELDS = {
    ("start_padding", 1): (
        "ATG",
        {"frameshift_variant", "start_lost", "start_retained_variant"},
    ),
    ("start_padding", -1): ("AT", {"frameshift_variant", "start_retained_variant"}),
    ("utr_padding", 1): ("CCC", {"5_prime_UTR_variant", "start_lost"}),
    ("utr_padding", -1): ("GGG", {"5_prime_UTR_variant", "start_lost"}),
    ("intron_padding", 1): ("CAAC", {"coding_sequence_variant", "splice_region_variant"}),
    ("intron_padding", -1): ("GTTG", {"coding_sequence_variant"}),
    ("internal_control", 1): ("A", {"missense_variant"}),
    ("internal_control", -1): ("T", {"missense_variant"}),
}


def _scene(label, strand):
    if label == "intron_padding":
        return Scene(
            [(101, "ATGGCTCAA"), (121, "GGCACATGCCCCTAA")],
            [(91, 109), (121, 150)],
            (101, 134),
            strand,
        )
    return Scene([(101, "ATGGCTCAAGGCACATGCCCCTAA")], [(91, 150)], (101, 124), strand)


def _hgvs(entry, output, key, allele_number):
    if output == "caller":
        return entry.hgvsc, entry.hgvsp
    if output == "json":
        result = entry_dict(entry, key)
        return result["hgvsc"] or "", result["hgvsp"] or ""
    result = dict(
        zip(CSQ_FIELDS, entry_value(entry, allele_number, AltValues()).split("|"), strict=True)
    )
    assert result["ALLELE_NUM"] == str(allele_number)
    return result["HGVSc"], result["HGVSp"]


@pytest.mark.parametrize("label", CASES)
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("reverse_alts", [False, True])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_each_merged_alt_keeps_its_single_alt_hgvs(label, strand, reverse_alts, output):
    scene = _scene(label, strand)
    pos, ref, alt, sibling, expected_c, expected_p = CASES[label]
    if strand < 0:
        pos = MIRROR - (pos + len(ref) - 1)
        ref, alt, sibling = complement(ref), complement(alt), complement(sibling)
    assert scene.sequence("1", pos, pos + len(ref) - 1) == ref
    (single_entries,) = call_record(pos, ref, [alt], [scene.tx], scene)
    (single,) = single_entries
    alts = [sibling, alt] if reverse_alts else [alt, sibling]
    number = alts.index(alt) + 1
    (merged,) = call_record(pos, ref, alts, [scene.tx], scene)[number - 1]
    expected_allele, expected_terms = MERGED_FIELDS[label, strand]
    assert merged.allele == expected_allele
    assert merged.terms == expected_terms
    key = "1", pos, ref, alt
    expected = f"{TX}:{expected_c}", f"{PROTEIN}:{expected_p}"
    assert _hgvs(single, output, key, 1) == expected
    assert _hgvs(merged, output, key, number) == expected
