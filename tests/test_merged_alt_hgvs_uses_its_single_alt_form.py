"""A merged record's ALT has the HGVS it has written alone, past-the-end rule included.

VEP 116 does not minimise a record with several ALTs, so a merged ALT is a
delins to it; written alone the same ALT is a deletion whose genomic 3' shift
passes the transcript's end, and VEP writes no HGVSc (HG002 2:9489725
CAAAAA>CA,C on ENST00000497473.6). Allelix gives each ALT its single-ALT
HGVS, so the merged ALT has none either.
"""

import pytest
from consequence_shape_helpers import Scene

from allelix.consequence.caller import call_record


def test_a_merged_alt_whose_alone_form_shifts_past_the_end_has_no_hgvsc():
    scene = Scene([(101, "ATGGCTCAAGGCCCCTAA"), (134, "GAAAAAAAA")], [(101, 140)], (101, 118), 1)
    ref = scene.sequence("1", 134, 139)
    assert ref == "GAAAAA"
    (alone,) = call_record(134, ref, ["GA"], [scene.tx], scene)
    merged, _ = call_record(134, ref, ["GA", "G"], [scene.tx], scene)
    assert alone[0].hgvsc == ""
    assert merged[0].hgvsc == alone[0].hgvsc


CDS = "ATGGCTCAAGGCACATGCCCCTAA"


@pytest.mark.parametrize("order", ["first", "second"])
@pytest.mark.parametrize(
    "start,ref,alt,other",
    [
        (103, "GG", "G", "A"),  # ATGG>ATG: a frameshift alone, beside a start-codon SNV
        (98, "CCCA", "CCC", "CCCAA"),  # a deletion over the CDS start, beside an insertion
    ],
)
def test_a_merged_alt_has_the_hgvsp_it_has_alone(order, start, ref, alt, other):
    scene = Scene([(91, "CCCCCCCCCC" + CDS + "CCCCC")], [(91, 140)], (101, 124), 1)
    assert scene.sequence("1", start, start + len(ref) - 1) == ref
    (alone,) = call_record(start, ref, [alt], [scene.tx], scene)
    alts = [alt, other] if order == "first" else [other, alt]
    merged = call_record(start, ref, alts, [scene.tx], scene)[alts.index(alt)]
    assert alone[0].hgvsp
    assert (merged[0].hgvsc, merged[0].hgvsp) == (alone[0].hgvsc, alone[0].hgvsp)
