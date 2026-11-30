"""A same-length record padded across a transcript end takes its trimmed change's name.

Its trimmed change is named, so whether that change is an inversion is read
from the trimmed change too: ``AA>TT`` padded by a base outside the transcript
is ``inv``, the name the record written minimally gets.
"""

import pytest
from consequence_shape_helpers import TX, Scene

from allelix.consequence.caller import call
from allelix.consequence.codons import complement


def _scene(strand):
    # exon 101-140, the CDS 111-128 (M A K S G *); 101-102 (AA) are the first 5' UTR bases
    return Scene([(101, "AAGCCGCCGCATGGCTAAATCAGGCTGA")], [(101, 140)], (111, 128), strand)


def _padded(scene, strand):
    """``CAA>CTT`` over the transcript's first two bases, its padding base outside."""
    if strand > 0:
        start, ref = 100, scene.sequence("1", 100, 102)
        alt = ref[0] + complement(ref[1:])[::-1]
    else:
        start, ref = 898, scene.sequence("1", 898, 900)
        alt = complement(ref[:2])[::-1] + ref[2]
    (entry,) = call(start, ref, alt, [scene.tx], scene)
    return entry


@pytest.mark.parametrize("strand", [1, -1])
def test_a_padded_inversion_over_a_transcript_end_is_named_as_its_minimal_record(strand):
    scene = _scene(strand)
    minimal = scene.entry(101, "AA", "TT")
    assert minimal.hgvsc == f"{TX}:c.-10_-9inv"
    assert _padded(scene, strand).hgvsc == minimal.hgvsc
