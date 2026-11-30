"""A frameshift on a selenoprotein transcript counts its new stop as VEP 116 does.

VEP 116 reads every TGA of the edited sequence as a stop. Where a shifted frame
puts a TGA on the codon number of a Sec, that TGA is the new frame's stop, not
a Sec: the Sec codon itself has moved with the shift (GPX3 ``c.199_205del`` is
``p.Val67TrpfsTer7``). A Sec before the change stays Sec, so the first changed
residue is unchanged.
"""

import pytest
from consequence_shape_helpers import TX, Scene

# M A K S G U A L T G K G *: codon 6 is a Sec (TGA); codons 8 and 9 (CTG ACC) hold a TGA
# one frame over
CDS = "ATGGCTAAATCAGGCTGAGCCCTGACCGGTAAAGGCTAA"


def _scene(strand, sec=(6,)):
    return Scene([(101, CDS + "GCCGCCGCCGCC")], [(101, 151)], (101, 139), strand, sec=sec)


@pytest.mark.parametrize("strand", [1, -1])
def test_a_shifted_tga_on_a_sec_codon_number_is_the_new_stop(strand):
    # c.4_10del: the new frame reads Gln Ala Glu Pro, then TGA at codon 6
    entry = _scene(strand).entry(104, "GCTAAAT", "")
    assert entry.consequence == "frameshift_variant"
    assert entry.hgvsc == f"{TX}:c.4_10del"
    assert entry.hgvsp == "ENSP00000889001.1:p.Ala2GlnfsTer5"


@pytest.mark.parametrize("strand", [1, -1])
def test_the_count_is_the_same_as_on_a_transcript_without_sec(strand):
    with_sec = _scene(strand).entry(104, "GCTAAAT", "")
    without = _scene(strand, sec=()).entry(104, "GCTAAAT", "")
    assert with_sec.hgvsp == without.hgvsp
