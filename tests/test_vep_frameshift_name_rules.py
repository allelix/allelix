"""VEP 116's frameshift name, as hgvs._vep_frameshift reads it.

The rules are VEP's _get_fs_peptides and _stop_loss_extra_AA.
"""

import pytest

from allelix.consequence.hgvs import _vep_frameshift


@pytest.mark.parametrize(
    ("ref_p", "alt_p", "first", "name"),
    [
        # the first difference at residue 1: _stop_loss_extra_AA returns undef, so "?"
        ("MKAG*", "LRTWQ*", 0, "Met1LeufsTer?"),
        # a stop before the edited position is the first one counted: the count is not positive
        ("MKAGQ*", "MK*CLRT", 3, "Gly4CysfsTer?"),
        # no stop in the new frame
        ("MKAGQ*", "MKACLRT", 3, "Gly4CysfsTer?"),
        # an immediate stop
        ("MKAGQ*", "MK*", 2, "Ala3Ter"),
        # counted from the residue before the first difference to the first stop
        ("MKAGQ*", "MKACLR*", 3, "Gly4CysfsTer4"),
        # a reference stop there: an extension, one shorter
        ("MKA*", "MKARLG*", 3, "Ter4ArgextTer3"),
        # both stops at the first difference: synonymous at the stop
        ("MKA*", "MKA*R", 1, "Ter4%3D"),
    ],
)
def test_vep_frameshift_name_edges(ref_p, alt_p, first, name):
    assert _vep_frameshift(ref_p, alt_p, first) == name
