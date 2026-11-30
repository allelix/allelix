"""A nuclear same-length change padded by an unchanged base inside codon 1 keeps VEP 116's answer.

VEP 116 reads the allele as written: CFTR GC>GA and HBB CC>AC change codon 2,
yet VEP calls them ``start_lost`` and ``start_retained_variant`` and names
them ``p.Gln2?`` and ``p.Val2?``. On nuclear transcripts Allelix writes the
same terms and names; only the mitochondrial code reads codon 1 after trimming.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("nuclear_start_padding")


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_padded_codon_one_change_matches_the_recorded_answer(case, output):
    assert_recorded(case, output)
