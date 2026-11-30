"""A mitochondrial start_lost frameshift keeps VEP 116's ``p.Met1?``.

Only two codon-1 classes have no HGVSp on the mitochondrial code: an
in-frame insertion that leaves the old start whole a codon later, and the
deletion of the whole codon 1. One or two bases inserted before MT-ND3's
start (``m.10059A>AA``, ``AAA``, ``ACA``, ``AGA``) shift the frame: VEP 116
gives ``frameshift_variant``, ``start_lost`` and ``start_retained_variant``
with ``ENSP00000355206.2:p.Met1?`` on ENST00000361227.2 for each, and so
does Allelix. The two classes keep no name.
"""

from __future__ import annotations

import pytest
from test_intact_sec_codon_one_and_csq_name_rules import _mt_entry


@pytest.mark.parametrize("alt", ["AA", "AAA", "ACA", "AGA"])
def test_standard_mt_start_lost_frameshifts_keep_met1(alt):
    entry = _mt_entry("MT-ND3", 10059, "A", alt)
    assert {"frameshift_variant", "start_lost", "start_retained_variant"} <= entry.terms
    assert entry.hgvsp == "ENSP00000355206.2:p.Met1?", entry


@pytest.mark.parametrize(
    "symbol,pos,ref,alt",
    [
        ("MT-ND2", 4470, "A", "AAAA"),  # a codon inserted before the start, kept whole
        ("MT-ATP6", 8526, "AATG", "A"),  # the whole codon 1 deleted
        ("MT-ATP6", 8527, "ATGA", "A"),  # the same deletion, one base to the right
    ],
)
def test_the_two_codon_one_classes_still_have_no_name(symbol, pos, ref, alt):
    entry = _mt_entry(symbol, pos, ref, alt)
    assert "start_lost" in entry.terms
    assert "frameshift_variant" not in entry.terms
    assert entry.hgvsp == "", entry
