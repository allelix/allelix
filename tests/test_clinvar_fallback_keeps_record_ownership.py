"""A ClinVar row may fall back within its call, never to a sibling's name.

Synthetic pins: a ClinVar row's name falls back to another spelling of the
allele on the call's own record, never to a sibling record's name for the
same ALT, and an exact own name or the row's own rsID still wins.
"""

import pytest

from allelix.annotators.clinvar import _chain_row_name
from allelix.annotators.naming_chain import Named
from allelix.models import Variant

OWN = "rs880293101"
SIBLING = "rs880293102"
ROW = "rs880293103"


def call(rsid=OWN):
    return Variant(rsid, "1", 100, "G", "G", ref="GAA", input_alt="G", record_index=0)


@pytest.mark.parametrize("own_name", [OWN, ""])
@pytest.mark.parametrize("row_name", [ROW, ""])
def test_a_missing_own_entry_never_borrows_the_siblings_label(own_name, row_name):
    variant = call(own_name)
    variant.naming = {(1, "G"): Named(SIBLING, "identity")}
    assert _chain_row_name(variant, "G", row_name, frozenset()) == (row_name or own_name)


@pytest.mark.parametrize("sibling_first", [False, True])
def test_an_unpadded_row_can_use_its_own_records_name(sibling_first):
    variant = call("")
    # The call carries this record's ALT in a padded frame; the row uses G.
    variant.allele_records = (("GC", 7),)
    entries = [((7, "G"), Named(OWN, "identity")), ((1, "G"), Named(SIBLING, "identity"))]
    variant.naming = dict(entries[::-1] if sibling_first else entries)
    assert _chain_row_name(variant, "G", "", frozenset()) == OWN


def test_an_exact_own_entry_keeps_its_label_beside_the_sibling():
    variant = call()
    variant.naming = {(1, "G"): Named(SIBLING, "identity"), (0, "G"): Named(OWN, "identity")}
    assert _chain_row_name(variant, "G", "", frozenset()) == OWN


def test_a_clinvar_rows_own_label_still_survives():
    variant = call()
    variant.naming = {
        (1, "G"): Named(SIBLING, "identity"),
        (0, "G"): Named(OWN, "identity", clinvar=(ROW,), several=True),
    }
    assert _chain_row_name(variant, "G", ROW, frozenset({ROW})) == ROW
