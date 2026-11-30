"""Listed-name placement checks include chromosome and count occurrences per record."""

import pytest

from allelix.models import Variant
from allelix.reports._pipeline import _unbound_listed


class Identity:
    def __init__(self, chrom):
        self.chrom = chrom

    def is_ready(self):
        return True

    def placements(self, names):
        return {name: [(self.chrom, 100, "G", "A", 200, "G", "A")] for name in names}


@pytest.mark.parametrize("build,pos", [("GRCh37", 100), ("GRCh38", 200)])
@pytest.mark.parametrize("placed_chrom", ["1", "2"])
@pytest.mark.parametrize("names", [("rs5",), ("rs5", "rs6")])
def test_listed_name_binding_uses_the_complete_locus(build, pos, placed_chrom, names):
    call = Variant(
        rsid="",
        chromosome="1",
        position=pos,
        allele1="G",
        allele2="A",
        ref="G",
        input_alt="A",
        record_index=0,
    )
    call.listed_rsids = names
    expected = 0 if placed_chrom == "1" else len(names)
    assert _unbound_listed([call, call], Identity(placed_chrom), build) == expected
