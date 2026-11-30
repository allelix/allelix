"""A merged ALT inserted past a transcript end that has no 3' UTR keeps the unchanged-stop terms.

In a merged record VEP's allele is not minimised. Trimmed, ``GT>GCGGGT`` beside
``GT>GC`` is an insertion past the transcript's 3' end, but VEP's allele,
``T>CGGGT`` on the stop's last base (codons ``tgA/tgACCCG``), keeps the stop
and the protein. Its terms are ``stop_retained_variant`` and
``synonymous_variant``, impact LOW, in either ALT order; the change outside
the transcript has no HGVSc and no HGVSp.
"""

import pytest
from consequence_shape_helpers import Scene

from allelix.consequence.caller import call_record
from allelix.consequence.codons import translate

CDS = "ATGGCTAAATCAGGCTGA"


def _protein(mrna):
    """The protein ``mrna`` translates to, up to its first stop."""
    whole = translate(mrna[: len(mrna) // 3 * 3])
    assert whole is not None
    return whole.split("*", 1)[0]


def _scene():
    # exon and CDS 101-118 (M A K S G *) on the minus strand: genomic 882-899, the stop's
    # last base at 882, 881 outside the transcript
    return Scene([(101, CDS)], [(101, 118)], (101, 118), -1)


@pytest.mark.parametrize("alts", [("GC", "GCGGGT"), ("GCGGGT", "GC")])
def test_a_merged_alt_inserted_past_the_end_keeps_the_unchanged_stop_terms(alts):
    scene = _scene()
    assert scene.sequence("1", 881, 882) == "GT"
    per_alt = call_record(881, "GT", list(alts), [scene.tx], scene)
    (entry,) = per_alt[alts.index("GCGGGT")]
    assert entry.codons == "tgA/tgACCCG", entry.codons
    # VEP's allele keeps the stop and the protein: the bases come after the stop's last
    assert _protein(CDS + "CCCG") == _protein(CDS) == "MAKSG"
    assert entry.consequence == "stop_retained_variant&synonymous_variant", entry.consequence
    assert entry.impact == "LOW"
    assert entry.hgvsc == "" and entry.hgvsp == ""
