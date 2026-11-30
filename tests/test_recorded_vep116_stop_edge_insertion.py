"""VEP 116's recorded answers for insertions at the stop, each beside its expectation.

Checked in the caller, the JSON and the CSQ:

- An insertion inside a stop codon split across an intron changes the stop,
  and the protein runs on: VEP's ``stop_lost`` and ``splice_region_variant``
  (HIGH), with no ``frameshift_variant`` (ADAM7 ``c.2264+1dup``). VEP's name
  is kept where it is true and withheld where it misstates the protein:
  NUDT10 ``c.494_494+1insC`` has no HGVSp, where VEP writes
  ``p.Ter165delinsTyrTer`` though the protein runs on to a stop at 194.
- A duplication of or just before the stop that rebuilds it in place leaves
  the protein unchanged: the unchanged-stop terms, ``synonymous_variant`` and
  ``stop_retained_variant`` (LOW), and ``p.Ter995=`` for ATP2A1
  ``c.2981_2983dup``, where VEP 116 writes ``inframe_insertion`` (MODERATE)
  and ``p.Ter995delinsTer``.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("stop_edge_insertion")


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("reflected", [False, True], ids=["as-recorded", "reflected"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_each_recorded_case_gives_its_expectation(case, output, reflected):
    entry = assert_recorded(case, output, reflected=reflected)
    assert entry.impact == case["expected"]["impact"]


def test_a_split_stop_insertion_keeps_veps_stop_lost():
    split = [c for c in CASES if c["shape"] == "A2t"]
    assert len(split) == 3
    for c in split:
        assert set(c["expected"]["consequence_terms"]) == {"stop_lost", "splice_region_variant"}
        assert c["vep_impact"] == c["expected"]["impact"] == "HIGH"
    (nudt10,) = [c for c in split if "NUDT10" in c["label"]]
    assert nudt10["vep_hgvsp"].endswith("p.Ter165delinsTyrTer")
    assert nudt10["expected"]["hgvsp"] == ""


def test_a_rebuilt_stop_has_the_unchanged_stop_terms():
    rebuilt = [c for c in CASES if c["shape"] == "S3i"]
    assert len(rebuilt) == 3
    for c in rebuilt:
        assert c["vep_impact"] == "MODERATE" and c["expected"]["impact"] == "LOW"
        terms = set(c["expected"]["consequence_terms"])
        assert {"synonymous_variant", "stop_retained_variant"} <= terms
        assert "inframe_insertion" not in terms
