"""VEP 116's recorded answers for an insertion at a CDS exon edge, on either strand.

Checked in the caller, the JSON and the CSQ:

- An insertion before ``c.1`` where the CDS starts an exon goes in before the
  intact ATG, so the protein is unchanged: VEP's terms, ``5_prime_UTR_variant``
  and ``splice_region_variant`` (LOW), and VEP's HGVSc (SGCG ``c.1dup``). VEP's
  Met1 name (``p.Met1AsnfsTer?``, ``p.Met1dup``) states a change the protein
  does not have, so there is no HGVSp, the documented departure.
- An insertion at an internal CDS exon edge, either side of the intron, keeps
  VEP's answer (SGCG ``p.Asp100ArgfsTer56``, HIGH).
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("start_exon_edge_insertion")


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("reflected", [False, True], ids=["as-recorded", "reflected"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_each_recorded_case_gives_its_expectation(case, output, reflected):
    entry = assert_recorded(case, output, reflected=reflected)
    assert entry.impact == case["expected"]["impact"]


def test_the_start_edge_insertions_are_low_with_no_protein_name():
    start = [c for c in CASES if c["shape"] == "A2s"]
    assert len(start) == 5
    for c in start:
        assert c["expected"]["impact"] == "LOW" and c["expected"]["hgvsp"] == ""
        assert set(c["expected"]["consequence_terms"]) == {
            "5_prime_UTR_variant",
            "splice_region_variant",
        }
        assert c["vep_hgvsp"] == "" or c["vep_hgvsp"].split(":p.")[1].startswith("Met1")


def test_the_internal_edge_controls_are_veps_frameshifts():
    controls = [c for c in CASES if c["shape"] in ("Ce", "Cs")]
    assert len(controls) == 2
    for c in controls:
        assert c["rule"] == "VEP 116" and c["expected"]["impact"] == "HIGH"
        assert c["expected"]["hgvsp"] == c["vep_hgvsp"]
