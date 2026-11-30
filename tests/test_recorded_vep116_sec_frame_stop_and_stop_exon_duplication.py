"""VEP 116's recorded answers for two shapes, each its expectation, on either strand.

Checked in the caller, the JSON and the CSQ:

- A frameshift on a selenoprotein transcript counts the new frame's first stop,
  every TGA of the edited sequence read as a stop (GPX3 ``c.199_205del`` is
  ``p.Val67TrpfsTer7``), as for SELENOF ``p.Sec96GlufsTer36``.
- A duplication inserted after the stop's last base, where the stop ends an
  exon, keeps its CDS name (DECR2 ``c.877_879dup``) and VEP's terms: the bases
  come after the stop, so the protein is unchanged (``3_prime_UTR_variant``
  and ``splice_region_variant``, LOW).
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

FAMILIES = ("sec_new_frame_stop", "stop_exon_end_duplication")
CASES = [c for f in FAMILIES for c in cases(f)]


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("reflected", [False, True], ids=["as-recorded", "reflected"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_each_recorded_case_gives_its_expectation(case, output, reflected):
    entry = assert_recorded(case, output, reflected=reflected)
    assert entry.impact == case["expected"]["impact"]


def test_the_duplications_after_the_stop_are_low_with_cds_names():
    dups = cases("stop_exon_end_duplication")
    assert len(dups) == 5
    for c in dups:
        assert c["expected"]["impact"] == "LOW" and c["expected"]["hgvsp"] == ""
        assert set(c["expected"]["consequence_terms"]) == {
            "3_prime_UTR_variant",
            "splice_region_variant",
        }
        assert c["expected"]["hgvsc"].endswith("dup") and ":c.*" not in c["expected"]["hgvsc"]


def test_the_sec_frameshifts_count_the_new_frames_first_stop():
    names = {c["vep_hgvsp"].split(":p.")[1] for c in cases("sec_new_frame_stop")}
    assert names == {"Val67TrpfsTer7", "Tyr627ProfsTer41", "Ala40GlufsTer9"}
