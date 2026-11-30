"""VEP 116's recorded answers for four more shapes, each beside its expectation.

Checked in the caller, the JSON and the CSQ:

- A 4-base insertion inside the stop codon that rebuilds it leaves the protein
  unchanged: the unchanged-stop terms (``synonymous_variant`` and
  ``stop_retained_variant``, LOW) and ``p.Ter65=`` for TMA7, where VEP 116
  writes ``inframe_insertion`` (MODERATE) and ``p.Ter65delinsTer``.
- A frameshift whose first changed residue is the first Sec gets VEP's counted
  new stop (SELENOF ``p.Sec96GlufsTer36``); one starting downstream of it keeps
  VEP's ``Ter?``.
- A padded inversion away from a transcript end keeps VEP's names (HBB
  ``CCTCA>CGAGA`` is ``c.19_21delinsCTC``, its minimal ``CTC>GAG``
  ``c.19_21inv``); one whose padding crosses an end is named by its trimmed
  change (MYOCD ``c.-299_-298inv``, where VEP writes ``c.-299_-298delinsCTT``).
- A one-ALT insertion past a transcript end without a 3' UTR is
  ``downstream_gene_variant`` with no HGVS.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

FAMILIES = (
    "stop_rebuilt_by_insertion",
    "sec_first_residue_frameshift",
    "padded_inversion",
    "past_end_insertion",
)
CASES = [c for f in FAMILIES for c in cases(f)]


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_each_recorded_case_gives_its_expectation(case, output):
    entry = assert_recorded(case, output)
    assert entry.impact == case["expected"]["impact"]


def test_a_stop_rebuilt_by_an_insertion_departs_from_veps_terms_and_name():
    rebuilt = cases("stop_rebuilt_by_insertion")
    assert len(rebuilt) == 3
    for c in rebuilt:
        assert c["vep_impact"] == "MODERATE" and c["vep_hgvsp"].endswith("delinsTer")
        assert c["expected"]["impact"] == "LOW"
        terms = set(c["expected"]["consequence_terms"])
        assert {"synonymous_variant", "stop_retained_variant"} <= terms
        assert "inframe_insertion" not in terms
        assert c["expected"]["hgvsp"] == c["vep_hgvsp"].replace("delinsTer", "=")


def test_the_sec_frameshifts_count_from_the_first_sec_and_not_after_it():
    (first,) = cases("sec_first_residue_frameshift")
    assert first["vep_hgvsp"].endswith(":p.Sec96GlufsTer36")
    assert first["expected"]["hgvsp"] == first["vep_hgvsp"]
    downstream = [c for c in cases("sec_upstream_frameshift") if c["shape"] == "S1d"]
    assert len(downstream) == 5
    for c in downstream:
        assert c["expected"]["hgvsp"].endswith("Ter?")
        assert assert_recorded(c, "caller").hgvsp.endswith("Ter?")


def test_a_padded_inversion_is_named_inv_only_where_its_padding_crosses_an_end():
    by_label = {c["label"]: c for c in cases("padded_inversion")}
    away = by_label["I GRCh38 HBB 11:5227000 CCTCA>CGAGA"]
    assert away["rule"] == "VEP 116" and away["expected"]["hgvsc"].endswith(":c.19_21delinsCTC")
    assert by_label["I GRCh38 HBB 11:5227001 CTC>GAG"]["expected"]["hgvsc"].endswith(":c.19_21inv")
    at_end = [c for c in by_label.values() if c["shape"] == "A1i"]
    assert len(at_end) == 3
    for c in at_end:
        assert c["expected"]["hgvsc"].endswith("inv") and "delins" in c["vep_hgvsc"]
    assert (
        by_label["A1i GRCh38 MYOCD 17:12665889 CAAT>CTTT"]["expected"]["hgvsc"]
        == by_label["I GRCh38 MYOCD 17:12665890 AA>TT"]["vep_hgvsc"]
    )
