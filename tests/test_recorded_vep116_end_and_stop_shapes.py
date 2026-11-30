"""VEP 116's recorded answers for five shapes, each beside its expectation.

Checked in the caller, the JSON and the CSQ:

- A same-length record padded across a transcript end is named by its trimmed
  change, the name VEP 116 gives the minimal record (CFTR ``AC>CC`` is
  ``c.*1557A>C``, not VEP's ``c.*1557delinsCC``; OR4F29 ``TT>AT`` is
  ``c.1A>T`` beside VEP's terms for the padded allele). A change whose changed
  bases lie outside the transcript gets no HGVSc. The terms are VEP's.
- A duplication whose named span holds the intronic base before an exon
  starting with the stop's last base gets no HGVSc (VEP 116 writes
  ``c.*-1_1428dup``): the stop-exon intronic rule covers every base it spans.
- An in-frame deletion before the protein's last residue keeps VEP's true
  name (TP53 ``p.Asp391_Ser392del``).
- A frameshift upstream of every Sec gets VEP's counted new stop (MSRB1
  ``p.Phe12SerfsTer56``); one downstream of a Sec keeps VEP's ``Ter?``.
- A frameshift-length duplication that rebuilds the stop in place gets VEP's
  ``p.Ter219=`` and, the protein unchanged, the unchanged-stop terms
  (``synonymous_variant`` and ``stop_retained_variant``, LOW), where VEP
  writes ``frameshift_variant`` (HIGH).

Each case is VEP's recorded answer on its public transcript model, with VEP's
own HGVSc and HGVSp kept beside a departure's expectation.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

FAMILIES = (
    "end_padding",
    "stop_split_duplication",
    "c_terminal_deletion",
    "sec_upstream_frameshift",
    "stop_rebuilt_in_place",
)
CASES = [c for f in FAMILIES for c in cases(f)]


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_each_recorded_case_gives_its_expectation(case, output):
    assert_recorded(case, output)


def test_a_padded_record_is_named_as_its_minimal_record_by_vep():
    by_label = {c["label"]: c for c in cases("end_padding")}
    padded = [c for c in by_label.values() if c["shape"] == "A1" and len(c["ref"]) > 1]
    assert len(padded) == 6
    for c in padded:
        gene = c["label"].split()[2]
        (minimal,) = [
            m
            for m in by_label.values()
            if m["shape"] == "A1" and len(m["ref"]) == 1 and m["label"].split()[2] == gene
        ]
        # VEP names the padded record otherwise (a truncated name); its minimal
        # record's name is the change's
        assert c["vep_hgvsc"] != minimal["vep_hgvsc"]
        assert c["expected"]["hgvsc"] == minimal["vep_hgvsc"]


def test_the_departures_record_veps_own_names_beside_them():
    for c in cases("end_padding") + cases("stop_split_duplication"):
        if c["rule"].startswith("departure"):
            assert c["vep_hgvsc"] and c["vep_hgvsc"] != c["expected"]["hgvsc"], c["label"]
    assert all("*-" in c["vep_hgvsc"] for c in cases("stop_split_duplication"))


def test_the_sec_frameshifts_split_at_the_first_sec():
    for c in cases("sec_upstream_frameshift"):
        counted = not c["vep_hgvsp"].endswith("Ter?")
        assert counted == (c["shape"] == "S1u"), c["label"]


def test_the_rebuilt_stops_keep_the_protein():
    assert {c["expected"]["hgvsp"].split(":p.")[1] for c in cases("stop_rebuilt_in_place")} == {
        "Ter219=",
        "Ter241=",
    }
