"""Recorded MT transcript HGVS is preserved; partial-stop terms use polyadenylation."""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

# Stored VEP replies stay unchanged. Changes within the partial codon follow
# edited-CDS completion. Insertions just before it leave its bases intact:
# terms remain frameshift, without the partial-codon marker. The two coding
# tables disagree on the new residue (Met/Ile), so no protein name is written.
BOUNDARY_INSERTIONS = {
    "MT-ND1-4260-insertion",
    "MT-ND2-5510-insertion",
    "MT-CO3-9989-insertion",
    "MT-ND3-10403-insertion",
    "MT-ND4-12136-insertion",
    "MT-CYB-15886-insertion",
}
RETAINED = {"MT-ND1-4261-insertion", "MT-ND1-4261-deletion"}
CASES = [
    {
        **case,
        "expected": {
            **case["expected"],
            "hgvsp": "",
            "consequence_terms": ["frameshift_variant"]
            if case["label"] in BOUNDARY_INSERTIONS
            else [
                "incomplete_terminal_codon_variant",
                "stop_retained_variant" if case["label"] in RETAINED else "stop_lost",
            ],
        },
    }
    for case in cases("mt_partial_stop")
]

# The same public ND1 reference model pins the revised stop-loss example:
# its terminal TA becomes TG; polyadenylation makes TGA, mitochondrial Trp.
nd1 = next(c for c in cases("mt_partial_stop") if c["label"] == "MT-ND1-4261-deletion")
CASES.append(
    {
        **nd1,
        "label": "MT-ND1-4262-substitution",
        "pos": 4262,
        "ref": "A",
        "alt": "G",
        "expected": {
            "consequence_terms": ["stop_lost", "incomplete_terminal_codon_variant"],
            "hgvsc": "ENST00000361390.2:c.956A>G",
            "hgvsp": "",
        },
    }
)


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_partial_stop_preserves_recorded_hgvsc_with_completed_codon_terms(case, output):
    assert_recorded(case, output)
