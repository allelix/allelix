"""A 3' UTR base after the stop keeps VEP's name; an intronic one beside the stop has none.

VEP 116 writes both as ``c.*3``: the UTR base's name is kept, the intronic
base's (``c.*3G>A``) is no HGVS position and is not written; VEP's own name is
kept beside it as ``vep_hgvsc``.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases

CASES = cases("stop_anchor")


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("reflected", [False, True], ids=["recorded", "opposite-strand"])
def test_stop_anchor_matches_recorded_answer(case, output, reflected):
    assert_recorded(case, output, reflected)


def test_formats_explains_the_shared_stop_anchor_number():
    from pathlib import Path

    text = (Path(__file__).resolve().parents[1] / "docs" / "formats.md").read_text()
    paragraphs = [" ".join(p.split()) for p in text.split("\n\n")]
    assert any(
        "intronic base" in p
        and "stop-codon exon" in p
        and "CDS end" in p
        and "VEP 116" in p
        and "c.*" in p
        and "3' UTR" in p
        for p in paragraphs
    ), "Explain VEP's equal c.* numbers for an intronic and a UTR base, and why one is not written"
