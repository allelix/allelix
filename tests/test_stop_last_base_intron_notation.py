"""An intronic base before an exon starting with the stop's last base has no HGVSc.

VEP 116 writes RPAP2's splice acceptor as ``c.*-2A>G``, no HGVS position; it is
kept beside the case as ``vep_hgvsc``.
"""

from pathlib import Path

import pytest
from recorded_consequence_helpers import assert_recorded, cases

RECORDED = [c for c in cases("stop_region") if c["family"] == "stop_anchor"]


@pytest.mark.parametrize("case", RECORDED, ids=lambda c: c["label"])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_intron_before_an_exon_starting_with_the_last_stop_base_has_no_hgvsc(case, output):
    assert_recorded(case, output)


def test_negative_intron_offset_on_the_stop_anchor_is_documented():
    text = " ".join(
        (Path(__file__).resolve().parents[1] / "docs" / "formats.md").read_text().split()
    )
    assert "c.*-" in text
    assert "VEP 116" in text
