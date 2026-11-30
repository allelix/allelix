"""A real stop beside a selenocysteine codon is a stop, on both strands.

In ``ATG GCT CAG TGA AAG CCC TAA`` (Sec4), ``CAG>TAG`` forms a stop before the
Sec: ``stop_gained`` (HIGH).
"""

from __future__ import annotations

import pytest
from consequence_shape_helpers import Scene
from test_intact_sec_codon_one_and_csq_name_rules import SEC_SCENE


def _scene(strand):
    return Scene([(101, SEC_SCENE)], [(101, 135)], (101, 121), strand, sec=(4,))


@pytest.mark.parametrize("strand", [1, -1])
def test_a_real_stop_outside_sec_is_not_suppressed(strand):
    entry = _scene(strand).entry(107, "CAG", "TAG")
    assert "stop_gained" in entry.terms
    assert entry.impact == "HIGH"
