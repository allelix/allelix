"""A frameshift whose first changed residue is the stop is named as an extension, on both builds.

VEP 116's GRCh37 service writes the frameshift form for such a change
(``p.Ter199AlafsTer19`` for SDC4 ``c.594_597del``), its new stop counted one
further, where its GRCh38 service writes the extension
(``p.Ter199AlaextTer18``). Allelix writes the extension on both builds, the
form HGVS puts first: the name does not depend on the build.
"""

from pathlib import Path

import pytest
from consequence_shape_helpers import Scene

ROOT = Path(__file__).resolve().parents[1]


def _flat(name):
    return " ".join((ROOT / name).read_text().split())


@pytest.mark.parametrize("strand", [1, -1])
def test_a_frameshift_from_the_stop_is_an_extension(strand):
    # GCG TGA to GC + the UTR's CAAATAA: Ala2 kept, the stop to Lys, a new stop next
    scene = Scene([(101, "ATGGCGTGA" + "CAAATAAGCCGCCGCC")], [(101, 125)], (101, 109), strand)
    entry = scene.entry(106, "GTGA", "")
    assert entry.consequence == "frameshift_variant&stop_lost"
    assert entry.hgvsp.endswith(":p.Ter3LysextTer1")
    assert "fs" not in entry.hgvsp


def test_formats_md_states_the_grch37_name_departure():
    text = _flat("docs/formats.md")
    assert (
        "Departure from VEP 116's GRCh37 service: a frameshift whose first changed residue "
        "is the stop is named as an extension from the stop on both builds "
        "(`p.Ter199AlaextTer18` for SDC4 `c.594_597del`), the form HGVS puts first."
    ) in text
    assert (
        "VEP 116's GRCh37 service writes the frameshift form there, its new stop counted "
        "one further (`p.Ter199AlafsTer19`); its GRCh38 service writes the extension."
    ) in text


def test_changelog_states_the_grch37_name_departure():
    text = _flat("CHANGELOG.md")
    assert (
        "On GRCh37, a frameshift whose first changed residue is the stop is named as an extension"
    ) in text
