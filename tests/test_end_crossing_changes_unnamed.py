"""A deletion or delins that crosses a transcript's 5' or 3' end has no HGVSc and no HGVSp.

VEP 116 names such a change by the part of it inside the transcript (HEXA
``c.-42_253+5128delinsG``, GALT ``c.820+50_*586delinsGAATAGACCCCA``): a
truncated name that does not describe the change. Allelix writes no HGVSc and
no HGVSp there, and keeps VEP's terms and impact. A change inside the
transcript, or one that ends on its first or last base, is named as before.
"""

import pytest
from consequence_shape_helpers import Scene

# 5' UTR 101-106, CDS 107-124 (M A K S G *), 3' UTR 125-136; 95-100 and 137-142 outside
_SEQUENCE = "TTTTTT" + "GCCGCC" + "ATGGCTAAATCAGGCTGA" + "GCCGCCGCCGCC" + "TTTTTT"


def _scene(strand, cds=(107, 124), exons=((101, 136),)):
    return Scene([(95, _SEQUENCE)], list(exons), cds, strand)


def _bases(a, b):
    return _SEQUENCE[a - 95 : b - 95 + 1]


CROSSING = [
    # (label, first, last, inserted, VEP's terms, impact)
    ("5' deletion", 98, 103, "", "5_prime_UTR_variant", "MODIFIER"),
    ("5' delins", 98, 103, "A", "5_prime_UTR_variant", "MODIFIER"),
    ("3' deletion", 134, 139, "", "3_prime_UTR_variant", "MODIFIER"),
    ("3' delins", 134, 139, "A", "3_prime_UTR_variant", "MODIFIER"),
]


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    "label, first, last, came, terms, impact", CROSSING, ids=[c[0] for c in CROSSING]
)
def test_a_change_crossing_a_transcript_end_has_no_hgvsc_and_keeps_vep_terms(
    strand, label, first, last, came, terms, impact
):
    entry = _scene(strand).entry(first, _bases(first, last), came)
    assert entry.hgvsc == "" and entry.hgvsp == ""
    assert entry.consequence == terms and entry.impact == impact


@pytest.mark.parametrize("strand", [1, -1])
def test_a_deletion_crossing_into_the_cds_at_the_transcript_start_has_no_hgvsp(strand):
    # the CDS begins on the transcript's first base: the deletion takes part of the start
    # codon; VEP 116's terms there are those of HEXA's canonical transcript
    scene = _scene(strand, cds=(101, 118), exons=((101, 136),))
    entry = scene.entry(98, _bases(98, 103), "")
    assert entry.consequence == "coding_sequence_variant&5_prime_UTR_variant"
    assert entry.hgvsc == "" and entry.hgvsp == ""


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    "first, last, came, name",
    [
        (110, 112, "", "c.4_6del"),  # inside the CDS
        (
            101,
            103,
            "",
            "c.-3_-1del",
        ),  # starts on the transcript's first base (GCC GCC, 3'-shifted)
        (134, 136, "", "c.*10_*12del"),  # ends on its last base
        (134, 136, "A", "c.*10_*12delinsA"),
    ],
)
def test_a_change_inside_the_transcript_keeps_its_name(strand, first, last, came, name):
    entry = _scene(strand).entry(first, _bases(first, last), came)
    assert entry.hgvsc.endswith(":" + name), entry.hgvsc


def test_formats_md_lists_the_end_crossing_names_as_a_departure():
    from pathlib import Path

    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    line = text.split("`c.-49C>A` for HBB `TGTAAG>TTT`", 1)[0].rsplit(
        "Departure from VEP 116:", 1
    )[-1]
    assert "cross a transcript's 5' or 3' end gets no HGVSc and no HGVSp" in line
