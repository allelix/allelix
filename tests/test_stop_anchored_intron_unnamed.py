"""An intronic base next to the stop-codon exon has no HGVSc.

VEP 116 numbers an intronic base from the CDS's last base when that base ends
or begins an exon: ``c.*3G>A`` after it, which is also a 3' UTR base's name
(``c.*3A>C``), and ``c.*-2A>G`` before it (RPAP2's splice acceptor). That is
not an HGVS position. Allelix writes no HGVSc there; the terms are VEP's. A 3'
UTR base, and an intronic base beside any other exon end, keep their names.
"""

from pathlib import Path

import pytest
from consequence_shape_helpers import Scene


def _after(strand):
    # exon 1 101-118 holds the whole CDS (M A K S G *), its last base the stop's last;
    # intron 119-200; exon 2 201-215 is 3' UTR
    return Scene(
        [(101, "ATGGCTAAATCAGGCTGA"), (201, "GCCGCCGCCGCCGCC")],
        [(101, 118), (201, 215)],
        (101, 118),
        strand,
    )


def _before(strand):
    # exon 1 101-117, exon 2 201-215; the CDS ends on exon 2's first base, the stop's last
    return Scene(
        [(101, "ATGGCTAAATCAGGCTG"), (201, "AGCCGCCGCCGCCGC")],
        [(101, 117), (201, 215)],
        (101, 201),
        strand,
    )


@pytest.mark.parametrize("strand", [1, -1])
def test_an_intronic_base_after_the_stop_codon_exon_has_no_hgvsc(strand):
    entry = _after(strand).entry(121, "C", "A")  # VEP 116: c.*3C>A
    assert entry.hgvsc == "" and entry.hgvsp == ""
    assert entry.consequence == "splice_donor_region_variant&intron_variant"


@pytest.mark.parametrize("strand", [1, -1])
def test_an_intronic_base_before_an_exon_starting_with_the_stops_last_base_has_no_hgvsc(strand):
    entry = _before(strand).entry(199, "C", "A")  # VEP 116: c.*-2C>A
    assert entry.hgvsc == "" and entry.hgvsp == ""
    assert entry.consequence == "splice_acceptor_variant"


@pytest.mark.parametrize("strand", [1, -1])
def test_a_3_utr_base_after_the_stop_codon_exon_keeps_its_name(strand):
    assert _after(strand).entry(203, "C", "A").hgvsc.endswith(":c.*3C>A")


@pytest.mark.parametrize("strand", [1, -1])
def test_an_intronic_base_beside_another_exon_end_keeps_its_name(strand):
    assert _before(strand).entry(119, "C", "A").hgvsc.endswith(":c.17+2C>A")


def test_formats_md_lists_the_stop_anchored_intron_names_as_a_departure():
    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    line = text.split("(`c.*3G>A`, `c.*-2A>G`)", 1)[0].rsplit("Departure from VEP 116:", 1)[-1]
    assert "intronic base next to the stop-codon exon gets no HGVSc" in line
