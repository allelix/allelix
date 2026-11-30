"""The stop-exon intronic rule reads only the positions a name writes.

An intronic base next to the stop-codon exon has no HGVS position (VEP 116
writes ``c.*3`` after it and ``c.*-2`` before it). A name is withheld when one
of the positions it writes is such a base: a deletion's two ends, a
duplication's two ends, an insertion's two flanks. A deletion from the CDS
across that intron into the 3' UTR exon, or into the intron's far half
(``c.*1-3``), writes two valid positions and keeps VEP 116's name, and so does
a duplication of the stop's last bases inserted after it (``c.16_18dup``),
whose bases come after the stop: its terms are VEP's, LOW. Only the written
ends are read, so a long deletion is named without a walk over each base it
spans.
"""

import pytest
from consequence_shape_helpers import Scene

from allelix.consequence import hgvs


def _after(strand, utr_at=201):
    # exon 1 101-118 holds the whole CDS (M A K S G *), its last base the stop's last;
    # the intron follows; exon 2 (15 bases from utr_at) is 3' UTR
    return Scene(
        [(101, "ATGGCTAAATCAGGCTGA"), (utr_at, "GCCGCCGCCGCCGCC")],
        [(101, 118), (utr_at, utr_at + 14)],
        (101, 118),
        strand,
    )


def _deleted(start, end, utr_at=201):
    return _after(1, utr_at).sequence("1", start, end)


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    ("start", "end", "name"),
    [
        (115, 203, "c.15_*3del"),  # into the 3' UTR exon
        (113, 198, "c.13_*1-3del"),  # into the intron's far half
    ],
)
def test_a_deletion_whose_written_ends_are_hgvs_positions_keeps_its_name(strand, start, end, name):
    entry = _after(strand).entry(start, _deleted(start, end), "")
    assert entry.hgvsc.endswith(":" + name), (entry.consequence, entry.hgvsc)


@pytest.mark.parametrize("strand", [1, -1])
def test_a_deletion_ending_on_the_intronic_base_after_the_stop_has_no_hgvsc(strand):
    entry = _after(strand).entry(113, _deleted(113, 121), "")  # VEP 116: c.13_*3del
    assert entry.hgvsc == "" and entry.hgvsp == ""
    assert entry.terms


@pytest.mark.parametrize("strand", [1, -1])
def test_a_long_deletion_reads_only_its_written_ends(monkeypatch, strand):
    scene = _after(strand, utr_at=901)
    seen = []
    walk = hgvs.intron_offsets

    def counted(t, g):
        seen.append(g)
        return walk(t, g)

    monkeypatch.setattr(hgvs, "intron_offsets", counted)
    entry = scene.entry(113, _deleted(113, 904, utr_at=901), "")
    assert entry.hgvsc.endswith(":c.13_*4del"), entry.hgvsc
    assert len(seen) < 20, len(seen)


@pytest.mark.parametrize("strand", [1, -1])
def test_a_duplication_of_the_stop_codon_exons_last_bases_keeps_its_cds_name(strand):
    # TGA copied after the stop's last base: written c.16_18dup, both ends CDS bases,
    # though the insertion's 3' flank is the intronic base after the stop (VEP 116:
    # DECR2 c.877_879dup)
    entry = _after(strand).entry(119, "", "TGA")
    assert entry.hgvsc.endswith(":c.16_18dup"), (entry.consequence, entry.hgvsc)
    # inserted after the stop, the protein unchanged: VEP 116's terms, LOW
    assert entry.consequence == "splice_region_variant&3_prime_UTR_variant"
    assert entry.impact == "LOW" and entry.hgvsp == ""


@pytest.mark.parametrize("strand", [1, -1])
def test_an_insertion_written_beside_the_intronic_base_after_the_stop_has_no_hgvsc(strand):
    # GTT is no copy of the bases before it: written between c.18 and the intronic
    # base after the stop, which has no HGVS position
    entry = _after(strand).entry(119, "", "GTT")
    assert entry.hgvsc == "" and entry.hgvsp == ""
    assert entry.terms


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("came", ["GGCTGA", "CTGA", "GCTGA"])
def test_a_duplication_that_rebuilds_the_stop_in_place_has_the_unchanged_stop_terms(strand, came):
    # the copied bases end in TGA just before the stop: the protein ends where it did, unchanged,
    # whether the length change is a multiple of three or not
    entry = _after(strand).entry(113 + 6 - len(came), "", came)
    assert entry.hgvsp == "" or entry.hgvsp.endswith(":p.Ter6%3D"), entry.hgvsp
    assert {"synonymous_variant", "stop_retained_variant"} <= entry.terms, entry.consequence
    assert entry.impact == "LOW" and "frameshift_variant" not in entry.terms
