"""2.8.0's Known issues list the final round's findings, and ADR-0063 names a conflict by loci.

A written or listed rsID makes the call the whole-call conflict only where it is placed at other
loci alone: one placed here on another allele and elsewhere too is dropped and the call kept.
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ADR63 = "docs/adr/0063-identity-contradiction-rejects-a-call.md"

KNOWN_ISSUES = [
    "A same-length change away from the stop that leaves the protein unchanged as Allelix reads "
    "it, over a selenocysteine codon or at codon 1 of a transcript that does not start with ATG "
    "(the selenoprotein and initial_met transcripts), gets a false `stop_retained_variant`, with "
    "`synonymous_variant` (LOW), beside VEP 116's `p.SecNTer` or `p.Met1?` name, where VEP gives "
    "`stop_gained` or `start_lost` (HIGH).",
    "The split-stop line holds for an insertion that changes the stop; one that rebuilds it is "
    "`stop_retained_variant` (LOW, `p.TerN=`), as is any stop rebuilt in place.",
    "An rsID the identity table places at the call's locus on another allele and at another "
    "locus too is dropped for the call, which is then reported unnamed and read by no source "
    "under that rsID (ClinPGx, extract, the ID and PLINK columns), where 2.7.1 named it; without "
    "the other locus the call keeps the name. Where gnomAD's joined value for the call also lists "
    "an rsID placed only at another locus, the call is the whole-call conflict, and its ClinVar "
    "finding, which 2.7.1 reports, is withheld. Both are counted in `identity_locus_conflict`, "
    "under a warning that gives a placement on another ALT or allele at the same position as the "
    "cause, which it is not there.",
    "A record that is the conflict on its own can still count `listed_rsid_unbound` and "
    "`listed_rsid_unnamed` for its listed rsIDs where a half call of another record shares its "
    "site.",
    "A one-record call with no rsID of its own can count a name found by position as dropped in "
    "`position_found_rsid_dropped` while still giving that name, where the same call beside an "
    "uncalled record counts none.",
]
ADR_LOCI = [
    "A call is the whole-call conflict, as in 2.7.1, where its record's single written rsID is "
    "placed only at other loci; where every rsID of its ID column, written or listed, is "
    "rejected for its ALT and one of them is placed only at other loci,",
]


def _flat(path: str) -> str:
    return " ".join((ROOT / path).read_text().split())


def test_the_known_issues_list_the_final_round_findings():
    text = _flat("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    known = text.split("### Known issues", 1)[1]
    for line in KNOWN_ISSUES:
        assert line in known, line


def test_adr_0063_makes_a_conflict_of_an_rsid_placed_only_at_other_loci():
    text = _flat(ADR63)
    for sentence in ADR_LOCI:
        assert sentence in text, sentence
    assert "single written rsID is placed at another locus;" not in text
