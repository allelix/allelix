"""The docs state that a merged record is decided per ALT, as its split form, and its label."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ADR63 = "docs/adr/0063-identity-contradiction-rejects-a-call.md"

PER_ALT = (
    "A merged record of several ALTs is decided per ALT, as its split form: an ALT whose name "
    "fails is the conflict on its own, counted once in `identity_locus_conflict`, and the "
    "record's other ALT keeps its name and findings; the call is still a two-name call, so "
    "ClinPGx and SNPedia do not read it. A written or listed rsID that names another ALT the "
    "call carries names that ALT only: it is no rejection of the call, and it never saves a "
    "different ALT whose own name fails, which is then the conflict, as in the bcftools and vt "
    "split forms, which copy the ID column to each record. The record's identity decision is "
    "its split form's: each ALT judged as its own one-ALT record with the same ID column, by the "
    "names that form gives it, its dropped names counted as that form counts them; the record's "
    "ALTs keep the names of a record of several ALTs, which can differ from the split form's. A "
    "call that carries no ALT beside "
    "a missing allele (`0/.`, `.|0`) is named, and decided by the identity guard, as the same "
    "record called `0/0`: by the rsID its ID column gives, the first for a list, never by the "
    "chain, so whether it is the conflict, the counters and what extract answers under an rsID "
    "are the 0/0 record's. Its genotype stays a half call (`G/-`) for every reading of the "
    "genotype: the GWAS Catalog, ClinPGx, SNPedia, the reports and `export plink`."
)
LOCUS = (
    "An rsID is foreign to a call only where none of its placements is at the call's locus: one "
    "the table places here on another allele, and at another locus too, is dropped for this ALT "
    "and the call is kept, the drop counted once."
)
OWN_ALT = (
    "In a record of several ALTs a finding takes its own ALT's name, never an rsID that belongs "
    "to another ALT."
)
REPEATED = (
    "A merged record repeated at one position gets the same decision as one alone. Each copy is "
    "counted as its own record in `identity_locus_conflict`, as a repeated record of one ALT is; "
    "a conflict ALT's names are never counted in `position_found_rsid_dropped`, through any copy."
)
DROPPED_WORDING = (
    "The warning also counts the written names dropped because the identity table places them on "
    "another ALT or allele at the same position"
)
GONE = [
    "reads, on every surface, as the same record called",
    "named as that form names it",
    "places them on another record at the same position",
    "A written or listed rsID that names another ALT the call carries survives for the call.",
    "is never the conflict, and extract answers its own written rsID",
    "Where a written rsID names the call and ClinVar's own rsID for its ALT is placed at "
    "another locus, the finding takes the call's name",
    "Where a written rsID names the call and ClinVar's own rsID for the ALT is placed at "
    "another locus, the finding takes the call's name",
]
LABEL = (
    "In a record of several ALTs, a row's own rsID that the identity table places at another "
    "locus never labels its finding."
)
PLINK = (
    "Its `export plink` row codes the record's own alleles, never the pair gnomAD or the table "
    "gives that rsID for the other ALT."
)


def _flat(path):
    return " ".join((ROOT / path).read_text().split())


def test_formats_md_states_the_per_alt_rule_the_label_and_the_plink_coding():
    text = _flat("docs/formats.md")
    for sentence in (PER_ALT, OWN_ALT, LABEL, PLINK, REPEATED, DROPPED_WORDING, LOCUS):
        assert sentence in text, sentence
    for gone in GONE:
        assert gone not in text, gone
    assert (
        "whole-call conflict, as in 2.7.1, at any site and for a record of one real ALT or several"
        not in text
    )
    assert (
        "the call it is on is the whole-call conflict, as in 2.7.1, at any site; in a record of "
        "several ALTs only that ALT is the conflict, as in the record's split form, unless the "
        "first written or listed rsID the identity check does not reject names the call."
    ) in text


def test_adr_0063_states_the_per_alt_rule_and_the_corrected_parenthetical():
    text = _flat(ADR63)
    assert "only the record's own written rsID" not in text
    assert (
        "(the 2026-11-29 amendment below states when another name saves the call: the first "
        "written or listed rsID the identity check does not reject)"
    ) in text
    adr29 = text.split("## Amendment 2.8 (2026-11-29): the conflict belongs to its record", 1)[1]
    assert PER_ALT in adr29 and OWN_ALT in adr29 and LABEL in adr29 and LOCUS in adr29
    for gone in GONE:
        assert gone not in text, gone


def test_the_changelog_states_the_per_alt_rule():
    text = _flat("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    assert (
        PER_ALT in text and LABEL in text and PLINK in text and REPEATED in text and LOCUS in text
    )
    for gone in GONE[:4]:
        assert gone not in text, gone
