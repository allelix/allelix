"""The docs state the identity and record-group rules as the code applies them."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ADR62 = "docs/adr/0062-findings-keep-their-record.md"
ADR63 = "docs/adr/0063-identity-contradiction-rejects-a-call.md"

FORMATS = [
    "The record's written or listed rsIDs name the call by the first that the identity check "
    "does not reject; where none is left and one of them is placed only at other loci, the call "
    "is the whole-call conflict, as in 2.7.1, even where the identity table places another "
    "rsID on its ALT.",
    "ClinVar's own rsID that the identity table places at another locus names nothing, judged "
    "by that placement whichever source carried it first: the call it is on is the whole-call "
    "conflict, as in 2.7.1, at any site; in a record of several ALTs only that ALT is the "
    "conflict, as in the record's split form, unless the first written or listed rsID the "
    "identity check does not reject names the call.",
    "Where ClinVar's own rsID is itself one of the record's rejected written or listed rsIDs, "
    "the call is the conflict all the same, and the identity table's placement of another "
    "rsID on the ALT does not save it.",
    "A name recovered by position (gnomAD's exact row) that the table places at another locus "
    "names nothing either, and makes the call the whole-call conflict only where no other name "
    "names it: a written or listed rsID the check does not reject, the table's placement on "
    "the ALT, or ClinVar's own rsID it does not reject.",
    "A whole-call conflict is counted once in `identity_locus_conflict`, names nothing on any "
    "surface, CSQ included, and counts no dropped or listed name.",
    "At a split site the conflict belongs to its record: in an exact pair the other record "
    "keeps its own call and findings, and the site is still a two-name site, so ClinPGx and "
    "SNPedia do not read it.",
    "ClinVar's own rsID placed only on another ALT at the same position still names its ALT, "
    "on every surface and in the ID column; only its position-found binding is dropped, "
    "counted once in `position_found_rsid_dropped`, alone as beside a record of that ALT "
    "(ADR-0063).",
    "Where a written rsID names the call of a record of one real ALT and ClinVar's own rsID "
    "for its ALT is placed at another locus, the finding takes the call's name, as 2.7.1 labels "
    "it, and ClinVar's binding is counted as dropped.",
    "Records are decided in groups that change overlapping bases: each group by the rules "
    "below, and a group that overlaps no other is read on its own, so a split `1/2` SNV site "
    "beside a deletion of the next base reads as its merged form.",
    "A record that does not pass, or calls no ALT, and overlaps a passing ALT-carrying record "
    "keeps that group under the rules below: a heterozygote beside a filtered or missing "
    "record of another ALT stays a half call, whatever a disjoint record beside them holds.",
]
RETIRED = [
    "unless the record's own written rsID names the call",
    "Neither a listed rsID left after a rejected one nor the identity table's placement",
    "where another name names the call, the ClinVar row keeps its own rsID as its label",
    "is read unnamed, with no identity conflict",
    "otherwise the rules below decide the whole site",
]


def _flat(path):
    return " ".join((ROOT / path).read_text().split())


def test_formats_md_states_the_identity_and_group_rules():
    text = _flat("docs/formats.md")
    for sentence in FORMATS:
        assert sentence in text, sentence
    for gone in RETIRED:
        assert gone not in text, gone


def test_adr_0063_records_the_conflict_rule_and_retires_the_label_clause():
    text = _flat(ADR63)
    assert "## Amendment 2.8 (2026-11-29): the conflict belongs to its record" in text
    assert (
        "unless the first written or listed rsID the identity check does not reject names the "
        "call: ClinVar's own rsID that is one of the record's rejected written or listed rsIDs "
        "makes it the conflict all the same, and the identity table's placement of another rsID "
        "on the ALT does not save it. A name recovered by position (gnomAD's exact row) placed "
        "at another locus makes the call the conflict only where no other name names it: a "
        "written or listed rsID the check does not reject, the table's placement on the ALT, or "
        "ClinVar's own rsID it does not reject."
    ) in text
    assert "unless the record's own written rsID names the call" not in text
    assert "where another name names it, the ClinVar row keeps its own rsID" not in text
    assert "A written name placed elsewhere is dropped and the call is read under a" not in text


def test_adr_0062_decides_each_group_of_overlapping_records_on_its_own():
    # a released ADR is append-only: the rule is an appended amendment
    text = _flat(ADR62)
    section = (
        "## Amendment 2.8 (2026-11-29): each group of overlapping records is decided on its own"
    )
    assert section in text
    assert (
        "each group of records that change overlapping bases is decided on its own"
        in (text.split(section, 1)[1])
    )


def test_the_changelog_states_both_changes():
    text = _flat("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    assert (
        "So is a call carrying ClinVar's own rsID that the identity table places at another "
        "locus, unless the first written or listed rsID the identity check does not reject names "
        "it; ClinVar's own rsID that is one of the record's rejected written or listed rsIDs "
        "makes it the conflict all the same, and the identity table's own placement of another "
        "rsID on the ALT does not save it. A recovered (gnomAD) row none of whose rsIDs "
        "survives, one placed at another locus, makes the call the conflict only where no other "
        "name names it."
    ) in text
    assert "unless the record's own written rsID names it" not in text
    assert "decided in groups that change overlapping bases" in text


def test_the_docs_state_that_the_identity_table_decides_extracts_loci():
    formats = _flat("docs/formats.md")
    assert (
        "Where the rsID identity table places an rsID as a single-base change on the build, the "
        "table decides: each locus it places the rsID at answers (an indel placement included), "
        "and a gnomAD placement it does not hold answers nothing. An rsID the table places only "
        "as indels keeps gnomAD's placements."
    ) in formats
    assert "rsID identity table's when gnomAD does not place the rsID" not in formats
    changelog = _flat("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    assert (
        "A record where gnomAD alone places the rsID answers nothing under it; every locus the "
        "identity table places it at answers, its indel loci included."
    ) in changelog


def test_adr_0063_narrows_the_recovered_id_and_the_position_found_name_to_the_same_site():
    text = _flat(ADR63)
    assert (
        "Where another name is recovered for the record's ALT, it replaces the rejected one"
        not in text
    )
    assert (
        "Where the written rsID is rejected only because the table places it on another ALT of "
        "the site, and another name is recovered for the record's ALT"
    ) in text
    assert (
        "when the file never wrote the dropped name and the table places it only on another ALT "
        "of the site, ClinVar's own row rsID still names the ALT"
    ) in text


def test_formats_md_states_the_one_list_rule_for_a_recovered_row():
    text = _flat("docs/formats.md")
    assert (
        "The same rule reads a recovered row that joins several rsIDs (gnomAD's `rs1;rs2`): its "
        "first rsID not rejected names the call, the dropped one counted once in "
        "`position_found_rsid_dropped`, and only where none survives is the call the whole-call "
        "conflict."
    ) in text


def test_the_readme_names_rps17s_drop_from_the_grch37_transcripts():
    text = _flat("README.md")
    assert (
        "GRCh37 holds the MANE transcripts GENCODE 50's lift37 annotation carries over whole "
        "(the others are counted as dropped), less RPS17's, which lift37 places on the paralogous "
        "RPS17L locus."
    ) in text


def test_the_changelog_and_adr_0063_state_the_recovered_row_and_the_same_site_id_rule():
    changelog = _flat("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    assert "A recovered (gnomAD) row none of whose rsIDs survives, one placed at another" in (
        changelog
    )
    assert (
        "where the written name was rejected only by such a placement on another record's ALT "
        "and another name is recovered for the record's ALT, it replaces the rejected one in the "
        "ID column"
    ) in changelog
    assert "A rejected name is never stamped as a recovered name; where another name" not in (
        changelog
    )
    adr = _flat(ADR63).split(
        "## Amendment 2.8 (2026-11-29): the conflict belongs to its record", 1
    )[1]
    assert (
        "A recovered row that joins several rsIDs is read by the same list rule: its first rsID "
        "not rejected names the call, and only where none survives is the call the conflict."
    ) in adr
