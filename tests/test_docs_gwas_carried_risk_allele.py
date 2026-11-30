"""The CHANGELOG lists, as a Known issue, the GWAS reading at a call carrying two ALTs."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

KNOWN_ISSUE = (
    "For a call carrying two ALTs at a site whose rsID the identity table places as a different "
    "single ALT, a GWAS finding can name the stated risk allele's complement, and a merged record "
    "and its split forms can report different GWAS findings at such a site; each finding follows "
    "the rsID it is reported under."
)
GONE = [
    "A risk allele that fits the site only as its complement is read as that complement, unless "
    "the call carries the allele as written",
    "## Amendment 2.8 (2026-11-30): a carried risk allele is read as written",
    "A GWAS finding names the risk allele its row states where the call carries it as written.",
]


def _flat(path: str) -> str:
    return " ".join((ROOT / path).read_text().split())


def test_the_changelog_lists_the_two_alt_gwas_reading_as_a_known_issue():
    text = _flat("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    known = text.split("### Known issues", 1)[1]
    assert KNOWN_ISSUE in known


def test_no_doc_states_a_carried_risk_allele_read_as_written():
    for path in (
        "docs/formats.md",
        "docs/adr/0066-both-strand-readings-together.md",
        "CHANGELOG.md",
    ):
        text = _flat(path)
        for gone in GONE:
            assert gone not in text, (path, gone)
