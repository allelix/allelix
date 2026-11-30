"""The installed gene-effect source is documented alongside the other databases."""

from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
# A pack run can point at a source tree without placing the pack inside it.
if not (ROOT / "README.md").is_file() or not (ROOT / "allelix").is_dir():
    ROOT = Path.cwd()


def section(title):
    text = (ROOT / "README.md").read_text()
    return text.split(title, 1)[1].split("\n## ", 1)[0].split("\n### ", 1)[0]


def test_gene_effects_are_shipped_not_a_later_roadmap_item():
    readme = (ROOT / "README.md").read_text()
    later = next(x for x in readme.splitlines() if x.startswith("| **Later**"))
    assert "variant consequences" not in later.lower()
    introduction = readme.split("## Supported Databases", 1)[0].lower()
    assert "gene effects" in introduction and "mane" in introduction


@pytest.mark.parametrize(
    "title", ["## Supported Databases", "### Database sizes and download times"]
)
def test_transcripts_are_in_the_database_tables(title):
    rows = [x for x in section(title).splitlines() if x.startswith("|")]
    matches = [x for x in rows if "transcript" in x.lower() or "MANE" in x]
    assert matches, "The default downloaded source needs a table row"
    assert "MANE" in " ".join(matches)
    if "sizes" in title:
        assert any(unit in " ".join(matches) for unit in ["MB", "MiB", "GB", "GiB"])


def test_both_transcript_pairs_are_listed_in_the_data_directory():
    text = section("### Managing your data")
    for build in ["GRCh37", "GRCh38"]:
        for stem in ["transcripts", "transcript_windows"]:
            assert f"{stem}.{build}.sqlite" in text


def test_transcript_license_matches_the_dataset_card():
    rows = section("## Data Sources & Licensing").splitlines()
    matches = [x for x in rows if x.startswith("|") and "transcript" in x.lower()]
    assert matches
    text = " ".join(matches).lower()
    assert "cc0" in text and "1.0" in text
    assert "allelix-transcripts" in text
