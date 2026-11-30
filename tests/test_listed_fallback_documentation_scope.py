"""Public listed-name docs give the first-name fallback to every record of one real ALT."""

from pathlib import Path

import pytest


@pytest.mark.parametrize("name", ["CHANGELOG.md", "docs/formats.md"])
def test_listed_first_name_fallback_is_documented_for_one_alt_records(name):
    text = " ".join((Path(__file__).resolve().parents[1] / name).read_text().split())
    assert "call never loses a name 2.7.1 gave it" not in text.lower()
    assert "one record of a split site" in text
    assert "split site whose records list the rsIDs, is left unnamed" not in text
    assert "left unnamed" in text
    assert "listed_rsid_unnamed" in text
