"""The release notes name the limited priority of a spanning-deletion reason."""

import re
from pathlib import Path


def test_changelog_describes_star_reason_priority():
    text = (Path(__file__).resolve().parents[1] / "CHANGELOG.md").read_text()
    release = text.split("## [2.8.0]", 1)[1].split("\n## [", 1)[0]
    bullets = re.split(r"\n- ", release)
    assert any(
        "spanning_deletion" in b and "no_call" in b and "filtered" in b and "low_gq_call" in b
        for b in bullets
    )
