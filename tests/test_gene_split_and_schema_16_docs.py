"""Two 2.8 documentation claims match the code they describe."""

from __future__ import annotations

from pathlib import Path

from allelix.consequence.report import gene_names
from allelix.reports import json_report

ROOT = Path(__file__).resolve().parents[1]


def test_formats_md_says_how_a_finding_gene_field_is_split():
    doc = " ".join((ROOT / "docs" / "formats.md").read_text().split())
    assert gene_names("APOE, TOMM40") == ["APOE", "TOMM40"]
    assert gene_names("A - B") == []
    assert "split on `;` or `|`, in that order" not in doc
    assert "split on `,`, `;` or `|`" in doc
    assert "`A - B`" in doc


def test_changelog_schema_16_list_names_the_gwas_forward_conflict_count():
    assert "forward_conflict" in json_report._abstain_reasons("gwas")
    changelog = (ROOT / "CHANGELOG.md").read_text()
    section = changelog.split("## [2.8.0]", 1)[1].split("\n## [", 1)[0]
    paragraph = section.split("- JSON schema 16", 1)[1].split("\n- ", 1)[0]
    assert "strand_abstentions.gwas.forward_conflict" in paragraph
