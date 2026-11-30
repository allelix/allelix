"""Document the separators and intergenic labels used for gene effects."""

from pathlib import Path

import pytest

from allelix.consequence.report import gene_names


@pytest.mark.parametrize(
    "text,expected",
    [
        ("APOE, TOMM40; APOE|HLA-DRB1", ["APOE", "TOMM40", "HLA-DRB1"]),
        ("A - B", []),
        ("A - B, HLA-DRB1", ["HLA-DRB1"]),
    ],
)
def test_gene_list_separators_and_intergenic_labels(text, expected):
    assert gene_names(text) == expected


def test_formats_describes_comma_lists_and_intergenic_labels():
    text = (Path(__file__).resolve().parents[1] / "docs" / "formats.md").read_text()
    section = text.split("## Annotated VCF: gene effects (CSQ)", 1)[1].split("\n## ", 1)[0]
    assert "comma" in section.lower(), "Document comma-separated gene lists"
    assert "A - B" in section and "intergenic" in section.lower()
