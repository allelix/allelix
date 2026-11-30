"""The release schema inventory includes the runtime forward-conflict count."""

from pathlib import Path


def test_schema_inventory_names_forward_conflict():
    text = (Path(__file__).resolve().parents[1] / "CHANGELOG.md").read_text()
    inventory = text.split("- JSON schema 16,", 1)[1].split("\n- ", 1)[0]
    assert "strand_abstentions.gwas.forward_conflict" in inventory
