# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Built-in informational reference gene-list panels (e.g. ACMG SF v3.3, methylation)."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources

import yaml

BUILTIN_PANELS: tuple[str, ...] = ("acmg-sf", "methylation")

_PANEL_FILES: dict[str, str] = {
    "acmg-sf": "acmg_sf.yaml",
    "methylation": "methylation.yaml",
}


@dataclass(frozen=True)
class BuiltinPanel:
    """A packaged, versioned informational reference gene list."""

    name: str
    version: str
    title: str
    citation: str
    source_url: str
    disclaimer: str
    genes: frozenset[str]

    def to_metadata_dict(self) -> dict[str, object]:
        """Serializable summary stored in JSON report ``filters.panel``."""
        return {
            "name": self.name,
            "version": self.version,
            "title": self.title,
            "gene_count": len(self.genes),
            "citation": self.citation,
            "source_url": self.source_url,
        }


@lru_cache(maxsize=8)
def load_builtin_panel(name: str) -> BuiltinPanel:
    """Load a packaged reference gene list by canonical name (case-insensitive)."""
    key = name.strip().lower()
    filename = _PANEL_FILES.get(key)
    if filename is None:
        available = ", ".join(BUILTIN_PANELS)
        msg = f"Unknown panel {name!r}. Available panels: {available}"
        raise ValueError(msg)
    resource = resources.files("allelix.data").joinpath(filename)
    with resources.as_file(resource) as path, open(path, encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    if not isinstance(raw, dict) or not isinstance(raw.get("genes"), list):
        msg = f"Malformed built-in panel file {filename}"
        raise ValueError(msg)
    genes = frozenset(
        str(item["symbol"]).strip().upper()
        for item in raw["genes"]
        if isinstance(item, dict) and item.get("symbol")
    )
    return BuiltinPanel(
        name=str(raw["name"]),
        version=str(raw["version"]),
        title=str(raw["title"]),
        citation=str(raw["citation"]),
        source_url=str(raw["source_url"]),
        disclaimer=str(raw["disclaimer"]),
        genes=genes,
    )


def load_acmg_sf_genes() -> frozenset[str]:
    """Return the uppercase HGNC gene symbols in the packaged ACMG SF list."""
    return load_builtin_panel("acmg-sf").genes
