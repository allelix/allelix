"""Mapped gene lists preserve symbol order, membership and intergenic labels."""

from dataclasses import replace

import pytest
from test_consequence_own_gene import _annotation, _models, _ready, _stamp

from allelix.consequence.report import gene_names


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize(
    "gene,main",
    [
        ("FIRST, SECOND", "FIRST"),
        ("SECOND,FIRST", "SECOND"),
        (" ABSENT , SECOND ; FIRST | SECOND ", "SECOND"),
        ("FIRST,FIRST", "FIRST"),
        ("first,SECOND", "SECOND"),
        ("FIRST - SECOND", None),
        ("", None),
        ("FIRST;SECOND", "FIRST"),
    ],
)
def test_mapped_gene_list_keeps_only_named_gene_effects(tmp_path, monkeypatch, build, gene, main):
    data = _ready(tmp_path, monkeypatch, build)
    annotation = _annotation(gene, source="gwas")
    summary = _stamp(data, build, [annotation])
    if main is None:
        assert annotation.consequence is None
    else:
        effect = annotation.consequence
        assert effect is not None and effect["symbol"] == main
        entries = [effect, *effect["other_entries"]]
        allowed = {x.strip() for x in gene.replace("|", ";").replace(",", ";").split(";")}
        assert all(e["symbol"] in allowed for e in entries)
        assert len({e["transcript"] for e in entries}) == len(entries)
    assert summary["with_consequence"] == int(main is not None)
    assert summary["no_mane_transcript"] == int(main is None)


def test_comma_order_deduplicates():
    assert gene_names(" APOE, TOMM40;APOE|TOMM40 ") == ["APOE", "TOMM40"]


def test_intergenic_label_is_not_a_gene():
    assert gene_names("A - B") == []


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_gwas_comma_mapping_matches_its_single_gene_control(tmp_path, monkeypatch, build):
    names = {"FIRST": "APOE", "SECOND": "TOMM40", "OTHER": "OTHER"}
    models = [replace(t, symbol=names[t.symbol]) for t in _models()]
    data = _ready(tmp_path, monkeypatch, build, models=models)
    plain = _annotation("APOE", source="gwas")
    listed = _annotation("APOE, TOMM40", source="gwas")
    summary = _stamp(data, build, [plain, listed])
    assert plain.consequence is not None
    assert listed.consequence is not None
    for field in ["symbol", "transcript", "terms", "hgvsp"]:
        assert listed.consequence[field] == plain.consequence[field]
    assert summary["with_consequence"] == 1
    assert summary["no_mane_transcript"] == 0
