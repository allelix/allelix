"""A ``|`` inside one field of a pipe-joined Allelix INFO value never splits that field (2.8).

ALLELIX_CLINVAR is ``significance|rsID|gene``, ALLELIX_GWAS ``trait|p|attribution``,
ALLELIX_CLINPGX ``gene|significance``, ALLELIX_SNPEDIA ``rsID|significance`` and
ALLELIX_ALPHAMISSENSE ``class|score``. A field holding ``|`` (a ClinVar gene list such
as ``GENE1|GENE2``) has it replaced with an underscore, as the other VCF separators
are, so a reader always finds the field count the header declares.
"""

from __future__ import annotations

import pytest

from allelix.models import Annotation
from allelix.reports.vcf import _extract_enrichment, _format_primary


def _ann(**overrides: object) -> Annotation:
    defaults: dict[str, object] = {
        "source": "clinvar",
        "rsid": "rs1801133",
        "significance": "clinvar_pathogenic",
        "category": "clinical",
        "magnitude": 9.0,
        "description": "d",
        "attribution": "ClinVar",
        "genotype_match": "AG",
        "gene": "MTHFR",
        "alt": "A",
    }
    defaults.update(overrides)
    return Annotation(**defaults)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "overrides,key,fields",
    [
        ({"gene": "GENE1|GENE2"}, "clinvar", ["clinvar_pathogenic", "rs1801133", "GENE1_GENE2"]),
        ({"significance": "a|b"}, "clinvar", ["a_b", "rs1801133", "MTHFR"]),
        (
            {"source": "gwas", "trait": "T|U", "p_value": 1e-9, "attribution": "X|Y"},
            "gwas",
            ["T_U", "1e-09", "X_Y"],
        ),
        ({"source": "pharmgkb", "gene": "G|H", "significance": "s|t"}, "pharmgkb", ["G_H", "s_t"]),
        ({"source": "snpedia", "rsid": "rs1", "significance": "r|s"}, "snpedia", ["rs1", "r_s"]),
    ],
)
def test_a_pipe_inside_a_field_keeps_the_field_count(overrides, key, fields):
    assert _format_primary(_ann(**overrides)) == (key, "|".join(fields))


def test_alphamissense_class_with_a_pipe_keeps_two_fields():
    ann = _ann(source="alphamissense", am_class="likely|pathogenic", am_pathogenicity=0.9)
    value = _extract_enrichment([ann])["alphamissense"]
    assert value.split("|") == ["likely_pathogenic", "0.9"]


def test_fields_without_a_pipe_are_unchanged():
    assert _format_primary(_ann()) == ("clinvar", "clinvar_pathogenic|rs1801133|MTHFR")
