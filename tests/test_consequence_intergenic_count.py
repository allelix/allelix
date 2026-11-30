"""Named-gene findings outside every gene span stay outside the missing-transcript count."""

import pytest
from test_consequence_integration_contract import (
    test_no_mane_counts_unique_finding_alts_inside_genes_only as _check_intergenic,
)


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_named_gene_outside_every_span_is_null_but_not_missing_transcript(
    tmp_path, monkeypatch, build
):
    _check_intergenic(tmp_path, monkeypatch, build, location="intergenic")
