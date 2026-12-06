# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Complete synthetic reports retain their pre-selection-change bytes."""

import hashlib

import pytest
from test_disabled_source_reports import FLOORS, _bytes, _configure, _prepare

from allelix.reports import json_report

# Captured with every cache installed before position-free input support.
# The placement field was added as null; every other report byte is unchanged.
# The schema-12 recapture changes only schema_version from 11 to 12, and the
# schema-13 recapture only from 12 to 13 (2.6.1); the schema-14 recapture
# changes only 13 to 14 (2.7.0), verified against all eight prior digests;
# the schema-15 recapture (2.7.1) changes only 14 to 15 and adds
# input.vcf_quality.split_site_half_calls = 0, verified the same way; the
# schema-16 recapture (2.8) changes only schema_version from 15 to 16,
# verified against all eight prior digests; the four ordinary reports are
# then recaptured for aggregate_review_status, the sole new field, present on
# every annotation (empty on the three non-ClinVar rows too), verified the
# same way; the four reference reports are unchanged.
# The 2.8 gene-effects recapture adds only a null consequence on each annotation,
# a null input.consequence and the transcripts source's skipped record (no cache
# installed here), verified against all eight prior digests. The GWAS
# strand-class recapture adds only strand_abstentions.gwas.forward_conflict = 0,
# verified against all eight prior digests. The schema-17 recapture (2.9.0)
# changes only schema_version from 16 to 17 and adds pvalue_mlog on each
# annotation, verified byte-for-byte against all eight prior digests. The
# schema-18 recapture changes only schema_version from 17 to 18 and adds
# filters.panel (null) and same_gene_het_groups ([]), verified byte-for-byte
# against all eight prior digests.
# The version label is fixed so a release number alone does not invalidate the control.
# All report fields, including provenance and warnings, participate in the digest.
EXPECTED = {
    "GRCh37/ordinary/default": "8e6f4faf1154f8804864936b054e9cfec12bf3421f8a3ee6f9ac0ed4425a00d4",
    "GRCh37/ordinary/all-on": "dda3554b4bcf02fd1de008cbecd8a3f21544275350fee51a05f90a286cfb5950",
    "GRCh37/ref/default": "4996b69c831acc7f27332d12cc5615f6698290120ae34596e794bed7daf87641",
    "GRCh37/ref/all-on": "a7cbe178270eeb5f4b76cac5a174e02d7912f84f9a31f92216c46ee196e53c1c",
    "GRCh38/ordinary/default": "916e85f0ec40654bd340c0adaed9eb3ee84b96cab6bb279fe97b919596763362",
    "GRCh38/ordinary/all-on": "17c44a7edc75e72bdf260c5d768bfd0fe8b286fb906e133629c0cbfb223b2768",
    "GRCh38/ref/default": "fba5c646cde2ae329c910dffbf9d92d674c118898b8cca689babe4d622990c1d",
    "GRCh38/ref/all-on": "278e2387f2056e796527bcad92a71df436fffa634a8dc56e352592e8fb78c244",
}


@pytest.mark.parametrize("case", EXPECTED)
def test_default_and_all_on_reports_keep_their_complete_bytes(tmp_path, monkeypatch, case):
    monkeypatch.setattr(json_report, "__version__", "synthetic")
    build, scenario, mode = case.split("/")
    data, path = _prepare(tmp_path, build, "reference-all" if scenario == "ref" else scenario)
    if mode == "all-on":
        _configure(data)
    _, raw = _bytes(tmp_path, data, path, build, "analyze", FLOORS, "report")
    # _bytes removes generated_at only. No fields or rows may be dropped here.
    assert hashlib.sha256(raw).hexdigest() == EXPECTED[case]
