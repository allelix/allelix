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
# against all eight prior digests. The schema-19 recapture changes only
# schema_version from 18 to 19 and adds input.vcf_quality.gvcf_block_target_calls
# and gvcf_block_low_quality_targets (0), verified byte-for-byte against all
# eight prior digests. The evidence-calibration recapture adds only
# input.unplaced_contig_calls (0) and annotations[].single_submitter_common_allele
# and imputed_rare_call (false), verified byte-for-byte against all eight prior
# digests.
# The unified-CLI recapture adds only filters.only (null), verified
# byte-for-byte against all eight prior digests. The v19 contract-freeze
# recapture adds only sources[].origin ("builtin"), verified byte-for-byte
# against all eight prior digests.
# The version label is fixed so a release number alone does not invalidate the control.
# All report fields, including provenance and warnings, participate in the digest.
EXPECTED = {
    "GRCh37/ordinary/default": "e800685df2924b8c87f404a0eed5e70686aa875917e7b716c56c92efd85e0fb3",
    "GRCh37/ordinary/all-on": "7ec11c21f3206ef15d38e504bac17c9598843d01e60dd2cf3ef9527ecf37bb55",
    "GRCh37/ref/default": "8b1b37713064c5bcbe08f2ef5936f4590a2adc25690ec8f9b1e9e07da5fa698a",
    "GRCh37/ref/all-on": "3b59b79fff1715988963bf4769600cc2d26989e683ad5f7d399634d54e65fac9",
    "GRCh38/ordinary/default": "69ca46f6b68d068fe4dfe898deba5a0783be8c3bb8e856a76ac7813eddf74ab5",
    "GRCh38/ordinary/all-on": "784c78372d8006bd6db6cec8a008c311be098837ba077a29cf592614a0df2309",
    "GRCh38/ref/default": "a5051b3ee474c8fadd3ecec5a5400faefbe43a1a2c09375e9f432acc23865967",
    "GRCh38/ref/all-on": "4b72e4948b69cd64419e2d3033591fde8460bf800f011376bc4bf06f82499136",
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
