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
# verified against all eight prior digests.
# The version label is fixed so a release number alone does not invalidate the control.
# All report fields, including provenance and warnings, participate in the digest.
EXPECTED = {
    "GRCh37/ordinary/default": "2a0709893af51d754beecc58c32959ff2841c1191830bf74044d5f915c36c2f3",
    "GRCh37/ordinary/all-on": "3ebc8e430dce15596afb4fc664d5985c218f13787774da4f8856d2bc25a11d9f",
    "GRCh37/ref/default": "0fc777fa34d5eb0a94e41ea75dc36d5cbeb6b142d2eae9c441faf6e43b6c2aed",
    "GRCh37/ref/all-on": "39e5ab2e54f083ba8ac12794ab0f840b51c8e6d601ff84cab775450c4bf717bc",
    "GRCh38/ordinary/default": "bf6ec78f66b4d0cf439bfe06237f923f7196006839a72c94da470c5bef036222",
    "GRCh38/ordinary/all-on": "e518f159b532b3ff823083f486b195790451d302c1087a17dbcbf41fe7b716cf",
    "GRCh38/ref/default": "17a562772a8d0afd87eed7e08b4e38b4578886d6a1c5449c50973827f98445a1",
    "GRCh38/ref/all-on": "bb9a87a728589d24163522ed8661ce0c6c3f08105653610199f1a237e10f7380",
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
