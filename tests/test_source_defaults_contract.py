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
# annotation, verified byte-for-byte against all eight prior digests.
# The version label is fixed so a release number alone does not invalidate the control.
# All report fields, including provenance and warnings, participate in the digest.
EXPECTED = {
    "GRCh37/ordinary/default": "af7ab33638d4f032be95736ef6246f21946c2ab2f2f0297d87d20a33432c4880",
    "GRCh37/ordinary/all-on": "94171063e9b0b1c17bd7ab9b7bafe6436a49fe6fea784770817c06f00e792468",
    "GRCh37/ref/default": "44305a953daa7efd58e665bfcfbf31185c8ed8300f69263185656953f4e2daaa",
    "GRCh37/ref/all-on": "8f8b85fcfc96410d48c2d6686dcdae7dfe757492e8f67d034ce5de082d1d2fea",
    "GRCh38/ordinary/default": "ce832114fa72e770d51ffa323874ff8a5fd78fe8153f5acc2ac1e3cf21827e15",
    "GRCh38/ordinary/all-on": "137a028d02cb742a2be0badca295d7fac055808d5cb9e4f6d5ac1e4d47a2b310",
    "GRCh38/ref/default": "75ca3e93324595dcc27d13b1ab6ce26a9ceb90c16f16325cfa84819cb2440357",
    "GRCh38/ref/all-on": "b1aa0d2db3628f3da8e7910fc7f544773beb21c9c6152b769564f4966e33205e",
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
