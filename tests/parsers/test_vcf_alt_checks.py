# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A record's ALT checks are worked out once per ALT string, with the per-ALT answers.

Whether each ALT is symbolic and whether the column holds a symbolic deletion depend on the ALT
string alone, and a file repeats a few ALT strings, so the answers are cached. A record whose
ALT column has no ``<`` holds no symbolic deletion; its deletion span stays the per-ALT answer.
The references below are the per-ALT checks they replace.
"""

from __future__ import annotations

import itertools

import pytest

from allelix.parsers import vcf
from allelix.parsers.vcf import VcfQualityStats

ALTS = [
    "A", "AT", "*", "<NON_REF>", "<*>", "<DEL>", "<del>", "<DEL:ME:ALU>", "<DUP>", "<INS>",
    "G]chr2:321681]", "[chr17:198982[A", "G.", ".A", ".", "", "N", "<CN0>", "<CNV>", "a",
]  # fmt: skip
COLUMNS = sorted({",".join(c) for n in (1, 2, 3) for c in itertools.product(ALTS[:12], repeat=n)})


def test_each_alt_column_gets_the_per_alt_symbolic_answers():
    for column in [*COLUMNS, *ALTS]:
        alts = [] if column in (".", "") else column.split(",")
        assert vcf._alt_symbolic(column) == tuple(vcf._is_symbolic(a) for a in alts), column
    assert vcf._alt_symbolic.cache_info().maxsize == 1024


def test_the_deletion_check_is_cached_with_the_per_alt_answer():
    for column in [*COLUMNS, *ALTS]:
        want = any(vcf._deletion_symbol(a) for a in column.upper().split(","))
        assert vcf._has_deletion_symbol(column) is want, column
    assert vcf._has_deletion_symbol.cache_info().maxsize == 1024


@pytest.mark.parametrize("gt", ["0/1", "1/1", "./1", "0/0", "1", "."])
@pytest.mark.parametrize("filt", ["PASS", "q10"])
def test_the_deletion_span_is_the_per_alt_answer(gt, filt):
    gate = VcfQualityStats(kept_filtered=False, min_gq=20)
    for column in [*COLUMNS, *ALTS]:
        cols = ["1", "100", ".", "A", column, ".", filt, "END=150;SVTYPE=DEL", "GT:GQ", f"{gt}:50"]
        assert vcf._deletion_span_for(cols, 100, 0, gate) == _span_reference(cols, 100, gate)


def _span_reference(cols, pos, gate):
    # The deletion span without the shortcut on "<": every deletion spelling has one.
    alts = cols[4].upper().split(",")
    if not any(vcf._deletion_symbol(a) for a in alts):
        return None
    fields = vcf._sample_fields(cols, 0)
    gt = fields.get("GT")
    if not gt:
        return None
    alleles = gt.replace("|", "/").split("/")
    filtered = cols[6].strip() not in vcf._UNFILTERED or bool(vcf._sample_filter_labels(fields))
    rejected = (filtered and not gate.kept_filtered) or vcf._low_confidence(fields, gate.min_gq)
    if rejected or "." in alleles:
        carried = list(range(1, len(alts) + 1))
    else:
        carried = sorted({int(a) for a in alleles if a.isdigit() and 0 < int(a) <= len(alts)})
    copy_number = fields.get("CN", vcf._info_value(cols, "CN"))
    deleting = [i for i in carried if vcf._deletes(alts[i - 1], copy_number)]
    end = vcf._deletion_end(cols, pos, deleting)
    return None if end is None else (pos + 1, end)
