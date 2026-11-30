"""A one-ALT record whose list comes from ALLELIX_SOURCE_ID is named by rule 3, split or plain.

The record's display ID is R99, a valid rsID placed nowhere; its v1 field holds
the list R3;R2. R2 is placed on A, R3 nowhere, and ClinVar's own row for A is
R1. Read on its own or beside a T record, the record is named R3, the field's
first listed rsID, never by the display ID. On every pass the raw field is kept
as written, R3 binds nothing and R2 is bound. The merged record reading the
same field keeps rule 2 (test_vcf_source_id_provenance).
"""

import pytest
from revision_contract_helpers import P38, R1, R2, records, warning
from test_alt_name_identity_precedence import R3, _finding_names, _names
from test_vcf_source_id_provenance import (
    FIELD,
    R99,
    UNREADABLE,
    V1_HEADER,
    _data,
    _input,
    _passes,
    _raw,
)


@pytest.mark.parametrize("shape", ["split", "plain"])
def test_a_listed_source_id_names_a_one_alt_record_on_every_pass(tmp_path, monkeypatch, shape):
    token = f"{FIELD}={R3}%3B{R2}"
    rows = [(P38, R99, "G", "A", "1/." if shape == "split" else "0/1", token)]
    if shape == "split":
        rows.append((P38, ".", "G", "T", "./1"))
    source = _input(tmp_path / "in.vcf", rows, V1_HEADER)
    data = _data(tmp_path, monkeypatch, identity=[(R2, P38, "G", "A")], clinvar=[(R1, "G", "A")])
    observed = _passes(data, source, tmp_path)
    for out, report, site in observed:
        (a_row,) = [r for r in site if r[4] == "A"]
        assert _raw(a_row) == token, "the raw field is kept as written"
        assert _names(out, a_row) == {"A": R3}, "the display R99 would name A R99"
        # R3 is not among ClinVar's rsIDs at the locus: A's row is shown under R3
        assert _finding_names(report, "clinvar", "A") == {R3}
        assert R99 not in {a["rsid"] for a in report["annotations"]}
        assert warning(report, UNREADABLE) == 0
        # R3, chosen by the list alone, binds nothing; R2 is placed on A
        assert warning(report, "listed_rsid_unbound") == 1
        assert warning(report, "listed_rsid_unnamed") == 0
    assert records(observed[1][0]) == records(observed[2][0]), "every data line, not the run date"
