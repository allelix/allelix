"""A merged record's written rsID that names only an ALT the record does not call gives way.

A merged ``A,T`` record writes R3, which the identity table places on T. Called
``0/1`` it carries A only: R3 is rejected for its one called ALT, so the ID
column takes A's name, R1, with the record's ID kept as ``ALLELIX_ORIGINAL_ID``
and ``ALLELIX_SOURCE_ID``. Called ``1/2`` it carries T too, and R3, T's own
name, stays in the ID column unchanged.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, records, vcf

R3 = "rs880271203"
POS = {"GRCh38": P38, "GRCh37": P37}


def _info(row):
    return dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("gt,rsid", [("0/1", R1), ("1/2", R3)])
def test_a_written_rsid_stays_only_where_it_names_a_called_alt(tmp_path, build, gt, rsid):
    data = caches(tmp_path / "data", identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T")])
    pos = POS[build]
    source = vcf(tmp_path / "in.vcf", [(pos, R3, "G", "A,T", gt)])
    out = tmp_path / "out.vcf"
    analyze(data, source, tmp_path / "out.json", "--vcf-out", out, build=build)
    (row,) = [r for r in records(out) if r[1] == str(pos)]
    info = _info(row)
    assert row[2] == rsid, row
    if rsid == R3:
        assert "ALLELIX_ORIGINAL_ID" not in info and "ALLELIX_SOURCE_ID" not in info
    else:
        assert info.get("ALLELIX_ORIGINAL_ID") == R3 and info.get("ALLELIX_SOURCE_ID") == R3
