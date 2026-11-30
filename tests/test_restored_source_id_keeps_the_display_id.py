"""Writing a record's decoded source ID back into its ID column records the ID it replaces.

The first pass writes R1, named by the identity table, into the ID column,
with ``ALLELIX_SOURCE_ID`` holding the input's ``.``. Where the second pass's
sources no longer name R1, the ID column is the decoded ``.`` again: the
display ID R1 it replaces is kept as ``ALLELIX_ORIGINAL_ID``, declared in the
header though it is the file's only ID rewrite, and ``ALLELIX_SOURCE_ID``
stays the exact original. A pass whose sources still name R1 leaves the ID
as it is and adds neither the field nor its declaration.
"""

from __future__ import annotations

import pytest
from test_one_alt_naming_and_id_column_rules import (
    P38,
    R1,
    analyze,
    caches,
    data_lines,
    info,
    vcf,
)
from test_one_alt_naming_and_id_column_rules import (
    test_reannotating_writes_no_stale_rsid_into_the_id_column as _restore_source,
)

DECLARED = "##INFO=<ID=ALLELIX_ORIGINAL_ID,"


def _declared(path):
    return any(line.startswith(DECLARED) for line in path.read_text().splitlines())


@pytest.mark.parametrize("later", ["no_placement_now", "placed_elsewhere_now"])
def test_restoring_source_id_records_the_display_id_that_was_rewritten(tmp_path, later):
    _restore_source(tmp_path, later)
    (row,) = data_lines(tmp_path / "o2.vcf", P38)
    assert row[2] == "."
    assert info(row, "ALLELIX_SOURCE_ID") == "."
    assert info(row, "ALLELIX_ORIGINAL_ID") == R1, row
    # the file's only rewrite: its field is declared
    assert _declared(tmp_path / "o2.vcf")
    rewritten = [
        r for r in (tmp_path / "o2.vcf").read_text().splitlines() if "ALLELIX_ORIGINAL_ID=" in r
    ]
    assert len(rewritten) == 1, rewritten


def test_a_stable_id_adds_nothing(tmp_path):
    data = caches(tmp_path / "d", identity=[(R1, P38, "C", "G")], clinvar=[("", P38, "C", "G")])
    first = tmp_path / "o1.vcf"
    analyze(
        data,
        vcf(tmp_path / "in.vcf", [(P38, ".", "C", "G", "0/1")]),
        tmp_path / "o1.json",
        "--vcf-out",
        first,
    )
    (row1,) = data_lines(first, P38)
    assert row1[2] == R1 and info(row1, "ALLELIX_ORIGINAL_ID") == "."
    second = tmp_path / "o2.vcf"
    analyze(data, first, tmp_path / "o2.json", "--vcf-out", second)
    (row,) = data_lines(second, P38)
    assert row[2] == R1
    assert info(row, "ALLELIX_SOURCE_ID") == "."
    assert info(row, "ALLELIX_ORIGINAL_ID") is None, row
    assert not _declared(second)
