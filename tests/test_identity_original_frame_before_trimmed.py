"""A padded one-ALT indel is looked up as written at its own position, then trimmed (ADR-0061).

CGAT>CGA at P trims to AT>A at P+2. An identity row written as the record
writes it, at P, names the record; a row of the trimmed form, at P+2, names it
only where there is no such row, as 2.7.1 looked a padded call up.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, vcf


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize(
    "identity, expected",
    [
        pytest.param([(R1, P38, "CGAT", "CGA")], R1, id="original-only"),
        pytest.param([(R2, P38 + 2, "AT", "A")], R2, id="trimmed-only"),
        pytest.param(
            [(R1, P38, "CGAT", "CGA"), (R2, P38 + 2, "AT", "A")],
            R1,
            id="original-before-trimmed",
        ),
    ],
)
def test_identity_lookup_preserves_the_original_frame_before_its_trimmed_fallback(
    tmp_path, build, identity, expected
):
    data = caches(tmp_path / "data", identity=identity)
    pos = P38 if build == "GRCh38" else P37
    source = vcf(tmp_path / "input.vcf", [(pos, ".", "CGAT", "CGA", "0/1")])
    output = tmp_path / "output.vcf"
    analyze(data, source, tmp_path / "report.json", "--vcf-out", output, build=build)
    (row,) = [r for r in records(output) if r[1] == str(pos)]
    assert row[2] == expected, row
    assert row[3:5] == ["CGAT", "CGA"]
