"""``--vcf-out`` never writes an empty ID column: a call with no rsID keeps its record's own ID."""

import pytest
from single_locus_source_caches import P38, R1, R2, analyze, caches, records, vcf


@pytest.mark.parametrize(
    ("rows", "kw"),
    [
        pytest.param(
            [(P38, f"{R1};{R2}", "G", "C", "0/1")],
            {
                "clinvar": [("", P38, "G", "C")],
                "identity": [(R1, P38, "G", "A"), (R2, P38, "G", "T")],
            },
            id="listed_rsids_name_another_alt",
        ),
        pytest.param(
            [(P38, f"{R1};{R2}", "G", "A", "0/1")],
            {"clinvar": [("", P38, "G", "A")], "identity": [(R1, P38 + 7, "C", "T")]},
            id="listed_rsids_not_placed",
        ),
        pytest.param(
            [(P38, f"{R1};{R2}", "G", "A,T", "./1")],
            {"clinvar": [("", P38, "G", "A")], "identity": [(R1, P38 + 7, "C", "T")]},
            id="merged_half_call",
        ),
    ],
)
def test_a_call_with_no_rsid_keeps_its_records_id_column(tmp_path, rows, kw):
    data = caches(tmp_path / "data", gwas=[(R1, "A")], **kw)
    out_vcf = tmp_path / "out.vcf"
    analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json", "--vcf-out", out_vcf)
    (row,) = [c for c in records(out_vcf) if c[1] == str(P38)]
    assert row[2] == rows[0][1], row[:8]
