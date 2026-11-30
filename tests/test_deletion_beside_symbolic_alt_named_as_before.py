"""A deletion beside a symbolic ALT is named as 2.7.1 named it.

DeepVariant writes a homozygous deletion as ``GA`` > ``G,<*>``, ``1/1``. The
symbolic ALT names no allele, so this is a plain single-ALT record. Nothing
here left-aligns, so an identity-table indel row names the deletion only when
it is written as the record writes it: a row at the same position spelling the
same change another way (``GAA`` > ``GA``) names nothing, and the ID column
keeps ``.`` with no provenance fields while export plink gives the row the
generated ID. A ClinVar row of the deletion as written still names it.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, invoke, records, vcf

POS = {"GRCh38": P38, "GRCh37": P37}

CASES = [
    pytest.param([], [(R1, P38, "GA", "G")], R1, id="identity_as_written"),
    pytest.param([], [(R1, P38, "GAA", "GA")], None, id="identity_spelled_otherwise"),
    pytest.param([(R1, P38, "GA", "G")], [(R1, P38, "GAA", "GA")], R1, id="clinvar_as_written"),
]


def _info(row):
    return dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("clinvar,identity,name", CASES)
def test_a_deletion_is_named_only_by_rows_written_as_the_record(
    tmp_path, build, clinvar, identity, name
):
    data = caches(tmp_path / "data", clinvar=clinvar, identity=identity)
    pos = POS[build]
    source = vcf(tmp_path / "in.vcf", [(pos, ".", "GA", "G,<*>", "1/1")])
    out = tmp_path / "out.vcf"
    analyze(data, source, tmp_path / "out.json", "--vcf-out", out, build=build)
    (row,) = [r for r in records(out) if r[1] == str(pos)]
    info = _info(row)
    if name is None:
        assert row[2] == ".", row
        assert "ALLELIX_ORIGINAL_ID" not in info and "ALLELIX_SOURCE_ID" not in info
    else:
        assert row[2] == name, row
        assert info.get("ALLELIX_ORIGINAL_ID") == "." and info.get("ALLELIX_SOURCE_ID") == "."
    prefix = tmp_path / "plink"
    args = ["export", "plink", source, "-o", prefix, "--data-dir", data, "--build", build]
    result = invoke(args)
    assert result.exit_code == 0, result.output[-800:]
    ids = [
        f[1]
        for f in (line.split("\t") for line in prefix.with_suffix(".bim").read_text().splitlines())
        if f[3] == str(pos)
    ]
    assert ids == [name or f"1:{pos}:GA:G,<*>"], ids
