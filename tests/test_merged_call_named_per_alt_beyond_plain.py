"""A merged ``1/2`` call is named per ALT beside uncalled symbolic ALTs, and from a listed ID pair.

- ``G A,T,<NON_REF> 1/2`` (every multi-allelic call in a GATK gVCF) and
  ``G A,T,* 1/2`` are named per ALT as ``G A,T 1/2`` is: the uncalled
  ``<NON_REF>`` or ``*`` takes no part. The GWAS Catalog reads each ALT under
  its own rsID, and ``extract`` finds both.
- An ID column listing two rsIDs (``rs1;rs2``, as dbSNP annotation writes it)
  binds each rsID to the ALT the identity table gives it, never both to the
  first. Where the table cannot bind one, the call is not named by it, the
  report says so, and the case is counted.
"""

import pytest
from single_locus_source_caches import P38, R1, R2, analyze, caches, found, invoke, vcf


def _data(path, **extra):
    return caches(
        path,
        clinvar=[(R1, "G", "A"), (R2, "G", "T")],
        identity=extra.pop("identity", [(R1, P38, "G", "A"), (R2, P38, "G", "T")]),
        gnomad=[(R1, "G", "A"), (R2, "G", "T")],
        gwas=[(R1, "A"), (R2, "T")],
    )


@pytest.mark.parametrize("alts", ["A,T,<NON_REF>", "A,T,*", "A,<NON_REF>,T"])
def test_a_merged_call_beside_an_uncalled_symbolic_alt_is_named_per_alt(tmp_path, alts):
    data = _data(tmp_path / "data")
    gt = "1/3" if alts == "A,<NON_REF>,T" else "1/2"
    src = vcf(tmp_path / "in.vcf", [(P38, ".", "G", alts, gt)])
    report = analyze(data, src, tmp_path / "o.json")
    assert {(r, a) for r, a, _z in found(report, "gwas")} == {(R1, "A"), (R2, "T")}
    result = invoke(
        ["extract", src, "--data-dir", data, "--build", "GRCh38", "--snps", f"{R1},{R2}"]
    )
    assert result.exit_code == 0, result.output
    assert "not in file" not in result.output, result.output


@pytest.mark.parametrize("ids", [f"{R1};{R2}", f"{R2};{R1}"])
def test_an_id_column_listing_two_rsids_names_each_alt_by_the_identity_table(tmp_path, ids):
    data = _data(tmp_path / "data")
    src = vcf(tmp_path / "in.vcf", [(P38, ids, "G", "A,T", "1/2")])
    report = analyze(data, src, tmp_path / "o.json")
    assert {(r, a) for r, a, _z in found(report, "gwas")} == {(R1, "A"), (R2, "T")}


def test_a_listed_rsid_the_identity_table_cannot_bind_is_not_guessed(tmp_path):
    unknown = "rs880271299"
    data = _data(tmp_path / "data")
    src = vcf(tmp_path / "in.vcf", [(P38, f"{R1};{unknown}", "G", "A,T", "1/2")])
    report = analyze(data, src, tmp_path / "o.json")
    gwas = {(r, a) for r, a, _z in found(report, "gwas")}
    assert (unknown, "T") not in gwas and (unknown, "A") not in gwas
    assert (R1, "A") in gwas
    codes = {w["code"] for w in report["report_warnings"]}
    assert "listed_rsid_unbound" in codes, codes


def test_a_listed_rsid_clinvar_alone_places_names_its_alt_and_is_not_counted(tmp_path):
    clinvar_only = "rs880271288"
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (clinvar_only, "G", "T")],
        identity=[(R1, P38, "G", "A")],
        gwas=[(R1, "A"), (clinvar_only, "T")],
    )
    src = vcf(tmp_path / "in.vcf", [(P38, f"{R1};{clinvar_only}", "G", "A,T", "1/2")])
    report = analyze(data, src, tmp_path / "o.json")
    assert {(r, a) for r, a, _z in found(report, "clinvar")} == {(R1, "A"), (clinvar_only, "T")}
    codes = {w["code"] for w in report["report_warnings"]}
    assert "listed_rsid_unbound" not in codes, codes
