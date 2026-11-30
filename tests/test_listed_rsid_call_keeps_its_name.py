"""A record whose ID lists rsIDs keeps a name 2.7.1 gave it unless the identity table disproves it.

- Several listed rsIDs that the identity table places on the called ALT: the
  call is named by the first of them, so the sources that read by rsID
  (ClinPGx, SNPedia, the GWAS Catalog) and ``extract`` still find it.
- Nothing places a listed rsID (the identity table off): a single-ALT record
  keeps 2.7.1's reading by its first rsID, and the report warns.
"""

import pytest
from single_locus_source_caches import P38, R1, R2, analyze, caches, found, invoke, vcf


@pytest.mark.parametrize(
    ("kw", "sources", "warned"),
    [
        pytest.param(
            {
                "identity": [(R1, P38, "G", "A"), (R2, P38, "G", "A")],
                "clinvar": [("rs880271299", P38 + 50, "C", "T")],
                "gnomad": [("rs880271299", "C", "T")],
            },
            ("pharmgkb", "snpedia", "gwas"),
            False,
            id="both_listed_rsids_placed_on_the_alt",
        ),
        pytest.param(
            {"identity": [(R1, P38, "G", "A")], "identity_on": False},
            ("pharmgkb",),
            True,
            id="identity_table_off",
        ),
    ],
)
def test_a_record_listing_two_rsids_keeps_its_first_name(tmp_path, kw, sources, warned):
    data = caches(
        tmp_path / "data", gwas=[(R1, "A")], pharmgkb=[(R1, "AG")], snpedia=[(R1, "A", "G")], **kw
    )
    src = vcf(tmp_path / "in.vcf", [(P38, f"{R1};{R2}", "G", "A", "0/1")])
    report = analyze(data, src, tmp_path / "o.json")
    for source in sources:
        assert (R1, "A", "heterozygous") in found(report, source), (source, report["annotations"])
    codes = {w["code"] for w in report["report_warnings"]}
    assert ("listed_rsid_unbound" in codes) == warned, codes
    result = invoke(["extract", src, "--data-dir", data, "--build", "GRCh38", "--snps", R1])
    assert "not in file" not in result.output, result.output
