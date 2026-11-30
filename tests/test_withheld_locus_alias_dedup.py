"""Locus evidence must not add a second name for an already named withheld site."""

import pytest
from synthetic_call_fixtures import FOREIGN, OTHER, POS, analyze, caches, warning, write_vcf

HV = "rs4680"


def _case(tmp_path, build, *, identity=True, record_id=".", evidence_id="", evidence_alt="A"):
    data = caches(
        tmp_path / "data",
        [(evidence_id, evidence_alt)],
        [(HV, "A"), (HV, "C")] if identity else [],
        [],
        [],
    )
    source = write_vcf(
        tmp_path / "input.vcf",
        build,
        [dict(id=record_id, alt="A", gt="1/1"), dict(id=record_id, alt="C", gt="0/1")],
    )
    return analyze(data, source, tmp_path / "report.json", build)


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("record_id", [".", "1:position:allele", HV])
def test_nameless_plp_evidence_does_not_add_locus_alias_to_high_value_entry(
    tmp_path, build, record_id
):
    report, console = _case(tmp_path, build, record_id=record_id)
    entries = report.get("high_value_unchecked", [])
    assert [e["rsid"] for e in entries] == [HV], (
        "One high-value name already discloses this site; its locus is evidence, not another site"
    )
    assert entries[0]["reason"] == "split_site"
    assert entries[0]["gene"] == "COMT", "Keep the high-value rsID's own gene"
    assert f"1:{POS[build]}" in entries[0]["message"]
    assert "VERIFYGENE" in entries[0]["message"]
    assert "VERIFYGENE" in console
    assert warning(report, "split_site_calls")[0]["count"] == 2
    assert not report["annotations"]
    assert "2 high-value or Pathogenic site(s)" not in console


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_locus_evidence_survives_when_no_high_value_id_names_the_site(tmp_path, build):
    report, _ = _case(tmp_path, build, identity=False)
    (entry,) = report["high_value_unchecked"]
    assert entry["rsid"] == f"1:{POS[build]}"
    assert entry["gene"] == ""
    assert "VERIFYGENE" in entry["message"]


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_a_separate_named_plp_rsid_is_not_a_locus_alias(tmp_path, build):
    report, _ = _case(tmp_path, build, evidence_id=OTHER)
    assert {e["rsid"] for e in report["high_value_unchecked"]} == {HV, OTHER}


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_uncarried_plp_alt_cannot_supply_gene_evidence(tmp_path, build):
    report, _ = _case(tmp_path, build, evidence_alt="T")
    (entry,) = report["high_value_unchecked"]
    assert entry["rsid"] == HV
    assert "VERIFYGENE" not in entry["message"]


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_written_other_id_and_high_value_id_remain_without_a_locus_alias(tmp_path, build):
    report, _ = _case(tmp_path, build, record_id=FOREIGN)
    assert {e["rsid"] for e in report["high_value_unchecked"]} == {HV, FOREIGN}
    assert all("VERIFYGENE" in e["message"] for e in report["high_value_unchecked"])
