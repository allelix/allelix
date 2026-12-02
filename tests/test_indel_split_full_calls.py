"""The ruled indel extension: split and merged representations keep one full call."""

import pytest
from indel_split_helpers import (
    FAMILIES,
    GTS,
    OTHER,
    POS,
    RS,
    analyze,
    data,
    findings,
    full,
    minimal,
    signature,
    source,
)
from split_site_28_helpers import extract


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("family", FAMILIES)
@pytest.mark.parametrize("shape", GTS)
def test_indel_exact_pair_matches_merged_genotype_and_per_alt_names(
    tmp_path, build, family, shape
):
    ref, alts = FAMILIES[family]
    root = data(tmp_path / "data", ref, alts)
    merged = source(tmp_path / "merged.vcf", build, ref, alts, shape="merged")
    split = source(tmp_path / "split.vcf", build, ref, alts, shape=shape)
    control = analyze(root, merged, tmp_path / "merged.json", build)
    report = analyze(root, split, tmp_path / "split.json", build)
    expected = {
        (rid, minimal(POS[build], ref, alt)[2], "/".join(alts), "heterozygous")
        for rid, alt in zip((RS, OTHER), alts, strict=True)
    }
    for result in (control, report):
        cv = findings(result, "clinvar")
        assert len(cv) == 2, "Both carried indel alleles have a fixture ClinVar row"
        assert {(a["rsid"], a["alt"], a["genotype_match"], a["zygosity"]) for a in cv} == expected
        full(result)
    assert signature(report) == signature(control)


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("resolver", ["clinvar", "gnomad"])
@pytest.mark.parametrize("shape", ["bcftools", "merged"])
def test_indel_binding_uses_each_alt_and_the_requested_build(tmp_path, build, resolver, shape):
    ref, alts = FAMILIES["insertions"]
    root = data(tmp_path / "data", ref, alts, resolver=resolver)
    path = source(tmp_path / "in.vcf", build, ref, alts, shape=shape)
    report = analyze(root, path, tmp_path / "report.json", build)
    expected = set() if resolver == "gnomad" and build == "GRCh37" else {RS, OTHER}
    gw = findings(report, "gwas")
    assert {a["rsid"] for a in gw} == expected, (
        "Riskless rows observe binding, not strand inference"
    )
    assert all(a["genotype_match"] == "GA/GT" for a in gw)
    full(report)


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("ids", [(RS, OTHER), (RS, "."), ("tag;" + RS.upper(), OTHER)])
@pytest.mark.parametrize("reverse", [False, True])
def test_indel_written_and_recovered_ids_roundtrip_with_auto_build(tmp_path, build, ids, reverse):
    ref, alts = FAMILIES["insertions"]
    root = data(tmp_path / "data", ref, alts)
    path = source(tmp_path / "in.vcf", build, ref, alts, ids=ids, reverse=reverse)
    out = tmp_path / "annotated.vcf"
    first = analyze(
        root, path, tmp_path / "first.json", build, auto=True, extra=("--vcf-out", out)
    )
    rows = [line.split("\t") for line in out.read_text().splitlines() if not line.startswith("#")]
    own = [r for r in rows if r[1] == str(POS[build])]
    assert {r[4]: r[2] for r in own} == dict(zip(alts, (RS, OTHER), strict=True))
    assert "ALLELIX_ALT_RSID" not in out.read_text()
    for r in own:
        original = ids[alts.index(r[4])]
        if original != r[2]:
            assert "ALLELIX_ORIGINAL_ID=" in r[7]
    second = analyze(root, out, tmp_path / "second.json", build, auto=True)
    assert signature(first) == signature(second)
    assert first["input"]["vcf_quality"] == second["input"]["vcf_quality"]
    assert first["report_warnings"] == second["report_warnings"]
    full(first)
    full(second)


@pytest.mark.parametrize("build,indexed", [("GRCh37", False), ("GRCh38", False), ("GRCh38", True)])
@pytest.mark.parametrize("shape", ["vt", "merged"])
def test_extract_indel_full_call_under_both_ids(tmp_path, monkeypatch, build, indexed, shape):
    ref, alts = FAMILIES["insertions"]
    root = data(tmp_path / "data", ref, alts, resolver="both")
    path = source(tmp_path / "in.vcf", build, ref, alts, shape=shape)
    cells, _ = extract(root, path, build, [RS, OTHER], monkeypatch, indexed=indexed, auto=True)
    assert {cells[r][3] for r in (RS, OTHER)} == {"GA/GT"}


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("family", FAMILIES)
def test_merged_indel_roundtrip_re_resolves_with_the_same_caches(tmp_path, build, family):
    ref, alts = FAMILIES[family]
    root = data(tmp_path / "data", ref, alts)
    path = source(tmp_path / "in.vcf", build, ref, alts, shape="merged")
    out = tmp_path / "annotated.vcf"
    first = analyze(
        root, path, tmp_path / "first.json", build, auto=True, extra=("--vcf-out", out)
    )
    second = analyze(root, out, tmp_path / "second.json", build, auto=True)
    assert signature(first) == signature(second)
    assert {a["rsid"] for a in findings(first, "gwas")} == {RS, OTHER}
    assert "ALLELIX_ALT_RSID" not in out.read_text(), "Q2 still applies to indels"
    assert first["schema_version"] == second["schema_version"] == "17"
    full(first)
    full(second)


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_compatible_padding_at_one_pos_uses_the_merged_sequence_frame(tmp_path, build):
    # G>GA and GA>GAT at the same POS. In the common GA frame the first
    # ALT is GAA; the second is GAT. No reference fetch or left alignment.
    ref, alts = "GA", ("GAA", "GAT")
    root = data(tmp_path / "data", ref, alts)
    merged = source(tmp_path / "merged.vcf", build, ref, alts, shape="merged")
    split = source(
        tmp_path / "split.vcf",
        build,
        ref,
        alts,
        rows=[
            ("G", "GA", ".", "1/0", "PASS", "."),
            ("GA", "GAT", ".", "0/1", "PASS", "."),
        ],
    )
    control = analyze(root, merged, tmp_path / "merged.json", build)
    report = analyze(root, split, tmp_path / "split.json", build)
    assert {a["genotype_match"] for a in findings(control, "clinvar")} == {"GAA/GAT"}
    assert signature(report) == signature(control)
    full(report)
