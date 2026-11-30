"""Two bound rsIDs do not erase the person's complete two-ALT genotype (Route B)."""

import json
import sqlite3
from contextlib import closing

import pytest
from split_site_28_helpers import analyze, data, extract, source
from synthetic_call_fixtures import OTHER, POS, RS, findings, warning

from allelix.annotators.clinvar import clinvar_db_filename

BUILDS = ("GRCh37", "GRCh38")


def _full(report):
    assert report["input"]["total_variants"] == 3, "Two flanks and one person-level call"
    q = report["input"]["vcf_quality"]
    assert q["half_calls"] == q["split_site_half_calls"] == 0
    assert not warning(report, "split_site_calls")


def _sig(report):
    return sorted(json.dumps(a, sort_keys=True) for a in report["annotations"])


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("shape", ["split", "half", "phased", "phased_half", "merged"])
@pytest.mark.parametrize("names", ["position", "written", "mixed"])
def test_each_alt_keeps_its_binding_but_all_findings_keep_the_full_genotype(
    tmp_path, build, shape, names
):
    root = data(tmp_path / "data", [(RS, "A"), (OTHER, "T")])
    ids = {"position": (".", "."), "written": (RS, OTHER), "mixed": (RS, ".")}[names]
    if shape == "merged":
        # A single ID cannot encode two bindings; Q2 re-resolves this unchanged by position.
        ids = (".", ".")
    path = source(tmp_path / "in.vcf", build, shape, ids)
    report, _ = analyze(root, path, tmp_path / "out.json", build)
    cv = findings(report, "clinvar")
    assert len(cv) == 2, "One ClinVar finding per carried ALT, no duplicate views"
    assert {(a["rsid"], a["alt"], a["genotype_match"], a["zygosity"]) for a in cv} == {
        (RS, "A", "AT", "heterozygous"),
        (OTHER, "T", "AT", "heterozygous"),
    }
    gw = findings(report, "gwas")
    assert len(gw) == 2, "One GWAS risk finding per bound rsID"
    assert {(a["rsid"], a["alt"], a["genotype_match"], a["zygosity"]) for a in gw} == {
        (RS, "A", "AT", "heterozygous"),
        (OTHER, "T", "AT", "heterozygous"),
    }
    assert not findings(report, "pharmgkb") and not findings(report, "snpedia")
    _full(report)


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("shape", ["split", "merged"])
@pytest.mark.parametrize("auto", [False, True])
def test_split_and_merged_roundtrip_with_the_same_caches_without_a_second_id_field(
    tmp_path, build, shape, auto
):
    root = data(tmp_path / "data", [(RS, "A"), (OTHER, "T")])
    path = source(tmp_path / "in.vcf", build, shape, (".", "."), reverse=shape == "split")
    out = tmp_path / "annotated.vcf"
    first, _ = analyze(
        root, path, tmp_path / "first.json", build, auto=auto, extra=("--vcf-out", out)
    )
    text = out.read_text()
    assert "ALLELIX_ALT_RSID" not in text, (
        "Q2: CSQ owns future per-ALT IDs; add no duplicate field"
    )
    rows = [r.split("\t") for r in text.splitlines() if not r.startswith("#")]
    site = [r for r in rows if r[1] == str(POS[build])]
    if shape == "split":
        assert {r[4]: r[2] for r in site} == {"A": RS, "T": OTHER}
        assert all("ALLELIX_ORIGINAL_ID=" in r[7] for r in site)
    reread, _ = analyze(root, out, tmp_path / "reread.json", build, auto=auto)
    assert _sig(first) == _sig(reread)
    assert first["input"]["total_variants"] == reread["input"]["total_variants"]
    assert first["input"]["vcf_quality"] == reread["input"]["vcf_quality"]
    assert first["report_warnings"] == reread["report_warnings"]
    _full(first)


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("shape", ["split", "merged"])
@pytest.mark.parametrize("binding", ["same", "one", "none"])
def test_one_or_no_owner_controls_and_provisional_q1(tmp_path, build, shape, binding):
    bindings = {"same": [(RS, "A"), (RS, "C")], "one": [(RS, "A")], "none": []}[binding]
    root = data(tmp_path / "data", bindings, genotype="AC")
    path = source(tmp_path / "in.vcf", build, shape, (".", "."), alts="AC")
    report, _ = analyze(root, path, tmp_path / "out.json", build)
    _full(report)
    if binding == "none":
        assert not report["annotations"]
    else:
        assert findings(report, "gwas")
        control_path = source(tmp_path / "named.vcf", build, "merged", (RS, RS), alts="AC")
        control, _ = analyze(root, control_path, tmp_path / "named.json", build)
        for src in ("clinvar", "gwas", "pharmgkb", "snpedia"):
            assert findings(report, src) == findings(control, src), (binding, src)
            assert all(
                a["genotype_match"] == "AC" and a["rsid"] == RS for a in findings(report, src)
            )
        assert findings(report, "pharmgkb"), "The full-call control must reach a genotype source"


@pytest.mark.parametrize("build,indexed", [("GRCh37", False), ("GRCh38", False), ("GRCh38", True)])
@pytest.mark.parametrize("shape", ["split", "merged"])
@pytest.mark.parametrize("auto", [False, True])
def test_extract_shows_the_person_genotype_under_each_bound_id(
    tmp_path, monkeypatch, build, indexed, shape, auto
):
    root = data(tmp_path / "data", [(RS, "A"), (OTHER, "T")])
    path = source(tmp_path / "in.vcf", build, shape, (".", "."))
    cells, _ = extract(root, path, build, [RS, OTHER], monkeypatch, indexed=indexed, auto=auto)
    assert {cells[r][3] for r in (RS, OTHER)} <= {"A/T", "T/A"}


def _drop_grch37(root, rsid, resolver):
    if resolver == "clinvar":
        with closing(sqlite3.connect(root / clinvar_db_filename("GRCh37"))) as c, c:
            assert c.execute("DELETE FROM clinvar_variants WHERE rsid=?", (rsid,)).rowcount
    else:
        with closing(sqlite3.connect(root / "rsid_identity.sqlite")) as c, c:
            # Its GRCh38 placement stays at the site; only the GRCh37 one moves away.
            moved = c.execute("UPDATE rsid_identity SET pos37=pos37+1000 WHERE rsid=?", (rsid,))
            assert moved.rowcount


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("resolver", ["clinvar", "identity", "gnomad"])
def test_binding_without_an_identity_table_never_borrows_grch38_for_grch37(
    tmp_path, build, resolver
):
    root = data(tmp_path / "data", [(RS, "A"), (OTHER, "T")], resolver=resolver)
    # A risk allele needs identity's strand evidence, even for a written ID.
    # Keep that released abstention separate from the routing contract below.
    written = source(tmp_path / "written.vcf", build, "merged", (RS, RS))
    control, _ = analyze(root, written, tmp_path / "written.json", build)
    assert bool(findings(control, "gwas")) == (resolver == "identity")
    # Risk-unspecified rows expose rsID routing without promising a strand reading.
    with closing(sqlite3.connect(root / "gwas.sqlite")) as conn, conn:
        conn.execute("UPDATE gwas_associations SET risk_allele=NULL")
    eligible, _ = analyze(root, written, tmp_path / "eligible.json", build)
    # Each ALT keeps its own name: T is OTHER wherever a source of this build places it.
    # gnomAD holds GRCh38 positions only, so a GRCh37 run has no name for T from it.
    borrowed = resolver == "gnomad" and build == "GRCh37"
    assert {a["rsid"] for a in findings(eligible, "gwas")} == ({RS} if borrowed else {RS, OTHER})
    path = source(tmp_path / "in.vcf", build, "merged", (".", "."))
    report, _ = analyze(root, path, tmp_path / "out.json", build)
    expected = set() if resolver == "gnomad" and build == "GRCh37" else {RS, OTHER}
    assert {a["rsid"] for a in findings(report, "gwas")} == expected
    assert all(a["alt"] == "" for a in findings(report, "gwas"))
    if resolver == "clinvar":
        assert {(a["rsid"], a["alt"]) for a in findings(report, "clinvar")} == {
            (RS, "A"),
            (OTHER, "T"),
        }
    _full(report)
    if build == "GRCh37" and not borrowed:
        # OTHER came from a GRCh37 source: without its GRCh37 ClinVar row, or with its
        # GRCh37 placement moved away, it is gone, though every GRCh38 source still places it.
        _drop_grch37(root, OTHER, resolver)
        alone, _ = analyze(root, written, tmp_path / "alone.json", build)
        assert {a["rsid"] for a in findings(alone, "gwas")} == {RS}


def test_schema_16_is_written_and_read_as_the_one_28_schema(tmp_path):
    from allelix.reports.diff import load_previous_report

    root = data(tmp_path / "data", [(RS, "A")], genotype="AC")
    path = source(tmp_path / "in.vcf", "GRCh38", "split", (RS, RS), alts="AC")
    report, _ = analyze(root, path, tmp_path / "out.json", "GRCh38")
    assert report["schema_version"] == "16"
    assert load_previous_report(tmp_path / "out.json")["schema_version"] == "16"
