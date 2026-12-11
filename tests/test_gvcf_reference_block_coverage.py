# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""End-to-end tests for gVCF SNV reference-block coverage and identity precedence (ADR-0075)."""

from __future__ import annotations

import json
from typing import TYPE_CHECKING

import pytest
from click.testing import CliRunner
from test_annotation_parity_and_named_disclosures import _identity
from validated_call_helpers import (
    BUILDS,
    POSITIONS,
    RSID,
    SOURCES,
    analyze,
    reference_effect,
    sql,
    warning_count,
)

from allelix.cli import main
from allelix.parsers.vcf import VcfParser
from allelix.reports.json_report import SCHEMA_VERSION, render_json

if TYPE_CHECKING:
    from pathlib import Path

_LENGTHS = {"GRCh37": 249250621, "GRCh38": 248956422}


def _write_gvcf(path: Path, build: str, rows: list[str], *, extra_header: str = "") -> Path:
    header = (
        "##fileformat=VCFv4.2\n"
        '##ALT=<ID=NON_REF,Description="Represents any possible alternative allele">\n'
        f"##contig=<ID=1,length={_LENGTHS[build]}>\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="Block end">\n'
        '##INFO=<ID=BLOCKAVG_min30p3a,Number=0,Type=Flag,Description="DRAGEN block">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        '##FORMAT=<ID=GQX,Number=1,Type=Integer,Description="DRAGEN GQX">\n'
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">\n'
        '##FORMAT=<ID=GP,Number=3,Type=Float,Description="Genotype probabilities">\n'
        + extra_header
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    path.write_text(header + "\n".join(rows) + "\n", encoding="utf-8")
    return path


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize(
    "caller,alt,info_tpl,fmt,sample",
    [
        ("gatk", "<NON_REF>", "END={end}", "GT:DP:GQ:MIN_DP", "0/0:25:45:18"),
        ("deepvariant", "<*>", "END={end}", "GT:GQ:MIN_DP", "0/0:35:15"),
        ("dragen", "<NON_REF>", "END={end};BLOCKAVG_min30p3a", "GT:GQ:GQX:DP", "0/0:40:30:22"),
        ("alt_dot", ".", "END={end}", "GT:GQ:DP", "0/0:40:20"),
    ],
)
def test_passing_gvcf_blocks_annotate_interior_snv_across_all_sources(
    tmp_path: Path,
    build: str,
    caller: str,
    alt: str,
    info_tpl: str,
    fmt: str,
    sample: str,
) -> None:
    """Interior SNV targets in GATK, DeepVariant, DRAGEN, and ALT=. blocks reach every source."""
    data = tmp_path / "data"
    pos = reference_effect(data, build)
    info = info_tpl.format(end=pos + 50)
    gvcf = _write_gvcf(
        tmp_path / f"{caller}.g.vcf",
        build,
        [f"1\t{pos - 50}\t.\tA\t{alt}\t.\tPASS\t{info}\t{fmt}\t{sample}"],
    )
    result = analyze(data, gvcf, build, SOURCES)
    assert {a.source for a in result.annotations} == set(SOURCES)
    assert result.vcf_quality is not None
    assert result.vcf_quality.gvcf_block_target_calls == 1
    assert result.vcf_quality.gvcf_block_low_quality_targets == 0


@pytest.mark.parametrize(
    "case,alt,info_tpl,fmt,sample,min_gq,expect_pass",
    [
        ("missing_gq_fails_closed", "<NON_REF>", "END={end}", "GT:GQ:DP", "0/0:.:20", 20, False),
        ("missing_gq_ok_when_min_gq_0", "<NON_REF>", "END={end}", "GT:GQ:DP", "0/0:.:20", 0, True),
        ("missing_dp_fails_closed", "<NON_REF>", "END={end}", "GT:GQ", "0/0:50", 20, False),
        ("min_dp_zero_fails_closed", "<*>", "END={end}", "GT:GQ:MIN_DP", "0/0:50:0", 20, False),
        (
            "min_dp_zero_beats_dp",
            "<NON_REF>",
            "END={end}",
            "GT:GQ:MIN_DP:DP",
            "0/0:50:0:20",
            20,
            False,
        ),
        (
            "gqx_below_floor_fails",
            "<NON_REF>",
            "END={end}",
            "GT:GQ:GQX:DP",
            "0/0:50:10:20",
            20,
            False,
        ),
        ("gqx_dot_uses_gq", "<NON_REF>", "END={end}", "GT:GQ:GQX:DP", "0/0:50:.:20", 20, True),
        ("one_bp_non_ref_no_end_fails", "<NON_REF>", ".", "GT:GQ", "0/0:50", 20, False),
        ("one_bp_non_ref_no_end_passes", "<NON_REF>", ".", "GT:GQ:DP", "0/0:50:20", 20, True),
    ],
)
def test_block_only_fail_closed_quality_gate(
    tmp_path: Path,
    case: str,
    alt: str,
    info_tpl: str,
    fmt: str,
    sample: str,
    min_gq: int,
    expect_pass: bool,
) -> None:
    """Block-only quality gate fails closed on missing/zero GQ, GQX, MIN_DP, and DP."""
    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    start = pos if info_tpl == "." else pos - 10
    info = info_tpl.format(end=pos + 10)
    gvcf = _write_gvcf(
        tmp_path / f"{case}.g.vcf",
        "GRCh37",
        [f"1\t{start}\t.\tG\t{alt}\t.\tPASS\t{info}\t{fmt}\t{sample}"],
    )
    result = analyze(data, gvcf, "GRCh37", ("pharmgkb",), parser=VcfParser(min_gq=min_gq))
    assert result.vcf_quality is not None
    if expect_pass:
        assert len(result.annotations) == 1
        assert result.vcf_quality.gvcf_block_target_calls == 1
        assert result.vcf_quality.gvcf_block_low_quality_targets == 0
    else:
        assert result.annotations == []
        assert result.vcf_quality.gvcf_block_target_calls == 0
        assert result.vcf_quality.gvcf_block_low_quality_targets == 1


def test_imputed_gt_ds_gp_variant_rows_unaffected_by_block_gate(tmp_path: Path) -> None:
    """Block-only gate never rejects imputed 0/1 or 1/1 rows lacking GQ/DP."""
    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    sql(data, "pharmgkb.sqlite", "UPDATE pharmgkb_annotations SET genotype='AG'")
    vcf = _write_gvcf(
        tmp_path / "imputed.vcf",
        "GRCh37",
        [f"1\t{pos}\t{RSID}\tG\tA\t.\tPASS\t.\tGT:DS:GP\t0/1:1.0:0.0,1.0,0.0"],
    )
    result = analyze(data, vcf, "GRCh37", ("pharmgkb",))
    assert len(result.annotations) == 1


def test_anchor_ref_mismatch_and_non_snv_abstain_in_gvcf_blocks(tmp_path: Path) -> None:
    """Anchor target == POS abstains on REF mismatch; indels inside blocks never emit."""
    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    # Anchor REF is C instead of identity REF G -> must abstain.
    mismatch = _write_gvcf(
        tmp_path / "mismatch.g.vcf",
        "GRCh37",
        [f"1\t{pos}\t.\tC\t<NON_REF>\t.\tPASS\tEND={pos + 20}\tGT:GQ:DP\t0/0:50:20"],
    )
    res_mis = analyze(data, mismatch, "GRCh37", ("pharmgkb", "snpedia", "gwas"))
    assert res_mis.annotations == []
    assert res_mis.vcf_quality is not None
    assert res_mis.vcf_quality.gvcf_block_target_calls == 0

    # Replace identity placement with an indel (GA>G): block must abstain.
    (data / "rsid_identity.sqlite").unlink()
    _identity(
        data,
        [(RSID, "1", POSITIONS["GRCh37"], "GA", "G", POSITIONS["GRCh38"], "GA", "G", 0)],
    )
    indel_gvcf = _write_gvcf(
        tmp_path / "indel.g.vcf",
        "GRCh37",
        [f"1\t{pos - 10}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 10}\tGT:GQ:DP\t0/0:50:20"],
    )
    res_indel = analyze(data, indel_gvcf, "GRCh37", ("pharmgkb", "snpedia", "gwas"))
    assert res_indel.annotations == []


def test_physical_variant_with_foreign_rsid_still_blocks_gvcf_block(tmp_path: Path) -> None:
    """Overlapping non-ref call blocks 0/0 block even if its written rsID fails ADR-0063."""
    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    foreign = "rs900999001"
    # Add foreign rsID placed elsewhere on GRCh37.
    sql(
        data,
        "rsid_identity.sqlite",
        "INSERT INTO rsid_identity VALUES (?,?,?,?,?,?,?,?,?)",
        (foreign, "1", pos + 50000, "C", "T", POSITIONS["GRCh38"] + 50000, "C", "T", 0),
    )
    gvcf = _write_gvcf(
        tmp_path / "override.g.vcf",
        "GRCh37",
        [
            f"1\t{pos - 20}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 20}\tGT:GQ:DP\t0/0:50:20",
            f"1\t{pos}\t{foreign}\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:20",
        ],
    )
    result = analyze(data, gvcf, "GRCh37", ("pharmgkb", "snpedia", "gwas"))
    assert result.annotations == []
    assert warning_count(result, "identity_locus_conflict") == 1
    assert result.vcf_quality is not None
    assert result.vcf_quality.gvcf_block_target_calls == 0


@pytest.mark.parametrize("padded", [False, True], ids=["single-base", "padded"])
@pytest.mark.parametrize("with_unnamed_sibling", [False, True], ids=["alone", "unnamed-sibling"])
def test_explicit_00_foreign_rsid_never_rescued_by_site_sibling_or_block(
    tmp_path: Path, padded: bool, with_unnamed_sibling: bool
) -> None:
    """Explicit 0/0 with foreign rsID fails ADR-0063 with zero fallback rescue."""
    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    foreign = "rs900999002"
    sql(
        data,
        "rsid_identity.sqlite",
        "INSERT INTO rsid_identity VALUES (?,?,?,?,?,?,?,?,?)",
        (foreign, "1", pos + 50000, "C", "T", POSITIONS["GRCh38"] + 50000, "C", "T", 0),
    )
    rows = [
        f"1\t{pos - 20}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 20}\tGT:GQ:DP\t0/0:50:20",
    ]
    if padded:
        rows.append(f"1\t{pos - 1}\t{foreign}\tCG\tCA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20")
    else:
        rows.append(f"1\t{pos}\t{foreign}\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20")
    if with_unnamed_sibling:
        rows.append(f"1\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20")
    gvcf = _write_gvcf(tmp_path / "foreign00.g.vcf", "GRCh37", rows)
    result = analyze(data, gvcf, "GRCh37", ("pharmgkb", "snpedia", "gwas"))
    assert result.annotations == []
    assert warning_count(result, "identity_locus_conflict") == 1


def test_haploid_block_and_contradictory_calls_scoped_to_unblocked_targets(tmp_path: Path) -> None:
    """Haploid block preserves ploidy; adjacent non-target diploid calls never trigger warnings."""
    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    gvcf = _write_gvcf(
        tmp_path / "haploid.g.vcf",
        "GRCh37",
        [
            # Haploid block covering target `pos` plus non-target `pos + 5`
            f"1\t{pos - 10}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 10}\tGT:GQ:DP\t0:50:20",
            # Diploid variant at non-target `pos + 5` inside the same block interval
            f"1\t{pos + 5}\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:20",
        ],
    )
    result = analyze(data, gvcf, "GRCh37", ("pharmgkb",))
    assert len(result.annotations) == 1
    assert result.annotations[0].genotype_match == "G"
    assert warning_count(result, "contradictory_calls") == 0


def test_gvcf_end_block_never_stamped_in_vcf_out_and_json_v19_counters(tmp_path: Path) -> None:
    """Multi-kb END= blocks stay unstamped in --vcf-out while JSON v19 records block counters."""
    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    gvcf = _write_gvcf(
        tmp_path / "out.g.vcf",
        "GRCh37",
        [f"1\t{pos - 500}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 500}\tGT:GQ:DP\t0/0:50:20"],
    )
    (data / "config.toml").write_text(
        "[sources]\nclinvar = true\npharmgkb = true\nsnpedia = true\ngwas = true\n"
        "rsid_identity = true\n",
        encoding="utf-8",
    )
    out_json = tmp_path / "report.json"
    out_vcf = tmp_path / "annotated.vcf"
    run = CliRunner().invoke(
        main,
        [
            "analyze",
            str(gvcf),
            "--data-dir",
            str(data),
            "--no-update",
            "--build",
            "grch37",
            "--min-magnitude",
            "0",
            "--gwas-min-magnitude",
            "0",
            "--output",
            str(out_json),
            "--vcf-out",
            str(out_vcf),
        ],
    )
    assert run.exit_code == 0, run.output
    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert payload["schema_version"] == SCHEMA_VERSION == "19"
    assert payload["input"]["vcf_quality"]["gvcf_block_target_calls"] == 1
    assert payload["input"]["vcf_quality"]["gvcf_block_low_quality_targets"] == 0
    assert {a["source"] for a in payload["annotations"]} == set(SOURCES)
    data_lines = [
        line
        for line in out_vcf.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]
    assert len(data_lines) == 1
    assert "ALLELIX_" not in data_lines[0]
    # Verify render_json roundtrip cleanly
    render_json(analyze(data, gvcf, "GRCh37", SOURCES), output_path=tmp_path / "direct.json")


def test_gvcf_block_internal_edges_and_panel_mt_exclusions(tmp_path: Path) -> None:
    """Cover duplicate FORMAT tags, non-leading GT, unsorted sweep, REF=N, and MT panel blocks."""
    from array import array

    from allelix.parsers.vcf import (
        _block_format_layout,
        _block_low_confidence_fast,
        _BlockTargetSweep,
        _hom_ref_gt_info,
    )

    for dup_fmt in ("GT:GT", "GT:GQ:GQ", "GT:GQX:GQX", "GT:MIN_DP:MIN_DP", "GT:DP:DP"):
        assert _block_format_layout(dup_fmt) is None
    dup_cols = [
        "1",
        "100",
        ".",
        "A",
        "<NON_REF>",
        ".",
        "PASS",
        "END=110",
        "GT:GQ:GQ:DP",
        "0/0:40:40:10",
    ]
    assert _block_low_confidence_fast(dup_cols, 0, min_gq=20) is False

    non_leading = [
        "1",
        "100",
        ".",
        "A",
        "<NON_REF>",
        ".",
        "PASS",
        "END=110",
        "GQ:GT:DP",
        "40:0/0:10",
    ]
    assert _hom_ref_gt_info(non_leading, 0) == (True, False)
    het_cols = ["1", "100", ".", "A", "G,<NON_REF>", ".", "PASS", ".", "GT:GQ:DP", "0/1:40:10"]
    assert _hom_ref_gt_info(het_cols, 0) == (False, False)

    sweep = _BlockTargetSweep({"1": array("q", [100, 150, 200])})
    assert sweep.find_range("2", 10, 20)[2:] == (0, 0)  # empty target chrom
    assert sweep.find_range("1", 100, 160)[2:] == (0, 2)
    assert sweep.find_range("2", 10, 20)[2:] == (0, 0)
    # Re-entering chrom 1 marks sweep unsorted and uses bisect_left with multi-hit loop.
    assert sweep.find_range("1", 90, 210)[2:] == (0, 3)

    # REF=N at anchor target == POS abstains; MT and UCSC chrM panel blocks record exact reasons.
    gvcf = tmp_path / "mt_and_n.g.vcf"
    gvcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t100\t.\tN\t<NON_REF>\t.\tPASS\tEND=105\tGT:GQ:DP\t0/0:50:20\n"
        "chrM\t500\t.\tA\t<NON_REF>\t.\tPASS\tEND=520\tGT:GQ:DP\t0/0:50:20\n"
        "MT\t600\t.\tG\t<NON_REF>\t.\tPASS\tEND=620\tGT:GQ:DP\t0/0:50:20\n",
        encoding="utf-8",
    )
    parser = VcfParser(min_gq=20)
    parser.watch_reference_targets(
        {}, block_loci={"1": array("q", [100]), "MT": array("q", [500, 600])}
    )
    parser.watch_panel(
        frozenset({"rs_n_snv", "rs_ucsc_snv", "rs_ucsc_indel", "rs_mt_snv", "rs_mt_indel"}),
        {
            "rs_n_snv": frozenset({("1", 100, "A")}),
            "rs_ucsc_snv": frozenset({("MT", 500, "A")}),
            "rs_ucsc_indel": frozenset({("MT", 500, "AT")}),
            "rs_mt_snv": frozenset({("MT", 600, "G")}),
            "rs_mt_indel": frozenset({("MT", 600, "GT")}),
            "rs_ignored": frozenset({("1", 100, "A")}),
        },
        skip_mt=True,
    )
    list(parser.parse(gvcf))
    assert "1" not in parser.gvcf_block_hits
    assert parser.panel_observations["rs_mt_snv"].reason == "excluded_mt"
    assert parser.panel_observations["rs_mt_indel"].reason == "excluded_mt"
    assert parser.panel_observations["rs_ucsc_snv"].reason == "excluded_mt"
    assert parser.panel_observations["rs_ucsc_indel"].reason == "excluded_mt"
    assert "rs_n_snv" not in parser.panel_observations

    # Also test excluded_ucsc_mito specifically (skip_mt=False with drop_ucsc_mito=True).
    gvcf_ucsc = tmp_path / "ucsc_mito.g.vcf"
    gvcf_ucsc.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chrM,length=16571>\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chrM\t500\t.\tA\t<NON_REF>\t.\tPASS\tEND=520\tGT:GQ:DP\t0/0:50:20\n",
        encoding="utf-8",
    )
    parser_u = VcfParser(min_gq=20)
    parser_u.drop_ucsc_mito = True
    parser_u.watch_reference_targets({}, block_loci={"MT": array("q", [500])})
    parser_u.watch_panel(
        frozenset({"rs_u_snv", "rs_u_indel"}),
        {
            "rs_u_snv": frozenset({("MT", 500, "A")}),
            "rs_u_indel": frozenset({("MT", 500, "AT")}),
        },
        skip_mt=False,
    )
    list(parser_u.parse(gvcf_ucsc))
    assert parser_u.gvcf_block_hits == {}
    assert parser_u.panel_observations["rs_u_snv"].reason == "excluded_ucsc_mito"
    assert parser_u.panel_observations["rs_u_indel"].reason == "excluded_ucsc_mito"


def test_clinvar_interior_block_requires_identity_while_explicit_00_stays_valid(
    tmp_path: Path,
) -> None:
    """ClinVar interior gVCF blocks abstain without SNV identity; explicit 0/0 still emits."""
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases.rsid_identity_loader import RSID_IDENTITY_DB_FILENAME
    from allelix.reports._pipeline import run_analysis

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    id_path = data / RSID_IDENTITY_DB_FILENAME
    id_backup = tmp_path / "rsid_identity.sqlite.bak"
    id_path.rename(id_backup)

    block_gvcf = _write_gvcf(
        tmp_path / "interior_block.g.vcf",
        "GRCh37",
        [f"1\t{pos - 5}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 7}\tGT:GQ:DP\t0/0:45:20"],
    )
    explicit_vcf = _write_gvcf(
        tmp_path / "explicit.vcf",
        "GRCh37",
        [f"1\t{pos}\t{RSID}\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:45:20"],
    )

    # Without rsid_identity: interior block MUST abstain; explicit 0/0 STILL emits G/G.
    with ClinVarAnnotator(data, builds=("GRCh37",)) as cv:
        res_no_id = run_analysis(block_gvcf, VcfParser(), [cv], build_override="GRCh37")
        res_explicit = run_analysis(explicit_vcf, VcfParser(), [cv], build_override="GRCh37")
    assert res_no_id.annotations == []
    assert res_no_id.vcf_quality is not None
    assert res_no_id.vcf_quality.reference_carried_calls == 0
    assert res_no_id.vcf_quality.gvcf_block_target_calls == 0
    assert len(res_explicit.annotations) == 1
    assert res_explicit.annotations[0].genotype_match == "GG"
    assert res_explicit.vcf_quality is not None
    assert res_explicit.vcf_quality.reference_carried_calls == 1

    # With rsid_identity SNV at pos: interior block emits G/G and counts 1 validated target.
    id_backup.rename(id_path)
    with ClinVarAnnotator(data, builds=("GRCh37",)) as cv, RsidIdentityAnnotator(data) as ident:
        res_with_id = run_analysis(
            block_gvcf, VcfParser(), [cv], build_override="GRCh37", identity=ident
        )
    assert len(res_with_id.annotations) == 1
    assert res_with_id.annotations[0].genotype_match == "GG"
    assert res_with_id.vcf_quality is not None
    assert res_with_id.vcf_quality.reference_carried_calls == 1
    assert res_with_id.vcf_quality.gvcf_block_target_calls == 1


@pytest.mark.parametrize(
    "block_first", [True, False], ids=["low_block_first", "explicit_00_first"]
)
def test_low_quality_block_never_suppresses_passing_explicit_00(
    tmp_path: Path, block_first: bool
) -> None:
    """Failed block quality stays local and never suppresses passing explicit 0/0 or HV states."""
    from allelix.parsers.vcf import REFERENCE

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    low_block = f"1\t{pos - 5}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 7}\tGT:GQ:DP\t0/0:3:20"
    explicit_00 = f"1\t{pos}\t{RSID}\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:45:9"
    rows = [low_block, explicit_00] if block_first else [explicit_00, low_block]
    gvcf = _write_gvcf(tmp_path / f"order_{block_first}.g.vcf", "GRCh37", rows)

    res = analyze(
        data,
        gvcf,
        "GRCh37",
        ("clinvar", "pharmgkb", "snpedia", "gwas"),
        high_value_rsids=frozenset({RSID}),
    )
    assert {a.source for a in res.annotations} == {"clinvar", "pharmgkb", "snpedia", "gwas"}
    assert all(a.genotype_match == "GG" for a in res.annotations)
    assert res.high_value_vcf_states is not None
    assert res.high_value_vcf_states[RSID] == (REFERENCE, "")
    assert res.vcf_quality is not None
    assert res.vcf_quality.gvcf_block_low_quality_targets == 1

    # Passing block + overlapping low-GQ block also keeps REFERENCE in high_value_states.
    pass_block = f"1\t{pos - 3}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 5}\tGT:GQ:DP\t0/0:45:20"
    b_rows = [low_block, pass_block] if block_first else [pass_block, low_block]
    b_gvcf = _write_gvcf(tmp_path / f"block_order_{block_first}.g.vcf", "GRCh37", b_rows)
    res_b = analyze(
        data,
        b_gvcf,
        "GRCh37",
        ("clinvar",),
        high_value_rsids=frozenset({RSID}),
    )
    assert res_b.high_value_vcf_states is not None
    assert res_b.high_value_vcf_states[RSID] == (REFERENCE, "")


def test_padded_foreign_rsid_at_trailing_padding_blocks_unnamed_sibling_and_block(
    tmp_path: Path,
) -> None:
    """ACG>ATG 0/0 carrying rs2 at trailing padding pos+1 is foreign and blocks pos."""
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    other_rsid = "rs700102"
    rows = build_identity_rows(
        {
            RSID: [(RSID, "1", pos, "C", ("T",))],
            other_rsid: [(other_rsid, "1", pos + 1, "G", ("A",))],
        },
        {
            RSID: [(RSID, "1", POSITIONS["GRCh38"], "C", ("T",))],
            other_rsid: [(other_rsid, "1", POSITIONS["GRCh38"] + 1, "G", ("A",))],
        },
    )
    write_identity_db(
        rows,
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    gvcf = _write_gvcf(
        tmp_path / "padded_trailing_foreign.g.vcf",
        "GRCh37",
        [
            f"1\t{pos - 6}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 10}\tGT:GQ:DP\t0/0:50:20",
            f"1\t{pos - 1}\t{other_rsid}\tACG\tATG\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20",
            f"1\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20",
        ],
    )
    res = analyze(data, gvcf, "GRCh37", ("pharmgkb", "snpedia", "gwas"))
    assert res.annotations == []
    assert warning_count(res, "identity_locus_conflict") >= 1


def test_panel_coverage_build_swapped_snv_and_spanning_del_veto(tmp_path: Path) -> None:
    """Build-swapped SNV self-pairs classify as SNV; spanning <DEL> veto retains NO_CALL."""
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db
    from allelix.parsers.vcf import NO_CALL
    from allelix.reports._pipeline import _snv_placements_from_rows

    data = tmp_path / "data"
    data.mkdir()
    rows = build_identity_rows(
        {
            "rs800001": [("rs800001", "1", 105, "A", ("G",))],
            "rs800002": [("rs800002", "1", 205, "AT", ("A",))],
        },
        {
            "rs800001": [("rs800001", "1", 1105, "G", ("A",))],
            "rs800002": [("rs800002", "1", 1205, "AT", ("A",))],
        },
    )
    write_identity_db(
        rows,
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    wanted = frozenset({"rs800001", "rs800002"})
    with RsidIdentityAnnotator(data) as identity:
        id_map = identity.placements(wanted)
    snvs37 = _snv_placements_from_rows(id_map, wanted, "GRCh37")
    snvs38 = _snv_placements_from_rows(id_map, wanted, "GRCh38")
    assert snvs37 == {"rs800001": frozenset({("1", 105, "A")})}
    assert snvs38 == {"rs800001": frozenset({("1", 1105, "G")})}

    # Passing block across panel pos 105 vetoed by carried <DEL> at 101..108 -> NO_CALL,
    # even when an explicit 0/0 at pos 105 appears before or after the <DEL>.
    block_row = "1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=120\tGT:GQ:DP\t0/0:50:20"
    del_row = "1\t101\t.\tC\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=108\tGT:GQ:DP\t0/1:50:20"
    explicit_row = "1\t105\trs800001\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    for name, rows_case in [
        ("block_then_del", [block_row, del_row]),
        ("block_del_explicit", [block_row, del_row, explicit_row]),
        ("explicit_block_del", [explicit_row, block_row, del_row]),
        ("del_explicit", [del_row, explicit_row]),
        ("explicit_del", [explicit_row, del_row]),
    ]:
        gvcf = _write_gvcf(tmp_path / f"del_veto_{name}.g.vcf", "GRCh37", rows_case)
        parser = VcfParser(min_gq=20)
        parser.watch_panel(
            frozenset({"rs800001"}),
            {"rs800001": frozenset({("1", 105, "A")})},
            snv_placements=snvs37,
        )
        list(parser.parse(gvcf))
        obs = parser.panel_observations.get("rs800001")
        assert obs is not None, name
        assert obs.state == NO_CALL, name
        assert obs.genotype is None, name
        assert obs.reason == "reference_block_or_symbolic", name


def test_single_record_block_classification_min_dp_and_overlong_gq_parity(tmp_path: Path) -> None:
    """Fast and slow paths agree on 1-bp <*> without END, MIN_DP=bad, and 310-digit GQ."""
    from array import array

    from allelix.parsers.vcf import _block_low_confidence, _block_low_confidence_fast

    # 1. MIN_DP=bad must fail closed (never fall back to DP=10); MIN_DP=. falls back to DP=10.
    bad_cols = [
        "1",
        "100",
        ".",
        "A",
        "<NON_REF>",
        ".",
        "PASS",
        "END=110",
        "GT:GQ:MIN_DP:DP",
        "0/0:40:bad:10",
    ]
    dot_cols = [
        "1",
        "100",
        ".",
        "A",
        "<NON_REF>",
        ".",
        "PASS",
        "END=110",
        "GT:GQ:MIN_DP:DP",
        "0/0:40:.:10",
    ]
    big_gq = "9" * 310
    big_cols = [
        "1",
        "100",
        ".",
        "A",
        "<NON_REF>",
        ".",
        "PASS",
        "END=110",
        "GT:GQ:DP",
        f"0/0:{big_gq}:10",
    ]
    empty_min_dp_cols = [
        "1",
        "100",
        ".",
        "A",
        "<NON_REF>",
        ".",
        "PASS",
        "END=110",
        "GT:GQ:MIN_DP:DP",
        "0/0:45::10",
    ]
    assert _block_low_confidence({"GQ": "40", "MIN_DP": "bad", "DP": "10"}, 20) is True
    assert _block_low_confidence_fast(bad_cols, 0, 20) is True
    assert _block_low_confidence({"GQ": "45", "MIN_DP": "", "DP": "10"}, 20) is True
    assert _block_low_confidence_fast(empty_min_dp_cols, 0, 20) is True
    assert _block_low_confidence({"GQ": "40", "MIN_DP": ".", "DP": "10"}, 20) is False
    assert _block_low_confidence_fast(dot_cols, 0, 20) is False
    assert _block_low_confidence({"GQ": big_gq, "DP": "10"}, 20) is True
    assert _block_low_confidence_fast(big_cols, 0, 20) is True

    # 2. Single-record fast-vs-slow differential parity.
    for name, row_fast, row_slow in [
        (
            "single_star_no_end",
            "1\t100\t.\tA\t<*>\t.\tPASS\t.\tGT:GQ:DP\t0/0:40:15",
            "1\t100\t.\tA\t<*>\t.\tPASS\t.\tGQ:GT:DP\t40:0/0:15",
        ),
        (
            "min_dp_bad",
            "1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=110\tGT:GQ:MIN_DP:DP\t0/0:40:bad:10",
            "1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=110\tGQ:GT:MIN_DP:DP\t40:0/0:bad:10",
        ),
        (
            "min_dp_empty",
            "1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=110\tGT:GQ:MIN_DP:DP\t0/0:45::10",
            "1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=110\tGQ:GT:MIN_DP:DP\t45:0/0::10",
        ),
        (
            "overlong_gq",
            f"1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=110\tGT:GQ:DP\t0/0:{big_gq}:10",
            f"1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=110\tGQ:GT:DP\t{big_gq}:0/0:10",
        ),
    ]:
        p_fast = _write_gvcf(tmp_path / f"{name}_fast.g.vcf", "GRCh37", [row_fast])
        p_slow = _write_gvcf(tmp_path / f"{name}_slow.g.vcf", "GRCh37", [row_slow])
        pf = VcfParser(min_gq=20)
        ps = VcfParser(min_gq=20)
        for p in (pf, ps):
            p.watch({("1", 100)}, set())
            p.watch_reference_targets({}, block_loci={"1": array("q", [100])})
        assert list(pf.parse(p_fast)) == list(ps.parse(p_slow)) == []
        sf, ss = pf.quality_stats, ps.quality_stats
        assert sf.is_gvcf is ss.is_gvcf is True
        assert sf.gvcf_block_target_calls == ss.gvcf_block_target_calls
        assert sf.gvcf_block_low_quality_targets == ss.gvcf_block_low_quality_targets
        assert sf.reference_record_index == ss.reference_record_index == {}
        assert pf.gvcf_block_hits == ps.gvcf_block_hits
        assert pf.reference_target_blocked == ps.reference_target_blocked


def test_clinvar_block_verifies_target_rsid_and_counts_post_validation(tmp_path: Path) -> None:
    """ClinVar blocks require SNV identity on the target rsID and never count rejected calls."""
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db

    # (a) Target rsID is an indel (G>GA) while a co-located rs2 is an SNV (G>A) -> abstain.
    data_a = tmp_path / "data_a"
    pos = reference_effect(data_a, "GRCh37")
    other = "rs700991"
    rows_a = build_identity_rows(
        {
            RSID: [(RSID, "1", pos, "G", ("GA",))],
            other: [(other, "1", pos, "G", ("A",))],
        },
        {
            RSID: [(RSID, "1", POSITIONS["GRCh38"], "G", ("GA",))],
            other: [(other, "1", POSITIONS["GRCh38"], "G", ("A",))],
        },
    )
    write_identity_db(
        rows_a,
        data_a / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    gvcf = _write_gvcf(
        tmp_path / "colocated.g.vcf",
        "GRCh37",
        [f"1\t{pos - 5}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 5}\tGT:GQ:DP\t0/0:50:20"],
    )
    res_a = analyze(data_a, gvcf, "GRCh37", ("clinvar",))
    assert res_a.annotations == []
    assert res_a.vcf_quality is not None
    assert res_a.vcf_quality.gvcf_block_target_calls == 0

    # (b) Identity places target rsID elsewhere -> abstain and report 0 accepted block targets.
    data_b = tmp_path / "data_b"
    pos_b = reference_effect(data_b, "GRCh37")
    rows_b = build_identity_rows(
        {
            RSID: [(RSID, "1", pos_b + 50000, "G", ("A",))],
            other: [(other, "1", pos_b, "G", ("A",))],
        },
        {
            RSID: [(RSID, "1", POSITIONS["GRCh38"] + 50000, "G", ("A",))],
            other: [(other, "1", POSITIONS["GRCh38"], "G", ("A",))],
        },
    )
    write_identity_db(
        rows_b,
        data_b / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    res_b = analyze(data_b, gvcf, "GRCh37", ("clinvar",))
    assert res_b.annotations == []
    assert res_b.vcf_quality is not None
    assert res_b.vcf_quality.gvcf_block_target_calls == 0


def test_clinvar_padded_foreign_rsid_ref_mismatch_blocks_unnamed_sibling(tmp_path: Path) -> None:
    """Padded foreign 0/0 whose REF disagrees with ClinVar blocks unnamed sibling rescue."""
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    foreign = "rs900999009"
    rows = build_identity_rows(
        {
            RSID: [(RSID, "1", pos, "G", ("A",))],
            foreign: [(foreign, "1", pos + 50000, "C", ("T",))],
        },
        {
            RSID: [(RSID, "1", POSITIONS["GRCh38"], "G", ("A",))],
            foreign: [(foreign, "1", POSITIONS["GRCh38"] + 50000, "C", ("T",))],
        },
    )
    write_identity_db(
        rows,
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    # Padded foreign record at pos-1 has base 'C' at pos (disagrees with ClinVar 'G'),
    # alongside an unnamed explicit 0/0 with matching REF 'G' and a covering passing block.
    gvcf = _write_gvcf(
        tmp_path / "clinvar_padded_foreign_mismatch.g.vcf",
        "GRCh37",
        [
            f"1\t{pos - 6}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 6}\tGT:GQ:DP\t0/0:50:20",
            f"1\t{pos - 1}\t{foreign}\tACG\tATG\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20",
            f"1\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20",
        ],
    )
    res = analyze(data, gvcf, "GRCh37", ("clinvar",))
    assert res.annotations == []
    assert res.vcf_quality is not None
    assert res.vcf_quality.clinvar_ref_mismatches == 1
    assert warning_count(res, "identity_locus_conflict") == 1


@pytest.mark.parametrize("alt", ["<NON_REF>", "<*>", "."])
@pytest.mark.parametrize("info_end", ["END=abc", "END=99"], ids=["corrupt_end", "inverted_end"])
def test_corrupt_or_inverted_block_end_fails_closed(
    tmp_path: Path, alt: str, info_end: str
) -> None:
    """Corrupt END=abc and inverted END<POS never classify as gVCF blocks or emit findings."""
    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    end_field = info_end if info_end == "END=abc" else f"END={pos - 1}"
    alt_tag = {"<NON_REF>": "nonref", "<*>": "star", ".": "dot"}[alt]
    # Plain VCF header (no gVCF header markers) so is_gvcf comes strictly from data rows.
    gvcf = tmp_path / f"bad_end_{alt_tag}_{info_end}.vcf"
    gvcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        f"1\t{pos}\t.\tG\t{alt}\t.\tPASS\t{end_field}\tGT:GQ:DP\t0/0:45:20\n"
    )
    res = analyze(
        data,
        gvcf,
        "GRCh37",
        ("clinvar", "pharmgkb", "snpedia", "gwas"),
        panel_rsids=frozenset({RSID}),
    )
    assert res.annotations == []
    assert res.vcf_quality is not None
    assert res.vcf_quality.is_gvcf is False
    assert res.vcf_quality.gvcf_block_target_calls == 0
    panel = res.panel_coverage([])
    assert panel is not None
    site = {v["rsid"]: v for v in panel["variants"]}[RSID]
    assert site["state"] in ("no_call", "not_on_chip")
    assert site["genotype"] is None


@pytest.mark.parametrize(
    ("pos_delta", "ref", "alts"),
    [
        (0, "G", ("A", "GA")),
        (0, "GT", ("AT", "G")),
        (-1, "CG", ("CA", "C")),
    ],
    ids=["snv_plus_ins", "same_pos_snv_plus_del", "shifted_snv_plus_del"],
)
def test_mixed_snv_and_indel_rsid_excluded_consistently_on_gvcf_blocks(
    tmp_path: Path, pos_delta: int, ref: str, alts: tuple[str, ...]
) -> None:
    """An rsID with SNV + insertion/deletion on the build abstains across block and panel."""
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    rows = build_identity_rows(
        {RSID: [(RSID, "1", pos + pos_delta, ref, alts)]},
        {RSID: [(RSID, "1", POSITIONS["GRCh38"] + pos_delta, ref, alts)]},
    )
    write_identity_db(
        rows,
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    gvcf = _write_gvcf(
        tmp_path / f"mixed_snv_indel_{pos_delta}_{ref}.g.vcf",
        "GRCh37",
        [f"1\t{pos - 5}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos + 5}\tGT:GQ:DP\t0/0:50:20"],
    )
    res = analyze(
        data,
        gvcf,
        "GRCh37",
        ("clinvar", "pharmgkb", "snpedia", "gwas"),
        panel_rsids=frozenset({RSID}),
    )
    assert res.annotations == []
    assert res.vcf_quality is not None
    assert res.vcf_quality.gvcf_block_target_calls == 0
    panel = res.panel_coverage([])
    assert panel is not None
    site = {v["rsid"]: v for v in panel["variants"]}[RSID]
    assert site["state"] == "no_call"
    assert site["genotype"] is None
    assert site["reason"] == "reference_block_or_symbolic"


@pytest.mark.parametrize("padded_first", [True, False], ids=["padded_first", "sibling_first"])
@pytest.mark.parametrize(
    "padded_ref", ["CG", "CA"], ids=["matching_adj_base", "mismatched_adj_base"]
)
def test_clinvar_valid_padded_neighbor_rsid_never_suppresses_unnamed_sibling(
    tmp_path: Path, padded_first: bool, padded_ref: str
) -> None:
    """Valid padded CG>TG,CA placed at pos-1 never suppresses an unnamed sibling at pos."""
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    neighbor = "rs900999011"
    rows = build_identity_rows(
        {
            RSID: [(RSID, "1", pos, "G", ("A",))],
            neighbor: [(neighbor, "1", pos - 1, "C", ("T",))],
        },
        {
            RSID: [(RSID, "1", POSITIONS["GRCh38"], "G", ("A",))],
            neighbor: [(neighbor, "1", POSITIONS["GRCh38"] - 1, "C", ("T",))],
        },
    )
    write_identity_db(
        rows,
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    # Also place neighbor in clinvar_variants at pos - 1 so clinvar_loci returns {("1", pos - 1)}.
    import contextlib
    import sqlite3

    with contextlib.closing(sqlite3.connect(data / "clinvar.GRCh37.sqlite")) as conn:
        conn.execute(
            "INSERT INTO clinvar_variants "
            "(rsid, chromosome, position, ref, alt, clinical_significance, "
            "condition, gene, review_status, allele_id) "
            "VALUES (?, '1', ?, 'C', 'T', 'Pathogenic', 'Neighbor condition', 'GENE1', "
            "'criteria provided, multiple submitters, no conflicts', 900999011)",
            (neighbor, pos - 1),
        )
        conn.commit()
    alt_str = "TG,CA" if padded_ref == "CG" else "TA,CG"
    padded_row = (
        f"1\t{pos - 1}\t{neighbor}\t{padded_ref}\t{alt_str}\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    )
    sibling_row = f"1\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    vcf_rows = [padded_row, sibling_row] if padded_first else [sibling_row, padded_row]
    gvcf = _write_gvcf(
        tmp_path / f"valid_padded_{padded_first}_{padded_ref}.g.vcf", "GRCh37", vcf_rows
    )

    res = analyze(data, gvcf, "GRCh37", ("clinvar",))
    assert len(res.annotations) == 1
    assert res.annotations[0].rsid == RSID
    assert res.annotations[0].genotype_match == "GG"
    assert warning_count(res, "identity_locus_conflict") == 0
    assert warning_count(res, "clinvar_rsid_placed_elsewhere") == 0

    # Joint padded 0/0 record alone (matching adj base 'CG') also surfaces RSID GG with 0 warnings.
    if padded_ref == "CG" and padded_first:
        alone_vcf = _write_gvcf(tmp_path / "valid_padded_alone.g.vcf", "GRCh37", [padded_row])
        res_alone = analyze(data, alone_vcf, "GRCh37", ("clinvar",))
        assert len(res_alone.annotations) == 1
        assert res_alone.annotations[0].rsid == RSID
        assert res_alone.annotations[0].genotype_match == "GG"
        assert warning_count(res_alone, "identity_locus_conflict") == 0
        assert warning_count(res_alone, "clinvar_rsid_placed_elsewhere") == 0

        # Companion --vcf-out _split_off guard: truly foreign padded record is recognized.
        from allelix.reports.vcf import _split_off

        assert _split_off(
            ["1", str(pos - 1), "rs999", "CG", "TG,CA"],
            pos - 1,
            "CG",
            ("1", pos),
            res_alone.annotations[0],
            frozenset({(("1", pos), "rs999", (pos - 1, pos))}),
        )
        # Same rsID as annotation, or padded row not representing pos, is not split off.
        assert not _split_off(
            ["1", str(pos - 1), RSID, "CG", "TG,CA"],
            pos - 1,
            "CG",
            ("1", pos),
            res_alone.annotations[0],
            frozenset({(("1", pos), RSID, (pos - 1, pos))}),
        )
        assert not _split_off(
            ["1", str(pos - 1), "rs999", "CG", "TG"],
            pos - 1,
            "CG",
            ("1", pos),
            res_alone.annotations[0],
            frozenset({(("1", pos), "rs999", (pos,))}),
        )


@pytest.mark.parametrize("del_first", [True, False], ids=["del_first", "explicit_00_first"])
@pytest.mark.parametrize(
    "del_gt", ["0/1:50:20", "0/0:3:20"], ids=["carried_het_del", "low_gq_00_possible_del"]
)
def test_panel_explicit_00_vetoed_by_sequence_resolved_deletion(
    tmp_path: Path, del_first: bool, del_gt: str
) -> None:
    """Carried or low-GQ sequence deletion CGA>C vetoes explicit 0/0 at deleted interior base."""
    from allelix.parsers.vcf import NO_CALL, REFERENCE, _sequence_deletion_spans

    del_row = f"1\t104\t.\tCGA\tC\t50\tPASS\t.\tGT:GQ:DP\t{del_gt}"
    explicit_row = "1\t105\trs800001\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    unaffected_row = "1\t200\trs800002\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    rows_case = (
        [del_row, explicit_row, unaffected_row]
        if del_first
        else [explicit_row, unaffected_row, del_row]
    )
    vcf = _write_gvcf(
        tmp_path / f"seq_del_veto_{del_first}_{del_gt.replace('/', '_').replace(':', '_')}.g.vcf",
        "GRCh37",
        rows_case,
    )
    parser = VcfParser(min_gq=20)
    parser.watch_panel(
        frozenset({"rs800001", "rs800002"}),
        {
            "rs800001": frozenset({("1", 105, "G")}),
            "rs800002": frozenset({("1", 200, "A")}),
        },
        snv_placements={
            "rs800001": frozenset({("1", 105, "G")}),
            "rs800002": frozenset({("1", 200, "A")}),
        },
    )
    list(parser.parse(vcf))
    obs = parser.panel_observations.get("rs800001")
    assert obs is not None
    assert obs.state == NO_CALL
    assert obs.genotype is None
    assert obs.reason == "reference_block_or_symbolic"
    obs_ok = parser.panel_observations.get("rs800002")
    assert obs_ok is not None and obs_ok.state == REFERENCE and obs_ok.genotype == "A/A"
    # Non-VCF-base REF and equal-length MNV produce no deletion spans.
    assert _sequence_deletion_spans(104, "XGA", "X", ["0", "1"]) == []
    assert _sequence_deletion_spans(104, "CGA", "TGA", ["0", "1"]) == []
    assert _sequence_deletion_spans(104, "CGA", "C", ["0", "1"]) == [(105, 106)]


def test_named_symbolic_block_with_corrupt_end_fails_closed_in_analyze_and_extract(
    tmp_path: Path,
) -> None:
    """Named <*> with END=abc, GT=0/0, no GQ/DP yields no_call in analyze and -/- in extract."""
    from allelix.parsers.vcf import NO_CALL, REASON_LOW_GQ_BLOCK

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    unplaced_rsid = "rs999888777"
    vcf = tmp_path / "named_star_bad_end.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        f"1\t{pos}\t{RSID}\tG\t<*>\t.\tPASS\tEND=abc\tGT\t0/0\n"
        f"1\t{pos + 50}\t{unplaced_rsid}\tC\t<*>\t.\tPASS\tEND=abc\tGT\t0/0\n"
        f"1\t{pos + 100}\t.\tA\t<*>\t.\tPASS\tEND=abc\tGT:GQ:DP\t0/0:45:20\n",
        encoding="utf-8",
    )
    res = analyze(
        data,
        vcf,
        "GRCh37",
        ("clinvar", "pharmgkb", "snpedia", "gwas"),
        high_value_rsids=frozenset({RSID, unplaced_rsid}),
    )
    assert res.annotations == []
    assert res.vcf_quality is not None
    assert res.vcf_quality.rsid_states[RSID] == (NO_CALL, REASON_LOW_GQ_BLOCK)
    assert res.vcf_quality.rsid_states[unplaced_rsid] == (NO_CALL, REASON_LOW_GQ_BLOCK)
    assert res.high_value_vcf_states is not None
    assert res.high_value_vcf_states.get(RSID) is None
    assert res.high_value_vcf_states[unplaced_rsid] == (NO_CALL, REASON_LOW_GQ_BLOCK)

    parser = VcfParser(min_gq=20)
    parser.watch_extract(frozenset({RSID, unplaced_rsid}), {"1": [(pos, "G"), (pos + 100, "A")]})
    list(parser.parse(vcf))
    by_id = {cand_rsid: cand_var for cand_rsid, _locus, cand_var in parser.extract_candidates}
    assert set(by_id) == {RSID, unplaced_rsid}
    assert (by_id[RSID].allele1, by_id[RSID].allele2) == ("-", "-")
    assert (by_id[unplaced_rsid].allele1, by_id[unplaced_rsid].allele2) == ("-", "-")


def test_gvcf_block_wide_position_overflow_fallback(tmp_path: Path) -> None:
    """Wide-coordinate (> 2^58) gVCF block hits fall back cleanly to raw_block_hits_wide."""
    from array import array

    wp = (1 << 59) + 10
    gvcf = _write_gvcf(
        tmp_path / "wide_block.g.vcf",
        "GRCh37",
        [
            f"1\t{wp - 5}\t.\tA\t<NON_REF>\t.\tPASS\tEND={wp + 5}\tGT:GQ:DP\t0/0:50:20",
            f"1\t{wp - 5}\t.\tA\t<NON_REF>\t.\tPASS\tEND={wp + 5}\tGT:GQ:DP\t0/0:50:20",
            f"1\t{wp + 100}\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:20",
            f"1\t{wp + 95}\t.\tC\t<NON_REF>\t.\tPASS\tEND={wp + 105}\tGT:GQ:DP\t0/0:50:20",
        ],
    )
    parser = VcfParser(min_gq=20)
    parser.watch_reference_targets({}, block_loci={"1": array("q", [wp, wp + 100])})
    list(parser.parse(gvcf))
    assert parser.gvcf_block_hits == {}
    assert parser.gvcf_block_hits_wide == [("1", wp, None, False)]
    assert parser.quality_stats.gvcf_block_target_calls == 1


@pytest.mark.parametrize("del_first", [True, False], ids=["del_first", "explicit_00_first"])
def test_panel_explicit_00_vetoed_by_multibase_span_and_star_allele(
    tmp_path: Path, del_first: bool
) -> None:
    """Multi-base 0/0 vetoes against overlapping deletion; SNV 0/0 vetoes against G>* 0/1."""
    from allelix.parsers.vcf import NO_CALL

    # 1. Multi-base explicit 0/0 ACGT>A at 100..103 overlapped by CGTA>C 0/1 deleting 102..104.
    del_mb = "1\t101\t.\tCGTA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:20"
    exp_mb = "1\t100\trs800099\tACGT\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    rows_mb = [del_mb, exp_mb] if del_first else [exp_mb, del_mb]
    vcf_mb = _write_gvcf(tmp_path / f"mb_del_{del_first}.g.vcf", "GRCh37", rows_mb)
    p_mb = VcfParser(min_gq=20)
    p_mb.watch_panel(
        frozenset({"rs800099"}),
        {"rs800099": frozenset({("1", 100, "ACGT")})},
        snv_placements={},
    )
    list(p_mb.parse(vcf_mb))
    obs_mb = p_mb.panel_observations.get("rs800099")
    assert obs_mb is not None and obs_mb.state == NO_CALL and obs_mb.genotype is None
    assert obs_mb.reason == "reference_block_or_symbolic"

    # 2. Explicit G>A 0/0 at 105 + carried spanning deletion G>* 0/1 at 105 -> no_call.
    star_row = "1\t105\t.\tG\t*\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:20"
    exp_snv = "1\t105\trs800001\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    rows_star = [star_row, exp_snv] if del_first else [exp_snv, star_row]
    vcf_star = _write_gvcf(tmp_path / f"star_del_{del_first}.g.vcf", "GRCh37", rows_star)
    p_star = VcfParser(min_gq=20)
    p_star.watch_panel(
        frozenset({"rs800001"}),
        {"rs800001": frozenset({("1", 105, "G")})},
        snv_placements={"rs800001": frozenset({("1", 105, "G")})},
    )
    list(p_star.parse(vcf_star))
    obs_star = p_star.panel_observations.get("rs800001")
    assert obs_star is not None and obs_star.state == NO_CALL and obs_star.genotype is None
    assert obs_star.reason == "reference_block_or_symbolic"


@pytest.mark.parametrize("bad_first", [True, False], ids=["bad_block_first", "explicit_00_first"])
def test_unplaced_hv_explicit_00_survives_malformed_block_and_bare_or_dup_end_fails_closed(
    tmp_path: Path, bad_first: bool
) -> None:
    """Malformed <*> END=abc never overwrites unplaced explicit 0/0; bare/dup END fails closed."""
    from allelix.parsers.vcf import REFERENCE

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    unplaced = "rs999888777"
    bad_row = f"1\t{pos + 50}\t{unplaced}\tC\t<*>\t.\tPASS\tEND=abc\tGT\t0/0\n"
    good_row = f"1\t{pos + 50}\t{unplaced}\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/0:45:20\n"
    body = (bad_row + good_row) if bad_first else (good_row + bad_row)
    vcf = tmp_path / f"unplaced_order_{bad_first}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n" + body,
        encoding="utf-8",
    )
    res = analyze(data, vcf, "GRCh37", ("clinvar",), high_value_rsids=frozenset({unplaced}))
    assert res.high_value_vcf_states is not None
    assert res.high_value_vcf_states[unplaced] == (REFERENCE, "")

    # Bare END flag and duplicate END tags fail closed on high-quality <*> / <NON_REF> rows.
    for tag, info_val in [
        ("bare_end", "END"),
        ("bare_end_multi", "DP=20;END"),
        ("dup_end_bad", f"END={pos + 5};END=abc"),
        ("dup_end_two", f"END={pos + 5};END={pos + 10}"),
    ]:
        bad_info_vcf = tmp_path / f"bad_info_{tag}_{bad_first}.vcf"
        bad_info_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=249250621>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            f"1\t{pos}\t.\tG\t<*>\t.\tPASS\t{info_val}\tGT:GQ:DP\t0/0:45:20\n",
            encoding="utf-8",
        )
        res_bad = analyze(data, bad_info_vcf, "GRCh37", ("clinvar", "pharmgkb", "snpedia", "gwas"))
        assert res_bad.annotations == [], tag
        assert res_bad.vcf_quality is not None and res_bad.vcf_quality.is_gvcf is False, tag
        assert res_bad.vcf_quality.gvcf_block_target_calls == 0, tag


@pytest.mark.parametrize("del_first", [True, False], ids=["del_first", "block_first"])
@pytest.mark.parametrize(
    "del_info_kind",
    ["dup_end_only", "dup_end_short_plus_svlen"],
    ids=["dup_end_only", "dup_end_short_plus_svlen"],
)
def test_carried_del_with_duplicate_end_vetoes_reference_block(
    tmp_path: Path, del_first: bool, del_info_kind: str
) -> None:
    """Duplicate END (with or without longer SVLEN) on <DEL> 0/1 vetoes block findings & panel."""
    from allelix.parsers.vcf import NO_CALL, _deletion_end

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    del_info = (
        f"SVTYPE=DEL;END={pos + 5};END={pos + 5}"
        if del_info_kind == "dup_end_only"
        else f"SVTYPE=DEL;END={pos - 4};END={pos - 3};SVLEN=-10"
    )
    del_row = f"1\t{pos - 5}\t.\tA\t<DEL>\t50\tPASS\t{del_info}\tGT:GQ:DP\t0/1:50:20"
    block_row = f"1\t{pos - 5}\t.\tA\t<*>\t.\tPASS\tEND={pos + 10}\tGT:GQ:DP\t0/0:45:20"
    rows = [del_row, block_row] if del_first else [block_row, del_row]
    gvcf = _write_gvcf(tmp_path / f"dup_end_del_{del_info_kind}_{del_first}.g.vcf", "GRCh37", rows)

    res = analyze(
        data,
        gvcf,
        "GRCh37",
        ("clinvar", "pharmgkb", "snpedia", "gwas"),
        panel_rsids=frozenset({RSID}),
    )
    assert res.annotations == []
    assert res.panel_genotypes is not None and RSID not in res.panel_genotypes
    assert res.no_call_panel_rsids is not None and RSID in res.no_call_panel_rsids

    parser = VcfParser(min_gq=20)
    parser.watch_panel(
        frozenset({RSID}),
        {RSID: frozenset({("1", pos, "G")})},
        snv_placements={RSID: frozenset({("1", pos, "G")})},
    )
    list(parser.parse(gvcf))
    obs = parser.panel_observations.get(RSID)
    assert obs is not None and obs.state == NO_CALL and obs.genotype is None

    # Direct unit checks for _deletion_end max across numeric END values and carried SVLEN.
    assert (
        _deletion_end(["1", "100", ".", "A", "<DEL>", ".", "PASS", "END=105;END=110"], 100, [1])
        == 110
    )
    assert (
        _deletion_end(["1", "100", ".", "A", "<DEL>", ".", "PASS", "END;END=110"], 100, [1]) == 110
    )
    assert (
        _deletion_end(["1", "100", ".", "A", "<DEL>", ".", "PASS", "END=abc;SVLEN=-20"], 100, [1])
        == 120
    )
    assert (
        _deletion_end(
            ["1", "100", ".", "A", "<DEL>", ".", "PASS", "END=101;END=102;SVLEN=-10"], 100, [1]
        )
        == 110
    )


@pytest.mark.parametrize("sym_first", [True, False], ids=["sym_first", "explicit_00_first"])
def test_unplaced_hv_called_symbolic_star_beats_explicit_00(
    tmp_path: Path, sym_first: bool
) -> None:
    """Explicitly called C><*> 0/1 yields no_call/symbolic_allele over C>T 0/0 in both orders."""
    from allelix.parsers.vcf import NO_CALL, REASON_SYMBOLIC

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    unplaced = "rs999888776"
    sym_row = f"1\t{pos + 50}\t{unplaced}\tC\t<*>\t50\tPASS\t.\tGT:GQ:DP\t0/1:45:20\n"
    ref_row = f"1\t{pos + 50}\t{unplaced}\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/0:45:20\n"
    body = (sym_row + ref_row) if sym_first else (ref_row + sym_row)
    vcf = tmp_path / f"unplaced_sym_{sym_first}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n" + body,
        encoding="utf-8",
    )
    res = analyze(data, vcf, "GRCh37", ("clinvar",), high_value_rsids=frozenset({unplaced}))
    assert res.high_value_vcf_states is not None
    assert res.high_value_vcf_states[unplaced] == (NO_CALL, REASON_SYMBOLIC)


def test_vcf_out_valid_padded_row_keeps_clinvar_ref_beside_foreign_single_base_same_rsid(
    tmp_path: Path,
) -> None:
    """Without rsid_identity, foreign single-base rows cannot suppress valid padded row."""
    import contextlib
    import sqlite3

    from allelix.reports.vcf import render_vcf

    data = tmp_path / "data"
    pos = reference_effect(data, "GRCh37")
    (data / "rsid_identity.sqlite").unlink()
    neighbor = "rs999"
    with contextlib.closing(sqlite3.connect(data / "clinvar.GRCh37.sqlite")) as conn:
        conn.execute(
            "INSERT INTO clinvar_variants "
            "(rsid, chromosome, position, ref, alt, clinical_significance, "
            "condition, gene, review_status, allele_id) "
            "VALUES (?, '1', ?, 'C', 'T', 'Pathogenic', 'Neighbor condition', 'GENE1', "
            "'criteria provided, multiple submitters, no conflicts', 900999012)",
            (neighbor, pos - 1),
        )
        conn.commit()
    padded_row = f"1\t{pos - 1}\t{neighbor}\tCG\tTG,CA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    foreign_row_1 = f"1\t{pos}\t{neighbor}\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    foreign_row_2 = f"1\t{pos}\t{neighbor}\tG\tC\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20"
    gvcf = _write_gvcf(
        tmp_path / "padded_plus_foreign_same_id.g.vcf",
        "GRCh37",
        [padded_row, foreign_row_1, foreign_row_2],
    )
    res = analyze(data, gvcf, "GRCh37", ("clinvar",), collect_vcf_write_inputs=True)
    assert len(res.annotations) == 1
    assert res.annotations[0].rsid == RSID
    assert res.annotations[0].genotype_match == "GG"
    assert res.vcf_write_inputs is not None

    out_vcf = tmp_path / "annotated.vcf"
    render_vcf(
        input_path=gvcf,
        output_path=out_vcf,
        build="GRCh37",
        annotators_used=res.annotators_used,
        annotations_by_key=res.vcf_write_inputs.annotations_by_key,
        recovered_rsids=res.vcf_write_inputs.recovered_rsids,
        reference_rows=res.vcf_write_inputs.reference_rows,
        reference_records=res.vcf_write_inputs.reference_records,
        reference_split=res.vcf_write_inputs.reference_split,
        record_rows=res.vcf_write_inputs.record_rows,
        record_recovered=res.vcf_write_inputs.record_recovered,
        sample_index=res.vcf_write_inputs.sample_index,
    )
    written = [
        line.split("\t")
        for line in out_vcf.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]
    assert len(written) == 3
    assert "ALLELIX_CLINVAR_REF=" in written[0][7]
    assert "ALLELIX_CLINVAR_REF=" not in written[1][7]
    assert "ALLELIX_CLINVAR_REF=" not in written[2][7]


@pytest.mark.parametrize(
    ("info_val", "fmt_fast", "sample_fast", "fmt_slow", "sample_slow", "min_gq", "expect_low"),
    [
        # Positive INFO/MinDP with GQ >= min_gq passes on both paths.
        ("END=110;MinDP=12", "GT:GQ", "0/0:40", "GQ:GT", "40:0/0", 20, False),
        # INFO/MinDP=0 fails closed.
        ("END=110;MinDP=0", "GT:GQ", "0/0:40", "GQ:GT", "40:0/0", 20, True),
        # FORMAT/MIN_DP takes precedence over INFO/MinDP (0 fails closed even with MinDP=12).
        (
            "END=110;MinDP=12",
            "GT:GQ:MIN_DP",
            "0/0:40:0",
            "GQ:GT:MIN_DP",
            "40:0/0:0",
            20,
            True,
        ),
        # FORMAT/DP takes precedence over INFO/MinDP (0 fails closed even with MinDP=12).
        ("END=110;MinDP=12", "GT:GQ:DP", "0/0:40:0", "GQ:GT:DP", "40:0/0:0", 20, True),
        # FORMAT/DP='.' falls through to INFO/MinDP=12 -> passes.
        ("END=110;MinDP=12", "GT:GQ:DP", "0/0:40:.", "GQ:GT:DP", "40:0/0:.", 20, False),
        # GQ-less bcftools block fails closed at default --min-gq 20, passes at --min-gq 0.
        ("END=110;MinDP=12", "GT", "0/0", "FT:GT", "PASS:0/0", 20, True),
        ("END=110;MinDP=12", "GT", "0/0", "FT:GT", "PASS:0/0", 0, False),
        # Malformed, bare, duplicate, prefixed, and dot INFO/MinDP tokens all fail closed.
        ("END=110;MinDP=abc", "GT:GQ", "0/0:40", "GQ:GT", "40:0/0", 20, True),
        ("END=110;MinDP", "GT:GQ", "0/0:40", "GQ:GT", "40:0/0", 20, True),
        ("END=110;MinDP=12;MinDP=15", "GT:GQ", "0/0:40", "GQ:GT", "40:0/0", 20, True),
        ("END=110;XMinDP=12", "GT:GQ", "0/0:40", "GQ:GT", "40:0/0", 20, True),
        ("END=110;MinDP=.", "GT:GQ", "0/0:40", "GQ:GT", "40:0/0", 20, True),
    ],
)
def test_gvcf_info_mindp_fallback_fast_and_slow_parity(
    tmp_path: Path,
    info_val: str,
    fmt_fast: str,
    sample_fast: str,
    fmt_slow: str,
    sample_slow: str,
    min_gq: int,
    expect_low: bool,
) -> None:
    """INFO/MinDP fallback matches identically across fast and slow gVCF block quality gates."""
    from array import array

    from allelix.parsers.vcf import _block_low_confidence, _block_low_confidence_fast

    cols_fast = ["1", "100", ".", "A", "<*>", ".", "PASS", info_val, fmt_fast, sample_fast]
    cols_slow = ["1", "100", ".", "A", "<*>", ".", "PASS", info_val, fmt_slow, sample_slow]
    slow_fields = dict(zip(fmt_slow.split(":"), sample_slow.split(":"), strict=True))
    assert _block_low_confidence(slow_fields, min_gq, info_val) is expect_low
    assert _block_low_confidence_fast(cols_fast, 0, min_gq) is expect_low
    assert _block_low_confidence_fast(cols_slow, 0, min_gq) is expect_low

    p_fast = _write_gvcf(tmp_path / "mindp_fast.g.vcf", "GRCh37", ["\t".join(cols_fast)])
    p_slow = _write_gvcf(tmp_path / "mindp_slow.g.vcf", "GRCh37", ["\t".join(cols_slow)])
    pf = VcfParser(min_gq=min_gq)
    ps = VcfParser(min_gq=min_gq)
    for p in (pf, ps):
        p.watch({("1", 105)}, set())
        p.watch_reference_targets({}, block_loci={"1": array("q", [105])})
    assert list(pf.parse(p_fast)) == list(ps.parse(p_slow)) == []
    sf, ss = pf.quality_stats, ps.quality_stats
    assert sf.gvcf_block_target_calls == ss.gvcf_block_target_calls == (0 if expect_low else 1)
    assert (
        sf.gvcf_block_low_quality_targets
        == ss.gvcf_block_low_quality_targets
        == (1 if expect_low else 0)
    )
    assert pf.gvcf_block_hits == ps.gvcf_block_hits


@pytest.mark.parametrize(
    ("alt", "info_val", "fmt_fast", "sample_fast", "fmt_slow", "sample_slow", "min_gq", "low"),
    [
        # Default bcftools diploid block (ALT=<*>, INFO/MinDP, GT:PL) passes at default min_gq=20.
        ("<*>", "END=110;MinDP=12", "GT:PL", "0/0:0,60,255", "PL:GT", "0,60,255:0/0", 20, False),
        # GQ=. falls back to PL and passes.
        (
            "<*>",
            "END=110;MinDP=12",
            "GT:GQ:PL",
            "0/0:.:0,60,255",
            "GQ:PL:GT",
            ".:0,60,255:0/0",
            20,
            False,
        ),
        # Haploid bcftools block (Number=G -> 2 entries for 1 ALT) passes / fails by PL[1].
        ("<*>", "END=110;MinDP=12", "GT:PL", "0:0,45", "PL:GT", "0,45:0", 20, False),
        ("<*>", "END=110;MinDP=12", "GT:PL", "0:0,15", "PL:GT", "0,15:0", 20, True),
        # Diploid low PL margin (< 20) fails closed.
        ("<*>", "END=110;MinDP=12", "GT:PL", "0/0:0,19,255", "PL:GT", "0,19,255:0/0", 20, True),
        # Multi-ALT symbolic block (2 ALTs -> A=3 -> diploid G=6) uses min(PL[1:]).
        (
            "<NON_REF>,<*>",
            "END=110;MinDP=12",
            "GT:PL",
            "0/0:0,35,200,50,210,255",
            "PL:GT",
            "0,35,200,50,210,255:0/0",
            20,
            False,
        ),
        (
            "<NON_REF>,<*>",
            "END=110;MinDP=12",
            "GT:PL",
            "0/0:0,35,200,12,210,255",
            "PL:GT",
            "0,35,200,12,210,255:0/0",
            20,
            True,
        ),
        # Explicit low GQ is never overridden by high PL.
        (
            "<*>",
            "END=110;MinDP=12",
            "GT:GQ:PL",
            "0/0:10:0,60,255",
            "GQ:PL:GT",
            "10:0,60,255:0/0",
            20,
            True,
        ),
        # Explicit malformed GQ is never rescued by PL.
        (
            "<*>",
            "END=110;MinDP=12",
            "GT:GQ:PL",
            "0/0:abc:0,60,255",
            "GQ:PL:GT",
            "abc:0,60,255:0/0",
            20,
            True,
        ),
        # Explicit high GQ passes without consulting PL.
        (
            "<*>",
            "END=110;MinDP=12",
            "GT:GQ:PL",
            "0/0:60:0,5,100",
            "GQ:PL:GT",
            "60:0,5,100:0/0",
            20,
            False,
        ),
        # Unnormalized PL (PL[0] != 0) and uninformative all-zero PL fail closed.
        ("<*>", "END=110;MinDP=12", "GT:PL", "0/0:10,0,100", "PL:GT", "10,0,100:0/0", 20, True),
        ("<*>", "END=110;MinDP=12", "GT:PL", "0/0:0,0,0", "PL:GT", "0,0,0:0/0", 20, True),
        # Truncated and extra-element PL fail closed.
        ("<*>", "END=110;MinDP=12", "GT:PL", "0/0:0,60", "PL:GT", "0,60:0/0", 20, True),
        (
            "<*>",
            "END=110;MinDP=12",
            "GT:PL",
            "0/0:0,60,255,300",
            "PL:GT",
            "0,60,255,300:0/0",
            20,
            True,
        ),
        # Missing, negative, decimal, dot, and empty-token PL fail closed.
        ("<*>", "END=110;MinDP=12", "GT:PL", "0/0:0,.,255", "PL:GT", "0,.,255:0/0", 20, True),
        ("<*>", "END=110;MinDP=12", "GT:PL", "0/0:0,-5,255", "PL:GT", "0,-5,255:0/0", 20, True),
        (
            "<*>",
            "END=110;MinDP=12",
            "GT:PL",
            "0/0:0,60.5,255",
            "PL:GT",
            "0,60.5,255:0/0",
            20,
            True,
        ),
        ("<*>", "END=110;MinDP=12", "GT:PL", "0/0:.", "PL:GT", ".:0/0", 20, True),
        # Monomorphic ALT=. has G=1 (no alternative likelihood) -> fails closed.
        (".", "END=110;MinDP=12", "GT:PL", "0/0:0,60,255", "PL:GT", "0,60,255:0/0", 20, True),
        # Duplicate PL in FORMAT falls back cleanly with fast/slow parity.
        (
            "<*>",
            "END=110;MinDP=12",
            "GT:PL:PL",
            "0/0:0,5,100:0,60,255",
            "PL:PL:GT",
            "0,5,100:0,60,255:0/0",
            20,
            False,
        ),
        # Depth remains mandatory even when PL passes.
        ("<*>", "END=110;MinDP=0", "GT:PL", "0/0:0,60,255", "PL:GT", "0,60,255:0/0", 20, True),
    ],
)
def test_gvcf_pl_derived_gq_fallback_fast_and_slow_parity(
    tmp_path: Path,
    alt: str,
    info_val: str,
    fmt_fast: str,
    sample_fast: str,
    fmt_slow: str,
    sample_slow: str,
    min_gq: int,
    low: bool,
) -> None:
    """FORMAT/PL-derived GQ fallback matches identically across fast and slow block gates."""
    from array import array

    from allelix.parsers.vcf import (
        _block_low_confidence,
        _block_low_confidence_fast,
        _pl_derived_gq,
    )

    haploid = sample_fast.startswith("0:")
    cols_fast = ["1", "100", ".", "A", alt, ".", "PASS", info_val, fmt_fast, sample_fast]
    cols_slow = ["1", "100", ".", "A", alt, ".", "PASS", info_val, fmt_slow, sample_slow]
    slow_fields = dict(zip(fmt_slow.split(":"), sample_slow.split(":"), strict=True))
    assert _block_low_confidence(slow_fields, min_gq, info_val, alt, haploid) is low
    assert _block_low_confidence_fast(cols_fast, 0, min_gq, haploid) is low
    assert _block_low_confidence_fast(cols_slow, 0, min_gq, haploid) is low
    assert _pl_derived_gq("0,60,255", "<*>,", False) is None

    p_fast = _write_gvcf(tmp_path / "pl_fast.g.vcf", "GRCh37", ["\t".join(cols_fast)])
    p_slow = _write_gvcf(tmp_path / "pl_slow.g.vcf", "GRCh37", ["\t".join(cols_slow)])
    pf = VcfParser(min_gq=min_gq)
    ps = VcfParser(min_gq=min_gq)
    for p in (pf, ps):
        p.watch({("1", 105)}, set())
        p.watch_reference_targets({}, block_loci={"1": array("q", [105])})
    assert list(pf.parse(p_fast)) == list(ps.parse(p_slow)) == []
    sf, ss = pf.quality_stats, ps.quality_stats
    assert sf.gvcf_block_target_calls == ss.gvcf_block_target_calls == (0 if low else 1)
    assert (
        sf.gvcf_block_low_quality_targets == ss.gvcf_block_low_quality_targets == (1 if low else 0)
    )
    assert pf.gvcf_block_hits == ps.gvcf_block_hits


@pytest.mark.parametrize("deletion_first", [True, False], ids=["deletion_first", "block_first"])
@pytest.mark.parametrize(
    ("deletion_row", "extra_row", "expected_state"),
    [
        # Carried upstream symbolic <DEL> vetoes synthetic passing 0/0 block.
        (
            "1\t995\t.\tA\t<DEL>\t50\tPASS\tEND=1010\tGT:GQ:DP\t0/1:50:20",
            None,
            ("no_call", "symbolic_allele"),
        ),
        # Uncertain upstream symbolic <DEL> (./.) vetoes synthetic passing 0/0 block.
        (
            "1\t995\t.\tA\t<DEL>\t50\tPASS\tEND=1010\tGT:GQ:DP\t./.:.:20",
            None,
            ("no_call", "symbolic_allele"),
        ),
        # Non-carried upstream symbolic <DEL> (0/0) does NOT veto passing 0/0 block.
        (
            "1\t995\t.\tA\t<DEL>\t50\tPASS\tEND=1010\tGT:GQ:DP\t0/0:50:20",
            None,
            ("reference", ""),
        ),
        # Carried upstream multi-base sequence deletion vetoes synthetic passing 0/0 block.
        (
            "1\t995\t.\tACGTACGTA\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:20",
            None,
            ("no_call", "spanning_deletion"),
        ),
        # Low-GQ uncertain upstream sequence deletion vetoes synthetic passing 0/0 block.
        (
            "1\t995\t.\tACGTACGTA\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:5:20",
            None,
            ("no_call", "spanning_deletion"),
        ),
        # Explicit 0/0 call inside a carried symbolic or sequence deletion is ALSO vetoed.
        (
            "1\t995\t.\tA\t<DEL>\t50\tPASS\tEND=1010\tGT:GQ:DP\t0/1:50:20",
            "1\t1000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20",
            ("no_call", "symbolic_allele"),
        ),
        (
            "1\t995\t.\tACGTACGTA\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:20",
            "1\t1000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:20",
            ("no_call", "spanning_deletion"),
        ),
        # Explicit variant call at target position still takes precedence over deletion + block.
        (
            "1\t995\t.\tA\t<DEL>\t50\tPASS\tEND=1010\tGT:GQ:DP\t0/1:50:20",
            "1\t1000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:20",
            ("called", ""),
        ),
    ],
    ids=[
        "carried_symbolic_del",
        "uncertain_symbolic_del",
        "non_carried_symbolic_del",
        "carried_sequence_del",
        "uncertain_sequence_del",
        "explicit_00_symbolic_del",
        "explicit_00_sequence_del",
        "explicit_call_precedence",
    ],
)
def test_high_value_states_deletion_span_vetoes_overlapping_passing_block(
    tmp_path: Path,
    deletion_first: bool,
    deletion_row: str,
    extra_row: str | None,
    expected_state: tuple[str, str],
) -> None:
    """Upstream carried/uncertain deletion spans veto overlapping 0/0 calls and passing blocks."""
    from allelix.reports._pipeline import high_value_states

    block_row = "1\t990\t.\tG\t<NON_REF>\t.\tPASS\tEND=1020\tGT:GQ:DP\t0/0:50:20"
    rows = [deletion_row, block_row] if deletion_first else [block_row, deletion_row]
    if extra_row is not None:
        rows.append(extra_row)
    gvcf = _write_gvcf(tmp_path / "del_span_veto.g.vcf", "GRCh37", rows)

    parser = VcfParser(min_gq=20)
    parser.watch({("1", 1000)}, {"rs1000"})
    list(parser.parse(gvcf))

    placements = {"rs1000": [("1", 1000, "C", "T", 1000, "C", "T")]}
    states = high_value_states(parser.quality_stats, placements, {"rs1000"}, "GRCh37")
    assert states is not None
    assert states["rs1000"] == expected_state

    # Explicit 0/0 inside a deletion span without any overlapping block is also vetoed.
    if extra_row is not None and expected_state[0] == "no_call":
        no_block_rows = [deletion_row, extra_row] if deletion_first else [extra_row, deletion_row]
        plain_vcf = _write_gvcf(tmp_path / "del_span_explicit_only.g.vcf", "GRCh37", no_block_rows)
        p2 = VcfParser(min_gq=20)
        p2.watch({("1", 1000)}, {"rs1000"})
        list(p2.parse(plain_vcf))
        states2 = high_value_states(p2.quality_stats, placements, {"rs1000"}, "GRCh37")
        assert states2 is not None
        assert states2["rs1000"] == expected_state


@pytest.mark.parametrize("deletion_first", [True, False], ids=["deletion_first", "block_first"])
def test_high_value_states_single_base_star_deletion_vetoes_overlapping_block_for_indel(
    tmp_path: Path,
    deletion_first: bool,
) -> None:
    """Single-base ALT=* spanning deletions veto overlapping 0/0 blocks for co-located indels."""
    from allelix.reports._pipeline import high_value_states

    star_row = "1\t1000\t.\tC\tT,*\t50\tPASS\t.\tGT:GQ:DP\t1/2:50:20"
    block_row = "1\t990\t.\tG\t<NON_REF>\t.\tPASS\tEND=1020\tGT:GQ:DP\t0/0:50:20"
    rows = [star_row, block_row] if deletion_first else [block_row, star_row]
    gvcf = _write_gvcf(tmp_path / "star_del_indel_veto.g.vcf", "GRCh37", rows)

    parser = VcfParser(min_gq=20)
    parser.watch({("1", 1000)}, {"rs1000_indel"})
    list(parser.parse(gvcf))

    placements = {"rs1000_indel": [("1", 1000, "CA", "C", 1000, "CA", "C")]}
    states = high_value_states(parser.quality_stats, placements, {"rs1000_indel"}, "GRCh37")
    assert states is not None
    assert states["rs1000_indel"] == ("no_call", "spanning_deletion")


def test_empty_ref_at_watched_rsid_does_not_crash(tmp_path: Path) -> None:
    """A VCF row with an empty REF column at a watched rsID must not raise IndexError."""
    from array import array

    vcf = _write_gvcf(
        tmp_path / "empty_ref.vcf",
        "GRCh38",
        ["1\t11796321\trs1801133\t\tA\t.\tPASS\t.\tGT\t0/0"],
    )
    parser = VcfParser(min_gq=20)
    parser.watch({("1", 11796321)}, {"rs1801133"})
    parser.watch_reference_targets({"1": [11796321]}, array("Q", [1801133]))
    assert list(parser.parse(vcf)) == []
    assert parser.reference_target_calls == []
    assert parser.quality_stats is not None


@pytest.mark.parametrize(
    ("block_row", "expected_state"),
    [
        # Block starting on watched site with contradicting REF base abstains -> no_coverage.
        (
            "1\t11796321\t.\tT\t<NON_REF>\t.\tPASS\tEND=11796421\tGT:DP:GQ\t0/0:25:50",
            ("no_call", "no_coverage"),
        ),
        # Block starting on watched site with ambiguous N anchor base abstains -> no_coverage.
        (
            "1\t11796321\t.\tN\t<NON_REF>\t.\tPASS\tEND=11796421\tGT:DP:GQ\t0/0:25:50",
            ("no_call", "no_coverage"),
        ),
        # Matching anchor REF base covers the watched site cleanly.
        (
            "1\t11796321\t.\tG\t<NON_REF>\t.\tPASS\tEND=11796421\tGT:DP:GQ\t0/0:25:50",
            ("reference", ""),
        ),
        # Interior site (start < pos) covers the watched site cleanly.
        (
            "1\t11796300\t.\tA\t<NON_REF>\t.\tPASS\tEND=11796421\tGT:DP:GQ\t0/0:25:50",
            ("reference", ""),
        ),
    ],
    ids=["mismatched_anchor", "n_anchor", "matching_anchor", "interior_block"],
)
def test_gvcf_block_anchor_mismatch_reports_no_coverage(
    tmp_path: Path,
    block_row: str,
    expected_state: tuple[str, str],
) -> None:
    """Passing gVCF blocks starting on a watched site with wrong/N REF must not hide no-calls."""
    from allelix.reports._pipeline import high_value_states

    gvcf = _write_gvcf(tmp_path / "anchor_mismatch.g.vcf", "GRCh38", [block_row])
    parser = VcfParser(min_gq=20)
    parser.watch({("1", 11796321)}, {"rs1801133"})
    list(parser.parse(gvcf))

    placements = {"rs1801133": [("1", 11796321, "G", "A", 11796321, "G", "A")]}
    states = high_value_states(parser.quality_stats, placements, {"rs1801133"}, "GRCh38")
    assert states is not None
    assert states["rs1801133"] == expected_state


@pytest.mark.parametrize(
    ("info", "expected"),
    [
        ("END=1010;MIN_DP=25", 25),
        ("END=1010;MinDP=25", 25),
        ("END=1010;MIN_DP=0", 0),
        ("END=1010;MIN_DP", None),
        ("END=1010;MIN_DP=10;MinDP=20", None),
        ("END=1010;MIN_DP=10;MIN_DP=20", None),
        ("END=1010", None),
    ],
)
def test_info_min_dp_supports_bcftools_1_19_min_dp_and_legacy_mindp(
    info: str, expected: int | None
) -> None:
    """_info_min_dp accepts both bcftools 1.19+ INFO/MIN_DP and legacy INFO/MinDP."""
    from allelix.parsers.vcf import _info_min_dp

    assert _info_min_dp(info) == expected
