# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for exact-position naming of unchecked high-value vendor probes."""

from __future__ import annotations

import pytest

from allelix.reports.high_value import (
    UNCHECKED_DI_CALL,
    UNCHECKED_VENDOR_PROBE,
    UncheckedCall,
    load_high_value_snps,
    unchecked_rollup,
    unchecked_sites,
)


def test_all_builtin_high_value_snps_carry_both_build_coordinates() -> None:
    snps = load_high_value_snps()
    assert snps
    for rsid, snp in snps.items():
        assert snp.chromosome, f"{rsid} missing chromosome"
        assert snp.locus("GRCh37") is not None, f"{rsid} missing GRCh37 locus"
        assert snp.locus("GRCh38") is not None, f"{rsid} missing GRCh38 locus"
        assert snp.locus("unknown") is None


@pytest.mark.parametrize(
    ("build", "probe", "chrom", "pos", "reason", "call", "expected_gene", "expected_name"),
    [
        ("GRCh37", "i4000378", "17", 41209079, UNCHECKED_DI_CALL, "D/D", "BRCA1", "5382insC"),
        ("GRCh38", "i4000378", "17", 43057062, UNCHECKED_DI_CALL, "D/D", "BRCA1", "5382insC"),
        ("GRCh37", "i4000292", "7", 117199644, UNCHECKED_DI_CALL, "I/I", "CFTR", "F508del"),
        ("GRCh38", "i4000292", "7", 117559590, UNCHECKED_DI_CALL, "I/I", "CFTR", "F508del"),
        ("GRCh37", "i3003137", "11", 5248232, UNCHECKED_VENDOR_PROBE, "T/T", "HBB", "HbS"),
        ("GRCh38", "i3003137", "11", 5227002, UNCHECKED_VENDOR_PROBE, "T/T", "HBB", "HbS"),
    ],
)
def test_exact_position_vendor_probe_named_inline_and_removed_from_rollup(
    build: str,
    probe: str,
    chrom: str,
    pos: int,
    reason: str,
    call: str,
    expected_gene: str,
    expected_name: str,
) -> None:
    hv = load_high_value_snps()
    other_calls = [
        UncheckedCall(
            site=probe,
            call=call,
            reason=reason,
            plp_gene=expected_gene,
            chromosome=chrom,
            position=pos,
        ),
        # Another non-high-value probe of the same kind stays rolled up.
        UncheckedCall(
            site="i9999999",
            call=call,
            reason=reason,
            plp_gene="OTHER",
            chromosome="1",
            position=123456,
        ),
    ]
    sites = unchecked_sites(hv, [], {}, [], other_calls, build=build)
    assert len(sites) == 2

    inline, rollup_lines = unchecked_rollup(sites)
    assert len(inline) == 1
    hit = inline[0]
    assert hit.rsid == probe
    assert hit.gene == expected_gene
    assert hit.name == expected_name
    assert hit.high_value is True
    assert hit.named_inline is True
    assert f"{expected_gene} {expected_name} ({probe})" in hit.text
    # Single-locus probes keep the exact 6-key JSON contract unchanged.
    assert set(hit.to_dict()) == {"rsid", "gene", "name", "reason", "call", "message"}
    assert hit.chromosome == chrom
    assert hit.position == pos

    # Total conservation: 1 named inline + 1 rolled up = 2 total sites.
    assert len(rollup_lines) == 1
    assert rollup_lines[0].startswith("1 ")


@pytest.mark.parametrize("delta", [-1, 1])
@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_near_miss_vendor_probe_does_not_match_high_value(delta: int, build: str) -> None:
    hv = load_high_value_snps()
    brca1 = hv["rs80357906"]
    loc = brca1.locus(build)
    assert loc is not None
    chrom, pos = loc

    sites = unchecked_sites(
        hv,
        [],
        {},
        [],
        [
            UncheckedCall(
                site="i4000999",
                call="D/D",
                reason=UNCHECKED_DI_CALL,
                plp_gene="BRCA1",
                chromosome=chrom,
                position=pos + delta,
            )
        ],
        build=build,
    )
    assert len(sites) == 1
    assert sites[0].high_value is False
    assert sites[0].named_inline is False
    inline, rollup_lines = unchecked_rollup(sites)
    assert inline == []
    assert len(rollup_lines) == 1
    assert rollup_lines[0].startswith("1 ")


def test_wrong_build_coordinate_does_not_match_vendor_probe() -> None:
    hv = load_high_value_snps()
    # GRCh37 BRCA1 coordinate must NOT match when active build is GRCh38.
    sites = unchecked_sites(
        hv,
        [],
        {},
        [],
        [
            UncheckedCall(
                site="i4000378",
                call="D/D",
                reason=UNCHECKED_DI_CALL,
                plp_gene="BRCA1",
                chromosome="17",
                position=41209079,
            )
        ],
        build="GRCh38",
    )
    assert len(sites) == 1
    assert sites[0].high_value is False
    assert sites[0].named_inline is False


def test_clinvar_unchecked_loci_propagates_through_pipeline_helper(tmp_path) -> None:
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.models import Variant
    from allelix.reports._pipeline import _unchecked_calls

    db = tmp_path / "clinvar.GRCh37.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (
            "rs334",
            "11",
            5248232,
            "T",
            "A",
            "Pathogenic",
            "Sickle cell anemia",
            "HBB",
            "criteria provided, multiple submitters, no conflicts",
            "criteria provided, multiple submitters, no conflicts",
            "15041",
            "Pathogenic",
        ),
    )
    conn.commit()
    conn.close()

    annotator = ClinVarAnnotator(tmp_path, builds=("GRCh37",))
    probe = Variant("i3003137", "11", 5248232, "T", "T", build="GRCh37")
    assert list(annotator.batch_annotate([probe])) == []
    assert annotator.unchecked_loci()[("i3003137", UNCHECKED_VENDOR_PROBE)] == ("11", 5248232)

    calls = _unchecked_calls(annotator, [probe], set(), None, "GRCh37")
    hv = load_high_value_snps()
    sites = unchecked_sites(hv, [], {}, [], calls, build="GRCh37")
    inline, rollup_lines = unchecked_rollup(sites)
    assert len(inline) == 1
    assert inline[0].rsid == "i3003137"
    assert inline[0].gene == "HBB"
    assert inline[0].name == "HbS"
    assert rollup_lines == []
    annotator.close()


def test_extra_high_value_yaml_normalizes_chr_prefix(tmp_path) -> None:
    extra = tmp_path / "custom_hv.yaml"
    extra.write_text(
        "- rsid: rs999999999\n"
        "  gene: TESTGENE\n"
        "  name: CustomVariant\n"
        "  chromosome: chr17\n"
        "  pos_grch37: 12345\n"
        "  pos_grch38: 67890\n"
        "  note: Custom note\n",
        encoding="utf-8",
    )
    hv = load_high_value_snps(extra_paths=[extra])
    assert hv["rs999999999"].chromosome == "17"
    assert hv["rs999999999"].locus("GRCh38") == ("17", 67890)

    call = UncheckedCall(
        site="i8888888",
        call="D/D",
        reason=UNCHECKED_DI_CALL,
        plp_gene="TESTGENE",
        chromosome="17",
        position=67890,
    )
    sites = unchecked_sites(hv, [], {}, [], [call], build="GRCh38")
    inline, rollup_lines = unchecked_rollup(sites)
    assert len(inline) == 1
    assert inline[0].gene == "TESTGENE"
    assert inline[0].name == "CustomVariant"
    assert rollup_lines == []


def test_all_28_curated_grch38_vendor_probes_surface_unchecked_independently_of_clinvar_plp(
    tmp_path,
) -> None:
    """Every curated high-value probe surfaces unchecked (naming only, never D/I interpreted)."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.parsers.twentythreeandme import TwentyThreeAndMeParser
    from allelix.reports._pipeline import run_analysis

    hv = load_high_value_snps()
    assert len(hv) == 28

    # Seed ClinVar with P/LP rows at only 2 of the 28 sites (BRCA1 & CFTR).
    db = tmp_path / "clinvar.GRCh38.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs80357906",
                "17",
                43057062,
                "A",
                "AG",
                "Pathogenic",
                "Hereditary breast cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "17677",
                "Pathogenic",
            ),
            (
                "rs113993960",
                "7",
                117559590,
                "ATCT",
                "A",
                "Pathogenic",
                "Cystic fibrosis",
                "CFTR",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "7105",
                "Pathogenic",
            ),
        ],
    )
    conn.commit()
    conn.close()

    # Build a 23andMe file with one vendor probe at every single one of the 28 curated GRCh38 loci
    # (using D/I on the first entry APOE rs429358 and base calls on the rest).
    lines = [
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026",
        "# rsid\tchromosome\tposition\tgenotype",
    ]
    probe_to_snp = {}
    for idx, (rsid, snp) in enumerate(sorted(hv.items()), start=1):
        loc = snp.locus("GRCh38")
        assert loc is not None
        probe = f"i4000{idx:03d}"
        gt = "DI" if rsid == "rs429358" else "AG"
        lines.append(f"{probe}\t{loc[0]}\t{loc[1]}\t{gt}")
        probe_to_snp[probe] = (rsid, snp, gt)

    arr = tmp_path / "all_28_probes.txt"
    arr.write_text("\n".join(lines) + "\n", encoding="utf-8")

    clinvar = ClinVarAnnotator(tmp_path, builds=("GRCh38",))
    with clinvar:
        res = run_analysis(
            arr,
            TwentyThreeAndMeParser(),
            [clinvar],
            build_override="GRCh38",
            high_value_rsids=set(hv),
        )
    # Strictly naming only: zero ClinVar interpretations, ADR-0051 i_probes_at_plp_loci stays 2.
    assert res.annotations == []
    assert res.probe_classes is not None
    assert res.probe_classes["i_probes_at_plp_loci"] == 2

    sites = unchecked_sites(
        hv, res.hv_variants, res.di_calls_at_plp, [], res.unchecked_calls, build="GRCh38"
    )
    inline, rollup_lines = unchecked_rollup(sites)
    assert len(sites) == 28
    assert len(inline) == 28
    assert rollup_lines == []
    by_probe = {s.rsid: s for s in inline}
    assert set(by_probe) == set(probe_to_snp)
    for probe, (_rsid, snp, gt) in probe_to_snp.items():
        site = by_probe[probe]
        assert site.high_value is True
        assert site.named_inline is True
        assert site.gene == snp.gene
        assert site.call == f"{gt[0]}/{gt[1]}"
        expected_reason = UNCHECKED_DI_CALL if gt == "DI" else UNCHECKED_VENDOR_PROBE
        assert site.reason == expected_reason


@pytest.mark.parametrize("reverse_order", [False, True], ids=["forward", "reversed"])
def test_vendor_probes_normalize_chr_prefix_preserve_reused_id_loci_and_merge_conflicting_calls(
    tmp_path, reverse_order: bool
) -> None:
    """chr19 spelling, reused probe ID across two APOE loci, and conflicting calls stay exact."""
    from allelix.parsers.twentythreeandme import TwentyThreeAndMeParser
    from allelix.reports._pipeline import run_analysis

    hv = load_high_value_snps()
    rows = [
        "i999\tchr19\t44908684\tCT",
        "i999\tchr19\t44908822\tCC",
        "i999\tchr19\t44908684\tTT",
    ]
    if reverse_order:
        rows.reverse()
    arr = tmp_path / f"reused_{int(reverse_order)}.txt"
    arr.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026\n"
        "# rsid\tchromosome\tposition\tgenotype\n" + "\n".join(rows) + "\n",
        encoding="utf-8",
    )
    res = run_analysis(
        arr,
        TwentyThreeAndMeParser(),
        [],
        build_override="GRCh38",
        high_value_rsids=set(hv),
    )
    sites = unchecked_sites(
        hv, res.hv_variants, res.di_calls_at_plp, [], res.unchecked_calls, build="GRCh38"
    )
    assert len(sites) == 2
    by_locus = {(s.chromosome, s.position): s for s in sites}
    assert set(by_locus) == {("19", 44908684), ("19", 44908822)}
    assert by_locus[("19", 44908684)].call == "C/T; T/T"
    assert by_locus[("19", 44908822)].call == "C/C"
    assert "chr19:44908684" in by_locus[("19", 44908684)].text
    assert "chr19:44908822" in by_locus[("19", 44908822)].text
    assert all(s.gene == "APOE" and s.high_value for s in sites)


@pytest.mark.parametrize("reverse_order", [False, True], ids=["forward", "reversed"])
def test_reused_vendor_probe_preserves_both_loci_across_clinvar_json_html_drawer_and_print(
    tmp_path, reverse_order: bool
) -> None:
    """Reused i999 at two APOE or two BRCA1 ClinVar loci stays two distinct sites everywhere."""
    import json
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.parsers.twentythreeandme import TwentyThreeAndMeParser
    from allelix.reports._pipeline import run_analysis
    from allelix.reports.html import render_html
    from allelix.reports.json_report import render_json

    db = tmp_path / "clinvar.GRCh38.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            2,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.executemany(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                "rs80357336",
                "17",
                43057062,
                "A",
                "G",
                "Pathogenic",
                "Hereditary breast cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "17677",
                "Pathogenic",
            ),
            (
                "rs886040303",
                "17",
                43091434,
                "C",
                "T",
                "Pathogenic",
                "Hereditary breast cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "17678",
                "Pathogenic",
            ),
        ],
    )
    conn.commit()
    conn.close()

    hv = load_high_value_snps()
    # Both APOE high-value sites AND both BRCA1 ClinVar P/LP sites reuse i999 / i888.
    rows = [
        "i999\t19\t44908684\tCC",
        "i999\t19\t44908822\tCC",
        "i888\t17\t43057062\tAA",
        "i888\t17\t43091434\tCC",
    ]
    if reverse_order:
        rows.reverse()
    arr = tmp_path / f"reused_full_{int(reverse_order)}.txt"
    arr.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026\n"
        "# rsid\tchromosome\tposition\tgenotype\n" + "\n".join(rows) + "\n",
        encoding="utf-8",
    )
    cv = ClinVarAnnotator(tmp_path, builds=("GRCh38",))
    with cv:
        res = run_analysis(
            arr,
            TwentyThreeAndMeParser(),
            [cv],
            build_override="GRCh38",
            high_value_rsids=set(hv),
        )
    sites = unchecked_sites(
        hv, res.hv_variants, res.di_calls_at_plp, [], res.unchecked_calls, build="GRCh38"
    )
    assert len(sites) == 4
    loci = {(s.rsid, s.chromosome, s.position) for s in sites}
    assert loci == {
        ("i999", "19", 44908684),
        ("i999", "19", 44908822),
        ("i888", "17", 43057062),
        ("i888", "17", 43091434),
    }

    j_out = tmp_path / f"reused_full_{int(reverse_order)}.json"
    render_json(res, output_path=j_out, high_value_unchecked=[s.to_dict() for s in sites])
    payload = json.loads(j_out.read_text(encoding="utf-8"))
    j_entries = payload["high_value_unchecked"]
    assert len(j_entries) == 4
    assert {(e["rsid"], e["chromosome"], e["position"]) for e in j_entries} == loci
    assert len({e["message"] for e in j_entries}) == 4

    inline, counted = unchecked_rollup(sites)
    h_out = tmp_path / f"reused_full_{int(reverse_order)}.html"
    render_html(
        res,
        output_path=h_out,
        high_value_unchecked=[s.text for s in sites],
        high_value_unchecked_named=[s.text for s in inline],
        high_value_unchecked_counts=counted,
        high_value_unchecked_sites=sites,
    )
    html = h_out.read_text(encoding="utf-8")
    assert "4 unchecked sites" in html
    assert "i999, chr19:44908684" in html
    assert "i999, chr19:44908822" in html
    # Both APOE sites appear in the 1-Page Printable Summary without collapsing
    print_section = html.split('id="print-summary"', 1)[1]
    assert "chr19:44908684" in print_section
    assert "chr19:44908822" in print_section
