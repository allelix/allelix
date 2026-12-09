# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for ADR-0074 section 3: post-carrier biallelic dedup, multi-ALT keying & voting."""

from __future__ import annotations

import csv
import json
from typing import TYPE_CHECKING

import pytest

from allelix.annotators.gwas import GWASCatalogAnnotator
from allelix.annotators.rsid_identity import RsidIdentityAnnotator
from allelix.databases.gwas_loader import load_gwas_tsv
from allelix.databases.rsid_identity_loader import write_identity_db
from allelix.models import Variant
from allelix.reports._pipeline import AnalysisResult, rollup_gwas_duplicates
from allelix.reports.json_report import render_json

if TYPE_CHECKING:
    from pathlib import Path

_FIELDS = [
    "SNPS",
    "STRONGEST SNP-RISK ALLELE",
    "DISEASE/TRAIT",
    "MAPPED_TRAIT",
    "MAPPED_TRAIT_URI",
    "P-VALUE",
    "PVALUE_MLOG",
    "OR or BETA",
    "95% CI (TEXT)",
    "MAPPED_GENE",
    "STUDY ACCESSION",
    "PUBMEDID",
    "RISK ALLELE FREQUENCY",
]


def _build_gwas(data_dir: Path, rows: list[dict[str, str]]) -> None:
    data_dir.mkdir(parents=True, exist_ok=True)
    tsv = data_dir / "gwas.tsv"
    with tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=_FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    load_gwas_tsv(tsv, data_dir / "gwas.sqlite", source_url="test://gwas")
    tsv.unlink()


def _mk_row(
    rsid: str,
    allele: str,
    trait: str,
    *,
    p: str = "1e-20",
    effect: str = "1.5",
    ci: str = "[1.2-1.8]",
    uri: str = "http://ebi/EFO_1",
    study: str = "GCST1",
) -> dict[str, str]:
    return {
        "SNPS": rsid,
        "STRONGEST SNP-RISK ALLELE": f"{rsid}-{allele}" if allele else f"{rsid}-?",
        "DISEASE/TRAIT": trait,
        "MAPPED_TRAIT": trait,
        "MAPPED_TRAIT_URI": uri,
        "P-VALUE": p,
        "PVALUE_MLOG": "",
        "OR or BETA": effect,
        "95% CI (TEXT)": ci,
        "MAPPED_GENE": "TESTGENE",
        "STUDY ACCESSION": study,
        "PUBMEDID": "1001",
        "RISK ALLELE FREQUENCY": "0.30",
    }


def test_biallelic_post_carrier_dedup_prevents_homozygote_false_negatives(tmp_path: Path) -> None:
    """0/1 deduplicates to 1 row (original allele/effect); 1/1 and 0/0 both keep their row."""
    data = tmp_path / "data"
    rs = "rs770001"
    _build_gwas(
        data,
        [
            # Opposite-allele protective row has smaller p-value (1e-40).
            _mk_row(
                rs, "G", "Coronary disease", p="1e-40", effect="0.67", ci="[0.55-0.80]", study="S1"
            ),
            # Risk allele row has p-value 1e-20.
            _mk_row(
                rs, "A", "Coronary disease", p="1e-20", effect="1.50", ci="[1.30-1.75]", study="S2"
            ),
        ],
    )
    write_identity_db(
        [(rs, "1", 1000, "G", "A", 1000, "G", "A", 0)],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://id",
        downloaded_at="2026-01-01T00:00:00Z",
    )

    with (
        RsidIdentityAnnotator(data) as ident,
        GWASCatalogAnnotator(
            data, filter_traits=False, forward_site_provider=ident.forward_sites
        ) as gwas,
    ):
        # 0/1 heterozygote (G/A): deduplicates to 1 row — the more significant G protective row,
        # keeping original author-reported allele and decreases direction (never fabricated 1/OR).
        het = Variant(rs, "1", 1000, "G", "A", build="GRCh38", ref="G", ref_from_input=True)
        het_anns = list(gwas.batch_annotate([het]))
        assert len(het_anns) == 1
        assert het_anns[0].alt == "G"
        assert het_anns[0].effect_direction == "decreases"
        assert het_anns[0].p_value == pytest.approx(1e-40)

        # 1/1 homozygote (A/A): protective G not carried -> A risk row fires (no false negative).
        hom_alt = Variant(rs, "1", 1000, "A", "A", build="GRCh38", ref="G", ref_from_input=True)
        alt_anns = list(gwas.batch_annotate([hom_alt]))
        assert len(alt_anns) == 1
        assert alt_anns[0].alt == "A"
        assert alt_anns[0].effect_direction == "increases"
        assert alt_anns[0].p_value == pytest.approx(1e-20)

        # 0/0 homozygote (G/G): risk A is not carried -> G protective row fires.
        hom_ref = Variant(rs, "1", 1000, "G", "G", build="GRCh38", ref="G", ref_from_input=True)
        ref_anns = list(gwas.batch_annotate([hom_ref]))
        assert len(ref_anns) == 1
        assert ref_anns[0].alt == "G"
        assert ref_anns[0].effect_direction == "decreases"


def test_multiallelic_site_preserves_distinct_or_gt_1_alleles_and_null_risk(
    tmp_path: Path,
) -> None:
    """Resolved >=3-allele site never suppresses distinct OR>1 alleles or collapses MTAG twins."""
    data = tmp_path / "data"
    rs = "rs770002"
    _build_gwas(
        data,
        [
            _mk_row(rs, "A", "Immune trait", p="1e-25", effect="1.8", ci="[1.5-2.1]", study="S1"),
            _mk_row(rs, "G", "Immune trait", p="1e-20", effect="2.1", ci="[1.7-2.5]", study="S2"),
            _mk_row(
                rs, "G", "Immune trait (MTAG)", p="1e-18", effect="1.9", ci="[1.5-2.3]", study="S3"
            ),
            _mk_row(rs, "", "Immune trait", p="1e-15", effect="1.4", ci="[1.2-1.7]", study="S4"),
        ],
    )

    # 3-allele locus: REF=A, ALT1=G, ALT2=AT (both A and G resolve unambiguously on forward).
    def forward_sites(rsids: set[str], build: str) -> dict[str, tuple[str, int, frozenset[str]]]:
        return {rs: ("1", 2000, frozenset({"A", "G", "AT"}))}

    with GWASCatalogAnnotator(
        data, filter_traits=False, forward_site_provider=forward_sites
    ) as gwas:
        call = Variant(rs, "1", 2000, "A", "G", build="GRCh38", ref="A", ref_from_input=True)
        anns = list(gwas.batch_annotate([call]))
        assert gwas.run_counts()["forward_conflict"] == 0
        # Distinct forward alleles A, G, and risk_allele IS NULL are all preserved!
        assert {(a.alt, a.trait) for a in anns} == {
            ("A", "Immune trait"),
            ("G", "Immune trait"),
            ("G", "Immune trait (MTAG)"),
            ("", "Immune trait"),
        }
        # MTAG rollup collapses G's plain+MTAG twin, leaving A, G, and NULL separate.
        rolled = rollup_gwas_duplicates(anns)
        assert {(a.alt, a.trait) for a in rolled} == {
            ("A", "Immune trait"),
            ("G", "Immune trait"),
            ("", "Immune trait"),
        }


def test_fifty_studies_plus_complement_beat_single_outlier_on_biallelic_site(
    tmp_path: Path,
) -> None:
    """50 agreeing plus+complement studies beat 1 minority outlier (no 1-vs-1 tie collapse)."""
    data = tmp_path / "data"
    rs = "rs770003"
    rows = [_mk_row(rs, "A", "Trait X", p=f"1e-{10 + i}", study=f"SA{i}") for i in range(30)]
    rows += [_mk_row(rs, "T", "Trait X", p=f"1e-{10 + i}", study=f"ST{i}") for i in range(20)]
    rows.append(_mk_row(rs, "G", "Trait X", p="1e-300", study="SG0"))
    _build_gwas(data, rows)
    write_identity_db(
        [(rs, "1", 3000, "G", "A", 3000, "G", "A", 0)],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://id",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    with (
        RsidIdentityAnnotator(data) as ident,
        GWASCatalogAnnotator(
            data, filter_traits=False, forward_site_provider=ident.forward_sites
        ) as gwas,
    ):
        call = Variant(rs, "1", 3000, "G", "A", build="GRCh38", ref="G", ref_from_input=True)
        anns = list(gwas.batch_annotate([call]))
        assert len(anns) == 1
        assert anns[0].alt == "A"
        assert gwas.run_counts()["forward_conflict"] == 1


def test_palindromic_at_cg_sites_never_guess_strand_from_raf(tmp_path: Path) -> None:
    """ADR-0074 section 4: palindromic A/T and C/G sites still abstain as palindromic."""
    data = tmp_path / "data"
    _build_gwas(
        data,
        [
            _mk_row("rs770010", "A", "Trait AT", p="1e-30"),
            _mk_row("rs770011", "C", "Trait CG", p="1e-30"),
        ],
    )
    write_identity_db(
        [
            ("rs770010", "1", 4000, "A", "T", 4000, "A", "T", 1),
            ("rs770011", "1", 5000, "C", "G", 5000, "C", "G", 1),
        ],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://id",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    with (
        RsidIdentityAnnotator(data) as ident,
        GWASCatalogAnnotator(
            data, filter_traits=False, forward_site_provider=ident.forward_sites
        ) as gwas,
    ):
        calls = [
            Variant("rs770010", "1", 4000, "A", "T", build="GRCh38", ref="A", ref_from_input=True),
            Variant("rs770011", "1", 5000, "C", "G", build="GRCh38", ref="C", ref_from_input=True),
        ]
        assert list(gwas.batch_annotate(calls)) == []
        assert gwas.run_counts()["palindromic"] == 2


def test_direction_votes_survive_display_row_uri_dedup_mixed_cases(
    tmp_path: Path,
) -> None:
    """Auxiliary gwas_direction_votes preserves votes across MAPPED_TRAIT_URI boundaries."""
    data = tmp_path / "data"
    # Case 1: 1 strong A/D/U1 + 3 weak A/D/U2 + 1 G/E/U2 -> A wins 3-1 in U2, G/E abstains.
    rs1 = "rs770020"
    rows1 = [
        _mk_row(rs1, "A", "Disease D", p="1e-80", effect="1.6", uri="http://ebi/U1", study="S1"),
        _mk_row(rs1, "A", "Disease D", p="1e-10", effect="1.4", uri="http://ebi/U2", study="S2"),
        _mk_row(rs1, "A", "Disease D", p="1e-9", effect="1.3", uri="http://ebi/U2", study="S3"),
        _mk_row(rs1, "A", "Disease D", p="1e-8", effect="1.2", uri="http://ebi/U2", study="S4"),
        _mk_row(rs1, "G", "Disease E", p="1e-15", effect="1.5", uri="http://ebi/U2", study="S5"),
    ]
    # Case 2: 10 A/EFO_305 + 1 strong A/MONDO_7254 + 1 complement T/EFO_305 + 1 G/EFO_305 outlier
    # -> 11-vs-1 A wins EFO_305 (complement T finding survives, G outlier abstains).
    rs2 = "rs770021"
    rows2 = [
        _mk_row(
            rs2,
            "A",
            "Breast cancer",
            p=f"1e-{15 + i}",
            effect="1.5",
            uri="http://ebi/EFO_305",
            study=f"B{i}",
        )
        for i in range(10)
    ]
    rows2.extend(
        [
            _mk_row(
                rs2,
                "A",
                "Breast cancer",
                p="1e-80",
                effect="1.6",
                uri="http://ebi/MONDO_7254",
                study="BM1",
            ),
            _mk_row(
                rs2,
                "T",
                "Invasive breast cancer",
                p="1e-30",
                effect="1.5",
                uri="http://ebi/EFO_305",
                study="BT1",
            ),
            _mk_row(
                rs2,
                "G",
                "ER-negative breast cancer",
                p="1e-10",
                effect="1.3",
                uri="http://ebi/EFO_305",
                study="BG1",
            ),
        ]
    )
    _build_gwas(data, rows1 + rows2)
    write_identity_db(
        [
            (rs1, "1", 6000, "G", "A", 6000, "G", "A", 0),
            (rs2, "1", 7000, "G", "A", 7000, "G", "A", 0),
        ],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://id",
        downloaded_at="2026-01-01T00:00:00Z",
    )

    with (
        RsidIdentityAnnotator(data) as ident,
        GWASCatalogAnnotator(
            data, filter_traits=False, forward_site_provider=ident.forward_sites
        ) as gwas,
    ):
        c1 = Variant(rs1, "1", 6000, "G", "A", build="GRCh38", ref="G", ref_from_input=True)
        anns1 = list(gwas.batch_annotate([c1]))
        assert [(a.trait, a.alt) for a in anns1] == [("Disease D", "A")]
        assert gwas.run_counts()["forward_conflict"] == 1

    with (
        RsidIdentityAnnotator(data) as ident,
        GWASCatalogAnnotator(
            data, filter_traits=False, forward_site_provider=ident.forward_sites
        ) as gwas,
    ):
        c2 = Variant(rs2, "1", 7000, "G", "A", build="GRCh38", ref="G", ref_from_input=True)
        anns2 = list(gwas.batch_annotate([c2]))
        assert {(a.trait, a.alt) for a in anns2} == {
            ("Breast cancer", "A"),
            ("Invasive breast cancer", "A"),
        }
        assert gwas.run_counts()["forward_conflict"] == 1


def test_phecode_rollup_and_json_report_preserve_multiallelic_and_complement_winner(
    tmp_path: Path,
) -> None:
    """Rendered JSON preserves multi-ALT PheCode findings and complement-strand winner details."""
    data = tmp_path / "data"
    rs_multi = "rs770030"
    rs_comp = "rs770031"
    _build_gwas(
        data,
        [
            # Multi-allelic {A, G, AT}: unspecified row is most significant (1e-40)
            # but must NOT swallow A or G PheCode findings in rollup or JSON output.
            _mk_row(rs_multi, "", "Trait (PheCode 411.4)", p="1e-40", effect="1.4", study="M0"),
            _mk_row(rs_multi, "A", "Trait (PheCode 411.4)", p="1e-25", effect="1.8", study="M1"),
            _mk_row(rs_multi, "G", "Trait (PheCode 411.4)", p="1e-20", effect="2.1", study="M2"),
            # Complement-strand winner on forward {G, A}: study reports T with OR=0.7 [0.6-0.8].
            _mk_row(
                rs_comp,
                "T",
                "Cardio trait",
                p="1e-30",
                effect="0.7",
                ci="[0.6-0.8]",
                study="C1",
            ),
            _mk_row(
                rs_comp,
                "G",
                "Cardio trait",
                p="1e-12",
                effect="1.3",
                ci="[1.1-1.5]",
                study="C2",
            ),
        ],
    )

    def forward_sites(rsids: set[str], build: str) -> dict[str, tuple[str, int, frozenset[str]]]:
        return {
            rs_multi: ("1", 8000, frozenset({"A", "G", "AT"})),
            rs_comp: ("1", 9000, frozenset({"G", "A"})),
        }

    with GWASCatalogAnnotator(
        data, filter_traits=False, forward_site_provider=forward_sites
    ) as gwas:
        calls = [
            Variant(rs_multi, "1", 8000, "A", "G", build="GRCh38", ref="A", ref_from_input=True),
            Variant(rs_comp, "1", 9000, "G", "A", build="GRCh38", ref="G", ref_from_input=True),
        ]
        anns = list(gwas.batch_annotate(calls))

    result = AnalysisResult(
        file_path=tmp_path / "sample.vcf",
        parser_name="vcf",
        parser_display_name="VCF",
        sample_id="S1",
        build="GRCh38",
        total_variants=2,
        skipped_count=0,
        annotators_used=[("GWAS Catalog", "2026-01-01")],
        annotations=anns,
    )
    json_out = tmp_path / "report.json"
    render_json(result, output_path=json_out, min_magnitude=0.0)
    payload = json.loads(json_out.read_text(encoding="utf-8"))
    multi_items = [a for a in payload["annotations"] if a["rsid"] == rs_multi]
    assert {a["alt"] for a in multi_items} == {"", "A", "G"}

    comp_items = [a for a in payload["annotations"] if a["rsid"] == rs_comp]
    assert len(comp_items) == 1
    assert comp_items[0]["alt"] == "A"
    assert comp_items[0]["effect_direction"] == "decreases"
    assert "OR=0.7 [0.6-0.8]" in comp_items[0]["description"]
    assert "reported allele: T" in comp_items[0]["description"]


def test_single_variant_annotate_and_beta_effect_description(tmp_path: Path) -> None:
    """Single-variant annotate() queries gwas_direction_votes and formats beta/untyped effects."""
    data = tmp_path / "data"
    rs = "rs770040"
    _build_gwas(
        data,
        [
            _mk_row(
                rs,
                "T",
                "Height beta",
                p="1e-25",
                effect="0.25",
                ci="[0.15-0.35] unit decrease",
                study="B1",
            ),
            _mk_row(rs, "T", "Untyped effect", p="1e-12", effect="1.2", ci="", study="U1"),
            _mk_row(rs, "T", "CI only", p="1e-10", effect="", ci="[note]", study="N1"),
        ],
    )
    write_identity_db(
        [(rs, "1", 9500, "G", "A", 9500, "G", "A", 0)],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://id",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    with (
        RsidIdentityAnnotator(data) as ident,
        GWASCatalogAnnotator(
            data, filter_traits=False, forward_site_provider=ident.forward_sites
        ) as gwas,
    ):
        call = Variant(rs, "1", 9500, "G", "A", build="GRCh38", ref="G", ref_from_input=True)
        anns = {a.trait: a for a in gwas.annotate(call)}
        assert "beta=0.25 [0.15-0.35] unit decrease" in anns["Height beta"].description
        assert "reported allele: T" in anns["Height beta"].description
        assert "effect=1.2" in anns["Untyped effect"].description
        assert "[note]" in anns["CI only"].description


def test_exact_or_text_preserved_and_corrupt_vote_table_fails_closed(tmp_path: Path) -> None:
    """High-precision OR text survives verbatim and misnamed vote columns fail closed."""
    import contextlib
    import sqlite3

    from allelix.databases.cache_state import CacheState
    from allelix.databases.gwas_loader import schema_is_current

    data = tmp_path / "data"
    rs = "rs770050"
    _build_gwas(
        data,
        [
            _mk_row(
                rs,
                "T",
                "Precision OR trait",
                p="1e-25",
                effect="1.0000001",
                ci="[1.00000001-1.000001]",
                study="P1",
            ),
        ],
    )
    write_identity_db(
        [(rs, "1", 9600, "G", "A", 9600, "G", "A", 0)],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://id",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    with (
        RsidIdentityAnnotator(data) as ident,
        GWASCatalogAnnotator(
            data, filter_traits=False, forward_site_provider=ident.forward_sites
        ) as gwas,
    ):
        call = Variant(rs, "1", 9600, "G", "A", build="GRCh38", ref="G", ref_from_input=True)
        anns = list(gwas.batch_annotate([call]))
        assert len(anns) == 1
        assert anns[0].alt == "A"
        assert anns[0].effect_direction == "increases"
        assert "OR=1.0000001 [1.00000001-1.000001]" in anns[0].description
        assert "reported allele: T" in anns[0].description

    # Misnamed column in gwas_direction_votes must fail readiness AND fail closed on query.
    db = data / "gwas.sqlite"
    with contextlib.closing(sqlite3.connect(db)) as conn:
        conn.execute("DROP TABLE gwas_direction_votes")
        conn.execute(
            "CREATE TABLE gwas_direction_votes ("
            "rsid TEXT, group_kind TEXT, group_value TEXT, risk_allele TEXT, bad_col INTEGER)"
        )
        conn.commit()
    assert not schema_is_current(db)
    with (
        RsidIdentityAnnotator(data) as ident,
        GWASCatalogAnnotator(
            data, filter_traits=False, forward_site_provider=ident.forward_sites
        ) as gwas,
    ):
        assert gwas.cache_status().state is CacheState.OUTDATED
        call = Variant(rs, "1", 9600, "G", "A", build="GRCh38", ref="G", ref_from_input=True)
        with pytest.raises(sqlite3.OperationalError):
            gwas.annotate(call)
        with pytest.raises(sqlite3.OperationalError):
            list(gwas.batch_annotate([call]))
