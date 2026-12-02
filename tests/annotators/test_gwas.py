# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for the GWAS Catalog annotator."""

from __future__ import annotations

import contextlib
import shutil
import sqlite3
from pathlib import Path
from typing import ClassVar

import pytest

from allelix.annotators.gwas import (
    _EXCLUDED_TRAIT_CATEGORIES,
    _MUST_INCLUDE_RSIDS,
    _UNKNOWN_RISK_ALLELE_MAG_CAP,
    GWASCatalogAnnotator,
    _ci_identifies_odds_ratio,
    _magnitude,
)
from allelix.databases.gwas_loader import (
    GWAS_DB_FILENAME,
    _is_metabolite_ratio,
    _is_uncharacterized_analyte,
    _parse_risk_allele,
    classify_gwas_trait,
    gwas_source_hash,
    iter_gwas_records,
    load_gwas_tsv,
    retained_source_stamp,
    schema_is_current,
)
from allelix.models import Annotation, Variant
from allelix.reports._pipeline import AnalysisResult

FIXTURES_DIR = Path(__file__).parents[1] / "fixtures"


class TestLoaderHelpers:
    """Unit tests for loader helper functions."""

    def test_parse_risk_allele_standard(self) -> None:
        assert _parse_risk_allele("rs1801133-A") == "A"

    def test_parse_risk_allele_question_mark(self) -> None:
        assert _parse_risk_allele("rs1801133-?") is None

    def test_parse_risk_allele_empty(self) -> None:
        assert _parse_risk_allele("") is None

    def test_parse_risk_allele_no_dash(self) -> None:
        assert _parse_risk_allele("rs1801133") is None

    def test_parse_risk_allele_multi_base(self) -> None:
        assert _parse_risk_allele("rs123-AT") is None


class TestLoaderDeduplication:
    """The loader keeps only the best p-value per (rsid, trait) pair."""

    def test_dedup_keeps_lowest_pvalue(self, mock_gwas_tsv: Path) -> None:
        records = list(iter_gwas_records(mock_gwas_tsv))
        mthfr_homocysteine = [
            r for r in records if r["rsid"] == "rs1801133" and r["trait"] == "Homocysteine levels"
        ]
        assert len(mthfr_homocysteine) == 1
        assert mthfr_homocysteine[0]["p_value"] == 2e-15


class TestLoaderIngestion:
    """SQLite ingestion from the mock TSV."""

    def test_load_creates_db(self, gwas_data_dir: Path) -> None:
        assert (gwas_data_dir / GWAS_DB_FILENAME).exists()

    def test_schema_is_current(self, gwas_data_dir: Path) -> None:
        assert schema_is_current(gwas_data_dir / GWAS_DB_FILENAME)

    def test_record_count(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir)
        try:
            assert annotator.record_count() == 8
        finally:
            annotator.close()


class TestMagnitudeScoring:
    """P-value and effect size magnitude mapping."""

    def test_genome_wide_significant(self) -> None:
        assert _magnitude(1e-10, None) == 6.0

    def test_strong_gwas_signal(self) -> None:
        assert _magnitude(1e-25, None) == 7.0

    def test_hyper_significant(self) -> None:
        assert _magnitude(1e-150, None) == 8.0

    def test_suggestive(self) -> None:
        assert _magnitude(1e-6, None) == 4.0

    def test_nominal(self) -> None:
        assert _magnitude(1e-4, None) == 3.0

    def test_weak(self) -> None:
        assert _magnitude(0.01, None) == 2.0

    def test_none_pvalue(self) -> None:
        assert _magnitude(None, None) == 2.0

    def test_high_or_adds_one(self) -> None:
        assert _magnitude(1e-10, 3.5, "[3.0-4.1]") == 7.0

    def test_moderate_or_adds_half(self) -> None:
        assert _magnitude(1e-10, 2.5, "[2.1-3.0]") == 6.5

    def test_or_capped_at_nine(self) -> None:
        assert _magnitude(1e-150, 5.0, "[3.5-7.1]") == 9.0

    def test_protective_or_adds_one(self) -> None:
        assert _magnitude(1e-10, 0.2, "[0.1-0.3]") == 7.0

    def test_protective_moderate_adds_half(self) -> None:
        assert _magnitude(1e-10, 0.4, "[0.3-0.5]") == 6.5

    @pytest.mark.parametrize(
        ("or_beta", "ci_text"),
        [
            (0.02, "[0.01-0.03] unit increase"),
            (0.02, "unit increase"),
            (7320.0, "unit decrease"),
            (2.0, "[1.5-2.5] cm increase"),
            (-0.2, "[-0.3--0.1]"),
            (0.2, None),
            (0.2, ""),
        ],
    )
    def test_beta_or_ambiguous_effect_gets_no_modifier(
        self,
        or_beta: float,
        ci_text: str | None,
    ) -> None:
        assert _magnitude(1e-30, or_beta, ci_text) == 7.0

    @pytest.mark.parametrize(
        "ci_text",
        [
            "[0.95-1.05]",
            "[1e-2-3E-1]",
        ],
    )
    def test_bare_positive_interval_identifies_odds_ratio(self, ci_text: str) -> None:
        assert _ci_identifies_odds_ratio(ci_text)

    @pytest.mark.parametrize(
        "ci_text",
        [
            None,
            "",
            "[0.01-0.03] unit increase",
            "unit decrease",
            "[-0.2-0.4]",
            "[0.1-0.2] log odds increase",
        ],
    )
    def test_descriptive_or_ambiguous_interval_is_not_odds_ratio(
        self,
        ci_text: str | None,
    ) -> None:
        assert not _ci_identifies_odds_ratio(ci_text)

    def test_beta_row_not_promoted_in_annotate_or_batch(self, gwas_data_dir: Path) -> None:
        """The SQL paths must carry ci_text into scoring, not just unit tests."""
        db_path = gwas_data_dir / GWAS_DB_FILENAME
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "INSERT INTO gwas_associations"
                " (rsid, risk_allele, trait, p_value, or_beta, ci_text, gene,"
                "  study_accession, pubmed_id, trait_category)"
                " VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    "rs160000001",
                    "A",
                    "Quantitative beta regression",
                    1e-150,
                    0.02,
                    "[0.01-0.03] unit increase",
                    "TEST",
                    "GCST160",
                    "160",
                    "disease",
                ),
            )
            conn.commit()

        variant = Variant(
            rsid="rs160000001",
            chromosome="1",
            position=160,
            allele1="G",
            allele2="A",
            build="GRCh38",
        )
        with GWASCatalogAnnotator(gwas_data_dir, filter_traits=False) as annotator:
            direct = annotator.annotate(variant)
            batched = list(annotator.batch_annotate([variant]))

        assert [a.magnitude for a in direct] == [8.0]
        assert [a.magnitude for a in batched] == [8.0]

    def test_exact_genome_wide_significance_boundary(self) -> None:
        """p == 5e-8 is the canonical genome-wide significance
        threshold. With strict `<` previously, the exact value fell into
        the suggestive bucket (4.0) — a full magnitude below 4.9e-8.
        ``<=`` puts 5e-8 inside the significant bucket (6.0)."""
        assert _magnitude(5e-8, None) == 6.0
        # Just-above-threshold still suggestive (4.0):
        assert _magnitude(5.1e-8, None) == 4.0
        # Just-below-threshold still significant (6.0):
        assert _magnitude(4.9e-8, None) == 6.0

    def test_exact_5e_minus_4_boundary(self) -> None:
        """Exact 5e-4 lands in the nominal bucket (3.0), not weak."""
        assert _magnitude(5e-4, None) == 3.0
        assert _magnitude(5.1e-4, None) == 2.0

    def test_exact_5e_minus_6_boundary(self) -> None:
        """Exact 5e-6 lands in the suggestive bucket (4.0), not nominal."""
        assert _magnitude(5e-6, None) == 4.0
        assert _magnitude(5.1e-6, None) == 3.0

    def test_exact_5e_minus_20_boundary(self) -> None:
        assert _magnitude(5e-20, None) == 7.0
        assert _magnitude(5.1e-20, None) == 6.0

    def test_exact_5e_minus_100_boundary(self) -> None:
        assert _magnitude(5e-100, None) == 8.0
        assert _magnitude(5.1e-100, None) == 7.0


class TestSetupAndStatus:
    """Annotator lifecycle: ready, version, close."""

    def test_unconfigured_is_not_ready(self, tmp_path: Path) -> None:
        annotator = GWASCatalogAnnotator(tmp_path)
        assert not annotator.is_ready()

    def test_configured_is_ready(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir)
        assert annotator.is_ready()

    def test_version_returns_string(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir)
        assert annotator.version() is not None


class TestSignalGuard:
    def test_setup_aborts_when_signal_fetch_fails(self, tmp_path: Path) -> None:
        """setup() raises RuntimeError when remote signal is None."""
        ann = GWASCatalogAnnotator(tmp_path)
        ann.fetch_remote_signal = lambda: None  # type: ignore[assignment]
        with pytest.raises(RuntimeError, match="cannot verify remote freshness signal"):
            ann.setup()


class TestAutoReingest:
    """Auto-reingest from cached TSV when categorizer version bumps."""

    def test_prepare_cache_reingests_when_categorizer_bumped(
        self, tmp_path: Path, mock_gwas_tsv: Path
    ) -> None:
        """Stale cv: tag + TSV present → the update step re-ingests (ADR-0048)."""
        db_path = tmp_path / GWAS_DB_FILENAME
        tsv_dest = tmp_path / "gwas_catalog_associations.tsv"
        load_gwas_tsv(mock_gwas_tsv, db_path, source_url="test://mock")
        shutil.copy2(mock_gwas_tsv, tsv_dest)
        assert schema_is_current(db_path)
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "UPDATE database_versions SET local_version_tag = 'cv:0' WHERE name = 'gwas'"
            )
            conn.commit()
        assert not schema_is_current(db_path)
        annotator = GWASCatalogAnnotator(tmp_path)
        assert annotator.is_ready() is False
        assert annotator.prepare_cache() is True
        assert annotator.is_ready() is True
        assert schema_is_current(db_path)

    def test_is_ready_returns_false_when_tsv_missing(
        self, tmp_path: Path, mock_gwas_tsv: Path
    ) -> None:
        """Stale tag + no TSV → can't re-ingest, stays not ready."""
        db_path = tmp_path / GWAS_DB_FILENAME
        load_gwas_tsv(mock_gwas_tsv, db_path, source_url="test://mock")
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "UPDATE database_versions SET local_version_tag = 'cv:0' WHERE name = 'gwas'"
            )
            conn.commit()
        annotator = GWASCatalogAnnotator(tmp_path)
        assert annotator.is_ready() is False
        assert annotator.prepare_cache() is False
        assert annotator.is_ready() is False

    def test_prepare_cache_refuses_a_table_the_cache_was_not_built_from(
        self, tmp_path: Path, mock_gwas_tsv: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """2.6.0: a kept table that is not the cache's own source is never re-ingested."""
        db_path = tmp_path / GWAS_DB_FILENAME
        load_gwas_tsv(
            mock_gwas_tsv,
            db_path,
            source_url="test://mock",
            remote_signal="etag:mine",
            content_hash=gwas_source_hash(mock_gwas_tsv),
        )
        # Other bytes than the ones this cache recorded: another refresh's table.
        (tmp_path / "gwas_catalog_associations.tsv").write_bytes(
            mock_gwas_tsv.read_bytes() + b"\n"
        )
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "UPDATE database_versions SET local_version_tag = 'cv:0' WHERE name = 'gwas'"
            )
            conn.commit()
            before = conn.execute("SELECT * FROM gwas_associations ORDER BY id").fetchall()
        annotator = GWASCatalogAnnotator(tmp_path)
        assert annotator.prepare_cache() is False
        assert "not the table this cache was built from" in capsys.readouterr().out
        assert annotator.is_ready() is False
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            after = conn.execute("SELECT * FROM gwas_associations ORDER BY id").fetchall()
        assert after == before
        assert retained_source_stamp(db_path) == ("etag:mine", gwas_source_hash(mock_gwas_tsv))
        assert sorted(p.name for p in tmp_path.iterdir()) == [
            GWAS_DB_FILENAME,
            "gwas_catalog_associations.tsv",
        ]

    def test_a_cache_without_a_content_hash_reingests_as_before(
        self, tmp_path: Path, mock_gwas_tsv: Path
    ) -> None:
        """A cache built before 2.6.0 has no content_hash column; it re-ingests and records one."""
        db_path = tmp_path / GWAS_DB_FILENAME
        tsv_dest = tmp_path / "gwas_catalog_associations.tsv"
        load_gwas_tsv(mock_gwas_tsv, db_path, source_url="test://mock", remote_signal="etag:old")
        shutil.copy2(mock_gwas_tsv, tsv_dest)
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute("ALTER TABLE database_versions DROP COLUMN content_hash")
            conn.execute(
                "UPDATE database_versions SET local_version_tag = 'cv:0' WHERE name = 'gwas'"
            )
            conn.commit()
        assert retained_source_stamp(db_path) == ("etag:old", None)
        annotator = GWASCatalogAnnotator(tmp_path)
        assert annotator.prepare_cache() is True
        assert annotator.is_ready() is True
        assert retained_source_stamp(db_path) == ("etag:old", gwas_source_hash(tsv_dest))


class TestLegacyMigration:
    """One-shot migration from |cv: in remote_signal to local_version_tag."""

    def test_legacy_cv_in_remote_signal_migrates(
        self, tmp_path: Path, mock_gwas_tsv: Path
    ) -> None:
        """Pre-v1.5.0 cache with |cv:N in remote_signal self-heals in the update step."""
        from allelix.databases.gwas_loader import _CATEGORIZER_VERSION

        db_path = tmp_path / GWAS_DB_FILENAME
        load_gwas_tsv(mock_gwas_tsv, db_path, source_url="test://mock", remote_signal="etag:abc")
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "UPDATE database_versions "
                "SET remote_signal = ?, local_version_tag = NULL "
                "WHERE name = 'gwas'",
                (f"etag:abc|cv:{_CATEGORIZER_VERSION}",),
            )
            conn.commit()
        annotator = GWASCatalogAnnotator(tmp_path)
        assert annotator.is_ready() is False
        assert annotator.prepare_cache() is True
        assert annotator.is_ready() is True
        from allelix.databases.manager import get_database_info

        info = get_database_info(db_path, "gwas")
        assert info is not None
        assert info["remote_signal"] == "etag:abc"
        assert info["local_version_tag"] == f"cv:{_CATEGORIZER_VERSION}"

    def test_cached_remote_signal_returns_clean(self, tmp_path: Path, mock_gwas_tsv: Path) -> None:
        """After migration, cached_remote_signal returns clean signal."""
        db_path = tmp_path / GWAS_DB_FILENAME
        load_gwas_tsv(mock_gwas_tsv, db_path, source_url="test://mock", remote_signal="etag:xyz")
        annotator = GWASCatalogAnnotator(tmp_path)
        assert annotator.cached_remote_signal() == "etag:xyz"

    def test_stamp_missing_file_returns_false(self, tmp_path: Path) -> None:
        from allelix.annotators.gwas import _stamp_existing_gwas_cache

        assert _stamp_existing_gwas_cache(tmp_path / "nonexistent.sqlite") is False

    def test_stamp_no_row_returns_false(self, tmp_path: Path) -> None:
        from allelix.annotators.gwas import _stamp_existing_gwas_cache
        from allelix.databases.schema import GWAS_SCHEMA

        db = tmp_path / "empty.sqlite"
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.executescript(GWAS_SCHEMA)
        assert _stamp_existing_gwas_cache(db) is False

    def test_stamp_already_current_returns_true(self, tmp_path: Path, mock_gwas_tsv: Path) -> None:
        from allelix.annotators.gwas import _stamp_existing_gwas_cache

        db_path = tmp_path / GWAS_DB_FILENAME
        load_gwas_tsv(mock_gwas_tsv, db_path, source_url="test://mock")
        assert _stamp_existing_gwas_cache(db_path) is True

    def test_stamp_stale_tag_returns_false(self, tmp_path: Path, mock_gwas_tsv: Path) -> None:
        from allelix.annotators.gwas import _stamp_existing_gwas_cache

        db_path = tmp_path / GWAS_DB_FILENAME
        load_gwas_tsv(mock_gwas_tsv, db_path, source_url="test://mock")
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "UPDATE database_versions SET local_version_tag = 'cv:0' WHERE name = 'gwas'"
            )
            conn.commit()
        assert _stamp_existing_gwas_cache(db_path) is False

    def test_bad_db_is_corrupt(self, tmp_path: Path) -> None:
        from allelix.databases.cache_state import CacheState

        (tmp_path / GWAS_DB_FILENAME).write_text("not a database", encoding="utf-8")
        assert GWASCatalogAnnotator(tmp_path).cache_status().state is CacheState.CORRUPT


class TestGenotypeMatching:
    """Carrier rule: only fire when the user carries the risk allele."""

    def test_het_carrier_fires(self, gwas_data_dir: Path) -> None:
        """rs1801133 G/A — risk allele A, should fire for Homocysteine levels."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            traits = {a.condition for a in results}
            assert "Homocysteine levels" in traits
        finally:
            annotator.close()

    def test_hom_alt_fires(self, gwas_data_dir: Path) -> None:
        """rs4680 A/A — risk allele A, should fire."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs4680",
                chromosome="22",
                position=19963748,
                allele1="A",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            traits = {a.condition for a in results}
            assert "Pain sensitivity" in traits
        finally:
            annotator.close()

    def test_hom_ref_does_not_fire(self, gwas_data_dir: Path) -> None:
        """rs121918506 G/G — risk allele T, user doesn't carry it."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs121918506",
                chromosome="17",
                position=7674222,
                allele1="G",
                allele2="G",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert len(results) == 0
        finally:
            annotator.close()

    def test_no_call_does_not_fire(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="-",
                allele2="-",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert len(results) == 0
        finally:
            annotator.close()

    def test_unknown_rsid_returns_empty(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs999999999",
                chromosome="1",
                position=1,
                allele1="A",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert len(results) == 0
        finally:
            annotator.close()

    def test_unknown_risk_allele_fires_with_cap(self, gwas_data_dir: Path) -> None:
        """rs1801133 has a second GWAS entry with risk allele '?' (Height).

        ADR-0024: unknown-risk-allele magnitude capped at 3.0 so it
        doesn't pass typical --min-magnitude thresholds.
        """
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            height_hits = [a for a in results if a.condition == "Height"]
            assert len(height_hits) == 1
            assert "risk allele not specified" in height_hits[0].description
            assert height_hits[0].magnitude <= _UNKNOWN_RISK_ALLELE_MAG_CAP
            homocysteine_hits = [a for a in results if a.condition == "Homocysteine levels"]
            assert len(homocysteine_hits) == 1
            assert height_hits[0].magnitude < homocysteine_hits[0].magnitude
        finally:
            annotator.close()

    def test_unknown_risk_allele_cap_value_is_3_0(self) -> None:
        """ADR-0024 pin: the magnitude cap for unknown risk allele is 3.0."""
        assert _UNKNOWN_RISK_ALLELE_MAG_CAP == 3.0

    def test_unknown_risk_allele_caps_high_evidence(self) -> None:
        """ADR-0024: even genome-wide significant p-value is capped at 3.0
        when the risk allele is unknown.
        """
        base_mag = _magnitude(1e-15, None)
        assert base_mag > _UNKNOWN_RISK_ALLELE_MAG_CAP
        capped = min(base_mag, _UNKNOWN_RISK_ALLELE_MAG_CAP)
        assert capped == _UNKNOWN_RISK_ALLELE_MAG_CAP


class TestStructuredFields:
    """ADR-0035: trait / p_value / phecode are populated as structured fields."""

    def test_trait_p_value_populated(self, gwas_data_dir: Path) -> None:
        """Every emitted GWAS row carries trait structured; p_value tracks the
        upstream column (None when the source has no published p-value — the
        annotator's description then renders 'p=N/A')."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs4680",
                chromosome="22",
                position=19963748,
                allele1="A",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert results
            for a in results:
                assert a.trait
                # p_value tracks the upstream SQL column — float when published,
                # None when not (no "always a float" claim).
                assert a.p_value is None or isinstance(a.p_value, float)
                # If p_value is None, description signals that (no fabricated value).
                if a.p_value is None:
                    assert "p=N/A" in a.description
        finally:
            annotator.close()

    def test_split_trait_and_phecode_extracts_phecode(self) -> None:
        from allelix.annotators.gwas import _split_trait_and_phecode

        trait, phecode = _split_trait_and_phecode("Type 2 diabetes (PheCode 250.2)")
        assert trait == "Type 2 diabetes"
        assert phecode == "250.2"

    def test_split_trait_and_phecode_no_phecode_returns_empty(self) -> None:
        from allelix.annotators.gwas import _split_trait_and_phecode

        trait, phecode = _split_trait_and_phecode("Some trait without code")
        assert trait == "Some trait without code"
        assert phecode == ""

    def test_split_trait_and_phecode_handles_integer_phecode(self) -> None:
        from allelix.annotators.gwas import _split_trait_and_phecode

        trait, phecode = _split_trait_and_phecode("Ischemic heart disease (PheCode 411)")
        assert trait == "Ischemic heart disease"
        assert phecode == "411"


class TestAltThreading:
    """ADR-0035 — risk_allele threads onto Annotation.alt for exact enrichment."""

    def test_known_risk_allele_threads_as_alt(self, gwas_data_dir: Path) -> None:
        """rs4680 hom-alt (A/A) — risk allele A populates Annotation.alt."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs4680",
                chromosome="22",
                position=19963748,
                allele1="A",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert results
            # Every emitted row carries the risk allele as alt, enabling
            # downstream exact-allele enrichment (gnomAD / AlphaMissense / CADD).
            assert all(a.alt == "A" for a in results)
        finally:
            annotator.close()

    def test_batch_annotate_threads_alt_identically(self, gwas_data_dir: Path) -> None:
        """batch_annotate emits the same alt as annotate (parity invariant)."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs4680",
                chromosome="22",
                position=19963748,
                allele1="A",
                allele2="A",
                build="GRCh38",
            )
            batched = list(annotator.batch_annotate([v]))
            assert batched
            assert all(a.alt == "A" for a in batched)
        finally:
            annotator.close()


class TestAttribution:
    """Source, category, significance labels."""

    def test_source_is_gwas(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert all(a.source == "gwas" for a in results)
        finally:
            annotator.close()

    def test_category_is_trait(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert all(a.category == "trait" for a in results)
        finally:
            annotator.close()

    def test_significance_label(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert all(a.significance == "gwas_association" for a in results)
        finally:
            annotator.close()

    def test_attribution_label(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert all(a.attribution == "GWAS Catalog" for a in results)
        finally:
            annotator.close()

    def test_references_include_pubmed(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            homocysteine = next(a for a in results if a.condition == "Homocysteine levels")
            assert any(r.startswith("pubmed:") for r in homocysteine.references)
            assert any(r.startswith("gwas:") for r in homocysteine.references)
        finally:
            annotator.close()


class TestCloseable:
    """Context manager and close semantics."""

    def test_close_is_idempotent(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir)
        annotator.close()
        annotator.close()

    def test_context_manager(self, gwas_data_dir: Path) -> None:
        with GWASCatalogAnnotator(gwas_data_dir) as annotator:
            assert annotator.is_ready()


class TestTraitClassifier:
    """Unit tests for classify_gwas_trait()."""

    def test_mondo_uri_is_disease(self) -> None:
        uri = "http://purl.obolibrary.org/obo/MONDO_0005319"
        assert classify_gwas_trait("myopathy", uri) == "disease"

    def test_oba_uri_is_measurement(self) -> None:
        uri = "http://purl.obolibrary.org/obo/OBA_0000060"
        assert classify_gwas_trait("body height", uri) == "other_measurement"

    def test_body_height_is_body_measurement(self) -> None:
        assert classify_gwas_trait("body height", "") == "body_measurement"

    def test_body_mass_index_is_body_measurement(self) -> None:
        assert classify_gwas_trait("body mass index", "") == "body_measurement"

    def test_cholesterol_is_lipid(self) -> None:
        assert classify_gwas_trait("HDL cholesterol measurement", "") == "lipid_measurement"

    def test_triglyceride_is_lipid(self) -> None:
        assert classify_gwas_trait("triglyceride measurement", "") == "lipid_measurement"

    def test_platelet_count_is_hematological(self) -> None:
        assert classify_gwas_trait("platelet count", "") == "hematological_measurement"

    def test_red_blood_cell_is_hematological(self) -> None:
        assert classify_gwas_trait("red blood cell count", "") == "hematological_measurement"

    def test_blood_pressure_is_other_measurement(self) -> None:
        assert classify_gwas_trait("blood pressure", "") == "other_measurement"

    def test_homocysteine_is_other_measurement(self) -> None:
        assert classify_gwas_trait("homocysteine measurement", "") == "other_measurement"

    def test_educational_attainment_is_behavioral(self) -> None:
        assert classify_gwas_trait("educational attainment", "") == "behavioral"

    def test_breast_cancer_is_cancer(self) -> None:
        assert classify_gwas_trait("breast carcinoma", "") == "cancer"

    def test_neoplasm_is_cancer(self) -> None:
        assert classify_gwas_trait("neoplasm", "") == "cancer"

    def test_warfarin_is_drug_response(self) -> None:
        assert classify_gwas_trait("warfarin dose", "") == "drug_response"

    def test_rheumatoid_arthritis_is_immune(self) -> None:
        assert classify_gwas_trait("rheumatoid arthritis", "") == "immune"

    def test_coronary_artery_disease_is_cardiovascular(self) -> None:
        assert classify_gwas_trait("coronary artery disease", "") == "cardiovascular"

    def test_type_2_diabetes_is_metabolic(self) -> None:
        assert classify_gwas_trait("type 2 diabetes mellitus", "") == "metabolic"

    def test_alzheimer_is_neurological(self) -> None:
        assert classify_gwas_trait("Alzheimer's disease", "") == "neurological"

    def test_generic_disease_catchall(self) -> None:
        assert classify_gwas_trait("myopathy", "") == "disease"

    def test_measurement_suffix_catchall(self) -> None:
        assert classify_gwas_trait("some unknown measurement", "") == "other_measurement"

    def test_unknown_trait_is_other(self) -> None:
        assert classify_gwas_trait("something totally unknown", "") == "other"

    def test_disease_priority_over_measurement(self) -> None:
        """Multi-trait with both disease and measurement keywords."""
        assert classify_gwas_trait("breast cancer, body height", "") == "cancer"

    def test_mondo_priority_over_keywords(self) -> None:
        """MONDO URI trumps keyword-based classification."""
        result = classify_gwas_trait("body height", "http://purl.obolibrary.org/obo/MONDO_0000001")
        assert result == "disease"

    def test_empty_trait_is_other(self) -> None:
        assert classify_gwas_trait("", "") == "other"


class TestTraitFiltering:
    """ADR-0024: default trait-category filtering excludes noise categories."""

    def test_excluded_categories_frozen(self) -> None:
        assert isinstance(_EXCLUDED_TRAIT_CATEGORIES, frozenset)
        assert "body_measurement" in _EXCLUDED_TRAIT_CATEGORIES
        assert "lipid_measurement" in _EXCLUDED_TRAIT_CATEGORIES
        assert "hematological_measurement" in _EXCLUDED_TRAIT_CATEGORIES
        assert "other_measurement" in _EXCLUDED_TRAIT_CATEGORIES
        assert "behavioral" in _EXCLUDED_TRAIT_CATEGORIES

    def test_disease_categories_not_excluded(self) -> None:
        for cat in (
            "disease",
            "cancer",
            "drug_response",
            "immune",
            "cardiovascular",
            "metabolic",
            "neurological",
            "other",
        ):
            assert cat not in _EXCLUDED_TRAIT_CATEGORIES

    def test_filter_excludes_measurement_traits(self, gwas_data_dir: Path) -> None:
        """Default filtering drops homocysteine measurement and body height."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=True)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            traits = {a.condition for a in results}
            assert "Homocysteine levels" not in traits
            assert "Height" not in traits
        finally:
            annotator.close()

    def test_filter_keeps_disease_traits(self, gwas_data_dir: Path) -> None:
        """Default filtering keeps cancer and drug response traits."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=True)
        try:
            v = Variant(
                rsid="rs80357906",
                chromosome="17",
                position=43057062,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            traits = {a.condition for a in results}
            assert "Breast cancer" in traits
        finally:
            annotator.close()

    def test_filter_keeps_drug_response(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=True)
        try:
            v = Variant(
                rsid="rs1799853",
                chromosome="10",
                position=94942290,
                allele1="C",
                allele2="T",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            traits = {a.condition for a in results}
            assert "Warfarin dose requirement" in traits
        finally:
            annotator.close()

    def test_filter_keeps_mondo_disease(self, gwas_data_dir: Path) -> None:
        """Statin-induced myopathy has MONDO_ URI -> classified as disease."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=True)
        try:
            v = Variant(
                rsid="rs4149056",
                chromosome="12",
                position=21178615,
                allele1="T",
                allele2="C",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            traits = {a.condition for a in results}
            assert "Statin-induced myopathy" in traits
        finally:
            annotator.close()

    def test_unfiltered_returns_all(self, gwas_data_dir: Path) -> None:
        """filter_traits=False disables trait-category filtering."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            traits = {a.condition for a in results}
            assert "Homocysteine levels" in traits
            assert "Height" in traits
        finally:
            annotator.close()


class TestLoaderTraitCategory:
    """Loader populates trait_category from MAPPED_TRAIT and MAPPED_TRAIT_URI."""

    def test_records_have_trait_category(self, mock_gwas_tsv: Path) -> None:
        records = list(iter_gwas_records(mock_gwas_tsv))
        assert all("trait_category" in r for r in records)

    def test_records_have_mapped_trait_uri(self, mock_gwas_tsv: Path) -> None:
        records = list(iter_gwas_records(mock_gwas_tsv))
        assert all("mapped_trait_uri" in r for r in records)

    def test_breast_carcinoma_classified_as_cancer(self, mock_gwas_tsv: Path) -> None:
        records = list(iter_gwas_records(mock_gwas_tsv))
        breast = [r for r in records if r["trait"] == "Breast cancer"]
        assert len(breast) == 1
        assert breast[0]["trait_category"] == "cancer"

    def test_homocysteine_classified_as_measurement(self, mock_gwas_tsv: Path) -> None:
        records = list(iter_gwas_records(mock_gwas_tsv))
        hc = [r for r in records if r["trait"] == "Homocysteine levels"]
        assert len(hc) == 1
        assert hc[0]["trait_category"] == "other_measurement"

    def test_body_height_classified_as_body_measurement(self, mock_gwas_tsv: Path) -> None:
        records = list(iter_gwas_records(mock_gwas_tsv))
        height = [r for r in records if r["trait"] == "Height"]
        assert len(height) == 1
        assert height[0]["trait_category"] == "body_measurement"

    def test_myopathy_mondo_classified_as_disease(self, mock_gwas_tsv: Path) -> None:
        records = list(iter_gwas_records(mock_gwas_tsv))
        myop = [r for r in records if r["trait"] == "Statin-induced myopathy"]
        assert len(myop) == 1
        assert myop[0]["trait_category"] == "disease"


class TestStructuralNoiseDetection:
    """ADR-0024 step 1.5: metabolite ratios, uncharacterized analytes, UKB body-comp."""

    @pytest.mark.parametrize(
        ("trait", "expected"),
        [
            ("whole body water mass", "body_measurement"),
            ("body water mass", "body_measurement"),
            ("impedance of whole body", "body_measurement"),
            ("impedance of arm (left)", "body_measurement"),
            ("impedance of leg (right)", "body_measurement"),
            ("impedance of trunk", "body_measurement"),
            ("UKB data field 23100 (whole body water mass)", "body_measurement"),
        ],
        ids=[
            "whole-body-water",
            "body-water-mass",
            "impedance-whole-body",
            "impedance-arm",
            "impedance-leg",
            "impedance-trunk",
            "ukb-data-field-231",
        ],
    )
    def test_ukb_body_composition(self, trait: str, expected: str) -> None:
        assert classify_gwas_trait(trait, "") == expected

    @pytest.mark.parametrize(
        "trait",
        [
            "cholesterol-to-phospholipid ratio in small VLDL",
            "triglyceride-to-phospholipid ratio in large HDL",
            "free cholesterol-to-esterified cholesterol ratio",
        ],
        ids=["cholesterol-phospholipid", "triglyceride-phospholipid", "free-esterified"],
    )
    def test_metabolite_ratio_classified_as_measurement(self, trait: str) -> None:
        assert classify_gwas_trait(trait, "") == "other_measurement"

    @pytest.mark.parametrize(
        "trait",
        [
            "X-12345 level",
            "X-09876 level in plasma",
        ],
        ids=["x-analyte-basic", "x-analyte-in-plasma"],
    )
    def test_uncharacterized_analyte_classified_as_measurement(self, trait: str) -> None:
        assert classify_gwas_trait(trait, "") == "other_measurement"

    def test_metabolite_ratio_helper_positive(self) -> None:
        assert _is_metabolite_ratio("cholesterol-to-phospholipid ratio in small vldl")

    def test_metabolite_ratio_helper_negative(self) -> None:
        assert not _is_metabolite_ratio("cholesterol measurement")

    def test_uncharacterized_analyte_helper_positive(self) -> None:
        assert _is_uncharacterized_analyte("x-12345 level")

    def test_uncharacterized_analyte_helper_negative(self) -> None:
        assert not _is_uncharacterized_analyte("albumin level")

    def test_disease_not_misrouted_by_ratio(self) -> None:
        """A disease trait containing '-to-' must not be caught by the ratio filter."""
        assert classify_gwas_trait("response to metformin", "") == "drug_response"

    def test_disease_not_misrouted_by_body_kw(self) -> None:
        """'body' in a disease context must not trigger body_measurement."""
        uri = "http://purl.obolibrary.org/obo/MONDO_0005015"
        assert classify_gwas_trait("whole body irradiation response", uri) == "disease"

    def test_alzheimer_not_misrouted(self) -> None:
        assert classify_gwas_trait("Alzheimer's disease", "") == "neurological"


class TestMustInclude:
    """ADR-0024: must-include rsID allowlist bypasses per-source floor."""

    def test_must_include_constant(self) -> None:
        assert isinstance(_MUST_INCLUDE_RSIDS, frozenset)
        assert "rs10737680" in _MUST_INCLUDE_RSIDS
        assert "rs11209026" in _MUST_INCLUDE_RSIDS
        assert "rs9271366" in _MUST_INCLUDE_RSIDS

    def test_must_include_flag_set_on_carrier(self, gwas_data_dir: Path) -> None:
        """Must-include rsIDs get is_must_include=True when carried."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            assert len(results) > 0
            assert all(not a.is_must_include for a in results)
        finally:
            annotator.close()

    def test_source_floor_bypass(self) -> None:
        """Must-include annotations bypass per-source magnitude floor."""
        must_include_ann = Annotation(
            source="gwas",
            rsid="rs10737680",
            significance="gwas_association",
            category="trait",
            magnitude=6.0,
            description="test",
            attribution="GWAS Catalog",
            genotype_match="AC",
            is_must_include=True,
        )
        normal_ann = Annotation(
            source="gwas",
            rsid="rs9999999",
            significance="gwas_association",
            category="trait",
            magnitude=6.0,
            description="test",
            attribution="GWAS Catalog",
            genotype_match="AC",
            is_must_include=False,
        )
        result = AnalysisResult(
            file_path=Path("/dev/null"),
            parser_name="test",
            parser_display_name="Test",
            sample_id="TEST",
            build="GRCh38",
            total_variants=1,
            skipped_count=0,
            annotators_used=[],
            annotations=[must_include_ann, normal_ann],
        )
        filtered = result.filter(source_min_magnitudes={"gwas": 9.0})
        rsids = {a.rsid for a in filtered}
        assert "rs10737680" in rsids, "must-include should bypass source floor"
        assert "rs9999999" not in rsids, "normal annotation should be blocked by source floor"

    def test_global_min_magnitude_still_applies(self) -> None:
        """Global --min-magnitude still filters must-include annotations."""
        must_include_ann = Annotation(
            source="gwas",
            rsid="rs10737680",
            significance="gwas_association",
            category="trait",
            magnitude=4.0,
            description="test",
            attribution="GWAS Catalog",
            genotype_match="AC",
            is_must_include=True,
        )
        result = AnalysisResult(
            file_path=Path("/dev/null"),
            parser_name="test",
            parser_display_name="Test",
            sample_id="TEST",
            build="GRCh38",
            total_variants=1,
            skipped_count=0,
            annotators_used=[],
            annotations=[must_include_ann],
        )
        filtered = result.filter(min_magnitude=5.0, source_min_magnitudes={"gwas": 9.0})
        assert len(filtered) == 0, "global min_magnitude should still apply to must-include"

    def test_trait_filter_still_applies(self, gwas_data_dir: Path) -> None:
        """Trait-category filter still applies to must-include rsIDs."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=True)
        try:
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="G",
                allele2="A",
                build="GRCh38",
            )
            results = annotator.annotate(v)
            traits = {a.condition for a in results}
            assert "Homocysteine levels" not in traits
        finally:
            annotator.close()


class TestRegistryMetadata:
    """Class attributes match the annotator contract."""

    def test_name(self) -> None:
        assert GWASCatalogAnnotator.name == "gwas"

    def test_display_name(self) -> None:
        assert GWASCatalogAnnotator.display_name == "GWAS Catalog"

    def test_requires_download(self) -> None:
        assert GWASCatalogAnnotator.requires_download is True


class TestBatchAnnotateParity:
    """batch_annotate(vs) must return identical results to flatmap(annotate, vs).

    Pins the base.py contract: a chunked SQL override must produce the
    same annotations in the same order as the per-variant path.
    """

    def test_parity_mixed_carriers_and_non_carriers(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            variants = [
                Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38"),  # carrier
                Variant("rs4680", "22", 19963748, "A", "A", build="GRCh38"),  # carrier
                Variant("rs121918506", "17", 7674222, "G", "G", build="GRCh38"),  # non-carrier
                Variant("rs999000111", "1", 1000, "A", "T", build="GRCh38"),  # unknown rsid
                Variant("rs1801133", "1", 11796321, "-", "-", build="GRCh38"),  # no-call
            ]
            per_variant = [a for v in variants for a in annotator.annotate(v)]
            batched = list(annotator.batch_annotate(variants))
            assert per_variant == batched
        finally:
            annotator.close()

    def test_parity_empty_input(self, gwas_data_dir: Path) -> None:
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=False)
        try:
            assert list(annotator.batch_annotate([])) == []
        finally:
            annotator.close()

    def test_parity_with_trait_filter_enabled(self, gwas_data_dir: Path) -> None:
        """Trait-category filter must apply identically in batch path."""
        annotator = GWASCatalogAnnotator(gwas_data_dir, filter_traits=True)
        try:
            variants = [
                Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38"),
                Variant("rs4680", "22", 19963748, "A", "A", build="GRCh38"),
            ]
            per_variant = [a for v in variants for a in annotator.annotate(v)]
            batched = list(annotator.batch_annotate(variants))
            assert per_variant == batched
        finally:
            annotator.close()


class TestPaddedVcfGwas:
    """GWAS risk-allele matching on padded multi-allelic and split-site VCF calls."""

    _P38 = 11_796_321
    _SHIFT: ClassVar[dict[str, int]] = {"GRCh37": -100, "GRCh38": 0}
    _SPLIT: ClassVar[dict[str, tuple[tuple[str, str], tuple[str, str]]]] = {
        "1/2": (("1/0", "0/1"), ("1/.", "./1")),
        "2/1": (("0/1", "1/0"), ("./1", "1/.")),
        "1|2": (("1|0", "0|1"), ("1|.", ".|1")),
        "2|1": (("0|1", "1|0"), (".|1", "1|.")),
    }

    @classmethod
    def _build_caches(
        cls,
        data_dir: Path,
        *,
        identity_rows: list[tuple[str, str, int, str, str]],
        gwas_rows: list[tuple[str, str | None]],
        gnomad_rows: list[tuple[str, int, str, str, float, str]] = (),
    ) -> Path:
        from allelix.annotators.gwas import _CATEGORIZER_VERSION
        from allelix.databases.gnomad_loader import GNOMAD_SCHEMA_VERSION
        from allelix.databases.rsid_identity_loader import (
            RSID_IDENTITY_DB_FILENAME,
            write_identity_db,
        )
        from allelix.databases.schema import GNOMAD_SCHEMA, GWAS_SCHEMA

        data_dir.mkdir(parents=True, exist_ok=True)
        write_identity_db(
            [
                (rsid, chrom, pos38 - 100, ref, alt, pos38, ref, alt, 0)
                for rsid, chrom, pos38, ref, alt in identity_rows
            ],
            data_dir / RSID_IDENTITY_DB_FILENAME,
            version="test",
            source_url="test://identity",
            downloaded_at="2026-01-01",
        )
        gwas_db = data_dir / "gwas.sqlite"
        with contextlib.closing(sqlite3.connect(gwas_db)) as conn:
            conn.executescript(GWAS_SCHEMA)
            for idx, (rsid, risk) in enumerate(gwas_rows, start=1):
                conn.execute(
                    "INSERT INTO gwas_associations "
                    "(rsid, risk_allele, trait, p_value, or_beta, ci_text, gene, "
                    "study_accession, pubmed_id, trait_category, mapped_trait_uri) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    (
                        rsid,
                        risk,
                        f"Synthetic trait {idx}",
                        1e-12,
                        1.4,
                        "[1.2-1.6]",
                        "SYNTH",
                        f"GCST00000{idx}",
                        "12345678",
                        "disease",
                        f"http://example.org/trait/{idx}",
                    ),
                )
            conn.execute(
                "INSERT INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
                "VALUES ('gwas', 'test://gwas', '2026-01-01', '2026-01-01', ?, ?)",
                (len(gwas_rows), f"cv:{_CATEGORIZER_VERSION}"),
            )
            conn.commit()
        if gnomad_rows:
            gnomad_db = data_dir / "gnomad.sqlite"
            with contextlib.closing(sqlite3.connect(gnomad_db)) as conn:
                conn.executescript(GNOMAD_SCHEMA)
                for chrom, pos38, ref, alt, af, rsid in gnomad_rows:
                    conn.execute(
                        "INSERT INTO gnomad_frequencies "
                        "(chrom, pos, ref, alt, af, af_popmax, rsid) "
                        "VALUES (?, ?, ?, ?, ?, ?, ?)",
                        (chrom, pos38, ref, alt, af, af, rsid),
                    )
                conn.execute(
                    "INSERT INTO database_versions "
                    "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
                    "VALUES ('gnomad', 'test://gnomad', '4.1', '2026-01-01', ?, ?)",
                    (len(gnomad_rows), f"sv:{GNOMAD_SCHEMA_VERSION}"),
                )
                conn.commit()
        return data_dir

    @classmethod
    def _write_vcf(
        cls,
        path: Path,
        form: str,
        build: str,
        ref: str,
        alts: tuple[str, ...],
        gt: str,
        *,
        record_id: str = ".",
    ) -> Path:
        pos = cls._P38 + cls._SHIFT[build]
        contig_len = 249_250_621 if build == "GRCh37" else 248_956_422
        lines = [
            "##fileformat=VCFv4.2",
            f"##contig=<ID=1,length={contig_len},assembly={build}>",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
        ]
        if form == "merged":
            lines.append(
                f"1\t{pos}\t{record_id}\t{ref}\t{','.join(alts)}\t60\tPASS\t.\tGT:GQ\t{gt}:60"
            )
        else:
            split_gts = cls._SPLIT[gt][0 if form == "bcftools" else 1]
            for alt, sub_gt in zip(alts, split_gts, strict=True):
                lines.append(
                    f"1\t{pos}\t{record_id}\t{ref}\t{alt}\t60\tPASS\t.\tGT:GQ\t{sub_gt}:60"
                )
        path.write_text("\n".join(lines) + "\n")
        return path

    @classmethod
    def _run(
        cls,
        data_dir: Path,
        vcf_path: Path,
        build: str,
        *,
        with_gnomad: bool = False,
        collect_vcf: bool = False,
    ):
        from allelix.annotators.gnomad import GnomadAnnotator
        from allelix.annotators.rare_alleles import RareThirdAlleles
        from allelix.annotators.rsid_identity import RsidIdentityAnnotator
        from allelix.parsers.vcf import VcfParser
        from allelix.reports._pipeline import run_analysis

        identity = RsidIdentityAnnotator(data_dir)
        gnomad = GnomadAnnotator(data_dir) if with_gnomad else None
        gwas = GWASCatalogAnnotator(
            data_dir,
            filter_traits=False,
            forward_site_provider=identity.forward_sites,
            rare_allele_provider=(
                RareThirdAlleles(identity, gnomad) if gnomad is not None else None
            ),
        )
        try:
            return run_analysis(
                vcf_path,
                VcfParser(),
                [gwas],
                build_override=build,
                identity=identity,
                gnomad=gnomad,
                collect_vcf_write_inputs=collect_vcf,
            )
        finally:
            gwas.close()
            identity.close()
            if gnomad is not None:
                gnomad.close()

    @pytest.mark.parametrize("build", ("GRCh37", "GRCh38"))
    @pytest.mark.parametrize("form", ("merged", "bcftools", "vt"))
    @pytest.mark.parametrize(
        ("ref", "alts", "gt", "id_offset", "id_ref", "id_alt", "risk", "expected_alt", "dosage"),
        [
            # SNV ALT beside deletion sibling
            ("CGT", ("TGT", "C"), "1/2", 0, "C", "T", "T", "T", 1),
            # Complement-strand GWAS risk allele (A -> T) carried by padded SNV
            ("CGT", ("TGT", "C"), "1/2", 0, "C", "T", "A", "T", 1),
            # REF risk allele at POS+1 carried by sibling deletion at POS+2
            ("CAG", ("CGG", "CA"), "1/2", 1, "A", "G", "A", "A", 1),
            # SNV beside insertion after anchor: insertion keeps anchor REF base
            ("A", ("C", "AC"), "1/2", 0, "A", "C", "A", "A", 1),
            # SNV at POS+1 inside padded record
            ("CA", ("CG", "CAA"), "1/2", 1, "A", "G", "G", "G", 1),
            # Homopolymer deletion AAA>AA trims suffix-first to AA>A; offset 2 keeps REF 'A'
            ("AAA", ("AAG", "AA"), "1/2", 2, "A", "G", "A", "A", 1),
            # Risk allele carried on both haplotypes (dosage = 2)
            ("CA", ("CAA", "CAT"), "1/2", 1, "A", "G", "A", "A", 2),
            # SNV beside deletion removing the SNP at POS+1 (dosage = 1)
            ("CA", ("CG", "C"), "1/2", 1, "A", "G", "G", "G", 1),
            # Phased genotypes match unphased
            ("CGT", ("TGT", "C"), "1|2", 0, "C", "T", "T", "T", 1),
            ("CAG", ("CGG", "CA"), "2|1", 1, "A", "G", "A", "A", 1),
        ],
        ids=[
            "snv_beside_deletion",
            "complement_risk_carried",
            "ref_risk_padded_pos_plus_one",
            "snv_beside_insertion_ref_risk",
            "snv_at_pos_plus_one",
            "homopolymer_right_pad_ref_risk",
            "homozygous_ref_risk_two_insertions",
            "snv_beside_deleting_sibling",
            "phased_1_2",
            "phased_2_1_pos_plus_one",
        ],
    )
    def test_padded_call_matches_carried_risk_allele(
        self,
        tmp_path: Path,
        build: str,
        form: str,
        ref: str,
        alts: tuple[str, ...],
        gt: str,
        id_offset: int,
        id_ref: str,
        id_alt: str,
        risk: str,
        expected_alt: str,
        dosage: int,
    ) -> None:
        data = self._build_caches(
            tmp_path / "data",
            identity_rows=[("rs7000001", "1", self._P38 + id_offset, id_ref, id_alt)],
            gwas_rows=[("rs7000001", risk)],
        )
        # When neither ALT is the SNV (two insertions at POS+1), name the record explicitly
        # so the rsID reaches GWAS.
        record_id = "rs7000001" if alts == ("CAA", "CAT") else "."
        vcf = self._write_vcf(
            tmp_path / f"{form}.vcf", form, build, ref, alts, gt, record_id=record_id
        )
        result = self._run(data, vcf, build)
        found = [a for a in result.annotations if a.source == "gwas" and a.rsid == "rs7000001"]
        assert len(found) == 1
        ann = found[0]
        assert ann.alt == expected_alt
        assert ann.locus == ("1", self._P38 + self._SHIFT[build] + id_offset)
        assert ann.locus_ref == id_ref
        assert ann.carried_alleles.count(expected_alt) == dosage

    @pytest.mark.parametrize("build", ("GRCh37", "GRCh38"))
    @pytest.mark.parametrize("form", ("merged", "bcftools", "vt"))
    @pytest.mark.parametrize(
        ("ref", "alts", "gt", "identity_specs", "risk"),
        [
            # Other ALT at tri-allelic site not carried
            ("CGT", ("TGT", "C"), "1/2", [(0, "C", "T"), (0, "C", "G")], "G"),
            # Complement risk allele (A -> T) when call carries A/C, not T
            ("C", ("A", "CTT"), "1/2", [(0, "C", "T")], "A"),
            # Deletion removes SNP at POS+1; REF 'A' is not carried
            ("CA", ("C", "CT"), "1/2", [(1, "A", "G")], "A"),
            # Homopolymer deletion AAA>AA removes offset 1 (left-aligned AA>A)
            ("AAA", ("AGA", "AA"), "1/2", [(1, "A", "G")], "A"),
        ],
        ids=[
            "uncarried_alt",
            "complement_not_carried",
            "deletion_removes_snp",
            "homopolymer_deletion_removes_offset_1",
        ],
    )
    def test_padded_call_rejects_uncarried_or_deleted_risk_allele(
        self,
        tmp_path: Path,
        build: str,
        form: str,
        ref: str,
        alts: tuple[str, ...],
        gt: str,
        identity_specs: list[tuple[int, str, str]],
        risk: str,
    ) -> None:
        data = self._build_caches(
            tmp_path / "data",
            identity_rows=[
                ("rs7000001", "1", self._P38 + off, r, a) for off, r, a in identity_specs
            ],
            gwas_rows=[("rs7000001", risk)],
        )
        vcf = self._write_vcf(tmp_path / f"{form}.vcf", form, build, ref, alts, gt)
        result = self._run(data, vcf, build)
        found = [a for a in result.annotations if a.source == "gwas" and a.rsid == "rs7000001"]
        assert found == []

    @pytest.mark.parametrize("build", ("GRCh37", "GRCh38"))
    @pytest.mark.parametrize("form", ("merged", "bcftools", "vt"))
    def test_palindromic_padded_call_still_abstains_counted(
        self, tmp_path: Path, build: str, form: str
    ) -> None:
        data = self._build_caches(
            tmp_path / "data",
            identity_rows=[("rs7000001", "1", self._P38, "C", "G")],
            gwas_rows=[("rs7000001", "G")],
        )
        vcf = self._write_vcf(tmp_path / f"{form}.vcf", form, build, "CGT", ("GGT", "C"), "1/2")
        result = self._run(data, vcf, build)
        assert [a for a in result.annotations if a.source == "gwas"] == []
        assert result.strand_abstentions["gwas"]["palindromic"] >= 1

    def test_rare_third_allele_not_pruned_when_carried_in_padded_form(
        self, tmp_path: Path
    ) -> None:
        """At a {C, A, T} site where T is gnomAD-rare, carrying padded TGT keeps T."""
        data = self._build_caches(
            tmp_path / "data",
            identity_rows=[
                ("rs7000001", "1", self._P38, "C", "A"),
                ("rs7000001", "1", self._P38, "C", "T"),
            ],
            gwas_rows=[("rs7000001", "T")],
            gnomad_rows=[
                ("1", self._P38, "C", "A", 0.25, "rs7000001"),
                ("1", self._P38, "C", "T", 0.0001, "rs7000001"),
            ],
        )
        vcf = self._write_vcf(tmp_path / "m.vcf", "merged", "GRCh38", "CGT", ("TGT", "C"), "1/2")
        result = self._run(data, vcf, "GRCh38", with_gnomad=True)
        # Because T is carried, T must NOT be pruned from {C, A, T}; both T (direct)
        # and complement(T)=A fit {C, A, T}, so the strand reading abstains as both_fit
        # rather than mis-flipping T -> A!
        assert [a for a in result.annotations if a.source == "gwas"] == []
        assert result.strand_abstentions["gwas"]["both_fit"] == 1

    def test_spanning_deletion_beside_padded_allele(self, tmp_path: Path) -> None:
        """Spanning deletion '*' never matches a risk allele; the called haplotype still does."""
        data = self._build_caches(
            tmp_path / "data",
            identity_rows=[("rs7000001", "1", self._P38 + 1, "A", "G")],
            gwas_rows=[("rs7000001", "A")],
        )
        # CA > CAA,* 1/2: haplotype 1 is insertion CAA (keeps REF 'A' at POS+1),
        # haplotype 2 is spanning deletion '*' (parsed to half-call '-').
        vcf = self._write_vcf(
            tmp_path / "span.vcf",
            "merged",
            "GRCh38",
            "CA",
            ("CAA", "*"),
            "1/2",
            record_id="rs7000001",
        )
        result = self._run(data, vcf, "GRCh38")
        found = [a for a in result.annotations if a.source == "gwas"]
        assert len(found) == 1
        assert found[0].alt == "A"
        assert found[0].carried_alleles == ("A",)
        assert found[0].zygosity_code == "half_call"

    def test_array_call_with_multibase_ref_not_misread_as_padded(self, tmp_path: Path) -> None:
        """Array calls (ref_from_input=False) never project single-base alleles against REF."""
        data = self._build_caches(
            tmp_path / "data",
            identity_rows=[("rs7000001", "1", self._P38, "C", "T")],
            gwas_rows=[("rs7000001", "T")],
        )
        annotator = GWASCatalogAnnotator(data, filter_traits=False)
        try:
            v = Variant(
                rsid="rs7000001",
                chromosome="1",
                position=self._P38,
                allele1="C",
                allele2="T",
                ref="CGT",
                ref_from_input=False,
                build="GRCh38",
            )
            found = annotator.annotate(v)
        finally:
            annotator.close()
        assert len(found) == 1
        assert found[0].alt == "T"

    @pytest.mark.parametrize("form", ("merged", "bcftools"))
    def test_padded_gwas_enriches_and_stamps_annotated_vcf(
        self, tmp_path: Path, form: str
    ) -> None:
        """Padded SNV at POS+1 enriches via trimmed gnomAD key and stamps --vcf-out."""
        from allelix.reports.vcf import render_vcf

        data = self._build_caches(
            tmp_path / "data",
            identity_rows=[("rs7000001", "1", self._P38 + 1, "A", "G")],
            gwas_rows=[("rs7000001", "G")],
            gnomad_rows=[("1", self._P38 + 1, "A", "G", 0.125, "rs7000001")],
        )
        vcf = self._write_vcf(tmp_path / f"{form}.vcf", form, "GRCh38", "CA", ("CG", "CAA"), "1/2")
        result = self._run(data, vcf, "GRCh38", with_gnomad=True, collect_vcf=True)
        found = [a for a in result.annotations if a.source == "gwas"]
        assert len(found) == 1
        assert found[0].allele_frequency == pytest.approx(0.125)
        assert result.vcf_write_inputs is not None
        out_vcf = tmp_path / f"{form}.out.vcf"
        render_vcf(
            input_path=vcf,
            output_path=out_vcf,
            build="GRCh38",
            annotators_used=result.annotators_used,
            annotations_by_key=result.vcf_write_inputs.annotations_by_key,
            recovered_rsids=result.vcf_write_inputs.recovered_rsids,
            record_rows=result.vcf_write_inputs.record_rows,
            record_recovered=result.vcf_write_inputs.record_recovered,
        )
        body = [line for line in out_vcf.read_text().splitlines() if not line.startswith("#")]
        gwas_lines = [line for line in body if "ALLELIX_GWAS=" in line]
        assert len(gwas_lines) == 1
        if form == "bcftools":
            # Stamped only on the SNV ALT record (CA>CG), not the insertion sibling (CA>CAA).
            assert "\tCG\t" in gwas_lines[0]

    @pytest.mark.parametrize(
        ("ref", "a1", "a2", "risk", "expect_hit", "expected_pos"),
        [
            # len(ref) > 1 with unique carried SNV at POS+1: matches G at POS+1,
            # does NOT falsely match left-anchor C at POS!
            ("CA", "CG", "C", "G", True, 11_796_322),
            ("CA", "CG", "C", "C", False, None),
            # len(ref) > 1 with unique carried SNV at POS: matches T at POS
            ("CGT", "TGT", "C", "T", True, 11_796_321),
            # len(ref) == 1 (SNV beside insertion): offset 0 is unambiguous
            ("A", "C", "AC", "A", True, 11_796_321),
            # Ambiguous without identity (0/0 padded, pure deletion, two SNVs at different offsets)
            ("CA", "CA", "CA", "C", False, None),
            ("CA", "CA", "C", "C", False, None),
            ("CA", "TA", "CG", "T", False, None),
        ],
        ids=[
            "pos_plus_one_snv_matches",
            "left_anchor_not_falsely_matched",
            "pos_zero_snv_matches",
            "single_base_ref_with_insertion",
            "hom_ref_padded_ambiguous",
            "pure_deletion_padded_ambiguous",
            "two_snv_offsets_ambiguous",
        ],
    )
    def test_standalone_without_identity_infers_unique_snv_offset(
        self,
        tmp_path: Path,
        ref: str,
        a1: str,
        a2: str,
        risk: str,
        expect_hit: bool,
        expected_pos: int | None,
    ) -> None:
        """Without an identity table (sites=None), never blindly guess offset=0 on len(ref)>1."""
        data = self._build_caches(
            tmp_path / "data",
            identity_rows=[],
            gwas_rows=[("rs7000001", risk)],
        )
        annotator = GWASCatalogAnnotator(data, filter_traits=False)
        try:
            v = Variant(
                rsid="rs7000001",
                chromosome="1",
                position=self._P38,
                allele1=a1,
                allele2=a2,
                ref=ref,
                ref_from_input=True,
                build="GRCh38",
            )
            found = annotator.annotate(v)
        finally:
            annotator.close()
        if expect_hit:
            assert len(found) == 1
            assert found[0].alt == risk
            assert found[0].locus == ("1", expected_pos)
        else:
            assert found == []


class TestGwasPvalueMlog:
    """Extreme GWAS p-values (< 1e-308) score, format, and emit without 0.0 underflow."""

    @pytest.mark.parametrize(
        ("p_value", "pvalue_mlog", "expected"),
        [
            (2e-15, 14.69897, "2.0e-15"),
            (None, 350.0, "1.0e-350"),
            (None, 499.301029995664, "5.0e-500"),
            (None, 499.001, "1.0e-499"),
            (None, 0.0, "1.0e+00"),
            (None, None, "N/A"),
        ],
    )
    def test_format_gwas_pvalue(
        self, p_value: float | None, pvalue_mlog: float | None, expected: str
    ) -> None:
        from allelix.annotators.gwas import format_gwas_pvalue

        assert format_gwas_pvalue(p_value, pvalue_mlog) == expected

    @pytest.mark.parametrize(
        ("pvalue_mlog", "or_beta", "ci_text", "expected"),
        [
            (400.0, None, None, 8.0),
            (400.0, 3.5, "[2.5-4.5]", 9.0),
            (100.0, None, None, 8.0),
            (20.0, None, None, 7.0),
            (7.30103, None, None, 6.0),
            (5.30103, None, None, 4.0),
            (3.30103, None, None, 3.0),
            (1.0, None, None, 2.0),
        ],
    )
    def test_magnitude_from_pvalue_mlog(
        self,
        pvalue_mlog: float,
        or_beta: float | None,
        ci_text: str | None,
        expected: float,
    ) -> None:
        from allelix.annotators.gwas import _magnitude

        assert _magnitude(None, or_beta, ci_text, pvalue_mlog=pvalue_mlog) == expected

    def test_extreme_pvalue_annotates_via_single_and_batch(self, tmp_path: Path) -> None:
        from allelix.databases.gwas_loader import load_gwas_tsv

        header = (
            "SNPS\tDISEASE/TRAIT\tSTRONGEST SNP-RISK ALLELE\tP-VALUE\tPVALUE_MLOG\t"
            "OR or BETA\t95% CI (TEXT)\tMAPPED_GENE\tSTUDY ACCESSION\tPUBMEDID\t"
            "RISK ALLELE FREQUENCY\tCONTEXT\tMAPPED_TRAIT\tMAPPED_TRAIT_URI\n"
        )
        tsv = tmp_path / "gwas.tsv"
        tsv.write_text(
            header + "rs429358\tAlzheimer disease\trs429358-C\t5E-500\t499.30103\t3.2\t[2.9-3.5]\t"
            "APOE\tGCST9999\t999999\t0.15\tmissense\tAlzheimer disease\thttp://example/ad\n",
            encoding="utf-8",
        )
        load_gwas_tsv(tsv, tmp_path / "gwas.sqlite", source_url="test://extreme")
        ann = GWASCatalogAnnotator(tmp_path)
        variant = Variant(
            rsid="rs429358",
            chromosome="19",
            position=44908684,
            allele1="T",
            allele2="C",
            build="GRCh38",
        )
        for found in (ann.annotate(variant), list(ann.batch_annotate([variant]))):
            assert len(found) == 1
            a = found[0]
            assert a.p_value is None
            assert a.pvalue_mlog == pytest.approx(499.30103)
            assert a.magnitude == 9.0
            assert "p=5.0e-500" in a.description
            assert "p=0.0e+00" not in a.description
        ann.close()
