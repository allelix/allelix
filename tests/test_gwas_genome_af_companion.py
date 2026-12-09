# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for gwas_genome_af.sqlite companion lifecycle, RareThirdAlleles, and imputed rarity."""

from __future__ import annotations

import contextlib
import gzip
import hashlib
import sqlite3
from typing import TYPE_CHECKING

import pytest
from click.testing import CliRunner

from allelix.annotators import get_annotators, switched_off_stand_in
from allelix.annotators.gnomad import GnomadAnnotator
from allelix.annotators.gwas import GWASCatalogAnnotator
from allelix.annotators.rare_alleles import (
    SITE_AN_FLOOR_AUTOSOME,
    SITE_AN_FLOOR_X_NON_PAR,
    SITE_AN_FLOOR_Y_NON_PAR,
    RareThirdAlleles,
    _site_an_floor,
)
from allelix.annotators.rsid_identity import RsidIdentityAnnotator
from allelix.cli import main
from allelix.databases import gwas_genome_af_loader as gga_loader
from allelix.databases._versions import GNOMAD_SCHEMA_VERSION
from allelix.databases.cache_state import CacheState
from allelix.databases.gwas_genome_af_loader import (
    GWAS_GENOME_AF_DB_FILENAME,
    GwasGenomeAfCache,
    write_gwas_genome_af_db,
)
from allelix.databases.gwas_loader import load_gwas_tsv
from allelix.databases.rsid_identity_loader import write_identity_db
from allelix.databases.schema import GNOMAD_SCHEMA
from allelix.models import Variant
from allelix.parsers.base import GenotypeParser
from allelix.reports._pipeline import run_analysis

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path


def _write_gwas_db(data_dir: Path, rows: list[tuple[str, str, str, str]]) -> Path:
    tsv = data_dir / "fixture_gwas.tsv"
    header = (
        "SNPS\tDISEASE/TRAIT\tP-VALUE\tPVALUE_MLOG\tSTRONGEST SNP-RISK ALLELE\t"
        "OR or BETA\t95% CI (TEXT)\tMAPPED_GENE\tSTUDY ACCESSION\tPUBMEDID\t"
        "RISK ALLELE FREQUENCY\tCONTEXT\tMAPPED_TRAIT\tMAPPED_TRAIT_URI\n"
    )
    lines = [header]
    for rsid, risk, trait, pval in rows:
        lines.append(
            f"{rsid}\t{trait}\t{pval}\t\t{rsid}-{risk}\t1.5\t[1.2-1.8]\tGENE1\t"
            f"GCST001\t12345\t0.2\tintron_variant\t{trait}\thttp://ebi/EFO_1\n"
        )
    tsv.write_text("".join(lines), encoding="utf-8")
    db = data_dir / "gwas.sqlite"
    load_gwas_tsv(tsv, db, source_url="https://example.invalid/gwas", remote_signal="etag:1")
    tsv.unlink()
    return db


def _write_gnomad_db(
    data_dir: Path,
    rows: list[tuple[str, int, str, str, str, float | None, float | None]],
) -> Path:
    db = data_dir / "gnomad.sqlite"
    with contextlib.closing(sqlite3.connect(db)) as conn:
        conn.executescript(GNOMAD_SCHEMA)
        for chrom, pos, ref, alt, rsid, af, af_popmax in rows:
            conn.execute(
                "INSERT INTO gnomad_frequencies "
                "(chrom, pos, ref, alt, rsid, af, af_popmax, popmax, "
                "af_afr, af_amr, af_asj, af_eas, af_fin, af_nfe, af_sas, faf95_max) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, 'nfe', NULL, NULL, NULL, NULL, NULL, ?, NULL, NULL)",
                (chrom, pos, ref, alt, rsid, af, af_popmax, af_popmax),
            )
        conn.execute(
            "INSERT INTO database_versions VALUES "
            "('gnomad', 'https://example.invalid', '4.1', '2026-01-01T00:00:00Z', ?, '', ?)",
            (len(rows), f"sv:{GNOMAD_SCHEMA_VERSION}"),
        )
        conn.commit()
    return db


def _make_companion_gz(tmp_path: Path) -> tuple[Path, str]:
    src = tmp_path / "src_companion.sqlite"
    write_gwas_genome_af_db(
        [("6", 32619077, "G", "A", 0.86, 0.91, 0.93)],
        [("6", 32619077, "G", 152064)],
        src,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid/gnomad",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    gz = tmp_path / "gwas_genome_af.sqlite.gz"
    gz.write_bytes(gzip.compress(src.read_bytes(), mtime=0))
    sha = hashlib.sha256(gz.read_bytes()).hexdigest()
    return gz, sha


def test_site_an_floor_chromosome_and_par_boundaries() -> None:
    """Chromosome-aware site_an floors distinguish autosomes, PAR, non-PAR X/Y, and MT."""
    assert _site_an_floor("1", 1000) == SITE_AN_FLOOR_AUTOSOME
    assert _site_an_floor("22", 1000) == SITE_AN_FLOOR_AUTOSOME
    assert _site_an_floor("X", 10_001) == SITE_AN_FLOOR_AUTOSOME
    assert _site_an_floor("X", 2_781_479) == SITE_AN_FLOOR_AUTOSOME
    assert _site_an_floor("X", 2_781_480) == SITE_AN_FLOOR_X_NON_PAR
    assert _site_an_floor("X", 155_701_383) == SITE_AN_FLOOR_AUTOSOME
    assert _site_an_floor("Y", 2_000_000) == SITE_AN_FLOOR_AUTOSOME
    assert _site_an_floor("Y", 10_000_000) == SITE_AN_FLOOR_Y_NON_PAR
    assert _site_an_floor("Y", 57_000_000) == SITE_AN_FLOOR_AUTOSOME
    assert _site_an_floor("MT", 100) is None
    assert _site_an_floor("Un", 100) is None


def test_rare_third_alleles_whole_genome_site_an_exome_fallback_and_diff_ref(
    tmp_path: Path,
) -> None:
    """RareThirdAlleles uses genome AFs + site_an floors, exome fallback, and diff_ref guard."""
    data = tmp_path / "data"
    data.mkdir()

    identity_rows = [
        # Autosome: G>A common, G>C & G>T absent with site_an=50_000 -> C, T pruned.
        ("rs_auto_ok", "6", 100, "G", "A", 100, "G", "A", 0),
        ("rs_auto_ok", "6", 100, "G", "C", 100, "G", "C", 0),
        ("rs_auto_ok", "6", 100, "G", "T", 100, "G", "T", 0),
        # Autosome below floor (49_999): absent T NOT pruned.
        ("rs_auto_low", "6", 200, "G", "A", 200, "G", "A", 0),
        ("rs_auto_low", "6", 200, "G", "T", 200, "G", "T", 0),
        # Non-PAR X at 37_500 -> absent T pruned; at 37_499 -> NOT pruned.
        ("rs_x_ok", "X", 5_000_000, "G", "A", 5_000_000, "G", "A", 0),
        ("rs_x_ok", "X", 5_000_000, "G", "T", 5_000_000, "G", "T", 0),
        ("rs_x_low", "X", 5_000_100, "G", "A", 5_000_100, "G", "A", 0),
        ("rs_x_low", "X", 5_000_100, "G", "T", 5_000_100, "G", "T", 0),
        # Non-PAR Y at 15_000 -> pruned; at 14_999 -> NOT pruned.
        ("rs_y_ok", "Y", 10_000_000, "G", "A", 10_000_000, "G", "A", 0),
        ("rs_y_ok", "Y", 10_000_000, "G", "T", 10_000_000, "G", "T", 0),
        ("rs_y_low", "Y", 10_000_100, "G", "A", 10_000_100, "G", "A", 0),
        ("rs_y_low", "Y", 10_000_100, "G", "T", 10_000_100, "G", "T", 0),
        # MT with high AN -> always abstains.
        ("rs_mt", "MT", 500, "G", "A", 500, "G", "A", 0),
        ("rs_mt", "MT", 500, "G", "T", 500, "G", "T", 0),
        # Absent in genomes (AN=150_000) but COMMON in exomes -> MUST NOT be pruned!
        ("rs_exome_common", "1", 300, "G", "A", 300, "G", "A", 0),
        ("rs_exome_common", "1", 300, "G", "T", 300, "G", "T", 0),
        # Measured rare in genomes (max_group_af < 0.001) -> pruned.
        ("rs_wg_rare", "1", 400, "A", "C", 400, "A", "C", 0),
        ("rs_wg_rare", "1", 400, "A", "T", 400, "A", "T", 0),
        # GRCh37 diff_ref: ref37 != ref38 -> abstains on GRCh37, rescues on GRCh38.
        ("rs_diff_ref", "1", 500, "A", "G", 500, "G", "A", 0),
        ("rs_diff_ref", "1", 500, "A", "T", 500, "G", "T", 0),
        # Absent from gwas_genome_af entirely, rare in exomes -> falls back to exomes.
        ("rs_exome_only", "2", 600, "C", "A", 600, "C", "A", 0),
        ("rs_exome_only", "2", 600, "C", "T", 600, "C", "T", 0),
    ]
    write_identity_db(
        identity_rows,
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    _write_gnomad_db(
        data,
        [
            ("1", 300, "G", "T", "rs_exome_common", 0.005, 0.01),
            ("2", 600, "C", "A", "rs_exome_only", 0.0001, 0.0002),
            ("2", 600, "C", "T", "rs_exome_only", 0.25, 0.30),
        ],
    )
    write_gwas_genome_af_db(
        [
            ("6", 100, "G", "A", 0.4, 0.5, 0.5),
            ("6", 200, "G", "A", 0.4, 0.5, 0.5),
            ("X", 5_000_000, "G", "A", 0.4, 0.5, 0.5),
            ("X", 5_000_100, "G", "A", 0.4, 0.5, 0.5),
            ("Y", 10_000_000, "G", "A", 0.4, 0.5, 0.5),
            ("Y", 10_000_100, "G", "A", 0.4, 0.5, 0.5),
            ("1", 300, "G", "A", 0.4, 0.5, 0.5),
            ("1", 400, "A", "C", 0.44, 0.55, 0.56),
            ("1", 400, "A", "T", 6e-6, 0.0002, 0.0002),
            ("1", 500, "G", "A", 0.4, 0.5, 0.5),
        ],
        [
            ("6", 100, "G", 50_000),
            ("6", 200, "G", 49_999),
            ("X", 5_000_000, "G", 37_500),
            ("X", 5_000_100, "G", 37_499),
            ("Y", 10_000_000, "G", 15_000),
            ("Y", 10_000_100, "G", 14_999),
            ("MT", 500, "G", 100_000),
            ("1", 300, "G", 150_000),
            ("1", 400, "A", 151_900),
            ("1", 500, "G", 150_000),
        ],
        data / GWAS_GENOME_AF_DB_FILENAME,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )

    all_rsids = {r[0] for r in identity_rows}
    with (
        RsidIdentityAnnotator(data) as ident,
        GnomadAnnotator(data) as gnomad,
    ):
        comp = GwasGenomeAfCache(data)
        try:
            rta = RareThirdAlleles(ident, gnomad, genome_af=comp)
            res38 = rta(all_rsids, "GRCh38")
            assert res38["rs_auto_ok"] == frozenset({"C", "T"})
            assert "rs_auto_low" not in res38
            assert res38["rs_x_ok"] == frozenset({"T"})
            assert "rs_x_low" not in res38
            assert res38["rs_y_ok"] == frozenset({"T"})
            assert "rs_y_low" not in res38
            assert "rs_mt" not in res38
            assert "rs_exome_common" not in res38
            assert res38["rs_wg_rare"] == frozenset({"T"})
            assert res38["rs_diff_ref"] == frozenset({"T"})
            assert res38["rs_exome_only"] == frozenset({"A"})

            # GRCh37 preserves diff_ref abstention.
            res37 = rta({"rs_diff_ref", "rs_auto_ok"}, "GRCh37")
            assert "rs_diff_ref" not in res37
            assert res37["rs_auto_ok"] == frozenset({"C", "T"})
        finally:
            comp.close()

        # Offline degradation without gwas_genome_af.sqlite falls back to exomes only.
        (data / GWAS_GENOME_AF_DB_FILENAME).unlink()
        comp_absent = GwasGenomeAfCache(data)
        rta_offline = RareThirdAlleles(ident, gnomad, genome_af=comp_absent)
        res_off = rta_offline(all_rsids, "GRCh38")
        assert res_off == {"rs_exome_only": frozenset({"A"})}

        # ADR-0067: gnomAD switched off -> neither exomes nor companion queried.
        rta_off = RareThirdAlleles(ident, switched_off_stand_in(GnomadAnnotator), genome_af=None)
        assert rta_off(all_rsids, "GRCh38") == {}


def test_gwas_companion_upgrade_lifecycle_and_no_gnomad_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Upgrading with current gwas.sqlite fetches only companion cache; --no-gnomad skips it."""
    data = tmp_path / "data"
    data.mkdir()
    _write_gwas_db(data, [("rs9271366", "G", "Multiple sclerosis", "1e-50")])
    gz_path, sha = _make_companion_gz(tmp_path)

    monkeypatch.setattr(
        gga_loader,
        "GWAS_GENOME_AF_CACHE_URL",
        "https://huggingface.co/datasets/allelix/allelix-gwas-genome-af/resolve/"
        + ("a" * 40)
        + "/gwas_genome_af.sqlite.gz",
    )
    monkeypatch.setattr(gga_loader, "GWAS_GENOME_AF_EXPECTED_SHA256", sha)

    downloaded: list[str] = []

    def fake_download(url: str, dest: Path, **_kwargs: object) -> None:
        downloaded.append(url)
        dest.write_bytes(gz_path.read_bytes())

    monkeypatch.setattr("allelix.annotators.gwas.download", fake_download)

    # 1. gnomAD enabled: gwas.sqlite is ready, companion missing -> is_update_ready() is False.
    with GWASCatalogAnnotator(data, gnomad_enabled=True) as gwas:
        assert gwas.is_ready() is True
        assert gwas.is_update_ready() is False
        assert gwas.needs_companion_update() is True
        assert gwas.companion_write_destinations() == (data / GWAS_GENOME_AF_DB_FILENAME,)
        assert gwas.setup_write_destinations() == (
            data / "gwas.sqlite",
            data / GWAS_GENOME_AF_DB_FILENAME,
        )
        gwas.setup_companion()
        assert len(downloaded) == 1
        assert "gwas_genome_af.sqlite.gz" in downloaded[0]
        assert gwas.is_update_ready() is True
        assert gwas.genome_af_cache is not None and gwas.genome_af_cache.is_ready() is True

    # 2. gnomAD disabled (ADR-0067): companion is neither required nor downloaded.
    data2 = tmp_path / "data_no_gnomad"
    data2.mkdir()
    _write_gwas_db(data2, [("rs9271366", "G", "Multiple sclerosis", "1e-50")])
    downloaded.clear()
    with GWASCatalogAnnotator(data2, gnomad_enabled=False) as gwas_off:
        assert gwas_off.is_ready() is True
        assert gwas_off.is_update_ready() is True
        assert gwas_off.genome_af_cache is None
        assert gwas_off.setup_destinations() == (data2 / "gwas.sqlite",)

    # 3. get_annotators(switched_off={"gnomad"}) disables companion & RareThirdAlleles.
    reg = get_annotators(data, switched_off={"gnomad"})
    try:
        gwas_reg = next(a for a in reg if isinstance(a, GWASCatalogAnnotator))
        assert gwas_reg.genome_af_cache is None
    finally:
        for a in reg:
            a.close()

    # 4. db clean owns gwas_genome_af.sqlite and keeps legacy-named root .tmp untouched.
    (data / "gwas_genome_af.sqlite.tmp").write_bytes(b"user-backup")
    clean_res = CliRunner().invoke(main, ["db", "clean", "--data-dir", str(data), "--yes"])
    assert clean_res.exit_code == 0, clean_res.output
    assert not (data / GWAS_GENOME_AF_DB_FILENAME).exists()
    assert (data / "gwas_genome_af.sqlite.tmp").exists()

    # 5. Wrong-pin companion reports OUTDATED; WAL-mode companion raises without overwriting;
    #    force=True schedules both gwas.sqlite and gwas_genome_af.sqlite.
    with GWASCatalogAnnotator(data, gnomad_enabled=True) as gwas_chk:
        assert gwas_chk.genome_af_cache is not None
        assert gwas_chk.genome_af_cache.db_path == data / GWAS_GENOME_AF_DB_FILENAME
        assert gwas_chk.setup_write_destinations(force=True) == (
            data / "gwas.sqlite",
            data / GWAS_GENOME_AF_DB_FILENAME,
        )
        assert gwas_chk.genome_af_cache.bulk_lookup_point_frequencies_by_position(set()) == {}
        # Locally built companion (remote_signal="") stays READY even when a release pin is set.
        write_gwas_genome_af_db(
            [("6", 32619077, "G", "A", 0.86, 0.91, 0.93)],
            [("6", 32619077, "G", 152064)],
            data / GWAS_GENOME_AF_DB_FILENAME,
            version="gnomAD v4.1 genomes",
            source_url="https://example.invalid",
            downloaded_at="2026-01-01T00:00:00Z",
            remote_signal="",
        )
        assert gwas_chk.genome_af_cache.cache_status().ready is True
        # Prebuilt companion stamped with a mismatched sha256 pin reports OUTDATED.
        write_gwas_genome_af_db(
            [("6", 32619077, "G", "A", 0.86, 0.91, 0.93)],
            [("6", 32619077, "G", 152064)],
            data / GWAS_GENOME_AF_DB_FILENAME,
            version="gnomAD v4.1 genomes",
            source_url="https://example.invalid",
            downloaded_at="2026-01-01T00:00:00Z",
            remote_signal=f"sha256:{'0' * 64}",
        )
        wrong_status = gwas_chk.genome_af_cache.cache_status()
        assert wrong_status.ready is False
        assert wrong_status.state is CacheState.OUTDATED
        assert "not the pinned cache" in wrong_status.detail
        # Put companion into WAL mode -> setup_companion and setup both refuse before downloading.
        with contextlib.closing(sqlite3.connect(data / GWAS_GENOME_AF_DB_FILENAME)) as wconn:
            wconn.execute("PRAGMA journal_mode=WAL")
            wconn.commit()
        with pytest.raises(RuntimeError, match="WAL mode"):
            gwas_chk.setup_companion()
        with pytest.raises(RuntimeError, match="WAL mode"):
            gwas_chk.setup()


class _ImputedMemoryParser(GenotypeParser):
    name = "imputed_mem"
    display_name = "ImputedMem"
    format_name = "ImputedMem"

    def __init__(self, variants: list[Variant]) -> None:
        self._variants = variants

    def can_parse(self, file_path: Path) -> bool:
        return True

    def parse(self, file_path: Path) -> Iterator[Variant]:
        yield from self._variants

    def get_metadata(self, file_path: Path) -> dict[str, str]:
        return {"format": "ImputedMem", "method": "array-imputed", "sample_id": "S1"}


def test_imputed_rare_call_uses_gwas_genome_af_outbred_point_af_and_respects_no_gnomad(
    tmp_path: Path,
) -> None:
    """Imputed rare-call check uses max(af, af_grpmax) from gwas_genome_af when gnomad ran."""
    data = tmp_path / "data"
    data.mkdir()
    _write_gwas_db(
        data,
        [
            ("rs100001", "T", "Rare noncoding trait", "1e-20"),
            ("rs100002", "T", "Common noncoding trait", "1e-20"),
        ],
    )
    write_identity_db(
        [
            ("rs100001", "1", 1000, "C", "T", 1000, "C", "T", 0),
            ("rs100002", "1", 2000, "C", "T", 2000, "C", "T", 0),
        ],
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    # Exome cache has an unrelated site so gnomad is ready & runs, but both loci miss exomes.
    _write_gnomad_db(data, [("2", 9999, "A", "G", "rs999999", 0.1, 0.1)])
    # rs100001: af=0.002, af_grpmax=0.004 (< 0.01 -> RARE!), even with founder max_group_af=0.05.
    # rs100002: af=0.005, af_grpmax=0.02 (>= 0.01 -> COMMON!).
    write_gwas_genome_af_db(
        [
            ("1", 1000, "C", "T", 0.002, 0.004, 0.05),
            ("1", 2000, "C", "T", 0.005, 0.02, 0.02),
        ],
        [
            ("1", 1000, "C", 150_000),
            ("1", 2000, "C", 150_000),
        ],
        data / GWAS_GENOME_AF_DB_FILENAME,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )

    dummy = tmp_path / "dummy.txt"
    dummy.write_text("dummy\n", encoding="utf-8")
    variants = [
        Variant("rs100001", "1", 1000, "C", "T", build="GRCh38", ref="C", ref_from_input=True),
        Variant("rs100002", "1", 2000, "C", "T", build="GRCh38", ref="C", ref_from_input=True),
    ]

    # 1. With gnomAD enabled: rs100001 flagged, rs100002 not flagged.
    reg = get_annotators(data)
    by = {a.name: a for a in reg}
    res = run_analysis(
        dummy,
        _ImputedMemoryParser(variants),
        [by["gwas"]],
        gnomad=by["gnomad"],
        identity=by["rsid_identity"],
        build_override="GRCh38",
        resource_owners=reg,
    )
    by_rsid = {a.rsid: a for a in res.annotations}
    assert by_rsid["rs100001"].imputed_rare_call is True
    assert by_rsid["rs100002"].imputed_rare_call is False

    # 2. With gnomAD disabled (ADR-0067): neither flagged because gnomad_ran is False.
    reg_off = get_annotators(data, switched_off={"gnomad"})
    by_off = {a.name: a for a in reg_off}
    res_off = run_analysis(
        dummy,
        _ImputedMemoryParser(variants),
        [by_off["gwas"]],
        gnomad=None,
        identity=by_off["rsid_identity"],
        build_override="GRCh38",
        resource_owners=reg_off,
    )
    by_rsid_off = {a.rsid: a for a in res_off.annotations}
    assert by_rsid_off["rs100001"].imputed_rare_call is False
    assert by_rsid_off["rs100002"].imputed_rare_call is False


def test_rare_third_alleles_null_genome_falls_back_to_exomes_and_exome_null_never_prunes(
    tmp_path: Path,
) -> None:
    """NULL genome max_group_af falls back to exomes; NULL exome AF never prunes via site_an."""
    data = tmp_path / "data"
    data.mkdir()
    write_identity_db(
        [
            ("rs_null_wg", "1", 100, "G", "A", 100, "G", "A", 0),
            ("rs_null_wg", "1", 100, "G", "T", 100, "G", "T", 0),
            ("rs_null_ex", "1", 200, "G", "A", 200, "G", "A", 0),
            ("rs_null_ex", "1", 200, "G", "T", 200, "G", "T", 0),
        ],
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    _write_gnomad_db(
        data,
        [
            # Rare in exomes (fallback when genome row has NULL max_group_af).
            ("1", 100, "G", "T", "rs_null_wg", 0.0001, 0.0002),
            # Present in exomes with NULL frequencies (must NOT be pruned via genome site_an).
            ("1", 200, "G", "T", "rs_null_ex", None, None),
        ],
    )
    write_gwas_genome_af_db(
        [
            ("1", 100, "G", "A", 0.4, 0.5, 0.5),
            ("1", 100, "G", "T", None, None, None),
            ("1", 200, "G", "A", 0.4, 0.5, 0.5),
        ],
        [
            ("1", 100, "G", 150_000),
            ("1", 200, "G", 150_000),
        ],
        data / GWAS_GENOME_AF_DB_FILENAME,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    with RsidIdentityAnnotator(data) as ident, GnomadAnnotator(data) as gnomad:
        comp = GwasGenomeAfCache(data)
        try:
            rta = RareThirdAlleles(ident, gnomad, genome_af=comp)
            res = rta({"rs_null_wg", "rs_null_ex"}, "GRCh38")
            assert res == {"rs_null_wg": frozenset({"T"})}
            # Defense-in-depth: bulk_lookup_point_frequencies_by_position skips (None, None).
            pts = comp.bulk_lookup_point_frequencies_by_position(
                {("1", 100, "G", "T"), ("1", 100, "G", "A")}
            )
            assert ("1", 100, "G", "T") not in pts
            assert pts[("1", 100, "G", "A")] == (0.4, 0.5)
        finally:
            comp.close()


def test_imputed_rare_call_or_semantics_and_gwas_independent_companion_access(
    tmp_path: Path,
) -> None:
    """Imputed rare-call uses OR across exome/genome and runs even when gwas.sqlite is absent."""
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA

    data = tmp_path / "data"
    data.mkdir()
    write_identity_db(
        [("rs300001", "1", 3000, "C", "T", 3000, "C", "T", 0)],
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    # ClinVar finding only (no gwas.sqlite installed at all!).
    cv_db = data / "clinvar.GRCh38.sqlite"
    with contextlib.closing(sqlite3.connect(cv_db)) as conn:
        conn.executescript(CLINVAR_SCHEMA)
        conn.execute(
            "INSERT INTO clinvar_variants "
            "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
            "review_status, aggregate_review_status, allele_id, aggregate, "
            "submitters_same, submitters_total, outside_aggregate) "
            "VALUES ('rs300001', '1', 3000, 'C', 'T', 'Pathogenic', 'Test cond', 'G1', "
            "'criteria provided, multiple submitters, no conflicts', "
            "'criteria provided, multiple submitters, no conflicts', 1, 'Pathogenic', 2, 2, 0)"
        )
        conn.execute(
            "INSERT INTO database_versions VALUES ("
            "'clinvar_grch38', 'https://example.invalid', '2026-01-01', "
            "'2026-01-01T00:00:00Z', 1, '', ?)",
            (f"iv:{CLINVAR_INTERPRETER_VERSION}",),
        )
        conn.commit()
    # Exome AF is common (0.02 >= 0.01), while genome AF is rare (0.001 < 0.01) -> OR flags True!
    _write_gnomad_db(data, [("1", 3000, "C", "T", "rs300001", 0.02, 0.02)])
    write_gwas_genome_af_db(
        [("1", 3000, "C", "T", 0.001, 0.001, 0.001)],
        [("1", 3000, "C", 150_000)],
        data / GWAS_GENOME_AF_DB_FILENAME,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )

    dummy = tmp_path / "dummy.txt"
    dummy.write_text("dummy\n", encoding="utf-8")
    variants = [
        Variant("rs300001", "1", 3000, "C", "T", build="GRCh38", ref="C", ref_from_input=True)
    ]
    with (
        ClinVarAnnotator(data, builds=("GRCh38",)) as cv,
        GnomadAnnotator(data) as gnomad,
        RsidIdentityAnnotator(data) as ident,
    ):
        res = run_analysis(
            dummy,
            _ImputedMemoryParser(variants),
            [cv],
            gnomad=gnomad,
            identity=ident,
            build_override="GRCh38",
        )
    assert len(res.annotations) == 1
    assert res.annotations[0].imputed_rare_call is True


def test_no_gnomad_cli_and_config_leave_companion_untouched_and_stale_gwas_refreshes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """--no-gnomad & sources.gnomad=false skip companion; companion mtime ignored."""
    import os
    import time

    from allelix.cli import _helpers

    data = tmp_path / "data"
    data.mkdir()
    gwas_db = _write_gwas_db(data, [("rs9271366", "G", "Multiple sclerosis", "1e-50")])
    _gz_path, sha = _make_companion_gz(tmp_path)
    monkeypatch.setattr(
        gga_loader,
        "GWAS_GENOME_AF_CACHE_URL",
        "https://huggingface.co/datasets/allelix/allelix-gwas-genome-af/resolve/"
        + ("b" * 40)
        + "/gwas_genome_af.sqlite.gz",
    )
    monkeypatch.setattr(gga_loader, "GWAS_GENOME_AF_EXPECTED_SHA256", sha)

    # Put gwas_genome_af.sqlite in WAL mode, make gwas.sqlite stale (> 7 days).
    comp_db = data / GWAS_GENOME_AF_DB_FILENAME
    write_gwas_genome_af_db(
        [("6", 32619077, "G", "A", 0.86, 0.91, 0.93)],
        [("6", 32619077, "G", 152064)],
        comp_db,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
        remote_signal=gga_loader.signal(sha),
    )
    with contextlib.closing(sqlite3.connect(comp_db)) as wconn:
        wconn.execute("PRAGMA journal_mode=WAL")
        wconn.commit()
    stale = time.time() - (10 * 86400)
    os.utime(gwas_db, (stale, stale))

    # 1. _prepare_caches with switched_off gnomAD MUST leave WAL companion untouched.
    reg = get_annotators(data, switched_off={"gnomad"})
    _helpers._prepare_caches(
        [a for a in reg if a.name != "gnomad"],
        data,
        switched_off=[a for a in reg if a.name == "gnomad"],
        convert_all_owned=False,
    )
    with contextlib.closing(sqlite3.connect(comp_db)) as chk:
        assert chk.execute("PRAGMA journal_mode").fetchone()[0].lower() == "wal"

    # 2. _maybe_refresh_databases with switched_off={"gnomad"} sees stale gwas.sqlite even
    #    though companion is fresh, refreshes gwas.sqlite, and NEVER downloads companion.
    setup_gnomad_flags: list[bool] = []
    companion_calls: list[str] = []

    def fake_setup(self: GWASCatalogAnnotator, *, force: bool = False) -> None:
        setup_gnomad_flags.append(self._gnomad_enabled)

    def fake_comp(self: GWASCatalogAnnotator) -> None:
        companion_calls.append("called")

    monkeypatch.setattr(GWASCatalogAnnotator, "fetch_remote_signal", lambda self: "etag:new")
    monkeypatch.setattr(GWASCatalogAnnotator, "setup", fake_setup)
    monkeypatch.setattr(GWASCatalogAnnotator, "setup_companion", fake_comp)

    _helpers._maybe_refresh_databases(data, switched_off=frozenset({"gnomad"}))
    assert setup_gnomad_flags == [False]
    assert companion_calls == []

    # 3. Report startup via CLI with config sources.gnomad = false AND --no-gnomad leaves
    #    companion WAL untouched and never calls companion setup.
    (data / "config.toml").write_text("[sources]\ngnomad = false\n", encoding="utf-8")
    dna = tmp_path / "sample.txt"
    dna.write_text(
        "# This data file generated by 23andMe at: Mon Jun 01 00:00:00 2020\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "rs9271366\t6\t32619077\tGA\n",
        encoding="utf-8",
    )
    setup_gnomad_flags.clear()
    res_cfg = CliRunner().invoke(
        main, ["analyze", str(dna), "--data-dir", str(data), "--build", "grch38"]
    )
    assert res_cfg.exit_code == 0, res_cfg.output
    assert setup_gnomad_flags == [False]
    assert companion_calls == []
    with contextlib.closing(sqlite3.connect(comp_db)) as chk:
        assert chk.execute("PRAGMA journal_mode").fetchone()[0].lower() == "wal"

    # Also verify explicit CLI --no-gnomad with gnomAD enabled in config.
    (data / "config.toml").write_text("[sources]\ngnomad = true\n", encoding="utf-8")
    setup_gnomad_flags.clear()
    res_flag = CliRunner().invoke(
        main,
        ["analyze", str(dna), "--data-dir", str(data), "--build", "grch38", "--no-gnomad"],
    )
    assert res_flag.exit_code == 0, res_flag.output
    assert setup_gnomad_flags == [False]
    assert companion_calls == []
    with contextlib.closing(sqlite3.connect(comp_db)) as chk:
        assert chk.execute("PRAGMA journal_mode").fetchone()[0].lower() == "wal"


def test_db_update_probes_ebi_freshness_when_companion_missing_and_preflights_wal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """db update probes EBI freshness with missing companion and preflights companion WAL."""
    data = tmp_path / "data"
    data.mkdir()
    _write_gwas_db(data, [("rs9271366", "G", "Multiple sclerosis", "1e-50")])
    gz_path, sha = _make_companion_gz(tmp_path)
    monkeypatch.setattr(
        gga_loader,
        "GWAS_GENOME_AF_CACHE_URL",
        "https://huggingface.co/datasets/allelix/allelix-gwas-genome-af/resolve/"
        + ("c" * 40)
        + "/gwas_genome_af.sqlite.gz",
    )
    monkeypatch.setattr(gga_loader, "GWAS_GENOME_AF_EXPECTED_SHA256", sha)

    events: list[str] = []
    remote_val = ["etag:1"]  # Same as cached signal first.

    def fake_fetch(self: GWASCatalogAnnotator) -> str | None:
        events.append("fetch_ebi")
        return remote_val[0]

    def fake_setup(self: GWASCatalogAnnotator, *, force: bool = False) -> None:
        events.append(f"setup_primary(force={force})")
        self.setup_companion()

    def fake_comp(self: GWASCatalogAnnotator) -> None:
        events.append("setup_companion")
        gga_loader.install_prebuilt_cache(
            gz_path,
            self.data_dir / GWAS_GENOME_AF_DB_FILENAME,
            source_url=gga_loader.GWAS_GENOME_AF_CACHE_URL,
            remote_signal=gga_loader.signal(sha),
        )

    monkeypatch.setattr(GWASCatalogAnnotator, "fetch_remote_signal", fake_fetch)
    monkeypatch.setattr(GWASCatalogAnnotator, "setup", fake_setup)
    monkeypatch.setattr(GWASCatalogAnnotator, "setup_companion", fake_comp)

    from allelix.cli import db as db_cli

    orig_get = db_cli.get_annotators
    monkeypatch.setattr(
        db_cli,
        "get_annotators",
        lambda *a, **kw: [x for x in orig_get(*a, **kw) if x.name == "gwas"],
    )

    # 1. Unchanged EBI signal + missing companion -> probes EBI, repairs companion ONLY.
    res1 = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res1.exit_code == 0, res1.output
    assert events == ["fetch_ebi", "setup_companion"]

    # 2. Remove companion, EBI signal CHANGED -> probes EBI, runs FULL primary + companion setup.
    (data / GWAS_GENOME_AF_DB_FILENAME).unlink()
    events.clear()
    remote_val[0] = "etag:2"
    res2 = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res2.exit_code == 0, res2.output
    assert events == ["fetch_ebi", "setup_primary(force=False)", "setup_companion"]

    # 3. Companion in unconvertible WAL mode -> preflight fails cleanly without downloading EBI.
    from allelix.databases.cache_state import CacheState, CacheStatus

    events.clear()
    monkeypatch.setattr(
        GwasGenomeAfCache,
        "cache_status",
        lambda self: CacheStatus(CacheState.READONLY_WAL, self.db_path, "readonly wal"),
    )
    res3 = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res3.exit_code == 1
    assert "WAL" in res3.output
    assert events == []

    # Restore normal companion status and test remaining db update verdicts:
    # (a) remote is None, (b) verdict == "unknown", (c) --force, (d) companion install error.
    monkeypatch.undo()
    monkeypatch.setattr(
        gga_loader,
        "GWAS_GENOME_AF_CACHE_URL",
        "https://huggingface.co/datasets/allelix/allelix-gwas-genome-af/resolve/"
        + ("c" * 40)
        + "/gwas_genome_af.sqlite.gz",
    )
    monkeypatch.setattr(gga_loader, "GWAS_GENOME_AF_EXPECTED_SHA256", sha)
    monkeypatch.setattr(GWASCatalogAnnotator, "fetch_remote_signal", fake_fetch)
    monkeypatch.setattr(GWASCatalogAnnotator, "setup", fake_setup)
    monkeypatch.setattr(GWASCatalogAnnotator, "setup_companion", fake_comp)
    monkeypatch.setattr(
        db_cli,
        "get_annotators",
        lambda *a, **kw: [x for x in orig_get(*a, **kw) if x.name == "gwas"],
    )

    # (a) EBI unreachable (remote=None) -> warns, keeps gwas.sqlite, repairs companion.
    (data / GWAS_GENOME_AF_DB_FILENAME).unlink()
    events.clear()
    remote_val[0] = None
    res_none = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res_none.exit_code == 0, res_none.output
    assert events == ["fetch_ebi", "setup_companion"]

    # (b) EBI returns incompatible header kind ("lm:..." vs cached "etag:1" -> verdict="unknown").
    (data / GWAS_GENOME_AF_DB_FILENAME).unlink()
    events.clear()
    remote_val[0] = "lm:Wed, 01 Jan 2025 00:00:00 GMT"
    res_unk = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res_unk.exit_code == 0, res_unk.output
    assert events == ["fetch_ebi", "setup_companion"]

    # (c) --force with missing companion refreshes BOTH primary and companion.
    (data / GWAS_GENOME_AF_DB_FILENAME).unlink()
    events.clear()
    res_force = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data), "--force"])
    assert res_force.exit_code == 0, res_force.output
    assert events == ["setup_primary(force=True)", "setup_companion"]

    # (d) Companion repair failure records failure cleanly (exit code 1).
    (data / GWAS_GENOME_AF_DB_FILENAME).unlink()
    events.clear()
    remote_val[0] = "etag:1"

    def boom_comp(self: GWASCatalogAnnotator) -> None:
        raise RuntimeError("companion network error")

    monkeypatch.setattr(GWASCatalogAnnotator, "setup_companion", boom_comp)
    res_err = CliRunner().invoke(main, ["db", "update", "--data-dir", str(data)])
    assert res_err.exit_code == 1
    assert "companion network error" in res_err.output


def test_gwas_genome_af_loader_batch_flush_and_invalid_freq_filtering(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """write_gwas_genome_af_db flushes batches and point lookup rejects invalid floats."""
    monkeypatch.setattr(gga_loader, "_BATCH_SIZE", 2)
    db = tmp_path / GWAS_GENOME_AF_DB_FILENAME
    af_n, an_n = write_gwas_genome_af_db(
        [
            ("1", 10, "A", "G", 0.1, 0.2, 0.2),
            ("1", 20, "A", "G", 0.3, 0.4, 0.4),
            ("1", 30, "A", "G", float("nan"), 1.5, None),
        ],
        [
            ("1", 10, "A", 60_000),
            ("1", 20, "A", 60_000),
            ("1", 30, "A", 60_000),
        ],
        db,
        version="test",
        source_url="test://",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    assert (af_n, an_n) == (3, 3)
    assert gga_loader._valid_freq(True) is None
    assert gga_loader._valid_freq("bad") is None
    assert gga_loader._valid_freq(-0.1) is None
    assert gga_loader._valid_freq(1.2) is None
    cache = GwasGenomeAfCache(tmp_path)
    try:
        pts = cache.bulk_lookup_point_frequencies_by_position(
            {("1", 10, "A", "G"), ("1", 30, "A", "G")}
        )
        assert pts == {("1", 10, "A", "G"): (0.1, 0.2)}
    finally:
        cache.close()

    # Disabled GWAS companion helpers return empty/no-op cleanly.
    from allelix.databases.cache_state import CacheState

    with GWASCatalogAnnotator(tmp_path, gnomad_enabled=False) as gwas_off:
        assert gwas_off.companion_write_destinations() == ()
        gwas_off.setup_companion()
        assert gwas_off.update_cache_status().state is CacheState.MISSING


def test_prepare_caches_converts_companion_wal_when_gwas_off_and_gnomad_on(
    tmp_path: Path,
) -> None:
    """pharmacogenomics/methylation/sources.gwas=false still convert companion WAL if gnomAD on."""
    from allelix.cli import _helpers

    data = tmp_path / "data"
    data.mkdir()
    comp_db = data / GWAS_GENOME_AF_DB_FILENAME
    write_gwas_genome_af_db(
        [("6", 32619077, "G", "A", 0.86, 0.91, 0.93)],
        [("6", 32619077, "G", 152064)],
        comp_db,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    with contextlib.closing(sqlite3.connect(comp_db)) as wconn:
        wconn.execute("PRAGMA journal_mode=WAL")
        wconn.commit()

    reg = get_annotators(data, switched_off={"gwas"})
    try:
        _helpers._prepare_caches(
            [a for a in reg if a.name != "gwas"],
            data,
            switched_off=[a for a in reg if a.name == "gwas"],
            convert_all_owned=False,
        )
    finally:
        for a in reg:
            a.close()
    with contextlib.closing(sqlite3.connect(comp_db)) as chk:
        assert chk.execute("PRAGMA journal_mode").fetchone()[0].lower() != "wal"


def test_rare_third_alleles_abstains_site_an_pruning_when_exome_cache_unavailable(
    tmp_path: Path,
) -> None:
    """Unavailable gnomad.sqlite cannot authorize genome-only site_an absence pruning."""
    data = tmp_path / "data"
    data.mkdir()
    write_identity_db(
        [
            ("rs_no_ex", "1", 100, "G", "A", 100, "G", "A", 0),
            ("rs_no_ex", "1", 100, "G", "T", 100, "G", "T", 0),
            ("rs_wg_meas", "1", 200, "G", "A", 200, "G", "A", 0),
            ("rs_wg_meas", "1", 200, "G", "T", 200, "G", "T", 0),
        ],
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    # Intentionally NO gnomad.sqlite in data!
    write_gwas_genome_af_db(
        [
            ("1", 100, "G", "A", 0.4, 0.5, 0.5),
            ("1", 200, "G", "A", 0.4, 0.5, 0.5),
            ("1", 200, "G", "T", 0.0001, 0.0001, 0.0001),
        ],
        [
            ("1", 100, "G", 60_000),
            ("1", 200, "G", 60_000),
        ],
        data / GWAS_GENOME_AF_DB_FILENAME,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    with RsidIdentityAnnotator(data) as ident, GnomadAnnotator(data) as gnomad:
        assert gnomad.is_ready() is False
        comp = GwasGenomeAfCache(data)
        try:
            rta = RareThirdAlleles(ident, gnomad, genome_af=comp)
            res = rta({"rs_no_ex", "rs_wg_meas"}, "GRCh38")
            # rs_no_ex T is unlisted in genomes, exomes unavailable -> MUST NOT prune!
            assert "rs_no_ex" not in res
            # rs_wg_meas T is directly measured rare in genomes -> still pruned!
            assert res == {"rs_wg_meas": frozenset({"T"})}
        finally:
            comp.close()


def test_rare_third_alleles_exome_disappearing_at_lookup_never_authorizes_site_an_pruning(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Exome cache disappearing between is_ready() and _connection() keeps ALT and avoids crash."""
    data = tmp_path / "data"
    data.mkdir()
    rs = "rs990100"
    _write_gwas_db(data, [(rs, "T", "Test trait", "1e-20")])
    write_identity_db(
        [
            (rs, "1", 100, "G", "A", 100, "G", "A", 0),
            (rs, "1", 100, "G", "T", 100, "G", "T", 0),
        ],
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    _write_gnomad_db(data, [("1", 100, "G", "T", rs, None, None)])
    write_gwas_genome_af_db(
        [("1", 100, "G", "A", 0.4, 0.5, 0.5)],
        [("1", 100, "G", 150_000)],
        data / GWAS_GENOME_AF_DB_FILENAME,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    with RsidIdentityAnnotator(data) as ident, GnomadAnnotator(data) as gnomad:
        comp = GwasGenomeAfCache(data)
        try:
            rta = RareThirdAlleles(ident, gnomad, genome_af=comp)
            # With exomes available, T is present with NULL AF -> survives.
            assert rta({rs}, "GRCh38") == {}
            # Simulate gnomad.sqlite disappearing AFTER is_ready() succeeds, before _connection().
            gnomad.close()
            orig_is_ready = gnomad.is_ready

            def ready_then_unlink() -> bool:
                ok = orig_is_ready()
                (data / "gnomad.sqlite").unlink(missing_ok=True)
                return ok

            monkeypatch.setattr(gnomad, "is_ready", ready_then_unlink)
            assert gnomad.sites_group_frequencies({("1", 100, "G")}) is None
            # Re-create & test through full GWASCatalogAnnotator: annotation continues cleanly
            # with T retained (so G/A/T abstains as both_fit rather than pruning T or crashing).
            _write_gnomad_db(data, [("1", 100, "G", "T", rs, None, None)])
            with GWASCatalogAnnotator(
                data,
                filter_traits=False,
                forward_site_provider=ident.forward_sites,
                rare_allele_provider=rta,
            ) as gwas:
                call = Variant(
                    rs, "1", 100, "G", "A", build="GRCh38", ref="G", ref_from_input=True
                )
                assert list(gwas.batch_annotate([call])) == []
                assert gwas.run_counts()["both_fit"] == 1
        finally:
            comp.close()


def test_gwas_genome_af_emits_gnomad_odbl_attribution_without_exome_cache(
    tmp_path: Path,
) -> None:
    """Querying gwas_genome_af.sqlite without gnomad.sqlite emits gnomAD ODbL v1.0 attribution."""
    import json
    from importlib import resources as pkg_resources

    import jsonschema

    from allelix.annotators import get_annotators
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import run_analysis
    from allelix.reports.html import render_html
    from allelix.reports.json_report import render_json
    from allelix.reports.vcf import render_vcf

    data = tmp_path / "data"
    data.mkdir()
    missing_cache = GwasGenomeAfCache(data)
    assert missing_cache.version() is None

    rs = "rs990200"
    _write_gwas_db(data, [(rs, "A", "Trait X", "1e-20")])
    write_identity_db(
        [
            (rs, "1", 500, "G", "A", 500, "G", "A", 0),
            (rs, "1", 500, "G", "T", 500, "G", "T", 0),
        ],
        data / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    # Install gwas_genome_af.sqlite ONLY (no gnomad.sqlite exome cache!).
    write_gwas_genome_af_db(
        [
            ("1", 500, "G", "A", 0.40, 0.50, 0.50),
            ("1", 500, "G", "T", 0.0001, 0.0002, 0.0002),
        ],
        [("1", 500, "G", 150_000)],
        data / GWAS_GENOME_AF_DB_FILENAME,
        version="gnomAD v4.1 genomes",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    assert not (data / "gnomad.sqlite").exists()

    vcf_in = tmp_path / "sample.vcf"
    vcf_in.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422,assembly=GRCh38>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"1\t500\t{rs}\tG\tA\t99\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n",
        encoding="utf-8",
    )

    all_anns = get_annotators(data, gwas_filter_traits=False)
    try:
        gwas = next(a for a in all_anns if a.name == "gwas")
        ident = next(a for a in all_anns if a.name == "rsid_identity")
        result = run_analysis(
            vcf_in,
            VcfParser(),
            [gwas],
            build_override="GRCh38",
            identity=ident,
            collect_vcf_write_inputs=True,
        )
    finally:
        for ann in all_anns:
            ann.close()

    assert len(result.annotations) == 1
    assert ("gnomad", "gnomAD v4.1 genomes") in result.annotators_used

    # 1. JSON report carries gnomAD ODbL-1.0 attribution and validates under v19 schema.
    json_out = tmp_path / "report.json"
    render_json(result, output_path=json_out, min_magnitude=0.0)
    payload = json.loads(json_out.read_text("utf-8"))
    schema = json.loads(
        pkg_resources.files("allelix.data").joinpath("report_schema_v19.json").read_text("utf-8")
    )
    assert list(jsonschema.Draft202012Validator(schema).iter_errors(payload)) == []
    attrs = {a["source"]: a for a in payload["license_attributions"]}
    assert "gnomAD" in attrs
    assert attrs["gnomAD"]["license"] == "ODbL-1.0"

    # 2. HTML report footer carries gnomAD ODbL v1.0 attribution link.
    html_out = tmp_path / "report.html"
    render_html(result, output_path=html_out, min_magnitude=0.0)
    html_text = html_out.read_text("utf-8")
    assert "gnomAD" in html_text
    assert "opendatacommons.org/licenses/odbl/1-0/" in html_text

    # 3. Annotated VCF carries ##ALLELIX_Attribution for gnomAD ODbL-1.0.
    vcf_out = tmp_path / "annotated.vcf"
    assert result.vcf_write_inputs is not None
    render_vcf(
        input_path=vcf_in,
        output_path=vcf_out,
        build="GRCh38",
        annotators_used=result.annotators_used,
        annotations_by_key=result.vcf_write_inputs.annotations_by_key,
    )
    vcf_text = vcf_out.read_text("utf-8")
    assert any(
        line.startswith("##ALLELIX_Attribution=") and "gnomAD" in line and "ODbL-1.0" in line
        for line in vcf_text.splitlines()
    )


def test_publish_cache_unlinks_stale_integrity_sidecar_on_local_overwrite(
    tmp_path: Path,
) -> None:
    """Overwriting a prebuilt cache with a local build unlinks stale .integrity."""
    from allelix.databases.cache_state import CacheState, integrity_stamp_path

    data = tmp_path / "data"
    data.mkdir()
    gz_path, sha = _make_companion_gz(tmp_path)
    db_path = data / GWAS_GENOME_AF_DB_FILENAME
    gga_loader.install_prebuilt_cache(
        gz_path,
        db_path,
        source_url="https://example.invalid/gwas_genome_af.sqlite.gz",
        remote_signal=gga_loader.signal(sha),
    )
    stamp = integrity_stamp_path(db_path)
    assert stamp.is_file()

    # Overwrite the exact same path via write_gwas_genome_af_db() (which calls publish_cache())
    # without running db clean first.
    write_gwas_genome_af_db(
        [("6", 32619077, "G", "A", 0.50, 0.55, 0.60)],
        [("6", 32619077, "G", 152064)],
        db_path,
        version="gnomAD v4.1 genomes local",
        source_url="local://rebuild",
        downloaded_at="2026-01-02T00:00:00Z",
    )
    assert not stamp.exists()
    cache = GwasGenomeAfCache(data)
    try:
        status = cache.cache_status()
        assert status.state is CacheState.READY
        assert status.ready is True
    finally:
        cache.close()
