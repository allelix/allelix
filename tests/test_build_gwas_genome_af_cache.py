# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Unit tests for ``scripts/build_gwas_genome_af_cache.py`` (ADR-0074)."""

from __future__ import annotations

import contextlib
import gzip
import hashlib
import sqlite3
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import build_gwas_genome_af_cache as builder

from allelix.databases._versions import GWAS_GENOME_AF_SCHEMA_VERSION
from allelix.databases.schema import (
    GWAS_SCHEMA,
    PHARMGKB_SCHEMA,
    RSID_IDENTITY_SCHEMA,
)


def _seed_source_caches(data_dir: Path) -> None:
    """Create minimal gwas, pharmgkb, snpedia, and rsid_identity caches."""
    data_dir.mkdir(parents=True, exist_ok=True)
    with contextlib.closing(sqlite3.connect(data_dir / "gwas.sqlite")) as conn:
        conn.executescript(GWAS_SCHEMA)
        conn.execute(
            "INSERT INTO gwas_associations (rsid, risk_allele, trait) VALUES (?, ?, ?)",
            ("rs1051730", "A", "Lung cancer"),
        )
        conn.execute(
            "INSERT INTO gwas_associations (rsid, risk_allele, trait) VALUES (?, ?, ?)",
            ("rs10737680", "A", "Macular degeneration"),
        )
        conn.execute(
            "INSERT INTO gwas_associations (rsid, risk_allele, trait) VALUES (?, ?, ?)",
            ("rs_mt", "G", "Mito trait"),
        )
        conn.commit()

    with contextlib.closing(sqlite3.connect(data_dir / "pharmgkb.sqlite")) as conn:
        conn.executescript(PHARMGKB_SCHEMA)
        conn.execute(
            "INSERT INTO pharmgkb_annotations "
            "(rsid, genotype, function_class, is_nonfinding) VALUES (?, 'AA', 'normal', 0)",
            ("rs_pgkb_multi",),
        )
        conn.execute(
            "INSERT INTO pharmgkb_annotations "
            "(rsid, genotype, function_class, is_nonfinding) VALUES (?, 'GG', 'normal', 0)",
            ("rs_pgkb_bi",),
        )
        conn.commit()

    with contextlib.closing(sqlite3.connect(data_dir / "snpedia.sqlite")) as conn:
        conn.execute("CREATE TABLE snpedia_genotypes (rsid TEXT NOT NULL, genotype TEXT NOT NULL)")
        conn.execute("INSERT INTO snpedia_genotypes VALUES ('rs_snp_multi', 'A;C')")
        conn.commit()

    with contextlib.closing(sqlite3.connect(data_dir / "rsid_identity.sqlite")) as conn:
        conn.executescript(RSID_IDENTITY_SCHEMA)
        rows = [
            # GWAS loci
            ("rs1051730", "15", 78894339, "G", "A", 78601997, "G", "A", 0),
            ("rs1051730", "15", 78894339, "G", "C", 78601997, "G", "C", 0),
            ("rs10737680", "1", 196679455, "A", "C", 196710325, "A", "C", 0),
            ("rs10737680", "1", 196679455, "A", "T", 196710325, "A", "T", 0),
            # MT excluded (not in gnomAD v4.1 genomes)
            ("rs_mt", "MT", 100, "A", "G", 100, "A", "G", 0),
            # Multi-allelic ClinPGx SNV (included)
            ("rs_pgkb_multi", "1", 5000, "C", "A", 5000, "C", "A", 0),
            ("rs_pgkb_multi", "1", 5000, "C", "T", 5000, "C", "T", 0),
            # Biallelic non-GWAS ClinPGx SNV (excluded)
            ("rs_pgkb_bi", "1", 6000, "C", "T", 6000, "C", "T", 0),
            # Multi-allelic SNPedia SNV (included)
            ("rs_snp_multi", "15", 9000, "G", "A", 9000, "G", "A", 0),
            ("rs_snp_multi", "15", 9000, "G", "T", 9000, "G", "T", 0),
        ]
        conn.executemany("INSERT INTO rsid_identity VALUES (?,?,?,?,?,?,?,?,?)", rows)
        conn.commit()


def test_collect_locus_universe_selects_gwas_and_multiallelic_only(tmp_path: Path) -> None:
    """Universe includes GWAS SNVs + multi-allelic ClinPGx/SNPedia SNVs, excluding biallelic/MT."""
    data_dir = tmp_path / "caches"
    _seed_source_caches(data_dir)
    universe = builder.collect_locus_universe(data_dir)
    assert set(universe) == {"1", "15"}
    assert universe["1"] == {196710325: {"A"}, 5000: {"C"}}
    assert universe["15"] == {78601997: {"G"}, 9000: {"G"}}


def test_af_grpmax_vs_max_group_af_and_site_an_semantics() -> None:
    """AF_grpmax stays outbred; max_group_af includes founder groups and falls back to AF."""
    targets = {78601997: {"G"}, 196710325: {"A"}}
    pos_bytes = {b"78601997", b"196710325"}

    # Founder group AF_ami (0.419780) exceeds outbred AF_grpmax (0.347943).
    line_founder = (
        b"chr15\t78601997\trs1051730\tG\tA\t.\tPASS\t"
        b"AN=151860;AF=0.258047;AF_grpmax=0.347943;AF_ami=0.419780;AF_nfe=0.347943\n"
    )
    af_row, an_row = builder.parse_gnomad_genome_line(line_founder, "15", targets, pos_bytes)
    assert af_row == ("15", 78601997, "G", "A", 0.258047, 0.347943, 0.419780)
    assert an_row == ("15", 78601997, "G", 151860)

    # All group AFs absent -> max_group_af falls back to global AF.
    line_fallback = b"chr15\t78601997\t.\tG\tT\t.\tPASS\tAN=151900;AF=0.00012;AF_grpmax=.\n"
    af_row2, an_row2 = builder.parse_gnomad_genome_line(line_fallback, "15", targets, pos_bytes)
    assert af_row2 == ("15", 78601997, "G", "T", 0.00012, None, 0.00012)
    assert an_row2 == ("15", 78601997, "G", 151900)

    # Insertion sharing single-base REF records site_an only (no non-SNV row in gwas_genome_af).
    line_ins = b"chr15\t78601997\t.\tG\tGA\t.\tPASS\tAN=152000;AF=0.01\n"
    af_ins, an_ins = builder.parse_gnomad_genome_line(line_ins, "15", targets, pos_bytes)
    assert af_ins is None
    assert an_ins == ("15", 78601997, "G", 152000)

    # Deletion with multi-base REF is ignored for both AF and AN.
    line_del = b"chr15\t78601997\t.\tGT\tG\t.\tPASS\tAN=160000;AF=0.01\n"
    assert builder.parse_gnomad_genome_line(line_del, "15", targets, pos_bytes) == (None, None)


def test_https_enforcement_and_direct_argv_curl() -> None:
    """Builder refuses non-HTTPS URLs and enforces --proto =https --proto-redir =https."""
    with pytest.raises(SystemExit, match="Refusing non-HTTPS URL"):
        builder._validate_https_url("http://example.invalid/gnomad.vcf.bgz")
    with pytest.raises(SystemExit, match="Refusing non-HTTPS URL"):
        builder._validate_https_url("ftp://example.invalid/gnomad.vcf.bgz")

    cmd = builder._curl_command("/usr/bin/curl", "https://example.invalid/chr1.vcf.bgz")
    assert cmd[0] == "/usr/bin/curl"
    assert "--proto" in cmd and "=https" in cmd
    assert "--proto-redir" in cmd
    assert cmd[-2:] == ["--", "https://example.invalid/chr1.vcf.bgz"]


def test_build_cache_local_dir_and_keep_work_retry_safety(tmp_path: Path) -> None:
    """Local build writes WITHOUT ROWID tables, gzip+SHA, and clean --keep-work retry."""
    data_dir = tmp_path / "caches"
    _seed_source_caches(data_dir)
    local_dir = tmp_path / "gnomad_local"
    local_dir.mkdir()

    chr1_vcf = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t196710325\trs10737680\tA\tC\t.\tPASS\t"
        "AN=151904;AF=0.439745;AF_grpmax=0.558444;AF_sas=0.558444;AF_ami=0.256044\n"
        "chr1\t196710325\trs10737680\tA\tT\t.\tPASS\t"
        "AN=151852;AF=6.58536e-06;AF_grpmax=0.000193648;AF_eas=0.000193648\n"
        "chr1\t5000\trs_pgkb_multi\tC\tA\t.\tPASS\tAN=150000;AF=0.20;AF_grpmax=0.25\n"
        "chr1\t6000\trs_pgkb_bi\tC\tT\t.\tPASS\tAN=150000;AF=0.50;AF_grpmax=0.50\n"
    )
    chr15_vcf = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr15\t78601997\trs1051730\tG\tA\t.\tPASS\t"
        "AN=151860;AF=0.258047;AF_grpmax=0.347943;AF_ami=0.419780;AF_nfe=0.347943\n"
    )
    with gzip.open(local_dir / "gnomad.genomes.v4.1.sites.chr1.vcf.bgz", "wb") as fh:
        fh.write(chr1_vcf.encode("utf-8"))
    with gzip.open(local_dir / "gnomad.genomes.v4.1.sites.chr15.vcf.bgz", "wb") as fh:
        fh.write(chr15_vcf.encode("utf-8"))

    out_db = tmp_path / "out" / "gwas_genome_af.sqlite"
    out_db.parent.mkdir()
    work_dir = tmp_path / "work"

    af_n, an_n, gz_sha = builder.build_cache(
        data_dir=data_dir,
        output_path=out_db,
        local_dir=local_dir,
        chromosomes=["1", "15"],
        workers=1,
        work_dir=work_dir,
        write_gzip=True,
        keep_work=True,
    )
    assert af_n == 4
    assert an_n == 3
    gz_path = out_db.with_name("gwas_genome_af.sqlite.gz")
    assert gz_path.exists()
    assert gz_sha == hashlib.sha256(gz_path.read_bytes()).hexdigest()
    assert not list(out_db.parent.glob("*.tmp"))

    with contextlib.closing(sqlite3.connect(out_db)) as conn:
        ver = conn.execute(
            "SELECT local_version_tag, record_count FROM database_versions "
            "WHERE name='gwas_genome_af'"
        ).fetchone()
        assert ver == (f"sv:{GWAS_GENOME_AF_SCHEMA_VERSION}", 4)
        # MAX(an) kept across A>C (151904) and A>T (151852).
        an_map = {
            (c, p, r): an
            for c, p, r, an in conn.execute("SELECT chrom, pos, ref, an FROM site_an")
        }
        assert an_map == {
            ("1", 5000, "C"): 150000,
            ("1", 196710325, "A"): 151904,
            ("15", 78601997, "G"): 151860,
        }
        # rs1051730 keeps distinct af_grpmax vs max_group_af; biallelic chr1:6000 excluded.
        row = conn.execute(
            "SELECT af, af_grpmax, max_group_af FROM gwas_genome_af "
            "WHERE chrom='15' AND pos=78601997 AND ref='G' AND alt='A'"
        ).fetchone()
        assert row == (0.258047, 0.347943, 0.419780)
        assert (
            conn.execute("SELECT 1 FROM gwas_genome_af WHERE chrom='1' AND pos=6000").fetchone()
            is None
        )

    # Plant caller-owned files (including an unrelated work.sqlite) in work_dir and re-run
    # with --keep-work: caller files MUST survive untouched and shards reuse via manifest.
    caller_file = work_dir / "caller_notes.txt"
    caller_file.write_text("keep-me", encoding="utf-8")
    caller_db = work_dir / "work.sqlite"
    caller_db.write_bytes(b"caller-owned-db")
    af_n2, an_n2, _ = builder.build_cache(
        data_dir=data_dir,
        output_path=out_db,
        local_dir=local_dir,
        chromosomes=["1", "15"],
        workers=2,
        work_dir=work_dir,
        write_gzip=False,
        keep_work=True,
    )
    assert (af_n2, an_n2) == (4, 3)
    assert caller_file.read_text(encoding="utf-8") == "keep-me"
    assert caller_db.read_bytes() == b"caller-owned-db"

    # Non-keep-work run removes only builder-owned child dir, preserving caller files.
    af_n3, an_n3, gz_sha3 = builder.build_cache(
        data_dir=data_dir,
        output_path=out_db,
        local_dir=local_dir,
        chromosomes=["1", "15"],
        workers=1,
        work_dir=work_dir,
        write_gzip=True,
        keep_work=False,
        downloaded_at="2026-01-01T00:00:00Z",
    )
    assert (af_n3, an_n3) == (4, 3)
    assert caller_file.exists() and caller_db.exists()
    assert not (work_dir / builder._BUILDER_WORK_SUBDIR).exists()

    # Deterministic gzip SHA-256 with identical downloaded_at.
    _, _, gz_sha4 = builder.build_cache(
        data_dir=data_dir,
        output_path=out_db,
        local_dir=local_dir,
        chromosomes=["1", "15"],
        workers=1,
        work_dir=work_dir,
        write_gzip=True,
        keep_work=False,
        downloaded_at="2026-01-01T00:00:00Z",
    )
    assert gz_sha3 == gz_sha4


def test_monotone_max_upsert_unsplit_alt_malformed_af_and_manifest_invalidation(
    tmp_path: Path,
) -> None:
    """Monotone MAX preserves common AFs; unsplit ALTs and malformed group AFs fail closed."""
    from allelix.databases.gwas_genome_af_loader import write_gwas_genome_af_db

    # 1. Duplicate (chrom, pos, ref, alt): PASS 0.35 followed by AC0 0.0 keeps 0.35.
    #    Malformed-group row (0.35, None, None) + duplicate (0.0, None, 0.0) keeps
    #    max_group_af=NULL (never 0.0). Straddling-floor site_an keeps 50,000.
    db = tmp_path / "monotone.sqlite"
    af_n, an_n = write_gwas_genome_af_db(
        [
            ("1", 100, "A", "G", 0.35, 0.45, 0.45),
            ("1", 100, "A", "G", 0.0, None, 0.0),
            ("1", 200, "A", "G", 0.35, None, None),
            ("1", 200, "A", "G", 0.0, None, 0.0),
        ],
        [
            ("1", 100, "A", 49_999),
            ("1", 100, "A", 50_000),
        ],
        db,
        version="test",
        source_url="test://",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    assert (af_n, an_n) == (2, 1)
    with contextlib.closing(sqlite3.connect(db)) as conn:
        assert conn.execute(
            "SELECT af, af_grpmax, max_group_af FROM gwas_genome_af WHERE pos=100"
        ).fetchone() == (0.35, 0.45, 0.45)
        assert conn.execute(
            "SELECT af, af_grpmax, max_group_af FROM gwas_genome_af WHERE pos=200"
        ).fetchone() == (0.35, None, None)
        assert conn.execute("SELECT an FROM site_an WHERE pos=100").fetchone() == (50_000,)

    # 2. Unsplit multi-ALT VCF record fails closed (raises ValueError, publishes no shard).
    targets = {100: {"A"}}
    pos_b = frozenset({b"100"})
    unsplit = b"chr1\t100\t.\tA\tG,T\t.\tPASS\tAF=0.2,0.3;AN=60000\n"
    with pytest.raises(ValueError, match="Unsplit multi-ALT"):
        builder.parse_gnomad_genome_line(unsplit, "1", targets, pos_b)

    unsplit_dir = tmp_path / "unsplit_vcf"
    unsplit_dir.mkdir()
    (unsplit_dir / "gnomad.genomes.v4.1.sites.chr1.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "chr1\t100\t.\tA\tC\t.\tPASS\tAF=0.01;AN=60000\n"
        "chr1\t100\t.\tA\tG,T\t.\tPASS\tAF=0.2,0.3;AN=60000\n",
        encoding="utf-8",
    )
    out_tsv = tmp_path / "chr1_fail.tsv"
    with pytest.raises(ValueError, match="Unsplit multi-ALT"):
        builder.extract_chrom_to_tsv(
            "1", targets, out_tsv, local_dir=unsplit_dir, base_url=builder.GNOMAD_GENOMES_BASE_URL
        )
    assert not out_tsv.exists()
    assert not out_tsv.with_name(f"{out_tsv.name}.tmp").exists()

    # 3. Malformed group AF (AF_fin=1.5) invalidates max_group_af (None) rather than 0.0001.
    bad_group = b"chr1\t100\t.\tA\tG\t.\tPASS\tAF=0.0001;AF_fin=1.5;AN=100000\n"
    af_row, an_row = builder.parse_gnomad_genome_line(bad_group, "1", targets, pos_b)
    assert af_row == ("1", 100, "A", "G", 0.0001, None, None)
    assert an_row == ("1", 100, "A", 100000)

    # 4. --base-url without {chrom} is rejected when local_dir is None.
    with pytest.raises(SystemExit, match=r"\{chrom\}"):
        builder.build_cache(
            data_dir=tmp_path,
            output_path=tmp_path / "x.sqlite",
            local_dir=None,
            base_url="https://example.invalid/static.vcf.bgz",
            chromosomes=["1"],
        )

    # 5. Stale --keep-work shard is rebuilt when source changes OR local VCF is replaced in-place,
    #    and malformed group AF with missing global AF stays NULL across duplicate zero-AF merge.
    data_dir = tmp_path / "data"
    _seed_source_caches(data_dir)
    src1 = tmp_path / "src1"
    src2 = tmp_path / "src2"
    src1.mkdir()
    src2.mkdir()
    vcf1 = src1 / "gnomad.genomes.v4.1.sites.chr1.vcf"
    vcf1.write_text(
        "##fileformat=VCFv4.2\nchr1\t196710325\t.\tA\tC\t.\tPASS\tAF=0.1;AF_grpmax=0.1;AN=60000\n",
        encoding="utf-8",
    )
    (src2 / "gnomad.genomes.v4.1.sites.chr1.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "chr1\t196710325\t.\tA\tC\t.\tPASS\tAF=.;AF_fin=1.5;AN=70000\n"
        "chr1\t196710325\t.\tA\tC\t.\tPASS\tAF=0.0;AF_grpmax=0.0;AN=70000\n",
        encoding="utf-8",
    )
    work = tmp_path / "shared_work"
    out = tmp_path / "rebuilt.sqlite"
    builder.build_cache(
        data_dir=data_dir,
        output_path=out,
        local_dir=src1,
        chromosomes=["1"],
        workers=1,
        work_dir=work,
        keep_work=True,
    )
    # In-place replacement of the SAME local file (different size/content) must invalidate cache.
    vcf1.write_text(
        "##fileformat=VCFv4.2\n"
        "chr1\t196710325\t.\tA\tC\t.\tPASS\tAF=0.654321;AF_grpmax=0.654321;AN=65000\n",
        encoding="utf-8",
    )
    builder.build_cache(
        data_dir=data_dir,
        output_path=out,
        local_dir=src1,
        chromosomes=["1"],
        workers=1,
        work_dir=work,
        keep_work=True,
    )
    with contextlib.closing(sqlite3.connect(out)) as conn:
        assert conn.execute("SELECT af FROM gwas_genome_af WHERE pos=196710325").fetchone() == (
            0.654321,
        )

    # Switching to src2 rebuilds and preserves poisoned max_group_af=NULL over AF=0.0 duplicate.
    builder.build_cache(
        data_dir=data_dir,
        output_path=out,
        local_dir=src2,
        chromosomes=["1"],
        workers=1,
        work_dir=work,
        keep_work=True,
    )
    with contextlib.closing(sqlite3.connect(out)) as conn:
        assert conn.execute(
            "SELECT af, af_grpmax, max_group_af FROM gwas_genome_af WHERE pos=196710325"
        ).fetchone() == (0.0, 0.0, None)
        assert conn.execute("SELECT an FROM site_an WHERE pos=196710325").fetchone() == (70000,)

    # 6. Pre-existing unmarked .gwas_genome_af_build/ directory is refused & preserved untouched.
    unmarked_parent = tmp_path / "unmarked_work"
    unmarked_child = unmarked_parent / builder._BUILDER_WORK_SUBDIR
    unmarked_child.mkdir(parents=True)
    precious = unmarked_child / "precious.txt"
    precious.write_text("do-not-delete", encoding="utf-8")
    with pytest.raises(SystemExit, match="pre-existing non-builder directory"):
        builder.build_cache(
            data_dir=data_dir,
            output_path=out,
            local_dir=src1,
            chromosomes=["1"],
            workers=1,
            work_dir=unmarked_parent,
            keep_work=False,
        )
    assert precious.read_text(encoding="utf-8") == "do-not-delete"


def test_persistent_lock_held_through_cleanup_serializes_waiting_builder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A waiting builder cannot enter until builder A finishes cleanup, and lock inode persists."""
    import threading

    data_dir = tmp_path / "data"
    _seed_source_caches(data_dir)
    src_a = tmp_path / "src_a"
    src_b = tmp_path / "src_b"
    src_a.mkdir()
    src_b.mkdir()
    (src_a / "gnomad.genomes.v4.1.sites.chr1.vcf").write_text(
        "##fileformat=VCFv4.2\nchr1\t196710325\t.\tA\tC\t.\tPASS\tAF=0.2;AF_grpmax=0.2;AN=60000\n",
        encoding="utf-8",
    )
    (src_b / "gnomad.genomes.v4.1.sites.chr1.vcf").write_text(
        "##fileformat=VCFv4.2\nchr1\t196710325\t.\tA\tC\t.\tPASS\tAF=0.8;AF_grpmax=0.8;AN=80000\n",
        encoding="utf-8",
    )

    work = tmp_path / "contended_work"
    out_a = tmp_path / "a.sqlite"
    out_b = tmp_path / "b.sqlite"
    events: list[str] = []
    a_in_cleanup = threading.Event()
    release_a_cleanup = threading.Event()
    orig_cleanup = builder._cleanup_owned_work

    def slow_cleanup(owned_work: Path) -> None:
        if "a_cleanup_start" not in events:
            events.append("a_cleanup_start")
            a_in_cleanup.set()
            release_a_cleanup.wait(timeout=5)
            orig_cleanup(owned_work)
            events.append("a_cleanup_done")
        else:
            events.append("b_cleanup")
            orig_cleanup(owned_work)

    orig_extract = builder.extract_chrom_to_tsv

    def tracked_extract(
        chrom: str, *args: object, **kwargs: object
    ) -> tuple[str, int, int, float]:
        if kwargs.get("local_dir") == src_b:
            events.append("b_extract")
        return orig_extract(chrom, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(builder, "_cleanup_owned_work", slow_cleanup)
    monkeypatch.setattr(builder, "extract_chrom_to_tsv", tracked_extract)

    errors: list[BaseException] = []

    def run_a() -> None:
        try:
            builder.build_cache(
                data_dir=data_dir,
                output_path=out_a,
                local_dir=src_a,
                chromosomes=["1"],
                workers=1,
                work_dir=work,
                keep_work=False,
            )
        except BaseException as exc:
            errors.append(exc)

    def run_b() -> None:
        try:
            builder.build_cache(
                data_dir=data_dir,
                output_path=out_b,
                local_dir=src_b,
                chromosomes=["1"],
                workers=1,
                work_dir=work,
                keep_work=False,
            )
        except BaseException as exc:
            errors.append(exc)

    t_a = threading.Thread(target=run_a)
    t_a.start()
    assert a_in_cleanup.wait(timeout=5)
    lock_file = work / builder._LOCK_FILENAME
    assert lock_file.exists()
    ino_before = lock_file.stat().st_ino

    t_b = threading.Thread(target=run_b)
    t_b.start()
    # Give B a moment to block on the persistent lock while A is still in cleanup.
    import time

    time.sleep(0.1)
    assert "b_extract" not in events
    release_a_cleanup.set()
    t_a.join(timeout=10)
    t_b.join(timeout=10)
    assert not errors
    # Builder B MUST NOT start extracting until A's cleanup has completed.
    assert events.index("a_cleanup_done") < events.index("b_extract")
    # Persistent lock stays outside .gwas_genome_af_build and keeps the exact same inode.
    assert lock_file.exists() and lock_file.stat().st_ino == ino_before
    with contextlib.closing(sqlite3.connect(out_a)) as ca:
        assert ca.execute("SELECT af FROM gwas_genome_af WHERE pos=196710325").fetchone() == (0.2,)
    with contextlib.closing(sqlite3.connect(out_b)) as cb:
        assert cb.execute("SELECT af FROM gwas_genome_af WHERE pos=196710325").fetchone() == (0.8,)

    # Legacy .build.lock inside a verified owned child dir is cleaned up on keep_work=False
    # so a subsequent build in the same work_dir succeeds cleanly.
    legacy_work = tmp_path / "legacy_lock_work"
    legacy_child = legacy_work / builder._BUILDER_WORK_SUBDIR
    legacy_child.mkdir(parents=True)
    (legacy_child / builder._OWNERSHIP_MARKER).write_text(
        "allelix-gwas-genome-af-builder\n", encoding="utf-8"
    )
    (legacy_child / ".build.lock").write_bytes(b"")
    builder.build_cache(
        data_dir=data_dir,
        output_path=out_a,
        local_dir=src_a,
        chromosomes=["1"],
        workers=1,
        work_dir=legacy_work,
        keep_work=False,
    )
    assert not legacy_child.exists()
    builder.build_cache(
        data_dir=data_dir,
        output_path=out_b,
        local_dir=src_b,
        chromosomes=["1"],
        workers=1,
        work_dir=legacy_work,
        keep_work=False,
    )
    assert not legacy_child.exists()
