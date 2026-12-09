# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Shared pytest fixtures."""

from __future__ import annotations

import contextlib
import os
import re
import sqlite3
from pathlib import Path

import pytest

from allelix.annotators.clinvar import clinvar_db_filename, clinvar_record_name
from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
from allelix.databases.gwas_loader import load_gwas_tsv
from allelix.databases.pharmgkb_loader import (
    FUNCTION_CLASS_DECREASED,
    FUNCTION_CLASS_NO_FUNCTION,
    FUNCTION_CLASS_NORMAL,
    load_pharmgkb_tsv,
)
from allelix.databases.rsid_identity_loader import RSID_IDENTITY_DB_FILENAME, write_identity_db
from allelix.databases.schema import CLINVAR_SCHEMA

# Rich fixes a console's width for good when COLUMNS is set as the console is
# created, and the CLI's shared console is created when the CLI is imported.
# pytest-xdist workers start with COLUMNS=80 and LINES=24 (a shell may export
# them too), which pinned that console at 80 columns and broke every test that
# sets its own width. Drop both before any test module imports the CLI, so
# each test gets the width it sets, whatever the caller's environment.
os.environ.pop("COLUMNS", None)
os.environ.pop("LINES", None)

# Synthetic ClinVar cache rows used by clinvar_data_dir and
# all_annotators_data_dir. Before v2.2 this content lived in
# tests/fixtures/mock_clinvar_grch{37,38}.vcf and was parsed by
# iter_clinvar_records. v2.2 removed the VCF loader, so the
# data is encoded directly in Python and inserted into the cache
# via SQLite. The biology is identical to the prior VCFs — every
# test that depends on these records keeps its semantics.
#
# Format: (rsid, chromosome, position, ref, alt, clinical_significance,
#          condition, gene, review_status, allele_id)
_MOCK_CLINVAR_ROWS_GRCH37: tuple[tuple, ...] = (
    (
        "rs1801133",
        "1",
        11856378,
        "G",
        "A",
        "Pathogenic",
        "MTHFR_deficiency",
        "MTHFR",
        "criteria_provided,_single_submitter",
        100001,
    ),
    (
        "rs1801131",
        "1",
        11854476,
        "T",
        "G",
        "Likely_pathogenic",
        "Hyperhomocysteinemia",
        "MTHFR",
        "criteria_provided,_single_submitter",
        100002,
    ),
    (
        "rs1801394",
        "5",
        7870860,
        "A",
        "G",
        "Likely_benign",
        "Folate_metabolism_disorder",
        "MTRR",
        "criteria_provided,_single_submitter",
        100003,
    ),
    (
        "rs4680",
        "22",
        19951271,
        "G",
        "A",
        "Drug_response",
        "Methylphenidate_response",
        "COMT",
        "criteria_provided,_single_submitter",
        100004,
    ),
    (
        "rs1799853",
        "10",
        96702047,
        "C",
        "T",
        "Drug_response",
        "Warfarin_response",
        "CYP2C9",
        "criteria_provided,_single_submitter",
        100005,
    ),
    (
        "rs4149056",
        "12",
        21331549,
        "T",
        "C",
        "Drug_response",
        "Statin-induced_myopathy",
        "SLCO1B1",
        "criteria_provided,_single_submitter",
        100006,
    ),
    (
        "rs80357906",
        "17",
        41209079,
        "G",
        "A",
        "Pathogenic",
        "Hereditary_breast_and_ovarian_cancer_syndrome",
        "BRCA1",
        "criteria_provided,_multiple_submitters,_no_conflicts",
        100007,
    ),
    (
        "rs121918506",
        "17",
        7577538,
        "G",
        "T",
        "Pathogenic",
        "Li-Fraumeni_syndrome",
        "TP53",
        "criteria_provided,_single_submitter",
        100008,
    ),
    (
        "rs999999999",
        "1",
        100,
        "A",
        "T",
        "Benign",
        "Synthetic_test_only",
        "TESTGENE",
        "no_assertion_provided",
        100009,
    ),
    (
        "rs113993960",
        "7",
        117199644,
        "CTT",
        "C",
        "Pathogenic",
        "Cystic_fibrosis",
        "CFTR",
        "criteria_provided,_multiple_submitters,_no_conflicts",
        100010,
    ),
    # ADR-0021 strand-inversion pin: GRCh37 NIPA1 REF=C ALT=G.
    (
        "rs104894490",
        "15",
        23060816,
        "C",
        "G",
        "Pathogenic",
        "Hereditary_spastic_paraplegia_6",
        "NIPA1",
        "criteria_provided,_single_submitter",
        100011,
    ),
    # rs1065852 multi-allelic split (G->A drug_response, G->C benign).
    (
        "rs1065852",
        "22",
        42526694,
        "G",
        "A",
        "Drug_response",
        "Codeine_response",
        "CYP2D6",
        "criteria_provided,_single_submitter",
        100020,
    ),
    (
        "rs1065852",
        "22",
        42526694,
        "G",
        "C",
        "Benign",
        "Synthetic_benign_pair",
        "CYP2D6",
        "criteria_provided,_single_submitter",
        100021,
    ),
    # fixtures: multi-SCV variants needed to pin the read-side
    # behavior. Previously each variant was one row; with the current per-SCV TSV
    # loader each SCV submission gets its own row, so these mirror the
    # real cache shape and exercise the per-SCV semantics fast-tier
    # tests previously couldn't reach (root-cause coverage gap behind
    # earlier fixes).
    #
    # rs999000111 — three identical SCV rows for the same (variant,
    # sig, condition, gene) quadruple. Without the dedup the
    # annotator emitted three identical Annotation objects (the dedup
    # regression — visible in terminal/HTML/JSON). The fix
    # collapses to one Annotation while preserving the strongest
    # review_status and the union of references.
    (
        "rs999000111",
        "1",
        200000,
        "A",
        "T",
        "Pathogenic",
        "Cystic_fibrosis_test",
        "MULTI_SCV_AGREE",
        "criteria_provided,_multiple_submitters,_no_conflicts",
        100030,
    ),
    (
        "rs999000111",
        "1",
        200000,
        "A",
        "T",
        "Pathogenic",
        "Cystic_fibrosis_test",
        "MULTI_SCV_AGREE",
        "criteria_provided,_single_submitter",
        100031,
    ),
    (
        "rs999000111",
        "1",
        200000,
        "A",
        "T",
        "Pathogenic",
        "Cystic_fibrosis_test",
        "MULTI_SCV_AGREE",
        "criteria_provided,_single_submitter",
        100032,
    ),
    # rs999000222 — two SCV rows for the same variant with distinct
    # (significance, condition) pairs. The dedup MUST preserve
    # both rows (this is exactly what the per-SCV loader was built to surface;
    # collapsing them would be a Frankenstein-pair regression).
    (
        "rs999000222",
        "1",
        200100,
        "C",
        "G",
        "Pathogenic",
        "Disease_A_test",
        "MULTI_SCV_CONFLICT",
        "criteria_provided,_single_submitter",
        100040,
    ),
    (
        "rs999000222",
        "1",
        200100,
        "C",
        "G",
        "Likely_benign",
        "Disease_B_test",
        "MULTI_SCV_CONFLICT",
        "criteria_provided,_single_submitter",
        100041,
    ),
    # rs999000333 — sub-floor: the only annotation maps to magnitude
    # 2.0 (Likely_benign), below the 5.0 analyze floor. Before the fix
    # this rsid landed in panel_coverage.found and vanished
    # from every rendered surface — the accounting lie. The
    # fix reroutes it to no_findings.
    (
        "rs999000333",
        "1",
        200200,
        "T",
        "C",
        "Likely_benign",
        "Sub_floor_test",
        "SUB_FLOOR",
        "criteria_provided,_single_submitter",
        100050,
    ),
    # rs999000444: "protective", a real ClinVar term that once fell to
    # the 5.0 default; ADR-0045 scores it 5.0 explicitly.
    (
        "rs999000444",
        "1",
        200300,
        "G",
        "A",
        "protective",
        "Unmapped_clnsig_test",
        "UNMAPPED_CLNSIG",
        "criteria_provided,_single_submitter",
        100060,
    ),
    # rs999000555 — multi-allelic site with two SCV rows that share
    # (significance, condition, gene) but differ ONLY on alt. Pinned
    # because the dedup key MUST include alt or these
    # rows collapse and the surviving annotation mis-attaches its
    # `alt` field downstream — breaking the exact-(rsid, alt) lookup
    # gnomAD / AlphaMissense / CADD use for allele-specific
    # enrichment. Carrier biology: a het user (A/C) at this site
    # carries both alts and should receive two distinct annotations,
    # one per alt — the wrong-allele safety case applied to dedup.
    (
        "rs999000555",
        "1",
        200400,
        "T",
        "A",
        "Pathogenic",
        "Multi_alt_test",
        "MULTI_ALT_DEDUP",
        "criteria_provided,_single_submitter",
        100070,
    ),
    (
        "rs999000555",
        "1",
        200400,
        "T",
        "C",
        "Pathogenic",
        "Multi_alt_test",
        "MULTI_ALT_DEDUP",
        "criteria_provided,_single_submitter",
        100071,
    ),
)

_MOCK_CLINVAR_ROWS_GRCH38: tuple[tuple, ...] = (
    (
        "rs1801133",
        "1",
        11796321,
        "G",
        "A",
        "Pathogenic",
        "MTHFR_deficiency",
        "MTHFR",
        "criteria_provided,_single_submitter",
        100001,
    ),
    (
        "rs1801131",
        "1",
        11794419,
        "T",
        "G",
        "Likely_pathogenic",
        "Hyperhomocysteinemia",
        "MTHFR",
        "criteria_provided,_single_submitter",
        100002,
    ),
    (
        "rs1801394",
        "5",
        7870973,
        "A",
        "G",
        "Likely_benign",
        "Folate_metabolism_disorder",
        "MTRR",
        "criteria_provided,_single_submitter",
        100003,
    ),
    (
        "rs4680",
        "22",
        19963748,
        "G",
        "A",
        "Drug_response",
        "Methylphenidate_response",
        "COMT",
        "criteria_provided,_single_submitter",
        100004,
    ),
    (
        "rs1799853",
        "10",
        94942290,
        "C",
        "T",
        "Drug_response",
        "Warfarin_response",
        "CYP2C9",
        "criteria_provided,_single_submitter",
        100005,
    ),
    (
        "rs4149056",
        "12",
        21178615,
        "T",
        "C",
        "Drug_response",
        "Statin-induced_myopathy",
        "SLCO1B1",
        "criteria_provided,_single_submitter",
        100006,
    ),
    (
        "rs80357906",
        "17",
        43057062,
        "G",
        "A",
        "Pathogenic",
        "Hereditary_breast_and_ovarian_cancer_syndrome",
        "BRCA1",
        "criteria_provided,_multiple_submitters,_no_conflicts",
        100007,
    ),
    (
        "rs121918506",
        "17",
        7674222,
        "G",
        "T",
        "Pathogenic",
        "Li-Fraumeni_syndrome",
        "TP53",
        "criteria_provided,_single_submitter",
        100008,
    ),
    (
        "rs999999999",
        "1",
        100,
        "A",
        "T",
        "Benign",
        "Synthetic_test_only",
        "TESTGENE",
        "no_assertion_provided",
        100009,
    ),
    (
        "rs113993960",
        "7",
        117559590,
        "CTT",
        "C",
        "Pathogenic",
        "Cystic_fibrosis",
        "CFTR",
        "criteria_provided,_multiple_submitters,_no_conflicts",
        100010,
    ),
    # ADR-0021 strand-inversion pin: GRCh38 NIPA1 REF=G ALT=A.
    (
        "rs104894490",
        "15",
        22812251,
        "G",
        "A",
        "Pathogenic",
        "Hereditary_spastic_paraplegia_6",
        "NIPA1",
        "criteria_provided,_single_submitter",
        100011,
    ),
    # rs1065852 multi-allelic split.
    (
        "rs1065852",
        "22",
        42130692,
        "G",
        "A",
        "Drug_response",
        "Codeine_response",
        "CYP2D6",
        "criteria_provided,_single_submitter",
        100020,
    ),
    (
        "rs1065852",
        "22",
        42130692,
        "G",
        "C",
        "Benign",
        "Synthetic_benign_pair",
        "CYP2D6",
        "criteria_provided,_single_submitter",
        100021,
    ),
    # fixtures (mirror of GRCh37 set above — see those rows
    # for the rationale per variant). Same synthetic chr1 coordinates
    # for cross-build symmetry; the per-SCV semantics being pinned
    # are build-independent.
    (
        "rs999000111",
        "1",
        200000,
        "A",
        "T",
        "Pathogenic",
        "Cystic_fibrosis_test",
        "MULTI_SCV_AGREE",
        "criteria_provided,_multiple_submitters,_no_conflicts",
        100030,
    ),
    (
        "rs999000111",
        "1",
        200000,
        "A",
        "T",
        "Pathogenic",
        "Cystic_fibrosis_test",
        "MULTI_SCV_AGREE",
        "criteria_provided,_single_submitter",
        100031,
    ),
    (
        "rs999000111",
        "1",
        200000,
        "A",
        "T",
        "Pathogenic",
        "Cystic_fibrosis_test",
        "MULTI_SCV_AGREE",
        "criteria_provided,_single_submitter",
        100032,
    ),
    (
        "rs999000222",
        "1",
        200100,
        "C",
        "G",
        "Pathogenic",
        "Disease_A_test",
        "MULTI_SCV_CONFLICT",
        "criteria_provided,_single_submitter",
        100040,
    ),
    (
        "rs999000222",
        "1",
        200100,
        "C",
        "G",
        "Likely_benign",
        "Disease_B_test",
        "MULTI_SCV_CONFLICT",
        "criteria_provided,_single_submitter",
        100041,
    ),
    (
        "rs999000333",
        "1",
        200200,
        "T",
        "C",
        "Likely_benign",
        "Sub_floor_test",
        "SUB_FLOOR",
        "criteria_provided,_single_submitter",
        100050,
    ),
    (
        "rs999000444",
        "1",
        200300,
        "G",
        "A",
        "protective",
        "Unmapped_clnsig_test",
        "UNMAPPED_CLNSIG",
        "criteria_provided,_single_submitter",
        100060,
    ),
    (
        "rs999000555",
        "1",
        200400,
        "T",
        "A",
        "Pathogenic",
        "Multi_alt_test",
        "MULTI_ALT_DEDUP",
        "criteria_provided,_single_submitter",
        100070,
    ),
    (
        "rs999000555",
        "1",
        200400,
        "T",
        "C",
        "Pathogenic",
        "Multi_alt_test",
        "MULTI_ALT_DEDUP",
        "criteria_provided,_single_submitter",
        100071,
    ),
)


def pytest_report_header() -> str:
    # Query plans depend on the SQLite library, so every log names it.
    return f"sqlite: {sqlite3.sqlite_version}"


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    # A ``bundle`` test needs the real bundle and fails without it, so it
    # runs only when ``-m`` names the marker (the release gate's
    # ``-m bundle``); a plain ``pytest`` or ``-m slow`` deselects it.
    if re.search(r"\bbundle\b", config.getoption("markexpr") or ""):
        return
    deselected = [item for item in items if item.get_closest_marker("bundle")]
    if deselected:
        config.hook.pytest_deselected(items=deselected)
        items[:] = [item for item in items if not item.get_closest_marker("bundle")]


def _build_synthetic_clinvar_cache(
    db_path: Path,
    build: str,
    *,
    source_url: str = "test://mock",
    remote_signal: str | None = None,
) -> None:
    """Build a per-build ClinVar SQLite cache from the synthetic rows above.

    v2.2 removed load_clinvar_vcf; this helper replaces it for
    tests that just need a populated cache. The rows are identical to
    what the prior mock_clinvar_grch{37,38}.vcf fixtures parsed into.
    Stamps the current CLINVAR_INTERPRETER_VERSION so the annotator's
    is_ready() check passes without invoking stamp_existing_clinvar_cache.
    """
    if db_path.exists():
        db_path.unlink()
    rows = _MOCK_CLINVAR_ROWS_GRCH37 if build == "GRCh37" else _MOCK_CLINVAR_ROWS_GRCH38
    record_name = clinvar_record_name(build)
    with contextlib.closing(sqlite3.connect(db_path)) as conn:
        conn.executescript(CLINVAR_SCHEMA)
        conn.executemany(
            "INSERT INTO clinvar_variants (rsid, chromosome, position, ref, "
            "alt, clinical_significance, condition, gene, review_status, "
            "allele_id) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            rows,
        )
        conn.execute(
            "INSERT INTO database_versions (name, source_url, version, "
            "downloaded_at, record_count, remote_signal, local_version_tag) "
            "VALUES (?, ?, '20260101', '2026-06-08', ?, ?, ?)",
            (
                record_name,
                source_url,
                len(rows),
                remote_signal,
                f"iv:{CLINVAR_INTERPRETER_VERSION}",
            ),
        )
        conn.commit()


@pytest.fixture
def build_synthetic_clinvar_cache():
    """Provide the synthetic ClinVar cache builder to tests outside conftest.

    v2.2 replaced the VCF loader with a TSV loader; production
    tests that previously called `load_clinvar_vcf(...)` against a VCF
    to pre-populate a cache for unit tests now request this fixture and
    call it as `build_synthetic_clinvar_cache(db_path, build)`. Same
    biology (13 ClinVar rows per build), same per-build dispatch,
    no VCF parsing path involved.
    """
    return _build_synthetic_clinvar_cache


@pytest.fixture
def require_readonly_filesystem(tmp_path: Path) -> None:
    """Skip unless a read-only folder really refuses a write here.

    For tests that rely on chmod being enforced. Root and some file systems
    (WSL drives, network shares) let the write through; that is decided by
    trying it, never by the user ID. Permission denied means the test runs;
    any other error is raised. The probe folder is made writable again and
    removed before the test runs or is skipped.
    """
    probe = tmp_path / ".readonly-probe"
    probe.mkdir()
    target = probe / "write-probe"
    probe.chmod(0o500)
    try:
        with open(target, "w") as stream:
            stream.write("probe")
    except PermissionError:
        writable = False
    else:
        writable = True
    finally:
        probe.chmod(0o700)
        target.unlink(missing_ok=True)
        probe.rmdir()
    if writable:
        pytest.skip("a read-only folder accepts writes here (root or no permission checks)")


@pytest.fixture
def require_unreadable_files(tmp_path: Path) -> None:
    """Skip unless a file without read permission really refuses a read here.

    The sibling of ``require_readonly_filesystem`` for tests that rely on a
    chmod-unreadable file: a refused write is no evidence that a read is
    refused. Root and some file systems read the file anyway; that is
    decided by trying it, never by the user ID. Permission denied means the
    test runs; any other error is raised. The probe file is made readable
    again and removed before the test runs or is skipped.
    """
    target = tmp_path / ".unreadable-probe"
    target.write_bytes(b"probe")
    target.chmod(0)
    try:
        with open(target, "rb") as stream:
            stream.read(1)
    except PermissionError:
        readable = False
    else:
        readable = True
    finally:
        target.chmod(0o600)
        target.unlink(missing_ok=True)
    if readable:
        pytest.skip(
            "a file without read permission can be read here (root or no permission checks)"
        )


@pytest.fixture(autouse=True)
def _bypass_loader_row_floors(monkeypatch):
    """Production loaders enforce a row-count floor against truncated
    downloads (``GWAS_MIN_ROWS``, ``PHARMGKB_MIN_ROWS``). Mock fixtures only
    have a handful of rows, so every test that runs an annotator ``setup()``
    or auto-reingest path against mock data would trip the floor. Patch both
    constants to 0 across the test suite. Loader-level tests that need to
    exercise the floor explicitly pass ``min_rows=`` themselves (see
    ``tests/databases/test_*_loader.py::TestMinRowsFloor``).
    """
    from allelix.annotators import gwas as gwas_module
    from allelix.annotators import pharmgkb as pharmgkb_module

    monkeypatch.setattr(gwas_module, "GWAS_MIN_ROWS", 0)
    monkeypatch.setattr(pharmgkb_module, "PHARMGKB_MIN_ROWS", 0)


@pytest.fixture(autouse=True)
def _isolate_gwas_companion_pin(
    request: pytest.FixtureRequest,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Keep offline unit tests insulated from the published gwas_genome_af HF pin.

    When ``GWAS_GENOME_AF_CACHE_URL`` and ``GWAS_GENOME_AF_EXPECTED_SHA256``
    are populated for release, primary-GWAS and ``db update`` tests that stub
    only the GWAS catalog download would otherwise trigger companion downloads
    or live HuggingFace requests. Tests inspecting the real pins opt out via
    ``@pytest.mark.use_real_gwas_companion_pin``, and companion download tests
    patch the module constants explicitly via ``monkeypatch``.
    """
    if request.node.get_closest_marker("use_real_gwas_companion_pin"):
        return
    from allelix.databases import gwas_genome_af_loader

    monkeypatch.setattr(gwas_genome_af_loader, "GWAS_GENOME_AF_CACHE_URL", "")
    monkeypatch.setattr(gwas_genome_af_loader, "GWAS_GENOME_AF_EXPECTED_SHA256", "")


FIXTURES_DIR = Path(__file__).parent / "fixtures"

# ADR-0020: the structured per-allele function lookup the ClinPGx filter
# joins against. In production it's fetched from CPIC's API at db-update
# time; in tests we inject a deterministic dict so the filter is
# self-contained and offline. Entries here mirror real CPIC classifications
# for the rsids the MHG fixture carries, plus a few synthetic rsids that
# exercise the non-finding suppression path end-to-end.
MOCK_CPIC_LOOKUP: dict[tuple[str, str], str] = {
    # MTHFR C677T — both bases classified so the GG row stores as non-finding
    # and AG/AA emit. (CPIC doesn't actually publish MTHFR; this is a test
    # fixture choice — not a claim about real CPIC coverage.)
    ("rs1801133", "G"): FUNCTION_CLASS_NORMAL,
    ("rs1801133", "A"): FUNCTION_CLASS_DECREASED,
    # COMT (synthetic — see above note).
    ("rs4680", "G"): FUNCTION_CLASS_NORMAL,
    ("rs4680", "A"): FUNCTION_CLASS_DECREASED,
    # CYP2C9*2 (rs1799853).
    ("rs1799853", "C"): FUNCTION_CLASS_NORMAL,
    ("rs1799853", "T"): FUNCTION_CLASS_DECREASED,
    # SLCO1B1*5 (rs4149056).
    ("rs4149056", "T"): FUNCTION_CLASS_NORMAL,
    ("rs4149056", "C"): FUNCTION_CLASS_DECREASED,
    # PA-008 synthetic: G reference, A decreased. GG → non-finding.
    ("rs900000010", "G"): FUNCTION_CLASS_NORMAL,
    ("rs900000010", "A"): FUNCTION_CLASS_DECREASED,
    # Pins for the three v0.7.0/v0.8.0 production leakers (matches real CPIC).
    ("rs1800559", "C"): FUNCTION_CLASS_NORMAL,
    ("rs1800559", "T"): FUNCTION_CLASS_DECREASED,
    ("rs116855232", "C"): FUNCTION_CLASS_NORMAL,
    ("rs116855232", "T"): FUNCTION_CLASS_NO_FUNCTION,
    # DPYD rs1801265: CPIC assigns Normal function to BOTH alleles.
    # Regression pin: GG must be suppressed by the CPIC is_nonfinding flag
    # even when the user is not homozygous-reference per ClinVar.
    ("rs1801265", "G"): FUNCTION_CLASS_NORMAL,
    ("rs1801265", "A"): FUNCTION_CLASS_NORMAL,
}


@pytest.fixture
def mock_mhg_path() -> Path:
    """Path to the committed synthetic MyHappyGenes fixture (clean GRCh38).

    Generate it with `python tests/generate_mock_data.py` if missing.
    """
    path = FIXTURES_DIR / "mock_myhappygenes.txt"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}. Run: python tests/generate_mock_data.py")
    return path


@pytest.fixture
def mock_23andme_path() -> Path:
    """Path to the committed synthetic 23andMe fixture."""
    path = FIXTURES_DIR / "mock_23andme.txt"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_23andme_v5_is_generated_path() -> Path:
    """Path to the June 2026 v5 'is generated' banner-variant fixture.

    Pins the second canonical first-line banner variant 23andMe ships in
    newer v5 exports. Same body as ``mock_23andme.txt``; only the first
    line differs (``This data file is generated by 23andMe.``). Used to
    pin regression coverage on the banner-variant tolerance in the parser.
    """
    path = FIXTURES_DIR / "mock_23andme_v5_is_generated.txt"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_23andme_v5_preamble_path() -> Path:
    """Path to the v5 fixture with the file_id / signature / timestamp preamble.

    Current v5 exports open with four comment lines (``file_id``,
    ``signature``, ``timestamp``, a bare ``#``) and carry the banner on
    line 5. Placeholder values; same body as
    ``mock_23andme_v5_is_generated.txt``.
    """
    path = FIXTURES_DIR / "mock_23andme_v5_preamble.txt"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_ancestrydna_path() -> Path:
    """Path to the committed synthetic AncestryDNA fixture."""
    path = FIXTURES_DIR / "mock_ancestrydna.txt"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_ftdna_path() -> Path:
    """Path to the committed synthetic FTDNA fixture."""
    path = FIXTURES_DIR / "mock_ftdna.csv"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_ftdna_illumina_path() -> Path:
    """Path to the committed synthetic FTDNA Illumina raw fixture."""
    path = FIXTURES_DIR / "mock_ftdna_illumina.txt"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_ftdna_famfinder_path() -> Path:
    """Path to the committed synthetic FTDNA FamFinder fixture."""
    path = FIXTURES_DIR / "mock_ftdna_famfinder.txt"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_myheritage_path() -> Path:
    """Path to the committed synthetic MyHeritage fixture."""
    path = FIXTURES_DIR / "mock_myheritage.csv"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_livingdna_path() -> Path:
    """Path to the committed synthetic Living DNA fixture."""
    path = FIXTURES_DIR / "mock_livingdna.csv"
    if not path.exists():
        pytest.fail(f"Mock fixture missing: {path}")
    return path


@pytest.fixture
def mock_mhg_grch37_path() -> Path:
    """ADR-0021 fixture: clean GRCh37 positions, GRCh37 header."""
    path = FIXTURES_DIR / "mock_myhappygenes_grch37.txt"
    if not path.exists():
        pytest.fail(
            f"GRCh37 mock fixture missing: {path}. Run: "
            "`python tests/generate_mock_data.py --build grch37 "
            "--output tests/fixtures/mock_myhappygenes_grch37.txt`"
        )
    return path


@pytest.fixture
def mock_mhg_mislabeled_path() -> Path:
    """ADR-0021 fixture: GRCh38 positions, header claims GRCh37 (real MHG bug)."""
    path = FIXTURES_DIR / "mock_myhappygenes_mislabeled.txt"
    if not path.exists():
        pytest.fail(
            f"Mislabeled mock fixture missing: {path}. Run: "
            "`python tests/generate_mock_data.py --build grch38 --header-build grch37 "
            "--output tests/fixtures/mock_myhappygenes_mislabeled.txt`"
        )
    return path


@pytest.fixture
def clinvar_data_dir(tmp_path: Path) -> Path:
    """Build a fresh data dir with populated per-build ClinVar caches.

    ADR-0021 + ADR-0015: GRCh37 and GRCh38 caches built from the
    synthetic row tables at the top of this module. NIPA1 (rs104894490)
    has REF=C ALT=G on GRCh37 and REF=G ALT=A on GRCh38 — tests that
    exercise the strand-inverted regression case observe DIFFERENT
    results across caches.
    """
    for build in ("GRCh37", "GRCh38"):
        _build_synthetic_clinvar_cache(
            tmp_path / clinvar_db_filename(build),
            build,
            source_url=f"test://mock-{build}",
        )
    return tmp_path


@pytest.fixture
def mock_pharmgkb_dir() -> Path:
    """Path to the synthetic ClinPGx clinical-annotations directory."""
    path = FIXTURES_DIR / "mock_pharmgkb"
    if not path.exists():
        pytest.fail(
            f"Mock ClinPGx fixture missing: {path}. Run: python tests/generate_pharmgkb_fixture.py"
        )
    return path


@pytest.fixture
def mock_cpic_lookup() -> dict[tuple[str, str], str]:
    """Synthetic CPIC per-allele function lookup for tests (ADR-0020)."""
    return dict(MOCK_CPIC_LOOKUP)


@pytest.fixture
def pharmgkb_data_dir(tmp_path: Path, mock_pharmgkb_dir: Path) -> Path:
    """Build a fresh data dir with a populated ClinPGx SQLite cache."""
    db_path = tmp_path / "pharmgkb.sqlite"
    load_pharmgkb_tsv(
        mock_pharmgkb_dir,
        db_path,
        source_url="test://mock-pharmgkb",
        allele_function_lookup=dict(MOCK_CPIC_LOOKUP),
    )
    return tmp_path


@pytest.fixture
def mock_gnomad_gz() -> Path:
    """Path to the gzipped mock gnomAD SQLite fixture."""
    path = FIXTURES_DIR / "mock_gnomad.sqlite.gz"
    if not path.exists():
        pytest.fail(
            f"Mock gnomAD fixture missing: {path}. Run: python tests/generate_mock_data.py"
        )
    return path


@pytest.fixture
def mock_gwas_tsv() -> Path:
    """Path to the synthetic GWAS Catalog associations TSV."""
    path = FIXTURES_DIR / "mock_gwas_catalog.tsv"
    if not path.exists():
        pytest.fail(f"Mock GWAS Catalog fixture missing: {path}.")
    return path


@pytest.fixture
def gwas_data_dir(tmp_path: Path, mock_gwas_tsv: Path) -> Path:
    """Build a fresh data dir with a populated GWAS Catalog SQLite cache."""
    db_path = tmp_path / "gwas.sqlite"
    load_gwas_tsv(mock_gwas_tsv, db_path, source_url="test://mock-gwas")
    return tmp_path


# Synthetic identity rows for the mock GWAS rsIDs at the mock chips' loci:
# (rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38, palindromic). GWAS
# and SNPedia read source alleles against them.
MOCK_IDENTITY_ROWS: tuple[tuple[str, str, int, str, str, int, str, str, int], ...] = (
    ("rs1801133", "1", 11856378, "G", "A", 11796321, "G", "A", 0),
    ("rs4680", "22", 19951271, "G", "A", 19963748, "G", "A", 0),
    ("rs1799853", "10", 96702047, "C", "T", 94942290, "C", "T", 0),
    ("rs80357906", "17", 41209079, "G", "A", 43057062, "G", "A", 0),
    ("rs4149056", "12", 21331549, "T", "C", 21178615, "T", "C", 0),
    ("rs121918506", "17", 7577538, "G", "T", 7674222, "G", "T", 0),
)


def write_mock_identity(data_dir: Path) -> None:
    """Write the synthetic rsID identity cache into ``data_dir``."""
    write_identity_db(
        MOCK_IDENTITY_ROWS,
        data_dir / RSID_IDENTITY_DB_FILENAME,
        version="dbSNP test",
        source_url="test://identity",
        downloaded_at="2026-10-10T00:00:00Z",
    )


@pytest.fixture
def all_annotators_data_dir(
    tmp_path: Path,
    mock_pharmgkb_dir: Path,
    mock_gwas_tsv: Path,
) -> Path:
    """Build a fresh data dir with all annotators ready (ClinVar + ClinPGx + GWAS).

    Per-build ClinVar caches built from the synthetic row tables (ADR-0021),
    and the rsID identity rows GWAS reads its risk alleles against.
    """
    write_mock_identity(tmp_path)
    for build in ("GRCh37", "GRCh38"):
        _build_synthetic_clinvar_cache(
            tmp_path / clinvar_db_filename(build),
            build,
            source_url=f"test://mock-{build}",
        )
    load_pharmgkb_tsv(
        mock_pharmgkb_dir,
        tmp_path / "pharmgkb.sqlite",
        source_url="test://mock-pharmgkb",
        allele_function_lookup=dict(MOCK_CPIC_LOOKUP),
    )
    load_gwas_tsv(
        mock_gwas_tsv,
        tmp_path / "gwas.sqlite",
        source_url="test://mock-gwas",
    )
    return tmp_path


@pytest.fixture
def cm_stack():
    """Per-test ``contextlib.ExitStack`` for context-managed resources.

    Tests that construct ``Annotator`` instances (or any other context-manager
    resource) should register them with this stack instead of binding the
    instance to a bare local. The stack ``__exit__`` fires at test teardown
    and propagates ``__exit__`` to each registered resource, guaranteeing
    deterministic cleanup. The pattern:

        def test_x(self, cm_stack, clinvar_data_dir):
            clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
            gnomad  = cm_stack.enter_context(GnomadAnnotator(clinvar_data_dir))
            result = run_analysis(...)

    Why this exists: the pipeline's own
    ``ExitStack`` closes annotators it receives, but the test still holds the
    closed-instance reference. When ``Annotator.__del__`` is the safety net,
    GC of the test-local reference fires ``__del__`` → ``close()`` again
    (idempotent), no warning. With ``__del__`` removed, GC of the closed
    instance fires sqlite3's own ``Connection`` GC finalizer, which surfaces
    a ``ResourceWarning`` during the next test's startup that pytest's
    ``error::PytestUnraisableExceptionWarning`` filter converts to a hard
    failure. Wrapping construction in this stack puts cleanup back under
    deterministic, ``__del__``-independent control.
    """
    with contextlib.ExitStack() as stack:
        yield stack
