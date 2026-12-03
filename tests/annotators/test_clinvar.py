# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for the ClinVar annotator."""

from __future__ import annotations

import contextlib
import sqlite3
from typing import TYPE_CHECKING

import pytest

from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_db_filename, clinvar_record_name
from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
from allelix.models import Variant

if TYPE_CHECKING:
    from pathlib import Path


@pytest.fixture
def annotator(clinvar_data_dir: Path):
    """Yield an annotator and ensure its SQLite connection is closed.

    Without explicit teardown, _connection() opens a sqlite3.Connection
    that's only reaped by GC. Yield + close() pins the contract every test
    relies on.
    """
    ann = ClinVarAnnotator(clinvar_data_dir)
    try:
        yield ann
    finally:
        ann.close()


@pytest.fixture
def annotator_with_benign(clinvar_data_dir: Path):
    """Annotator that includes benign/likely_benign annotations."""
    ann = ClinVarAnnotator(clinvar_data_dir, include_benign=True)
    try:
        yield ann
    finally:
        ann.close()


class TestSetupAndStatus:
    def test_unconfigured_is_not_ready(self, tmp_path: Path):
        ann = ClinVarAnnotator(tmp_path)
        assert ann.is_ready() is False
        assert ann.version() is None

    def test_configured_is_ready(self, annotator: ClinVarAnnotator):
        assert annotator.is_ready() is True
        assert annotator.version() is not None


class TestSignalGuard:
    def test_setup_aborts_when_signal_fetch_fails(self, tmp_path: Path, monkeypatch):
        """setup() raises RuntimeError when remote signal is None.

        Since v2.2 the signal is fetched once from submission_summary.md5
        (not per-build), so the patch target is the single static method.
        """
        ann = ClinVarAnnotator(tmp_path)
        monkeypatch.setattr(
            ClinVarAnnotator, "_fetch_remote_signal_for_tsv", staticmethod(lambda: None)
        )
        with pytest.raises(RuntimeError, match="checksum for submission_summary is unavailable"):
            ann.setup()


class TestTsvSetupWiring:
    """ClinVarAnnotator.setup() drives the per-SCV TSV loader (v2.2)."""

    def _stub_downloads_and_loader(self, tmp_path: Path, monkeypatch):
        """Wire a complete fake setup path:

        - signal returns a deterministic hex md5
        - downloads create empty staging files (so the cleanup path runs)
        - load_clinvar_tsv writes a tiny synthetic cache so the per-build
          metadata + downstream assertions can verify the cache landed
        - verify_file_hash is a no-op (the staging files aren't real md5s)
        """
        from allelix.annotators import clinvar as clinvar_module
        from allelix.databases import manager as manager_mod

        monkeypatch.setattr(
            ClinVarAnnotator,
            "_fetch_remote_signal_for_tsv",
            staticmethod(lambda: "md5:" + "a" * 32),
        )
        monkeypatch.setattr(clinvar_module, "verify_file_hash", lambda *_a, **_kw: None)
        monkeypatch.setattr(clinvar_module, "fetch_remote_text", lambda *_a, **_kw: "a" * 32)

        # Fake download: just create the destination file empty.
        def _fake_download(url, dest):
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(b"")

        monkeypatch.setattr(clinvar_module, "download", _fake_download)

        # Fake load_clinvar_tsv: write a minimal cache with one row stamped
        # at the current interpreter version. Captures the build it was
        # called with so tests can verify per-build dispatch.
        load_calls: list[str] = []

        def _fake_loader(
            vs_path,
            ss_path,
            db_path,
            build,
            *,
            source_url="",
            remote_signal=None,
            record_name="clinvar",
            **_kw,
        ):
            from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
            from allelix.databases.schema import CLINVAR_SCHEMA

            load_calls.append(build)
            if db_path.exists():
                db_path.unlink()
            with contextlib.closing(sqlite3.connect(db_path)) as conn:
                conn.executescript(CLINVAR_SCHEMA)
                conn.execute(
                    "INSERT INTO clinvar_variants (rsid, chromosome, position, "
                    "ref, alt, clinical_significance, condition, gene, "
                    "review_status, allele_id) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    ("rs999", "1", 100, "G", "A", "Pathogenic", "Test cond", "TEST", "", 1),
                )
                if remote_signal:
                    conn.execute(
                        "INSERT INTO database_versions "
                        "(name, source_url, version, downloaded_at, record_count, "
                        "remote_signal, local_version_tag) "
                        "VALUES (?, ?, '20260101', '2026-06-17', 1, ?, ?)",
                        (
                            record_name,
                            source_url,
                            remote_signal,
                            f"iv:{CLINVAR_INTERPRETER_VERSION}",
                        ),
                    )
                conn.commit()

        monkeypatch.setattr(clinvar_module, "load_clinvar_tsv", _fake_loader)
        # Patch the manager module symbol too — the annotator imports it
        # via _manager_module to honor patches on the TSV URL constants
        # in tests, but load_clinvar_tsv is bound at import time on the
        # clinvar module above. Belt-and-suspenders.
        monkeypatch.setattr(manager_mod, "load_clinvar_tsv", _fake_loader)
        return load_calls

    def test_setup_dispatches_to_both_builds_from_one_download(self, tmp_path: Path, monkeypatch):
        """The TSV loader's key win: one TSV pair → both build caches."""
        load_calls = self._stub_downloads_and_loader(tmp_path, monkeypatch)
        ann = ClinVarAnnotator(tmp_path)
        try:
            ann.setup()
            # The loader was called once per managed build, against the
            # SAME TSV pair (we don't get a second download leg).
            assert sorted(load_calls) == ["GRCh37", "GRCh38"]
            # Both per-build cache files exist.
            assert (tmp_path / "clinvar.GRCh37.sqlite").exists()
            assert (tmp_path / "clinvar.GRCh38.sqlite").exists()
        finally:
            ann.close()

    def test_setup_cleans_up_staged_tsvs(self, tmp_path: Path, monkeypatch):
        """Both downloaded TSV files are deleted after a successful setup."""
        self._stub_downloads_and_loader(tmp_path, monkeypatch)
        ann = ClinVarAnnotator(tmp_path)
        try:
            ann.setup()
            assert not (tmp_path / "variant_summary.txt.gz").exists()
            assert not (tmp_path / "submission_summary.txt.gz").exists()
        finally:
            ann.close()

    def test_setup_single_build_only_loads_that_build(self, tmp_path: Path, monkeypatch):
        """Restricting to one build via the constructor still downloads
        once but only ingests the target. Used by `--build grch37/grch38`."""
        load_calls = self._stub_downloads_and_loader(tmp_path, monkeypatch)
        ann = ClinVarAnnotator(tmp_path, builds=("GRCh38",))
        try:
            ann.setup()
            assert load_calls == ["GRCh38"]
            assert not (tmp_path / "clinvar.GRCh37.sqlite").exists()
            assert (tmp_path / "clinvar.GRCh38.sqlite").exists()
        finally:
            ann.close()

    def test_setup_stamps_database_versions_per_build(self, tmp_path: Path, monkeypatch):
        """Candidate metadata uses the final per-build name before installation."""
        self._stub_downloads_and_loader(tmp_path, monkeypatch)
        ann = ClinVarAnnotator(tmp_path, builds=("GRCh38",))
        try:
            ann.setup()
            with contextlib.closing(sqlite3.connect(tmp_path / "clinvar.GRCh38.sqlite")) as conn:
                names = {row[0] for row in conn.execute("SELECT name FROM database_versions")}
            assert "clinvar.GRCh38" in names
            assert "clinvar" not in names  # final candidate name
        finally:
            ann.close()

    def test_interpreter_version_current(self):
        """v2.2 bumped CLINVAR_INTERPRETER_VERSION 2 → 3 so iv:2
        VCF-era caches auto-reingest. A follow-up fix in the same release
        bumped iv:3 → iv:4 because the per-SCV TSV loader was
        landing placeholder CLNSIG values ("-", "not specified",
        etc.) in the cache; without the bump, existing iv:3 caches
        stayed poisoned across the fix. 2.4.2 bumped iv:4 -> iv:5: the
        loader classifies records by their HGVS name, so a REF == ALT row
        means the build's reference carries the variant allele. 2.5 bumped
        iv:5 -> iv:6 (flagged submissions, gene placeholders), then
        iv:6 -> iv:7 (aggregate classification, submitter split, outranked
        rows; an iv:6 cache lacks the columns), then iv:7 -> iv:8
        (variants without an rsID; an iv:7 cache lacks those rows), then
        iv:8 -> iv:9 (normal-allele records written REF == ALT are kept,
        with a ``normal_allele`` column). 2.5.1's build-time integrity
        checks change nothing stored, so they keep iv:9. 2.7 bumps iv:9 -> iv:10:
        every placement of a VariationID on a build is kept, including both
        X and Y placements of a pseudo-autosomal variant. 2.8 bumps
        iv:10 -> iv:11: every row stores ClinVar's aggregate review status
        beside its own (an iv:10 cache lacks the column). Every cache-content
        change requires an interpreter-version bump; runtime changes do not.

        Pin the current value here so a future content-altering
        loader change is forced to revisit this assertion (and the
        version bump that goes with it) rather than silently inherit
        whatever number is in the constant."""
        from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION

        assert CLINVAR_INTERPRETER_VERSION == 11

    @pytest.mark.parametrize("stale_iv", ["iv:2", "iv:3", "iv:4", "iv:5", "iv:6", "iv:7", "iv:8"])
    def test_stale_cache_is_not_ready(self, tmp_path: Path, stale_iv: str):
        """Any iv-tag older than CLINVAR_INTERPRETER_VERSION must fail
        is_ready() so db update triggers a reingest.

        - ``iv:2`` is the pre-v2.2 VCF-era cache.
        - ``iv:3`` is the broken-loader cache from before the
          placeholder-CLNSIG fix; bumping to iv:4 was the whole point
          of forcing existing caches to rebuild against the fixed
          loader.
        """
        from allelix.annotators.clinvar import clinvar_db_filename
        from allelix.databases import schema as schema_mod

        db_path = tmp_path / clinvar_db_filename("GRCh37")
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.executescript(schema_mod.CLINVAR_SCHEMA)
            conn.execute(
                "INSERT INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, "
                "remote_signal, local_version_tag) "
                "VALUES ('clinvar.GRCh37', 'test', '20260101', '2026-06-17', 1, "
                "'md5:old', ?)",
                (stale_iv,),
            )
            conn.commit()

        ann = ClinVarAnnotator(tmp_path, builds=("GRCh37",))
        try:
            assert ann.is_ready() is False
        finally:
            ann.close()


class TestInterpreterVersionStamp:
    """CLINVAR_INTERPRETER_VERSION stamp in cache's local_version_tag."""

    def test_is_ready_accepts_matching_iv_stamp(self, annotator: ClinVarAnnotator):
        """Freshly loaded cache has the current iv stamp — is_ready returns True."""
        assert annotator.is_ready() is True

    def test_is_ready_rejects_null_tag_without_baked_marker(
        self, tmp_path: Path, build_synthetic_clinvar_cache
    ):
        """Safety fix: NULL local_version_tag with no `|iv:N` marker
        in remote_signal is an unknown-version legacy cache. is_ready()
        returns False so db update reingests, instead of silent-promoting
        the cache to the current interpreter version across what may be a
        data-format boundary."""
        build = "GRCh37"
        db_path = tmp_path / clinvar_db_filename(build)
        build_synthetic_clinvar_cache(db_path, build)
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "UPDATE database_versions SET remote_signal = 'md5:abc', "
                "local_version_tag = NULL WHERE name = ?",
                (clinvar_record_name(build),),
            )
            conn.commit()
        ann = ClinVarAnnotator(tmp_path, builds=(build,))
        try:
            assert ann.is_ready() is False
            # Tag must stay NULL — no silent promotion.
            with contextlib.closing(sqlite3.connect(db_path)) as conn:
                tag = conn.execute(
                    "SELECT local_version_tag FROM database_versions WHERE name = ?",
                    (clinvar_record_name(build),),
                ).fetchone()[0]
            assert tag is None
        finally:
            ann.close()

    def test_prepare_cache_self_heals_null_tag_with_baked_current_marker(
        self, tmp_path: Path, build_synthetic_clinvar_cache
    ):
        """The preserved benefit: a legacy cache that DID stamp its
        interpreter version into remote_signal as `|iv:CURRENT` still
        self-heals without a redownload. NULL tag + matching baked
        marker means we have positive version evidence. The heal runs in
        the update step, not in is_ready() (ADR-0048)."""
        build = "GRCh37"
        db_path = tmp_path / clinvar_db_filename(build)
        build_synthetic_clinvar_cache(db_path, build)
        baked_signal = f"md5:abc|iv:{CLINVAR_INTERPRETER_VERSION}"
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "UPDATE database_versions SET remote_signal = ?, "
                "local_version_tag = NULL WHERE name = ?",
                (baked_signal, clinvar_record_name(build)),
            )
            conn.commit()
        ann = ClinVarAnnotator(tmp_path, builds=(build,))
        try:
            assert ann.is_ready() is False
            assert ann.prepare_cache() is True
            assert ann.is_ready() is True
            with contextlib.closing(sqlite3.connect(db_path)) as conn:
                row = conn.execute(
                    "SELECT local_version_tag, remote_signal "
                    "FROM database_versions WHERE name = ?",
                    (clinvar_record_name(build),),
                ).fetchone()
            assert row[0] == f"iv:{CLINVAR_INTERPRETER_VERSION}"
            assert row[1] == "md5:abc"  # |iv: marker scrubbed
        finally:
            ann.close()

    def test_is_ready_rejects_old_iv_stamp(self, tmp_path: Path, build_synthetic_clinvar_cache):
        """Cache stamped with an older iv version is rejected."""
        build = "GRCh37"
        db_path = tmp_path / clinvar_db_filename(build)
        build_synthetic_clinvar_cache(db_path, build)
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            conn.execute(
                "UPDATE database_versions SET local_version_tag = 'iv:0' WHERE name = ?",
                (clinvar_record_name(build),),
            )
            conn.commit()
        ann = ClinVarAnnotator(tmp_path, builds=(build,))
        assert ann.is_ready() is False


class TestGenotypeMatching:
    """ADR-0007: ClinVar entries trigger only when the user carries ALT."""

    def test_heterozygous_carrier_triggers(self, annotator: ClinVarAnnotator):
        # mock ClinVar: rs1801133, REF=G, ALT=A, Pathogenic
        v = Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38")
        results = annotator.annotate(v)
        assert len(results) == 1
        a = results[0]
        assert a.significance == "clinvar_pathogenic"
        assert a.attribution == "ClinVar"
        assert a.source == "clinvar"
        assert a.category == "clinical"
        assert a.gene == "MTHFR"
        # ADR-0023: genotype_match shows the user's diploid (sorted), not
        # the matched ALT base. G/A → "AG".
        assert a.genotype_match == "AG"
        assert a.magnitude == 9.0

    def test_homozygous_alt_triggers(self, annotator: ClinVarAnnotator):
        # mock ClinVar: rs4680, REF=G, ALT=A, Drug_response
        v = Variant("rs4680", "22", 19963748, "A", "A", build="GRCh38")
        results = annotator.annotate(v)
        assert len(results) == 1
        assert results[0].significance == "clinvar_drug_response"
        assert results[0].magnitude == 6.5

    def test_homozygous_reference_does_not_trigger(self, annotator: ClinVarAnnotator):
        # mock ClinVar: rs121918506, REF=G, ALT=T, Pathogenic; mock has G/G
        v = Variant("rs121918506", "17", 7577538, "G", "G")
        assert annotator.annotate(v) == []

    def test_no_call_does_not_trigger(self, annotator: ClinVarAnnotator):
        v = Variant("rs1801133", "1", 11796321, "-", "-", build="GRCh38")
        assert annotator.annotate(v) == []

    def test_asymmetric_no_call_does_not_trigger(self, annotator: ClinVarAnnotator):
        """One good allele + one no-call must short-circuit before lookup.

        Catches mutations like `if variant.is_no_call` → `if variant.allele1 == "-"`
        that pass the both-no-call test but leak through here.
        """
        v_left = Variant("rs1801133", "1", 11796321, "-", "A", build="GRCh38")
        v_right = Variant("rs1801133", "1", 11796321, "A", "-", build="GRCh38")
        assert annotator.annotate(v_left) == []
        assert annotator.annotate(v_right) == []

    def test_unknown_rsid_does_not_trigger(self, annotator: ClinVarAnnotator):
        # rs999000111 was the old sentinel here; fixtures
        # claimed it for the multi-SCV-agreement variant. Pick a rsid
        # we're certain isn't in the fixture set.
        v = Variant("rs888888888", "1", 1000, "A", "T")
        assert annotator.annotate(v) == []


class TestStrandAwareCarrierMatch:
    """A REF that is the complement of ClinVar's is not the same variant.

    A VCF is forward strand by specification, and an array call's REF comes
    from the identity table at the same forward locus as ClinVar's REF, so a
    coding-strand reading never reaches ClinVar with a complemented REF from
    a correct file. One that does is mis-coordinated input: it is not
    matched, and a VCF record is counted as a REF mismatch.
    """

    def test_hom_ref_both_strands_no_annotation(self, annotator: ClinVarAnnotator):
        """rs1801133 (mock REF=G ALT=A Pathogenic). Hom-ref on either strand
        must produce zero annotations (user doesn't carry ALT).

        Mirrors the reference test case for strand-aware matching (rs5742904 forward C/C
        and coding G/G both producing zero annotations) using the fixture
        rsid we ship.
        """
        forward = Variant("rs1801133", "1", 11796321, "G", "G", ref="G", build="GRCh38")
        coding = Variant("rs1801133", "1", 11796321, "C", "C", ref="C", build="GRCh38")
        assert annotator.annotate(forward) == []
        assert annotator.annotate(coding) == []

    def test_complemented_ref_does_not_match(self, annotator: ClinVarAnnotator):
        """rs1801133 het carrier: forward G/A matches; the coding-strand
        reading C/T with REF C does not, and as a VCF record it is counted.
        """
        forward = Variant("rs1801133", "1", 11796321, "G", "A", ref="G", build="GRCh38")
        coding = Variant("rs1801133", "1", 11796321, "C", "T", ref="C", build="GRCh38")
        assert len(annotator.annotate(forward)) == 1
        assert annotator.annotate(coding) == []
        assert annotator.run_counts()["ref_mismatches"] == 0
        vcf_record = Variant(
            "rs1801133", "1", 11796321, "C", "T", ref="C", build="GRCh38", ref_from_input=True
        )
        assert annotator.annotate(vcf_record) == []
        assert annotator.run_counts()["ref_mismatches"] == 1

    def test_variant_ref_disagreement_abstains(self, annotator: ClinVarAnnotator):
        """Variant.ref disagreement (neither matches source ref nor its
        complement) → no strand-flip fires. Preserves the v2.0.1
        wrong-allele invariant.
        """
        # User claims variant.ref=A; ClinVar's row has ref=G. A is not G,
        # not complement(G)=C. variant.ref is inconsistent → abstain.
        v = Variant("rs1801133", "1", 11796321, "T", "T", ref="A", build="GRCh38")
        results = annotator.annotate(v)
        # Direct check: A not in {T, T}; the strand-flip path is blocked
        # because variant.ref doesn't fit the forward/reverse pair.
        assert results == []


class TestAttribution:
    """ADR-0003: Significance and attribution must be source-prefixed."""

    def test_all_annotations_attribute_to_clinvar(self, annotator: ClinVarAnnotator):
        v = Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38")
        results = annotator.annotate(v)
        for a in results:
            assert a.attribution == "ClinVar"
            assert a.significance.startswith("clinvar_")
            assert a.category == "clinical"

    def test_description_attributes_to_clinvar(self, annotator: ClinVarAnnotator):
        v = Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38")
        results = annotator.annotate(v)
        assert results[0].description.startswith("ClinVar classifies")

    def test_review_status_populated(self, annotator: ClinVarAnnotator):
        """CLNREVSTAT is surfaced on the Annotation."""
        v = Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38")
        results = annotator.annotate(v)
        assert len(results) >= 1
        assert results[0].review_status == "criteria_provided,_single_submitter"


class TestRegistryMetadata:
    def test_class_attributes(self):
        assert ClinVarAnnotator.name == "clinvar"
        assert ClinVarAnnotator.display_name == "ClinVar"
        assert ClinVarAnnotator.attribution == "ClinVar"
        assert ClinVarAnnotator.requires_download is True


class TestIndelMatching:
    """ClinVar contains pathogenic indels (e.g., CFTR ΔF508). Must match."""

    def test_indel_carrier_triggers(self, annotator: ClinVarAnnotator):
        # mock ClinVar: rs113993960 REF=CTT ALT=C, Pathogenic CFTR
        v = Variant("rs113993960", "7", 117199644, "CTT", "C")
        results = annotator.annotate(v)
        assert len(results) == 1
        assert results[0].gene == "CFTR"
        # ADR-0023: indel diploid passes through as `"CTT/C"` to keep
        # multi-base alleles readable rather than concatenating them.
        assert results[0].genotype_match == "CTT/C"
        assert results[0].significance == "clinvar_pathogenic"

    def test_indel_homozygous_reference_does_not_trigger(self, annotator: ClinVarAnnotator):
        v = Variant("rs113993960", "7", 117199644, "CTT", "CTT")
        assert annotator.annotate(v) == []


class TestIndelAnchorProtection:
    """ADR-0011: indel rows must NOT fire on single-base array readouts.

    ClinVar encodes indels with anchor-base notation (REF=CTT ALT=C). Array
    parsers report single bases at probe positions. Pre-v0.4.2 the carrier
    rule's `alt in {allele1, allele2}` matched ClinVar's single-character
    anchor against an array's single-character readout, producing categorical
    false-positive "Pathogenic" calls in cancer-predisposition genes for
    users who carried only the wild-type sequence.
    """

    def test_array_single_base_does_not_fire_on_indel_row(self, annotator: ClinVarAnnotator):
        # mock fixture: rs113993960 REF=CTT ALT=C Pathogenic CFTR.
        # Array reads a single C at the probe position; the user does NOT
        # carry the deletion. Pre-v0.4.2 incorrectly fired.
        v = Variant("rs113993960", "7", 117199644, "C", "C")
        assert annotator.annotate(v) == []

    def test_indel_calling_parser_still_fires(self, annotator: ClinVarAnnotator):
        # A multi-base genotype like CTT/C indicates a parser that actually
        # calls indels (future VCF parser). Indel matching must still work.
        v = Variant("rs113993960", "7", 117199644, "CTT", "C")
        results = annotator.annotate(v)
        assert len(results) == 1
        assert results[0].significance == "clinvar_pathogenic"

    def test_homozygous_alt_indel_still_fires_for_multibase_parser(
        self, annotator: ClinVarAnnotator
    ):
        # Hypothetical homozygous deletion. The user's genotype carries the
        # multi-base form on at least one side, so the indel filter doesn't
        # short-circuit; the carrier rule still applies.
        v = Variant("rs113993960", "7", 117199644, "C", "CTT")
        results = annotator.annotate(v)
        assert len(results) == 1


class TestMultiAllelicMatching:
    """Multi-allelic ClinVar rows must match per-ALT, not as the joined string."""

    def test_carrier_of_pathogenic_alt_triggers(self, annotator: ClinVarAnnotator):
        # mock ClinVar: rs1065852 ALT=A,C with CLNSIG=Drug_response|Benign.
        # MHG fixture has G/A — carries A only.
        v = Variant("rs1065852", "22", 42526694, "G", "A")
        results = annotator.annotate(v)
        # Should match exactly the A-allele record (Drug_response), not the C one.
        sigs = {r.significance for r in results}
        assert "clinvar_drug_response" in sigs
        assert "clinvar_benign" not in sigs

    def test_carrier_of_benign_alt_only(self, annotator_with_benign: ClinVarAnnotator):
        # User carries G/C — only the C-allele record should fire (Benign).
        v = Variant("rs1065852", "22", 42526694, "G", "C")
        results = annotator_with_benign.annotate(v)
        sigs = {r.significance for r in results}
        assert "clinvar_benign" in sigs
        assert "clinvar_drug_response" not in sigs


class TestRemoteSignal:
    """Freshness signal: ClinVar uses the .md5 sidecar file (ADR-0012)."""

    def test_fetch_returns_md5_prefixed_signal(self, annotator: ClinVarAnnotator, monkeypatch):
        """The signal is a single md5 from submission_summary.md5
        (build-agnostic — the per-SCV TSV pair serves both builds from one
        download)."""
        from allelix.annotators import clinvar as clinvar_module

        valid_md5 = "abcdef0123456789abcdef0123456789"  # 32 hex digits
        monkeypatch.setattr(
            clinvar_module,
            "fetch_remote_text",
            lambda url, **_kw: f"{valid_md5}  submission_summary.txt.gz\n",
        )
        assert annotator.fetch_remote_signal() == f"md5:{valid_md5}"

    def test_fetch_returns_none_on_network_error(self, annotator: ClinVarAnnotator, monkeypatch):
        from allelix.annotators import clinvar as clinvar_module

        monkeypatch.setattr(clinvar_module, "fetch_remote_text", lambda url, **_kw: None)
        assert annotator.fetch_remote_signal() is None

    def test_fetch_returns_none_on_empty_md5_body(self, annotator: ClinVarAnnotator, monkeypatch):
        from allelix.annotators import clinvar as clinvar_module

        monkeypatch.setattr(clinvar_module, "fetch_remote_text", lambda url, **_kw: "   \n")
        assert annotator.fetch_remote_signal() is None

    def test_fetch_returns_none_on_html_error_page(self, annotator: ClinVarAnnotator, monkeypatch):
        """A CDN 503 returning HTML must not be accepted as a hash.

        Before the fix the first whitespace-separated token of the body
        was treated as the md5, so ``<!DOCTYPE`` would become the
        "signal" and propagate to ``verify_file_hash``, which would then
        delete the freshly downloaded VCF on the resulting mismatch.
        """
        from allelix.annotators import clinvar as clinvar_module

        html = (
            "<!DOCTYPE html>\n<html><head><title>503 Service "
            "Unavailable</title></head><body>...</body></html>\n"
        )
        monkeypatch.setattr(clinvar_module, "fetch_remote_text", lambda url, **_kw: html)
        assert annotator.fetch_remote_signal() is None

    def test_fetch_returns_none_on_short_hex(self, annotator: ClinVarAnnotator, monkeypatch):
        """Tokens that are hex but the wrong length are rejected."""
        from allelix.annotators import clinvar as clinvar_module

        monkeypatch.setattr(
            clinvar_module,
            "fetch_remote_text",
            lambda url, **_kw: "abcdef01  clinvar.vcf.gz\n",  # only 8 hex chars
        )
        assert annotator.fetch_remote_signal() is None

    def test_fetch_returns_none_on_non_hex_token(self, annotator: ClinVarAnnotator, monkeypatch):
        """32-char-long but non-hex tokens are rejected."""
        from allelix.annotators import clinvar as clinvar_module

        monkeypatch.setattr(
            clinvar_module,
            "fetch_remote_text",
            lambda url, **_kw: "zzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz  clinvar.vcf.gz\n",
        )
        assert annotator.fetch_remote_signal() is None

    def test_cached_returns_none_for_unconfigured(self, tmp_path: Path):
        ann = ClinVarAnnotator(tmp_path)
        assert ann.cached_remote_signal() is None

    def test_cached_returns_none_for_v041_cache(self, annotator: ClinVarAnnotator):
        """v0.4.1 caches were populated without a remote_signal column."""
        # The clinvar_data_dir fixture stamps a cache via
        # build_synthetic_clinvar_cache without passing remote_signal, so
        # the column exists (new schema) but the value is NULL —
        # cached_remote_signal should return None.
        assert annotator.cached_remote_signal() is None

    def test_cached_round_trip_after_setup(self, tmp_path: Path, build_synthetic_clinvar_cache):
        """The cached signal is the single TSV md5, not a per-build composite.

        Builds share the same source TSVs and therefore stamp the same
        remote_signal. cached_remote_signal() returns the shared value.
        """
        build_synthetic_clinvar_cache(
            tmp_path / clinvar_db_filename("GRCh37"),
            "GRCh37",
            remote_signal="md5:deadbeef",
        )
        ann = ClinVarAnnotator(tmp_path, builds=("GRCh37",))
        try:
            assert ann.cached_remote_signal() == "md5:deadbeef"
        finally:
            ann.close()


class TestConstructorValidation:
    def test_unsupported_build_raises(self, tmp_path: Path):
        with pytest.raises(ValueError, match="Unsupported"):
            ClinVarAnnotator(tmp_path, builds=("GRCh99",))


class TestCloseable:
    """ClinVarAnnotator must release its SQLite connections deterministically."""

    def test_close_releases_connection(self, annotator: ClinVarAnnotator):
        # Touch the connection
        annotator.annotate(Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38"))
        assert annotator._conns, "expected at least one open per-build connection"
        annotator.close()
        assert annotator._conns == {}

    def test_close_is_idempotent(self, annotator: ClinVarAnnotator):
        annotator.close()
        annotator.close()  # must not raise

    def test_context_manager_closes_on_exit(self, clinvar_data_dir: Path):
        ann = ClinVarAnnotator(clinvar_data_dir)
        with ann as bound:
            assert bound is ann
            ann.annotate(Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38"))
            assert ann._conns
        assert ann._conns == {}


class TestBatchAnnotateParity:
    """batch_annotate(vs) must return identical results to flatmap(annotate, vs).

    Pins the contract from base.py: a chunked SQL override must produce
    the same annotations in the same order as the per-variant path.
    """

    def test_parity_mixed_carriers_and_non_carriers(self, annotator: ClinVarAnnotator):
        variants = [
            Variant(
                "rs1801133", "1", 11796321, "G", "A", build="GRCh38"
            ),  # carrier (het, pathogenic)
            Variant("rs4680", "22", 19963748, "A", "A", build="GRCh38"),  # carrier (homo alt)
            Variant("rs121918506", "17", 7577538, "G", "G"),  # homo ref, no trigger
            Variant("rs999000111", "1", 1000, "A", "T"),  # unknown rsid
            Variant("rs1801133", "1", 11796321, "-", "-", build="GRCh38"),  # no-call
        ]
        per_variant = [a for v in variants for a in annotator.annotate(v)]
        batched = list(annotator.batch_annotate(variants))
        assert per_variant == batched

    def test_parity_empty_input(self, annotator: ClinVarAnnotator):
        assert list(annotator.batch_annotate([])) == []

    def test_parity_all_no_calls(self, annotator: ClinVarAnnotator):
        variants = [
            Variant("rs1801133", "1", 11796321, "-", "-", build="GRCh38"),
            Variant("rs4680", "22", 19963748, "-", "-", build="GRCh38"),
        ]
        per_variant = [a for v in variants for a in annotator.annotate(v)]
        batched = list(annotator.batch_annotate(variants))
        assert per_variant == batched == []

    def test_parity_duplicate_rsids(self, annotator: ClinVarAnnotator):
        """Same rsid appearing twice in input yields the right per-occurrence results."""
        variants = [
            Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38"),
            Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38"),
            Variant(
                "rs1801133", "1", 11796321, "G", "G", build="GRCh38"
            ),  # different genotype, no trigger
        ]
        per_variant = [a for v in variants for a in annotator.annotate(v)]
        batched = list(annotator.batch_annotate(variants))
        assert per_variant == batched

    def test_parity_mixed_builds(self, annotator: ClinVarAnnotator):
        """Mixed GRCh37 + GRCh38 variants in one batch hit their respective caches.

        ClinVar holds one SQLite cache per build (ADR-0021). The batch
        path groups variants by build internally so each group queries
        its dedicated connection.
        """
        variants = [
            Variant("rs1801133", "1", 11856378, "G", "A", build="GRCh37"),
            Variant("rs4680", "22", 19951271, "A", "A", build="GRCh37"),
            Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38"),
            Variant("rs4680", "22", 19963748, "A", "A", build="GRCh38"),
        ]
        per_variant = [a for v in variants for a in annotator.annotate(v)]
        batched = list(annotator.batch_annotate(variants))
        assert per_variant == batched
        assert sorted(a.rsid for a in batched) == [
            "rs1801133",
            "rs1801133",
            "rs4680",
            "rs4680",
        ]

    def test_chunk_boundary_500_and_501_resolve(self, annotator: ClinVarAnnotator):
        """Position chunking at the _BATCH_CHUNK boundary stays correct.

        bulk_resolve_rsids chunks positions per chromosome at 500/query.
        500 → one query; 501 → two. Both must surface the real matches.
        """
        # 498 filler positions that won't match + 2 real
        boundary_500 = [
            Variant("", "1", 50_000_000 + i, "A", "T", ref="A") for i in range(498)
        ] + [
            Variant("", "1", 11856378, "G", "A", ref="G"),
            Variant("", "22", 19951271, "G", "A", ref="G"),
        ]
        assert len(boundary_500) == 500
        resolved_500 = annotator.bulk_resolve_rsids(boundary_500)
        # Two real positions resolve; chr22 above lives in a separate per-chrom
        # query so chunk arithmetic on chr1 alone is what's being exercised.
        assert ("1", 11856378, "G", "A") in resolved_500
        assert ("22", 19951271, "G", "A") in resolved_500

        boundary_501 = [*boundary_500, Variant("", "1", 50_000_999, "C", "G", ref="C")]
        assert len(boundary_501) == 501
        resolved_501 = annotator.bulk_resolve_rsids(boundary_501)
        assert ("1", 11856378, "G", "A") in resolved_501
        assert ("22", 19951271, "G", "A") in resolved_501

    def test_chunk_boundary_500_and_501(self, annotator: ClinVarAnnotator):
        """SQL chunking at the _BATCH_CHUNK boundary (500 rsIDs) is correct.

        500 rsIDs → one SQL query; 501 → two. Both must yield the same
        result set as the per-variant path. Pins the chunking arithmetic
        and ensures the second-chunk path isn't broken.
        """
        # Most are filler rsIDs that won't match; a couple of real ones
        # carry the actual annotations.
        boundary_variants_500 = [
            Variant(f"rs90{i:07d}", "1", 1000 + i, "A", "T") for i in range(498)
        ] + [
            Variant("rs1801133", "1", 11796321, "G", "A", build="GRCh38"),
            Variant("rs4680", "22", 19963748, "A", "A", build="GRCh38"),
        ]
        assert len(boundary_variants_500) == 500
        boundary_variants_501 = [
            *boundary_variants_500,
            Variant("rs121918506", "17", 7577538, "G", "G"),
        ]
        assert len(boundary_variants_501) == 501

        per_variant_500 = [a for v in boundary_variants_500 for a in annotator.annotate(v)]
        batched_500 = list(annotator.batch_annotate(boundary_variants_500))
        assert per_variant_500 == batched_500

        per_variant_501 = [a for v in boundary_variants_501 for a in annotator.annotate(v)]
        batched_501 = list(annotator.batch_annotate(boundary_variants_501))
        assert per_variant_501 == batched_501


class TestBulkResolveRsids:
    """Resolves rsIDs by (chrom, pos) for VCFs from callers that emit ID=..

    Variant callers like GATK HaplotypeCaller and DeepVariant write `.` to the
    ID column. The annotation pipeline is rsID-keyed, so without resolution
    every rsID-keyed annotator returns zero hits on these files. This class
    pins the resolver's contract: position lookup, carrier-allele match,
    in-place rsid mutation, multi-build dispatch.
    """

    def test_single_variant_resolves(self, annotator: ClinVarAnnotator):
        """rsID-less variant at a known ClinVar position gets its rsid stamped."""
        v = Variant("", "1", 11856378, "G", "A", build="GRCh37", ref="G")
        resolved = annotator.bulk_resolve_rsids([v])
        assert resolved == {("1", 11856378, "G", "A"): "rs1801133"}
        assert v.rsid == "rs1801133"

    def test_unknown_position_unchanged(self, annotator: ClinVarAnnotator):
        """Position not in ClinVar leaves the variant's rsid empty."""
        v = Variant("", "1", 99_999_999, "A", "T", build="GRCh37", ref="A")
        resolved = annotator.bulk_resolve_rsids([v])
        assert resolved == {}
        assert v.rsid == ""

    def test_no_call_skipped(self, annotator: ClinVarAnnotator):
        """No-call variants don't participate in resolution."""
        v = Variant("", "1", 11856378, "-", "-", build="GRCh37", ref="G")
        resolved = annotator.bulk_resolve_rsids([v])
        assert resolved == {}
        assert v.rsid == ""

    def test_empty_input(self, annotator: ClinVarAnnotator):
        """Empty input → empty dict, no SQL queries fired."""
        assert annotator.bulk_resolve_rsids([]) == {}

    def test_carrier_allele_must_match_clinvar_alt(self, annotator: ClinVarAnnotator):
        """Variant at the right position but carrying the wrong ALT doesn't resolve.

        ClinVar at 1:11856378 has REF=G, ALT=A. A user carrying G/C at that
        position is not the same variant and must NOT pick up rs1801133.
        """
        v = Variant("", "1", 11856378, "G", "C", build="GRCh37", ref="G")
        resolved = annotator.bulk_resolve_rsids([v])
        assert resolved == {}
        assert v.rsid == ""

    def test_multi_allelic_disambiguation(self, annotator: ClinVarAnnotator):
        """Multi-allelic positions resolve to the row matching the carrier allele.

        Mock ClinVar at 22:42526694 has two ALT alleles: A (drug response, rs1065852
        from the synthetic row) and C (benign). A user carrying G/A must pick
        the A-row, not the C-row. Both rows share rsid in the synthetic data,
        so the test asserts on the (ref, alt) key shape.
        """
        v = Variant("", "22", 42526694, "G", "A", build="GRCh37", ref="G")
        resolved = annotator.bulk_resolve_rsids([v])
        assert ("22", 42526694, "G", "A") in resolved
        assert v.rsid != ""

    def test_multi_build_dispatch(self, annotator: ClinVarAnnotator):
        """Each variant queries its own build's cache (ADR-0021).

        GRCh37 and GRCh38 caches hold the same variants at different
        coordinates (lift-over). Resolution must dispatch by build so each
        position lookup hits the right cache.
        """
        variants = [
            # GRCh37 coordinates for rs1801133 and rs4680
            Variant("", "1", 11856378, "G", "A", build="GRCh37", ref="G"),
            # GRCh38 coordinates for the same two rsIDs (lifted over)
            Variant("", "1", 11796321, "G", "A", build="GRCh38", ref="G"),
            Variant("", "22", 19963748, "G", "A", build="GRCh38", ref="G"),
        ]
        resolved = annotator.bulk_resolve_rsids(variants)
        assert variants[0].rsid == "rs1801133"
        assert variants[1].rsid == "rs1801133"
        assert variants[2].rsid == "rs4680"
        assert ("1", 11856378, "G", "A") in resolved
        assert ("1", 11796321, "G", "A") in resolved
        assert ("22", 19963748, "G", "A") in resolved

    def test_empty_chromosome_skipped(self, annotator: ClinVarAnnotator):
        """Variants with empty chrom or non-positive position are skipped."""
        variants = [
            Variant("", "", 11856378, "G", "A", build="GRCh37", ref="G"),
            Variant("", "1", 0, "G", "A", build="GRCh37", ref="G"),
        ]
        resolved = annotator.bulk_resolve_rsids(variants)
        assert resolved == {}
        assert variants[0].rsid == ""
        assert variants[1].rsid == ""

    def test_rsidless_call_annotated_before_and_after_resolution(
        self, annotator: ClinVarAnnotator
    ):
        """ClinVar annotates an rsID-less call by locus; resolution stamps the rsID.

        Resolution still matters for the rsID-keyed annotators (ClinPGx,
        GWAS, SNPedia) and for panel / high-value matching; ClinVar itself
        no longer depends on it.
        """
        v = Variant("", "1", 11856378, "G", "A", build="GRCh37", ref="G")
        # ClinVar selects rows by locus, so the rsID-less call
        # is annotated even before resolution, under the row's rsID.
        before = list(annotator.batch_annotate([v]))
        assert before
        assert all(a.rsid == "rs1801133" for a in before)
        annotator.bulk_resolve_rsids([v])
        assert v.rsid == "rs1801133"
        after = list(annotator.batch_annotate([v]))
        assert after == before

    def test_position_index_self_heals_existing_caches(self, annotator: ClinVarAnnotator):
        """First `_connection()` call creates idx_clinvar_position if missing.

        Older caches predate this index. The lazy CREATE INDEX IF NOT EXISTS
        in `_connection()` migrates them on first use without a full rebuild.
        """
        # Force connection open + index creation
        annotator._connection("GRCh37")
        conn = annotator._conns["GRCh37"]
        cursor = conn.execute(
            "SELECT name FROM sqlite_master WHERE type='index' AND name='idx_clinvar_position'"
        )
        assert cursor.fetchone() is not None

    def test_multi_allelic_resolution_is_deterministic(self, tmp_path):
        """Multi-allelic positions with different rsIDs resolve deterministically.

        In production ClinVar data rsID is typically shared across ALTs at
        a position, but the resolver's output must not depend on SQLite's
        physical row order. Sort by (ref, alt, rsid) before carrier match.
        """
        # Build a synthetic single-build ClinVar with two co-located indel
        # rows sharing an ALT but differing in REF anchor length — the
        # exact shape that the ALT-only resolver mis-routed before the
        # subset fix.
        from allelix.databases.schema import CLINVAR_SCHEMA

        db_path = tmp_path / clinvar_db_filename("GRCh37")
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            for stmt in CLINVAR_SCHEMA.split(";"):
                if stmt.strip():
                    conn.execute(stmt)
            # Two anchor-base deletions at the same position. With ALT-only
            # matching, both rows would match a user carrying ALT=C; sort
            # picks the wrong one. The subset check requires REF and ALT
            # to both be consistent with the user's diploid call.
            conn.executemany(
                "INSERT INTO clinvar_variants (rsid, chromosome, position, ref, alt, "
                "clinical_significance, condition, gene, review_status, allele_id) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                [
                    ("rs_DEL_A", "1", 5000, "CA", "C", "Benign", "X", "X", "ok", 1),
                    ("rs_DEL_AG", "1", 5000, "CAG", "C", "Pathogenic", "X", "X", "ok", 1),
                ],
            )
            conn.execute(
                "INSERT INTO database_versions (name, source_url, version, "
                "downloaded_at, record_count, local_version_tag) "
                "VALUES (?, ?, ?, ?, ?, ?)",
                (
                    "clinvar.GRCh37",
                    "test://mock",
                    "test",
                    "2026-01-01",
                    2,
                    f"iv:{CLINVAR_INTERPRETER_VERSION}",
                ),
            )
            conn.commit()

        ann = ClinVarAnnotator(tmp_path, builds=("GRCh37",))
        try:
            # User carries the longer deletion as 0/1 het: VCF REF=CAG,
            # ALT=C, GT=0/1 → parser yields allele1="CAG", allele2="C".
            # The correct rsid is rs_DEL_AG (Pathogenic), NOT rs_DEL_A
            # (Benign) — even though rs_DEL_A sorts first lexicographically
            # and shares the ALT "C".
            v = Variant("", "1", 5000, "CAG", "C", build="GRCh37", ref="CAG")
            ann.bulk_resolve_rsids([v])
            assert v.rsid == "rs_DEL_AG", (
                f"expected rs_DEL_AG (REF=CAG matches user), got {v.rsid!r}"
            )

            # Re-run with a fresh open to confirm idempotence and that the
            # REF-aware match doesn't depend on SQLite row order.
            ann.close()
            v2 = Variant("", "1", 5000, "CAG", "C", build="GRCh37", ref="CAG")
            ann.bulk_resolve_rsids([v2])
            assert v2.rsid == "rs_DEL_AG"
        finally:
            ann.close()

    def test_indel_anchor_homalt_abstains_when_ambiguous(self, tmp_path):
        """Hom-alt at a shared-anchor position abstains rather than coin-flip.

        Pairs the het-anchor test above. For a hom-alt user (allele1 ==
        allele2), the Variant model loses which REF the user carried —
        the subset check passes for ALL co-located rows because their REF
        is allowed to be anything when ``{ALT} ⊆ {REF, ALT}``. Without
        Variant.ref to break the tie, the resolver MUST abstain rather
        than pick by sort order. ``len(matches) > 1`` → no rsid stamped,
        variant flows through without rsID-keyed annotations. A future
        Variant.ref field (v2.1+) would close this residual.
        """
        from allelix.databases.schema import CLINVAR_SCHEMA

        db_path = tmp_path / clinvar_db_filename("GRCh37")
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            for stmt in CLINVAR_SCHEMA.split(";"):
                if stmt.strip():
                    conn.execute(stmt)
            conn.executemany(
                "INSERT INTO clinvar_variants (rsid, chromosome, position, ref, alt, "
                "clinical_significance, condition, gene, review_status, allele_id) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                [
                    ("rs_DEL_A", "1", 6000, "CA", "C", "Benign", "X", "X", "ok", 1),
                    ("rs_DEL_AG", "1", 6000, "CAG", "C", "Pathogenic", "X", "X", "ok", 1),
                ],
            )
            conn.execute(
                "INSERT INTO database_versions (name, source_url, version, "
                "downloaded_at, record_count, local_version_tag) "
                "VALUES (?, ?, ?, ?, ?, ?)",
                (
                    "clinvar.GRCh37",
                    "test://mock",
                    "test",
                    "2026-01-01",
                    2,
                    f"iv:{CLINVAR_INTERPRETER_VERSION}",
                ),
            )
            conn.commit()

        ann = ClinVarAnnotator(tmp_path, builds=("GRCh37",))
        try:
            # User hom-alt C/C at this position. Parser yields (C, C).
            # Both ClinVar rows pass the subset check ({C} ⊆ {CA, C} and
            # {C} ⊆ {CAG, C}) because the user's alleles are a subset of
            # either row's {REF, ALT}. With two ambiguous matches and no
            # REF info on Variant to break the tie, the resolver
            # abstains — better an unannotated variant than the wrong
            # rsid stamped onto it.
            v = Variant("", "1", 6000, "C", "C", build="GRCh37")
            ann.bulk_resolve_rsids([v])
            assert v.rsid == "", (
                f"hom-alt at shared-anchor must abstain (two ambiguous "
                f"subset matches), got {v.rsid!r}"
            )
        finally:
            ann.close()

    def test_multi_allelic_1_2_genotype_no_resolution(self, tmp_path):
        """1/2 multi-allelic skip: user carries two ALTs at a position where
        each ClinVar row has the position's REF. ``user_alleles ⊆ {ref, alt}``
        rejects all rows (REF isn't in the user's alleles), so no rsid is
        stamped. Conservative behavior — beats silently picking one of the
        rsids the user partially carries.
        """
        from allelix.databases.schema import CLINVAR_SCHEMA

        db_path = tmp_path / clinvar_db_filename("GRCh37")
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            for stmt in CLINVAR_SCHEMA.split(";"):
                if stmt.strip():
                    conn.execute(stmt)
            conn.executemany(
                "INSERT INTO clinvar_variants (rsid, chromosome, position, ref, alt, "
                "clinical_significance, condition, gene, review_status, allele_id) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                [
                    ("rs_AG", "1", 7000, "A", "G", "Pathogenic", "X", "X", "ok", 1),
                    ("rs_AT", "1", 7000, "A", "T", "Pathogenic", "X", "X", "ok", 1),
                ],
            )
            conn.execute(
                "INSERT INTO database_versions (name, source_url, version, "
                "downloaded_at, record_count, local_version_tag) "
                "VALUES (?, ?, ?, ?, ?, ?)",
                (
                    "clinvar.GRCh37",
                    "test://mock",
                    "test",
                    "2026-01-01",
                    2,
                    f"iv:{CLINVAR_INTERPRETER_VERSION}",
                ),
            )
            conn.commit()

        ann = ClinVarAnnotator(tmp_path, builds=("GRCh37",))
        try:
            # VCF: REF=A, ALT=G,T, GT=1/2 → parser yields (G, T).
            v = Variant("", "1", 7000, "G", "T", build="GRCh37", ref="A")
            ann.bulk_resolve_rsids([v])
            assert v.rsid == "", (
                f"1/2 multi-allelic at multi-rsid position should not resolve "
                f"(REF info would be needed), got {v.rsid!r}"
            )
        finally:
            ann.close()


class TestMultiScvSemantics:
    """Pin the per-SCV cache semantics that the TSV loader introduced.

    Identical SCV rows collapse to one annotation that keeps the strongest
    review status; distinct (significance, condition) pairs and distinct
    alts at one site stay separate annotations; a row below the display
    floor is still produced from the cache; and a ClinVar term missing from
    the magnitude table falls back to the 5.0 default.
    """

    def test_three_identical_scvs_collapse_to_one_annotation(self, annotator: ClinVarAnnotator):
        """A variant with N identical (significance, condition,
        gene) SCV rows in the cache must emit exactly ONE Annotation —
        not N copies. Without the dedup the annotator emitted 3 identical
        Annotation objects (a 3-way duplicate), the user-visible
        regression this test pins.

        Fixture: rs999000111 on chr1 pos 200000, REF=A ALT=T,
        three SCV rows all Pathogenic / Cystic_fibrosis_test /
        MULTI_SCV_AGREE — only review_status differs (one
        multiple_submitters, two single_submitter).
        """
        v = Variant("rs999000111", "1", 200000, "A", "T", build="GRCh37")
        results = annotator.annotate(v)
        assert len(results) == 1, (
            f"3 identical SCV rows must collapse to 1 Annotation; "
            f"got {len(results)} duplicate(s). This is the dedup "
            f"regression — visible on every ClinVar report surface."
        )
        a = results[0]
        assert a.gene == "MULTI_SCV_AGREE"
        assert a.significance == "clinvar_pathogenic"

    def test_collapsed_annotation_keeps_strongest_review_status(self, annotator: ClinVarAnnotator):
        """When N SCVs collapse, the
        surviving Annotation must carry the strongest review_status
        across the collapsed SCVs (not silently drop provenance).

        Fixture: rs999000111 has one SCV with
        'criteria_provided,_multiple_submitters,_no_conflicts'
        (the stronger status under ClinVar's star-rating) and two
        with 'criteria_provided,_single_submitter'. The collapsed
        row must carry the multiple-submitters string.
        """
        v = Variant("rs999000111", "1", 200000, "A", "T", build="GRCh37")
        results = annotator.annotate(v)
        assert len(results) == 1
        # Strongest review status (more submitters / multi-submitter
        # consensus is the ClinVar ranking) wins the collapse.
        assert "multiple_submitters" in results[0].review_status, (
            f"Collapsed annotation lost the strongest review_status; "
            f"got {results[0].review_status!r}. The acceptance "
            f"criterion: collapse preserves the strongest provenance."
        )

    def test_distinct_significance_condition_pairs_survive_dedup(
        self, annotator: ClinVarAnnotator
    ):
        """Distinct (significance,
        condition) pairs for one variant must remain separate
        Annotations after dedup — collapsing them would be the
        Frankenstein-pair regression the per-SCV loader was BUILT to retire.

        Fixture: rs999000222 on chr1 pos 200100, REF=C ALT=G,
        with two SCV rows that have genuinely distinct
        (significance, condition) pairs — Pathogenic / Disease_A
        and Likely_benign / Disease_B (both with include_benign so
        benign is reachable; here we just need the annotator to keep
        both rows).
        """
        # include_benign so the Likely_benign row isn't filtered at
        # query time by the standard non-benign default.
        from allelix.annotators.clinvar import ClinVarAnnotator as Ann

        ann = Ann(annotator.data_dir, include_benign=True)
        try:
            v = Variant("rs999000222", "1", 200100, "C", "G", build="GRCh37")
            results = ann.annotate(v)
            assert len(results) == 2, (
                f"Distinct (significance, condition) pairs on one variant "
                f"must survive dedup as 2 Annotations; got {len(results)}. "
                f"Collapsing them would be the Frankenstein-pair "
                f"regression the per-SCV loader was built to retire."
            )
            sigs = {a.significance for a in results}
            assert sigs == {"clinvar_pathogenic", "clinvar_likely_benign"}
            # Conditions stay in the raw form the cache holds (the
            # annotator doesn't normalize underscores → spaces). The
            # point is both pairs survived — not the cosmetic shape.
            conds = {a.condition for a in results}
            assert "Disease_A_test" in conds
            assert "Disease_B_test" in conds
        finally:
            ann.close()

    def test_sub_floor_variant_present_in_cache_but_below_floor(self, annotator: ClinVarAnnotator):
        """Precondition: the sub-floor fixture exists in the
        cache and emits an Annotation, but its magnitude is below the
        analyze 5.0 floor.

        Fixture: rs999000333 on chr1 pos 200200, REF=T ALT=C,
        single Likely_benign SCV row → magnitude 2.0 (sub-floor).
        This annotation is correctly produced; the bug it guards against
        was downstream in panel_coverage which counts it as "found"
        while the renderer filtered it out — pure limbo. This test pins
        the cache-side reality so the downstream test can build on
        a known-good fact.

        include_benign=True is required because Likely_benign is
        filtered out by the standard non-benign default at query time.
        """
        from allelix.annotators.clinvar import ClinVarAnnotator as Ann

        ann = Ann(annotator.data_dir, include_benign=True)
        try:
            v = Variant("rs999000333", "1", 200200, "T", "C", build="GRCh37")
            results = ann.annotate(v)
            assert len(results) == 1
            a = results[0]
            assert a.significance == "clinvar_likely_benign"
            assert a.magnitude == 2.0  # sub-floor; vanishes from analyze
            assert a.gene == "SUB_FLOOR"
        finally:
            ann.close()

    def test_protective_is_scored(self, annotator: ClinVarAnnotator):
        """ADR-0045: "protective", once unmapped and given the 5.0 default, is scored.

        Fixture: rs999000444 on chr1 pos 200300, REF=G ALT=A, a single
        "protective" submission. ADR-0045 scores it 5.0
        (repute good). A classification Allelix does not score is hidden
        and counted instead (tests/test_clinvar_aggregate_scoring.py).
        """
        v = Variant("rs999000444", "1", 200300, "G", "A", build="GRCh37")
        results = annotator.annotate(v)
        assert len(results) == 1
        a = results[0]
        assert a.magnitude == 5.0
        assert annotator.run_counts()["unrecognised_rows"] == 0
        assert a.gene == "UNMAPPED_CLNSIG"

    def test_multi_allelic_distinct_alts_survive_dedup(self, annotator: ClinVarAnnotator):
        """Two SCVs at a multi-
        allelic site that share (rsid, significance, condition, gene)
        but DIFFER on alt must survive dedup as separate Annotations.

        With a dedup key of only (rsid, sig, cond, gene), these
        two rows would collapse, dropping a distinct-allele annotation
        and (worse) mis-attaching the surviving row's `alt` to a row
        that should describe the other allele. Downstream exact-
        (rsid, alt) lookups for gnomAD / AlphaMissense / CADD would
        then attach the wrong allele's frequency / pathogenicity /
        CADD score — the same wrong-allele family of bug v2.0.1's fix
        retired in the enrichment path.

        Fixture: rs999000555 has two
        Pathogenic / Multi_alt_test / MULTI_ALT_DEDUP rows differing
        only in alt (T→A vs T→C). A het user A/C carries both alts
        and must receive two distinct Annotations.
        """
        # Het user with both alt alleles called: A/C at a T site.
        v = Variant("rs999000555", "1", 200400, "A", "C", build="GRCh37")
        v.ref = "T"  # forward-stranded; carrier match uses ref directly
        results = annotator.annotate(v)
        assert len(results) == 2, (
            f"Two SCVs at a multi-allelic site that differ ONLY on alt "
            f"must survive dedup as 2 Annotations; got {len(results)}. "
            f"If the dedup key drops alt, the user's other allele's "
            f"annotation is lost AND the surviving row's `alt` would "
            f"be wrong for downstream gnomAD / AM / CADD lookups."
        )
        alts = sorted(a.alt for a in results)
        assert alts == ["A", "C"]
        # Both annotations carry the same (sig, condition, gene); only
        # the alt distinguishes them.
        for a in results:
            assert a.significance == "clinvar_pathogenic"
            assert a.gene == "MULTI_ALT_DEDUP"
            assert a.condition == "Multi_alt_test"


def test_clinvar_batch_restricts_loci_of_to_rsids_needing_guard(
    tmp_path: Path, build_synthetic_clinvar_cache, monkeypatch
) -> None:
    """ClinVar queries _loci_of only for rsIDs with locus rows not already matching themselves."""
    build_synthetic_clinvar_cache(tmp_path / "clinvar.GRCh37.sqlite", "GRCh37")
    asked: list[set[str]] = []
    real_loci_of = ClinVarAnnotator._loci_of

    def spy_loci_of(conn, wanted):
        asked.append(set(wanted))
        return real_loci_of(conn, wanted)

    monkeypatch.setattr(ClinVarAnnotator, "_loci_of", staticmethod(spy_loci_of))

    # 1. rs1801133 matches its own locus row directly -> zero _loci_of lookup needed.
    # 2. 50 background rsIDs with no ClinVar rows at their locus -> zero _loci_of lookup needed.
    # 3. rs999999999 placed at rs1801133's locus -> needs _loci_of guard check.
    variants = [
        Variant("rs1801133", "1", 11856378, "A", "A", build="GRCh37", ref="G"),
        Variant("rs999999999", "1", 11856378, "A", "A", build="GRCh37"),
        *[
            Variant(f"rs88888{i:04d}", "1", 500 + i, "A", "G", build="GRCh37", ref="A")
            for i in range(50)
        ],
    ]
    with ClinVarAnnotator(tmp_path) as ann:
        results = list(ann.batch_annotate(variants))
    assert any(a.rsid == "rs1801133" for a in results)
    assert asked == [{"rs999999999"}]
