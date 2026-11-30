"""Derived key sidecars beside a cache (ADR-0071).

A sidecar changes how fast a run reads, never what it reads: every use is
checked with and without one, with a stale one and a damaged one, and the
query it replaces is shown not to run when it is used.
"""

import contextlib
import json
import os
import sqlite3
from array import array
from pathlib import Path

import pytest
from click.testing import CliRunner
from test_annotation_parity_and_named_disclosures import _identity
from test_padded_identity_lookup_class import METHODS, SHAPES, _lookup, _row
from test_reference_carried_variants import (
    F5,
    GRCH37,
    POS,
    REF,
    _build_clinvar,
    _build_identity,
)

from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_db_filename
from allelix.annotators.rsid_identity import RsidIdentityAnnotator
from allelix.cli import main
from allelix.databases import sidecar
from allelix.databases.rsid_identity_loader import RSID_IDENTITY_DB_FILENAME
from allelix.models import Variant
from allelix.utils.build_detect import BUILD_GRCH37, BUILD_GRCH38

BUILDS = (BUILD_GRCH37, BUILD_GRCH38)


@contextlib.contextmanager
def _statements(annotator_conns):
    """Every SQL statement the given connections run inside the block."""
    seen: list[str] = []
    for conn in annotator_conns:
        conn.set_trace_callback(seen.append)
    try:
        yield seen
    finally:
        for conn in annotator_conns:
            conn.set_trace_callback(None)


def _versioned_db(path: Path, record: str = "thing") -> Path:
    with contextlib.closing(sqlite3.connect(path)) as conn:
        conn.execute(
            "CREATE TABLE database_versions (name TEXT PRIMARY KEY, source_url TEXT NOT NULL, "
            "version TEXT, downloaded_at TEXT NOT NULL, record_count INTEGER NOT NULL, "
            "remote_signal TEXT, local_version_tag TEXT)"
        )
        conn.execute(
            "INSERT INTO database_versions VALUES "
            "(?, 'test://x', 'v1', '2026-01-01', 3, NULL, 't')",
            (record,),
        )
        conn.commit()
    return path


# ── The file itself ──────────────────────────────────────────────


def test_round_trip_keeps_every_section(tmp_path: Path) -> None:
    db = _versioned_db(tmp_path / "x.sqlite")
    stamp = sidecar.stamp_of(db, "thing")
    keys = array("q", [3, 1, 2])
    assert sidecar.write(db, "thing", "k:1", stamp, {"a": keys, "b": [["1", 2, True]]})
    found = sidecar.load(db, "thing", "k:1")
    assert found is not None
    assert found.section("a") == keys
    assert found.section("b") == [["1", 2, True]]
    assert found.section("absent") is None


@pytest.mark.parametrize(
    "change",
    ["mtime", "size", "version_row", "kind", "format", "byteorder", "magic", "truncated"],
)
def test_any_mismatch_reads_as_no_sidecar(tmp_path: Path, change: str) -> None:
    db = _versioned_db(tmp_path / "x.sqlite")
    assert sidecar.write(db, "thing", "k:1", sidecar.stamp_of(db, "thing"), {"a": [1]})
    path = sidecar.sidecar_path(db)
    kind = "k:1"
    if change == "mtime":
        st = db.stat()
        os.utime(db, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    elif change == "size":
        with db.open("ab") as fh:
            fh.write(b"\0" * 512)
    elif change == "version_row":
        with contextlib.closing(sqlite3.connect(db)) as conn:
            conn.execute("UPDATE database_versions SET record_count = 4")
            conn.commit()
    elif change == "kind":
        kind = "k:2"
    elif change in ("format", "byteorder"):
        raw = path.read_bytes()
        head, rest = raw[len(sidecar.MAGIC) :].split(b"\n", 1)
        header = json.loads(head)
        header[change] = 99 if change == "format" else "middle"
        path.write_bytes(sidecar.MAGIC + json.dumps(header).encode() + b"\n" + rest)
    elif change == "magic":
        path.write_bytes(b"X" + path.read_bytes()[1:])
    else:
        path.write_bytes(path.read_bytes()[: len(sidecar.MAGIC) + 5])
    assert sidecar.load(db, "thing", kind) is None


def test_a_damaged_section_reads_as_missing(tmp_path: Path) -> None:
    db = _versioned_db(tmp_path / "x.sqlite")
    assert sidecar.write(db, "thing", "k:1", sidecar.stamp_of(db, "thing"), {"a": [1, 2, 3]})
    path = sidecar.sidecar_path(db)
    raw = bytearray(path.read_bytes())
    raw[-2] = ord("9") if raw[-2] != ord("9") else ord("8")
    path.write_bytes(bytes(raw))
    found = sidecar.load(db, "thing", "k:1")
    assert found is not None and found.section("a") is None


def test_nothing_is_written_when_the_cache_changed_while_read(tmp_path: Path) -> None:
    db = _versioned_db(tmp_path / "x.sqlite")
    stamp = sidecar.stamp_of(db, "thing")
    with contextlib.closing(sqlite3.connect(db)) as conn:
        conn.execute("UPDATE database_versions SET version = 'v2'")
        conn.commit()
    assert not sidecar.write(db, "thing", "k:1", stamp, {"a": [1]})
    assert not sidecar.sidecar_path(db).exists()
    assert not list(tmp_path.glob(".*"))


def test_no_version_row_no_stamp(tmp_path: Path) -> None:
    db = _versioned_db(tmp_path / "x.sqlite")
    assert sidecar.stamp_of(db, "other") is None
    assert sidecar.stamp_of(tmp_path / "missing.sqlite", "thing") is None


# ── ClinVar: reference-carried sites (L1) ────────────────────────


@pytest.fixture
def f5(tmp_path: Path) -> Path:
    data = tmp_path / "data"
    data.mkdir()
    _build_clinvar(data, BUILDS, both_builds_record=True, normal_allele_record=True)
    _build_identity(data)
    return data


def _carried(data: Path) -> tuple[dict, dict, list[str]]:
    with ClinVarAnnotator(data) as clinvar:
        conns = [c for b in BUILDS if (c := clinvar._connection(b)) is not None]
        with _statements(conns) as seen:
            sites = {b: clinvar.reference_carried_sites(b) for b in BUILDS}
        return sites, {b: list(v.items()) for b, v in sites.items()}, seen


def test_reference_carried_sites_are_the_same_from_the_sidecar(f5: Path) -> None:
    before, order_before, seen = _carried(f5)
    assert before[GRCH37], "the F5 site is reference-carried on GRCh37"
    assert any("ref = alt" in s for s in seen)
    with ClinVarAnnotator(f5) as clinvar:
        written = clinvar.write_sidecars()
    assert sorted(written) == sorted(f"{clinvar_db_filename(b)}.keys" for b in BUILDS)
    after, order_after, seen = _carried(f5)
    assert after == before
    assert order_after == order_before
    assert not any("ref = alt" in s for s in seen), "the full scan is not run"


def test_a_stale_clinvar_sidecar_reads_the_cache(f5: Path) -> None:
    before, _, _ = _carried(f5)
    with ClinVarAnnotator(f5) as clinvar:
        clinvar.write_sidecars()
    db = f5 / clinvar_db_filename(GRCH37)
    st = db.stat()
    os.utime(db, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    after, _, seen = _carried(f5)
    assert after == before
    assert any("ref = alt" in s for s in seen)


def test_clinvar_writes_a_sidecar_only_when_missing_or_stale(f5: Path) -> None:
    with ClinVarAnnotator(f5) as clinvar:
        assert clinvar.write_sidecars()
        assert clinvar.write_sidecars() == []
    db = f5 / clinvar_db_filename(GRCH37)
    st = db.stat()
    os.utime(db, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    with ClinVarAnnotator(f5) as clinvar:
        assert clinvar.write_sidecars() == [f"{clinvar_db_filename(GRCH37)}.keys"]


# ── ClinVar: the loci the position queries may skip (L2) ─────────


def _calls(build: str) -> list[Variant]:
    """Calls at the F5 locus, one base beside it, and on a chromosome ClinVar lacks here."""
    pos, ref = POS[build], REF[build]
    other = "A" if ref != "A" else "G"
    return [
        Variant(".", "1", pos, ref, other, build=build, ref=ref, ref_from_input=True),
        Variant(F5, "1", pos, ref, ref, build=build, ref=ref, ref_from_input=True),
        # Written padded: trimmed, the allele sits at the F5 locus.
        Variant(
            ".",
            "1",
            pos - 1,
            "G" + ref,
            "G" + other,
            build=build,
            ref="G" + ref,
            ref_from_input=True,
        ),
        Variant(".", "1", pos + 1, "A", "C", build=build, ref="A", ref_from_input=True),
        Variant(".", "2", 1_000, "A", "C", build=build, ref="A", ref_from_input=True),
    ]


def _clinvar_reads(data: Path) -> tuple[dict, list[str]]:
    """What every ClinVar position lookup gives for ``_calls``, and the SQL it ran."""
    out: dict = {}
    with ClinVarAnnotator(data) as clinvar:
        conns = [c for b in BUILDS if (c := clinvar._connection(b)) is not None]
        with _statements(conns) as seen:
            for build in BUILDS:
                calls = _calls(build)
                annotated = [(a.rsid, a.alt, a.description) for a in clinvar.batch_annotate(calls)]
                single = [
                    [(a.rsid, a.alt, a.description) for a in clinvar.annotate(v)]
                    for v in _calls(build)
                ]
                resolved = clinvar.bulk_resolve_rsids(_calls(build))
                clinvar.prefetch_rows_at(calls)
                refs = [clinvar.reference_at(F5, build, ("1", v.position)) for v in calls]
                out[build] = (annotated, single, resolved, refs)
        return out, seen


def _position_queries(seen: list[str]) -> list[str]:
    return [s for s in seen if "position IN (" in s]


def test_clinvar_position_lookups_are_the_same_from_the_sidecar(f5: Path) -> None:
    before, seen_before = _clinvar_reads(f5)
    assert any(before[b][0] for b in BUILDS), "the F5 call is annotated"
    with ClinVarAnnotator(f5) as clinvar:
        clinvar.write_sidecars()
    after, seen_after = _clinvar_reads(f5)
    assert after == before
    asked = " ".join(_position_queries(seen_before))
    held = " ".join(_position_queries(seen_after))
    for build in BUILDS:
        assert str(POS[build] + 1) in asked and str(POS[build] + 1) not in held
        assert str(POS[build]) in held, "a held locus is queried as before"
    assert not any("'2'" in s for s in _position_queries(seen_after)), (
        "no query for a chromosome the cache does not hold"
    )


def test_calls_at_no_clinvar_locus_run_no_position_query(f5: Path) -> None:
    with ClinVarAnnotator(f5) as clinvar:
        clinvar.write_sidecars()
    with ClinVarAnnotator(f5) as clinvar:
        conns = [c for b in BUILDS if (c := clinvar._connection(b)) is not None]
        with _statements(conns) as seen:
            for build in BUILDS:
                away = _calls(build)[3:]
                assert list(clinvar.batch_annotate(away)) == []
                assert clinvar.bulk_resolve_rsids(away) == {}
                clinvar.prefetch_rows_at(away)
        assert _position_queries(seen) == []


def test_a_stale_clinvar_sidecar_queries_every_position(f5: Path) -> None:
    before, _ = _clinvar_reads(f5)
    with ClinVarAnnotator(f5) as clinvar:
        clinvar.write_sidecars()
    for build in BUILDS:
        db = f5 / clinvar_db_filename(build)
        st = db.stat()
        os.utime(db, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    after, seen = _clinvar_reads(f5)
    assert after == before
    assert any(str(POS[b] + 1) in s for b in BUILDS for s in _position_queries(seen))


def test_the_loci_are_every_distinct_clinvar_locus(f5: Path) -> None:
    with ClinVarAnnotator(f5) as clinvar:
        clinvar.write_sidecars()
        for build in BUILDS:
            conn = clinvar._connection(build)
            assert conn is not None
            expected = conn.execute(
                "SELECT DISTINCT chromosome, position FROM clinvar_variants"
            ).fetchall()
            held = clinvar._held_loci(build)
            assert held is not None
            got = [
                (chrom, values[i])
                for chrom, (values, lo, hi) in held.items()
                for i in range(lo, hi)
            ]
            assert sorted(got) == sorted(expected)


def test_annotation_reuses_the_rows_resolution_read_for_the_batch(f5: Path) -> None:
    def rows_queries(seen: list[str]) -> list[str]:
        return [q for q in _position_queries(seen) if "clinical_significance" in q]

    for with_sidecar in (False, True):
        if with_sidecar:
            with ClinVarAnnotator(f5) as clinvar:
                clinvar.write_sidecars()
        with ClinVarAnnotator(f5) as clinvar:
            conns = [c for b in BUILDS if (c := clinvar._connection(b)) is not None]
            for build in BUILDS:
                with _statements(conns) as first:
                    clinvar.bulk_resolve_rsids(_calls(build))
                assert rows_queries(first)
                with _statements(conns) as second:
                    found = [
                        (a.rsid, a.alt, a.description)
                        for a in clinvar.batch_annotate(_calls(build))
                    ]
                assert rows_queries(second) == [], "the batch's loci are read once"
                with ClinVarAnnotator(f5) as fresh:
                    expected = [
                        (a.rsid, a.alt, a.description) for a in fresh.batch_annotate(_calls(build))
                    ]
                assert found == expected
            assert any(list(clinvar.batch_annotate(_calls(b))) for b in BUILDS), (
                "the F5 call is annotated"
            )


# ── Identity: the multi-base rows (L5) ───────────────────────────


def _multi_base_scans(seen: list[str]) -> int:
    return sum("length(ref37) > 1" in s for s in seen)


@pytest.mark.parametrize("shape", SHAPES)
@pytest.mark.parametrize("method", METHODS)
def test_every_identity_lookup_is_the_same_from_the_sidecar(tmp_path, shape, method):
    data = tmp_path / "padded"
    data.mkdir()
    _identity(data, [_row(*shape), _row(0, 0)])
    with RsidIdentityAnnotator(data) as identity:
        expected = _lookup(identity, method)
    with RsidIdentityAnnotator(data) as identity:
        assert identity.write_sidecars() == [f"{RSID_IDENTITY_DB_FILENAME}.keys"]
    with RsidIdentityAnnotator(data) as identity:
        with _statements([identity._connection()]) as seen:
            assert _lookup(identity, method) == expected
        assert _multi_base_scans(seen) == 0, "the multi-base scan is not run"


@pytest.mark.parametrize("method", ("alleles37", "alleles38", "reference_differing"))
def test_a_stale_identity_sidecar_scans_as_before(tmp_path, method):
    data = tmp_path / "padded"
    data.mkdir()
    _identity(data, [_row(11, 1)])
    with RsidIdentityAnnotator(data) as identity:
        expected = _lookup(identity, method)
        identity.write_sidecars()
    db = data / RSID_IDENTITY_DB_FILENAME
    st = db.stat()
    os.utime(db, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    with RsidIdentityAnnotator(data) as identity:
        with _statements([identity._connection()]) as seen:
            assert _lookup(identity, method) == expected
        assert _multi_base_scans(seen) == 1


def test_moved_rows_come_back_in_scan_order_per_locus(tmp_path):
    data = tmp_path / "padded"
    data.mkdir()
    # Two padded rows of two rsIDs trimming to one site, and one elsewhere.
    rows = [
        _row(1, 0),
        ("rs99", *_row(11, 0)[1:]),
        ("rs98", "2", 499, "CA", "CG", 799, "CG", "CA", 0),
    ]
    _identity(data, rows)
    loci = [("1", 1000), ("1", 2000), ("2", 500), ("2", 800), ("3", 5)]
    with RsidIdentityAnnotator(data) as identity:
        expected = {b: identity._moved_at(b, loci) for b in BUILDS}
        assert expected[BUILD_GRCH37], "the padded rows move on GRCh37"
        identity.write_sidecars()
    with RsidIdentityAnnotator(data) as identity:
        assert {b: identity._moved_at(b, loci) for b in BUILDS} == expected


def _stored_queries(seen: list[str]) -> list[str]:
    return [q for q in seen if "IN (" in q and "rowid IN" not in q]


@pytest.mark.parametrize("build", BUILDS)
def test_identity_rows_at_loci_are_the_same_and_skip_unstored_loci(tmp_path, build):
    data = tmp_path / "padded"
    data.mkdir()
    # Stored at its locus, padded before it, and one on another chromosome.
    rows = [_row(0, 0), ("rs99", *_row(11, 0)[1:]), ("rs98", "2", 499, "C", "G", 799, "C", "G", 0)]
    _identity(data, rows)
    pos = 1000 if build == BUILD_GRCH37 else 2000
    asked = {("1", pos), ("1", pos + 5), ("2", 1), ("3", 5)}
    with RsidIdentityAnnotator(data) as identity:
        expected = identity.alleles_at_loci(build, asked)
        order = identity._rows_at_loci(build, asked)
        identity.write_sidecars()
    assert expected[("1", pos)], "the stored and the padded row stand at the locus"
    with RsidIdentityAnnotator(data) as identity:
        with _statements([identity._connection()]) as seen:
            assert identity.alleles_at_loci(build, asked) == expected
            assert identity._rows_at_loci(build, asked) == order
        queried = " ".join(_stored_queries(seen))
        assert str(pos) in queried, "a stored locus is queried as before"
        assert str(pos + 5) not in queried and "'3'" not in queried and "'2'" not in queried
    with RsidIdentityAnnotator(data) as identity:
        with _statements([identity._connection()]) as seen:
            assert identity.alleles_at_loci(build, {("1", pos + 5), ("3", 5)}) == {}
        assert _stored_queries(seen) == []


def test_a_stale_identity_sidecar_queries_every_locus(tmp_path):
    data = tmp_path / "padded"
    data.mkdir()
    _identity(data, [_row(0, 0)])
    asked = {("1", 1000), ("1", 1005)}
    with RsidIdentityAnnotator(data) as identity:
        expected = identity.alleles_at_loci(BUILD_GRCH37, asked)
        identity.write_sidecars()
    db = data / RSID_IDENTITY_DB_FILENAME
    st = db.stat()
    os.utime(db, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    with RsidIdentityAnnotator(data) as identity:
        with _statements([identity._connection()]) as seen:
            assert identity.alleles_at_loci(BUILD_GRCH37, asked) == expected
        assert "1005" in " ".join(_stored_queries(seen))


# ── Who writes it ────────────────────────────────────────────────


def test_analyze_never_writes_a_sidecar_and_reads_the_same(f5: Path, tmp_path: Path) -> None:
    vcf = tmp_path / "f5.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=249250621>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        f"1\t{POS[GRCH37]}\t{F5}\tT\tC\t.\tPASS\t.\tGT:GQ\t0/0:99\n"
    )

    def run(name: str) -> dict:
        out = tmp_path / name
        result = CliRunner().invoke(
            main, ["analyze", str(vcf), "--no-update", "--data-dir", str(f5), "--output", str(out)]
        )
        assert result.exit_code == 0, result.output
        payload = json.loads(out.read_text())
        payload.pop("generated_at", None)
        return payload

    without = run("without.json")
    assert not list(f5.glob("*.keys"))
    with ClinVarAnnotator(f5) as clinvar:
        clinvar.write_sidecars()
    with RsidIdentityAnnotator(f5) as identity:
        identity.write_sidecars()
    keys = sorted(f5.glob("*.keys"))
    stamps = {p: p.stat().st_mtime_ns for p in keys}
    assert run("with.json") == without
    assert {p: p.stat().st_mtime_ns for p in sorted(f5.glob("*.keys"))} == stamps


def test_db_update_writes_the_missing_sidecars(f5: Path, monkeypatch) -> None:
    import allelix.cli.db as db_cli

    monkeypatch.setattr(db_cli, "get_annotators", lambda *a, **k: [RsidIdentityAnnotator(f5)])
    result = CliRunner().invoke(main, ["db", "update", "--data-dir", str(f5)])
    assert result.exit_code == 0, result.output
    assert (f5 / f"{RSID_IDENTITY_DB_FILENAME}.keys").exists()
    assert "sidecar written" in result.output
    again = CliRunner().invoke(main, ["db", "update", "--data-dir", str(f5)])
    assert "sidecar written" not in again.output


def test_db_clean_owns_the_sidecars() -> None:
    from allelix.cli.db import _owned_final_names

    finals = _owned_final_names()
    for build in BUILDS:
        assert f"{clinvar_db_filename(build)}.keys" in finals
    assert f"{RSID_IDENTITY_DB_FILENAME}.keys" in finals
