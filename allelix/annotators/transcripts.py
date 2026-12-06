# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The transcript caches: download, verify, install, and readiness (2.8).

This source gives no annotation of its own: the consequence caller reads
its transcripts (``open``), and the CSQ writer and the JSON report write
what the caller gives. ``setup()`` fetches each build's two pinned files
(``databases.transcript_loader``) and verifies both before either installed
cache changes, so a refused download leaves the old pair in place.
``cache_status`` is ready only for the pinned pair: each file stamped with
the digest the code pins, and the windows cut for that transcript cache.
"""

from __future__ import annotations

import contextlib
import sqlite3
from typing import TYPE_CHECKING, ClassVar

from allelix.annotators.base import Annotator, LicenseDescriptor
from allelix.consequence.cache import TranscriptCache
from allelix.databases import transcript_loader as pins
from allelix.databases.cache_state import CacheState, CacheStatus, cache_state, connect_readonly
from allelix.databases.loader_utils import install_prebuilt_gz_cache
from allelix.databases.manager import download, verify_file_hash
from allelix.databases.staging import owned_directory

if TYPE_CHECKING:
    from pathlib import Path

    from allelix.models import Annotation, Variant

_NOT_PINNED = "no published cache is pinned in this build of allelix"


class TranscriptAnnotator(Annotator):
    """MANE v1.5 and Ensembl 116 MT transcripts, with their reference windows, per build."""

    name: ClassVar[str] = "transcripts"
    display_name: ClassVar[str] = "MANE transcripts"
    attribution: ClassVar[str] = "MANE (NCBI and EMBL-EBI), GENCODE, Ensembl"
    requires_download: ClassVar[bool] = True
    server_driven_freshness: ClassVar[bool] = False
    license: ClassVar[LicenseDescriptor] = LicenseDescriptor(
        spdx="public-domain",
        license_url="https://www.ncbi.nlm.nih.gov/refseq/MANE/",
        attribution_text=(
            "Transcripts from MANE v1.5 (NCBI and EMBL-EBI), GENCODE 50lift37 for GRCh37, "
            "and Ensembl 116's mitochondrial annotation; reference sequence from the GRC "
            "assemblies via UCSC."
        ),
        source_url="https://www.ncbi.nlm.nih.gov/refseq/MANE/",
        commercial_ok=True,
    )

    def __init__(self, data_dir: Path, build: str | None = None) -> None:
        """Bind to the data directory; ``build`` limits it to one build (None: both)."""
        super().__init__(data_dir)
        if build is not None and build not in pins.BUILDS:
            raise ValueError(f"unknown build {build!r}")
        self._builds = (build,) if build is not None else pins.BUILDS
        self._force_refresh = False

    def _paths(self, build: str) -> tuple[Path, Path]:
        return (
            self.data_dir / pins.transcript_filename(build),
            self.data_dir / pins.window_filename(build),
        )

    def setup_destinations(self) -> tuple[Path, ...]:
        """Every transcript and window cache file managed for the bound builds."""
        return tuple(path for build in self._builds for path in self._paths(build))

    def setup_write_destinations(self, *, force: bool = False) -> tuple[Path, ...]:
        """The transcript and window pairs scheduled for replacement on this run."""
        if force:
            return self.setup_destinations()
        return tuple(
            path
            for build in self._builds
            if not self._build_status(build).ready
            for path in self._paths(build)
        )

    def published(self) -> bool:
        """Whether every pin of the bound builds is set."""
        return all(
            table.get(build)
            for build in self._builds
            for table in (
                pins.TRANSCRIPT_CACHE_URLS,
                pins.TRANSCRIPT_CACHE_SHA256,
                pins.WINDOW_CACHE_URLS,
                pins.WINDOW_CACHE_SHA256,
            )
        )

    def setup(self) -> None:
        """Download each unready build's pinned pair, verify both SHA-256s, then install both.

        Every pin is checked before anything is fetched. A download whose
        digest differs is deleted and raises ``OSError`` before either
        installed file of its build changes. Builds whose installed pair is
        already ready for the pinned digests are left untouched unless
        ``_force_refresh`` is set (``db update --force``).
        """
        if not self.published():
            raise RuntimeError(_NOT_PINNED)
        for build in self._builds:
            if not self._force_refresh and self._build_status(build).ready:
                continue
            self._setup_build(build)

    def _setup_build(self, build: str) -> None:
        tx_path, win_path = self._paths(build)
        files = (
            (
                tx_path,
                pins.TRANSCRIPT_RECORD_NAME,
                pins.TRANSCRIPT_CACHE_URLS[build],
                pins.TRANSCRIPT_CACHE_SHA256[build],
            ),
            (
                win_path,
                pins.WINDOW_RECORD_NAME,
                pins.WINDOW_CACHE_URLS[build],
                pins.WINDOW_CACHE_SHA256[build],
            ),
        )
        # This setup's own download directory: another setup can neither
        # replace nor remove the files it verifies.
        with owned_directory(self.data_dir, "transcripts") as staging:
            fetched = []
            for path, _record, url, sha256 in files:
                gz_path = staging / f"{path.name}.gz"
                download(url, gz_path)
                verify_file_hash(gz_path, "sha256", sha256)
                fetched.append(gz_path)
            for gz_path, (path, record, url, sha256) in zip(fetched, files, strict=True):
                install_prebuilt_gz_cache(
                    gz_path,
                    path,
                    record,
                    source_url=url,
                    remote_signal=pins.signal(sha256),
                    schema_version_tag=pins.SCHEMA_TAG,
                )

    def close(self) -> None:
        """Nothing is held open: each read opens and closes its own connection."""

    def fetch_remote_signal(self) -> str | None:
        """Pinned prebuilt cache: no remote freshness signal."""
        return None

    def cached_remote_signal(self) -> str | None:
        """Pinned prebuilt cache: no remote freshness signal."""
        return None

    def annotate(self, variant: Variant) -> list[Annotation]:
        """No annotation of its own: the consequence caller reads the caches."""
        return []

    def is_ready(self) -> bool:
        """True when any bound build's pinned pair is installed."""
        return any(self._build_status(build).ready for build in self._builds)

    def is_update_ready(self) -> bool:
        """True only when every bound build's pinned pair is installed and current."""
        return self.cache_status().ready

    def _build_status(self, build: str) -> CacheStatus:
        tx_path, win_path = self._paths(build)
        tx_pin, win_pin = pins.TRANSCRIPT_CACHE_SHA256[build], pins.WINDOW_CACHE_SHA256[build]
        specs = (
            (tx_path, pins.TRANSCRIPT_RECORD_NAME, ("transcripts", "exons"), tx_pin),
            (win_path, pins.WINDOW_RECORD_NAME, ("windows",), win_pin),
        )
        statuses = [
            (
                path,
                record,
                pin,
                cache_state(
                    path,
                    record,
                    tag=pins.SCHEMA_TAG,
                    tables=tables,
                    expected_source_sha256=pin,
                ),
            )
            for path, record, tables, pin in specs
        ]
        # Check both files for WAL before reporting MISSING/OUTDATED on the other,
        # so an unconvertible WAL window file is never masked by a missing transcript file.
        for _path, _record, _pin, status in statuses:
            if status.state in (CacheState.WAL, CacheState.READONLY_WAL):
                return status
        for path, record, pin, status in statuses:
            if not status.ready:
                return status
            if not pin:
                return CacheStatus(CacheState.OUTDATED, path, _NOT_PINNED)
            if _remote_signal(path, record) != pins.signal(pin):
                return CacheStatus(CacheState.OUTDATED, path, "not the pinned cache")
        if _cut_for(win_path, build) != tx_pin:
            return CacheStatus(CacheState.OUTDATED, win_path, "cut for another transcript cache")
        return CacheStatus(CacheState.READY, tx_path)

    def cache_status(self, build: str | None = None) -> CacheStatus:
        """The state of ``build``'s pair, or across all bound builds when ``build`` is None.

        Ready only when both files of every checked build are present with the
        schema tag, each stamped with the digest the code pins, and the windows
        file names the pinned transcript cache as the one it was cut for.
        """
        if build is not None:
            return self._build_status(build)
        first_unready: CacheStatus | None = None
        for b in self._builds:
            status = self._build_status(b)
            if status.state in (CacheState.WAL, CacheState.READONLY_WAL):
                return status
            if not status.ready and first_unready is None:
                first_unready = status
        if first_unready is not None:
            return first_unready
        return CacheStatus(CacheState.READY, self._paths(self._builds[0])[0])

    def open(self, build: str) -> TranscriptCache | None:
        """``build``'s transcripts, or None when its pinned pair is not ready."""
        if not self.cache_status(build).ready:
            return None
        return TranscriptCache(*self._paths(build))

    def dropped(self, build: str) -> int:
        """How many transcripts ``build``'s cache dropped at build time (``build_checks``)."""
        tx_path, _ = self._paths(build)
        try:
            with contextlib.closing(connect_readonly(tx_path)) as conn:
                row = conn.execute(
                    "SELECT COALESCE(SUM(count), 0) FROM build_checks"
                    " WHERE \"check\" LIKE 'dropped_%'"
                ).fetchone()
        except sqlite3.Error:
            return 0
        return int(row[0]) if row else 0

    def dropped_transcripts(self, build: str) -> list[tuple[str, str, str]]:
        """The transcripts ``build``'s cache leaves out, sorted: (transcript, symbol, reason)."""
        tx_path, _ = self._paths(build)
        if not tx_path.exists():
            return []
        try:
            with contextlib.closing(connect_readonly(tx_path)) as conn:
                rows = conn.execute(
                    "SELECT transcript, symbol, reason FROM dropped_transcripts"
                    " ORDER BY transcript, symbol, reason"
                ).fetchall()
        except sqlite3.Error:
            return []
        return [(str(t), str(s), str(r)) for t, s, r in rows]

    def status_notes(self) -> list[str]:
        """``db status`` notes: how many transcripts each ready build leaves out."""
        notes = []
        for build in self._builds:
            if not self.cache_status(build).ready:
                continue
            count = len(self.dropped_transcripts(build))
            if count:
                notes.append(
                    f"MANE transcripts: {count:,} are left out of the {build} cache. No gene "
                    "effects are reported for these transcripts; other retained transcripts "
                    "of the same gene can still give an effect (docs/formats.md says how to "
                    "list them)"
                )
        return notes

    def status_cells(self) -> tuple[str | None, str | None]:
        """``db status``'s Version and Records cells, or None where no build is ready.

        Each ready build's transcript set and its kept-transcript count, as
        ``GRCh37:<set>; GRCh38:<set>`` and ``GRCh37:<n>; GRCh38:<n>``.
        """
        versions: list[str] = []
        counts: list[str] = []
        for build in sorted(self._builds):  # GRCh37 first, as ClinVar's row
            if not self.cache_status(build).ready:
                continue
            tx_path, _ = self._paths(build)
            with contextlib.closing(connect_readonly(tx_path)) as conn:
                row = conn.execute(
                    "SELECT version, record_count FROM database_versions WHERE name = ?",
                    (pins.TRANSCRIPT_RECORD_NAME,),
                ).fetchone()
            if row is None:
                continue
            versions.append(f"{build}:{row[0]}")
            counts.append(f"{build}:{row[1]:,}")
        return ("; ".join(versions) or None, "; ".join(counts) or None)

    def version(self) -> str | None:
        """The gene map of the first bound build that is ready, or None."""
        for build in self._builds:
            if self.cache_status(build).ready:
                tx_path, _ = self._paths(build)
                with contextlib.closing(connect_readonly(tx_path)) as conn:
                    row = conn.execute(
                        "SELECT version FROM database_versions WHERE name = ?",
                        (pins.TRANSCRIPT_RECORD_NAME,),
                    ).fetchone()
                return row[0] if row else None
        return None


def _remote_signal(path: Path, record: str) -> str | None:
    try:
        with contextlib.closing(connect_readonly(path)) as conn:
            row = conn.execute(
                "SELECT remote_signal FROM database_versions WHERE name = ?", (record,)
            ).fetchone()
    except sqlite3.Error:
        return None
    return row[0] if row else None


def _cut_for(win_path: Path, build: str) -> str | None:
    """The SHA-256 of the transcript cache the windows file names as its own."""
    try:
        with contextlib.closing(connect_readonly(win_path)) as conn:
            row = conn.execute(
                "SELECT sha256 FROM source_files WHERE name = ?",
                (f"{pins.transcript_filename(build)}.gz",),
            ).fetchone()
    except sqlite3.Error:
        return None
    return row[0] if row else None
