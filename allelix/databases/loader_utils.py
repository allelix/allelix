# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Shared utilities for pre-built SQLite cache loaders.

Extracted from gnomad_loader, alphamissense_loader, and snpedia_loader
which all follow the same download-decompress-stamp pattern for
HuggingFace-hosted SQLite caches.
"""

from __future__ import annotations

import contextlib
import gzip
import os
import shutil
import sqlite3
import zipfile
from typing import TYPE_CHECKING

from allelix.databases.staging import owned_staging

if TYPE_CHECKING:
    from collections.abc import Iterable
    from pathlib import Path

# Pre-built SQLite caches (gnomAD, AlphaMissense, CADD, SNPedia, rsID identity,
# MANE transcripts) expand to ~2.1x-2.5x their gzipped size; 3x reserves
# headroom for SQLite journal/metadata updates without refusing installs on
# modest disks.
DISK_SPACE_MULTIPLIER = 3


def install_prebuilt_gz_cache(
    gz_path: Path,
    db_path: Path,
    record_name: str,
    *,
    source_url: str = "",
    remote_signal: str | None = None,
    schema_version_tag: str | None = None,
    write_integrity: bool = True,
) -> None:
    """Decompress a gzipped pre-built SQLite cache into place.

    Args:
        gz_path: Path to the downloaded .gz file.
        db_path: Destination path for the decompressed SQLite database.
        record_name: Database record name for version stamping.
        source_url: URL the file was downloaded from.
        remote_signal: Freshness signal to stamp in database_versions.
        schema_version_tag: If set, stamped as local_version_tag
            (e.g. ``"sv:2"``). Omit for caches that don't track
            schema versions (SNPedia).
        write_integrity: When True (default), compute and write the
            ``.integrity`` sidecar alongside the published cache. Set to
            False when staging an intermediate database that will be
            parsed and discarded.
    """
    gz_size = gz_path.stat().st_size
    free = shutil.disk_usage(db_path.parent).free
    needed = gz_size * DISK_SPACE_MULTIPLIER
    if free < needed:
        raise OSError(
            f"Not enough disk space to decompress {gz_path.name}: "
            f"{free / 1e9:.1f} GB free, need ~{needed / 1e9:.1f} GB. "
            "Free up space and retry."
        )

    # A staging file of this install's own: another install of the same
    # cache can neither publish nor remove it (``owned_staging``).
    with owned_staging(db_path) as tmp_path:
        with gzip.open(gz_path, "rb") as f_in, tmp_path.open("wb") as f_out:
            shutil.copyfileobj(f_in, f_out)

        with contextlib.closing(sqlite3.connect(tmp_path)) as conn:
            if remote_signal:
                from allelix.databases.manager import stamp_remote_signal

                stamp_remote_signal(conn, record_name, remote_signal, source_url)

            if schema_version_tag:
                from allelix.databases.manager import _ensure_local_version_tag_column

                _ensure_local_version_tag_column(conn)
                conn.execute(
                    "UPDATE database_versions SET local_version_tag = ? WHERE name = ?",
                    (schema_version_tag, record_name),
                )

            conn.commit()
            # ADR-0048: install in rollback-journal mode, which a read-only
            # data directory can read; the published gnomAD, AlphaMissense and
            # CADD files are WAL.
            conn.execute("PRAGMA journal_mode=DELETE")

        if write_integrity:
            from allelix.databases.cache_state import sha256_file, write_integrity_stamp

            file_sha = sha256_file(tmp_path)
            source_sha = (
                remote_signal.removeprefix("sha256:")
                if remote_signal and remote_signal.startswith("sha256:")
                else ""
            )
            publish_cache(tmp_path, db_path)
            write_integrity_stamp(db_path, sha256=file_sha, source_sha256=source_sha)
        else:
            publish_cache(tmp_path, db_path)


class UnrecoveredJournalError(RuntimeError):
    """The cache to be replaced has side files SQLite could not fold back into it."""


_SIDE_SUFFIXES = ("-journal", "-wal", "-shm")


def publish_cache(staged: Path, db_path: Path) -> None:
    """Move a complete staged cache onto ``db_path``, with no side file of the old one beside it.

    A side file left beside the old cache (a hot ``-journal``, a ``-wal`` with
    committed frames, its ``-shm``) belongs to the old file: it may be what
    the old file needs to get back its committed rows, and a reader of a new
    file at that name would apply it to the new file (2.6.1). So, before
    anything is replaced, the old file settles them itself (``_settle``). If
    any side file is still there afterwards, UnrecoveredJournalError is raised
    and nothing is changed. Only then is the new file moved in.
    """
    from allelix.databases.cache_state import integrity_stamp_path

    _settle(db_path)
    os.replace(staged, db_path)
    remove_side_files(db_path)
    integrity_stamp_path(db_path).unlink(missing_ok=True)


# The most a downloaded cache archive may expand to, summed over the members
# it is unpacked to: 4 GiB. The largest today are the GWAS Catalog's one TSV
# (about 710 MB) and ClinPGx's clinical annotations (about 11 MB in all), so
# this leaves room for years of growth while a crafted archive cannot fill
# the disk. The sizes come from the archive's own index, before anything is
# read. Reads of a stored or deflated member are clipped to that size as
# they are decompressed; zipfile's BZIP2 and LZMA decoders decompress a
# whole block first and clip only after, so those members are refused.
ZIP_EXTRACT_LIMIT_BYTES = 4 * 1024**3
_BOUNDED_ZIP_METHODS = frozenset({zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED})


def check_zip_expansion(
    archive: zipfile.ZipFile, members: Iterable[zipfile.ZipInfo], label: str
) -> None:
    """Raise ValueError unless ``members`` are stored or deflated and fit the size limit.

    The whole set is checked before any member is opened, so nothing is
    decompressed first: each member's compression method, then their sizes
    summed.
    """
    members = list(members)
    for info in members:
        if info.compress_type not in _BOUNDED_ZIP_METHODS:
            raise ValueError(
                f"{label}: member {info.filename} uses compression method "
                f"{info.compress_type}; only stored and deflated members are "
                "unpacked, so its size can be limited; nothing was unpacked"
            )
    total = sum(info.file_size for info in members)
    if total > ZIP_EXTRACT_LIMIT_BYTES:
        raise ValueError(
            f"{label}: the archive would expand to {total:,} bytes, over the "
            f"{ZIP_EXTRACT_LIMIT_BYTES:,}-byte size limit; nothing was unpacked"
        )


def settle_for_publication(db_path: Path) -> None:
    """Settle the old cache at ``db_path`` (``_settle``), or raise UnrecoveredJournalError.

    A recovery preflight for a caller that publishes several caches (ClinVar's
    builds): every one is settled before any is replaced, so a refusal found
    then changes nothing. The publications after it are each atomic on their
    own, not together: a later failure can leave an earlier one done.
    """
    _settle(db_path)


def _side_files(db_path: Path) -> list[Path]:
    return [
        side
        for suffix in _SIDE_SUFFIXES
        if (side := db_path.parent / f"{db_path.name}{suffix}").exists()
    ]


def _settle(db_path: Path) -> None:
    """Fold every side file beside ``db_path`` back into it, or refuse to replace it.

    One rule for every side file of an old database that exists: open it
    read-write, so SQLite rolls back a hot journal and checkpoints a WAL
    (``wal_checkpoint(TRUNCATE)``); close it, which removes the WAL and its
    ``-shm``; then require that no ``-journal``, ``-wal`` or ``-shm`` remains.
    Then a no-op write in an exclusive transaction lets SQLite remove a stale
    journal on commit; if a live writer holds the lock, nothing is replaced.
    A journal is never removed by hand while the database could be in use.
    Side files whose database is gone are orphans and are removed.
    """
    if not _side_files(db_path):
        return
    if not db_path.exists():
        # Orphans of a cache file that is gone hold nothing committed of
        # anything; left there, a new file at this name would inherit them.
        remove_side_files(db_path)
        return
    reason = "SQLite left them in place"
    try:
        with contextlib.closing(sqlite3.connect(db_path, timeout=1, isolation_level=None)) as conn:
            # The open rolls back a hot journal; the checkpoint folds a WAL in.
            conn.execute("SELECT COUNT(*) FROM sqlite_master").fetchone()
            conn.execute("PRAGMA wal_checkpoint(TRUNCATE)").fetchone()
            # A no-op write in an exclusive transaction lets SQLite itself
            # decide about any journal left (2.6.1): it takes the lock, and on
            # commit removes a stale journal. A live writer holds the lock, so
            # the old cache is in use and nothing is replaced. No journal is
            # ever removed here by hand.
            conn.execute("PRAGMA busy_timeout = 0")
            try:
                conn.execute("BEGIN EXCLUSIVE")
            except sqlite3.OperationalError as exc:
                msg = (
                    f"{db_path} is in use by another program ({exc}); it was not "
                    "replaced. Close the program using it and run db update again."
                )
                raise UnrecoveredJournalError(msg) from exc
            version = conn.execute("PRAGMA user_version").fetchone()[0]
            conn.execute(f"PRAGMA user_version = {int(version)}")
            conn.execute("COMMIT")
    except UnrecoveredJournalError:
        raise
    except sqlite3.DatabaseError as exc:
        reason = str(exc)
    left = _side_files(db_path)
    if left:
        msg = (
            f"{db_path} has SQLite side files beside it "
            f"({', '.join(side.name for side in left)}) that could not be folded back into "
            f"it ({reason}); it was not replaced. Close any program using it and run db "
            "update again, or remove it with `allelix db clean`."
        )
        raise UnrecoveredJournalError(msg)


def remove_side_files(db_path: Path) -> None:
    """Remove ``<name>-wal``, ``<name>-shm`` and ``<name>-journal`` left beside ``db_path``."""
    for suffix in ("-wal", "-shm", "-journal"):
        with contextlib.suppress(FileNotFoundError):
            (db_path.parent / f"{db_path.name}{suffix}").unlink()


def convert_to_rollback_journal(db_path: Path) -> bool:
    """Switch an installed WAL cache to rollback-journal mode (ADR-0048).

    For caches installed before the installer set the mode, so they are
    converted by the next ``db update`` without a download. Returns True
    when the file was converted.
    """
    from allelix.databases.cache_state import directory_writable, is_wal

    # SQLite opens, checkpoint/conversion and sidecar cleanup must all refer
    # to the same installed target, including when reached through a symlink.
    try:
        db_path = db_path.resolve()
    except (OSError, RuntimeError):
        # Keep the previous no-op for unreadable paths and symlink cycles.
        return False
    if not is_wal(db_path):
        return False
    if not directory_writable(db_path.parent):
        return False
    try:
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            mode = conn.execute("PRAGMA journal_mode=DELETE").fetchone()[0]
    except sqlite3.OperationalError:
        # Another process has it open, or the directory is read-only.
        return False
    if mode != "delete":
        return False
    remove_side_files(db_path)
    return True
