# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Staging paths that belong to one operation.

A cache writer stages its bytes beside the target and ``os.replace``s them
onto it once they are complete. A staging name derived from the target alone
(``gwas.sqlite.tmp``) is shared by every writer of that target: one writer's
start-up or failure cleanup could delete another's bytes, and its rename
could publish them. Each operation therefore gets its own name, and removes
only that name, on success, failure or interruption: SIGTERM and SIGHUP end
a command through that cleanup too (2.6.1). When a process is killed outright
(SIGKILL, a crash, or on Windows TerminateProcess / console close / Ctrl-Break),
later ``db update`` runs sweep stale ``.allelix-staging``-marked entries under
``cache_update_lock``, and ``db clean`` removes them under a non-blocking
``cache_exclusive_lock`` (refusing to run while another update holds the lock).
"""

from __future__ import annotations

import contextlib
import ctypes
import errno
import logging
import os
import re
import secrets
import sys
import tempfile
from pathlib import Path
from typing import TYPE_CHECKING, Protocol

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator


class _Win32LockFunc(Protocol):
    argtypes: list[object]
    restype: object

    def __call__(self, *args: object) -> int: ...


class _Win32Kernel32(Protocol):
    LockFileEx: _Win32LockFunc
    UnlockFileEx: _Win32LockFunc


logger = logging.getLogger(__name__)

_ATTEMPTS = 100
CACHE_LOCK_FILENAME = ".allelix.lock"
WIN32_LOCK_FILENAME = CACHE_LOCK_FILENAME
STAGING_MARKER_FILENAME = ".allelix-staging"
_UNSUPPORTED_LOCK_ERRNOS = frozenset({errno.ENOSYS, errno.EOPNOTSUPP, errno.ENOTSUP, errno.ENOLCK})

_WIN32_LOCKFILE_FAIL_IMMEDIATELY = 0x00000001
_WIN32_LOCKFILE_EXCLUSIVE_LOCK = 0x00000002
_WIN32_BUSY_ERRORS = frozenset({32, 33, 997})  # SHARING / LOCK_VIOLATION / IO_PENDING


class CacheLockError(RuntimeError):
    """Raised when an exclusive cache lock cannot be acquired because another operation is live."""


class _Overlapped(ctypes.Structure):
    """Win32 OVERLAPPED structure compatible with 32-bit and 64-bit HANDLE/pointer widths."""

    _fields_ = [
        ("Internal", ctypes.c_void_p),
        ("InternalHigh", ctypes.c_void_p),
        ("Offset", ctypes.c_uint32),
        ("OffsetHigh", ctypes.c_uint32),
        ("hEvent", ctypes.c_void_p),
    ]


def _configure_win32_kernel32(kernel32: _Win32Kernel32) -> _Win32Kernel32:
    """Bind explicit 64-bit-safe argtypes/restype on LockFileEx and UnlockFileEx."""
    kernel32.LockFileEx.argtypes = [
        ctypes.c_void_p,
        ctypes.c_uint32,
        ctypes.c_uint32,
        ctypes.c_uint32,
        ctypes.c_uint32,
        ctypes.POINTER(_Overlapped),
    ]
    kernel32.LockFileEx.restype = ctypes.c_int
    kernel32.UnlockFileEx.argtypes = [
        ctypes.c_void_p,
        ctypes.c_uint32,
        ctypes.c_uint32,
        ctypes.c_uint32,
        ctypes.POINTER(_Overlapped),
    ]
    kernel32.UnlockFileEx.restype = ctypes.c_int
    return kernel32


def _default_win32_last_error() -> int:  # pragma: no cover
    fn = getattr(ctypes, "get_last_error", None)
    return int(fn()) if callable(fn) else 0


def _win32_lock_range(
    kernel32: _Win32Kernel32,
    handle: int,
    *,
    offset: int,
    length: int,
    exclusive: bool,
    blocking: bool,
    get_last_error: Callable[[], int] = _default_win32_last_error,
) -> None:
    """Acquire a Win32 LockFileEx byte-range lock on ``handle``."""
    flags = 0
    if exclusive:
        flags |= _WIN32_LOCKFILE_EXCLUSIVE_LOCK
    if not blocking:
        flags |= _WIN32_LOCKFILE_FAIL_IMMEDIATELY
    overlapped = _Overlapped(Offset=offset)
    ok = kernel32.LockFileEx(handle, flags, 0, length, 0, ctypes.byref(overlapped))
    if not ok:
        err = get_last_error()
        if err in _WIN32_BUSY_ERRORS:
            raise BlockingIOError(errno.EAGAIN, "cache lock is held by another process")
        raise OSError(err, f"LockFileEx failed (winerror {err})")


def _win32_unlock_range(
    kernel32: _Win32Kernel32,
    handle: int,
    *,
    offset: int,
    length: int,
    get_last_error: Callable[[], int] = _default_win32_last_error,
) -> None:
    """Release a Win32 byte-range lock on ``handle``, failing closed if UnlockFileEx fails."""
    overlapped = _Overlapped(Offset=offset)
    ok = kernel32.UnlockFileEx(handle, 0, length, 0, ctypes.byref(overlapped))
    if not ok:
        err = get_last_error()
        raise OSError(err, f"UnlockFileEx failed (winerror {err})")


def _win32_try_exclusive_update(
    kernel32: _Win32Kernel32,
    handle: int,
    *,
    get_last_error: Callable[[], int] = _default_win32_last_error,
) -> None:
    """Acquire non-blocking exclusive bytes 0 and 1 separately for atomic Win32 downgrade."""
    _win32_lock_range(
        kernel32,
        handle,
        offset=0,
        length=1,
        exclusive=True,
        blocking=False,
        get_last_error=get_last_error,
    )
    try:
        _win32_lock_range(
            kernel32,
            handle,
            offset=1,
            length=1,
            exclusive=True,
            blocking=False,
            get_last_error=get_last_error,
        )
    except BaseException:
        _win32_unlock_range(kernel32, handle, offset=0, length=1, get_last_error=get_last_error)
        raise


def _win32_downgrade_update_lock(
    kernel32: _Win32Kernel32,
    handle: int,
    *,
    get_last_error: Callable[[], int] = _default_win32_last_error,
) -> None:
    """Downgrade byte 1 from exclusive to shared while holding exclusive byte 0.

    ``cache_exclusive_lock`` locks bytes 0..2, so holding exclusive byte 0 across
    the byte-1 transition closes the unlock-before-relock race window completely.
    """
    _win32_unlock_range(kernel32, handle, offset=1, length=1, get_last_error=get_last_error)
    _win32_lock_range(
        kernel32,
        handle,
        offset=1,
        length=1,
        exclusive=False,
        blocking=True,
        get_last_error=get_last_error,
    )
    _win32_unlock_range(kernel32, handle, offset=0, length=1, get_last_error=get_last_error)


def _win32_lock_path(data_dir: Path) -> Path:
    """Cache-anchored lock file inside ``data_dir`` on Windows (shared across TEMP dirs)."""
    return data_dir / WIN32_LOCK_FILENAME


def _acquire_os_lock(
    fd: int, *, exclusive: bool, blocking: bool, update_exclusive: bool = False
) -> None:
    """Acquire an OS kernel advisory lock on ``fd`` (POSIX flock or Win32 LockFileEx)."""
    if sys.platform == "win32":  # pragma: no cover
        import msvcrt

        kernel32 = _configure_win32_kernel32(ctypes.WinDLL("kernel32", use_last_error=True))
        handle = msvcrt.get_osfhandle(fd)
        if update_exclusive:
            _win32_try_exclusive_update(kernel32, handle)
        elif exclusive:
            _win32_lock_range(
                kernel32, handle, offset=0, length=2, exclusive=True, blocking=blocking
            )
        else:
            _win32_lock_range(
                kernel32, handle, offset=1, length=1, exclusive=False, blocking=blocking
            )
        return

    import fcntl

    op = fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH
    if not blocking:
        op |= fcntl.LOCK_NB
    fcntl.flock(fd, op)


def _downgrade_os_lock_to_shared(fd: int) -> None:
    """Downgrade an exclusive update lock on ``fd`` to a shared writer lock.

    Windows performs an atomic 2-byte ``LockFileEx`` downgrade; POSIX calls
    ``fcntl.flock(fd, LOCK_SH)`` on ``data_dir/.allelix.lock`` (which may
    briefly drop and re-acquire the lock on some kernels).
    """
    if sys.platform == "win32":  # pragma: no cover
        import msvcrt

        kernel32 = _configure_win32_kernel32(ctypes.WinDLL("kernel32", use_last_error=True))
        handle = msvcrt.get_osfhandle(fd)
        _win32_downgrade_update_lock(kernel32, handle)
        return

    import fcntl

    fcntl.flock(fd, fcntl.LOCK_SH)


def _open_and_lock(
    data_dir: Path, *, exclusive: bool, blocking: bool, update_exclusive: bool = False
) -> int | None:
    """Acquire an OS advisory lock anchored to ``data_dir/.allelix.lock``.

    Uses a persistent cache-anchored lock file (``data_dir/.allelix.lock``) on
    both POSIX and Windows. On POSIX, opens the lock file ``O_CREAT | O_RDWR``
    (required so Linux NFS translates ``flock()`` to byte-range locks without
    ``EBADF``), acquires ``fcntl.flock``, and verifies ``(st_dev, st_ino)``
    against ``os.stat(lock_path)`` to eliminate unlinked-inode races. On
    filesystems that do not support advisory locking (``ENOSYS``,
    ``EOPNOTSUPP``, ``ENOTSUP``, ``ENOLCK``), logs a warning and returns
    ``None`` so callers can proceed safely without locking. On Windows, uses
    Win32 ``LockFileEx`` with a 2-byte range protocol for atomic
    exclusive-to-shared downgrade.

    Callers release the lock strictly via ``os.close(fd)`` (never ``LOCK_UN``),
    so a forked child sharing the open file description keeps lock ownership
    until it exits, and ``SIGKILL`` / ``TerminateProcess`` releases the lock
    automatically in the kernel.
    """
    data_dir.mkdir(parents=True, exist_ok=True)
    if sys.platform == "win32":  # pragma: no cover
        lock_path = _win32_lock_path(data_dir)
        try:
            fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o666)
        except PermissionError:
            if lock_path.exists():
                fd = os.open(lock_path, os.O_RDONLY)
            else:
                raise
        try:
            _acquire_os_lock(
                fd, exclusive=exclusive, blocking=blocking, update_exclusive=update_exclusive
            )
            return fd
        except BaseException:
            os.close(fd)
            raise

    lock_path = data_dir / CACHE_LOCK_FILENAME
    for _ in range(_ATTEMPTS):
        readonly_fallback = False
        try:
            fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o666)
        except PermissionError as exc:
            if not lock_path.exists():
                raise CacheLockError(
                    f"cannot access lock file {lock_path}: {exc} "
                    "(for read-only analysis, re-run with --no-update)"
                ) from exc
            try:
                fd = os.open(lock_path, os.O_RDONLY)
            except OSError as ro_exc:
                raise CacheLockError(
                    f"cannot access lock file {lock_path}: {ro_exc} "
                    "(for read-only analysis, re-run with --no-update)"
                ) from ro_exc
            readonly_fallback = True
        except FileNotFoundError:  # pragma: no cover
            data_dir.mkdir(parents=True, exist_ok=True)
            continue
        except OSError as exc:  # pragma: no cover
            raise CacheLockError(f"cannot access lock file {lock_path}: {exc}") from exc
        try:
            try:
                _acquire_os_lock(fd, exclusive=exclusive, blocking=blocking)
            except OSError as exc:
                if exc.errno in _UNSUPPORTED_LOCK_ERRNOS or (
                    readonly_fallback and exc.errno == errno.EBADF
                ):
                    logger.warning(
                        "Advisory file locking is unsupported on %s (%s); "
                        "proceeding without lock.",
                        data_dir,
                        exc,
                    )
                    os.close(fd)
                    fd = -1
                    return None
                raise
            try:
                fd_stat = os.fstat(fd)
                path_stat = os.stat(lock_path)
            except FileNotFoundError:
                os.close(fd)
                fd = -1
                data_dir.mkdir(parents=True, exist_ok=True)
                continue
            if fd_stat.st_ino != path_stat.st_ino or fd_stat.st_dev != path_stat.st_dev:
                os.close(fd)
                fd = -1
                continue
            return fd
        except BaseException:
            if fd >= 0:
                os.close(fd)
            raise
    raise CacheLockError(f"could not stabilize lock on {data_dir}")  # pragma: no cover


@contextlib.contextmanager
def cache_writer_lock(
    data_dir: Path, *, on_wait: Callable[[], object] | None = None
) -> Iterator[None]:
    """Hold a shared writer lock on ``data_dir`` while staging or publishing caches."""
    try:
        fd = _open_and_lock(data_dir, exclusive=False, blocking=False)
    except BlockingIOError:
        if on_wait is not None:
            on_wait()
        fd = _open_and_lock(data_dir, exclusive=False, blocking=True)
    try:
        yield
    finally:
        if fd is not None:
            os.close(fd)


@contextlib.contextmanager
def cache_exclusive_lock(data_dir: Path) -> Iterator[bool]:
    """Hold a non-blocking exclusive lock on ``data_dir`` (used by ``db clean``).

    Yields ``True`` when an OS exclusive lock is held, or ``False`` when the
    filesystem does not support advisory locking and the caller proceeds
    without a lock.
    """
    try:
        fd = _open_and_lock(data_dir, exclusive=True, blocking=False)
    except BlockingIOError as exc:
        raise CacheLockError(
            f"another database update or clean is currently active in {data_dir}"
        ) from exc
    try:
        yield fd is not None
    finally:
        if fd is not None:
            os.close(fd)


@contextlib.contextmanager
def cache_update_lock(
    data_dir: Path,
    *,
    on_exclusive: Callable[[], object] | None = None,
    on_wait: Callable[[], object] | None = None,
) -> Iterator[None]:
    """Lock ``data_dir`` for ``db update``: sweep dead staging if exclusive, then hold shared.

    If no other writer is active, acquires an exclusive lock, invokes ``on_exclusive``
    to sweep dead staging leftovers from crashed/SIGKILL'd runs, and downgrades to a
    shared lock so concurrent updates may proceed. If another writer already holds
    the lock, skips the sweep and acquires a shared writer lock directly. On
    filesystems where advisory locking is unsupported, skips ``on_exclusive`` (since
    exclusivity cannot be guaranteed) and proceeds cleanly.
    """
    fd: int | None = None
    try:
        fd = _open_and_lock(data_dir, exclusive=True, blocking=False, update_exclusive=True)
    except BlockingIOError:
        try:
            fd = _open_and_lock(data_dir, exclusive=False, blocking=False)
        except BlockingIOError:
            if on_wait is not None:
                on_wait()
            fd = _open_and_lock(data_dir, exclusive=False, blocking=True)
    else:
        if fd is not None:
            try:
                if on_exclusive is not None:
                    on_exclusive()
                _downgrade_os_lock_to_shared(fd)
            except BaseException:
                os.close(fd)
                raise
    try:
        yield
    finally:
        if fd is not None:
            os.close(fd)


# An ``owned_staging`` name with a suffix its callers give it, or a side file
# SQLite leaves beside a staging database.
_STAGING_FILE = re.compile(
    r"\.(?P<target>.+)\.[0-9a-f]{16}(?:\.tmp|\.part|\.partial)(?:-wal|-shm|-journal)?"
)
# ``tempfile`` names a directory ``<prefix><8 characters>`` from this alphabet.
_STAGING_DIRECTORY = re.compile(r"\.(?P<prefix>[a-z_]+)-[a-z0-9_]{8}")


def staging_file_target(name: str) -> str | None:
    """The target name of an ``owned_staging`` file name (or of its side file), else None."""
    match = _STAGING_FILE.fullmatch(name)
    return match["target"] if match else None


def staging_directory_prefix(name: str) -> str | None:
    """The prefix of an ``owned_directory`` name, else None."""
    match = _STAGING_DIRECTORY.fullmatch(name)
    return match["prefix"] if match else None


def is_marked_staging_directory(entry: Path) -> bool:
    """True when ``entry`` carries the marker written by ``owned_directory``."""
    if not entry.is_dir() or entry.is_symlink():
        return False
    marker = entry / STAGING_MARKER_FILENAME
    return marker.is_file() and not marker.is_symlink()


@contextlib.contextmanager
def owned_staging(target: Path, suffix: str = ".tmp") -> Iterator[Path]:
    """A new, empty file beside ``target`` that only this operation uses.

    The name is hidden and unique (``.<target name>.<random><suffix>``). The
    file is created with the default mode the process's umask gives, not
    ``mkstemp``'s 0600, so a cache published from it can be read as any other
    file the user writes there (a shared read-only data directory). It is
    removed on exit unless it was already moved onto ``target``.
    """
    target.parent.mkdir(parents=True, exist_ok=True)
    for _ in range(_ATTEMPTS):
        path = target.parent / f".{target.name}.{secrets.token_hex(8)}{suffix}"
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
        except FileExistsError:
            continue
        os.close(fd)
        break
    else:
        raise FileExistsError(f"no free staging name beside {target}")
    try:
        yield path
    finally:
        try:
            path.unlink(missing_ok=True)
        except OSError:
            logger.warning("Could not remove staging file %s", path)


@contextlib.contextmanager
def owned_directory(data_dir: Path, prefix: str) -> Iterator[Path]:
    """A new directory in ``data_dir`` for one operation's downloads, removed on exit.

    On the cache's own filesystem, so what is staged there is published by
    rename. Writes ``STAGING_MARKER_FILENAME`` on creation so automatic
    startup sweeps only remove positively owned staging directories and never
    touch user backup directories that happen to match the name pattern.
    """
    data_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{prefix}-", dir=data_dir) as name:
        path = Path(name)
        (path / STAGING_MARKER_FILENAME).write_text("allelix-staging\n", encoding="utf-8")
        yield path
