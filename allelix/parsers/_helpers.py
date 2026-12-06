# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Shared helpers for parsers with CSV or concatenated-genotype formats.

Used by FTDNA, MyHeritage, and Living DNA parsers. Extracted here to avoid
duplicating the genotype-splitting and CSV-line-splitting logic across
structurally similar formats.
"""

from __future__ import annotations

import bz2
import codecs
import copy
import functools
import io
import logging
import lzma
import struct
import zipfile
import zlib
from contextlib import contextmanager, suppress
from contextvars import ContextVar
from typing import IO, TYPE_CHECKING, TextIO, cast

from allelix.models import NO_CALL_MARKER
from allelix.reports import display_filename
from allelix.utils.allele import is_rsid, normalize_rsid

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path

logger = logging.getLogger(__name__)

# Notices about the input file as a whole (a possible cut, ignored trailing
# bytes), as opposed to per-line warnings about skipped rows. Callers that
# count skipped rows from the parser warnings leave this logger out.
INPUT_NOTICE_LOGGER = "allelix.parsers.input"
_notice_logger = logging.getLogger(INPUT_NOTICE_LOGGER)
# Each input notice's stable code, set on its log record as ``input_notice``
# so a report can list it among its warnings (ADR-0049 ``report_warnings``).
INPUT_NOTICE_CODES = {
    "trailing": "input_trailing_bytes",
    "bgzf-eof": "input_possibly_truncated",
    "stray": "input_stray_characters",
}

GZIP_MAGIC = b"\x1f\x8b"
ZIP_MAGIC = b"PK\x03\x04"
# A zip with no entries at all is only its end-of-directory record.
_EMPTY_ZIP_MAGIC = b"PK\x05\x06"
_ZIP_MAGICS = (ZIP_MAGIC, _EMPTY_ZIP_MAGIC)
# A zip member is streamed, never extracted, so an oversized one costs time,
# not memory or disk. Past this many bytes read out of the zip the read stops
# (for a gzipped member, the gzip bytes); the size the zip directory declares
# is not trusted. The largest real genotype
# text seen is about 0.4 GB; this leaves room for a zipped whole-genome VCF.
ZIP_MAX_MEMBER_BYTES = 4 << 30
# Compression methods the standard library reads (stored, deflate, bzip2, lzma).
_ZIP_METHODS = {
    zipfile.ZIP_STORED,
    zipfile.ZIP_DEFLATED,
    zipfile.ZIP_BZIP2,
    zipfile.ZIP_LZMA,
}
_ZIP_METHOD_NAMES = {9: "Deflate64", 10: "PKWARE implode", 93: "Zstandard", 95: "XZ", 98: "PPMd"}
# The 28-byte empty block that ends every complete BGZF file (SAM/BAM
# specification, section 4.1.2). A file cut at a block boundary is still a
# valid gzip stream; only this block's absence shows the cut.
BGZF_EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
_READ_CHUNK = 1 << 16

# Files already warned about in this process: a file is opened several times
# (detection, metadata, one or more parse passes) and each warning should
# appear once.
_warned: set[tuple[str, int, int, str]] = set()
# True while format detection sniffs a file: a small file can be read to its
# end there, before the caller has set up its warning output.
_quiet: ContextVar[bool] = ContextVar("allelix_parsers_quiet", default=False)


class DamagedFileError(ValueError):
    """A compressed genotype file ends early or holds corrupt data."""


class InputContainerError(ValueError):
    """A zip download Allelix cannot read as one genotype file.

    Several files in one zip, a password-protected member, a compression
    method Python cannot read, or a member past ``ZIP_MAX_MEMBER_BYTES``.
    The message says what to do instead.
    """


@contextmanager
def quiet_input_notices() -> Iterator[None]:
    """Hold back input notices (used by format detection)."""
    token = _quiet.set(True)
    try:
        yield
    finally:
        _quiet.reset(token)


def _warn_once(file_path: Path, kind: str, message: str) -> None:
    if _quiet.get():
        return
    try:
        stat = file_path.stat()
        key = (str(file_path.resolve()), stat.st_size, stat.st_mtime_ns, kind)
    except OSError:
        key = (str(file_path), -1, -1, kind)
    if key in _warned or not _notice_logger.isEnabledFor(logging.WARNING):
        return
    record = _notice_logger.makeRecord(
        _notice_logger.name,
        logging.WARNING,
        __file__,
        0,
        message,
        (),
        None,
        extra={"input_notice": INPUT_NOTICE_CODES[kind]},
    )
    # A read whose records a filter drops (the build pre-scan) does not use up
    # the one notice; the next read shows it.
    if not _notice_logger.filter(record):
        return
    _warned.add(key)
    _notice_logger.handle(record)


def _damaged(file_path: Path, detail: str) -> DamagedFileError:
    return DamagedFileError(
        f"{display_filename(file_path)} looks truncated or damaged ({detail}). "
        "Download or copy it again; the records after the damage cannot be read."
    )


def _is_bgzf_header(header: bytes) -> bool:
    """True when ``header`` starts a BGZF block (gzip with the ``BC`` extra subfield)."""
    return len(header) >= 14 and header[3] & 0x04 != 0 and header[12:14] == b"BC"


class _GzipMembers(io.RawIOBase):
    """Decompress every gzip member of a file, naming damage instead of raising zlib errors.

    ``gzip.GzipFile`` raises ``EOFError`` for a stream cut inside a member
    and ``BadGzipFile`` for bytes after the last member that are not gzip
    data. Here a cut or corrupt member raises ``DamagedFileError``, and
    non-gzip bytes after at least one complete member are ignored with a
    warning, as the ``gzip`` command does. zlib checks each member's CRC
    and length trailer. Reaching the end of a BGZF file runs the
    end-of-file block check; detection never reads that far, so the
    warning comes from a parse.
    """

    def __init__(
        self,
        file_path: Path,
        raw: IO[bytes] | None = None,
        *,
        max_trailing: int | None = None,
    ) -> None:
        super().__init__()
        self._path = file_path
        # ``raw`` is a stream inside a container (a zip member): it is read
        # from its start, and the BGZF end-block check, which seeks in the
        # file itself, is skipped.
        self._in_container = raw is not None
        self._raw = raw if raw is not None else open(file_path, "rb")  # noqa: SIM115
        self._max_trailing = max_trailing
        self._in = b""  # compressed bytes read but not yet decompressed
        self._out = b""  # decompressed bytes; those before _pos are already returned
        self._pos = 0
        self._decomp: zlib._Decompress | None = None
        self._members = 0
        self._raw_bytes = 0
        self._done = False
        # In a container, the first and last compressed bytes seen on the
        # forward read stand in for the seek-based BGZF end-block check.
        self._head = b""
        self._tail = b""

    def _read_raw(self, size: int = -1) -> bytes:
        data = self._raw.read(size)
        self._raw_bytes += len(data)
        if self._in_container and data:
            if len(self._head) < 14:
                self._head += data[: 14 - len(self._head)]
            self._tail = (self._tail + data)[-len(BGZF_EOF_BLOCK) :]
        return data

    def readable(self) -> bool:
        return True

    def close(self) -> None:
        if not self.closed:
            self._raw.close()
        super().close()

    def readinto(self, buffer: memoryview) -> int:  # type: ignore[override]
        while self._pos >= len(self._out) and not self._done:
            self._fill()
        size = min(len(buffer), len(self._out) - self._pos)
        buffer[:size] = self._out[self._pos : self._pos + size]
        self._pos += size
        return size

    def _fill(self) -> None:
        if self._decomp is None:
            self._start_member()
            return
        if self._decomp.unconsumed_tail:
            data = self._decomp.unconsumed_tail
        else:
            data = self._in or self._read_raw(_READ_CHUNK)
            self._in = b""
        if not data:
            raise _damaged(self._path, "the compressed data ends in the middle of a block")
        try:
            self._out = self._decomp.decompress(data, _READ_CHUNK)
            self._pos = 0
        except zlib.error as exc:
            raise _damaged(self._path, f"corrupt compressed data: {exc}") from exc
        if self._decomp.eof:
            self._in = self._decomp.unused_data
            self._decomp = None
            self._members += 1

    def _start_member(self) -> None:
        if (
            self._max_trailing is not None
            and self._members >= 1024
            and self._raw_bytes >= max(self._max_trailing * 2, _READ_CHUNK * 2)
        ):
            self._done = True
            return
        while len(self._in) < 2:
            more = self._read_raw(_READ_CHUNK)
            if not more:
                break
            self._in += more
        if not self._in:
            self._done = True
            if self._members and self._in_container:
                if _is_bgzf_header(self._head) and self._tail != BGZF_EOF_BLOCK:
                    _warn_bgzf_end(self._path)
            elif self._members:
                _check_bgzf_end(self._path)
            return
        if self._in[:2] == GZIP_MAGIC:
            self._decomp = zlib.decompressobj(wbits=31)
            return
        if self._members == 0:
            raise _damaged(self._path, "not gzip data")
        trailing = len(self._in)
        self._in = b""
        capped = False
        while True:
            if self._max_trailing is not None and trailing >= self._max_trailing:
                capped = True
                break
            more = self._read_raw(_READ_CHUNK)
            if not more:
                break
            trailing += len(more)
        self._done = True
        count_text = f"at least {trailing}" if capped else f"{trailing}"
        _warn_once(
            self._path,
            "trailing",
            f"{display_filename(self._path)}: ignored {count_text} bytes after the end of the "
            "compressed data (they are not gzip data); every complete record was read",
        )


def _check_bgzf_end(file_path: Path) -> None:
    """Warn when a BGZF file lacks its end-of-file block (a cut at a block boundary)."""
    with open(file_path, "rb") as raw:
        header = raw.read(14)
        if not _is_bgzf_header(header):
            return
        raw.seek(0, io.SEEK_END)
        size = raw.tell()
        if size >= len(BGZF_EOF_BLOCK):
            raw.seek(size - len(BGZF_EOF_BLOCK))
            if raw.read() == BGZF_EOF_BLOCK:
                return
    _warn_bgzf_end(file_path)


def _warn_bgzf_end(file_path: Path) -> None:
    _warn_once(
        file_path,
        "bgzf-eof",
        f"{display_filename(file_path)} does not end with the BGZF end-of-file block, so it "
        "may be truncated: an interrupted download or copy loses the records after the cut "
        "without any other sign",
    )


# How much of an unclaimed gzip file's start is decompressed to tell damage
# from an unknown format, in and out.
_GZIP_PROBE_BYTES = 64 << 10


def check_gzip_start(file_path: Path) -> None:
    """Raise ``DamagedFileError`` when a gzip or zip-wrapped start cannot be decompressed.

    For a file no parser claimed: a cut within its first bytes (including in a
    later gzip member reached within the probe budget) is damage, not an
    unknown format. At most ``_GZIP_PROBE_BYTES`` are produced; a complete
    stream or a start that fills that budget is not damage, nor is a plain
    uncompressed file.
    """
    try:
        with open(file_path, "rb") as raw:
            magic = raw.read(4)
    except OSError:
        return
    if magic in _ZIP_MAGICS or magic[:2] == GZIP_MAGIC:
        try:
            with quiet_input_notices():
                fh, bounded = _open_probe_text_with_reader(
                    file_path, max_bytes=_GZIP_PROBE_BYTES, errors="replace"
                )
                with fh:
                    while fh.read(_READ_CHUNK):
                        pass
                    if bounded.lookahead_error is not None:
                        raise bounded.lookahead_error
        except OSError:
            return


def _is_debris(info: zipfile.ZipInfo) -> bool:
    """Directories and macOS archive debris are not members (``__MACOSX/``, ``.DS_Store``)."""
    name = info.filename
    return info.is_dir() or name.startswith("__MACOSX/") or name.rsplit("/", 1)[-1] == ".DS_Store"


def _zip_member(file_path: Path, archive: zipfile.ZipFile) -> zipfile.ZipInfo:
    """The one genotype member of ``archive``, or the error that says why not."""
    label = display_filename(file_path)
    members = [info for info in archive.infolist() if not _is_debris(info)]
    if not members:
        raise InputContainerError(f"{label} is a zip file with no file in it.")
    if len(members) > 1:
        names = ", ".join(info.filename for info in members[:5])
        more = f" and {len(members) - 5} more" if len(members) > 5 else ""
        raise InputContainerError(
            f"{label} is a zip file holding {len(members)} files ({names}{more}). "
            "Allelix reads a zip with one genotype file in it; unzip this one and pass "
            "the genotype file itself."
        )
    (member,) = members
    if member.flag_bits & 0x1:
        raise InputContainerError(
            f"{label} is a password-protected zip file. Unzip it first and pass "
            "the genotype file itself."
        )
    if member.compress_type not in _ZIP_METHODS:
        method = _ZIP_METHOD_NAMES.get(member.compress_type, f"method {member.compress_type}")
        raise InputContainerError(
            f"{label} is compressed with {method}, which Allelix cannot read. "
            "Unzip it first and pass the genotype file itself."
        )
    if member.file_size > ZIP_MAX_MEMBER_BYTES:
        raise _too_big(file_path)
    return member


def _too_big(file_path: Path) -> InputContainerError:
    limit_gib = ZIP_MAX_MEMBER_BYTES / (1 << 30)
    return InputContainerError(
        f"{display_filename(file_path)} holds a file over {limit_gib:g} GiB "
        "unzipped, more than Allelix reads from a zip. Unzip it, or gzip it instead, "
        "and pass that file."
    )


def check_container(file_path: Path) -> None:
    """Raise now when ``file_path`` is a zip Allelix cannot read as one genotype file.

    Reads the zip directory only. Format detection calls it first, so a
    damaged zip or one with several files gets its own error instead of
    "No parser recognized" (each parser's ``can_parse`` treats an unreadable
    file as not its format). Anything that is not a zip passes.
    """
    try:
        with open(file_path, "rb") as raw:
            if raw.read(4) not in _ZIP_MAGICS:
                return
    except OSError:
        return
    try:
        with zipfile.ZipFile(file_path) as archive:
            _zip_member(file_path, archive)
    except zipfile.BadZipFile as exc:
        raise _damaged(file_path, f"the zip directory is missing or corrupt: {exc}") from exc


class _BoundedCompressedZipMember:
    """Stream a BZIP2 or LZMA zip member with per-call ``max_length`` bounds.

    Python's ``zipfile.ZipExtFile`` passes ``max_length`` only to zlib
    (``ZIP_DEFLATED``) and calls ``BZ2Decompressor.decompress(data)`` /
    ``LZMADecompressor.decompress(data)`` unbounded. Streaming the member's
    validated compressed payload directly caps every decoder call to the
    caller's buffer size while still verifying CRC-32 at EOF.
    """

    def __init__(self, file_path: Path, info: zipfile.ZipInfo) -> None:
        self._name = info.filename
        self._compress_type = info.compress_type
        self._flag_bits = info.flag_bits
        self._comp_left = info.compress_size
        self._expected_crc = info.CRC
        self._running_crc = 0
        self._eof = False
        self._crc_checked = False
        self._closed = False
        self._lzma_hdr = b""
        self._decomp: bz2.BZ2Decompressor | lzma.LZMADecompressor | None = (
            bz2.BZ2Decompressor() if info.compress_type == zipfile.ZIP_BZIP2 else None
        )
        self._raw = open(file_path, "rb")  # noqa: SIM115
        try:
            self._raw.seek(info.header_offset)
            hdr = self._raw.read(30)
            if len(hdr) != 30 or hdr[:4] != ZIP_MAGIC:
                raise zipfile.BadZipFile("Bad magic number for file header")
            fname_len, extra_len = struct.unpack("<HH", hdr[26:30])
            self._raw.seek(info.header_offset + 30 + fname_len + extra_len)
        except BaseException:
            self.close()
            raise

    @property
    def closed(self) -> bool:
        return self._closed

    def close(self) -> None:
        if not self._closed:
            self._closed = True
            self._raw.close()

    def _read_compressed(self, limit: int = _READ_CHUNK) -> bytes:
        want = min(limit, self._comp_left)
        if want <= 0:
            return b""
        data = self._raw.read(want)
        if not data:
            raise EOFError("Truncated compressed zip member")
        self._comp_left -= len(data)
        return data

    def _finish_crc(self) -> None:
        self._eof = True
        if not self._crc_checked:
            self._crc_checked = True
            if self._comp_left > 0 or (
                self._decomp is not None and bool(self._decomp.unused_data)
            ):
                raise zipfile.BadZipFile(
                    f"Compressed stream for {self._name!r} ended before declared compressed extent"
                )
            if self._running_crc != self._expected_crc:
                raise zipfile.BadZipFile(f"Bad CRC-32 for file {self._name!r}")

    def read(self, size: int = -1) -> bytes:
        if self._closed:
            raise ValueError("I/O operation on closed file.")
        if self._eof or size == 0:
            return b""
        limit = _READ_CHUNK if size < 0 else size
        while not self._eof:
            chunk = b""
            if self._decomp is None:
                while len(self._lzma_hdr) < 4:
                    more = self._read_compressed(max(4, min(_READ_CHUNK, self._comp_left)))
                    if not more:
                        raise zipfile.BadZipFile("Truncated LZMA header in zip member")
                    self._lzma_hdr += more
                (psize,) = struct.unpack("<H", self._lzma_hdr[2:4])
                if psize == 0 or psize > 64:
                    raise zipfile.BadZipFile(f"Invalid LZMA properties size: {psize}")
                need = 4 + psize
                while len(self._lzma_hdr) < need:
                    more = self._read_compressed(
                        max(need - len(self._lzma_hdr), min(_READ_CHUNK, self._comp_left))
                    )
                    if not more:
                        raise zipfile.BadZipFile("Truncated LZMA properties in zip member")
                    self._lzma_hdr += more
                props = self._lzma_hdr[4:need]
                chunk = self._lzma_hdr[need:]
                self._lzma_hdr = b""
                self._decomp = lzma.LZMADecompressor(
                    lzma.FORMAT_RAW,
                    filters=[
                        lzma._decode_filter_properties(lzma.FILTER_LZMA1, props)  # type: ignore[attr-defined]
                    ],
                )
            elif self._decomp.needs_input:
                if self._comp_left <= 0:
                    if not self._decomp.eof and (
                        self._compress_type == zipfile.ZIP_BZIP2 or (self._flag_bits & 0x02)
                    ):
                        raise EOFError("Compressed zip member ended before end-of-stream marker")
                    self._finish_crc()
                    break
                chunk = self._read_compressed(_READ_CHUNK)
            out = self._decomp.decompress(chunk, max_length=limit)
            if out:
                self._running_crc = zlib.crc32(out, self._running_crc) & 0xFFFFFFFF
            if self._decomp.eof:
                self._finish_crc()
            if out:
                return out
        return b""


class _ZipMember(io.RawIOBase):
    """Stream the single member of a zip, naming damage and stopping at the size cap.

    zipfile stops reading a member at the size its entry declares and drops
    the rest without a word when the CRC was written for the shorter data.
    The member is opened with that size lifted, so every byte of the
    compressed data is read (and the CRC still checked), and a member whose
    data is longer or shorter than its entry declares is damage.
    """

    def __init__(self, file_path: Path) -> None:
        super().__init__()
        self._archive: zipfile.ZipFile | None = None
        self._member: IO[bytes] | _BoundedCompressedZipMember | None = None
        self._path = file_path
        self._declared = 0
        self._read = 0
        try:
            try:
                self._archive = zipfile.ZipFile(file_path)
            except zipfile.BadZipFile as exc:
                raise _damaged(
                    file_path, f"the zip directory is missing or corrupt: {exc}"
                ) from exc
            info = _zip_member(file_path, self._archive)
            self._declared = info.file_size
            unbounded = copy.copy(info)
            # Far past the cap, so the cap and size checks below run first.
            unbounded.file_size = 1 << 62
            try:
                member = self._archive.open(unbounded)
            except zipfile.BadZipFile as exc:
                raise _damaged(file_path, f"corrupt zip member: {exc}") from exc
            if info.compress_type in (zipfile.ZIP_BZIP2, zipfile.ZIP_LZMA):
                # Local header, overlap, and flag checks ran in open() with zero
                # decompression; switch to the max_length-capped reader.
                member.close()
                try:
                    self._member = _BoundedCompressedZipMember(file_path, info)
                except zipfile.BadZipFile as exc:
                    raise _damaged(file_path, f"corrupt zip member: {exc}") from exc
            else:
                self._member = member
        except BaseException:
            # Preserve the meaningful refusal even if acquired-resource cleanup
            # also fails. close() attempts every acquired resource and the base.
            with suppress(BaseException):
                self.close()
            raise

    def readable(self) -> bool:
        return True

    def close(self) -> None:
        member, archive = getattr(self, "_member", None), getattr(self, "_archive", None)
        # Detach first: repeated close/GC never retries disposed owners, even
        # when a close raises before releasing its own internal resource.
        self._member = None
        self._archive = None
        failure: BaseException | None = None
        for resource in (member, archive):
            if resource is not None:
                try:
                    resource.close()
                except BaseException as exc:
                    if failure is None:
                        failure = exc
        try:
            super().close()
        except BaseException as exc:
            if failure is None:
                failure = exc
        if failure is not None:
            raise failure

    def readinto(self, buffer: memoryview) -> int:  # type: ignore[override]
        member = self._member
        if member is None:
            raise ValueError("I/O operation on closed file.")
        try:
            data = member.read(len(buffer))
        except (
            zipfile.BadZipFile,
            zlib.error,
            EOFError,
            ValueError,
            OSError,
            lzma.LZMAError,
        ) as exc:
            # A CRC failure, corrupt compressed data or a member cut short.
            raise _damaged(self._path, f"corrupt zip member: {exc}") from exc
        self._read += len(data)
        if self._read > self._declared:
            if self._read > ZIP_MAX_MEMBER_BYTES:
                raise _too_big(self._path)
            raise _damaged(
                self._path,
                f"the zip member holds more than the {self._declared:,} bytes its entry declares",
            )
        if not data and len(buffer) and self._read < self._declared:
            raise _damaged(
                self._path,
                f"the zip member ends after {self._read:,} of the {self._declared:,} bytes "
                "its entry declares",
            )
        buffer[: len(data)] = data
        return len(data)


# Characters typed before the first ``#`` of a file's first line (``X#AncestryDNA
# raw data download``): at most this many are dropped, with a notice.
STRAY_PREFIX_MAX = 8


class _StrayPrefixText(io.TextIOBase):
    """Text that drops a few characters typed before the first ``#`` of line one.

    Only the first non-blank line, only when it does not start with ``#``
    but has one within ``STRAY_PREFIX_MAX`` characters. What follows still
    has to pass each reader's own header check, so a reader recognises the
    file only by its real banner. The dropped characters are reported once
    (input notice ``input_stray_characters``).
    """

    def __init__(
        self,
        inner: TextIO,
        file_path: Path,
        *,
        bounded: _BoundedBinaryReader | None = None,
    ) -> None:
        super().__init__()
        self._inner = inner
        self._path = file_path
        self._first = True
        self._bounded = bounded

    @property
    def probe_exhausted(self) -> bool:
        """True when a bounded probe stopped because its byte budget ran out (not EOF)."""
        return self._bounded is not None and self._bounded.exhausted

    def readable(self) -> bool:
        return True

    def readline(self, size: int | None = -1) -> str:  # type: ignore[override]
        line = self._inner.readline(-1 if size is None else size)
        if self._first and line.strip():
            self._first = False
            hash_at = line.find("#")
            if 0 < hash_at <= STRAY_PREFIX_MAX:
                _warn_once(
                    self._path,
                    "stray",
                    f"{display_filename(self._path)}: {hash_at} character(s) before the first '#' "
                    "on its first line were ignored; the file looks edited.",
                )
                line = line[hash_at:]
        return line

    def __iter__(self) -> Iterator[str]:  # type: ignore[override]
        # Only the first non-blank line can carry stray characters: once it is
        # read, lines come straight from the inner stream, not one call each.
        self._checkClosed()
        return iter(self._inner) if not self._first else self._first_lines()

    def _first_lines(self) -> Iterator[str]:
        while self._first:
            line = self.readline()
            if not line:
                return
            yield line
        # Not ``yield from``: closing an abandoned loop's generator would
        # close the inner stream too.
        for line in self._inner:
            yield line

    def read(self, size: int | None = -1) -> str:
        if self._first and (size is None or size < 0):
            return self.readline() + self._inner.read()
        return self._inner.read(-1 if size is None else size)

    def close(self) -> None:
        self._inner.close()
        super().close()


def _utf8_seq_length(lead: int) -> int:
    """Expected byte length for a UTF-8 lead byte (RFC 3629), or 0 if invalid."""
    if 0xC2 <= lead <= 0xDF:
        return 2
    if 0xE0 <= lead <= 0xEF:
        return 3
    if 0xF0 <= lead <= 0xF4:
        return 4
    return 0


def _is_valid_utf8_prefix(seq: bytes) -> bool:
    """True when ``seq`` (1..4 bytes) is a legal RFC 3629 UTF-8 sequence or prefix."""
    if not seq:
        return True
    b0 = seq[0]
    expected = _utf8_seq_length(b0)
    if expected == 0 or len(seq) > expected:
        return False
    if len(seq) >= 2:
        b1 = seq[1]
        if b0 == 0xE0:
            if not 0xA0 <= b1 <= 0xBF:
                return False
        elif b0 == 0xED:
            if not 0x80 <= b1 <= 0x9F:  # exclude UTF-16 surrogates U+D800..U+DFFF
                return False
        elif b0 == 0xF0:
            if not 0x90 <= b1 <= 0xBF:
                return False
        elif b0 == 0xF4:
            if not 0x80 <= b1 <= 0x8F:  # exclude > U+10FFFF
                return False
        elif not 0x80 <= b1 <= 0xBF:
            return False
    return all(0x80 <= b <= 0xBF for b in seq[2:])


class _BoundedBinaryReader(io.RawIOBase):
    """Cap total decompressed bytes yielded from an underlying binary stream."""

    def __init__(
        self,
        inner: io.RawIOBase | io.BufferedIOBase | IO[bytes],
        limit: int,
    ) -> None:
        super().__init__()
        self._inner = inner
        self._remaining = max(0, limit)
        self._probed_eof = False
        self.exhausted = False
        self.lookahead_bytes: bytes = b""
        self.lookahead_error: DamagedFileError | None = None

    def _probe_more(self) -> bytes:
        """Bounded lookahead (<= 3 bytes) across short reads until 3 bytes or physical EOF."""
        if self._probed_eof:
            return self.lookahead_bytes
        self._probed_eof = True
        chunks: list[bytes] = []
        got = 0
        try:
            while got < 3:
                peek = self._inner.read(3 - got)
                if not peek:
                    break
                chunks.append(peek)
                got += len(peek)
        except DamagedFileError as exc:
            self.exhausted = True
            self.lookahead_error = exc
            self.lookahead_bytes = b"".join(chunks)
            return self.lookahead_bytes
        except OSError:
            self.exhausted = True
            self.lookahead_bytes = b"".join(chunks)
            return self.lookahead_bytes
        self.lookahead_bytes = b"".join(chunks)
        self.exhausted = bool(self.lookahead_bytes)
        return self.lookahead_bytes

    def readable(self) -> bool:
        return True

    def readinto(self, buffer: memoryview) -> int:  # type: ignore[override]
        if self._remaining <= 0:
            self._probe_more()
            return 0
        want = min(len(buffer), self._remaining)
        data = self._inner.read(want)
        if not data:
            self._probed_eof = True
            return 0
        self._remaining -= len(data)
        if self._remaining == 0 and not self._probed_eof:
            self._probe_more()
        n = len(data)
        buffer[:n] = data
        return n

    def close(self) -> None:
        if not self.closed:
            self._inner.close()
        super().close()


class _ProbeTextStream(io.TextIOBase):
    """Incremental UTF-8 + universal-newline text stream over a bounded binary probe.

    Preserves Python's incremental UTF-8 and universal-newline decoder state
    across reads (including gzip member boundaries) and discards only a
    validated incomplete trailing multi-byte UTF-8 suffix when the probe byte
    budget runs out mid-character. Malformed UTF-8 (including surrogates like
    ``ED A0 80``, overlongs, or > U+10FFFF) and truncated UTF-8 at physical EOF
    still raise ``UnicodeDecodeError`` under ``errors="strict"``.
    """

    def __init__(
        self,
        bounded: _BoundedBinaryReader,
        *,
        errors: str = "strict",
        chunk_size: int = _READ_CHUNK,
    ) -> None:
        super().__init__()
        self._bounded = bounded
        self._errors = errors
        self._utf8_decoder = codecs.getincrementaldecoder("utf-8-sig")(errors)
        self._decoder = io.IncrementalNewlineDecoder(self._utf8_decoder, translate=True)
        self._chunk_size = max(1, chunk_size)
        self._buf = ""
        self._pos = 0
        self._eof = False

    def readable(self) -> bool:
        return True

    def _validate_and_drop_pending_utf8(self) -> None:
        """Validate pending UTF-8 prefix with lookahead before discarding at budget cut."""
        pending, _flag = self._utf8_decoder.getstate()
        if not pending:
            return
        expected = _utf8_seq_length(pending[0])
        need = max(0, expected - len(pending))
        extra = self._bounded.lookahead_bytes[:need]
        combined = pending + extra
        complete = expected > 0 and len(combined) == expected
        valid_prefix = expected > 0 and _is_valid_utf8_prefix(combined)
        if not valid_prefix or (not complete and self._bounded.lookahead_error is None):
            if self._errors == "strict":
                self._utf8_decoder.decode(b"", final=True)
            return
        if complete:
            probe_dec = codecs.getincrementaldecoder("utf-8-sig")("strict")
            probe_dec.setstate(self._utf8_decoder.getstate())
            try:
                probe_dec.decode(extra, final=False)
            except UnicodeDecodeError:
                if self._errors == "strict":
                    raise
                return
        self._utf8_decoder.setstate((b"", 0))

    def _fill(self) -> bool:
        if self._eof:
            return False
        while self._pos >= len(self._buf):
            raw = self._bounded.read(self._chunk_size)
            if not raw:
                self._eof = True
                if self._bounded.exhausted:
                    self._validate_and_drop_pending_utf8()
                tail = self._decoder.decode(b"", final=True)
                if tail:
                    self._buf = tail
                    self._pos = 0
                    return True
                return False
            text = self._decoder.decode(raw, final=False)
            if text:
                self._buf = text
                self._pos = 0
                return True
        return True

    def readline(self, size: int | None = -1) -> str:  # type: ignore[override]
        self._checkClosed()
        limit = None if size is None or size < 0 else size
        if limit == 0:
            return ""
        parts: list[str] = []
        remaining = limit
        while True:
            if self._pos >= len(self._buf) and not self._fill():
                break
            avail = self._buf[self._pos :]
            nl = avail.find("\n")
            take = nl + 1 if nl != -1 else len(avail)
            if remaining is not None and take > remaining:
                take = remaining
            parts.append(avail[:take])
            self._pos += take
            if nl != -1 and take == nl + 1:
                break
            if remaining is not None:
                remaining -= take
                if remaining <= 0:
                    break
        return "".join(parts)

    def read(self, size: int | None = -1) -> str:
        self._checkClosed()
        limit = None if size is None or size < 0 else size
        if limit == 0:
            return ""
        parts: list[str] = []
        remaining = limit
        while True:
            if self._pos >= len(self._buf) and not self._fill():
                break
            avail = self._buf[self._pos :]
            take = len(avail) if remaining is None else min(len(avail), remaining)
            parts.append(avail[:take])
            self._pos += take
            if remaining is not None:
                remaining -= take
                if remaining <= 0:
                    break
        return "".join(parts)

    def close(self) -> None:
        if not self.closed:
            self._bounded.close()
        super().close()


def open_probe_text(
    file_path: Path,
    *,
    max_bytes: int = _GZIP_PROBE_BYTES,
    errors: str = "strict",
) -> TextIO:
    """Open ``file_path`` for bounded format detection with stray-prefix handling."""
    inner, bounded = _open_probe_text_with_reader(file_path, max_bytes=max_bytes, errors=errors)
    return cast("TextIO", _StrayPrefixText(inner, file_path, bounded=bounded))


def _open_probe_text(
    file_path: Path,
    *,
    max_bytes: int = _GZIP_PROBE_BYTES,
    errors: str = "strict",
) -> TextIO:
    """Open ``file_path`` with a strict ``max_bytes`` decompressed-input budget."""
    inner, _bounded = _open_probe_text_with_reader(file_path, max_bytes=max_bytes, errors=errors)
    return inner


def _open_probe_text_with_reader(
    file_path: Path,
    *,
    max_bytes: int = _GZIP_PROBE_BYTES,
    errors: str = "strict",
) -> tuple[TextIO, _BoundedBinaryReader]:
    """Open ``file_path`` with a strict ``max_bytes`` decompressed-input budget."""
    buf_size = max(1, min(_READ_CHUNK, max_bytes))
    with open(file_path, "rb") as raw:
        magic = raw.read(4)
    if magic in _ZIP_MAGICS:
        member = io.BufferedReader(_ZipMember(file_path), buf_size)
        try:
            head = member.peek(4)[:4]
            if head in _ZIP_MAGICS:
                raise InputContainerError(
                    f"{display_filename(file_path)} is a zip file holding another zip file. "
                    "Unzip it until you reach the genotype file, and pass that file."
                )
        except BaseException:
            member.close()
            raise
        gzipped = head[:2] == GZIP_MAGIC
        inner: io.RawIOBase | io.BufferedIOBase = (
            _GzipMembers(file_path, raw=member, max_trailing=max_bytes) if gzipped else member
        )
        bounded = _BoundedBinaryReader(inner, max_bytes)
        return (
            cast("TextIO", _ProbeTextStream(bounded, errors=errors, chunk_size=buf_size)),
            bounded,
        )
    if magic[:2] == GZIP_MAGIC:
        bounded = _BoundedBinaryReader(
            _GzipMembers(file_path, max_trailing=max_bytes),
            max_bytes,
        )
        return (
            cast("TextIO", _ProbeTextStream(bounded, errors=errors, chunk_size=buf_size)),
            bounded,
        )
    raw_file = open(file_path, "rb")  # noqa: SIM115
    bounded = _BoundedBinaryReader(raw_file, max_bytes)
    return (
        cast("TextIO", _ProbeTextStream(bounded, errors=errors, chunk_size=buf_size)),
        bounded,
    )


def open_genotype_text(file_path: Path, errors: str = "strict") -> TextIO:
    """``_open_genotype_text`` with stray characters before line one's ``#`` dropped."""
    return cast("TextIO", _StrayPrefixText(_open_genotype_text(file_path, errors), file_path))


def _open_genotype_text(file_path: Path, errors: str = "strict") -> TextIO:
    """Open a genotype file in text mode, gzipped or not, without a byte order mark.

    Sniffs the gzip magic bytes (``1f 8b``) rather than trusting the
    extension: FTDNA delivers ``.csv.gz`` and users rename files. Decodes
    ``utf-8-sig``, which drops a leading UTF-8 byte order mark and reads
    unmarked input exactly as ``utf-8`` does, so a signature or header
    check on the first line sees the same text either way.

    Gzip input is read by ``_GzipMembers``: a cut or corrupt stream raises
    ``DamagedFileError`` while reading, and a BGZF file read to its end
    without finding its end-of-file block is warned about once.

    A zip download (``PK`` magic bytes) is read from its one member,
    streamed and never extracted; the member may itself be gzipped. A zip
    with several files, a password or an unreadable compression method
    raises ``InputContainerError``; a damaged one ``DamagedFileError``.
    """
    with open(file_path, "rb") as raw:
        magic = raw.read(4)
    if magic in _ZIP_MAGICS:
        member = io.BufferedReader(_ZipMember(file_path), _READ_CHUNK)
        try:
            head = member.peek(4)[:4]
            if head in _ZIP_MAGICS:
                raise InputContainerError(
                    f"{display_filename(file_path)} is a zip file holding another zip file. "
                    "Unzip it until you reach the genotype file, and pass that file."
                )
        except BaseException:
            member.close()
            raise
        gzipped = head[:2] == GZIP_MAGIC
        stream: IO[bytes] = (
            io.BufferedReader(_GzipMembers(file_path, raw=member), _READ_CHUNK)
            if gzipped
            else member
        )
        return io.TextIOWrapper(stream, encoding="utf-8-sig", errors=errors)
    if magic[:2] == GZIP_MAGIC:
        return io.TextIOWrapper(
            io.BufferedReader(_GzipMembers(file_path), _READ_CHUNK),
            encoding="utf-8-sig",
            errors=errors,
        )
    return open(file_path, encoding="utf-8-sig", errors=errors)


# The largest position a cache can hold: SQLite's INTEGER is a signed 64-bit
# integer. A position below 1 names no base (2.7.1).
MAX_POSITION = 2**63 - 1


def parse_position(text: str) -> int:
    """An explicit position, 1 to ``MAX_POSITION``; ValueError for anything else.

    A readers' row with such a position is malformed and skipped, as a
    position that is not a number is.
    """
    position = int(text)
    if not 1 <= position <= MAX_POSITION:
        raise ValueError(f"position {text!r} is outside 1 to {MAX_POSITION}")
    return position


def parse_array_position(text: str) -> int:
    """An array row's position: ``parse_position``, or 0 for an unplaced call.

    Arrays write 0 for an rsID they did not place (PLINK's and GenomeStudio's
    code). Such a row is read as 2.7.0 read it, an rsID call with no locus:
    sources that match by rsID see it, and nothing looks it up by position.
    A VCF POS stays 1 or more (``parse_position``).
    """
    if int(text) == 0:  # "0", "00", " 0": every spelling 2.7.0's int() read as 0
        return 0
    return parse_position(text)


def first_nonblank_line(fh: TextIO, limit: int) -> str:
    """The first line of ``fh`` with any non-whitespace in it, or "" (within ``limit`` lines)."""
    for _ in range(limit):
        line = fh.readline()
        if not line or line.strip():
            return line
    return ""


def split_csv_line(line: str, columns: int | None = None) -> list[str]:
    """Split a comma-delimited line and strip surrounding quotes from each field.

    Implementation is ``line.split(",")`` followed by a per-field
    ``strip().strip('"')``. This is NOT a real CSV parser: a quoted field
    containing a literal comma yields the wrong column count and is
    silently dropped by callers' ``len(parts) != EXPECTED_COLUMNS``
    guard.

    Adequate for FTDNA / MyHeritage / Living DNA because every value in
    those exports is either an rsID, chromosome identifier, integer
    position, or concatenated genotype string — none of which contain
    commas. If a future format ever ships embedded commas in quoted
    fields, swap to ``csv.reader`` rather than relying on this helper.

    Strips both surrounding double quotes (``"rs1"``) and the
    double-double-quote variant some MyHeritage exports produce
    (``""rs1""``) — the latter via two iterations of the trailing
    ``strip('"')``.

    ``columns``: the format's column count. Trailing empty fields beyond
    it are dropped: a spreadsheet re-save pads every row to the widest
    column count (``"rs1","1","82154","AA",,,``), which would otherwise
    read as seven columns and be skipped. Fields up to ``columns`` are
    kept even when empty, so an empty genotype stays a no-call.
    """
    fields = [field.strip().strip('"') for field in line.split(",")]
    return fields if columns is None else strip_trailing_empty(fields, keep=columns)


def strip_trailing_empty(fields: list[str], keep: int = 0) -> list[str]:
    """Drop trailing empty fields (spreadsheet padding such as 'a,b,,,' -> ['a','b']).

    Never shortens the list below ``keep`` fields.
    """
    while len(fields) > keep and fields[-1] == "":
        fields.pop()
    return fields


def is_padding_only(line: str) -> bool:
    """True for a row of nothing but delimiters (``,,,``): an emptied spreadsheet row."""
    return not line.replace(",", "").replace("\t", "").replace('"', "").strip()


# Array files write a no-call as ``--``, ``00`` or ``NN`` (``-``, ``0`` or
# ``N`` per allele column). None of them is a base: each reads as a no-call.
NO_CALL_CODES = frozenset({NO_CALL_MARKER, "0", "N"})


def no_call_allele(allele: str) -> str:
    """``allele``, or ``NO_CALL_MARKER`` when it is a no-call code."""
    return NO_CALL_MARKER if allele.strip().upper() in NO_CALL_CODES else allele


def split_genotype(genotype: str) -> tuple[str, str]:
    """Split a concatenated genotype field into two alleles.

    ``"AG"`` -> ``("A", "G")``; ``"--"``, ``"00"`` and ``"NN"`` ->
    ``("-", "-")``; ``"A"`` -> ``("A", "A")``: a one-letter call is
    haploid, and ``is_haploid_call`` says so (the Variant carries
    ``haploid``). A one-letter ``-``, ``0`` or ``N`` is a no-call.
    """
    if len(genotype) == 2:
        return no_call_allele(genotype[0]), no_call_allele(genotype[1])
    if len(genotype) == 1:
        allele = no_call_allele(genotype)
        return allele, allele
    logger.warning("Unexpected genotype format %r — treating as no-call", genotype)
    return NO_CALL_MARKER, NO_CALL_MARKER


def is_haploid_call(genotype: str) -> bool:
    """True for a one-letter call: the file declares one copy (ADR-0050)."""
    return len(genotype) == 1 and genotype.upper() not in NO_CALL_CODES


# PLINK's and Illumina's codes for X, Y, the pseudo-autosomal region (on X
# coordinates) and MT; AncestryDNA writes the same numbers.
_NUMERIC_CHROMOSOMES = {"23": "X", "24": "Y", "25": "X", "XY": "X", "26": "MT"}


_STANDARD_CHROMOSOMES = frozenset([*(str(n) for n in range(1, 23)), "X", "Y", "MT"])


def summary_chromosome(chrom: str) -> str:
    """The name a per-chromosome count lists for a call's chromosome.

    A standard chromosome (1-22, X, Y, MT, under any spelling or numeric
    code) by its lookup name; any other contig exactly as the reader gave it.
    """
    name = normalize_chromosome(chrom)
    return name if name in _STANDARD_CHROMOSOMES else chrom


def numeric_chromosome_code(chrom: str) -> str | None:
    """A numeric or XY chromosome code as written, ``chr`` dropped; None for any other name."""
    stripped = chrom[3:] if chrom[:3].lower() == "chr" else chrom
    return stripped if stripped.upper() in _NUMERIC_CHROMOSOMES else None


def is_par_code(chrom: str) -> bool:
    """Whether the file names the call's chromosome ``25`` or ``XY``: the pseudo-autosomal region.

    Lookups read it as X (:func:`normalize_chromosome`); PLINK output keeps
    the file's own designation.
    """
    stripped = chrom[3:] if chrom[:3].lower() == "chr" else chrom
    return stripped.upper() in ("25", "XY")


# A pure function of the string, called for every record: memoised. The bound keeps a file that
# names a new contig on every line from growing the cache; real files name a few hundred.
@functools.lru_cache(maxsize=4096)
def normalize_chromosome(chrom: str) -> str:
    """Normalize a chromosome identifier to Allelix's canonical bare form.

    VCF/UCSC sources commonly prefix chromosomes with ``chr`` (``chr1``,
    ``chrX``, ``chrM``). Allelix's internal representation uses the bare
    form (``1``, ``X``, ``MT``). Returns the bare form regardless of input.

    Mappings:
      - ``chr1`` / ``CHR1`` / ``1`` -> ``1``
      - ``chrX`` / ``chrx`` / ``X`` / ``x`` -> ``X`` (same for Y)
      - ``chrM`` / ``chrm`` / ``chrMT`` / ``chrmt`` / ``M`` / ``MT`` /
        ``m`` / ``mt`` -> ``MT``
      - Numeric sex and mitochondrial codes (PLINK, Illumina GenomeStudio,
        AncestryDNA): ``23`` -> ``X``, ``24`` -> ``Y``, ``25`` / ``XY`` (the
        pseudo-autosomal region, on X coordinates) -> ``X``, ``26`` -> ``MT``.
        ``0`` (unplaced) is an unknown contig.
      - Unknown contigs (``chrUn_*``, ``GL00*``, etc.) pass through unchanged
        after the optional ``chr`` strip — downstream code decides whether
        to skip them. Case is preserved for unknown contigs.

    Mitochondrial nomenclature varies: GRCh37 chrMT, GRCh38 chrM, some
    VCFs ship bare M. All collapse to MT for Allelix.

    Standard chromosome names (1-22, X, Y, M, MT) are normalized to
    upper case so a pipeline that lowercases the CHROM column doesn't
    silently miss every annotation database lookup. Unknown contigs
    preserve case because their identifiers are opaque and the
    canonical-vs-non-canonical distinction is what matters.
    """
    if not chrom:
        return chrom
    # Strip case-insensitive 'chr' prefix
    stripped = chrom[3:] if chrom[:3].lower() == "chr" else chrom
    upper = stripped.upper()
    # Collapse mitochondrial variants to canonical MT
    if upper in ("M", "MT"):
        return "MT"
    # Standard sex chromosomes normalize to uppercase
    if upper in ("X", "Y"):
        return upper
    # Numeric and PAR codes name the same chromosomes
    numeric = _NUMERIC_CHROMOSOMES.get(upper)
    if numeric is not None:
        return numeric
    # Autosomes (digits) are unchanged by upper(); return as-is
    if stripped.isdigit():
        return stripped
    # Unknown contigs (GL00*, chrUn_*, alts) preserve case
    return stripped


__all_rsid_helpers__ = (is_rsid, normalize_rsid)
