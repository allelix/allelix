# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Derived key sidecars beside a cache (ADR-0071).

A sidecar (``<cache file name>.keys``) holds answers read once from its
cache: a fixed query's rows, or a complete key set. ``allelix db update`` is
its only writer; the analysis commands only read it. A reader that gets
None from ``load`` (no file, another format, another byte order, a damaged
section, or a stamp that no longer matches the cache) takes the SQL path the
sidecar replaces, so output never depends on it.

The file is a header line (``MAGIC``), one JSON line, then the sections'
bytes. The JSON names the kind, the byte order, the stamp, and each
section: an ``array`` (``array.array`` typecode and item count) or ``json``,
with its offset, length and CRC-32.
"""

from __future__ import annotations

import json
import os
import sys
import zlib
from array import array
from typing import TYPE_CHECKING, Any

from allelix.databases.manager import get_database_info
from allelix.databases.staging import owned_staging

if TYPE_CHECKING:
    from collections.abc import Mapping
    from pathlib import Path

MAGIC = b"ALLELIX-SIDECAR\n"
FORMAT = 1
SUFFIX = ".keys"

Section = array | list | dict


def sidecar_path(db_path: Path) -> Path:
    """Where ``db_path``'s sidecar lives: beside it, named ``<cache file name>.keys``."""
    return db_path.with_name(db_path.name + SUFFIX)


def stamp_of(db_path: Path, record_name: str) -> dict[str, Any] | None:
    """The cache as a sidecar is stamped against; None without a version row.

    Its ``database_versions`` row, its file size and its modification time
    in nanoseconds.
    """
    try:
        stat = db_path.stat()
    except OSError:
        return None
    info = get_database_info(db_path, record_name)
    if info is None:
        return None
    return {
        "record": record_name,
        "version_row": {key: info.get(key) for key in sorted(info)},
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def write(
    db_path: Path,
    record_name: str,
    kind: str,
    stamp: Mapping[str, Any],
    sections: Mapping[str, Section],
) -> bool:
    """Write ``db_path``'s sidecar from ``sections`` read under ``stamp``.

    The cache is stamped again first: if it changed while the sections were
    read, nothing is written and False is returned. The file is written
    under a staging name beside the cache and then moved into place.
    """
    if stamp_of(db_path, record_name) != dict(stamp):
        return False
    payload: list[bytes] = []
    described: list[dict[str, Any]] = []
    offset = 0
    for name, value in sections.items():
        if isinstance(value, array):
            data = value.tobytes()
            entry = {
                "name": name,
                "type": "array",
                "typecode": value.typecode,
                "count": len(value),
            }
        else:
            data = json.dumps(value, separators=(",", ":")).encode()
            entry = {"name": name, "type": "json"}
        entry.update(offset=offset, length=len(data), crc32=zlib.crc32(data))
        described.append(entry)
        payload.append(data)
        offset += len(data)
    header = {
        "format": FORMAT,
        "kind": kind,
        "byteorder": sys.byteorder,
        "stamp": dict(stamp),
        "sections": described,
    }
    target = sidecar_path(db_path)
    with owned_staging(target) as staged:
        with staged.open("wb") as fh:
            fh.write(MAGIC)
            fh.write(json.dumps(header, sort_keys=True).encode() + b"\n")
            for data in payload:
                fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(staged, target)
    return True


class Sidecar:
    """A loaded sidecar: its sections by name, each read when first asked for."""

    def __init__(self, raw: bytes, start: int, sections: dict[str, dict[str, Any]]) -> None:
        """Hold the file's bytes, where its sections start, and the header's sections."""
        self._raw = raw
        self._start = start
        self._sections = sections

    def __contains__(self, name: str) -> bool:
        """True when the header names section ``name``."""
        return name in self._sections

    def section(self, name: str) -> Section | None:
        """The section ``name``, or None when the sidecar lacks it or it is damaged."""
        entry = self._sections.get(name)
        if entry is None:
            return None
        begin = self._start + entry["offset"]
        data = self._raw[begin : begin + entry["length"]]
        if len(data) != entry["length"] or zlib.crc32(data) != entry["crc32"]:
            return None
        if entry["type"] == "json":
            return json.loads(data)
        values = array(entry["typecode"])
        values.frombytes(data)
        return values if len(values) == entry["count"] else None


def load(db_path: Path, record_name: str, kind: str) -> Sidecar | None:
    """``db_path``'s sidecar when it is whole and stamped against the cache as it is now."""
    path = sidecar_path(db_path)
    try:
        raw = path.read_bytes()
    except OSError:
        return None
    if not raw.startswith(MAGIC):
        return None
    end = raw.find(b"\n", len(MAGIC))
    if end < 0:
        return None
    try:
        header = json.loads(raw[len(MAGIC) : end])
    except ValueError:
        return None
    if (
        not isinstance(header, dict)
        or header.get("format") != FORMAT
        or header.get("kind") != kind
        or header.get("byteorder") != sys.byteorder
        or header.get("stamp") != stamp_of(db_path, record_name)
    ):
        return None
    try:
        sections = {entry["name"]: entry for entry in header["sections"]}
    except (KeyError, TypeError):
        return None
    return Sidecar(raw, end + 1, sections)
