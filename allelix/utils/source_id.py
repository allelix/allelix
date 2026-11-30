"""``ALLELIX_SOURCE_ID``: the original ID column of a record ``--vcf-out`` rewrites (v1).

The value is the input's ID text, exactly, percent-encoded: ``%``, ``;``,
``=``, ``,``, space and every non-ASCII character (as UTF-8 bytes). ``.``
stays ``.``. A later pass reads the decoded text as the record's input IDs
and copies the value unchanged. A value that does not decode, or a header
that declares the key without this version, is unreadable: the ID column is
read instead, and the record is counted (``source_id_unreadable``).
"""

from __future__ import annotations

import re

FIELD = "ALLELIX_SOURCE_ID"
VERSION_MARK = "Allelix source ID v1:"
HEADER = (
    f'##INFO=<ID={FIELD},Number=1,Type=String,Description="{VERSION_MARK} '
    "the record's ID column as its input wrote it, percent-encoded (%, ;, =, comma, space and "
    'non-ASCII); . for none">'
)

_ESCAPED = frozenset("%;=, ")
_VALUE = re.compile(r"(?:[!-$&-~]|%[0-9A-Fa-f]{2})+")


def is_v1(declaration: str) -> bool:
    """Whether a ``##INFO`` line declares the key exactly as v1 does; any other form is foreign."""
    return declaration.rstrip("\r\n") == HEADER


def encode(text: str) -> str:
    """The v1 value for an ID column's text."""
    return "".join(
        c if c.isascii() and c not in _ESCAPED else "".join(f"%{b:02X}" for b in c.encode())
        for c in text
    )


def decode(value: str) -> str | None:
    """The ID text a v1 value holds; None where it is no v1 value."""
    if not _VALUE.fullmatch(value) or any(c in value for c in ";=, "):
        return None
    out = bytearray()
    i = 0
    while i < len(value):
        if value[i] == "%":
            out.append(int(value[i + 1 : i + 3], 16))
            i += 3
        else:
            out.append(ord(value[i]))
            i += 1
    try:
        text = out.decode("utf-8")
    except UnicodeDecodeError:
        return None
    if not text or any(c in text for c in "\t\r\n"):
        return None
    return text


def find(info: str) -> str | None:
    """The record's raw ``ALLELIX_SOURCE_ID`` token (``""`` for a bare flag); None if absent."""
    if FIELD not in info:
        return None
    for token in info.split(";"):
        key, sep, value = token.partition("=")
        if key == FIELD:
            return value if sep else ""
    return None


def read(info: str, v1: bool) -> tuple[bool, str | None]:
    """(present, decoded ID text or None where unreadable) for one record's INFO."""
    raw = find(info)
    if raw is None:
        return False, None
    return True, decode(raw) if v1 else None
