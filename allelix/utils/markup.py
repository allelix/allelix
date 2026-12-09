# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Database and input text for Rich markup strings, printed verbatim."""

from __future__ import annotations

import re
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from rich.console import Console

# Any "[" preceded by zero or more backslashes. Escaping every "[" prevents
# Rich from eating a backslash before a non-tag "[" (such as "Type \[1]") and
# prevents two concatenated escaped strings from forming a Rich tag across the
# join (such as "[draft" + ", " + "notes]").
_OPEN = re.compile(r"(\\*)(\[)")
# A tag pair with no style: it ends a run of backslashes, which Rich halves
# before any tag, and leaves the style of what follows unchanged.
_END = "[none][/none]"


def literal(text: str) -> str:
    r"""Escape ``text`` for Rich markup so it prints verbatim wherever it is placed.

    Every ``[`` is escaped so Rich neither drops a preceding backslash before a
    non-tag bracket nor forms a tag across concatenated calls to ``literal()``.
    A run of backslashes before ``[`` or at the end of ``text`` is doubled and
    closed by an empty tag pair so Rich always halves it back to the exact
    input count.
    """
    escaped = _OPEN.sub(lambda m: f"{m[1]}{m[1]}{_END}\\[" if m[1] else "\\[", text)
    run = len(escaped) - len(escaped.rstrip("\\"))
    return f"{escaped}{'\\' * run}{_END}" if run else escaped


def warning_mark(console: Console) -> str:
    """Return '⚠' when ``console`` can encode it, else ASCII '!' (distinct from '?')."""
    encoding = getattr(console, "encoding", None) or "utf-8"
    try:
        "⚠".encode(encoding)
    except (UnicodeEncodeError, LookupError):
        return "!"
    return "⚠"
