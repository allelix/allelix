# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Numbers read from an input file: the value ``int`` gives, or None (2.8).

``str.isdigit`` accepts digits ``int`` refuses: a non-ASCII digit such as
``²``, and one longer than Python's digit limit. Such text is unreadable and
never raises; what it becomes is the caller's rule (an unusable GT index, a
malformed row, an absent length, a name with no number). Decimal digits
``int`` reads, Arabic-Indic among them, keep their value, as before.
"""

from __future__ import annotations


def readable_int(text: str) -> int | None:
    """``int(text)`` for a string of digits ``int`` reads; None for anything else."""
    if not text.isdigit():
        return None
    try:
        return int(text)
    except ValueError:
        return None
