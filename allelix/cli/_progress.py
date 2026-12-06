# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Machine-readable NDJSON progress emitter for ``--progress-json``.

Emits single-line JSON objects strictly to ``sys.stderr`` so ``stdout``
remains clean for reports, schemas, or piping. Progress updates are
throttled by wall-clock interval and integer percent / record steps so
whole-genome runs keep overhead well below 1%.
"""

from __future__ import annotations

import contextlib
import json
import logging
import sys
import time
from contextvars import ContextVar
from datetime import UTC, datetime
from typing import IO, TYPE_CHECKING

import click

from allelix.config import ConfigFileError
from allelix.parsers import DamagedFileError, InputContainerError
from allelix.reports import UnwritableDestinationError

if TYPE_CHECKING:
    from collections.abc import Iterator

VALID_STAGES = frozenset({"parse", "annotate", "report", "db_download", "db_build"})
VALID_STATUSES = frozenset({"start", "progress", "done", "error"})

_active_emitter: ContextVar[ProgressEmitter | None] = ContextVar(
    "allelix_progress_emitter", default=None
)


def get_active_progress() -> ProgressEmitter | None:
    """Return the active ``ProgressEmitter`` when ``--progress-json`` is enabled."""
    return _active_emitter.get()


def progress_json_active() -> bool:
    """True when ``--progress-json`` is currently active in this context."""
    return _active_emitter.get() is not None


class ProgressEmitter:
    """Emit throttled NDJSON stage events strictly to stderr."""

    def __init__(
        self,
        stream: IO[str] | None = None,
        *,
        min_interval: float = 0.15,
        record_step: int = 50_000,
    ) -> None:
        self._stream = stream
        self._min_interval = min_interval
        self._record_step = record_step
        self.current_stage: str = "parse"
        self._last_time: dict[str, float] = {}
        self._last_percent: dict[str, int | None] = {}
        self._last_current: dict[str, int] = {}
        self._open_stages: set[str] = set()

    def is_open(self, stage: str) -> bool:
        """True when ``stage`` has emitted ``start`` without a matching ``done`` or ``error``."""
        return stage in self._open_stages

    def _out(self) -> IO[str]:
        return self._stream if self._stream is not None else sys.stderr

    def emit(
        self,
        stage: str,
        status: str,
        *,
        percent: float | int | None = None,
        current: int | None = None,
        total: int | None = None,
        message: str = "",
        force: bool = False,
    ) -> None:
        """Emit one NDJSON stage event line (throttled for ``status == 'progress'``)."""
        if stage not in VALID_STAGES:
            msg = f"Unsupported progress stage {stage!r}"
            raise ValueError(msg)
        if status not in VALID_STATUSES:
            msg = f"Unsupported progress status {status!r}"
            raise ValueError(msg)

        self.current_stage = stage
        pct: int | None = None
        if percent is not None:
            pct = max(0, min(100, round(percent)))
        elif current is not None and total is not None and total > 0:
            pct = max(0, min(100, round((current * 100) / total)))

        if status == "progress":
            now = time.monotonic()
            prev_t = self._last_time.get(stage, 0.0)
            prev_pct = self._last_percent.get(stage)
            prev_cur = self._last_current.get(stage, 0)
            if not force:
                if pct is not None:
                    if prev_pct is not None and pct <= prev_pct:
                        return
                    if (now - prev_t) < self._min_interval and pct < 100:
                        return
                else:
                    cur_val = current or 0
                    if (cur_val - prev_cur) < self._record_step and (
                        now - prev_t
                    ) < self._min_interval:
                        return
            self._last_time[stage] = now
            if pct is not None:
                self._last_percent[stage] = pct
            if current is not None:
                self._last_current[stage] = current
        elif status == "start":
            self._open_stages.add(stage)
            self._last_time[stage] = time.monotonic()
            self._last_percent[stage] = 0 if pct is None else pct
            self._last_current[stage] = current or 0
        elif status in ("done", "error"):
            self._open_stages.discard(stage)

        payload = {
            "event": "stage",
            "stage": stage,
            "status": status,
            "percent": pct,
            "current": current,
            "total": total,
            "message": message,
            "ts": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
        }
        out = self._out()
        out.write(json.dumps(payload, separators=(",", ":")) + "\n")
        out.flush()

    def start(self, stage: str, message: str = "", *, total: int | None = None) -> None:
        """Emit a ``start`` event for ``stage``."""
        self.emit(
            stage, "start", percent=0 if total else None, current=0, total=total, message=message
        )

    def progress(
        self,
        stage: str,
        *,
        current: int | None = None,
        total: int | None = None,
        percent: float | int | None = None,
        message: str = "",
    ) -> None:
        """Emit a throttled ``progress`` event for ``stage``."""
        self.emit(
            stage, "progress", percent=percent, current=current, total=total, message=message
        )

    def done(
        self,
        stage: str,
        message: str = "",
        *,
        current: int | None = None,
        total: int | None = None,
    ) -> None:
        """Emit a ``done`` event for ``stage``."""
        self.emit(stage, "done", percent=100, current=current, total=total, message=message)

    def error(self, message: str, *, stage: str | None = None) -> None:
        """Emit an ``error`` event for the active or given stage."""
        self.emit(stage or self.current_stage, "error", message=message)


@contextlib.contextmanager
def progress_json_context(
    enabled: bool,
    *,
    initial_stage: str = "parse",
    stream: IO[str] | None = None,
) -> Iterator[ProgressEmitter | None]:
    """Activate NDJSON progress emission and convert CLI errors into ``status: 'error'`` JSON.

    Re-entrant: if an outer ``progress_json_context`` is already active in this
    context, yields the active emitter without re-wrapping. While active,
    silences the parent ``allelix`` logger (``propagate = False`` +
    ``NullHandler``) so non-parser loggers never fall through to
    ``logging.lastResort`` and corrupt stderr NDJSON.
    """
    if not enabled:
        yield None
        return
    existing = _active_emitter.get()
    if existing is not None:
        yield existing
        return
    emitter = ProgressEmitter(stream=stream)
    emitter.current_stage = initial_stage
    token = _active_emitter.set(emitter)
    root_pkg_logger = logging.getLogger("allelix")
    prev_propagate = root_pkg_logger.propagate
    null_handler = logging.NullHandler()
    root_pkg_logger.addHandler(null_handler)
    root_pkg_logger.propagate = False
    try:
        yield emitter
    except click.ClickException as exc:
        emitter.error(exc.format_message())
        raise SystemExit(exc.exit_code) from exc
    except click.exceptions.Abort:
        emitter.error("Aborted.")
        raise SystemExit(1) from None
    except KeyboardInterrupt:
        emitter.error("Aborted.")
        raise SystemExit(130) from None
    except (
        DamagedFileError,
        InputContainerError,
        ConfigFileError,
        UnwritableDestinationError,
    ) as exc:
        emitter.error(str(exc))
        raise SystemExit(1) from exc
    except SystemExit:
        raise
    except Exception as exc:
        emitter.error(str(exc))
        raise SystemExit(1) from exc
    finally:
        root_pkg_logger.removeHandler(null_handler)
        root_pkg_logger.propagate = prev_propagate
        _active_emitter.reset(token)
