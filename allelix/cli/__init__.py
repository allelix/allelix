# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Allelix command-line interface.

The CLI is organized as a package: `main` (the click group) is defined
here, and each subcommand module decorates against it. Importing this
package triggers all subcommand registrations as a side effect.

Public API: ``from allelix.cli import main`` — this is what the package
entry point ``allelix = "allelix.cli:main"`` calls.
"""

from __future__ import annotations

import codecs
import contextlib
import signal
import sys
import threading
from typing import TYPE_CHECKING, Any

import click

from allelix import __version__
from allelix.config import ConfigFileError
from allelix.databases.staging import CacheLockError
from allelix.parsers import DamagedFileError, InputContainerError
from allelix.reports import UnwritableDestinationError

if TYPE_CHECKING:
    from collections.abc import Iterator, Sequence
    from types import FrameType

# Signals that end a command through its normal exit, so every staging entry
# and partial output it owns is removed on the way out (2.6.1).
_ENDING_SIGNALS = tuple(
    getattr(signal, name) for name in ("SIGTERM", "SIGHUP") if hasattr(signal, name)
)


def _end_normally(signum: int, frame: FrameType | None) -> None:
    # A second signal must not cut the cleanup short; SIGKILL still can. Only
    # the handlers installed here are changed: a caller's own stays as it was.
    for ending in _ENDING_SIGNALS:
        if signal.getsignal(ending) is _end_normally:
            signal.signal(ending, signal.SIG_IGN)
    raise SystemExit(128 + signum)


@contextlib.contextmanager
def _signals_end_normally() -> Iterator[None]:
    """Turn SIGTERM and SIGHUP into SystemExit while a command runs.

    Python's default action ends the process without running ``finally``
    blocks. A signal the caller ignores (SIGHUP under ``nohup``) or handles
    stays as it was. The previous handlers are restored afterwards.
    """
    if threading.current_thread() is not threading.main_thread():
        yield
        return
    previous = {}
    for ending in _ENDING_SIGNALS:
        if signal.getsignal(ending) is signal.SIG_DFL:
            previous[ending] = signal.signal(ending, _end_normally)
    try:
        yield
    finally:
        for ending, handler in previous.items():
            signal.signal(ending, handler)


# Probes for characters a console stream's error mode may refuse:
# a non-BMP character (tests legacy encodings like cp1252/ASCII) and a lone
# surrogate (tests strict UTF-8 streams when printing undecodable POSIX paths).
_UNENCODABLE_PROBE = "\U0010fffd"
_SURROGATE_PROBE = "\udce9"
_ESCAPE_OR_REPLACE = "allelix.surrogateescape-or-replace"


def _escape_or_replace(exc: UnicodeError) -> tuple[bytes, int]:
    """Write back a byte a file name was decoded from; replace anything else with "?".

    A POSIX ASCII locale's stdout is ``surrogateescape``: a path holding
    bytes the locale cannot decode prints those bytes back unchanged. Other
    characters it cannot encode, such as "✓" or "…", become "?" (2.6.2).
    """
    if not isinstance(exc, UnicodeEncodeError):
        raise exc
    out = bytearray()
    for char in exc.object[exc.start : exc.end]:
        if 0xDC80 <= ord(char) <= 0xDCFF:
            out.append(ord(char) - 0xDC00)
        else:
            out += "?".encode(exc.encoding)
    return bytes(out), exc.end


codecs.register_error(_ESCAPE_OR_REPLACE, _escape_or_replace)


def _replace_unencodable_output(stream: object) -> None:
    """Make ``stream`` replace a character its encoding cannot hold, instead of raising.

    For a console, pipe or redirect that is not UTF-8 (Windows' cp1252, an
    ASCII locale): `analyze` crashed with UnicodeEncodeError on a character
    such as the plausibility marker "○" (2.6.1). Any stream whose error mode
    raises on such a character is switched: a strict one, given
    (``cp1252:strict``) or by default, and a POSIX ASCII locale's
    ``surrogateescape``, which still writes back the bytes of an undecodable
    file name (2.6.2). A stream whose error mode does not raise
    (``PYTHONIOENCODING=cp1252:ignore`` or ``:backslashreplace``), one whose
    encoding holds every character (UTF-8), and one that cannot be
    reconfigured are left as they are. Files are written as UTF-8.
    """
    encoding = getattr(stream, "encoding", None)
    errors = getattr(stream, "errors", None) or "strict"
    reconfigure = getattr(stream, "reconfigure", None)
    if not encoding or reconfigure is None:
        return
    try:
        _UNENCODABLE_PROBE.encode(encoding, errors)
    except UnicodeEncodeError:
        reconfigure(errors=_ESCAPE_OR_REPLACE if errors == "surrogateescape" else "replace")
        return
    except LookupError:
        return
    try:
        _SURROGATE_PROBE.encode(encoding, errors)
    except UnicodeEncodeError:
        reconfigure(errors=_ESCAPE_OR_REPLACE)
    except LookupError:
        return


def _option_arities(cmd: click.Command) -> dict[str, int]:
    """Map every option string on ``cmd`` to the number of following value tokens it consumes."""
    arities: dict[str, int] = {}
    for param in cmd.params:
        if not isinstance(param, click.Option):
            continue
        takes = 0 if (param.is_flag or param.count) else max(1, param.nargs)
        for opt in (*param.opts, *param.secondary_opts):
            arities[opt] = takes
    return arities


def _has_progress_json_option(cmd: click.Command, argv: Sequence[str]) -> bool:
    """True when ``--progress-json`` appears as an option on a command that parses it."""
    current: click.Command = cmd
    arities = _option_arities(current)
    i = 0
    n = len(argv)
    while i < n:
        tok = argv[i]
        if isinstance(current, click.Group):
            if tok == "--":
                i += 1
                if i < n and argv[i] in current.commands:
                    current = current.commands[argv[i]]
                    arities = _option_arities(current)
                    i += 1
                    continue
                return False
            if tok.startswith("-"):
                if tok == "--progress-json" and "--progress-json" in arities:
                    return True
                if "=" in tok:
                    i += 1
                    continue
                i += 1 + arities.get(tok, 0)
                continue
            if tok in current.commands:
                current = current.commands[tok]
                arities = _option_arities(current)
            i += 1
            continue

        if tok == "--":
            return False
        if tok == "--progress-json":
            return "--progress-json" in arities
        if tok.startswith("-"):
            if "=" in tok:
                i += 1
                continue
            i += 1 + arities.get(tok, 0)
            continue
        i += 1
    return False


_RETIRED_COMMAND_HINTS: dict[str, str] = {
    "methylation": (
        "allelix analyze <FILE> --panel methylation --only clinvar,clinpgx,snpedia "
        "--min-magnitude 3"
    ),
    "pharmacogenomics": "allelix analyze <FILE> --only clinpgx --min-magnitude 3",
}


class _Group(click.Group):
    """Click group that reports a damaged or unreadable file as a plain error.

    A cut or corrupt gzip file is found while a command reads it, which can
    be deep in any command. Converting it here gives every command the same
    "Error: <file> looks truncated or damaged ..." and exit status 1. So do
    an unreadable config.toml and an output that cannot be written (2.5.2).
    SIGTERM and SIGHUP end the command as a normal exit would, with status
    128 + the signal number (2.6.1).
    """

    def resolve_command(
        self, ctx: click.Context, args: list[str]
    ) -> tuple[str | None, click.Command | None, list[str]]:
        if args and args[0] in _RETIRED_COMMAND_HINTS:
            retired = args[0]
            hint = _RETIRED_COMMAND_HINTS[retired]
            ctx.fail(f"No such command {retired!r}. Removed in Allelix 3.0; use:\n  {hint}")
        return super().resolve_command(ctx, args)

    def main(
        self,
        args: Sequence[str] | None = None,
        prog_name: str | None = None,
        complete_var: str | None = None,
        standalone_mode: bool = True,
        windows_expand_args: bool = True,
        **extra: Any,  # noqa: ANN401 - Click Group.main forwards arbitrary context kwargs
    ) -> Any:  # noqa: ANN401 - Click Group.main return type
        argv = list(sys.argv[1:]) if args is None else list(args)
        want_progress_json = _has_progress_json_option(self, argv)
        if not want_progress_json:
            return super().main(
                args=args,
                prog_name=prog_name,
                complete_var=complete_var,
                standalone_mode=standalone_mode,
                windows_expand_args=windows_expand_args,
                **extra,
            )
        try:
            return super().main(
                args=args,
                prog_name=prog_name,
                complete_var=complete_var,
                standalone_mode=False,
                windows_expand_args=windows_expand_args,
                **extra,
            )
        except click.ClickException as exc:
            from allelix.cli._progress import ProgressEmitter

            ProgressEmitter().error(exc.format_message(), stage="parse")
            if standalone_mode:
                sys.exit(exc.exit_code)
            raise
        except click.exceptions.Abort:
            from allelix.cli._progress import ProgressEmitter

            ProgressEmitter().error("Aborted.", stage="parse")
            if standalone_mode:
                sys.exit(1)
            raise
        except click.exceptions.Exit as exc:
            if standalone_mode:
                sys.exit(exc.exit_code)
            return exc.exit_code

    def invoke(self, ctx: click.Context) -> object:
        for stream in (sys.stdout, sys.stderr):
            _replace_unencodable_output(stream)
        try:
            with _signals_end_normally():
                return super().invoke(ctx)
        except (
            CacheLockError,
            DamagedFileError,
            InputContainerError,
            ConfigFileError,
            UnwritableDestinationError,
        ) as exc:
            raise click.ClickException(str(exc)) from exc


@click.group(cls=_Group)
@click.version_option(version=__version__, prog_name="allelix")
def main() -> None:
    """Allelix: open-source genotype analysis toolkit."""


# Side-effect imports: each module decorates against `main` at import
# time. Order matters only for --help listing, not correctness.
from allelix.cli import (  # noqa: E402,F401
    analyze,
    config,
    db,
    utility,
)

__all__ = ["main"]
