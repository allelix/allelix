# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""CLI orchestration helpers and the shared Rich console.

This module is the home for everything subcommands reach for that isn't
itself a click command: parser/annotator wiring, the analysis pipeline
orchestrator, the build diagnostics emitter, filter-file parsing, etc.

The Rich ``console`` instance is also defined here. All subcommand modules
import it from here for consistent output styling.
"""

from __future__ import annotations

import contextlib
import logging
import os
import sys
import time
from typing import TYPE_CHECKING, NamedTuple, cast

import click
from rich.console import Console

from allelix.annotators import get_annotators
from allelix.annotators.clinvar import (
    CLINVAR_SUPPORTED_BUILDS,
    ClinVarAnnotator,
    clinvar_db_filename,
)
from allelix.annotators.pharmgkb import PharmGKBAnnotator, signal_lacks_cpic
from allelix.databases import resolve_data_dir
from allelix.databases.manager import compare_signals
from allelix.databases.transcript_loader import BUILDS as TRANSCRIPT_BUILDS
from allelix.parsers import ParserNotFoundError, detect_parser, get_parser_by_name
from allelix.parsers._helpers import (
    INPUT_NOTICE_CODES,
    INPUT_NOTICE_LOGGER,
    quiet_input_notices,
)
from allelix.reports import (
    array_quality_lines,
    display_filename,
    input_method_label,
    is_imputed,
    placement_lines,
    unplaced_contig_line,
    vcf_quality_lines,
)
from allelix.reports._pipeline import (
    _IDENTITY_BUILDS,
    UnusableInputError,
    rollup_gwas_duplicates,
    run_analysis,
)
from allelix.reports._sources import (
    ONLY_CANONICAL_TO_INTERNAL,
    ReportWarning,
    build_sources,
    clinvar_skipped_warning,
)
from allelix.reports.association_text import (
    forward_conflict_line,
    strand_abstention_lines,
)
from allelix.reports.clinvar_text import (
    common_allele_line,
    scored_down_line,
    scored_down_variant_text,
)
from allelix.reports.diff import baseline_build_differs, compute_diff, load_previous_report
from allelix.reports.high_value import (
    DI_CALLS_NOT_CHECKED,
    UNCHECKED_DI_CALL,
    format_warnings,
    load_high_value_snps,
    scan_no_calls,
    unchecked_rollup,
    unchecked_sites,
)
from allelix.reports.html import render_html
from allelix.reports.json_report import render_json
from allelix.reports.terminal import render_terminal, render_terminal_diff
from allelix.utils.build_detect import BuildDecisionError, needs_late_seeds
from allelix.utils.markup import literal, warning_mark
from allelix.utils.numbers import readable_int

if TYPE_CHECKING:
    from collections.abc import Collection, Iterator
    from pathlib import Path

    from allelix.annotators.alphamissense import AlphaMissenseAnnotator
    from allelix.annotators.base import Annotator
    from allelix.annotators.cadd import CaddAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.annotators.transcripts import TranscriptAnnotator
    from allelix.attribution import Placements
    from allelix.config import AllelixConfig
    from allelix.databases.cache_state import CacheStatus
    from allelix.models import Variant
    from allelix.parsers.base import GenotypeParser
    from allelix.reports._pipeline import BuildDiagnostics, StreamBuild
    from allelix.utils.build_detect import BuildDecision

# No :name: emoji codes: database and input text is printed as it is.
console = Console(emoji=False)


@contextlib.contextmanager
def _quiet_console(enabled: bool) -> Iterator[None]:
    """Suppress Rich stdout status chatter in machine-readable file/db modes."""
    if not enabled:
        yield
        return
    prev = console.quiet
    console.quiet = True
    try:
        yield
    finally:
        console.quiet = prev


# Sort 1-22 numerically, then X, Y, MT, then anything else alphabetically.
_NAMED_CHROM_ORDER = {"X": 0, "Y": 1, "MT": 2}


def _chrom_sort_key(chrom: str) -> tuple[int, int, str]:
    """Sort key: autosomes (1-22), then X/Y/MT, then unknowns alphabetically.

    A number ``int`` refuses (``²``, or past Python's digit limit) is an
    unknown name, after every numbered chromosome (2.8).
    """
    number = readable_int(chrom)
    if number is not None:
        return (0, number, "")
    if chrom in _NAMED_CHROM_ORDER:
        return (1, _NAMED_CHROM_ORDER[chrom], "")
    return (2, 0, chrom)


def _percent(part: int, total: int) -> str:
    if total == 0:
        return "0.00%"
    return f"{part / total * 100:.2f}%"


# Report-warning codes the parser logger prints itself, on stderr.
_LOGGED_INPUT_NOTICES = frozenset(INPUT_NOTICE_CODES.values())
# report_warnings code: --build forced a build no known-SNP position matches.
BUILD_OVERRIDE_UNMATCHED = "build_override_unmatched"
# report_warnings code: ClinPGx ran without CPIC's allele-function data (ADR-0065).
CPIC_UNAVAILABLE = "cpic_unavailable"
CPIC_UNAVAILABLE_TEXT = (
    "ClinPGx's cache has no CPIC allele-function data (CPIC was unavailable when it "
    "was built), so ClinPGx rows for normal-function alleles, which CPIC data would "
    "hide, may be shown. Run `allelix db update` to try CPIC again."
)
# report_warnings code: a source the user switched off is one other sources
# depend on, and they ran without it (ADR-0067).
SOURCE_DEPENDENCY_UNAVAILABLE = "source_dependency_unavailable"
_DEPENDENCY_USES = {
    "clinvar": (
        "the reference allele that tells ClinPGx and SNPedia a call carries the normal "
        "allele (not a finding)"
    ),
    "gnomad": (
        "the major allele used as the normal allele for ClinPGx and SNPedia where ClinVar "
        "has no reference, and rsID resolution of calls without one"
    ),
    "rsid_identity": (
        "rsID placements: the normal allele on the other build for ClinPGx and SNPedia, "
        "strand readings for the GWAS Catalog and SNPedia, and rsID resolution"
    ),
}


class _WarningCounter(logging.Handler):
    """Count the parser pipeline's per-row warnings (skipped rows).

    Notices about the whole input file (ignored trailing bytes, a possible
    cut) are not skipped rows; they are kept in ``input_notices`` as
    ``(code, message)`` so the report can list them (``report_warnings``).
    """

    def __init__(self) -> None:
        super().__init__(level=logging.WARNING)
        self.count = 0
        self.input_notices: list[tuple[str, str]] = []

    def emit(self, record: logging.LogRecord) -> None:
        if record.name != INPUT_NOTICE_LOGGER:
            self.count += 1
            return
        code = getattr(record, "input_notice", None)
        if code is not None:
            self.input_notices.append((code, record.getMessage()))


class _LoggerSnapshot(NamedTuple):
    """Captured state of a Python logger for restoration after CLI mutates it."""

    level: int
    propagate: bool


def _wire_parser_logging() -> tuple[_WarningCounter, logging.Handler, _LoggerSnapshot]:
    """Attach warning capture + stderr surfacing to the parsers logger."""
    from allelix.cli._progress import progress_json_active

    parser_logger = logging.getLogger("allelix.parsers")
    counter = _WarningCounter()
    stderr_handler: logging.Handler
    if progress_json_active():
        stderr_handler = logging.NullHandler()
    else:
        stderr_handler = logging.StreamHandler(sys.stderr)
        stderr_handler.setLevel(logging.WARNING)
        stderr_handler.setFormatter(logging.Formatter("warning: %(message)s"))
    snapshot = _LoggerSnapshot(level=parser_logger.level, propagate=parser_logger.propagate)
    parser_logger.addHandler(counter)
    parser_logger.addHandler(stderr_handler)
    parser_logger.setLevel(logging.WARNING)
    parser_logger.propagate = False
    return counter, stderr_handler, snapshot


def _unwire_parser_logging(
    counter: _WarningCounter,
    stderr_handler: logging.Handler,
    snapshot: _LoggerSnapshot,
) -> None:
    parser_logger = logging.getLogger("allelix.parsers")
    parser_logger.removeHandler(counter)
    parser_logger.removeHandler(stderr_handler)
    parser_logger.setLevel(snapshot.level)
    parser_logger.propagate = snapshot.propagate


def note_imputed_input(
    parser: GenotypeParser, file_path: Path, *, which: str = "", extra: str = ""
) -> None:
    """Say on the console that an input's genotypes are imputed, for any command.

    Allelix never shows genotypes from a file without the warnings that
    apply to it. ``which`` names the file when a command reads two
    (``compare``); ``extra`` adds the command's own consequence.
    """
    from allelix.reports import input_method_label, is_imputed

    method = parser.get_metadata(file_path).get("method", "")
    if not is_imputed(method):
        return
    prefix = f"{which}: " if which else ""
    tail = f" {extra}" if extra else ""
    console.print(
        f"[yellow]Note:[/yellow] {literal(prefix)}input method: "
        f"{literal(input_method_label(method))}.{literal(tail)}"
    )


def _resolve_parser(
    file_path: Path,
    fmt: str | None,
    sample: str | None = None,
    *,
    keep_filtered: bool = False,
    min_gq: int | None = None,
    sample_option: str = "--sample",
) -> GenotypeParser:
    """Resolve the parser for ``file_path``, with VCF sample binding.

    For VCF inputs, pre-flight checks the sample column header:

    - Multi-sample VCF without ``--sample`` → fail loudly with the list
      of available samples (instead of letting the parser raise
      mid-stream from the analysis pipeline).
    - ``--sample`` provided but not in the file → fail with the available
      list.
    - Single-sample VCF → ``--sample`` is silently ignored if also given
      (it's not wrong, just redundant).
    - ``--sample`` on a non-VCF format → silently ignored (no error;
      the option is VCF-specific by design).

    ``sample_option`` is the option the error names (``compare`` reads two
    files, with ``--sample1`` and ``--sample2``).

    ``keep_filtered`` / ``min_gq`` set the VCF quality gate;
    ``min_gq=None`` keeps the parser default. Both are ignored for
    non-VCF formats.

    ``--format`` names a reader whose own detection may not recognise the
    file. The run goes ahead, at the user's risk: the warning is printed
    now, before anything else, and kept on the parser (``forced_warning``)
    so every report carries it (``forced_format`` in ``report_warnings``).
    """
    try:
        parser = get_parser_by_name(fmt) if fmt else detect_parser(file_path)
    except ParserNotFoundError as exc:
        raise click.ClickException(str(exc)) from exc
    warning = _forced_format_warning(file_path, parser) if fmt else None

    from allelix.parsers.vcf import (
        DEFAULT_MIN_GQ,
        MultiSampleError,
        SampleNotFoundError,
        VcfParser,
    )

    # Every call gets its own parser instance. The registry holds one shared
    # instance per format, and a parser keeps per-parse state (the VCF
    # quality stats, watched loci); two files read by one command (compare)
    # must not see each other's.
    if isinstance(parser, VcfParser):
        bound = VcfParser(
            sample=sample,
            keep_filtered=keep_filtered,
            min_gq=DEFAULT_MIN_GQ if min_gq is None else min_gq,
        )
        preflight_counter, preflight_handler, preflight_snap = _wire_parser_logging()
        try:
            bound.validate_sample(file_path)
        except (MultiSampleError, SampleNotFoundError) as exc:
            from allelix.cli._progress import get_active_progress

            emitter = get_active_progress()
            if emitter is not None and preflight_counter.input_notices:
                if not emitter.is_open("parse"):
                    emitter.start("parse", f"Reading {display_filename(file_path)}")
                for _code, notice_msg in preflight_counter.input_notices:
                    emitter.emit("parse", "progress", message=f"Warning: {notice_msg}", force=True)
            if isinstance(exc, MultiSampleError):
                # The parser names --sample; a command whose option differs
                # (compare's --sample1/--sample2) is named instead (2.6.1).
                text = str(exc).replace("pass --sample <ID>", f"pass {sample_option} <ID>")
                raise click.ClickException(text) from exc
            raise click.ClickException(str(exc)) from exc
        finally:
            _unwire_parser_logging(preflight_counter, preflight_handler, preflight_snap)
        if preflight_counter.input_notices:
            bound._preflight_input_notices = list(preflight_counter.input_notices)  # type: ignore[attr-defined]
        return _mark_forced(bound, warning)

    return _mark_forced(type(parser)(), warning)


FORCED_FORMAT_CODE = "forced_format"


def _forced_format_warning(file_path: Path, parser: GenotypeParser) -> str | None:
    """The warning for ``--format`` on a file the reader does not recognise, else None."""
    with quiet_input_notices():
        recognised = parser.can_parse(file_path)
    if recognised:
        return None
    name = parser.display_name
    return (
        f"{display_filename(file_path)!r} doesn't look like a {name} file. "
        f"Reading it as {name} because "
        f"you chose --format {parser.name}. Allelix can't check its layout, strand or build "
        "the usual way, so the results may be wrong. Use the original file from your "
        "testing company if you can."
    )


def _mark_forced(parser: GenotypeParser, warning: str | None) -> GenotypeParser:
    """Print the forced-format warning and keep it on the parser for the reports."""
    if warning is not None:
        console.print(f"[bold yellow]Warning:[/bold yellow] {literal(warning)}")
        parser.forced_warning = warning
    return parser


def forced_warning(parser: GenotypeParser) -> ReportWarning | None:
    """The ``forced_format`` report warning a forced, unrecognised file carries."""
    message = parser.forced_warning
    return ReportWarning(FORCED_FORMAT_CODE, message) if message else None


def present_clinvar_builds(data_dir: Path) -> tuple[str, ...]:
    """The ClinVar builds whose cache file exists, or every build when none does.

    `db status` shows these (2.6.1): a build whose file is there but damaged
    or outdated makes ClinVar not ready, rather than being left out as
    ``installed_clinvar_builds`` (the ready builds) leaves it out.
    """
    present = tuple(
        build
        for build in CLINVAR_SUPPORTED_BUILDS
        if (data_dir / clinvar_db_filename(build)).exists()
    )
    return present or CLINVAR_SUPPORTED_BUILDS


def installed_clinvar_builds(data_dir: Path) -> tuple[str, ...]:
    """The ClinVar builds whose caches are ready, or every build when none is.

    ClinVar is ready when one build's cache is: a user who installed only
    GRCh37 can analyze GRCh37 input. Input on the other build finds ClinVar
    skipped once the build is decided. The freshness check and `db status`
    use the same builds (2.6.1), so a one-build install is checked and shown
    like a two-build one.
    """
    ready_builds = tuple(
        build
        for build in CLINVAR_SUPPORTED_BUILDS
        if ClinVarAnnotator(data_dir, builds=(build,)).cache_status().ready
    )
    return ready_builds or CLINVAR_SUPPORTED_BUILDS


def _ready_annotators(
    data_dir: Path | None,
    *,
    include_benign: bool = False,
    gwas_filter_traits: bool = True,
    cadd_full: bool = False,
    switched_off: frozenset[str] = frozenset(),
    ignore_for_startup: frozenset[str] = frozenset(),
    required_sources: frozenset[str] | None = None,
    create_data_dir: bool = True,
) -> tuple[Path, list[Annotator], list[Annotator], list[Annotator]]:
    """The data directory, the ready and not-ready annotators, and every annotator in order.

    ``switched_off`` sources are never consulted as a dependency (ADR-0067).
    ``ignore_for_startup`` names non-dependency sources omitted by ``--only``
    so their caches cannot satisfy the startup readiness gate.
    ``required_sources``, when set (``--only``), requires at least one requested
    primary source to be ready before parsing or writing any report.
    """
    resolved = resolve_data_dir(data_dir, create=create_data_dir)
    annotators = get_annotators(
        resolved,
        include_benign=include_benign,
        gwas_filter_traits=gwas_filter_traits,
        cadd_full=cadd_full,
        clinvar_builds=installed_clinvar_builds(resolved),
        switched_off=switched_off,
    )
    ready: list[Annotator] = []
    not_ready: list[Annotator] = []
    # A switched-off or --only-excluded non-dependency source's cache never
    # decides whether the run can start.
    skip_startup = switched_off | ignore_for_startup
    considered = [a for a in annotators if a.name not in skip_startup]
    for a in considered:
        if a.is_ready():
            ready.append(a)
        else:
            not_ready.append(a)
    if required_sources is not None:
        requested = [a for a in considered if a.name in required_sources]
        if not any(a in ready for a in requested):
            reasons = "\n".join(f"  {unready_line(a, a.cache_status())}" for a in requested)
            if not resolved.exists():
                raise click.ClickException(
                    "None of the requested --only source(s) are ready "
                    f"(data directory {resolved} does not exist). "
                    f"Run `allelix db update` first.\n{reasons}"
                )
            raise click.ClickException(
                f"None of the requested --only source(s) are ready. "
                f"Run `allelix db update` first.\n{reasons}"
            )
    if not ready:
        reasons = "\n".join(f"  {unready_line(a, a.cache_status())}" for a in considered)
        if not resolved.exists():
            raise click.ClickException(
                f"No annotators are ready (data directory {resolved} does not exist). "
                f"Run `allelix db update` first.\n{reasons}"
            )
        raise click.ClickException(
            f"No annotators are ready. Run `allelix db update` first.\n{reasons}"
        )
    return resolved, ready, not_ready, annotators


def unready_line(annotator: Annotator, status: CacheStatus) -> str:
    """One console line: why a source's cache cannot be used, and the fix (ADR-0048)."""
    from allelix.databases.cache_state import CacheState

    name = annotator.display_name
    where = status.path if status.path is not None else annotator.data_dir
    detail = f" ({status.detail})" if status.detail else ""
    if status.state is CacheState.OUTDATED:
        return f"{name}: out of date{detail}. Run `allelix db update`."
    if status.state is CacheState.UNREADABLE:
        return f"{name}: cannot read {where}{detail}. Check the permissions on {where}."
    if status.state is CacheState.CORRUPT:
        return f"{name}: {where} is damaged{detail}. Run `allelix db update`."
    if status.state is CacheState.WAL:
        return (
            f"{name}: {where} is in WAL mode from an older Allelix. Run `allelix db update` "
            "once to convert it (converting it downloads nothing)."
        )
    if status.state is CacheState.READONLY_WAL:
        return (
            f"{name}: {where} is in WAL mode, which cannot be read in a data directory "
            "you cannot write. Run `allelix db update` once with write access to "
            f"{where.parent}."
        )
    if status.remedy:
        return f"{name}: {where} not found. {status.remedy}"
    return f"{name}: not installed. Run `allelix db update`."


_STALENESS_SECONDS = 7 * 24 * 60 * 60  # 7 days


class _ResolvedStream:
    """Variants from ``_resolved_variants``, the build decision, and the high-value watch results.

    When contig lengths decided the build or stand beside ``--build``, the
    known-SNP positions are checked after the last variant, so a consumer must exhaust
    ``variants`` (``must_exhaust``) before it writes or prints a result.
    """

    def __init__(
        self,
        variants: Iterator[Variant],
        parser: GenotypeParser,
        placements: dict[str, list[tuple[str, int, str, str, int, str, str]]] | None,
        high_value: set[str],
        decision: BuildDecision,
        record: StreamBuild,
    ) -> None:
        self.variants = variants
        self.decision = decision
        self._record = record
        self._parser = parser
        self._placements = placements
        self._high_value = high_value
        self._attribution: dict[str, tuple[Placements, dict[tuple[str, int], frozenset[str]]]] = {}

    def build_diagnostics(self) -> BuildDiagnostics:
        """The build decision with what the stream learnt; call after exhausting it."""
        return self._record.diagnostics()

    @property
    def must_exhaust(self) -> bool:
        """True when stopping early would skip the late known-SNP check.

        Contig lengths deciding the build, or confirming a ``--build``, both
        leave the known-SNP check to the end of the pass (``needs_late_seeds``).
        """
        return needs_late_seeds(self.decision)

    def high_value_targets(self, variant: Variant) -> set[str]:
        """The high-value rsIDs a streamed call stands for (``allelix.attribution``).

        VCF input (REF from the file): a call at one of an rsID's placements on
        its build with that placement's REF, whatever its ID; by ID when the
        rsID has no placement. Other input: by ID, as before.
        """
        from allelix.attribution import attributed_rsids, build_placements, placement_index

        if not variant.ref_from_input or not self._placements:
            return {variant.rsid} if variant.rsid in self._high_value else set()
        cached = self._attribution.get(variant.build)
        if cached is None:
            places = build_placements(self._placements, variant.build)
            cached = (places, placement_index(places))
            self._attribution[variant.build] = cached
        places, index = cached
        return attributed_rsids(
            self._high_value,
            variant.chromosome,
            variant.position,
            variant.ref,
            variant.rsid,
            places,
            index,
        )

    def high_value_states(self, build: str) -> dict[str, tuple[str, str]] | None:
        """VCF input: what the file says at each high-value position.

        Call after ``variants`` is exhausted, with the effective build.
        None for non-VCF input or when no high-value set was watched.
        """
        from allelix.reports._pipeline import high_value_states

        ledger = getattr(self._parser, "split_sites", None)
        return high_value_states(
            getattr(self._parser, "quality_stats", None),
            self._placements,
            self._high_value,
            build,
            ledger.sites if ledger is not None else (),
        )


@contextlib.contextmanager
def _resolved_variants(
    parser: GenotypeParser,
    file_path: Path,
    *,
    data_dir: Path | None,
    build_override: str | None = None,
    high_value: set[str] | None = None,
) -> Iterator[_ResolvedStream]:
    """Parse ``file_path`` with the decided build set and rsID-less calls resolved.

    This is the command-level form of ``_flush()``'s resolution step, for
    ``stats``, ``extract`` and ``export plink``. The build is decided first
    with the same rule as ``analyze`` (``decide_file_build``, ADR-0044;
    resolution needs the build); a run that must stop raises
    ``click.ClickException`` before any variant is yielded, or, for the
    late known-SNP check, when the stream ends. Then ``resolve_rsidless`` applies the
    shared ClinVar / identity-table / gnomAD chain. Sources whose caches
    are not installed are skipped, so without databases the variants pass
    through unchanged.

    ``high_value``: rsIDs whose positions a VCF parser should watch, as
    ``analyze`` does, so rsID-less no-call records and gVCF blocks at those
    positions are classified (``_ResolvedStream.high_value_states``).

    This context owns only the parser/build/resolution/output iterators it
    creates. They close before the providers even if the returned stream is
    retained or a consumer exits early; remaining rows are not consumed.
    """
    from allelix.annotators import configured_source
    from allelix.annotators._resolution import resolve_rsidless
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import (
        StreamBuild,
        _cleanup_on_exit,
        _owned_annotators,
        decide_file_build,
        watch_high_value,
        with_effective_build,
    )

    try:
        decision = decide_file_build(
            parser, file_path, parser.get_metadata(file_path), override=build_override
        )
    except (BuildDecisionError, UnusableInputError) as exc:
        raise click.ClickException(str(exc)) from exc
    resolved = resolve_data_dir(data_dir)
    # A source switched off in the config is not consulted here (ADR-0067).
    clinvar = configured_source("clinvar", ClinVarAnnotator, resolved)
    gnomad = configured_source("gnomad", GnomadAnnotator, resolved)
    identity = configured_source("rsid_identity", RsidIdentityAnnotator, resolved)
    hv = high_value or set()
    with _owned_annotators((clinvar, gnomad, identity)), _cleanup_on_exit() as cleanup:
        if hv and isinstance(parser, VcfParser):
            cleanup.callback(parser.watch, set(), set())
        placements = watch_high_value(parser, hv, identity)
        record = StreamBuild(decision, parser=parser)

        def own_iterator(iterator: Iterator[Variant]) -> Iterator[Variant]:
            close = getattr(iterator, "close", None)
            if callable(close):
                cleanup.callback(close)
            return iterator

        parsed = own_iterator(parser.parse(file_path))
        stream = own_iterator(
            with_effective_build(
                parsed, decision=decision, file_name=display_filename(file_path), record=record
            )
        )
        variants = own_iterator(
            resolve_rsidless(stream, clinvar=clinvar, gnomad=gnomad, identity=identity)
        )
        output = own_iterator(_stop_as_click(variants, parser, file_path, record))
        yield _ResolvedStream(
            output,
            parser,
            placements,
            hv,
            decision,
            record,
        )


def _stop_as_click(
    variants: Iterator[Variant],
    parser: GenotypeParser | None = None,
    file_path: Path | None = None,
    record: StreamBuild | None = None,
) -> Iterator[Variant]:
    """Re-raise a late ``BuildDecisionError`` as the CLI's error type.

    When ``parser`` and ``file_path`` are given and the stream yields
    nothing, a structural-only VCF or a file with no genotype records is
    reported with its own error after the stream ends (the same check
    ``analyze`` makes), so ``stats``, ``extract`` and ``export plink`` never
    show an empty table or write an empty PLINK set, whatever decided the
    build. MT records dropped for an hg19-length chrM (``record``) are
    records: such a file is not empty, and gets the chrM note instead.
    """
    count = 0
    try:
        for variant in variants:
            count += 1
            yield variant
    except BuildDecisionError as exc:
        raise click.ClickException(str(exc)) from exc
    if parser is not None and file_path is not None:
        dropped = record.mt_skipped + record.ucsc_mito_dropped if record is not None else 0
        _reject_unusable(parser, file_path, count + dropped)


def _reject_unusable(parser: GenotypeParser, file_path: Path, records: int) -> None:
    """Report an unusable file (``reject_unusable_input``) as the CLI's error.

    A structural-only VCF or a file with no genotype records, whatever
    decided the build.
    """
    from allelix.reports._pipeline import reject_unusable_input

    try:
        reject_unusable_input(parser, file_path, records)
    except UnusableInputError as exc:
        raise click.ClickException(str(exc)) from exc


def _run_setup(annotator: Annotator, *, force: bool = False) -> bool:
    """Invoke annotator.setup(). Returns True on success, False on failure.

    ``force`` reaches the sources whose setup can refresh without a freshness
    signal (GWAS Catalog, ClinPGx: no checksum depends on it). ClinVar's
    signal is the checksum that verifies its download, so it never can.
    """
    from allelix.annotators.gwas import GWASCatalogAnnotator
    from allelix.annotators.transcripts import TranscriptAnnotator
    from allelix.cli._progress import get_active_progress

    emitter = get_active_progress()
    if emitter is not None:
        emitter.start("db_build", f"Building {annotator.name} cache")
    without_signal = False
    try:
        if force and isinstance(annotator, (GWASCatalogAnnotator, PharmGKBAnnotator)):
            without_signal = True
            annotator.setup(force=True)
        elif isinstance(annotator, TranscriptAnnotator):
            annotator._force_refresh = force
            try:
                annotator.setup()
            finally:
                annotator._force_refresh = False
        else:
            annotator.setup()
    except Exception as exc:
        if hasattr(exc, "close"):
            exc.close()
        if emitter is not None:
            emitter.error(f"{annotator.name}: {exc}")
        console.print(f"  [red]{annotator.name}: {literal(str(exc))}[/red]")
        return False
    if emitter is not None:
        emitter.done("db_build", f"{annotator.name} ready")
    for note in getattr(annotator, "shrink_notes", ()):
        console.print(f"  [yellow]{literal(note)}[/yellow]")
    sig = getattr(annotator, "cached_remote_signal", lambda: None)()
    # No freshness signal stored: none at all, or (ClinPGx) only the CPIC mark.
    no_pgkb_part = isinstance(annotator, PharmGKBAnnotator) and not (sig or "").startswith("pgkb:")
    if without_signal and (sig is None or no_pgkb_part):
        console.print(
            f"  [yellow]{annotator.name}: refreshed without a freshness signal; none is "
            "stored, so the next `db update` refreshes again once it is available.[/yellow]"
        )
    if isinstance(annotator, PharmGKBAnnotator) and signal_lacks_cpic(sig):
        console.print(
            f"  [yellow]{annotator.name}: updated (CPIC unavailable — "
            "non-finding filter degraded, retry later)[/yellow]"
        )
    return True


def _emit_lock_wait_notice(data_dir: Path) -> None:
    """Notify the caller once when waiting on another process's cache lock."""
    from allelix.cli._progress import get_active_progress

    msg = f"Waiting for another allelix process to finish in {data_dir}..."
    emitter = get_active_progress()
    if emitter is not None:
        emitter.emit(emitter.current_stage, "progress", message=msg, force=True)
    else:
        click.echo(msg, err=True)


def _prepare_caches(
    annotators: list[Annotator],
    data_dir: Path,
    *,
    switched_off: Collection[Annotator] = (),
    convert_all_owned: bool = False,
) -> None:
    """The update step's local work: no network, may write (ADR-0048).

    Converts eligible Allelix WAL caches in the data directory to
    rollback-journal mode, so a later read-only analysis can read them, then
    lets each outdated cache bring itself up to date from local data (a legacy
    stamp, a GWAS re-ingest from the cached TSV, a SNPedia parse). When
    ``convert_all_owned`` is True (explicit ``db update``), all owned Allelix
    caches in ``data_dir`` are eligible (ADR-0067); otherwise only active
    ``annotators``' owned caches are converted, leaving ``switched_off``
    sources (including legacy ``clinvar.sqlite``) and unrelated SQLite files
    untouched.
    """
    from allelix.cli.db import _owned_cache_names
    from allelix.databases.cache_state import CacheState
    from allelix.databases.gwas_genome_af_loader import GWAS_GENOME_AF_DB_FILENAME
    from allelix.databases.loader_utils import convert_to_rollback_journal
    from allelix.databases.staging import cache_writer_lock

    if not data_dir.exists():
        return
    gnomad_off = any(source.name == "gnomad" for source in switched_off)
    untouched = {
        path.name
        for source in switched_off
        for path in source.setup_destinations()
        if not (path.name == GWAS_GENOME_AF_DB_FILENAME and not gnomad_off)
    }
    if any(source.name == "clinvar" for source in switched_off):
        untouched.add("clinvar.sqlite")
    if gnomad_off:
        untouched.add(GWAS_GENOME_AF_DB_FILENAME)
    owned = set(_owned_cache_names())
    if convert_all_owned:
        eligible = set(owned)
    elif annotators or switched_off:
        eligible = {
            path.name
            for source in annotators
            for path in source.setup_destinations()
            if path.suffix == ".sqlite"
        }
        if any(source.name == "clinvar" for source in annotators):
            eligible.add("clinvar.sqlite")
        if any(source.name == "gnomad" for source in annotators):
            eligible.add(GWAS_GENOME_AF_DB_FILENAME)
        eligible &= owned
        eligible -= untouched
    else:
        eligible = set(owned)
    from allelix.databases.cache_state import directory_writable

    lock_ctx = (
        cache_writer_lock(data_dir, on_wait=lambda: _emit_lock_wait_notice(data_dir))
        if directory_writable(data_dir)
        else contextlib.nullcontext()
    )
    with lock_ctx:
        for name in sorted(eligible):
            db_path = data_dir / name
            if convert_to_rollback_journal(db_path):
                console.print(
                    f"  [dim]{literal(db_path.name)}: converted to rollback-journal mode[/dim]"
                )
        for annotator in annotators:
            with annotator:
                if annotator.cache_status().state is CacheState.OUTDATED:
                    annotator.prepare_cache()


def _maybe_refresh_databases(
    data_dir: Path, *, switched_off: frozenset[str] = frozenset()
) -> None:
    """Check database mtimes; refresh any that are stale and have a changed remote signal.

    Only runs for annotators that download data (SNPedia excluded).
    If the network is unreachable, warns and continues with stale caches.
    """
    from allelix.databases.gwas_loader import GWAS_DB_FILENAME

    now = time.time()
    annotators = [
        a
        for a in get_annotators(
            data_dir,
            clinvar_builds=installed_clinvar_builds(data_dir),
            switched_off=switched_off,
        )
        if a.name not in switched_off
    ]
    for annotator in annotators:
        with annotator:
            if not annotator.requires_download or not annotator.is_ready():
                continue
            # Code-driven sources (commit-pinned HF caches) never change
            # at a fixed URL — skip the HEAD request. See ADR-0030.
            if not annotator.server_driven_freshness:
                continue
            if annotator.name == "gwas":
                db_files = [p for p in (data_dir / GWAS_DB_FILENAME,) if p.exists()]
            else:
                db_files = [
                    f for f in data_dir.glob(f"{annotator.name}*sqlite*") if f.suffix == ".sqlite"
                ]
            if not db_files:
                continue
            newest_mtime = max(f.stat().st_mtime for f in db_files)
            age = now - newest_mtime
            if age <= _STALENESS_SECONDS:
                continue

            remote = annotator.fetch_remote_signal()
            if remote is None:
                age_days = int(age / 86400)
                raw_why = getattr(annotator, "last_freshness_error", None)
                why = (
                    raw_why
                    if isinstance(raw_why, str) and raw_why
                    else "network error or no signal"
                )
                # The signal can be missing for any reason (no network, a
                # refused redirect, no signal published): say what is known.
                console.print(
                    f"[yellow]{annotator.display_name} database is {age_days} days old, "
                    f"and its remote freshness can't be verified ({literal(why)}). "
                    "Cached data is used; run `allelix db update` to retry.[/yellow]"
                )
                continue

            cached = annotator.cached_remote_signal()
            # Only a detected change refreshes; "unknown" keeps the cache (ADR-0012).
            if cached is not None and compare_signals(cached, remote) != "changed":
                continue

            console.print(f"[bold]Updating {annotator.display_name}…[/bold]")
            from allelix.databases.cache_state import directory_writable
            from allelix.databases.staging import cache_writer_lock

            lock_ctx = (
                cache_writer_lock(data_dir, on_wait=lambda: _emit_lock_wait_notice(data_dir))
                if directory_writable(data_dir)
                else contextlib.nullcontext()
            )
            with lock_ctx:
                updated = _run_setup(annotator)
            if updated:
                console.print(
                    f"[green]✓ {annotator.display_name} updated[/green] "
                    f"(version {literal(annotator.version() or '(unknown)')})"
                )


def _format_from_path(output: Path, override: str | None) -> str:
    if override:
        return override.lower()
    suffix = output.suffix.lower()
    if suffix == ".html":
        return "html"
    if suffix == ".json":
        return "json"
    raise click.ClickException(
        f"Cannot infer report format from {display_filename(output)!r}. "
        "Pass --report-format html|json explicitly."
    )


def _parse_filter_file(path: Path) -> tuple[frozenset[str], frozenset[str]]:
    r"""Parse a filter file into ``(gene_names, rsids)``.

    Lines matching ASCII ``^rs[0-9]+$`` (case-insensitive) are rsIDs. Everything
    else is a gene entry (comma/semicolon lists are split). A ``#`` starts
    a comment, on its own line or after
    an entry (``rs1801133  # MTHFR``), and the rest of the line is ignored;
    rsIDs and gene names never contain ``#``. Blank lines are ignored.
    Gene names starting with ``RS`` (e.g., RSPO1, RSF1) are correctly
    classified as gene names, not rsIDs.

    Input is case-tolerant; output is canonical: rsIDs are normalized to
    lowercase (``rs1801133``), gene names to uppercase (``MTHFR``). The
    filter recorded in JSON output therefore looks identical regardless
    of how the user typed the entries in the filter file.
    """
    from allelix.reports._pipeline import gene_tokens
    from allelix.utils.allele import is_rsid

    genes: set[str] = set()
    rsids: set[str] = set()
    # utf-8-sig: a list saved with a byte order mark keeps its first entry.
    for raw in path.read_text(encoding="utf-8-sig").splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if is_rsid(line, case_sensitive=False):
            rsids.add(line.lower())
        else:
            genes.update(gene_tokens(line))
    return frozenset(genes), frozenset(rsids)


def _resolve_clinvar_builds(value: str) -> tuple[str, ...]:
    """Map a `db update --build` value to a tuple of build identifiers."""
    v = (value or "both").strip().lower()
    if v == "both":
        return ("GRCh37", "GRCh38")
    if v == "grch37":
        return ("GRCh37",)
    if v == "grch38":
        return ("GRCh38",)
    raise click.ClickException(f"Unknown --build value {value!r}")


def _normalize_cli_build(value: str | None) -> str | None:
    """Map a --build CLI value to a canonical build identifier or None for auto."""
    if value is None:
        return None
    v = value.strip().lower()
    if v in ("", "auto"):
        return None
    if v == "grch37":
        return "GRCh37"
    if v == "grch38":
        return "GRCh38"
    if v == "grch36":
        return "GRCh36"
    raise click.ClickException(f"Unknown --build value {value!r}")


def _pop_enrichment_annotator(
    ready: list[Annotator], name: str, *, skip: bool
) -> tuple[Annotator | None, list[Annotator]]:
    """Pop a named enrichment annotator off the ready list.

    Used for gnomAD, AlphaMissense, and CADD — annotators that the pipeline
    routes via dedicated parameters rather than the generic annotator loop.
    Returns ``(annotator_or_None, ready_without_it)``. When ``skip`` is True,
    the annotator is still removed from ``ready`` but the returned reference
    is None — the enrichment is being explicitly disabled by the caller.
    """
    found = None
    if not skip:
        for a in ready:
            if a.name == name:
                found = a
                break
    return found, [a for a in ready if a.name != name]


def _source_choices(
    registry: list[Annotator],
    cfg: AllelixConfig,
    *,
    exclude_sources: frozenset[str] | None,
    flags: dict[str, bool],
) -> dict[str, str]:
    """Each source the user chose not to run, with the reason (in the order applied)."""
    from allelix.annotators.base import Permission

    classes = {type(a).name: type(a) for a in registry}
    choices: dict[str, str] = {}
    for annotator in registry:
        name = annotator.name
        if not cfg.is_enabled(name, classes):
            permission = cfg.permission_for(name, classes)
            denied = permission is not None and permission is not Permission.ALLOW
            choices[name] = "license" if denied else "disabled"
        elif exclude_sources and name in exclude_sources:
            choices[name] = "excluded"
        elif flags.get(name):
            choices[name] = "flag"
    return choices


def _emit_build_diagnostics(result: object) -> None:
    """``analyze``: the build banner and notices for the run's decision (ADR-0044)."""
    diag = getattr(result, "build_diagnostics", None)
    if diag is not None:
        _emit_build_notices(diag)


def _emit_build_notices(
    diag: BuildDiagnostics, *, heading: str | None = None, banner: bool = True
) -> None:
    """Every command's build banner and notices, from one place (``build_text``).

    ``heading`` names the file when a command reads more than one
    (``compare``); ``banner=False`` when the command shows the build itself
    (the ``stats`` table).
    """
    from allelix.reports.build_text import build_notices, source_text

    prefix = f"{heading}: " if heading else ""
    if banner:
        console.print(
            f"[dim]{literal(prefix)}Build: {diag.effective_build} "
            f"({literal(source_text(diag))})[/dim]"
        )
    for notice in build_notices(diag):
        console.print(f"[yellow]{literal(prefix + notice.text)}[/yellow]")


def _emit_runtime_nudges(result: object, missing_resolvers: tuple[str, ...] = ()) -> None:
    """Surface runtime-degradation notes the analyze run can detect.

    Both are once-per-run, post-pipeline. Neither blocks the report; the
    intent is transparency for cases where the silent default behavior
    used to leave the user uncertain about WHY their count looked low.

    - **strand-aware matching inactive or limited.** When
      carrier/genotype matching ran with ``Variant.ref`` unavailable
      across the input, the strand-flip path in ``utils/allele.py``
      falls back to the v2.0.x direct-match-only behavior. On GRCh37
      and GRCh38 arrays this means the rsID identity table (ADR-0040)
      and gnomAD are both missing; on other builds no reference source
      exists. VCF inputs always carry REF from the file, so this never
      fires for them.
    - **ClinVar rows scored down or hidden** (ADR-0045). How many
      Pathogenic or Likely pathogenic rows left the default report because
      ClinVar's own classification lowered them, and how many rows carry
      a classification Allelix does not score, and how many zero-star
      Pathogenic or Likely pathogenic rows on a common allele left it
      (ADR-0052).
    - **rsID-less GRCh38 input without the resolvers.** When the
      effective build is GRCh38, most variants entered the pipeline
      without rsIDs (the variant-caller ``ID=.`` case), and a resolver
      named in ``missing_resolvers`` (the rsID identity table, gnomAD) is
      not ready, rsIDs are recovered from ClinVar positions alone and
      fewer findings appear. With both installed, coverage matches the
      GRCh37 equivalent, so the note is shown only when one is missing.
    """
    scored_down = scored_down_line(getattr(result, "clinvar_scored_down", 0))
    if scored_down:
        console.print(f"[dim]{scored_down}[/dim]")
        for ann in getattr(result, "clinvar_scored_down_variants", []):
            console.print(f"[dim]  {literal(scored_down_variant_text(ann))}[/dim]")
    common_allele = common_allele_line(getattr(result, "clinvar_common_allele", 0))
    if common_allele:
        console.print(f"[dim]{common_allele}[/dim]")
    unrecognised = getattr(result, "clinvar_unrecognised", 0)
    if unrecognised:
        console.print(
            f"[yellow]{unrecognised} ClinVar row(s) not shown: their classification "
            "is not one Allelix scores yet.[/yellow]"
        )
    for line in strand_abstention_lines(getattr(result, "strand_abstentions", {})):
        console.print(f"[dim]{literal(line)}[/dim]")
    forward_conflict = forward_conflict_line(getattr(result, "strand_abstentions", {}))
    if forward_conflict:
        console.print(f"[dim]{forward_conflict}[/dim]")

    no_ref = getattr(result, "no_ref_variant_count", 0)
    rsidless = getattr(result, "rsidless_variant_count", 0)
    total = getattr(result, "total_variants", 0)
    parser_name = getattr(result, "parser_name", "")
    diag = getattr(result, "build_diagnostics", None)
    effective_build = diag.effective_build if diag is not None else None

    # array inputs (everything except the VCF parser) running
    # without compatible gnomAD reference context leave every variant
    # ref=None. Gate
    # on "the whole input lacked ref" rather than "any variant lacked
    # ref" so a hybrid file (e.g. a few ref-less rows in an otherwise
    # populated VCF) doesn't flap the message on.
    if parser_name != "vcf" and total > 0 and no_ref == total:
        if effective_build in ("GRCh37", "GRCh38"):
            console.print(
                "[dim]strand-aware matching inactive — no reference context "
                "(run `allelix db update` for the rsID identity table and gnomAD "
                "reference resolution)[/dim]"
            )
        else:
            console.print(
                "[dim]strand-aware matching inactive — no reference context is "
                f"available for {effective_build or 'this'} input[/dim]"
            )

    # GRCh38 + a high rsID-less fraction. The threshold (>50%)
    # distinguishes a variant-caller VCF (mostly ID=. — fires) from a
    # 23andMe-style array (rsID-bearing — no warning) or a mostly-
    # rsID-bearing VCF where a handful of novel calls came in with
    # ID=. (no warning, ID=. for novel sites is expected).
    if missing_resolvers and effective_build == "GRCh38" and total > 0 and rsidless / total > 0.5:
        console.print(
            "[yellow]GRCh38 input without rsIDs: "
            f"{' and '.join(missing_resolvers)} not ready, so rsIDs are recovered "
            "from fewer sources and fewer findings are shown. Run `allelix db update` "
            "to install them.[/yellow]"
        )


_ONLY_CANONICAL_TO_INTERNAL: dict[str, str] = ONLY_CANONICAL_TO_INTERNAL
_ONLY_SOURCE_CANONICAL: dict[str, str] = {
    **{canonical: canonical for canonical in ONLY_CANONICAL_TO_INTERNAL},
    "pharmgkb": "clinpgx",
}
_ONLY_INTERNAL_TO_CANONICAL: dict[str, str] = {
    internal: canonical for canonical, internal in ONLY_CANONICAL_TO_INTERNAL.items()
}
_PRIMARY_ONLY_INTERNAL_NAMES: frozenset[str] = frozenset(ONLY_CANONICAL_TO_INTERNAL.values())
_VALID_ONLY_SOURCES_TEXT = ", ".join(ONLY_CANONICAL_TO_INTERNAL)


def _parse_only_sources(
    values: tuple[str, ...],
) -> tuple[tuple[str, ...] | None, frozenset[str] | None]:
    """Parse repeatable / comma-separated ``--only`` source names.

    Returns ``(canonical_sorted, internal_names)`` or ``(None, None)`` when
    ``--only`` was not passed. Accepts ``pharmgkb`` as a silent alias for
    ``clinpgx`` and normalizes it to ``clinpgx`` everywhere public.
    """
    if not values:
        return None, None
    canonical_set: set[str] = set()
    for raw in values:
        tokens = raw.split(",")
        for part in tokens:
            token = part.strip().lower()
            if not token:
                msg = (
                    f"Empty source name in --only {raw!r}. "
                    f"Valid sources: {_VALID_ONLY_SOURCES_TEXT}."
                )
                raise click.BadParameter(msg, param_hint="'--only'")
            mapped = _ONLY_SOURCE_CANONICAL.get(token)
            if mapped is None:
                msg = f"Unknown source {token!r}. Valid sources: {_VALID_ONLY_SOURCES_TEXT}."
                raise click.BadParameter(msg, param_hint="'--only'")
            canonical_set.add(mapped)
    canonical = tuple(sorted(canonical_set))
    internal = frozenset(_ONLY_CANONICAL_TO_INTERNAL[c] for c in canonical)
    return canonical, internal


def _run_analysis_command(
    file_path: Path,
    fmt: str | None,
    data_dir: Path | None,
    output: Path | None,
    report_format: str | None,
    min_magnitude: float,
    category: str | None,
    genes: frozenset[str] | None,
    rsids: frozenset[str] | None = None,
    build: str | None = None,
    include_benign: bool = False,
    gwas_min_magnitude: float | None = None,
    snpedia_min_magnitude: float | None = None,
    exclude_sources: frozenset[str] | None = None,
    only_sources: tuple[str, ...] | None = None,
    only_internal: frozenset[str] | None = None,
    gwas_all: bool = False,
    diff_path: Path | None = None,
    no_update: bool = False,
    no_gnomad: bool = False,
    no_alphamissense: bool = False,
    no_cadd: bool = False,
    sample: str | None = None,
    vcf_out: Path | None = None,
    keep_filtered: bool = False,
    min_gq: int | None = None,
    filter_path: Path | None = None,
    show_unchecked: bool = False,
    panel_info: dict[str, object] | None = None,
    progress_json: bool = False,
) -> None:
    from allelix.cli._progress import progress_json_context

    with (
        progress_json_context(progress_json, initial_stage="parse"),
        _quiet_console(progress_json and output is not None),
    ):
        _run_analysis_command_inner(
            file_path=file_path,
            fmt=fmt,
            data_dir=data_dir,
            output=output,
            report_format=report_format,
            min_magnitude=min_magnitude,
            category=category,
            genes=genes,
            rsids=rsids,
            build=build,
            include_benign=include_benign,
            gwas_min_magnitude=gwas_min_magnitude,
            snpedia_min_magnitude=snpedia_min_magnitude,
            exclude_sources=exclude_sources,
            only_sources=only_sources,
            only_internal=only_internal,
            gwas_all=gwas_all,
            diff_path=diff_path,
            no_update=no_update,
            no_gnomad=no_gnomad,
            no_alphamissense=no_alphamissense,
            no_cadd=no_cadd,
            sample=sample,
            vcf_out=vcf_out,
            keep_filtered=keep_filtered,
            min_gq=min_gq,
            filter_path=filter_path,
            show_unchecked=show_unchecked,
            panel_info=panel_info,
        )


def _run_analysis_command_inner(
    file_path: Path,
    fmt: str | None,
    data_dir: Path | None,
    output: Path | None,
    report_format: str | None,
    min_magnitude: float,
    category: str | None,
    genes: frozenset[str] | None,
    rsids: frozenset[str] | None = None,
    build: str | None = None,
    include_benign: bool = False,
    gwas_min_magnitude: float | None = None,
    snpedia_min_magnitude: float | None = None,
    exclude_sources: frozenset[str] | None = None,
    only_sources: tuple[str, ...] | None = None,
    only_internal: frozenset[str] | None = None,
    gwas_all: bool = False,
    diff_path: Path | None = None,
    no_update: bool = False,
    no_gnomad: bool = False,
    no_alphamissense: bool = False,
    no_cadd: bool = False,
    sample: str | None = None,
    vcf_out: Path | None = None,
    keep_filtered: bool = False,
    min_gq: int | None = None,
    filter_path: Path | None = None,
    show_unchecked: bool = False,
    panel_info: dict[str, object] | None = None,
) -> None:
    from allelix.reports import check_writable, same_destination, validate_output_path

    # Before any work (2.5.2): no output may be a file this run reads (the
    # input, the --diff baseline, the --filter-file), and each must be writable.
    inputs = [path for path in (file_path, diff_path, filter_path) if path is not None]
    try:
        for destination in (output, vcf_out):
            if destination is None:
                continue
            for source in inputs:
                validate_output_path(source, destination)
        if output is not None and vcf_out is not None and same_destination(output, vcf_out):
            msg = (
                f"--output {output} and --vcf-out {vcf_out} name the same file; "
                "choose two different paths."
            )
            raise ValueError(msg)
        for destination in (output, vcf_out):
            if destination is not None:
                check_writable(destination)
    except (OSError, RuntimeError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    # The report format and the --diff baseline are checked here too, before
    # the update step and the analysis (ADR-0056, 2.6.1).
    chosen = _format_from_path(output, report_format) if output is not None else None
    prev = None
    if diff_path is not None:
        try:
            prev = load_previous_report(diff_path)
        except OSError as exc:
            msg = f"Cannot read the --diff baseline {diff_path}: {exc.strerror or exc}"
            raise click.ClickException(msg) from exc
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc

    # The parser first: a --format warning is printed before anything else.
    parser = _resolve_parser(
        file_path, fmt, sample=sample, keep_filtered=keep_filtered, min_gq=min_gq
    )
    # --vcf-out preflight. Bail before any expensive setup so a
    # user who mistyped the flag or aimed it at a 23andMe file finds
    # out immediately, not after the analyze pipeline runs.
    if vcf_out is not None:
        if parser.name != "vcf":
            raise click.ClickException(
                f"--vcf-out requires VCF or gVCF input; got {parser.display_name} "
                f"({parser.name!r}). Convert to VCF first, or drop --vcf-out to "
                "produce the default report."
            )
        from allelix.reports.vcf import refuse_compressed_name

        try:
            refuse_compressed_name(vcf_out)
        except ValueError as exc:
            raise click.ClickException(f"--vcf-out: {exc}") from exc
        # lexists: a dangling link is a name too, and writing through it
        # would create its target (2.7.0).
        if os.path.lexists(vcf_out):
            raise click.ClickException(
                f"--vcf-out refuses to overwrite an existing file or link: {vcf_out}. "
                "Move or delete it, or choose a different path."
            )
        # The annotated VCF is committed with a hard link: a file system
        # without them is refused now, not after the whole run (2.7.1).
        from allelix.reports import check_hard_links

        try:
            check_hard_links(vcf_out)
        except OSError as exc:
            raise click.ClickException(str(exc)) from exc

    resolved = resolve_data_dir(data_dir, create=not no_update)
    from allelix.config import load_config

    # An unreadable config.toml stops the run before the update step writes.
    cfg = load_config(resolved, create=not no_update)
    # The user's choices come first: a source switched off is neither
    # prepared, refreshed nor consulted for another source (ADR-0067).
    registry = get_annotators(resolved)
    choices = _source_choices(
        registry,
        cfg,
        exclude_sources=exclude_sources,
        flags={"gnomad": no_gnomad, "alphamissense": no_alphamissense, "cadd": no_cadd},
    )
    if only_internal is not None:
        for req_name in sorted(only_internal):
            if req_name in choices:
                cli_name = _ONLY_INTERNAL_TO_CANONICAL.get(req_name, req_name)
                reason = choices[req_name]
                if reason == "disabled":
                    msg = (
                        f"--only {cli_name} conflicts with config.toml: "
                        f"sources.{req_name} is disabled in config."
                    )
                elif reason == "license":
                    msg = (
                        f"--only {cli_name} conflicts with license.commercial: "
                        f"{cli_name} is excluded under commercial licensing."
                    )
                elif reason == "excluded":
                    msg = f"--only {cli_name} cannot be combined with --exclude-{cli_name}."
                else:
                    msg = f"--only {cli_name} conflicts with source configuration ({reason})."
                raise click.UsageError(msg)
    omitted_by_only: frozenset[str] = (
        _PRIMARY_ONLY_INTERNAL_NAMES - only_internal if only_internal is not None else frozenset()
    )
    # Non-dependency primary sources omitted by --only (gwas, snpedia, pharmgkb)
    # are skipped during cache prep, auto-refresh, and startup readiness.
    # ClinVar stays outside switched_off so cross-source dependencies
    # (ReferenceCarriedFallback, rsID-less VCF recovery, --vcf-out CLIN_SIG)
    # remain active when installed (ADR-0077).
    omitted_non_dep = omitted_by_only - {"clinvar"}
    switched_off = frozenset(choices)
    skip_update = switched_off | omitted_non_dep
    if not no_update:
        prep_registry = (
            get_annotators(resolved, switched_off=switched_off) if switched_off else registry
        )
        _prepare_caches(
            [a for a in prep_registry if a.name not in skip_update],
            resolved,
            switched_off=[a for a in prep_registry if a.name in switched_off],
            convert_all_owned=False,
        )
        _maybe_refresh_databases(resolved, switched_off=skip_update)
    _, ready, not_ready, registry = _ready_annotators(
        data_dir,
        include_benign=include_benign,
        gwas_filter_traits=not gwas_all,
        cadd_full=cfg.cadd_full,
        switched_off=switched_off,
        ignore_for_startup=omitted_non_dep,
        required_sources=only_internal,
        create_data_dir=not no_update,
    )
    ready = [a for a in ready if a.name not in choices]
    # gnomAD, AlphaMissense, CADD and the identity table run through
    # their own parameters, not the generic annotator loop.
    gnomad_annotator, ready = _pop_enrichment_annotator(ready, "gnomad", skip=False)
    am_annotator, ready = _pop_enrichment_annotator(ready, "alphamissense", skip=False)
    cadd_annotator, ready = _pop_enrichment_annotator(ready, "cadd", skip=False)
    identity_annotator, ready = _pop_enrichment_annotator(ready, "rsid_identity", skip=False)
    # The transcript caches give gene effects to the annotated VCF and the
    # report, not annotations of their own.
    transcript_annotator, ready = _pop_enrichment_annotator(ready, "transcripts", skip=False)
    # Capture ready ClinVar before --only filtering so cross-source resolution
    # dependencies stay wired when --only omits ClinVar findings (ADR-0077).
    clinvar_resolver_dep = next((a for a in ready if a.name == "clinvar"), None)
    if only_internal is not None:
        ready = [a for a in ready if a.name in only_internal]

    from allelix.cli._progress import get_active_progress

    emitter = get_active_progress()

    if emitter is not None:
        emitter.start("parse", f"Reading {display_filename(file_path)}")

    # A source the user turned off or omitted via --only is not reported as unusable.
    unready = [
        (a, a.cache_status())
        for a in not_ready
        if a.name not in choices and a.name not in omitted_by_only
    ]
    for annotator, status in unready:
        skip_msg = f"Skipping {unready_line(annotator, status)}"
        console.print(f"[yellow]{literal(skip_msg)}[/yellow]")
        if emitter is not None:
            emitter.emit("parse", "progress", message=skip_msg, force=True)

    preflight_notices: list[tuple[str, str]] = list(
        getattr(parser, "_preflight_input_notices", ())
    )
    if emitter is not None:
        for _code, notice_msg in preflight_notices:
            emitter.emit("parse", "progress", message=f"Warning: {notice_msg}", force=True)

    all_active: list[Annotator] = list(ready)
    if gnomad_annotator is not None and gnomad_annotator.is_ready():
        all_active.append(gnomad_annotator)
    if am_annotator is not None and am_annotator.is_ready():
        all_active.append(am_annotator)
    if cadd_annotator is not None and cadd_annotator.is_ready():
        all_active.append(cadd_annotator)
    if identity_annotator is not None and identity_annotator.is_ready():
        all_active.append(identity_annotator)
    versions = ", ".join(f"{a.display_name} ({a.version() or 'unknown'})" for a in all_active)
    console.print(f"[dim]Analyzing against: {literal(versions)}[/dim]")

    high_value = load_high_value_snps()
    hv_rsids = set(high_value)

    def _on_batch_progress(total_seen: int) -> None:
        if emitter is not None:
            emitter.progress(
                "annotate",
                current=total_seen,
                message=f"Processed {total_seen:,} variants",
            )

    counter, stderr_handler, snapshot = _wire_parser_logging()
    try:
        if emitter is not None:
            emitter.done("parse", f"Detected {parser.display_name}")
            emitter.start("annotate", "Annotating variants")
        result = run_analysis(
            file_path,
            parser,
            ready,
            skipped_count_provider=lambda: counter.count,
            build_override=build,
            gnomad=cast("GnomadAnnotator | None", gnomad_annotator),
            alphamissense=cast("AlphaMissenseAnnotator | None", am_annotator),
            cadd=cast("CaddAnnotator | None", cadd_annotator),
            identity=cast("RsidIdentityAnnotator | None", identity_annotator),
            transcripts=cast("TranscriptAnnotator | None", transcript_annotator),
            clinvar_resolver=cast("ClinVarAnnotator | None", clinvar_resolver_dep),
            plausibility=cfg.plausibility,
            high_value_rsids=hv_rsids,
            panel_rsids=rsids,
            collect_vcf_write_inputs=vcf_out is not None,
            resource_owners=registry,
            progress_callback=_on_batch_progress if emitter is not None else None,
        )
    except (BuildDecisionError, UnusableInputError) as exc:
        # ADR-0044: stop before any report, annotated VCF or diff is written.
        raise click.ClickException(str(exc)) from exc
    finally:
        _unwire_parser_logging(counter, stderr_handler, snapshot)
    failures = {a.name: (status.state.value, unready_line(a, status)) for a, status in unready}
    not_applicable = (
        [identity_annotator.name]
        if identity_annotator is not None and result.build not in _IDENTITY_BUILDS
        else []
    )
    for annotator in ready:
        if annotator.serves_build(result.build):
            continue
        # ClinVar is ready on the other build only.
        if result.build in CLINVAR_SUPPORTED_BUILDS:
            other = ClinVarAnnotator(resolved, builds=(result.build,))
            status = other.cache_status()
            failures[annotator.name] = (status.state.value, unready_line(other, status))
            console.print(
                f"[yellow]Skipping {literal(unready_line(other, status))}"
                f" (input is {literal(result.build)})[/yellow]"
            )
        else:
            not_applicable.append(annotator.name)
    served_ready = [a for a in ready if a.serves_build(result.build)]
    if only_internal is not None and not served_ready:
        reasons = "\n".join(
            f"  {failures[a.name][1]}"
            if a.name in failures
            else f"  {a.display_name}: not applicable for {result.build}."
            for a in ready
        )
        raise click.ClickException(
            f"None of the requested --only source(s) serve {result.build}. "
            f"Run `allelix db update` first.\n{reasons}"
        )
    if transcript_annotator is not None and not any(
        name == transcript_annotator.name for name, _ in result.annotators_used
    ):
        # Ready on the other build only, or a build the gene maps do not cover.
        if result.build in TRANSCRIPT_BUILDS:
            status = cast("TranscriptAnnotator", transcript_annotator).cache_status(result.build)
            failures[transcript_annotator.name] = (
                status.state.value,
                unready_line(transcript_annotator, status),
            )
        else:
            not_applicable.append(transcript_annotator.name)
    # Precedence for overlapping exclusions (ADR-0067, ADR-0077): explicit
    # config/license/flag disables (``choices``) take precedence over pure
    # ``--only`` omission so genuine ``disabled``/``license`` reasons and
    # ``source_dependency_unavailable`` disclosures are never masked.
    report_choices = dict(choices)
    for name in omitted_by_only:
        report_choices.setdefault(name, "excluded")
    result.sources = build_sources(
        [(a.name, a.display_name) for a in registry],
        choices=report_choices,
        failures=failures,
        used=dict(result.annotators_used),
        not_applicable=not_applicable,
    )
    # Notices about the input file; already printed as "warning:" lines.
    seen_notices: set[tuple[str, str]] = set()
    preflight_notice_set = set(preflight_notices)
    for code, message in (*preflight_notices, *counter.input_notices):
        pair = (code, message)
        if pair in seen_notices:
            continue
        seen_notices.add(pair)
        result.report_warnings.append(ReportWarning(code, message))
        if emitter is not None and pair not in preflight_notice_set:
            emitter.emit("annotate", "progress", message=f"Warning: {message}", force=True)
    warning = clinvar_skipped_warning(result.sources)
    if warning is not None:
        result.report_warnings.insert(0, warning)
    # ClinPGx ran on a cache without CPIC's allele-function data (ADR-0065).
    for annotator in ready:
        if isinstance(annotator, PharmGKBAnnotator) and annotator.cpic_unavailable():
            result.report_warnings.append(ReportWarning(CPIC_UNAVAILABLE, CPIC_UNAVAILABLE_TEXT))
    # A switched-off source is not consulted by the sources that depend on it.
    display = {a.name: a.display_name for a in registry}
    for name in choices:
        if name in _DEPENDENCY_USES:
            result.report_warnings.append(
                ReportWarning(
                    SOURCE_DEPENDENCY_UNAVAILABLE,
                    f"{display.get(name, name)} is switched off, so no other source used "
                    f"it: {_DEPENDENCY_USES[name]}. Results that would need it are made "
                    "without it.",
                )
            )
    forced = forced_warning(parser)
    if forced is not None:
        result.report_warnings.insert(0, forced)
    # --build forced a build the file's known-SNP positions match none of
    # (2.5.2): the build notice is already on the console; the report keeps it.
    from allelix.reports.build_text import forced_unmatched_text

    unmatched = (
        forced_unmatched_text(result.build_diagnostics)
        if result.build_diagnostics is not None
        else None
    )
    if unmatched is not None:
        result.report_warnings.insert(0, ReportWarning(BUILD_OVERRIDE_UNMATCHED, unmatched))
    unchecked = unchecked_sites(
        high_value,
        result.hv_variants,
        result.di_calls_at_plp,
        result.vcf_quality.reference_carried_not_in_file_rsids
        if result.vcf_quality is not None
        else [],
        result.unchecked_calls,
        build=result.build,
    )
    di_unchecked = [site for site in unchecked if site.reason == UNCHECKED_DI_CALL]
    if di_unchecked:
        result.report_warnings.append(
            ReportWarning(
                DI_CALLS_NOT_CHECKED,
                f"{len(di_unchecked)} call(s) at high-value or Pathogenic sites are written "
                "as D or I and could not be checked: "
                + "; ".join(site.text for site in di_unchecked),
                len(di_unchecked),
            )
        )
    for report_warning in result.report_warnings:
        if report_warning.code in _LOGGED_INPUT_NOTICES:
            continue  # already printed and emitted via counter.input_notices
        if report_warning.code == BUILD_OVERRIDE_UNMATCHED:
            if emitter is not None:
                emitter.emit(
                    "annotate",
                    "progress",
                    message=f"Warning: {report_warning.message}",
                    force=True,
                )
            continue  # already printed as the build notice
        if report_warning.code == DI_CALLS_NOT_CHECKED:
            if emitter is not None:
                emitter.emit(
                    "annotate",
                    "progress",
                    message=f"Warning: {report_warning.message}",
                    force=True,
                )
            continue  # in the unchecked block below: counted there, named in JSON (2.6.2)
        console.print(f"[bold yellow]Warning:[/bold yellow] {literal(report_warning.message)}")
        if emitter is not None:
            emitter.emit(
                "annotate", "progress", message=f"Warning: {report_warning.message}", force=True
            )

    missing_resolvers = tuple(
        label
        for label, source in (
            ("the rsID identity table", identity_annotator),
            ("gnomAD", gnomad_annotator),
        )
        if source is None or not source.is_ready()
    )
    _reject_unusable(parser, file_path, result.total_variants)
    if emitter is not None:
        emitter.done(
            "annotate",
            f"Annotated {result.total_variants:,} variants",
            current=result.total_variants,
            total=result.total_variants,
        )
    _emit_build_diagnostics(result)
    _emit_runtime_nudges(result, missing_resolvers)

    hv_warnings = scan_no_calls(result.hv_variants, high_value, result.high_value_vcf_states)
    mark = warning_mark(console)
    if hv_warnings:
        console.print(
            f"[bold red]Warning:[/bold red] {len(hv_warnings)} high-value SNP(s) returned no-call:"
        )
        for line in format_warnings(hv_warnings):
            console.print(f"  [red]{mark}[/red] {literal(line)}")
    # 2.6.2: only the high-value sites and the non-D/I calls at P/LP rsIDs
    # are named; the rest are counted by kind, unless --show-unchecked.
    inline, counted = unchecked_rollup(unchecked)
    if unchecked and (show_unchecked or not counted):
        console.print(
            f"[bold red]Warning:[/bold red] {len(unchecked)} high-value or Pathogenic "
            "site(s) could not be checked:"
        )
        for site in unchecked:
            console.print(f"  [red]{mark}[/red] {literal(site.text)}")
    elif unchecked:
        console.print(
            f"[bold red]Warning:[/bold red] {len(unchecked):,} high-value or Pathogenic "
            f"site(s) could not be checked: {len(inline):,} named here, "
            f"{len(unchecked) - len(inline):,} counted by reason."
        )
        for site in inline:
            console.print(f"  [red]{mark}[/red] {literal(site.text)}")
        for line in counted:
            console.print(f"  [red]{mark}[/red] {literal(line)}")
        console.print(
            "  Run again with --show-unchecked to list every site; a JSON report lists them all."
        )

    if counter.count:
        suffix = "" if emitter is not None else " (see warnings on stderr)"
        console.print(
            f"[yellow]Note:[/yellow] {counter.count:,} malformed line(s) skipped{suffix}."
        )
    unplaced_line = unplaced_contig_line(result.unplaced_contig_calls)
    for line in (
        vcf_quality_lines(
            result.vcf_quality,
            sources_ran={name for name, _ver in result.annotators_used},
        )
        + array_quality_lines(result.array_quality, result.probe_classes)
        + placement_lines(result.placement)
        + ([unplaced_line] if unplaced_line else [])
    ):
        console.print(f"[yellow]Note:[/yellow] {literal(line)}")
    if result.input_method:
        console.print(
            "[yellow]Note:[/yellow] input method: "
            f"{literal(input_method_label(result.input_method))}."
            + (
                " Rare variants are the least reliable imputed calls; confirm any finding"
                " by direct genotyping."
                if is_imputed(result.input_method)
                else ""
            )
        )

    source_floors: dict[str, float] | None = None
    if gwas_min_magnitude is not None or snpedia_min_magnitude is not None:
        source_floors = {}
        if gwas_min_magnitude is not None:
            source_floors["gwas"] = gwas_min_magnitude
        if snpedia_min_magnitude is not None:
            source_floors["snpedia"] = snpedia_min_magnitude

    diff_result = None
    pending_report_warnings: list[str] = []
    if prev is not None:
        filtered_for_diff = result.filter(
            min_magnitude=min_magnitude,
            category=category,
            genes=genes,
            rsids=rsids,
            source_min_magnitudes=source_floors,
        )
        # Below the display floor means the floors exclude the finding,
        # before the GWAS rollup hides a PheCode sibling (2.5.2).
        above_floor = {id(a) for a in filtered_for_diff}
        filtered_for_diff = rollup_gwas_duplicates(filtered_for_diff)
        # Removal means absent from the current findings in scope, before any
        # display floor: a finding scored below the floor is changed. The pool
        # is the displayed findings, rolled up as the report shows them, plus
        # the in-scope findings the report does not display; a hidden GWAS
        # PheCode sibling never replaces a displayed parent.
        displayed = {id(a) for a in filtered_for_diff}
        undisplayed = [
            a
            for a in result.filter(min_magnitude=0.0, category=category, genes=genes, rsids=rsids)
            if id(a) not in displayed
        ]
        # A baseline from the other build has other positions for the same
        # variants: pair without the site, and say so once (2.7.1).
        from allelix.reports.diff import baseline_assessed_sources

        other_build = baseline_build_differs(prev, result.build)
        try:
            prev_assessed = baseline_assessed_sources(prev)
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc
        curr_assessed = frozenset(
            a.name for a in served_ready if a.name in _PRIMARY_ONLY_INTERNAL_NAMES
        )
        scope_diff_note: str | None = None
        no_common_sources = False
        if prev_assessed is not None:
            common_scope = prev_assessed & curr_assessed
            diff_current = [a for a in filtered_for_diff if a.source in common_scope]
            diff_unfiltered = [
                a for a in (filtered_for_diff + undisplayed) if a.source in common_scope
            ]
            diff_prev = [d for d in prev["annotations"] if d.get("source") in common_scope]
            if prev_assessed != curr_assessed:
                prev_names = (
                    ", ".join(sorted(_ONLY_INTERNAL_TO_CANONICAL[s] for s in prev_assessed))
                    or "none"
                )
                curr_names = (
                    ", ".join(sorted(_ONLY_INTERNAL_TO_CANONICAL[s] for s in curr_assessed))
                    or "none"
                )
                if not common_scope:
                    no_common_sources = True
                    scope_diff_note = (
                        f"the --diff baseline ({prev_names}) and this run ({curr_names}) have "
                        "disjoint assessed primary source scopes; no primary sources were "
                        "compared, and findings from uncompared sources are not reported as "
                        "new or removed."
                    )
                else:
                    common_names = ", ".join(
                        sorted(_ONLY_INTERNAL_TO_CANONICAL[s] for s in common_scope)
                    )
                    omitted_names = ", ".join(
                        sorted(
                            _ONLY_INTERNAL_TO_CANONICAL[s] for s in prev_assessed ^ curr_assessed
                        )
                    )
                    scope_diff_note = (
                        "the --diff baseline and this run assessed different primary sources; "
                        f"compared common source(s): {common_names}. Uncompared source(s) "
                        f"({omitted_names}) are not reported as new or removed."
                    )
        else:
            prev_schema_raw = prev.get("schema_version")
            prev_is_v19 = (
                isinstance(prev_schema_raw, str)
                and prev_schema_raw.isdigit()
                and int(prev_schema_raw) >= 19
            )
            if prev_is_v19:
                # A v19+ baseline lacking any primary-source provenance in sources[]
                # or annotators[] cannot establish what was assessed; exclude unsupported
                # changes rather than fabricating "new" or "removed" findings.
                diff_current = []
                diff_unfiltered = []
                diff_prev = []
                no_common_sources = True
                scope_diff_note = (
                    "the --diff baseline does not record any assessed primary sources in "
                    "sources[] or annotators[]; no primary sources were compared, and findings "
                    "from uncompared sources are not reported as new or removed."
                )
            else:
                from allelix.reports.diff import baseline_only_sources

                prev_only_bound = baseline_only_sources(prev)
                common_scope = (
                    curr_assessed & prev_only_bound
                    if prev_only_bound is not None
                    else curr_assessed
                )
                diff_current = [a for a in filtered_for_diff if a.source in common_scope]
                diff_unfiltered = [
                    a for a in (filtered_for_diff + undisplayed) if a.source in common_scope
                ]
                diff_prev = [d for d in prev["annotations"] if d.get("source") in common_scope]
                common_names = (
                    ", ".join(sorted(_ONLY_INTERNAL_TO_CANONICAL[s] for s in common_scope))
                    or "none"
                )
                prev_ann_sources = {
                    str(d.get("source"))
                    for d in prev["annotations"]
                    if d.get("source") in _PRIMARY_ONLY_INTERNAL_NAMES
                }
                uncompared_prev = prev_ann_sources - common_scope
                omitted_set = (_PRIMARY_ONLY_INTERNAL_NAMES - common_scope) | uncompared_prev
                if prev_only_bound is not None and not common_scope:
                    no_common_sources = True
                    prev_names = (
                        ", ".join(sorted(_ONLY_INTERNAL_TO_CANONICAL[s] for s in prev_only_bound))
                        or "none"
                    )
                    curr_names = (
                        ", ".join(sorted(_ONLY_INTERNAL_TO_CANONICAL[s] for s in curr_assessed))
                        or "none"
                    )
                    scope_diff_note = (
                        f"the --diff baseline filters.only ({prev_names}) and this run "
                        f"({curr_names}) have disjoint primary source scopes; no primary "
                        "sources were compared, and findings from uncompared sources are not "
                        "reported as new or removed."
                    )
                elif (
                    prev_only_bound is not None or only_internal is not None or uncompared_prev
                ) and omitted_set:
                    omitted_names = ", ".join(
                        sorted(_ONLY_INTERNAL_TO_CANONICAL[s] for s in omitted_set)
                    )
                    scope_diff_note = (
                        "the --diff baseline predates per-source provenance and compared "
                        f"source(s): {common_names}; uncompared source(s) ({omitted_names}) are "
                        "not reported as new or removed."
                    )
                else:
                    scope_diff_note = (
                        "the --diff baseline does not record which primary sources were assessed; "
                        f"compared against this run's assessed source(s) ({common_names}), so "
                        "differences may include sources the baseline did not query."
                    )

        diff_result = compute_diff(
            diff_current,
            diff_prev,
            prev.get("generated_at", ""),
            unfiltered=diff_unfiltered,
            below_floor={id(a) for a in undisplayed if id(a) not in above_floor},
            ignore_sites=other_build is not None,
        )
        diff_result.no_common_sources = no_common_sources
        if scope_diff_note is not None:
            diff_result.extra_notes.append(scope_diff_note)
            if output is not None:
                console.print(f"[bold yellow]Note:[/bold yellow] {scope_diff_note}")
            pending_report_warnings.append(f"Warning: {scope_diff_note}")
        if other_build is not None:
            build_diff_note = (
                f"the --diff baseline is on {other_build} and "
                f"this run is on {result.build}; the builds differ, so findings are compared by "
                "rsID or stable ClinVar allele ID and allele, not by position (a finding known "
                "only by its position without either ID can still show as removed and new)."
            )
            diff_result.extra_notes.append(build_diff_note)
            if output is not None:
                console.print(f"[bold yellow]Note:[/bold yellow] {build_diff_note}")
            pending_report_warnings.append(f"Warning: {build_diff_note}")
        prev_input_info = prev.get("input") or {}
        raw_prev_input = prev_input_info.get("file")
        previous_input = (
            display_filename(raw_prev_input)
            if isinstance(raw_prev_input, str) and raw_prev_input
            else None
        )
        current_input = display_filename(file_path)
        if previous_input and previous_input != current_input:
            file_diff_warn = (
                f"the --diff baseline was made from "
                f"{previous_input}, not {current_input}; the comparison "
                "may be between two different people or files."
            )
            diff_result.extra_notes.append(f"Warning: {file_diff_warn}")
            if output is not None:
                console.print(f"[bold yellow]Warning:[/bold yellow] {literal(file_diff_warn)}")
            pending_report_warnings.append(f"Warning: {file_diff_warn}")
        raw_prev_sample = prev_input_info.get("sample_id")
        previous_sample = (
            display_filename(raw_prev_sample.strip())
            if isinstance(raw_prev_sample, str) and raw_prev_sample.strip()
            else None
        )
        current_sample = (
            display_filename(result.sample_id.strip())
            if result.sample_id and result.sample_id.strip()
            else None
        )
        if previous_sample and current_sample and previous_sample != current_sample:
            sample_diff_warn = (
                f"the --diff baseline was made from sample "
                f"{previous_sample}, not {current_sample}; the comparison "
                "may be between two different people."
            )
            diff_result.extra_notes.append(f"Warning: {sample_diff_warn}")
            if output is not None:
                console.print(f"[bold yellow]Warning:[/bold yellow] {literal(sample_diff_warn)}")
            pending_report_warnings.append(f"Warning: {sample_diff_warn}")

    if emitter is not None:
        emitter.start("report", "Writing report")
        for report_warn in pending_report_warnings:
            emitter.emit("report", "progress", message=report_warn, force=True)
    if output is None:
        if diff_result is not None:
            rendered = render_terminal_diff(diff_result, console)
        else:
            rendered = render_terminal(
                result,
                console=console,
                min_magnitude=min_magnitude,
                category=category,
                genes=genes,
                rsids=rsids,
                source_min_magnitudes=source_floors,
                panel_info=panel_info,
            )
    else:
        hv_warning_lines = format_warnings(hv_warnings) if hv_warnings else None
        if chosen == "json":
            hv_dicts = (
                [
                    {
                        "rsid": w.snp.rsid,
                        "gene": w.snp.gene,
                        "note": w.snp.note,
                        "reason": w.reason,
                    }
                    for w in hv_warnings
                ]
                if hv_warnings
                else None
            )
            rendered = render_json(
                result,
                output_path=output,
                min_magnitude=min_magnitude,
                category=category,
                genes=genes,
                rsids=rsids,
                source_min_magnitudes=source_floors,
                diff=diff_result,
                high_value_no_calls=hv_dicts,
                high_value_unchecked=[site.to_dict() for site in unchecked] or None,
                panel_info=panel_info,
                only_sources=only_sources,
            )
        else:
            rendered = render_html(
                result,
                output_path=output,
                min_magnitude=min_magnitude,
                category=category,
                genes=genes,
                rsids=rsids,
                source_min_magnitudes=source_floors,
                diff=diff_result,
                high_value_no_calls=hv_warning_lines,
                high_value_unchecked=[site.text for site in unchecked] or None,
                high_value_unchecked_named=[site.text for site in inline],
                high_value_unchecked_counts=counted,
                high_value_unchecked_sites=unchecked or None,
                panel_info=panel_info,
                filter_path=filter_path,
            )
        console.print(f"[green]Wrote {rendered:,} annotation(s) to {literal(str(output))}[/green]")

    if vcf_out is not None:
        from allelix.reports.vcf import render_vcf

        # Pipeline populates result.vcf_write_inputs whenever the
        # ``collect_vcf_write_inputs`` flag is set — which the preflight
        # above guarantees for this branch — so the None case here is
        # a defensive assert, not a runtime path.
        assert result.vcf_write_inputs is not None
        csq = result.vcf_write_inputs.csq
        try:
            stamped = render_vcf(
                input_method=result.input_method,
                input_path=file_path,
                output_path=vcf_out,
                build=result.build,
                build_source=(
                    result.build_diagnostics.source
                    if result.build_diagnostics is not None
                    else None
                ),
                annotators_used=result.annotators_used,
                skipped_sources=[
                    (s.name, s.reason or "") for s in result.sources if s.state == "skipped"
                ],
                annotations_by_key=result.vcf_write_inputs.annotations_by_key,
                recovered_rsids=result.vcf_write_inputs.recovered_rsids,
                keep_filtered=keep_filtered,
                reference_rows=result.vcf_write_inputs.reference_rows,
                reference_records=result.vcf_write_inputs.reference_records,
                reference_split=result.vcf_write_inputs.reference_split,
                record_rows=result.vcf_write_inputs.record_rows,
                record_recovered=result.vcf_write_inputs.record_recovered,
                csq=result.vcf_write_inputs.csq,
                csq_names=result.vcf_write_inputs.csq_names,
                sample_index=result.vcf_write_inputs.sample_index,
                csq_rejected=result.vcf_write_inputs.csq_rejected,
                # The preflight found the name free: anything there now is not ours.
                replace_existing=False,
            )
        finally:
            if csq is not None:
                csq.close()
        console.print(
            f"[green]Wrote annotated VCF with {stamped:,} stamped row(s) to "
            f"{literal(str(vcf_out))}[/green]"
        )
        if csq is not None:
            stats = csq.stats
            console.print(
                f"[dim]Gene effects (CSQ) on {stats.records_with_csq:,} record(s); "
                f"{stats.ref_mismatches:,} with a REF other than the reference, "
                f"{stats.hgvs_window:,} with an HGVS the windows cannot support, "
                f"{stats.mt_not_rcrs:,} MT record(s) not on the rCRS.[/dim]"
            )

    if emitter is not None:
        emitter.done("report", f"Rendered {rendered:,} annotation(s)")

    console.print(
        f"[dim]{len(result.annotations):,} total annotation(s) from {len(served_ready)} "
        f"database(s) across {result.total_variants:,} variant(s).[/dim]"
    )
