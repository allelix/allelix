# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Utility subcommands: stats, extract, compare, export."""

from __future__ import annotations

import os
from contextvars import ContextVar
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING, Any

import click
from rich.table import Table

from allelix.annotators import configured_source
from allelix.attribution import Placements, placement_index, site_names
from allelix.cli import _helpers, main
from allelix.cli._helpers import console
from allelix.cli._options import (
    _BUILD_OPT_POSITIONS,
    _DATA_DIR_OPT,
    _FILE_ARG,
    _FORMAT_OPT,
    _PROGRESS_JSON_OPT,
    _SAMPLE_OPT,
)
from allelix.databases import resolve_data_dir
from allelix.models import NO_CALL_MARKER, Variant
from allelix.parsers._helpers import normalize_chromosome, summary_chromosome
from allelix.parsers.split_site import Outcome, rsid_views
from allelix.reports import display_filename
from allelix.reports._pipeline import BuildDiagnostics, UnusableInputError
from allelix.reports.build_text import short_source
from allelix.utils import source_id
from allelix.utils.build_detect import (
    BUILD_GRCH38,
    SOURCE_CONTIG_LENGTHS,
    SOURCE_OVERRIDE,
    BuildDecisionError,
    detect_build,
)
from allelix.utils.markup import literal, warning_mark
from allelix.utils.numbers import readable_int

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator

    from allelix.annotators.naming_chain import Named
    from allelix.cli._progress import ProgressEmitter
    from allelix.exporters.plink import RecordKey
    from allelix.parsers.base import GenotypeParser
    from allelix.parsers.split_site import SplitSite
    from allelix.parsers.vcf import SplitSiteWithheld
    from allelix.utils.build_detect import BuildDecision


@main.command()
@_FILE_ARG
@_FORMAT_OPT
@_SAMPLE_OPT
@_DATA_DIR_OPT
@_BUILD_OPT_POSITIONS
@_PROGRESS_JSON_OPT
def stats(
    file_path: Path,
    fmt: str | None,
    sample: str | None,
    data_dir: Path | None,
    build: str,
    progress_json: bool,
) -> None:
    """Show summary statistics for a genotype file.

    High-value no-call warnings cover rsID-less VCF records too: calls are
    resolved to rsIDs with the installed databases first; a source switched
    off in the config is not used (ADR-0067).

    VCF genotype counts include reference-only records, before filtering.
    """
    from allelix.cli._progress import progress_json_context

    with progress_json_context(progress_json, initial_stage="parse") as emitter:
        _stats_inner(
            file_path=file_path,
            fmt=fmt,
            sample=sample,
            data_dir=data_dir,
            build=build,
            emitter=emitter,
        )


def _stats_inner(
    *,
    file_path: Path,
    fmt: str | None,
    sample: str | None,
    data_dir: Path | None,
    build: str,
    emitter: ProgressEmitter | None = None,
) -> None:
    from allelix.reports.high_value import format_warnings, load_high_value_snps, scan_no_calls

    if emitter is not None:
        emitter.start("parse", f"Reading {display_filename(file_path)}")
    parser = _helpers._resolve_parser(file_path, fmt, sample=sample)
    _helpers.note_imputed_input(parser, file_path)
    counter, stderr_handler, snapshot = _helpers._wire_parser_logging()

    high_value = load_high_value_snps()
    hv_rsids = set(high_value)
    hv_variants: list[Variant] = []

    total = 0
    no_calls = 0
    het = 0
    hom = 0
    chrom_counts: dict[str, int] = {}
    try:
        metadata = parser.get_metadata(file_path)
        with _helpers._resolved_variants(
            parser,
            file_path,
            data_dir=data_dir,
            build_override=_helpers._normalize_cli_build(build),
            high_value=hv_rsids,
        ) as resolved:
            for variant in resolved.variants:
                total += 1
                if emitter is not None and total % 50_000 == 0:
                    emitter.progress("parse", current=total, message=f"Read {total:,} variants")
                for target in resolved.high_value_targets(variant):
                    hv_variants.append(
                        variant if variant.rsid == target else replace(variant, rsid=target)
                    )
                if variant.is_no_call:
                    no_calls += 1
                elif variant.is_heterozygous:
                    het += 1
                else:
                    hom += 1
                # A standard chromosome under its lookup name (23 and X are one
                # row); any other contig as the reader gave it.
                chrom = summary_chromosome(variant.chromosome)
                chrom_counts[chrom] = chrom_counts.get(chrom, 0) + 1
    finally:
        _helpers._unwire_parser_logging(counter, stderr_handler, snapshot)
    if emitter is not None:
        seen_notices: set[tuple[str, str]] = set()
        for code, message in (
            *getattr(parser, "_preflight_input_notices", ()),
            *counter.input_notices,
        ):
            pair = (code, message)
            if pair in seen_notices:
                continue
            seen_notices.add(pair)
            emitter.emit("parse", "progress", message=f"Warning: {message}", force=True)
        emitter.done("parse", f"Read {total:,} variants", current=total, total=total)
        emitter.start("report", "Formatting summary")

    summary = Table(title=f"Genotype File Stats: {literal(display_filename(file_path))}")
    summary.add_column("Metric", style="cyan", no_wrap=True)
    summary.add_column("Value", style="green")
    summary.add_row("Format", parser.display_name)
    summary.add_row("Sample ID", literal(metadata["sample_id"] or "(unknown)"))
    decision = resolved.decision
    diag = resolved.build_diagnostics()
    # The same decision as ``analyze`` (ADR-0044), with where it came from.
    summary.add_row("Build", f"{diag.effective_build} ({short_source(diag)})")
    summary.add_row("Total SNPs", f"{total:,}")
    summary.add_row("No-calls", f"{no_calls:,} ({_helpers._percent(no_calls, total)})")
    summary.add_row("Heterozygous", f"{het:,} ({_helpers._percent(het, total)})")
    summary.add_row("Homozygous (incl. haploid)", f"{hom:,} ({_helpers._percent(hom, total)})")
    if counter.count:
        suffix = "" if emitter is not None else " (see warnings on stderr)"
        summary.add_row(
            "Skipped (malformed)",
            f"[yellow]{counter.count:,}[/yellow]{suffix}",
        )

    hv_warnings = scan_no_calls(
        hv_variants, high_value, resolved.high_value_states(decision.build)
    )
    if hv_warnings:
        summary.add_row(
            "High-value no-calls",
            f"[red]{len(hv_warnings)}[/red]",
        )
    console.print(summary)
    quality = getattr(parser, "quality_stats", None)
    if quality is not None:
        counts = Table(title="VCF Genotype Records")
        counts.add_column("Metric", style="cyan")
        counts.add_column("Count", style="green", justify="right")
        counts.add_row("Genotype records", f"{quality.genotype_records:,}")
        counts.add_row("Homozygous-reference", f"{quality.hom_ref_calls:,}")
        counts.add_row("Non-reference", f"{quality.non_reference_calls:,}")
        console.print(counts)
        if quality.hom_ref_calls and not quality.non_reference_calls:
            console.print("[yellow]Note:[/yellow] This file has no non-reference calls.")
    _helpers._emit_build_notices(diag, banner=False)

    if hv_warnings:
        mark = warning_mark(console)
        for line in format_warnings(hv_warnings):
            console.print(f"  [red]{mark}[/red] {literal(line)}")
    if emitter is not None and counter.input_notices:
        for _code, message in counter.input_notices:
            console.print(f"[bold yellow]Warning:[/bold yellow] {literal(message)}")

    chrom_table = Table(title="Variants per Chromosome")
    chrom_table.add_column("Chromosome", style="cyan", no_wrap=True)
    chrom_table.add_column("Count", style="green", justify="right")
    for chrom in sorted(chrom_counts, key=_helpers._chrom_sort_key):
        chrom_table.add_row(literal(chrom), f"{chrom_counts[chrom]:,}")
    console.print(chrom_table)
    if emitter is not None:
        emitter.done("report", f"Summarized {total:,} variants")


def _canonical_extract_id(raw: str) -> str:
    r"""Normalize ASCII ``^rs[0-9]+$`` (case-insensitive) to lowercase; preserve other IDs."""
    from allelix.parsers._helpers import normalize_rsid

    return normalize_rsid(raw.strip())


def _is_rsid_token(token: str) -> bool:
    """True only for genuine ASCII ``rs<digits>`` identifiers (case-insensitive)."""
    from allelix.parsers._helpers import is_rsid

    return is_rsid(token, case_sensitive=False)


@main.command()
@_FILE_ARG
@_FORMAT_OPT
@click.option(
    "--snps",
    required=True,
    help="Comma-separated rsIDs to extract (e.g., rs1801133,rs4680).",
)
@_DATA_DIR_OPT
@_SAMPLE_OPT
@_BUILD_OPT_POSITIONS
def extract(
    file_path: Path,
    fmt: str | None,
    snps: str,
    data_dir: Path | None,
    sample: str | None,
    build: str,
) -> None:
    """Print genotypes for specific rsIDs (or exact vendor IDs) — spot-check calls.

    Useful for verifying ClinVar / ClinPGx hits against the actual file
    before trusting them. The "Genotype" column shows each call using the
    file's declared ploidy (e.g. ``C/T`` or ``G/G`` for diploid calls, ``G``
    or ``A`` for haploid calls and haploid reference blocks); "Het?" and
    "No-call?" answer the questions the carrier rule (ADR-0007) actually
    checks.

    For VCF input, an indexed fast-path is used automatically when the
    file name ends in ``.vcf.gz``, a ``.tbi`` index is present alongside,
    ``pysam`` is installed (``pip install allelix[vcf-index]``), the VCF is
    GRCh38 by its contig lengths or ``--build grch38`` and its chrM does not
    have the hg19 length, and gnomAD is installed and switched on to resolve
    rsIDs to coordinates. Requests still unfound after indexed
    lookup share one sequential pass, including mapped coordinate misses.
    Unavailable indexes fall back to the normal sequential scan.
    """
    parser = _helpers._resolve_parser(file_path, fmt, sample=sample)
    _helpers.note_imputed_input(parser, file_path)
    wanted = {_canonical_extract_id(s) for s in snps.split(",") if s.strip()}
    if not wanted:
        raise click.ClickException("--snps cannot be empty.")

    build_override = _helpers._normalize_cli_build(build)
    # Why a requested rsID's call is a no-call where the reason is not in the
    # table (2.7.1: a split site whose records contradict each other).
    notes: dict[str, set[tuple[str, int]]] = {}
    halves: dict[str, list[Variant]] = {}
    token = _EXTRACT_NOTES.set(notes)
    halves_token = _EXTRACT_SITE_HALVES.set(halves)
    try:
        try:
            try:
                found = _try_tabix_extract(file_path, wanted, sample, data_dir, build_override)
            except BuildDecisionError as exc:
                raise click.ClickException(str(exc)) from exc
            if found is None:
                # Sequential fallback — works for any parser.
                found = _sequential_extract(parser, file_path, wanted, data_dir, build_override)
                _maybe_print_vcf_index_hint(file_path)
        finally:
            _EXTRACT_NOTES.reset(token)
        _render_extract_table(file_path, wanted, found)
    finally:
        _EXTRACT_SITE_HALVES.reset(halves_token)
    # Only for the call shown: a full no-call at the withheld site itself,
    # never another position's call of the same rsID, nor a call with a known
    # allele (a half call) that another group at the same locus left.
    for rsid in sorted(notes):
        chosen = found.get(rsid)
        if (
            chosen is not None
            and not _known_allele(chosen)
            and (normalize_chromosome(chosen.chromosome), chosen.position) in notes[rsid]
        ):
            console.print(f"{literal(rsid)}: {literal(WITHHELD_SPLIT_SITE_NOTE)}")
    for rsid in sorted(halves):
        console.print(f"{literal(rsid)}: {literal(SPLIT_SITE_HALVES_NOTE)}")


def _sequential_extract(
    parser: GenotypeParser,
    file_path: Path,
    wanted: set[str],
    data_dir: Path | None = None,
    build_override: str | None = None,
) -> dict[str, Variant]:
    """Stream the file once; collect Variants whose rsID is in ``wanted``.

    Variant callers emit ``ID=.`` or positional pseudo-IDs
    (DeepVariant, DRAGEN, the GIAB GRCh38 benchmark). The stream goes
    through the shared rsID-less resolution step (``_resolved_variants``:
    build detection, then ClinVar / identity table / gnomAD), so a wanted
    rsID matches whether the file named it or a resolver recovered it.

    A VCF's reference and rejected records count too (2.5.2): an explicit
    diploid ``0/0`` (``0|0``, ALT ``.``) is a ``REF/REF`` call and a haploid
    ``0`` preserves single-allele ``REF``; a gVCF reference block covering a
    placement reports that site's ``REF/REF`` (or single ``REF`` when the
    block's GT is haploid ``0``); and a filtered, low-quality or zero-depth
    record is a no-call (``VcfParser.watch_extract``). A call resolution leaves
    without an rsID (a no-call, a REF-only half call) counts for every rsID
    placed at its position. One choice among them, the indexed path's too
    (``_extract_choice``, ADR-0054).

    The stream stops early once every request is settled (``_settled``: a
    usable call at its best-ranked placement, by header contig order then
    POS, or any call for an rsID without placements; without header contigs
    a placed rsID is never settled early), except when contig lengths
    decided the build: the known-SNP check at the end of the stream must run
    before anything is printed (ADR-0044).
    """
    from allelix.parsers.vcf import VcfParser

    counter, stderr_handler, snapshot = _helpers._wire_parser_logging()
    streamed: dict[str, list[Variant]] = {}
    sequence = 0
    if isinstance(parser, VcfParser):
        # A split site is read as the analysis reads it (ADR-0062, 2.7.1).
        parser.combine_split_sites = True
    try:
        with _helpers._resolved_variants(
            parser, file_path, data_dir=data_dir, build_override=build_override
        ) as resolved:
            placements = _extract_placements(wanted, data_dir, resolved.decision.build)
            # every answer is the file's call on the file's effective build, however it is
            # found: a resolved call, a parser's reference or filtered record, a record a
            # split site gives no call of its own, or a contradicting site's no-call
            effective = resolved.decision.build
            if isinstance(parser, VcfParser):
                loci: dict[str, list[tuple[int, str]]] = {}
                for places in placements.values():
                    for (chrom, pos), ref in places.items():
                        loci.setdefault(chrom, []).append((pos, ref))
                parser.watch_extract(frozenset(wanted), loci)
            placed_at: dict[tuple[str, int], list[str]] = {}
            for rsid, places in placements.items():
                for locus in places:
                    placed_at.setdefault(locus, []).append(rsid)

            # the rsIDs each split site's resolved calls answer by name, by site
            site_answers: dict[int, set[str]] = {}
            exact_wanted = {token for token in wanted if not _is_rsid_token(token)}

            def take(variant: Variant, *, answered: frozenset[str] = frozenset()) -> None:
                if variant.split_site is not None:
                    site_answers.setdefault(id(variant.split_site), set()).update(
                        _own_ids(variant)
                    )
                if exact_wanted:
                    exact_tokens = (
                        (variant.rsid, *variant.source_id_tokens)
                        if variant.rsid
                        else variant.source_id_tokens
                    )
                    for tok in dict.fromkeys(exact_tokens):
                        if tok in exact_wanted:
                            call = variant if tok == variant.rsid else replace(variant, rsid=tok)
                            streamed.setdefault(tok, []).append(call)
                if variant.naming_conflict and _reports_genotype(variant):
                    # the whole-call identity conflict: the chain names its
                    # ALT nothing, so it answers no rsID (ADR-0054, ADR-0063);
                    # only a no-call answers its own rejected ID, with -/-
                    return
                # A full split-site call whose ALTs two rsIDs name is the
                # person's genotype under each of them.
                for view in rsid_views(variant):
                    view_id = _canonical_extract_id(view.rsid)
                    if view_id in wanted and view_id != _canonical_extract_id(variant.rsid):
                        call = view if view_id == view.rsid else replace(view, rsid=view_id)
                        streamed.setdefault(view_id, []).append(call)
                own = _own_ids(variant)
                if variant.is_half_call and not _carries_alt(variant):
                    # a VCF record that carries no ALT beside a missing allele answers as the
                    # same record called 0/0: never under its own rsID placed only elsewhere; a
                    # chip call answers as its other genotypes do
                    own = [
                        name
                        for name in own
                        if not _placed_elsewhere(variant, placements.get(name, {}))
                    ]
                if any(name in wanted for name in own):
                    for name in own:
                        if name in wanted:
                            call = variant if name == variant.rsid else replace(variant, rsid=name)
                            streamed.setdefault(name, []).append(call)
                    return
                # A call recovery could not name (a no-call, a half call
                # carrying only REF) is still the call at a placement.
                if own or not _unnamed(variant):
                    return
                chrom = normalize_chromosome(variant.chromosome)
                for rsid in [
                    rsid
                    for at in _stands_at(variant)
                    for rsid in placed_at.get((chrom, at), [])
                    if rsid not in answered
                ]:
                    streamed.setdefault(rsid, []).append(replace(variant, rsid=rsid))

            for variant in resolved.variants:
                sequence += 1
                if variant.record_index is None:
                    variant.record_index = sequence
                take(variant)
                rank = _contig_rank(getattr(parser, "contig_order", []))
                skip = resolved.decision.skip_mt
                if not resolved.must_exhaust and all(
                    _settled(r, streamed, parser, placements, rank, skip_mt=skip) for r in wanted
                ):
                    break
            if isinstance(parser, VcfParser):
                # A record a decided site gives no call of its own (a site none
                # of whose records passes, or a sibling beside the kept call;
                # ADR-0062) is still in the file: one that carries no ALT answers
                # its own rsIDs, or a placement it stands at (ADR-0054), except
                # for an rsID one of the site's calls answers, whose call that is.
                for site in parser.split_sites.sites:
                    if site.withheld is not None:
                        continue
                    # the site's calls as resolution named them (a call may be
                    # copied on its way, so never ``site.calls`` themselves)
                    answered = frozenset(site_answers.get(id(site), ()))
                    for variant in _uncalled_records(site):
                        take(replace(variant, split_site=None, build=effective), answered=answered)
            skip_mt = resolved.decision.skip_mt
            _helpers._emit_build_notices(resolved.build_diagnostics())
    finally:
        _helpers._unwire_parser_logging(counter, stderr_handler, snapshot)
        if isinstance(parser, VcfParser):
            parser.watch_extract(frozenset())
            parser.combine_split_sites = False
    rank = _contig_rank(getattr(parser, "contig_order", []))
    # A split site withheld because its records contradict each other is in
    # the file: it is a no-call for the rsIDs its records name or that are
    # placed there, never absent and never a genotype (2.7.1).
    attr = _attribution(placements)
    for site in getattr(parser, "split_site_withheld", []):
        names = set(
            site_names(wanted, site.chromosome, site.position, site.refs, site.rsids, *attr)
        )
        names.update(tok for tok in site.source_id_tokens if tok in wanted)
        for rsid in (name for name in sorted(names) if name in wanted):
            streamed.setdefault(rsid, []).append(_withheld_no_call(rsid, site, effective))
            _note_withheld(rsid, site)
    found: dict[str, Variant] = {}
    for rsid in wanted:
        candidates = [
            v if v.build == effective else replace(v, build=effective)
            for v in _candidates(rsid, streamed, parser, placements)
        ]
        if skip_mt:
            # As the stream: MT records are left out when chrM has the hg19 length.
            candidates = [v for v in candidates if v.chromosome != "MT"]
        if candidates:
            found[rsid] = _choose(rsid, candidates, placements.get(rsid, {}), rank)
    return found


# ``extract`` (2.5.2): each requested rsID's placements on the build, with REF.
_Placed = dict[str, dict[tuple[str, int], str]]


def _attribution(
    placements: _Placed,
) -> tuple[Placements, dict[tuple[str, int], frozenset[str]]]:
    """``extract``'s placements in ``allelix.attribution``'s form, with their index."""
    out: Placements = {
        rsid: frozenset((chrom, pos, ref.upper()) for (chrom, pos), ref in places.items())
        for rsid, places in placements.items()
    }
    return out, placement_index(out)


def _extract_placements(wanted: set[str], data_dir: Path | None, build: str) -> _Placed:
    """Where each requested rsID sits on ``build``, with its REF.

    GRCh38: gnomAD's placements (the indexed path fetches the same), and
    the rsID identity table's GRCh38 placements for every rsID gnomAD does
    not place, or for all of them when gnomAD is not ready (2.5.2).
    GRCh37: the identity table's GRCh37 placements, never GRCh38
    coordinates. Empty without them.

    Where the identity table places an rsID as a single-base change on this
    build, the table decides (ADR-0063): every locus it places the rsID at
    answers, its indel loci included, and a gnomAD locus it does not place
    it at is dropped, so no record there answers under it. An rsID with
    only indel placements is identity unavailable and keeps gnomAD's.
    """
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator

    rsid_wanted = {token for token in wanted if _is_rsid_token(token)}
    if not rsid_wanted:
        return {}
    resolved_dir = resolve_data_dir(data_dir)
    out: _Placed = {}
    if build == BUILD_GRCH38:
        gnomad = configured_source("gnomad", GnomadAnnotator, resolved_dir)
        with gnomad:
            if gnomad.is_ready():
                for rsid, rows in gnomad.bulk_resolve_coordinates(rsid_wanted).items():
                    for chrom, pos, ref, _alt in rows:
                        out.setdefault(rsid, {})[(normalize_chromosome(chrom), pos)] = ref.upper()
    if build not in ("GRCh37", BUILD_GRCH38):
        return out
    identity = configured_source("rsid_identity", RsidIdentityAnnotator, resolved_dir)
    with identity:
        if not identity.is_ready():
            return out
        rows_by_rsid = identity.placements(set(rsid_wanted))
    unplaced = rsid_wanted - out.keys()
    for rsid, identity_rows in rows_by_rsid.items():
        loci: dict[tuple[str, int], str] = {}
        base: set[tuple[str, int]] = set()
        for chrom, pos37, ref37, a37, pos38, ref38, a38 in identity_rows:
            pos, ref, alt = (pos37, ref37, a37) if build == "GRCh37" else (pos38, ref38, a38)
            if not pos:
                continue
            locus = (normalize_chromosome(chrom), pos)
            loci[locus] = ref.upper()
            if len(ref) == len(alt) == 1:
                base.add(locus)
        if rsid in unplaced:
            if loci:
                out.setdefault(rsid, {}).update(loci)
        elif base:
            # the table decides: all its loci answer, gnomAD's elsewhere answers nothing
            out[rsid] = dict(loci)
    return out


def _candidates(
    rsid: str, streamed: dict[str, list[Variant]], parser: GenotypeParser, placements: _Placed
) -> list[Variant]:
    """The streamed calls for ``rsid`` and its reference/rejected-record calls."""
    places = placements.get(rsid, {})
    out = list(streamed.get(rsid, []))
    for named, locus, variant in getattr(parser, "extract_candidates", []):
        if named == rsid and _placed_elsewhere(variant, places):
            continue
        if named == rsid or (locus is not None and locus in places):
            out.append(variant if variant.rsid == rsid else replace(variant, rsid=rsid))
    return out


def _placed_elsewhere(variant: Variant, places: dict[tuple[str, int], str]) -> bool:
    """Whether a reference call's own rsID is placed, but at no locus the call stands at.

    Such a name is answered only with no genotype (a no-call, or a filtered
    record's ``-/-``): ``G/G`` under it would claim that rsID's genotype at a
    locus it is not placed at.
    """
    if not places or not _reports_genotype(variant):
        return False
    return not any((variant.chromosome, at) in places for at in _stands_at(variant))


def _settled(
    rsid: str,
    streamed: dict[str, list[Variant]],
    parser: GenotypeParser,
    placements: _Placed,
    rank: dict[str, int],
    *,
    skip_mt: bool = False,
) -> bool:
    """Whether no later record can change ``rsid``'s choice, in any record order.

    An rsID without placements is settled by its first call. One with
    placements is settled only by a usable call at its best-ranked placement
    (header contig order, then POS): nothing later in the file can rank
    before it, even when the body's contigs are not in header order.

    With ``skip_mt`` the MT records and placements are left out first, as
    the final choice leaves them out: an excluded call cannot settle a
    request, and an rsID placed only on MT is not settled early.
    """
    places = placements.get(rsid, {})
    candidates = _candidates(rsid, streamed, parser, placements)
    if skip_mt:
        candidates = [v for v in candidates if v.chromosome != "MT"]
        if places:
            places = {locus: ref for locus, ref in places.items() if locus[0] != "MT"}
            if not places:
                return False
    if not places:
        return bool(candidates)
    if not rank:
        return False
    best = min(places, key=lambda locus: (rank.get(locus[0], len(rank)), locus[1]))
    # A later call standing at ``best`` ties on position and loses on line.
    return any(
        best[1] in _stands_at(v)
        and normalize_chromosome(v.chromosome) == best[0]
        and not v.is_no_call
        for v in candidates
    )


def _contig_rank(contig_order: list[str]) -> dict[str, int]:
    """Each normalized contig's place in the header's order."""
    rank: dict[str, int] = {}
    for name in contig_order:
        rank.setdefault(normalize_chromosome(name), len(rank))
    return rank


def _known_allele(v: Variant) -> bool:
    """Whether a call names at least one allele: a full call or a half call (C/-).

    ``is_no_call`` is true for a half call too; only a call missing both
    alleles (a full no-call or a rejected record) has none.
    """
    return any(a and a != NO_CALL_MARKER for a in (v.allele1, v.allele2))


def _call_tier(v: Variant) -> int:
    """0 for a full call, 1 for a half call (C/-), 2 for a call with no allele."""
    known = sum(bool(a) and a != NO_CALL_MARKER for a in (v.allele1, v.allele2))
    return 2 - known


def _reference_call(v: Variant) -> bool:
    """Whether a full call is the reference on both copies (``0/0``, G/G)."""
    ref = (v.ref or "").upper()
    return bool(ref) and v.allele1.upper() == ref and v.allele2.upper() == ref


def _choose(
    rsid: str,
    candidates: list[Variant],
    places: dict[tuple[str, int], str],
    rank: dict[str, int],
) -> Variant:
    """The call ``extract`` shows for ``rsid``, noting a split site's half calls.

    Where the call is a half call of a split site whose records agree but
    are not one genotype, every half call of that site for ``rsid`` is shown
    with it, in record order (``A/- + C/-``), never a genotype the records
    do not give.
    """
    chosen = _extract_choice(candidates, places, rank)
    site = chosen.split_site
    halves = _EXTRACT_SITE_HALVES.get()
    if (
        halves is not None
        and site is not None
        and site.outcome is Outcome.HALVES
        and chosen.is_half_call
    ):
        halves[rsid] = sorted(
            (c for c in candidates if c.split_site is site and c.is_half_call),
            key=lambda c: c.record_index if c.record_index is not None else 0,
        )
    return chosen


def _extract_choice(
    candidates: list[Variant], places: dict[tuple[str, int], str], rank: dict[str, int]
) -> Variant:
    """The one call ``extract`` shows for an rsID (ADR-0054).

    1. A call at one of its placements beats one elsewhere; a no-call at a
       placement still beats a usable call elsewhere. A padded record is at
       a placement when it trims to it (ADR-0061).
    2. Among calls at a placement, or at the one position all of an
       unplaced rsID's calls stand at, a full call beats a half call, and a
       half call beats a full no-call or a rejected record: a rejected
       sibling never hides a split site's passing half call, and a half
       call never hides a full call of the same ALT. At one position, and
       before that tier, a call carrying an ALT, full or half, beats a
       call that reports only REF (``0/0``, or a half call ``G/-``) from a
       sibling record of another allele
       (another REF or ALT: ``GA>G`` beside ``GAA>G`` too), at a placement
       or, for an unplaced rsID, at the one position its calls stand at, so
       such a sibling never hides the call analyze reads.
    3. Then file order: the header's contig order, then POS, then line.
       A call at a placement takes that placement's position, so a padded
       call ties with the same call written trimmed (ADR-0061).
       Without a header contig list (array files), line order alone.
    """

    def standing(v: Variant) -> tuple[str, int] | None:
        # A call stands at its POS and, padded, at its trimmed site (ADR-0061);
        # at a placement it ranks by that placement, so a padded call and the
        # same call written trimmed tie and the earlier record wins.
        # Placements and the contig rank use the lookup name (23 is X).
        name = normalize_chromosome(v.chromosome)
        at = [(name, pos) for pos in _stands_at(v) if (name, pos) in places]
        if not at:
            return None
        return min(at, key=lambda locus: (rank.get(locus[0], len(rank)), locus[1]))

    # The mapped loci where a full call carries an ALT, with the alleles (REF
    # and ALT fields) of its records: a reference call from a sibling record
    # of another allele at the same locus (``G>T 0/0`` beside ``G>A 0/1``, or
    # ``GA>G 0/0`` beside ``GAA>G 1/1``, whose ALT fields are the same) does
    # not hide it. Duplicates of one allele keep line order; an unmapped call,
    # or one at another locus, is no sibling.
    def allele(v: Variant) -> tuple[str, str]:
        return ((v.ref or "").upper(), (v.input_alt or "").upper())

    # Calls of an rsID with no placement, all at one position (a split site's
    # records, the rsID their ID columns hold), are ranked by tier there too:
    # a rejected sibling never hides the passing half call, and a reference
    # sibling of another allele never hides the call analyze reads.
    unplaced = {
        (normalize_chromosome(c.chromosome), c.position) for c in candidates if standing(c) is None
    }

    def site(v: Variant) -> tuple[str, int] | None:
        locus = standing(v)
        if locus is None and len(unplaced) == 1:
            return (normalize_chromosome(v.chromosome), v.position)
        return locus

    def carries_alt(v: Variant) -> bool:
        ref = (v.ref or "").upper()
        return any(a and a != NO_CALL_MARKER and a.upper() != ref for a in (v.allele1, v.allele2))

    def reference_only(v: Variant) -> bool:
        # a full or half call whose known alleles are all REF (G/G, G/-)
        ref = (v.ref or "").upper()
        known = [a.upper() for a in (v.allele1, v.allele2) if a and a != NO_CALL_MARKER]
        return bool(ref) and bool(known) and all(a == ref for a in known)

    carrying: dict[tuple[str, int], set[tuple[str, str]]] = {}
    for c in candidates:
        locus = site(c)
        if locus is not None and carries_alt(c):
            carrying.setdefault(locus, set()).add(allele(c))

    def key(v: Variant) -> tuple[bool, bool, int, int, int, int]:
        locus = standing(v)
        mapped = locus is not None
        chrom, pos = (
            locus if locus is not None else (normalize_chromosome(v.chromosome), v.position)
        )
        line = v.record_index if v.record_index is not None else 0
        tier = _call_tier(v) if mapped or len(unplaced) == 1 else 0
        # At one locus (mapped, or the one position of an unplaced rsID's
        # calls), a call carrying an ALT, full or half, before a reference call
        # of a sibling record of another allele, whatever their tiers.
        here = site(v)
        reference = (
            here is not None
            and reference_only(v)
            and bool(carrying.get(here, set()) - {allele(v)})
        )
        if not rank:
            return (not mapped, reference, tier, 0, 0, line)
        return (not mapped, reference, tier, rank.get(chrom, len(rank)), pos, line)

    return min(candidates, key=key)


def _try_tabix_extract(
    file_path: Path,
    wanted: set[str],
    sample: str | None,
    data_dir: Path | None,
    build_override: str | None = None,
) -> dict[str, Variant] | None:
    """Fast-path VCF lookup via pysam tabix. Returns None if not viable.

    Required: ``.vcf.gz`` input, a ``.tbi`` index alongside, pysam
    importable, and gnomAD ready (used to resolve rsID → genomic
    coordinate for the tabix query).

    The function never raises on a check failure — every "not viable"
    path returns None so the caller falls back to sequential scan.
    """
    # Check 1: gzipped VCF with a tabix index alongside.
    if "".join(file_path.suffixes[-2:]).lower() != ".vcf.gz":
        return None
    tbi_path = file_path.with_suffix(file_path.suffix + ".tbi")
    if not tbi_path.exists():
        return None

    # Check 2: pysam importable.
    try:
        import pysam  # pragma: no cover
    except ImportError:
        return None

    # Check 3: the index opens, and its rows can be read. A corrupt or
    # unreadable one is named, and the sequential scan reads the file
    # instead (2.5.2).
    problem = _tabix_index_problem(file_path, tbi_path, pysam)
    if problem is None:
        try:
            return _execute_tabix_extract(
                file_path, wanted, sample, data_dir, pysam, build_override
            )
        except _IndexReadError as exc:
            problem = str(exc)
    console.print(
        f"[yellow]Warning: the index {literal(display_filename(str(tbi_path)))} cannot be used "
        f"({literal(problem)}); reading {literal(display_filename(file_path))} "
        "sequentially.[/yellow]"
    )
    return None


def _tabix_index_problem(
    file_path: Path,
    tbi_path: Path,
    pysam: Any,  # noqa: ANN401 — pysam ships no type stubs
) -> str | None:
    """Why ``tbi_path`` cannot index ``file_path``, or None when it opens."""
    if not os.access(tbi_path, os.R_OK):
        return "it cannot be read"
    quiet = pysam.set_verbosity(0)
    try:
        pysam.TabixFile(str(file_path)).close()
    except (OSError, ValueError) as exc:
        return str(exc) or type(exc).__name__
    finally:
        pysam.set_verbosity(quiet)
    return None


def _execute_tabix_extract(
    file_path: Path,
    wanted: set[str],
    sample: str | None,
    data_dir: Path | None,
    pysam: Any,  # noqa: ANN401 — pysam ships no type stubs
    build_override: str | None = None,
) -> dict[str, Variant] | None:
    """Real tabix execution.

    Separated from ``_try_tabix_extract`` so the pre-flight checks can
    be unit-tested without pysam installed. Returns None on any
    in-execution failure (gnomAD not ready, invalid sample binding,
    etc.) so the caller falls back to sequential scan.

    Rows are fetched at each wanted rsID's GRCh38 placements
    (``_extract_placements``: gnomAD's, then the identity table's for the
    rsIDs gnomAD does not place), so the fast path runs only on a VCF whose build
    is GRCh38: forced with ``--build``, or decided by its contig lengths
    (``_tabix_fast_path_allowed``, ADR-0044). Any other VCF, including one
    labelled ``assembly=GRCh38`` without contig lengths and one whose header
    evidence stops the run, falls back to the sequential scan, which applies
    the full decision. When the lengths decided, the rows at the known-SNP
    positions are fetched and checked against them; a contradiction
    raises ``BuildDecisionError``. The fetched rows then go through the shared
    rsID-less resolution step: a row matches a wanted rsID
    when the file names it or a resolver recovers it at that locus. The
    same rule applies here as in every other command, rather than a
    separate (ref, alt) comparison.
    """
    from allelix.annotators._resolution import resolve_batch
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.annotators.gnomad import GnomadAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.parsers.vcf import VcfParser, _open_vcf, _parse_data_line, _read_header
    from allelix.utils.build_detect import (
        KIND_VCF,
        NO_SEEDS,
        check_late_seeds,
        contig_length_verdict,
        decide_build,
        known_seed_loci,
    )

    with _open_vcf(file_path) as handle:
        header = _read_header(handle)
    try:
        decision = decide_build(
            file_name=display_filename(file_path),
            kind=KIND_VCF,
            override=build_override,
            file_label=header.build,
            default=None,
            lengths=contig_length_verdict(header.contig_lengths),
            seeds=NO_SEEDS,
        )
    except BuildDecisionError:
        return None
    if not _tabix_fast_path_allowed(decision):
        return None
    if not header.samples:
        sample_idx = -1
    elif sample is not None:
        if sample not in header.samples:
            return None
        sample_idx = header.samples.index(sample)
    elif len(header.samples) > 1:
        return None
    else:
        sample_idx = 0

    resolved_data_dir = resolve_data_dir(data_dir)
    clinvar = configured_source("clinvar", ClinVarAnnotator, resolved_data_dir)
    gnomad = configured_source("gnomad", GnomadAnnotator, resolved_data_dir)
    identity = configured_source("rsid_identity", RsidIdentityAnnotator, resolved_data_dir)
    found: dict[str, Variant] = {}
    try:
        if not gnomad.is_ready():
            return None
        placements = _extract_placements(wanted, resolved_data_dir, BUILD_GRCH38)
        tabix_file = pysam.TabixFile(str(file_path))
        try:
            aliases = _tabix_contig_aliases(tabix_file)
            row_cache: dict[tuple[str, int], list[Variant]] = {}
            seed_rows: list[Variant] = []
            for chrom, pos in known_seed_loci():
                seed_rows.extend(
                    _fetch_rows(
                        tabix_file,
                        chrom,
                        pos,
                        sample_idx,
                        _parse_data_line,
                        contig_aliases=aliases,
                        row_cache=row_cache,
                    )
                )
            late = detect_build(seed_rows)
            check_late_seeds(decision, late, display_filename(file_path))
            rank = _contig_rank(list(header.contig_lengths))
            raw_cache: dict[tuple[str, int], list[str]] = {}
            for rsid, places in placements.items():
                # Every placement is fetched; the choice is the sequential
                # path's (``_extract_choice``), never gnomAD's row order.
                candidates: list[Variant] = []
                for (chrom, pos), ref in places.items():
                    candidates.extend(
                        _indexed_candidates(
                            tabix_file,
                            rsid,
                            chrom,
                            pos,
                            ref,
                            sample_idx,
                            lambda batch: resolve_batch(
                                batch, clinvar=clinvar, gnomad=gnomad, identity=identity
                            ),
                            aliases,
                            raw_cache,
                            source_v1=header.source_id_v1 is True,
                        )
                    )
                if candidates:
                    found[rsid] = _choose(rsid, candidates, places, rank)
        finally:
            tabix_file.close()
    finally:
        for source in (clinvar, gnomad, identity):
            source.close()
    pending = wanted - found.keys()
    if pending:
        # One pass for every unresolved request, including mapped fetch misses.
        # The pending set excludes indexed no-calls and all other accepted hits.
        found.update(
            _sequential_extract(
                VcfParser(sample=sample),
                file_path,
                pending,
                resolved_data_dir,
                build_override,
            )
        )
    else:
        _helpers._emit_build_notices(BuildDiagnostics.from_decision(decision, late))
    return found


def _tabix_fast_path_allowed(decision: BuildDecision) -> bool:
    """Whether the indexed extract may fetch rows at GRCh38 coordinates.

    Only for a GRCh38 build that came from ``--build`` or from the VCF's
    contig lengths. The fast path reads no records before fetching, so a
    build that rests on the ``assembly=`` label alone (or on seeds, which
    it never collects) is not enough: such a file goes through the
    sequential scan, which applies the full decision (ADR-0044). So does a
    file whose chrM has the hg19 length: the scan drops its MT records and
    reports them with the chrM note.
    """
    return (
        decision.build == BUILD_GRCH38
        and decision.source in (SOURCE_OVERRIDE, SOURCE_CONTIG_LENGTHS)
        and not decision.skip_mt
    )


class _IndexReadError(Exception):
    """Reading rows through the index failed: the index cannot be used (2.5.2)."""


def _read_index_rows(rows: Any) -> list[str]:  # noqa: ANN401 — pysam iterator, no type stubs
    """The rows of one fetch; a failure while reading them is the index's.

    Creating the iterator fails for a region the index does not hold, which
    is skipped; reading fails when the index points at unreadable data.
    """
    try:
        return list(rows)
    except (ValueError, OSError) as exc:
        raise _IndexReadError(str(exc) or type(exc).__name__) from exc


def _indexed_candidates(
    tabix_file: Any,  # noqa: ANN401 — pysam.TabixFile, no type stubs
    rsid: str,
    chrom: str,
    pos: int,
    ref: str,
    sample_idx: int,
    resolve: Callable[[list[Variant]], object],
    contig_aliases: dict[str, tuple[str, ...]],
    raw_cache: dict[tuple[str, int], list[str]] | None = None,
    *,
    source_v1: bool = False,
) -> list[Variant]:
    """``rsid``'s calls from the records an index returns at one placement.

    The same calls as the sequential path (2.5.2): a record's call when it
    starts there and, after rsID resolution, is ``rsid``; otherwise its
    reference or rejected-record call (``extract_reference_candidates``),
    including a gVCF block covering the position; or a call that resolution
    left without an rsID (a no-call, a REF-only half call). Each call keeps its order
    among the fetched records as ``record_index``. ``raw_cache`` keeps each
    interval's rows for the extraction, so an interval is fetched once. A record
    an earlier pass rewrote takes its input IDs from ``ALLELIX_SOURCE_ID``, read
    as the sequential parser reads it (``source_v1``: the header declares it v1).
    """
    from allelix.parsers.vcf import (
        VcfQualityStats,
        _locus_of,
        _parse_record,
        extract_reference_candidates,
        split_site_calls,
        split_site_component,
    )

    stats = VcfQualityStats()
    streamed: list[Variant] = []
    out: list[Variant] = []
    loci = {chrom: [(pos, ref)]}
    # This placement, as analyze attributes a withheld site (ADR-0062, 2.8).
    placed = _attribution({rsid: {(chrom, pos): ref}})
    lines = raw_cache.get((chrom, pos)) if raw_cache is not None else None
    if lines is None:
        lines = []
        for name in contig_aliases.get(chrom, ()):
            try:
                rows = tabix_file.fetch(name, pos - 1, pos)
            except (ValueError, OSError):
                continue
            lines.extend(_read_index_rows(rows))
        if raw_cache is not None:
            raw_cache[(chrom, pos)] = lines

    # the lines of the records a site gives no call of its own (``end_site``)
    uncalled: set[int] = set()

    def take(variant: Variant, order: int) -> None:
        if pos in _stands_at(variant):
            variant = replace(variant, build=BUILD_GRCH38)
            variant.record_index = order
            streamed.append(variant)

    # One site's single-base records are read together, as the analysis
    # reads them (ADR-0062, 2.7.1): consecutive records at one CHROM and POS.
    site: list[tuple[Variant | None, int, list[str]]] = []

    def end_site() -> None:
        withheld: list[SplitSiteWithheld] = []
        calls = split_site_calls(site, sample_idx, stats, withheld)
        for call in calls:
            take(call, call.record_index if call.record_index is not None else 0)
        if not withheld:
            # a record the site gives no call of its own, carrying no ALT, is
            # still in the file (ADR-0054)
            given = {c.record_index for c in calls}
            for variant, order, _cols in site:
                if variant is not None and order not in given and not _carries_alt(variant):
                    uncalled.add(order)
                    take(replace(variant, split_site=None), order)
        for held in withheld:
            if rsid in held.source_id_tokens or rsid in site_names(
                {rsid}, held.chromosome, held.position, held.refs, held.rsids, *placed
            ):
                out.append(_withheld_no_call(rsid, held, BUILD_GRCH38))
                _note_withheld(rsid, held)
        site.clear()

    for order, line in enumerate(lines, start=1):
        cols = line.split("\t")
        if len(cols) >= 8 and source_id.FIELD in cols[7]:
            # the input IDs, never the display ID, as ``VcfParser.parse`` reads them
            _present, source = source_id.read(cols[7], source_v1)
            if source is not None:
                cols[2] = source
                line = "\t".join(cols)
        if site and (len(cols) < 8 or (site[0][2][0], site[0][2][1]) != (cols[0], cols[1])):
            end_site()
        variant, state = _parse_record(cols, line, sample_idx, stats, want_state=True)
        if variant is None and state is not None:
            for named, locus, call in extract_reference_candidates(
                cols,
                state,
                order,
                rsids=frozenset({rsid}),
                loci=loci,
                sample_idx=sample_idx,
            ):
                if named == rsid and _placed_elsewhere(call, {(chrom, pos): ""}):
                    continue
                if named == rsid or locus == (chrom, pos):
                    out.append(replace(call, rsid=rsid, build=BUILD_GRCH38))
        if split_site_component(cols, sample_idx):
            if variant is not None:
                variant.record_index = order
            site.append((variant, order, cols))
        elif variant is not None:
            take(variant, order)
    if site:
        end_site()
    # every record fetched at a call's position, as the sequential parser gives
    # them (``VcfParser.parse``), for the naming chain
    at_locus: dict[tuple[str, int], list[tuple[int, str, str, str]]] = {}
    for order, line in enumerate(lines, start=1):
        cols = line.split("\t")
        if len(cols) < 8:
            continue
        if source_id.FIELD in cols[7]:
            _present, source = source_id.read(cols[7], source_v1)
            if source is not None:
                cols[2] = source
        locus = _locus_of(cols, {})
        if locus is not None:
            at_locus.setdefault(locus, []).append((order, cols[3], cols[4], cols[2]))
    for v in streamed:
        rows = at_locus.get((v.chromosome, v.position))
        if rows is not None and len(rows) > 1:
            v.locus_records = tuple(r for r in rows if r[0] != v.record_index or v.split_site)
    resolve(streamed)
    # the whole-call identity conflict answers no rsID (ADR-0054, ADR-0063);
    # only a no-call answers its own rejected ID, with -/-
    streamed = [v for v in streamed if not (v.naming_conflict and _reports_genotype(v))]
    streamed.extend(view for v in list(streamed) for view in rsid_views(v) if view.rsid != v.rsid)
    # a call that answers the rsID by name is its answer here: a record a site
    # gives no call of its own answers the placement only where none does
    by_name = any(rsid in _own_ids(v) for v in streamed if v.record_index not in uncalled)
    for v in streamed:
        own = _own_ids(v)
        if rsid in own:
            out.append(v if v.rsid == rsid else replace(v, rsid=rsid))
        elif not own and _unnamed(v) and not (by_name and v.record_index in uncalled):
            # A call recovery could not name is the call at this placement too.
            out.append(replace(v, rsid=rsid))
    return out


# Why a requested rsID's call is a no-call where the table does not say
# (2.7.1: a split site whose records contradict each other). Set by
# ``extract`` for its run, so no reader's signature carries it.
# Keyed by rsID, then by the withheld site's locus, so the note is printed
# only when the call shown is the no-call at that site.
_EXTRACT_NOTES: ContextVar[dict[str, set[tuple[str, int]]] | None] = ContextVar(
    "_EXTRACT_NOTES", default=None
)
# The half calls of an agreeing split site shown together for an rsID,
# set by ``extract`` for its run as the notes are.
_EXTRACT_SITE_HALVES: ContextVar[dict[str, list[Variant]] | None] = ContextVar(
    "_EXTRACT_SITE_HALVES", default=None
)

SPLIT_SITE_HALVES_NOTE = (
    "written over several VCF records that are not one genotype; each allele is "
    "assessed alone (analyze gives each to the sources that read one allele)."
)


def _note_withheld(rsid: str, site: SplitSiteWithheld) -> None:
    notes = _EXTRACT_NOTES.get()
    if notes is not None:
        notes.setdefault(rsid, set()).add((normalize_chromosome(site.chromosome), site.position))


WITHHELD_SPLIT_SITE_NOTE = (
    "its records at this position contradict each other, so no genotype is given "
    "there (analyze withholds the site too)."
)


def _withheld_no_call(rsid: str, site: SplitSiteWithheld, build: str) -> Variant:
    """A no-call for ``rsid`` on ``build`` at a split site whose records contradict."""
    return Variant(
        rsid=rsid,
        build=build,
        chromosome=site.chromosome,
        position=site.position,
        allele1=NO_CALL_MARKER,
        allele2=NO_CALL_MARKER,
        ref=site.ref or None,
        ref_from_input=True,
    )


def _stands_at(variant: Variant) -> set[int]:
    """The positions a VCF call's record stands at (``record_positions``, ADR-0061)."""
    from allelix.parsers.vcf import record_positions

    if variant.ref is None or not variant.ref_from_input:
        return {variant.position}
    return set(record_positions(variant.position, variant.ref, variant.input_alt))


def _carries_alt(variant: Variant) -> bool:
    """Whether a call carries an allele other than REF (not a no-call, not REF only)."""
    called = {a.upper() for a in (variant.allele1, variant.allele2) if a and a != NO_CALL_MARKER}
    return bool(called - {(variant.ref or "").upper()})


def _reports_genotype(variant: Variant) -> bool:
    """Whether a call shows an allele (a reference call too), not a no-call.

    A written rsID the identity table places elsewhere is answered only by a
    call that shows no genotype under it: a reference call's ``G/G`` would
    claim that rsID's genotype at a locus the table does not place it at.
    """
    return any(a and a != NO_CALL_MARKER for a in (variant.allele1, variant.allele2))


def _uncalled_records(site: SplitSite) -> list[Variant]:
    """A decided site's records that no call of the site stands for and that carry no ALT."""
    given = {c.record_index for c in site.calls}
    return [
        r.variant
        for r in site.records
        if r.variant is not None and r.index not in given and not _carries_alt(r.variant)
    ]


def _own_ids(variant: Variant) -> list[str]:
    """The rsIDs a call answers by its own ID column (ADR-0054).

    Its canonical rsID, and, where it carries no ALT, every rsID its ID column
    lists: a listed rsID is the record's ID too. Genuine ``rs<digits>`` tokens
    are canonicalized to lowercase so uppercase array rows match lowercase
    requests.
    """
    canon = _canonical_extract_id(variant.rsid)
    own = [canon] if _is_rsid_token(canon) else []
    if not _carries_alt(variant):
        for listed in variant.listed_rsids:
            listed_canon = _canonical_extract_id(listed)
            if listed_canon not in own:
                own.append(listed_canon)
    return own


def _unnamed(variant: Variant) -> bool:
    """Whether resolution could not name a call because it carries no ALT.

    A no-call, or a half call whose one allele is REF, at a placement is that
    rsID's call. A call carrying an ALT is named by resolution when it is the
    rsID's variant; left without an rsID, it is another variant, not this one.
    """
    if _is_rsid_token(_canonical_extract_id(variant.rsid)):
        return False
    called = {a.upper() for a in (variant.allele1, variant.allele2) if a and a != NO_CALL_MARKER}
    return not called or (variant.ref is not None and called == {variant.ref.upper()})


def _fetch_resolved(
    tabix_file: Any,  # noqa: ANN401 — pysam.TabixFile, no type stubs
    chrom: str,
    pos: int,
    rsid: str,
    sample_idx: int,
    resolve: Callable[[list[Variant]], object],
    *,
    parse_row: Callable[[str, int], Variant | None],
    build: str,
    contig_aliases: dict[str, tuple[str, ...]] | None = None,
    row_cache: dict[tuple[str, int], list[Variant]] | None = None,
) -> Variant | None:
    """The row at ``chrom:pos`` that is ``rsid`` after resolution, or None.

    Contig aliases come from the index in its own order, using existing
    chromosome normalization. Fetched rows take ``build`` (the
    coordinates' build) before resolution.
    """
    variants = [
        replace(v, build=build)
        for v in _fetch_rows(
            tabix_file,
            chrom,
            pos,
            sample_idx,
            parse_row,
            contig_aliases=contig_aliases,
            row_cache=row_cache,
        )
    ]
    resolve(variants)
    for variant in variants:
        if variant.rsid == rsid:
            return variant
    return None


def _tabix_contig_aliases(tabix_file: Any) -> dict[str, tuple[str, ...]]:  # noqa: ANN401
    """Index-order spellings grouped by the existing chromosome normalization."""
    names: dict[str, list[str]] = {}
    for name in dict.fromkeys(tabix_file.contigs):
        names.setdefault(normalize_chromosome(name), []).append(name)
    return {chrom: tuple(actual) for chrom, actual in names.items()}


def _fetch_rows(
    tabix_file: Any,  # noqa: ANN401 — pysam.TabixFile, no type stubs
    chrom: str,
    pos: int,
    sample_idx: int,
    parse_row: Callable[[str, int], Variant | None],
    *,
    contig_aliases: dict[str, tuple[str, ...]] | None = None,
    row_cache: dict[tuple[str, int], list[Variant]] | None = None,
) -> list[Variant]:
    """Parsed rows at an exact position, using actual index contigs in file order.

    The optional cache belongs to one extraction and one sample binding.
    """
    canonical = normalize_chromosome(chrom)
    key = (canonical, pos)
    if row_cache is not None and key in row_cache:
        return row_cache[key]
    if contig_aliases is None:
        contig_aliases = _tabix_contig_aliases(tabix_file)
    found: list[Variant] = []
    for chrom_candidate in contig_aliases.get(canonical, ()):
        try:
            fetched = tabix_file.fetch(chrom_candidate, pos - 1, pos)
        except (ValueError, OSError):
            continue
        rows = _read_index_rows(fetched)
        found.extend(
            v
            for v in (parse_row(row, sample_idx) for row in rows)
            if v is not None and v.position == pos
        )
    if row_cache is not None:
        row_cache[key] = found
    return found


def _maybe_print_vcf_index_hint(file_path: Path) -> None:
    """One-line stderr hint when a VCF fell back to sequential scan.

    Only printed when:
      - input file is gzipped VCF (likely a large clinical export)
      - pysam is NOT importable (so installing the extras is actionable)

    Skips arrays, .vcf (often small test files), and the case where
    pysam IS importable (the user already has the dep — index missing
    or gnomAD absent is on them).
    """
    if "".join(file_path.suffixes[-2:]).lower() != ".vcf.gz":
        return
    try:
        import pysam  # noqa: F401
    except ImportError:
        console.print(
            "[dim]Tip: pip install allelix\\[vcf-index] for fast indexed "
            "extraction on large VCFs.[/dim]",
            highlight=False,
        )


def _shown_genotype(variant: Variant) -> str:
    """The genotype cell extract shows for ``variant``.

    A real ALT beside a spanning deletion's ``*`` shows ``<ALT>/del``
    (ADR-0076), in either ALT order and whichever GT slot holds it, phased or
    not. A file-declared haploid call shows its single allele (``G``, not
    ``G/G``).
    """
    from allelix.models import DELETION_ALLELE_DISPLAY

    if variant.haploid and not variant.is_no_call:
        return variant.allele1
    if variant.star_half and variant.is_half_call:
        return f"{variant.carried_pair[0]}/{DELETION_ALLELE_DISPLAY}"
    return variant.genotype


def _render_extract_table(file_path: Path, wanted: set[str], found: dict[str, Variant]) -> None:
    """Render the extract result as a Rich table.

    An rsID shown with a split site's half calls gets one row whose
    genotype lists them in record order: ``A/- + C/-``.
    """
    halves = _EXTRACT_SITE_HALVES.get() or {}
    table = Table(title=f"Genotypes from {literal(display_filename(file_path))}")
    table.add_column("rsID", style="cyan", no_wrap=True)
    table.add_column("Chr", no_wrap=True)
    table.add_column("Position", justify="right", no_wrap=True)
    table.add_column("Genotype", style="yellow", overflow="fold")
    table.add_column("Het?", justify="center", no_wrap=True)
    table.add_column("No-call?", justify="center", no_wrap=True)
    for rsid in sorted(wanted):
        variant = found.get(rsid)
        if variant is None:
            table.add_row(literal(rsid), "—", "—", "[red]not in file[/red]", "—", "—")
            continue
        shown = halves.get(rsid)
        genotype = (
            " + ".join(_shown_genotype(v) for v in shown) if shown else _shown_genotype(variant)
        )
        table.add_row(
            literal(variant.rsid),
            literal(variant.chromosome),
            f"{variant.position:,}",
            literal(genotype),
            "yes" if variant.is_heterozygous else "no",
            "[red]yes[/red]" if variant.is_no_call else "no",
        )
    console.print(table)


@main.command()
@click.argument("file1", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.argument("file2", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option(
    "--format1", "fmt1", default=None, help="Force the reader for file 1, at your own risk."
)
@click.option(
    "--format2", "fmt2", default=None, help="Force the reader for file 2, at your own risk."
)
@click.option("--sample1", default=None, help="VCF sample column for file 1 (multi-sample VCFs).")
@click.option("--sample2", default=None, help="VCF sample column for file 2 (multi-sample VCFs).")
@click.option(
    "--build1",
    type=click.Choice(["grch37", "grch38", "grch36", "auto"], case_sensitive=False),
    default="auto",
    help=(
        "Genome build of file 1: grch37, grch38 or grch36 ('auto' decides from "
        "the file's evidence)."
    ),
)
@click.option(
    "--build2",
    type=click.Choice(["grch37", "grch38", "grch36", "auto"], case_sensitive=False),
    default="auto",
    help=(
        "Genome build of file 2: grch37, grch38 or grch36 ('auto' decides from "
        "the file's evidence)."
    ),
)
def compare(
    file1: Path,
    file2: Path,
    fmt1: str | None,
    fmt2: str | None,
    sample1: str | None,
    sample2: str | None,
    build1: str,
    build2: str,
) -> None:
    """Compare two genotype files — coverage overlap and concordance.

    Reports shared records and their genotype agreement. A VCF record is
    matched by its rsID and trimmed REF/ALT or, unnamed, by its trimmed
    position and alleles in two files of the same known build; a gVCF's
    <NON_REF> ALT is not part of a record's identity. A chip call
    is matched by rsID; against a VCF, with the one record under that rsID
    whose alleles explain it, and calls that none or several explain are
    counted as not compared. Also shows file-specific records, strand-flip
    matches (complementary alleles on opposite strands), discordant calls
    and strand-ambiguous positions. Coverage separates
    parsed named/unnamed counts, eligible unique keys and omitted records.

    Each file's build is decided before its records are read, and the
    records are read through that decision: mitochondrial calls it leaves
    out (an hg19-length chrM, or a UCSC-named mitochondrion on GRCh37) are
    compared nowhere and counted in the file's notice (ADR-0044).
    """
    from allelix.compare import (
        NO_EXPLAINING_RECORD,
        SEVERAL_EXPLAINING_RECORDS,
        compare_variants,
    )
    from allelix.reports._pipeline import StreamBuild, decide_file_build, with_effective_build

    parser1 = _helpers._resolve_parser(file1, fmt1, sample=sample1, sample_option="--sample1")
    parser2 = _helpers._resolve_parser(file2, fmt2, sample=sample2, sample_option="--sample2")
    _helpers.note_imputed_input(parser1, file1, which=f"File 1 ({display_filename(file1)})")
    _helpers.note_imputed_input(parser2, file2, which=f"File 2 ({display_filename(file2)})")

    # The same decision as every other command (ADR-0044), made before the
    # records are read: it sets the parser's mitochondrial handling, and
    # the records are read through it, so a call the decision leaves out
    # (MT under an hg19 chrM, a UCSC-named mitochondrion on GRCh37) is in
    # no key, count or concordance. A file that must stop stops here rather
    # than taking a tentative winner.
    decided: list[str] = []
    calls: list[list[Variant]] = []
    for number, flag, parser, path, choice in (
        (1, "--build1", parser1, file1, build1),
        (2, "--build2", parser2, file2, build2),
    ):
        read = [0]

        def _counted(records: Iterator[Variant], read: list[int] = read) -> Iterator[Variant]:
            for variant in records:
                read[0] += 1
                yield variant

        try:
            decision = decide_file_build(
                parser,
                path,
                parser.get_metadata(path),
                override=_helpers._normalize_cli_build(choice),
            )
            record = StreamBuild(decision, parser=parser)
            variants = list(
                with_effective_build(
                    _counted(parser.parse(path)),
                    decision=decision,
                    file_name=display_filename(path),
                    record=record,
                )
            )
        except UnusableInputError as exc:
            raise click.ClickException(str(exc)) from exc
        except BuildDecisionError as exc:
            hint = f" For compare, give the build of this file with {flag}."
            raise click.ClickException(f"{exc}{hint if exc.suggest_override else ''}") from exc
        # A structural-only VCF or a file with no genotype records gets its own
        # error whatever decided the build; the records the decision left out
        # still count as read, including the UCSC-named mitochondrion the
        # parser itself drops on GRCh37 (as in ``_stop_as_click``).
        _helpers._reject_unusable(parser, path, read[0] + record.ucsc_mito_dropped)
        _helpers._emit_build_notices(
            record.diagnostics(), heading=f"File {number} ({display_filename(path)})"
        )
        decided.append(decision.build)
        calls.append(variants)
    variants1, variants2 = calls

    result = compare_variants(variants1, variants2, build1=decided[0], build2=decided[1])

    if result.build1 != result.build2:
        console.print(
            f"[yellow]Warning: builds differ ({result.build1} vs {result.build2}). "
            "Unnamed records are omitted from comparison.[/yellow]"
        )

    table = Table(title="Coverage Summary")
    table.add_column("Metric", style="bold")
    table.add_column("Value", justify="right")
    table.add_row(
        "File 1", f"{literal(display_filename(file1))} ({result.file1_total:,} eligible variants)"
    )
    table.add_row(
        "File 2", f"{literal(display_filename(file2))} ({result.file2_total:,} eligible variants)"
    )
    for number in (1, 2):
        table.add_row(
            f"Input named / unnamed (file {number})",
            f"{getattr(result, f'file{number}_input_named'):,} / "
            f"{getattr(result, f'file{number}_input_unnamed'):,}",
        )
        table.add_row(
            f"Eligible named / unnamed (file {number})",
            f"{getattr(result, f'file{number}_named'):,} / "
            f"{getattr(result, f'file{number}_unnamed'):,}",
        )
        table.add_row(
            f"Omitted unnamed records (file {number})",
            f"{getattr(result, f'file{number}_unnamed_omitted'):,}",
        )
    table.add_row("Build (file 1)", result.build1)
    table.add_row("Build (file 2)", result.build2)
    table.add_row("Shared named identifiers", f"{result.shared_named:,}")
    table.add_row("Unnamed variants compared by position", f"{result.shared_unnamed:,}")
    table.add_row("Shared eligible variants", f"{result.shared:,}")
    table.add_row("File 1 only", f"{result.file1_only:,}")
    table.add_row("File 2 only", f"{result.file2_only:,}")
    console.print(table)
    # A chip call is compared with the one record under its rsID whose
    # alleles explain it (ADR-0054); the others are counted here.
    for reason, text in (
        (NO_EXPLAINING_RECORD, "no explaining record under the same rsID in the other file"),
        (
            SEVERAL_EXPLAINING_RECORDS,
            "more than one record under the same rsID in the other file explains the genotype",
        ),
    ):
        count = result.chip_not_compared.get(reason, 0)
        if count:
            console.print(f"[yellow]{count:,} chip call(s) not compared: {text}.[/yellow]")

    conc_table = Table(title="Genotype Concordance")
    conc_table.add_column("Category", style="bold")
    conc_table.add_column("Count", justify="right")
    conc_table.add_column("%", justify="right")
    for label, count in [
        ("Concordant", result.concordant),
        ("Strand-flip match", result.strand_flip_match),
        ("Discordant", result.discordant),
        ("Strand-ambiguous", result.strand_ambiguous),
        ("No-call (either file)", result.no_call),
    ]:
        pct = _helpers._percent(count, result.shared) if result.shared else "—"
        conc_table.add_row(label, f"{count:,}", pct)
    console.print(conc_table)

    if result.chromosome_counts:
        chrom_table = Table(title="Per-Chromosome Breakdown")
        chrom_table.add_column("Chr", style="cyan", no_wrap=True)
        chrom_table.add_column("Concordant", justify="right")
        chrom_table.add_column("Flip", justify="right")
        chrom_table.add_column("Discordant", justify="right")
        chrom_table.add_column("Ambiguous", justify="right")
        chrom_table.add_column("No-call", justify="right")
        for chrom in sorted(result.chromosome_counts, key=_helpers._chrom_sort_key):
            c = result.chromosome_counts[chrom]
            chrom_table.add_row(
                literal(chrom),
                str(c.get("concordant", 0)),
                str(c.get("strand_flip_match", 0)),
                str(c.get("discordant", 0)),
                str(c.get("strand_ambiguous", 0)),
                str(c.get("no_call", 0)),
            )
        console.print(chrom_table)


# One shared empty ``naming_kept`` for every exported row: the export reads none,
# and a dict per row is most of what a row holds beyond 2.7.1's.
_NOTHING_KEPT: dict[int, str] = {}


class _PlinkNames:
    """Each record's PLINK ID as the analysis names its ALTs, taken from a stream as it is read.

    The stream is read with the split sites decided (ADR-0062), so a
    record's ALTs are named with every other record at its position. A
    decided site (``sites``, kept by the parser before its calls are given)
    gives its calls, which only name its records, then each record's own
    per-record copy, which is the record's row. Any other call is its own
    row, named by its own naming. Each row keeps only what the export reads.
    """

    def __init__(self, sites: list[SplitSite]) -> None:
        self.sites = sites
        self.seen = 0
        self.decided: set[int] = set()
        self.at_sites: set[int] = set()
        # names and conflicts from a site's calls, until its records' rows are read
        self.pending: dict[int, dict[str, str]] = {}
        self.conflict: set[int] = set()
        # names the identity table places on another ALT of the site that still name their ALT
        # (ClinVar's own rsID, ADR-0063's amendment), by record, and the rows they name: such a
        # row codes its record's own alleles, never the other ALT's pair for that rsID
        self.beside: dict[int, set[str]] = {}
        self.own_alleles: set[RecordKey] = set()

    def row(self, v: Variant) -> Variant | None:
        """``v`` named as its row, or None for a site's call."""
        while self.seen < len(self.sites):
            site = self.sites[self.seen]
            self.decided.add(id(site))
            self.at_sites.update(r.index for r in site.records)
            self.seen += 1
        if v.split_site is not None and id(v.split_site) in self.decided:
            for (record, alt), named in (v.naming or {}).items():
                self.pending.setdefault(record, {})[alt] = _row_name(named)
                if named.rsid and named.rsid in named.rejected:
                    self.beside.setdefault(record, set()).add(named.rsid)
            if v.naming_conflict:
                # a half call is its own record's conflict; a joined call, every record's
                if v.split_site.outcome is Outcome.HALVES:
                    if v.record_index is not None:
                        self.conflict.add(v.record_index)
                else:
                    self.conflict.update(record for record, _alt in v.naming or {})
            return None
        own_beside = {
            named.rsid
            for (record, _alt), named in (v.naming or {}).items()
            if record == v.record_index and named.rsid and named.rsid in named.rejected
        }
        if v.record_index in self.at_sites:
            # a decided site's record's own copy, named by the site's calls; a site
            # that gives no call (withheld) names its records by their own naming
            names = self.pending.pop(v.record_index, None)
            if names is None:
                names = _own_row_names(v)
            conflict = v.record_index in self.conflict
            self.conflict.discard(v.record_index)
            own_beside |= self.beside.pop(v.record_index, set())
        else:
            names = _own_row_names(v)
            conflict = bool(v.naming_conflict)
        if names is not None:
            v.rsid = _plink_name(v, names, conflict)
        if v.rsid and v.rsid in own_beside:
            from allelix.exporters.plink import plink_record_key

            self.own_alleles.add(plink_record_key(v))
        v.naming = None
        v.alt_names = None
        v.naming_kept = _NOTHING_KEPT
        return v


def _own_row_names(v: Variant) -> dict[str, str] | None:
    """Each ALT's row name from ``v``'s own record's naming, or None without one.

    The naming holds every record read at the position; this row is its own
    record's (or a joined call's records'), so a sibling's name for the same
    ALT (GA>G beside GAA>G) is not it.
    """
    if not v.naming:
        return None
    own = {record for _allele, record in v.allele_records or ()}
    if not own and v.record_index is not None:
        own = {v.record_index}
    return {alt: _row_name(named) for (record, alt), named in v.naming.items() if record in own}


def _row_name(named: Named) -> str:
    """An ALT's name as a PLINK row may carry it.

    A position-found name the identity table places at another locus
    (ClinVar's own row label, ADR-0063) is dropped, never written. ClinVar's
    own rsID that the table places only on another ALT of the site still
    names its ALT, on the .bim row too.
    """
    return "" if named.rsid in (named.clinvar_rejected & named.foreign) else named.rsid


def _plink_name(v: Variant, names: dict[str, str], conflict: bool) -> str:
    """A record's PLINK ID: its called ALT's name; a two-ALT call's one name, or none.

    A merged call of two ALTs two rsIDs name is one row that cannot carry
    both: it gets the generated ID (2.7.1 kept the record's written rsID).
    """
    if conflict:
        return ""
    carried = {a.upper() for a in (v.allele1, v.allele2)} - {NO_CALL_MARKER, (v.ref or "").upper()}
    found = {names[a] for a in carried if a in names}
    if len(found) == 1 and set(carried) <= set(names):
        return found.pop()
    return ""


@main.group()
def export() -> None:
    """Export parsed genotype data to other formats."""


@export.command("plink")
@_FILE_ARG
@click.option(
    "--output-prefix",
    "-o",
    type=click.Path(path_type=Path),
    default=None,
    help=(
        "Base path for .bed/.bim/.fam (default: input stem, refused if any of the "
        "three exists). Refuses input aliases; stages all three before atomic "
        "publication per file."
    ),
)
@_FORMAT_OPT
@_BUILD_OPT_POSITIONS
@_DATA_DIR_OPT
@_SAMPLE_OPT
def export_plink_cmd(
    file_path: Path,
    output_prefix: Path | None,
    fmt: str | None,
    build: str,
    data_dir: Path | None,
    sample: str | None,
) -> None:
    """Convert to PLINK1 binary format (.bed/.bim/.fam).

    Produces a single-sample, SNP-major .bed file suitable for downstream
    tools (plink2 PCA, ADMIXTURE, PRSice). REF/ALT for allele coding come
    from the export's own build, chosen for each record at its own position:
    the rsID identity table on GRCh37, gnomAD on GRCh38; a source switched
    off in the config is not used (ADR-0067). On GRCh37, a site
    the identity table has no pair for uses gnomAD's pair when it is not
    A/T or C/G and the call fits it as written. A site without a known pair
    falls back to monomorphic (A2=0) for homozygous calls; a
    two-ALT call whose alleles are both the site's keeps its observed pair.
    At a pair that is not A/T or C/G, a chip call is coded by the one strand
    reading that fits it, as written or by its complement (counted), and a
    VCF call, already on the forward strand, only as written; a call that
    fits no reading is exported as missing and counted. At an A/T or C/G
    pair a call that fits as written keeps the fallback coding and any other
    is exported as missing. A variant without an rsID gets the ID
    chr:pos:ref:alt.
    """
    from allelix.exporters.plink import (
        EmptyPlinkSetError,
        check_plink_destinations,
        coded_against,
        default_plink_prefix,
        export_plink,
        plink_chromosome,
        plink_paths,
        plink_record_key,
        plink_writable,
        resolve_ref_alt_via_gnomad_grch37,
        resolve_ref_alt_via_gnomad_records,
        resolve_ref_alt_via_identity,
    )
    from allelix.parsers.vcf import VcfParser

    parser = _helpers._resolve_parser(file_path, fmt, sample=sample)
    # PLINK files carry no provenance, so an imputed input is said here.
    _helpers.note_imputed_input(
        parser, file_path, extra="The PLINK files hold these imputed genotypes as calls."
    )
    prefix = output_prefix if output_prefix else default_plink_prefix(file_path)
    from allelix.reports import check_writable, validate_output_path

    if output_prefix is None:
        # The default prefix is the input's stem: never replace a file the
        # user did not name, such as an unrelated genome.bed.
        taken = [path for path in plink_paths(prefix).values() if os.path.lexists(path)]
        if taken:
            names = ", ".join(str(path) for path in taken)
            raise click.ClickException(
                f"{names} already exist{'s' if len(taken) == 1 else ''}; nothing was written. "
                "Pass --output-prefix "
                "to choose where the PLINK files go."
            )
    try:
        for destination in plink_paths(prefix).values():
            validate_output_path(file_path, destination)
        check_plink_destinations(prefix)
        for destination in plink_paths(prefix).values():
            check_writable(destination)
    except (OSError, RuntimeError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    build_override = _helpers._normalize_cli_build(build)
    resolved = resolve_data_dir(data_dir)

    # rsID-less records (VCF ID=.) are resolved to rsIDs before
    # the rsID-keyed gnomAD ref/alt lookup below, so they get proper A1/A2
    # coding instead of exporting as monomorphic.
    # A VCF is read once with its split sites decided (ADR-0062): each record
    # is still written on its own row, named as the analysis names its ALTs,
    # with every record at the position.
    sites: list[SplitSite] = []
    plink_names = _PlinkNames(sites) if isinstance(parser, VcfParser) else None
    if isinstance(parser, VcfParser):
        parser.combine_split_sites = True
        parser.decided_sites = sites
    try:
        with _helpers._resolved_variants(
            parser, file_path, data_dir=resolved, build_override=build_override
        ) as resolved_stream:
            if plink_names is None:
                variants = list(resolved_stream.variants)
            else:
                variants = [
                    row
                    for v in resolved_stream.variants
                    if (row := plink_names.row(v)) is not None
                ]
            effective_build = resolved_stream.decision.build
            diagnostics = resolved_stream.build_diagnostics()
            _helpers._emit_build_notices(diagnostics)
    finally:
        if isinstance(parser, VcfParser):
            parser.combine_split_sites = False
            parser.decided_sites = None

    # Sort by the chromosome code the .bim gets, then position, so the .bim
    # has contiguous chromosome blocks — PLINK1.9 rejects split chromosomes.
    def bim_order(v: Variant) -> tuple[int, str, int]:
        code = plink_chromosome(v)
        number = readable_int(code)
        rank = number if number is not None and 1 <= number <= 26 else 99
        return rank, code, v.position

    variants.sort(key=bim_order)

    # Coordinates, REF/ALT and genotype coding all come from one build.
    grch38 = effective_build == "GRCh38"
    identity_missing = False
    gnomad_ready = False
    # Chosen per call on every build, never shared by rsID (2.5.2).
    record_alleles: dict[RecordKey, tuple[str, str]] = {}
    identity_map: dict[RecordKey, tuple[str, str]] | None = {}
    gnomad_map: dict[RecordKey, tuple[str, str]] = {}
    if grch38:
        try:
            gnomad_pairs = resolve_ref_alt_via_gnomad_records(variants, resolved)
        except Exception:
            console.print(
                "[yellow]gnomAD coordinate resolution failed; "
                "using fallback allele coding.[/yellow]"
            )
            gnomad_pairs = None
        gnomad_ready = gnomad_pairs is not None
        record_alleles = dict(gnomad_pairs or {})
    elif effective_build == "GRCh37":
        try:
            identity_map = resolve_ref_alt_via_identity(variants, resolved)
        except Exception:
            console.print(
                "[yellow]rsID identity table lookup failed; using fallback allele coding.[/yellow]"
            )
            identity_map = {}
        identity_missing = identity_map is None
        record_alleles = dict(identity_map or {})
        # Then gnomAD's pair where it is not palindromic and the call fits it
        # as written (a strand-inverted site cannot); else the fallback.
        try:
            gnomad_map = resolve_ref_alt_via_gnomad_grch37(variants, resolved, record_alleles)
        except Exception:
            console.print("[yellow]gnomAD lookup failed; using fallback allele coding.[/yellow]")
            gnomad_map = {}
        record_alleles.update(gnomad_map)
    # A row named by ClinVar's own rsID that the identity table places on another ALT of the
    # site (ADR-0063's amendment) codes the record's own alleles: never the pair gnomAD or the
    # table gives that rsID, which is the other ALT's, so a called heterozygote is never missing.
    for key in plink_names.own_alleles if plink_names is not None else ():
        record_alleles.pop(key, None)
        if identity_map:
            identity_map.pop(key, None)
        gnomad_map.pop(key, None)

    try:
        counts = export_plink(
            iter(variants),
            prefix,
            effective_build,
            None,
            record_alleles=record_alleles,
            # Only an ID with a colon can collide with a generated one.
            supplied_ids={v.rsid for v in variants if ":" in v.rsid},
            # A VCF call is on the forward strand: never read by its complement.
            forward_strand_calls=isinstance(parser, VcfParser),
        )
    except EmptyPlinkSetError as exc:
        reasons = [f"{exc.no_calls:,} no-calls", f"{exc.indels:,} indels"]
        if diagnostics.mt_skipped:
            reasons.append(
                f"{diagnostics.mt_skipped:,} mitochondrial records not exported "
                "(chrM has the hg19 length)"
            )
        raise click.ClickException(
            f"Nothing to export from {display_filename(file_path)}: no variant can be written "
            f"to a PLINK set (skipped: {'; '.join(reasons)}). No files were written."
        ) from exc
    written, skipped, indel_skip, mono = counts[:4]
    skip_parts = []
    if skipped:
        skip_parts.append(f"{skipped:,} no-calls")
    if indel_skip:
        skip_parts.append(f"{indel_skip:,} indels")
    skip_msg = f" ({', '.join(skip_parts)} skipped)" if skip_parts else ""
    console.print(
        f"Wrote {written:,} variants to "
        f"{literal(display_filename(str(prefix)))}.bed/.bim/.fam{skip_msg}"
    )
    if mono > 0:
        pct = mono / written * 100 if written else 0
        console.print(
            f"[dim]{mono:,} markers ({pct:.0f}%) exported as monomorphic "
            f"(A2=0, ref/alt unknown or ambiguous).[/dim]"
        )
    source = "gnomAD" if grch38 else "rsID identity table"
    if counts.allele_mismatches:
        console.print(
            f"[yellow]{counts.allele_mismatches:,} call(s) fit neither {source} allele at "
            "their site and were written as missing.[/yellow]"
        )
    if counts.complemented:
        console.print(
            f"{counts.complemented:,} call(s) coded by their complement: only the other "
            f"strand fits the {source} pair at their site."
        )
    unnamed = sum(1 for v in variants if not v.rsid and plink_writable(v))
    if unnamed:
        console.print(f"{unnamed:,} variant(s) without an rsID were given the ID chr:pos:ref:alt.")
    if grch38 and not gnomad_ready:
        console.print(
            "[yellow]gnomAD not available — all homozygous markers exported "
            "as monomorphic.[/yellow]"
        )
        console.print("[yellow]Run `allelix db update` first for proper allele coding.[/yellow]")
    elif not grch38:
        writable = [v for v in variants if plink_writable(v)]
        # As the writer decides: a call that fits a palindromic identity pair
        # gets the fallback; one that does not fit is written missing against it.
        identity_pairs = identity_map or {}
        from_identity = sum(
            1
            for v in writable
            if plink_record_key(v) in identity_pairs
            and coded_against(v, identity_pairs[plink_record_key(v)])
        )
        from_gnomad = sum(1 for v in writable if plink_record_key(v) in gnomad_map)
        fallback = len(writable) - from_identity - from_gnomad
        if effective_build == "GRCh37":
            console.print(
                f"Allele coding: {from_identity:,} site(s) from the rsID identity table, "
                f"{from_gnomad:,} from gnomAD, {fallback:,} with fallback coding."
            )
        elif fallback:
            console.print(
                f"[yellow]{fallback:,} site(s) used fallback coding on this build.[/yellow]"
            )
        if identity_missing:
            console.print(
                "[yellow]Run `allelix db update` first for proper allele coding.[/yellow]"
            )
    console.print(
        "[dim]Single-sample export. Merging with other samples requires "
        "allele harmonization (--merge-mode or set-all-var-ids).[/dim]"
    )


@main.command("schema")
@click.option(
    "--progress-events",
    is_flag=True,
    default=False,
    help=(
        "Print the JSON Schema for --progress-json NDJSON stderr events "
        "instead of the report schema."
    ),
)
def schema_cmd(progress_events: bool) -> None:
    """Print the packaged JSON Schema for Allelix reports (stdout, read-only)."""
    from importlib import resources

    filename = "progress_events_schema_v1.json" if progress_events else "report_schema_v19.json"
    resource = resources.files("allelix.data").joinpath(filename)
    with resources.as_file(resource) as path:
        click.echo(path.read_text(encoding="utf-8"), nl=False)
