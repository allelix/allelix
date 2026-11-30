"""The plain-call naming path beside the full reference path and the general path, call by call.

``differences`` reads a VCF as analyze reads it (split sites combined) and,
per batch, decides each call's plain ALT as ``resolve_batch`` does before any
lookup (``_plain_call``). For every plain call it names the call three ways,
each from its own fresh source wrappers so no branch reads another's answers:

- ``name_plain``, the product's path;
- ``name_alone``, the full reference, which builds every fact;
- ``name_records`` on the call's records (``_records_of`` with
  ``_with_siblings``), the general path every other call takes.

Each answer is applied to its own copy of the call as the product applies it
(``_apply_alone`` for the plain and full paths, ``_apply_names`` for the
general), and the consumers are run on each copy (``observed``): the call's
rsID, the replaced ID, the whole-call conflict and kept names; the stored
naming map; every ClinVar row's label; the listed counters' records. The
product's path and the full reference must each give the general path's
observations, call by call. Facts no consumer reads are not compared. Every
call the general path would name as one record of one real ALT with no rsID
is counted, and one the plain test missed or took wrongly is a difference.
"""

from __future__ import annotations

from collections import Counter
from typing import TYPE_CHECKING

from allelix.annotators import _resolution
from allelix.annotators.base import variant_locus
from allelix.annotators.naming_chain import name_alone, name_plain, name_records
from allelix.parsers.vcf import VcfParser

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable
    from pathlib import Path


def outputs(named) -> tuple:
    """What a plain call's outputs read of its name."""
    return (named.rsid, named.source, dict(named.rejected), tuple(named.clinvar))


def observed(v, alt: str, extra_rows: tuple[str, ...] = ()) -> dict:
    """What the consumers make of a named call ``v`` (its ``naming`` applied), each run for real.

    - the call: its rsID, the ID it replaced, the whole-call conflict and the kept written names;
    - the stored naming map, as CSQ, the ID column's writer (rejected and own names) and
      plink read it;
    - each ClinVar row's label (``clinvar._chain_row_name``), for the row with no rsID, every
      ClinVar rsID the path saw and ``extra_rows``, against the locus's ClinVar rsIDs and
      against them with the call's name;
    - the listed counters' records (``_pipeline._listed_records``) for this call.
    """
    from allelix.annotators.clinvar import _chain_row_name
    from allelix.reports._pipeline import _listed_records

    naming = v.naming or {}
    clin = {x for n in naming.values() for x in n.clinvar}
    rows = ("", *sorted(clin | set(extra_rows)))
    named_rsids = {n.rsid for n in naming.values()} - {""}
    labels = {
        (row, kind): _chain_row_name(v, alt, row, locus)
        for kind, locus in (
            ("clinvar", frozenset(clin)),
            ("clinvar+name", frozenset(clin | named_rsids)),
        )
        for row in rows
    }
    return {
        "call": (v.rsid, v.original_rsid, bool(v.naming_conflict), dict(v.naming_kept or {})),
        "naming": {
            k: (n.rsid, n.source, tuple(sorted(n.rejected.items())), tuple(n.clinvar))
            for k, n in naming.items()
        },
        "labels": labels,
        "listed": _listed_records(v),
    }


def applied(v, named, before: str, *, plain_alt: str | None = None, recs=None):
    """A copy of ``v`` with ``named`` applied as the product applies it (plain or general)."""
    import copy as _copy

    w = _copy.copy(v)
    w.naming_kept = {}
    if plain_alt is not None:
        w.naming = {(w.record_index, plain_alt): named}
        _resolution._apply_alone(w, plain_alt, named, before)
    else:
        w.naming = named
        _resolution._apply_names(w, recs, named, before)
    return w


def calls(source: Path, build: str, sample: str | None = None) -> list:
    parser = VcfParser(sample, keep_filtered=True)
    parser.combine_split_sites = True  # as analyze, extract and export plink read a VCF
    out = []
    for v in parser.parse(source):
        v.build = build
        out.append(v)
    return out


def _one_record_no_id(v, recs) -> bool:
    """The general path's own reading: one record of one real ALT, no rsID, nothing beside it."""
    return (
        not v.rsid_view
        and len(recs) == 1
        and len(recs[0].alts) == 1
        and not recs[0].written
        and not recs[0].listed
        and not v.locus_records
        and v.split_site is None
    )


def differences(
    variants: list,
    build: str,
    open_sources: Callable[[], tuple],
    *,
    batch: int = 1000,
    plain: Callable = name_plain,
    trace: list | None = None,
) -> tuple[Counter, list[dict]]:
    """(counts, witnesses) over ``variants``.

    ``open_sources()`` gives fresh (clinvar, gnomad, identity) sources; ``trace``, when given,
    receives each plain call's answers and observations.
    """
    counts: Counter = Counter()
    witnesses: list[dict] = []
    for start in range(0, len(variants), batch):
        group = variants[start : start + batch]
        items, keys = [], []
        for v in group:
            counts["calls"] += 1
            written0 = v.rsid
            alt, _final = _resolution._plain_call(v, written0)
            recs = _resolution._records_of(v, written0) if not v.rsid_view else []
            alone_by_general = bool(recs) and _one_record_no_id(v, recs)
            if alt is None:
                counts["fallback"] += 1
                if alone_by_general:
                    counts["missed"] += 1
                    witnesses.append(
                        {"kind": "missed", "pos": v.position, "index": v.record_index}
                    )
                continue
            if not alone_by_general:
                counts["taken wrongly"] += 1
                witnesses.append({"kind": "taken", "pos": v.position, "index": v.record_index})
                continue
            counts["plain"] += 1
            items.append((v.record_index, variant_locus(v)[0], v.position, v.ref, alt))
            keys.append((v, recs, alt))
        if not items:
            continue
        clinvar, gnomad, identity = (_resolution.BatchLookups.of(s) for s in open_sources())
        lazy = plain(items, build, clinvar=clinvar, identity=identity, gnomad=gnomad)
        clinvar, gnomad, identity = (_resolution.BatchLookups.of(s) for s in open_sources())
        full = name_alone(items, build, clinvar=clinvar, identity=identity, gnomad=gnomad)
        clinvar, gnomad, identity = (_resolution.BatchLookups.of(s) for s in open_sources())
        general = name_records(
            [_resolution._with_siblings(v, recs) for v, recs, _alt in keys],
            build,
            clinvar=clinvar,
            identity=identity,
            gnomad=gnomad,
        )
        if len(lazy) != len(items) or len(full) != len(items):
            counts["differ"] += 1
            witnesses.append({"kind": "length", "lazy": len(lazy), "full": len(full)})
            continue
        for (v, _recs, alt), lz, (_f_facts, f_named), (_g_facts, g_named) in zip(
            keys, lazy, full, general, strict=True
        ):
            g_one = g_named[(v.record_index, alt)]
            before = v.rsid
            seen = {
                "general": observed(applied(v, g_named, before, recs=_recs), alt),
                "plain": observed(applied(v, lz, before, plain_alt=alt), alt),
                "full": observed(applied(v, f_named, before, plain_alt=alt), alt),
            }
            if trace is not None:
                trace.append(
                    {"pos": v.position, "alt": alt, "plain": lz, "general": g_one, "seen": seen}
                )
            same_full = seen["full"] == seen["general"]
            same_plain = seen["plain"] == seen["general"]
            if seen["general"]["listed"]:
                counts["plain call with listed records"] += 1
            for source in ("clinvar", "identity", "gnomad", ""):
                if g_one.source == source:
                    counts[f"named by {source or 'nothing'}"] += 1
            if g_one.rejected:
                counts["with a rejection"] += 1
            if g_one.gnomad or any(g_one.foreign):
                counts["with counter-only facts"] += 1
            if same_full and same_plain:
                continue
            counts["differ"] += 1
            witnesses.append(
                {
                    "kind": "differ",
                    "pos": v.position,
                    "index": v.record_index,
                    "full_equal": same_full,
                    "plain_equal": same_plain,
                    "parts": sorted(
                        k for k in seen["general"] if seen["plain"][k] != seen["general"][k]
                    ),
                }
            )
    return counts, witnesses


def summed(results: Iterable[tuple[Counter, list[dict]]]) -> tuple[Counter, list[dict]]:
    total: Counter = Counter()
    seen: list[dict] = []
    for counts, witnesses in results:
        total.update(counts)
        seen.extend(witnesses)
    return total, seen
