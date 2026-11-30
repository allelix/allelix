# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The report's gene effects: each finding's ALT on its gene's main transcript (2.8).

The JSON report gives each annotation a ``consequence`` object: the ALT's
entry on the main transcript of the gene the finding names (MANE Select, or
the MT transcript), with the ALT's other entries inside a transcript of the
named genes (the gene's MANE Plus Clinical; another MT gene only when the
finding names it too) in ``other_entries``. Another gene's transcript at the
same ALT is never used: it is in the annotated VCF's CSQ, under its own gene,
as are up- and downstream entries. ``null`` means no kept transcript of the
named genes holds the ALT, whatever other genes' transcripts do.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from allelix.consequence.caller import call_record
from allelix.consequence.terms import join

if TYPE_CHECKING:
    from collections.abc import Iterable

    from allelix.consequence.cache import TranscriptCache
    from allelix.consequence.caller import Entry

_MANE = {"MANE_Select": "select", "MANE_Plus_Clinical": "plus_clinical"}

# (chrom, pos, REF, ALT) as the finding's locus gives it.
Key = tuple[str, int, str, str]


@dataclass
class ConsequenceSummary:
    """The run's ``input.consequence``: the gene map used and what it could not read.

    Every count is of unique finding ALTs (the JSON is written before the
    annotated VCF, whose record counts are in its ``##ALLELIX_CSQ_STATS``
    line). ``alleles`` counts those looked up; ``with_consequence`` those with
    at least one finding that got an effect from its own gene;
    ``no_mane_transcript`` those inside a gene the cache spans with at least
    one finding that got none (a kept transcript of another gene may hold
    the ALT). One ALT can be in both. ``hgvs_window`` those with an entry whose HGVS
    the windows cannot support; ``ref_mismatches`` those whose REF is not the
    cached reference; ``mt_not_rcrs`` the MT ones left out because the file's
    MT is not the rCRS. A file whose chrM is not the rCRS has no analyzed MT
    records, so no MT findings and 0 here; the annotated VCF's ``MtNotRcrs``
    and the console count its MT records.
    """

    transcripts: str
    transcript_sets: list[str]
    dropped_transcripts: int = 0
    alleles: int = 0
    with_consequence: int = 0
    no_mane_transcript: int = 0
    hgvs_window: int = 0
    ref_mismatches: int = 0
    mt_not_rcrs: int = 0
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, object]:
        """The JSON object."""
        return {
            "transcripts": self.transcripts,
            "transcript_sets": self.transcript_sets,
            "dropped_transcripts": self.dropped_transcripts,
            "alleles": self.alleles,
            "with_consequence": self.with_consequence,
            "no_mane_transcript": self.no_mane_transcript,
            "hgvs_window": self.hgvs_window,
            "ref_mismatches": self.ref_mismatches,
            "mt_not_rcrs": self.mt_not_rcrs,
        }


MT_NOT_RCRS_NOTE = (
    "MT records are on a mitochondrial sequence other than the rCRS (hg19 chrM, "
    "16,571 bases): no MT gene effects"
)


def _hgvsg(entry: Entry, key: Key) -> str | None:
    """MT only: the change on the rCRS, ``m.3243A>G``, for a single-base change."""
    chrom, pos, ref, alt = key
    if chrom != "MT" or len(ref) != 1 or len(alt) != 1:
        return None
    return f"m.{pos}{ref.upper()}>{alt.upper()}"


def entry_dict(entry: Entry, key: Key) -> dict[str, object]:
    """One entry as the JSON report writes it (``=`` plain, not ``%3D``)."""
    t = entry.transcript
    return {
        "terms": join(entry.terms)[0].split("&"),
        "impact": entry.impact,
        "symbol": t.symbol,
        "gene_id": t.gene_id,
        "transcript": t.transcript,
        "refseq": t.refseq or None,
        "mane": _MANE.get(t.mane_status),
        "transcript_set": t.transcript_set,
        "biotype": t.biotype,
        "exon": entry.exon or None,
        "intron": entry.intron or None,
        "hgvsc": entry.hgvsc or None,
        "hgvsp": entry.hgvsp.replace("%3D", "=") or None,
        "protein_position": entry.protein_position or None,
        "amino_acids": entry.amino_acids or None,
        "hgvsg": _hgvsg(entry, key),
    }


_GENE_SEPARATORS = re.compile(r"[,;|]")


def gene_names(gene: str) -> list[str]:
    """A finding's gene field as symbols: split on ``,``, ``;`` and ``|``, trimmed, in order, once.

    The GWAS Catalog lists a variant's mapped genes with commas (``APOE,
    TOMM40``). An intergenic label (``A - B``, spaces around the dash) names
    no gene; a symbol with a dash of its own (``HLA-DRB1``) is kept.
    """
    names: list[str] = []
    for part in _GENE_SEPARATORS.split(gene):
        name = part.strip()
        if " - " in name:
            # An intergenic label (the genes either side), not a gene name.
            continue
        if name and name not in names:
            names.append(name)
    return names


def consequence(entries: list[Entry], key: Key, gene: str) -> dict[str, object] | None:
    """The annotation's ``consequence`` from its own named genes; None where they have none.

    The main entry is the first named gene's MANE Select (or MT) entry, else
    its MANE Plus Clinical, else the next named gene's. ``other_entries``
    are the other entries of the named genes. Another gene's transcript at
    the same ALT is never shown beside the finding (the VCF's CSQ has it,
    under its own gene). Only entries inside a transcript count.
    """
    names = gene_names(gene)
    within = [e for e in entries if e.distance is None and e.transcript.symbol in names]
    if not within:
        return None
    rank = {name: i for i, name in enumerate(names)}

    def order(e: Entry) -> tuple[int, int, str]:
        main = e.transcript.mane_status in ("MANE_Select", "none")
        return (rank[e.transcript.symbol], 0 if main else 1, e.transcript.transcript)

    main = min(within, key=order)
    out = entry_dict(main, key)
    out["other_entries"] = [
        entry_dict(e, key)
        for e in sorted(within, key=lambda e: e.transcript.transcript)
        if e is not main
    ]
    return out


def _ref_matches(ref: str, cached: str) -> bool:
    return len(ref) == len(cached) and all(
        r == c or c == "N" for r, c in zip(ref.upper(), cached.upper(), strict=True)
    )


def lookup(
    cache: TranscriptCache, keys: Iterable[Key], summary: ConsequenceSummary, *, mt_rcrs: bool
) -> dict[Key, list[Entry]]:
    """Each key's entries ([] where no transcript is near), counted in ``summary``.

    A key left out (MT not on the rCRS, or a REF that is not the cached
    reference) is absent and counted as such; whether a finding there has
    an effect is the caller's to count (``count_findings``).
    """
    out: dict[Key, list[Entry]] = {}
    for key in sorted(set(keys)):
        chrom, pos, ref, alt = key
        summary.alleles += 1
        if chrom == "MT" and not mt_rcrs:
            summary.mt_not_rcrs += 1
            continue
        end = pos + max(len(ref), 1) - 1
        near = cache.near(chrom, pos, end)
        if not near:
            out[key] = []
            continue
        reference = cache.reference(near)
        if not _ref_matches(ref, reference.sequence(chrom, pos, end)):
            summary.ref_mismatches += 1
            continue
        (entries,) = call_record(pos, ref, [alt], near, reference)
        if any("hgvs_window" in e.flags for e in entries):
            summary.hgvs_window += 1
        out[key] = entries
    if summary.mt_not_rcrs and MT_NOT_RCRS_NOTE not in summary.notes:
        summary.notes.append(MT_NOT_RCRS_NOTE)
    return out


def count_findings(
    cache: TranscriptCache,
    found: dict[Key, list[Entry]],
    results: Iterable[tuple[Key, bool]],
    summary: ConsequenceSummary,
) -> None:
    """Count each looked-up ALT once in ``with_consequence`` and ``no_mane_transcript``.

    ``results`` gives each finding's key and whether it got an effect. An ALT
    with a finding that did is counted in ``with_consequence``; one with a
    finding that did not, inside a gene the cache spans, in
    ``no_mane_transcript``. One ALT can be in both.
    """
    matched: set[Key] = set()
    unmatched: set[Key] = set()
    for key, has_effect in results:
        if key in found:
            (matched if has_effect else unmatched).add(key)
    summary.with_consequence += len(matched)
    for chrom, pos, ref, _alt in unmatched:
        if cache.in_gene(chrom, pos, pos + max(len(ref), 1) - 1):
            summary.no_mane_transcript += 1
