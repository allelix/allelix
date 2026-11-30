# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The GRCh37 transcripts: GENCODE 50's lift37 GTF, filtered to MANE-equivalent ones (build time).

MANE has no GRCh37 release. GENCODE's lift37 GTF is its GRCh38 annotation
mapped back to GRCh37 (gencode-backmap): the same transcript IDs and tags,
each lifted ID written with a ``_N`` suffix, and a ``remap_status``.
GENCODE 50 is Ensembl 116, the release MANE v1.5 names, so the two describe
the same transcript versions.

A lift37 transcript stands for its GRCh38 MANE transcript only when all of
these hold; every other is dropped and counted by its reason:

- its ENST and version are MANE's (``version_differs`` where only the
  version is not; ``not_in_lift37`` where the ENST is absent; and
  ``mapped_more_than_once`` where it was lifted to two places);
- it carries the MANE tag of its status (``mane_tag_missing``);
- the whole transcript mapped to one contig, ``remap_status`` ``full_contig``
  (``remap_<status>`` otherwise);
- it has the same number of exons (``exons_differ``) and the same CDS
  length (``cds_length_differs``) as on GRCh38.

The build then checks each kept transcript's sequence, cut from hg19,
against MANE's own RNA and protein, as on GRCh38. A dropped transcript's
variants get no entry, never a wrong one.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import replace
from typing import TYPE_CHECKING

from allelix.consequence.model import Exon, Transcript

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator

    from allelix.consequence.mane_source import _Parts

TRANSCRIPT_SET = "MANE v1.5 / GENCODE 50lift37"
_LIFT_SUFFIX = re.compile(r"_\d+$")
_TAG = {"MANE_Select": "MANE_Select", "MANE_Plus_Clinical": "MANE_Plus_Clinical"}

# (transcript, symbol, reason) for each dropped transcript: ``dropped.tsv``.
Dropped = tuple[str, str, str]

# MANE transcripts lift37 carries over whole but onto another gene's GRCh37 locus, found by
# comparing each lifted transcript with GENCODE v19's own annotation (GRCh37's): dropped
# with the reason paralog_locus.
PARALOG_LOCUS = {
    # lift37 placed it on the paralogous RPS17L locus (15:83205504-83209315), not RPS17's
    # own (15:82821158-82824972)
    "ENST00000647841.1": "RPS17",
}


_TRANSCRIPT_ID = re.compile(r'transcript_id "([^"]+)"')


def mane_lines(lines: Iterable[str], grch38: Iterable[Transcript]) -> Iterator[str]:
    """The lift37 GTF lines of the transcripts whose stable ID is a MANE transcript's.

    Any version is kept, so ``lift37_transcripts`` can tell a version that
    differs from an absent ID; the rest of the GTF is never held in memory.
    """
    wanted = {t.transcript.split(".", 1)[0] for t in grch38}
    for line in lines:
        found = _TRANSCRIPT_ID.search(line)
        if found is not None and found.group(1).split(".", 1)[0] in wanted:
            yield line


def _cds_length(t: Transcript) -> int | None:
    start, end = t.cds_cdna_start, t.cds_cdna_end
    return None if start is None or end is None else end - start + 1


def lift37_transcripts(
    gtf37: dict[str, _Parts], grch38: Iterable[Transcript]
) -> tuple[list[Transcript], Counter[str], list[Dropped]]:
    """The GRCh38 MANE transcripts that lift37 carries over whole, at their GRCh37 coordinates.

    ``gtf37`` is the lift37 GTF as ``mane_source.read_gtf`` reads it (keyed by
    the lifted ID, suffix included). Each kept transcript keeps its GRCh38
    row's IDs, status, biotype and code, and takes lift37's chromosome,
    strand, exons and CDS.
    """
    by_id: dict[str, list[_Parts]] = {}
    stable: set[str] = set()
    for lifted, parts in gtf37.items():
        tid = _LIFT_SUFFIX.sub("", lifted)
        by_id.setdefault(tid, []).append(parts)
        stable.add(tid.split(".", 1)[0])
    kept: list[Transcript] = []
    checks: Counter[str] = Counter()
    dropped: list[Dropped] = []
    for t38 in grch38:
        reason = "paralog_locus" if t38.transcript in PARALOG_LOCUS else None
        found = by_id.get(t38.transcript, [])
        t37 = None
        if reason is not None:
            pass
        elif not found:
            in_gtf = t38.transcript.split(".", 1)[0] in stable
            reason = "version_differs" if in_gtf else "not_in_lift37"
        elif len(found) > 1:
            reason = "mapped_more_than_once"
        else:
            (p,) = found
            if _TAG[t38.mane_status] not in p.tags:
                reason = "mane_tag_missing"
            elif p.remap_status != "full_contig":
                reason = f"remap_{p.remap_status or 'unknown'}"
            elif len(p.exons) != len(t38.exons):
                reason = "exons_differ"
            else:
                cds = (
                    (min(lo for lo, _ in p.coding), max(hi for _, hi in p.coding))
                    if p.coding
                    else None
                )
                t37 = replace(
                    t38,
                    chrom=p.chrom,
                    strand=p.strand,
                    exons=tuple(Exon(n, lo, hi) for n, lo, hi in sorted(p.exons)),
                    cds_start=cds[0] if cds else None,
                    cds_end=cds[1] if cds else None,
                    transcript_set=TRANSCRIPT_SET,
                )
                if _cds_length(t37) != _cds_length(t38):
                    reason = "cds_length_differs"
        if reason is not None or t37 is None:
            reason = reason or "unknown"
            checks[f"dropped_{reason}"] += 1
            dropped.append((t38.transcript, t38.symbol, reason))
            continue
        checks[f"kept_{t38.mane_status}"] += 1
        kept.append(t37)
    return kept, checks, dropped
