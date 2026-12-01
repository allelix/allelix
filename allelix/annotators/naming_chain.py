# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Each (record, real ALT)'s one name: the single naming chain.

One computation, used by the call, the report, ``ALLELIX_CLINVAR``, CSQ, the
GWAS Catalog, the ID column, ``extract`` and ``export plink``, and the same at
every genotype and FILTER. Its inputs are an ALT's facts (``AltFacts``) and
the identity table's placements of the rsIDs involved.

0. Rejection, per candidate and ALT: an rsID is rejected for an ALT when the
   identity table places it (on this build) only at other loci (at no
   placement this locus), or on another ALT of the site, and not on this ALT.
   An rsID the table does not place, or places here on an allele no record of
   the site carries, is not rejected. A rejected written or listed rsID names nothing for that
   ALT, ClinVar's own row for it included. A ClinVar row's own rsID that the
   file did not write keeps naming its ALT only where the table places it on
   another ALT of the site; placed at another locus, it names nothing
   (ADR-0063).
1. ClinVar rows are shown under their own rsID, except a rejected written or
   listed name (step 0); an ALT named by rule 3 keeps 2.7.1's row rule
   (``clinvar_row_names``). That label is the ClinVar finding's and
   ``ALLELIX_CLINVAR``'s only: CSQ, the ID column and every other output show
   the ALT's name.
2. The ALTs of a record of several real ALTs are named by the first of: the
   ALT's ClinVar own rsID; its identity placements (the written rsID if among
   them, else the first listed among them, else the lowest-numbered); only
   where nothing is placed on it, its gnomAD rsIDs in that order; the written
   rsID, unless another ALT's placement or ClinVar own rsID carries it
   (gnomAD's rows bind nothing away); none.
3. A record of one real ALT, plain or beside other records at its position,
   is named by 2.7.1's order: its written rsID that is not rejected, else its
   first listed rsID that is not rejected (beside other ALTs, each skipped
   where another ALT's placement or ClinVar own rsID carries it); else
   ClinVar's own rsID where exactly one distinct rsID is on the ALT, else
   exactly one identity placement, else gnomAD's (rule 2's order), else none.
   Its identity rows are matched in their trimmed form, as 2.7.1 looked a
   padded call up (ADR-0061); a record of several real ALTs matches an indel
   row only as written. Rejection (step 0) still reads the whole site.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Protocol

from allelix.utils.numbers import readable_int

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

Key = tuple[str, int, str, str]


class _ClinVarSource(Protocol):
    """What the chain reads from ClinVar: its own rsIDs for each exact ALT."""

    def build_ready(self, build: str) -> bool: ...
    def alleles_at(
        self, keys: set[Key], build: str
    ) -> dict[Key, tuple[tuple[str, ...], tuple[str, ...]]]: ...


class _IdentitySource(Protocol):
    """What the chain reads from the rsID identity table: placements, by locus and by rsID."""

    def is_ready(self) -> bool: ...
    def alleles_at_loci(
        self, build: str, loci: set[tuple[str, int]]
    ) -> dict[tuple[str, int], list[tuple[str, str, str]]]: ...
    def placements(
        self, rsids: set[str]
    ) -> dict[str, list[tuple[str, int, str, str, int, str, str]]]: ...


class _GnomadSource(Protocol):
    """What the chain reads from gnomAD: its rsIDs at a position (GRCh38)."""

    def is_ready(self) -> bool: ...
    def bulk_resolve_rsids_from_positions(
        self, positions: set[tuple[str, int]]
    ) -> dict[tuple[str, int], list[tuple[str, str, str]]]: ...


Allele = tuple[str, int, str, str]  # chromosome, trimmed position, trimmed REF, trimmed ALT


def rsid_order(rsid: str) -> tuple[int, int, str]:
    """An rsID's numeric sort key; a number ``int`` does not read sorts last, never raising."""
    digits = rsid[2:]
    number = readable_int(digits) if digits.isascii() else None
    return (0, number, rsid) if number is not None else (1, 0, rsid)


def placed_elsewhere(
    places: frozenset[Allele] | None, allele: Allele, site_alleles: set[Allele]
) -> bool:
    """Step 0: an rsID placed only at other loci or on another ALT of the site, not on this ALT.

    Only a single-base change against single-base placements is judged (an
    indel's identity is unavailable, ADR-0061). An rsID placed at this locus on
    another allele not present on the site (with or without an extra placement
    at another locus) rejects nothing; nor does an rsID the table does not place.
    """
    if len(allele[2]) != 1 or len(allele[3]) != 1:
        return False
    if not places or allele in places:
        return False
    return _foreign_to(places, allele) or any(p in site_alleles for p in places)


def _foreign_to(places: frozenset[Allele] | None, allele: Allele) -> bool:
    """Whether an rsID is foreign to a call: placed, and at no placement the call's locus."""
    return bool(places) and not any(p[:2] == allele[:2] for p in places or ())


def _placed_beside(places: frozenset[Allele] | None, allele: Allele) -> bool:
    """An rsID the identity table places at this locus only on another allele, not on this one.

    Only a single-base change against single-base placements is judged, as in
    ``placed_elsewhere``.
    """
    if len(allele[2]) != 1 or len(allele[3]) != 1 or not places or allele in places:
        return False
    return all(p[:2] == allele[:2] for p in places)


@dataclass(slots=True)
class AltFacts:
    """One real ALT of one record, with the evidence that can name it."""

    key: tuple[int, str]  # the record's index and the ALT as that record writes it
    allele: Allele  # the change, trimmed
    written: str = ""  # the record's one written rsID ("" for none or a list)
    listed: tuple[str, ...] = ()  # the record's listed rsIDs, in order
    clinvar: tuple[str, ...] = ()  # ClinVar rows' own rsIDs for this exact ALT
    placed: tuple[str, ...] = ()  # the identity table's rsIDs on this exact ALT
    gnomad: tuple[str, ...] = ()  # gnomAD's rsIDs for this exact REF/ALT
    alone: bool = False  # its record carries no other real ALT


@dataclass(slots=True)
class Named:
    """An ALT's name, the source it came from, and what was rejected for it, with reasons."""

    rsid: str = ""
    source: str = ""  # clinvar, identity, gnomad, written, listed, or ""
    rejected: Mapping[str, str] = field(default_factory=dict)  # rsID -> its source
    clinvar: tuple[str, ...] = ()  # ClinVar rows' own rsIDs for the ALT, for its rows' names
    several: bool = False  # named by rule 2 (a record of several real ALTs), else rule 3
    gnomad: tuple[str, ...] = ()  # gnomAD's unrejected rsIDs for the exact ALT, for the counts
    # the rejected rsIDs the identity table places on another locus; any other was rejected
    # only because it is placed on another ALT of this site
    foreign: frozenset[str] = frozenset()
    # ClinVar's own rsIDs for the ALT that step 0 rejects, judged by ``placed_elsewhere`` itself,
    # whichever source carried them first (``rejected`` keeps the first source, for the counts)
    clinvar_rejected: frozenset[str] = frozenset()


def _ordered(names: Sequence[str], written: str, listed: Sequence[str]) -> str:
    if written in names:
        return written
    first = [x for x in listed if x in names]
    return first[0] if first else min(names, key=rsid_order)


def name_site(
    alts: Sequence[AltFacts],
    placements: Mapping[str, frozenset[Allele]],
    *,
    several: bool,
) -> dict[tuple[int, str], Named]:
    """Each ALT's name by the chain (``several``: a site of several ALTs).

    The ALTs of a record of several real ALTs are named by rule 2; an ALT whose
    record carries one real ALT by rule 3, beside other records too.

    A ClinVar own rsID the identity table places at another locus names
    nothing, at any site; one placed only on another ALT of a site of several
    ALTs still names its ALT at step 2a (ADR-0063's amendments). A single-ALT
    record's rejected ClinVar own rsID names nothing either. A call that carries
    such a name, or a recovered (gnomAD) one, is the whole-call conflict unless
    its record's written rsID names it (``_resolution._record_conflict``).

    ``placements`` maps every rsID the identity table places on this build to
    every trimmed allele it is placed on (absent: not placed at all).
    """
    site_alleles = {a.allele for a in alts}

    def rejected_for(rsid: str, allele: Allele) -> bool:
        return placed_elsewhere(placements.get(rsid), allele, site_alleles)

    out: dict[tuple[int, str], Named] = {}
    for a in alts:
        # each rejected rsID keeps its first source: a written rsID that gnomAD's
        # row also carries is still the record's rejected written name
        rejected: dict[str, str] = {}
        sources = [
            ("written", (a.written,) if a.written else ()),
            ("listed", a.listed),
            ("gnomad", a.gnomad),
        ]
        if not several:
            sources.append(("clinvar", a.clinvar))
        for source, rsids in sources:
            for rsid in rsids:
                if rejected_for(rsid, a.allele):
                    rejected.setdefault(rsid, source)
        clinvar_rejected = frozenset(r for r in a.clinvar if rejected_for(r, a.allele))
        # foreign: placed, and at no placement the call's locus (ADR-0063's one locus rule); one
        # placed here on another allele is dropped for this ALT, and the call is kept
        foreign = frozenset(
            r for r in {*rejected, *clinvar_rejected} if _foreign_to(placements.get(r), a.allele)
        )
        # a ClinVar own rsID placed at a foreign locus names nothing, at any site; at a site of
        # several ALTs, one placed only on another ALT of the site keeps naming its ALT
        # (ADR-0063's amendment) and is never looked up under
        struck = {r for r, s in rejected.items() if s in ("written", "listed")} | (
            clinvar_rejected if not several else clinvar_rejected & foreign
        )
        written = "" if a.written in rejected else a.written
        listed = [x for x in a.listed if x not in rejected]
        own = [x for x in a.clinvar if x not in struck]
        gnomad = [x for x in a.gnomad if x not in rejected]
        gnomad_ids = tuple(gnomad)
        if not several or a.alone:
            # rule 3; beside other ALTs, a written or listed rsID another ALT's placement or
            # ClinVar own row carries names nothing here
            free = [
                x
                for x in (written, *listed)
                if x and (not several or not _bound_elsewhere(x, a, alts))
            ]
            first = free[0] if free else ""
            source = ("written" if first == written else "listed") if first else ""
            if first:
                out[a.key] = Named(
                    first, source, rejected, a.clinvar, gnomad=gnomad_ids, foreign=foreign
                )
            elif own and len(set(a.clinvar)) == 1:
                # ClinVar names the ALT only where exactly one distinct rsID is on it
                out[a.key] = Named(
                    own[0], "clinvar", rejected, a.clinvar, gnomad=gnomad_ids, foreign=foreign
                )
            elif len(a.placed) == 1:
                out[a.key] = Named(
                    a.placed[0],
                    "identity",
                    rejected,
                    a.clinvar,
                    gnomad=gnomad_ids,
                    foreign=foreign,
                )
            elif gnomad:
                out[a.key] = Named(
                    _ordered(gnomad, written, listed),
                    "gnomad",
                    rejected,
                    a.clinvar,
                    gnomad=gnomad_ids,
                    foreign=foreign,
                )
            else:
                out[a.key] = Named("", "", rejected, a.clinvar, gnomad=gnomad_ids, foreign=foreign)
            out[a.key].clinvar_rejected = clinvar_rejected
            continue
        if own:
            out[a.key] = Named(
                own[0], "clinvar", rejected, a.clinvar, several, gnomad=gnomad_ids, foreign=foreign
            )
        elif a.placed:
            out[a.key] = Named(
                _ordered(a.placed, written, listed),
                "identity",
                rejected,
                a.clinvar,
                several,
                gnomad=gnomad_ids,
                foreign=foreign,
            )
        elif gnomad:
            out[a.key] = Named(
                _ordered(gnomad, written, listed),
                "gnomad",
                rejected,
                a.clinvar,
                several,
                gnomad=gnomad_ids,
                foreign=foreign,
            )
        elif written and not _bound_elsewhere(written, a, alts):
            out[a.key] = Named(
                written,
                "written",
                rejected,
                a.clinvar,
                several,
                gnomad=gnomad_ids,
                foreign=foreign,
            )
        else:
            out[a.key] = Named(
                "", "", rejected, a.clinvar, several, gnomad=gnomad_ids, foreign=foreign
            )
        out[a.key].clinvar_rejected = clinvar_rejected
    return out


def _bound_elsewhere(written: str, alt: AltFacts, alts: Sequence[AltFacts]) -> bool:
    """Another ALT's identity placement or ClinVar own row carries the written or listed rsID.

    gnomAD's row may name an ALT (2c) but never binds a written rsID away
    from another: a row for G>A and none for G>C is no evidence that the
    rsID excludes C, and one dbSNP rsID often covers every allele at a site.
    """
    return any(
        written in other.placed or written in other.clinvar
        for other in alts
        if other.allele != alt.allele
    )


def clinvar_row_names(named: Named, *, locus_rsids: frozenset[str]) -> dict[str, str]:
    """Each ClinVar row's name for an ALT, by the row's own rsID ("" for an rsID-less row).

    An ALT named by rule 2 shows a row under its own rsID unless that is a
    rejected written or listed name, else under the ALT's name. An ALT named
    by rule 3 keeps 2.7.1's rule: the rows are shown under their own rsIDs
    where the call's name is among ClinVar's rsIDs at the locus, else under
    the call's name. In a record of several ALTs, a row's own rsID that the
    identity table places at another locus never labels it: the row takes the
    ALT's name (ADR-0063).
    """
    foreign = set(named.clinvar_rejected) & named.foreign if named.several else set()
    struck = {r for r, s in named.rejected.items() if s in ("written", "listed")} | foreign
    rows = ("", *named.clinvar)
    if not named.several and not (named.rsid and named.rsid in locus_rsids):
        # a row whose own rsID step 0 rejects keeps it as its label where the ALT
        # has no name (another name names the call; ADR-0063)
        return {
            r: (r if r and not named.rsid and r in named.clinvar_rejected else named.rsid)
            for r in rows
        }
    return {r: (r if r and r not in struck else named.rsid) for r in rows}


# ----- gathering the facts and naming every call's ALTs -----


@dataclass(slots=True)
class RecordIn:
    """One input record at a site, as the chain reads it."""

    index: int  # the record's index in the input
    chromosome: str  # normalized
    position: int
    ref: str
    alts: tuple[str, ...]  # its real ALTs (no symbolic ALT, no ``*``), as written
    written: str = ""
    listed: tuple[str, ...] = ()


def _real(alts: str) -> tuple[str, ...]:
    return tuple(
        a.upper()
        for a in alts.split(",")
        if a and a != "*" and not a.startswith("<") and "[" not in a and "]" not in a
    )


def name_records(
    sites: Sequence[Sequence[RecordIn]],
    build: str,
    *,
    clinvar: _ClinVarSource | None = None,
    identity: _IdentitySource | None = None,
    gnomad: _GnomadSource | None = None,
) -> list[tuple[list[AltFacts], dict[tuple[int, str], Named]]]:
    """Each site's facts and names, the sources queried once for every site given.

    A site is one record, or the records one call joins. A site with more than
    one real ALT is named by rule 2, a single record of one real ALT by rule 3.
    ``clinvar`` needs ``alleles_at``; ``identity`` ``alleles_at_loci`` and
    ``placements``; ``gnomad`` ``bulk_resolve_rsids_from_positions`` (GRCh38).
    A source that is None or not ready gives nothing (ClinVar: its cache for
    ``build``).
    """
    from allelix.utils.allele import trim_allele_pair

    keys = {
        (r.chromosome, r.position, r.ref.upper(), alt)
        for site in sites
        for r in site
        for alt in r.alts
    }
    trimmed = {k: trim_allele_pair(k[1], k[2], k[3]) for k in keys}
    clinvar_rows = (
        clinvar.alleles_at(keys, build)
        if clinvar is not None and clinvar.build_ready(build) and keys
        else {}
    )
    at_loci = (
        identity.alleles_at_loci(
            build, {(k[0], t[0]) for k, t in trimmed.items()} | {(k[0], k[1]) for k in trimmed}
        )
        if identity is not None and identity.is_ready() and keys
        else {}
    )
    gnomad_ready = build == "GRCh38" and gnomad is not None and gnomad.is_ready()

    def site_facts(site: Sequence[RecordIn]) -> list[AltFacts]:
        """The site's facts from every source but gnomAD, asked later (``with_gnomad``)."""
        facts = []
        for r in site:
            for alt in r.alts:
                k = (r.chromosome, r.position, r.ref.upper(), alt)
                at, t_ref, t_alt = trimmed[k]
                allele = (r.chromosome, at, t_ref, t_alt)
                # an identity indel row names the ALT only as the record writes it, or, on a
                # record of one real ALT, as its trimmed form, as 2.7.1 looked a padded call up
                # (ADR-0061): the record is trimmed, never the row, and nothing left-aligns
                placed = _identity_placed(
                    at_loci,
                    r.chromosome,
                    r.position,
                    k[2],
                    alt,
                    (at, t_ref, t_alt),
                    len(r.alts) == 1,
                )
                own = clinvar_rows.get(k)
                own_rsids = tuple(x for x in own[0] if x.startswith("rs")) if own else ()
                facts.append(
                    AltFacts(
                        (r.index, alt),
                        allele,
                        r.written,
                        r.listed,
                        own_rsids,
                        placed,
                        alone=len(r.alts) == 1,
                    )
                )
        return facts

    def with_gnomad(
        site: Sequence[RecordIn], facts: list[AltFacts], gnomad_rows: dict
    ) -> list[AltFacts]:
        """``facts`` with gnomAD's rsIDs for each exact REF/ALT."""
        out = []
        records = [r for r in site for _alt in r.alts]
        for r, a in zip(records, facts, strict=True):
            at = a.allele[1]
            found = tuple(
                dict.fromkeys(
                    rsid
                    for p in dict.fromkeys((r.position, at))
                    for x_ref, x_alt, rsid in gnomad_rows.get((r.chromosome, p), ())
                    if rsid.startswith("rs")
                    and trim_allele_pair(p, x_ref.upper(), x_alt.upper()) == a.allele[1:]
                )
            )
            out.append(replace(a, gnomad=found) if found else a)
        return out

    def placed_for(facts_per_site: list[list[AltFacts]]) -> dict[str, frozenset[Allele]]:
        candidates = {
            x
            for facts in facts_per_site
            for a in facts
            for x in (a.written, *a.listed, *a.gnomad, *a.clinvar)
            if x
        }
        if identity is None or not identity.is_ready() or not candidates:
            return {}
        return _placements(identity, candidates, build)

    facts_per_site = [site_facts(site) for site in sites]
    placements = placed_for(facts_per_site)

    def reads_gnomad(site: Sequence[RecordIn], facts: list[AltFacts]) -> bool:
        """Whether gnomAD is needed here: rule 2, rule 3 with nothing before it, or a list.

        A listed rsID's binding reads gnomAD's exact row for the counts, even
        where the list names the ALT.
        """
        if sum(len(r.alts) for r in site) > 1 or any(a.listed for a in facts):
            return True
        alleles = {a.allele for a in facts}

        def clinvar_names(a: AltFacts) -> bool:
            return len(set(a.clinvar)) == 1 and not placed_elsewhere(
                placements.get(a.clinvar[0]), a.allele, alleles
            )

        return not any(
            x and not placed_elsewhere(placements.get(x), a.allele, alleles)
            for a in facts
            for x in (a.written, *a.listed)
        ) and not any(clinvar_names(a) or len(a.placed) == 1 for a in facts)

    wanted = [i for i, site in enumerate(sites) if reads_gnomad(site, facts_per_site[i])]
    if gnomad_ready and wanted:
        assert gnomad is not None
        asked = {
            (r.chromosome, p)
            for i in wanted
            for r in sites[i]
            for alt in r.alts
            for p in (r.position, trimmed[(r.chromosome, r.position, r.ref.upper(), alt)][0])
        }
        gnomad_rows = gnomad.bulk_resolve_rsids_from_positions(asked)
        for i in wanted:
            facts_per_site[i] = with_gnomad(sites[i], facts_per_site[i], gnomad_rows)
        placements = placed_for(facts_per_site)
    out = []
    for site, facts in zip(sites, facts_per_site, strict=True):
        several = sum(len(r.alts) for r in site) > 1
        named = name_site(facts, placements, several=several)
        if not several:
            out.append((facts, named))
            continue
        # A ClinVar own rsID the identity table places elsewhere still names its ALT (ADR-0063),
        # but its position-found binding is dropped: recorded for the counts.
        alleles = {a.allele for a in facts}
        for a in facts:
            for x in a.clinvar:
                if (
                    placed_elsewhere(placements.get(x), a.allele, alleles)
                    and x not in named[a.key].rejected
                ):
                    named[a.key] = replace(
                        named[a.key], rejected={**named[a.key].rejected, x: "clinvar"}
                    )
        out.append((facts, named))
    return out


def name_alone(
    items: Sequence[tuple[int, str, int, str, str]],
    build: str,
    *,
    clinvar: _ClinVarSource | None = None,
    identity: _IdentitySource | None = None,
    gnomad: _GnomadSource | None = None,
) -> list[tuple[AltFacts, Named]]:
    """``name_records`` for each site of one record of one real ALT, with no rsID of its own.

    Each item is (record index, chromosome, position, REF, ALT). The answer for
    each is exactly ``name_records``' for the site of that one record: the
    same facts (``site_facts``, ``with_gnomad``) and the same rule-3 name and
    rejections (``name_site``), from the same lookups, without the per-site
    loops a site of several records needs.
    """
    from allelix.utils.allele import trim_allele_pair

    if not items:
        return []
    keys = [(chrom, pos, ref.upper(), alt) for _i, chrom, pos, ref, alt in items]
    trimmed = {k: trim_allele_pair(k[1], k[2], k[3]) for k in set(keys)}
    clinvar_rows = (
        clinvar.alleles_at(set(keys), build)
        if clinvar is not None and clinvar.build_ready(build)
        else {}
    )
    identity_ready = identity is not None and identity.is_ready()
    at_loci = (
        identity.alleles_at_loci(
            build, {(k[0], t[0]) for k, t in trimmed.items()} | {(k[0], k[1]) for k in trimmed}
        )
        if identity is not None and identity_ready
        else {}
    )
    facts: list[AltFacts] = []
    for (index, _c, _p, _r, alt), k in zip(items, keys, strict=True):
        at, t_ref, t_alt = trimmed[k]
        placed = (
            _identity_placed(at_loci, k[0], k[1], k[2], alt, (at, t_ref, t_alt), True)
            if (k[0], at) in at_loci or (k[0], k[1]) in at_loci
            else ()
        )
        own = clinvar_rows.get(k)
        own_rsids = tuple(x for x in own[0] if x.startswith("rs")) if own else ()
        facts.append(
            AltFacts((index, alt), (k[0], at, t_ref, t_alt), "", (), own_rsids, placed, alone=True)
        )

    def placed_for(candidates: set[str]) -> dict[str, frozenset[Allele]]:
        if identity is None or not identity_ready or not candidates:
            return {}
        return _placements(identity, candidates, build)

    placements = placed_for({x for a in facts for x in a.clinvar if x})
    wanted = [
        i
        for i, a in enumerate(facts)
        if not (
            (
                len(set(a.clinvar)) == 1
                and not placed_elsewhere(placements.get(a.clinvar[0]), a.allele, {a.allele})
            )
            or len(a.placed) == 1
        )
    ]
    if build == "GRCh38" and gnomad is not None and gnomad.is_ready() and wanted:
        asked = {(keys[i][0], p) for i in wanted for p in (keys[i][1], facts[i].allele[1])}
        gnomad_rows = gnomad.bulk_resolve_rsids_from_positions(asked)
        # each position's rows trimmed once, in their order: what with_gnomad compares
        at_position: dict[tuple[str, int], list[tuple[tuple[int, str, str], str]]] = {}

        def rows_at(chrom: str, p: int) -> list[tuple[tuple[int, str, str], str]]:
            got = at_position.get((chrom, p))
            if got is None:
                got = at_position[(chrom, p)] = [
                    (trim_allele_pair(p, x_ref.upper(), x_alt.upper()), rsid)
                    for x_ref, x_alt, rsid in gnomad_rows.get((chrom, p), ())
                    if rsid.startswith("rs")
                ]
            return got

        for i in wanted:
            a, (chrom, pos, _ref, _alt) = facts[i], keys[i]
            target = a.allele[1:]
            found = tuple(
                dict.fromkeys(
                    rsid
                    for p in dict.fromkeys((pos, a.allele[1]))
                    for trimmed_row, rsid in rows_at(chrom, p)
                    if trimmed_row == target
                )
            )
            if found:
                a.gnomad = found
        placements = placed_for({x for a in facts for x in (*a.gnomad, *a.clinvar) if x})
    out = []
    for a in facts:
        rejected: dict[str, str] = {}
        for source, rsids in (("gnomad", a.gnomad), ("clinvar", a.clinvar)):
            for rsid in rsids:
                if placed_elsewhere(placements.get(rsid), a.allele, {a.allele}):
                    rejected.setdefault(rsid, source)
        # ClinVar's own rsID the table places only on another allele at this locus still names
        # the ALT, but its position-found binding is dropped and counted, alone as beside a
        # sibling record of that allele (ADR-0063's amendment)
        for rsid in a.clinvar:
            if _placed_beside(placements.get(rsid), a.allele):
                rejected.setdefault(rsid, "clinvar")
        clinvar_rejected = frozenset(
            x for x in a.clinvar if placed_elsewhere(placements.get(x), a.allele, {a.allele})
        )
        own_ok = [x for x in a.clinvar if x not in clinvar_rejected]
        gnomad_ok = [x for x in a.gnomad if x not in rejected]
        gnomad_ids = tuple(gnomad_ok)
        foreign = frozenset(r for r in rejected if _foreign_to(placements.get(r), a.allele))
        if own_ok and len(set(a.clinvar)) == 1:
            named = Named(
                own_ok[0], "clinvar", rejected, a.clinvar, gnomad=gnomad_ids, foreign=foreign
            )
        elif len(a.placed) == 1:
            named = Named(
                a.placed[0], "identity", rejected, a.clinvar, gnomad=gnomad_ids, foreign=foreign
            )
        elif gnomad_ok:
            named = Named(
                min(gnomad_ok, key=rsid_order),
                "gnomad",
                rejected,
                a.clinvar,
                gnomad=gnomad_ids,
                foreign=foreign,
            )
        else:
            named = Named("", "", rejected, a.clinvar, gnomad=gnomad_ids, foreign=foreign)
        named.clinvar_rejected = clinvar_rejected
        out.append((a, named))
    return out


def name_plain(
    items: Sequence[tuple[int, str, int, str, str]],
    build: str,
    *,
    clinvar: _ClinVarSource | None = None,
    identity: _IdentitySource | None = None,
    gnomad: _GnomadSource | None = None,
) -> list[Named]:
    """Each plain call's name by ``name_alone``'s rule, with only what its outputs read.

    A plain call: one record of one real ALT, no written or listed rsID, no
    other record at its position (items as ``name_alone``'s). Its outputs read
    the name and its source, ClinVar's own rsIDs for the ALT (the finding's row
    label), the rejections and gnomAD's rsIDs that survive (the whole-call
    conflict: a recovered row is the conflict only where none survives), and its
    foreign-locus marks, by the one locus rule (an rsID placed at the call's
    locus is not foreign there). The same lookups in the same order as
    ``name_alone``, which stays the full reference.
    """
    from allelix.utils.allele import trim_allele_pair

    if not items:
        return []
    keys = [(chrom, pos, ref.upper(), alt) for _i, chrom, pos, ref, alt in items]
    trimmed = {k: trim_allele_pair(k[1], k[2], k[3]) for k in set(keys)}
    clinvar_rows = (
        clinvar.alleles_at(set(keys), build)
        if clinvar is not None and clinvar.build_ready(build)
        else {}
    )
    identity_ready = identity is not None and identity.is_ready()
    at_loci = (
        identity.alleles_at_loci(
            build, {(k[0], t[0]) for k, t in trimmed.items()} | {(k[0], k[1]) for k in trimmed}
        )
        if identity is not None and identity_ready
        else {}
    )
    alleles: list[Allele] = []
    owns: list[tuple[str, ...]] = []
    placed: list[tuple[str, ...]] = []
    for (_i, _c, _p, _r, alt), k in zip(items, keys, strict=True):
        at, t_ref, t_alt = trimmed[k]
        alleles.append((k[0], at, t_ref, t_alt))
        placed.append(
            _identity_placed(at_loci, k[0], k[1], k[2], alt, (at, t_ref, t_alt), True)
            if at_loci and ((k[0], at) in at_loci or (k[0], k[1]) in at_loci)
            else ()
        )
        own = clinvar_rows.get(k)
        owns.append(tuple(x for x in own[0] if x.startswith("rs")) if own else ())

    def placed_for(candidates: set[str]) -> dict[str, frozenset[Allele]]:
        if identity is None or not identity_ready or not candidates:
            return {}
        return _placements(identity, candidates, build)

    placements = placed_for({x for o in owns for x in o if x})
    n = len(items)
    gnomads: list[tuple[str, ...]] = [()] * n
    wanted = [
        i
        for i in range(n)
        if not (
            (
                len(set(owns[i])) == 1
                and not placed_elsewhere(placements.get(owns[i][0]), alleles[i], {alleles[i]})
            )
            or len(placed[i]) == 1
        )
    ]
    if build == "GRCh38" and gnomad is not None and gnomad.is_ready() and wanted:
        asked = {(keys[i][0], p) for i in wanted for p in (keys[i][1], alleles[i][1])}
        gnomad_rows = gnomad.bulk_resolve_rsids_from_positions(asked)
        at_position: dict[tuple[str, int], list[tuple[tuple[int, str, str], str]]] = {}
        for i in wanted:
            chrom, pos = keys[i][0], keys[i][1]
            target = alleles[i][1:]
            found: dict[str, None] = {}
            for q in (pos, alleles[i][1]) if alleles[i][1] != pos else (pos,):
                rows = at_position.get((chrom, q))
                if rows is None:
                    rows = at_position[(chrom, q)] = [
                        (trim_allele_pair(q, x_ref.upper(), x_alt.upper()), rsid)
                        for x_ref, x_alt, rsid in gnomad_rows.get((chrom, q), ())
                        if rsid.startswith("rs")
                    ]
                for row, rsid in rows:
                    if row == target:
                        found[rsid] = None
            if found:
                gnomads[i] = tuple(found)
        placements = placed_for({x for i in range(n) for x in (*gnomads[i], *owns[i]) if x})
    out = []
    for i in range(n):
        allele, clin, near = alleles[i], owns[i], gnomads[i]
        rejected: dict[str, str] = {}
        if placements:
            for source, rsids in (("gnomad", near), ("clinvar", clin)):
                for rsid in rsids:
                    if placed_elsewhere(placements.get(rsid), allele, {allele}):
                        rejected.setdefault(rsid, source)
            # as ``name_alone``: a same-locus placement on another allele drops the binding
            for rsid in clin:
                if _placed_beside(placements.get(rsid), allele):
                    rejected.setdefault(rsid, "clinvar")
        clinvar_rejected = frozenset(
            x for x in clin if placed_elsewhere(placements.get(x), allele, {allele})
        )
        own_ok = [x for x in clin if x not in clinvar_rejected]
        # the gnomAD rsIDs not rejected, as ``name_alone`` keeps them: a recovered row is the
        # conflict only where none survives
        near_ok = [x for x in near if x not in rejected] if rejected else list(near)
        if own_ok and len(set(clin)) == 1:
            named = Named(own_ok[0], "clinvar", rejected, clin, gnomad=tuple(near_ok))
        elif len(placed[i]) == 1:
            named = Named(placed[i][0], "identity", rejected, clin, gnomad=tuple(near_ok))
        elif near_ok:
            named = Named(
                min(near_ok, key=rsid_order), "gnomad", rejected, clin, gnomad=tuple(near_ok)
            )
        else:
            named = Named("", "", rejected, clin)
        named.clinvar_rejected = clinvar_rejected
        named.foreign = frozenset(r for r in rejected if _foreign_to(placements.get(r), allele))
        out.append(named)
    return out


def _identity_placed(
    at_loci: Mapping[tuple[str, int], list[tuple[str, str, str]]],
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    trimmed: tuple[int, str, str],
    alone: bool,
) -> tuple[str, ...]:
    """The rsIDs the identity table places on one ALT (REF uppercase, ALT as written).

    A single-base change: the rows at its trimmed position whose own trimmed
    form is it. An indel of a record of one real ALT: the rows written as the
    record writes it at its own position, where there is one; else the rows at
    its trimmed position written as the record writes it or as its trimmed
    form, as 2.7.1 looked a padded call up (ADR-0061). An indel of a record of
    several real ALTs: the rows at its trimmed position written as it writes
    it. Nothing left-aligns.
    """
    from allelix.utils.allele import trim_allele_pair

    at, t_ref, t_alt = trimmed
    if len(t_ref) == len(t_alt) == 1:
        return tuple(
            dict.fromkeys(
                rsid
                for x_ref, x_alt, rsid in at_loci.get((chrom, at), ())
                if trim_allele_pair(at, x_ref.upper(), x_alt.upper()) == trimmed
            )
        )
    if alone:
        own = tuple(
            dict.fromkeys(
                rsid
                for x_ref, x_alt, rsid in at_loci.get((chrom, pos), ())
                if (x_ref.upper(), x_alt.upper()) == (ref, alt)
            )
        )
        if own:
            return own
    spellings = {(ref, alt), (t_ref, t_alt)} if alone else {(ref, alt)}
    return tuple(
        dict.fromkeys(
            rsid
            for x_ref, x_alt, rsid in at_loci.get((chrom, at), ())
            if (x_ref.upper(), x_alt.upper()) in spellings
        )
    )


def _placements(
    identity: _IdentitySource, rsids: set[str], build: str
) -> dict[str, frozenset[Allele]]:
    from allelix.parsers._helpers import normalize_chromosome
    from allelix.utils.allele import trim_allele_pair

    out: dict[str, set[Allele]] = {}
    for rsid, rows in identity.placements(rsids).items():
        for chrom, p37, r37, a37, p38, r38, a38 in rows:
            pos, ref, alt = (p37, r37, a37) if build == "GRCh37" else (p38, r38, a38)
            if pos and ref and alt:
                at, t_ref, t_alt = trim_allele_pair(int(pos), ref.upper(), alt.upper())
                if len(t_ref) == 1 and len(t_alt) == 1:  # single-base placements only (ADR-0061)
                    out.setdefault(rsid, set()).add(
                        (normalize_chromosome(str(chrom)), at, t_ref, t_alt)
                    )
    return {k: frozenset(v) for k, v in out.items()}
