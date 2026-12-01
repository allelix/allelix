"""An independent model of the single naming chain, from a case's construction and source rows
alone.

It reads no product code. Each case (``Case``) is one site on chr1, REF G, at ``SITE[build]``: one
or more records (``Rec``: ID column, ALT field, GT, FILTER and sample quality), the identity
table's rows, ClinVar's rows at the site (with their own rsID or none), gnomAD's rows (GRCh38
positions only), and the GWAS Catalog's rows. Names are per (record index, real ALT): a merged
record's ALTs share its ID column, a pair's records each have their own. A symbolic ALT
(``<NON_REF>``, ``<*>``) or ``*`` is no ALT of these rules.

Rejection (step 0) is per candidate and ALT: an rsID is rejected for an ALT when the identity
table places it only on other loci (at no placement this locus) or on another ALT of the site,
and not on this ALT; an rsID the table does not place, or places at the site on an allele no
record has (with or without another locus), is not rejected. A
written or listed rsID rejected for its ALT names nothing for that ALT, ClinVar's own row
included. A ClinVar row's own rsID the identity table places at another locus names nothing, on a
record of one real ALT or several; one placed only on another ALT of the site still names its ALT
at a site of several ALTs (ADR-0063), and on a plain single-ALT record is rejected like any other
candidate.

Conflict (per record and ALT: rejection belongs to a source and an ALT, so a pair's other record
keeps its own call, and a record of several ALTs is decided per ALT as its split form, its other
called ALT keeping its name and findings; the call is the whole-call conflict where every ALT it
calls is): a called ALT is the conflict where its single written rsID is placed at another locus
and rejected for every one of its own ALTs; or every rsID of its ID column is rejected for the ALT,
one of them placed at another locus; or ClinVar's own rsID on the ALT is placed at another locus
(and not on this ALT) and no written or listed rsID survives to name the call (one that names
another ALT of the record names that ALT only, never this one), or that rsID is itself one of the
record's rejected written or listed rsIDs; or a recovered (gnomAD) row on the ALT, none of whose
rsIDs survives, has one placed at another locus, and no other name names the call (a surviving
written or listed rsID, the table's placement, ClinVar's own valid rsID). The identity table's own
placement of another rsID on the ALT does not save the call from ClinVar's own foreign rsID. This
holds for a record of one real ALT or several, alone, beside records that call nothing, or beside
another called record. A written rsID placed on one of a merged record's ALTs is that ALT's name,
never a conflict; an rsID placed only on another ALT of the site is no conflict.

By construction (the one locus rule): an rsID is foreign to a call only where none of its
placements is at the call's locus; placed here on another ALT of the site, it is rejected for
this ALT and the call is kept; placed here only on an allele no record has, it is neither
rejected nor foreign. A record of several ALTs is decided ALT by ALT as its copied-ID split form,
each ALT as its own one-ALT record with the same ID column, so no rsID that names another ALT of
the record exempts this one. The GWAS Catalog reads a risk allele on the forward strand of an
rsID's one locus, so an rsID the table places at two loci has no GWAS finding.

An ALT whose record carries one real ALT, plain or beside other records at its position, is named
by rule 3, as 2.7.1 named it: its written rsID that is not rejected (beside other ALTs, and that no
other ALT's placement or ClinVar own rsID carries), else its first listed rsID that is not
rejected, as on a plain record; else ClinVar's own rsID, else exactly one placement, else gnomAD's
(rule 2's order), else none. The ALTs of a record of several real ALTs are named by rule 2: the
first of their ClinVar own rsID; their identity placements, the written rsID if among them, else
the first listed among them, else the lowest-numbered; only where nothing is placed, their gnomAD
rsIDs in that order; the written rsID unless another ALT's placement or ClinVar own rsID carries
it, gnomAD's rows binding nothing away; none. Neither depends on the genotype or FILTER.

ClinVar findings (per called, passing, non-conflict ALT with ClinVar rows; distinct rsIDs, one
finding each):
- an ALT of a record of several real ALTs: each row under its own rsID if it has a usable one,
  else under the ALT's name;
- an ALT whose record carries one real ALT (2.7.1's row rule): under each row's own rsID where the
  call's name is among ClinVar's rsIDs at the locus, else every row under the call's name. Only
  these findings (and ALLELIX_CLINVAR) take a row's label; CSQ always shows the ALT's name.

GWAS (rows with a risk allele): per call and distinct name of its called ALTs, a row of that name
whose risk allele, read on the forward strand of the identity table's placement of the name at
this locus, the call carries; no placement at this locus, no finding.

Listed counters, per input record whose ID column is a list (several rsIDs, or any list on a record
of several real ALTs), that passes and whose own GT calls one of its ALTs: ``listed_rsid_unbound``
counts its listed rsIDs (once each) that nothing binds to the record. One rule for plain and
split records: a listed rsID is bound by an identity placement on one of the record's real ALTs,
called or not; by ClinVar's own exact row or gnomAD's exact row for one of them, carrying the same
rsID unrejected, whichever source chose the ALT's name; or by the chain's name for a called ALT
from a source other than the list. A name chosen from the list alone binds nothing (rule 3's
first listed rsID is still unbound, as formats.md says), and the same rsID on another ALT of the
site does not bind this record. ``listed_rsid_unnamed`` counts the record when none of its called
ALTs has a name.
"""

from __future__ import annotations

import itertools
import re
from dataclasses import dataclass, field

SITE = {"GRCh38": 777201, "GRCh37": 777101}
P38 = SITE["GRCh38"]
R1, R2, R3 = "rs880271201", "rs880271202", "rs880271203"
RX = "rs880271209"
G0 = "rs880271207"
G9 = "rs880271208"
ELSEWHERE = 555555
A, T = "A", "T"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def number(rsid: str) -> int:
    return int(rsid[2:])


def symbolic(alt: str) -> bool:
    return alt == "*" or alt.startswith("<")


@dataclass(frozen=True)
class Rec:
    """One input record at the site: its ID column, ALT field, GT, FILTER and sample quality."""

    id: str
    alts: str
    gt: str
    filt: str = "PASS"
    quality: str = "pass"  # "pass", "FT" (its FT says LowQual) or "GQ" (GQ 5)

    def real(self) -> list[str]:
        return [a for a in self.alts.split(",") if not symbolic(a)]

    def passing(self) -> bool:
        return self.filt == "PASS" and self.quality == "pass"

    def slots(self) -> list[str]:
        return re.split(r"[/|]", self.gt)

    def called(self) -> list[str]:
        """Its real ALTs its own GT calls, in GT order, where it passes."""
        if not self.passing():
            return []
        alts = self.alts.split(",")
        out = []
        for i in self.slots():
            alt = alts[int(i) - 1] if i.isdigit() and int(i) > 0 else ""
            if alt and not symbolic(alt) and alt not in out:
                out.append(alt)
        return out


@dataclass(frozen=True)
class Case:
    """One site, as constructed: its records and every source's rows."""

    key: str
    cell: str
    records: tuple[Rec, ...]
    identity: tuple[tuple[str, int, str, str], ...] = ()  # (rsid, pos38, ref, alt); GRCh37: -100
    identity_wired: bool = True
    clinvar: tuple[tuple[str, str], ...] = ()  # (own rsID or "", ALT) at the site
    gnomad: tuple[tuple[str, str, str], ...] = ()  # (rsid, ref, alt) at P38
    gwas: tuple[tuple[str, str], ...] = ()  # (rsid, risk allele)
    build: str = "GRCh38"
    other_gt: str = ""  # a second sample's GT for every record ("" for one sample)
    fmt: str = "GT"  # "GT" or "GT:GQ:DP" (GQ 99 and DP 30 unless the record's quality says)

    @property
    def pos(self) -> int:
        return SITE[self.build]


# ----- the v2 scenarios (B's 512 and their controls), as one producer of cases -----

# The identity table's rows: (rsid, pos38, ref, alt); at P38, REF G, the rsID is on that ALT.
IDENTITY = {
    "i_A1": [(R1, P38, "G", A)],
    "i_A1_T23": [(R1, P38, "G", A), (R3, P38, "G", T), (R2, P38, "G", T)],
    "i_A1_T3_Xel": [(R1, P38, "G", A), (R3, P38, "G", T), (RX, ELSEWHERE, "C", "G")],
    "i_off": [],
}
# Controls beyond B's 512.
CONTROL_IDENTITY = {
    "i_A1_Xel": [(R1, P38, "G", A), (RX, ELSEWHERE, "C", "G")],  # RX elsewhere, nothing on T
    "i_T3": [(R3, P38, "G", T)],  # only T placed (a written R3 on a merged record is T's)
    "i_A1_Tf": [
        (R1, P38, "G", A),
        (R3, P38, "G", "C"),
    ],  # R3 at the site on C, which no record has
    # the one locus rule: R1 placed at the call's locus (on A) and at another locus (on T), so
    # never foreign here; or R1 on A here and R2 only on T elsewhere
    "i_A1_T1el": [(R1, P38, "G", A), (R1, ELSEWHERE, "G", T)],
    "i_A1_T2el": [(R1, P38, "G", A), (R2, ELSEWHERE, "G", T)],
}
# gnomAD rows: (rsid, ref, alt) at P38 (a GC>TC row is the same trimmed G>T, a second cache key).
GNOMAD = {"g_none": [], "g_T2": [(R2, "G", T)], "g_TX": [(RX, "G", T)], "g_T0": [(G0, "G", T)]}
CONTROL_GNOMAD = {
    "g_T09": [
        (G9, "G", T),
        (G0, "GC", "TC"),
    ],  # a gnomAD tie on T: two rsIDs, the lower-numbered G0
    "g_T1": [(R1, "G", T)],  # gnomAD names T by R1, which the identity table places on A (sibling)
}
# The ID column of the record carrying T.
IDS = [".", R3, f"{R3};{R2}", RX]
# shape: records as (ID of this record, or None for the scenario's T id; ALTs; GT)
SHAPES = {
    "m01": [(None, "A,T", "0/1")],
    "m02": [(None, "A,T", "0/2")],
    "m12": [(None, "A,T", "1/2")],
    "m00": [(None, "A,T", "0/0")],
    "pair": [(R1, "A", "1/0"), (None, "T", "0/1")],
    "pairdot": [(".", "A", "1/0"), (None, "T", "0/1")],
    "halves": [(".", "A", "0/1"), (None, "T", "0/1")],
    "single": [(None, "T", "0/1")],
}
# Three records at one position: a called T, beside A and C records that call nothing. A
# gVCF's T beside <NON_REF> is read before the next record at its position; the C record
# read third (or second), at 0/0, ./. or filtered, is still one of the site's ALTs.
THREE = {
    "gvcf3": [(None, "T,<NON_REF>", "0/1"), (".", "A", "0/0"), (".", "C", "0/0")],
    "gvcf3c2": [(None, "T,<NON_REF>", "0/1"), (".", "C", "0/0"), (".", "A", "0/0")],
    "gvcf3nc": [(None, "T,<NON_REF>", "0/1"), (".", "A", "0/0"), (".", "C", "./.")],
    "gvcf3flt": [(None, "T,<NON_REF>", "0/1"), (".", "A", "0/0"), (".", "C", "0/1", "LowQual")],
    "plain3": [(None, "T", "0/1"), (".", "A", "0/0"), (".", "C", "0/0")],
}
SHAPES.update(THREE)
# A homozygous, phased or haploid call on the merged record, beside a record at its position that
# calls nothing (a no-call, or a filtered record of a third ALT), in either order: the call is
# named by the ALT it carries, never by the merged record's whole ALT field.
HOMOZYGOUS = {
    "m22nc": [(None, "A,T", "2/2"), (".", "A", "./.")],
    "m22pnc": [(None, "A,T", "2|2"), (".", "A", "./.")],
    "m2hnc": [(None, "A,T", "2"), (".", "A", "./.")],
    "nc_m22": [(".", "T", "./."), (None, "A,T", "2/2")],
    "m11nc": [(None, "A,T", "1/1"), (".", "T", "./.")],
    "m11flt": [(None, "A,T", "1/1"), (".", "C", "0/1", "LowQual")],
    "flt_m22p": [(".", "C", "0/1", "LowQual"), (None, "A,T", "2|2")],
}
SHAPES.update(HOMOZYGOUS)
# The T call alone on its record, beside records of another ALT that call nothing: the
# identity guard reads the call as its record alone would (the whole-call conflict where
# ClinVar's own T row names an rsID the table places elsewhere).
UNCALLED_SIBLING = {
    "t_beside_00": [(None, "T", "0/1"), (".", "A", "0/0")],
    "t_beside_nc": [(None, "T", "0/1"), (".", "A", "./.")],
    "t_beside_flt": [(None, "T", "0/1"), (".", "A", "0/1", "LowQual")],
    "00_beside_t": [(".", "A", "0/0"), (None, "T", "0/1")],
    # the passing homozygote or haploid call, kept whole beside a no-call or filtered record
    "t11_beside_nc": [(None, "T", "1/1"), (".", "A", "./.")],
    "flt_beside_t11p": [(".", "A", "0/1", "LowQual"), (None, "T", "1|1")],
    "t1_beside_nc": [(None, "T", "1"), (".", "A", "./.")],
}
SHAPES.update(UNCALLED_SIBLING)
GWAS = [(R1, A), (R2, T), (R3, T), (RX, T), (G0, T), (G9, T)]


def identity_rows(name: str) -> list:
    return {**IDENTITY, **CONTROL_IDENTITY}[name]


def gnomad_rows(name: str) -> list:
    return {**GNOMAD, **CONTROL_GNOMAD}[name]


@dataclass(frozen=True)
class Scenario:
    identity: str
    gnomad: str
    t_id: str
    shape: str
    gt_variant: str = "as_shape"  # as_shape, 0/0, ./., or filter
    clinvar_own: tuple[tuple[str, str], ...] = ()  # ClinVar rows with their own rsID: (rsid, ALT)
    cell: str = "b512"  # the coverage cell this scenario belongs to
    other_gt: str = (
        ""  # a second sample's GT for every record ("" for one sample); S1 is always selected
    )

    @property
    def key(self) -> str:
        own = ",".join(f"{r}@{a}" for r, a in self.clinvar_own) or "-"
        other = f"|S2={self.other_gt}" if self.other_gt else ""
        parts = (
            self.cell,
            self.identity,
            self.gnomad,
            self.t_id,
            self.shape,
            self.gt_variant,
            own,
        )
        return "|".join(parts) + other

    def records(self) -> list[tuple[str, str, str, str]]:
        """(ID, ALTs, GT, FILTER) per record, in file order."""
        out = []
        for rid, alts, gt, *own_filter in SHAPES[self.shape]:
            filt = own_filter[0] if own_filter else "PASS"
            if self.gt_variant in ("0/0", "./."):
                gt = self.gt_variant
            elif self.gt_variant == "filter":
                filt = "LowQual"
            out.append((self.t_id if rid is None else rid, alts, gt, filt))
        return out

    def case(self) -> Case:
        rows = identity_rows(self.identity)
        return Case(
            key=self.key,
            cell=self.cell,
            records=tuple(Rec(r, a, g, f) for r, a, g, f in self.records()),
            identity=tuple(rows),
            identity_wired=bool(rows),
            clinvar=(("", A), ("", T), *self.clinvar_own),
            gnomad=tuple(gnomad_rows(self.gnomad)),
            gwas=tuple(GWAS),
            other_gt=self.other_gt,
        )


def scenarios() -> list[Scenario]:
    """B's 512 runs in their own cell; then the genotype/FILTER variants and the named controls."""
    prod = itertools.product
    two = [
        s for s in SHAPES if s not in THREE and s not in HOMOZYGOUS and s not in UNCALLED_SIBLING
    ]
    out = [Scenario(i, g, d, s) for i, g, d, s in prod(IDENTITY, GNOMAD, IDS, two)]
    out += [
        Scenario(i, g, d, s, v, cell=f"variant {v}")
        for i, g, d, s in prod(IDENTITY, GNOMAD, IDS, two)
        for v in ("0/0", "./.", "filter")
        if not (s == "m00" and v == "0/0")
    ]
    shapes4 = ("m02", "m00", "pairdot", "single")
    out += [
        Scenario(i, g, d, s, "as_shape", ((R2, T),), cell="clinvar own row")
        for i, g, d, s in prod(
            ("i_A1", "i_A1_T23"), ("g_none", "g_T0"), (".", R3), ("m02", "pair", "single")
        )
    ]
    out += [
        Scenario("i_A1_Xel", g, d, s, v, cell="gnomad rejected elsewhere")
        for g, d, s, v in prod(("g_TX", "g_T0"), (".", R3), shapes4, ("as_shape", "filter"))
    ]
    out += [
        Scenario(i, "g_T09", d, s, v, cell="gnomad tie")
        for i, d, s, v in prod(
            ("i_A1", "i_off"), (".", G9, f"{G9};{G0}"), shapes4, ("as_shape", "0/0")
        )
    ]
    out += [
        Scenario("i_A1", "g_T1", d, s, v, cell="gnomad sibling rejected")
        for d, s, v in prod((".", R3), (*shapes4, "m12", "pair"), ("as_shape", "filter"))
    ]
    out += [
        Scenario("i_A1_T23", "g_none", d, s, "as_shape", cell="listed order")
        for d, s in prod((f"{R2};{R3}", f"{R3};{R2}"), ("m02", "pairdot", "single"))
    ]
    out += [
        Scenario(
            "i_A1", "g_none", f"rs880271204;{R3}", s, "as_shape", cell="listed first unplaced"
        )
        for s in ("m02", "single")
    ]
    out += [
        Scenario(
            "i_A1_T3_Xel",
            g,
            f"{RX};{R3}",
            s,
            "as_shape",
            ((RX, T),),
            cell="rejected listed vs own row",
        )
        for g, s in prod(("g_none",), ("m02", "pairdot", "single"))
    ]
    out += [
        Scenario(
            "i_A1_T3_Xel",
            "g_TX",
            ".",
            s,
            "as_shape",
            ((RX, T),),
            cell="position-found own row exception",
        )
        for s in ("m02", "pairdot", "single")
    ]
    out += [
        Scenario("i_A1_T23", "g_T0", ".", s, "as_shape", cell="selected sample", other_gt=o)
        for s, o in prod(("m01", "m02", "pairdot", "single"), ("1/1", "0/0"))
    ]
    out += [
        Scenario("i_T3", g, R3, s, v, cell="merged written placed on its called ALT")
        for g, s, v in prod(("g_none", "g_T0"), ("m01", "m02", "m12"), ("as_shape", "0/0"))
    ]
    out += [
        Scenario("i_A1_Tf", g, d, s, "as_shape", cell="same-locus foreign allele")
        for g, d, s in prod(("g_none", "g_T0"), (".", R3), ("m02", "pairdot", "halves", "single"))
    ]
    # R3 written on T: placed on the C record read later, it is rejected for T
    out += [
        Scenario(i, g, d, s, "as_shape", cell="three records")
        for i, g, d, s in prod(("i_A1_Tf", "i_A1"), ("g_none", "g_T0"), (".", R3), THREE)
    ]
    out += [
        Scenario(i, g, d, s, "as_shape", cell="homozygous merged beside an uncalled record")
        for i, g, d, s in prod(
            ("i_A1", "i_A1_T23", "i_off"), ("g_none", "g_T2"), (".", R3), HOMOZYGOUS
        )
    ]
    out += [
        Scenario(
            "i_A1_T3_Xel", g, d, s, "as_shape", ((RX, T),), cell="guard beside an uncalled record"
        )
        for g, d, s in prod(("g_none", "g_T0"), (".", R3), UNCALLED_SIBLING)
    ]
    # a merged record is decided per ALT, as its split form: T's only name RX, gnomAD's row or
    # ClinVar's own row, is placed at another locus, so T alone is the conflict and A keeps R1
    out += [
        Scenario("i_A1_Xel", g, ".", s, "as_shape", own, cell="merged decided per ALT")
        for (g, own), s in prod(
            (("g_TX", ()), ("g_none", ((RX, T),))), ("m12", "pairdot", "halves")
        )
    ]
    # its split form copies the ID column to each record: the written R1 names A only and never
    # saves T, whose own name fails, so T is the conflict, merged and split alike
    out += [
        Scenario("i_A1_Xel", g, R1, s, "as_shape", own, cell="merged reads as its copied-ID split")
        for (g, own), s in prod((("g_TX", ()), ("g_none", ((RX, T),))), ("m12", "pair"))
    ]
    # the one locus rule, decided by the copied-ID split form: R1 written on the merged record,
    # its pair and T alone; or R1;R2 listed on the merged record
    out += [
        Scenario("i_A1_T1el", "g_none", R1, s, "as_shape", cell="one locus rule")
        for s in ("m12", "m01", "m02", "pair", "single")
    ]
    out += [
        Scenario("i_A1_T2el", "g_none", f"{R1};{R2}", s, "as_shape", cell="one locus rule")
        for s in ("m12", "m02")
    ]
    return out


# ----- the model -----


def as_case(x) -> Case:
    return x if isinstance(x, Case) else x.case()


@dataclass
class Site:
    """The facts of one case, as the model reads them."""

    case: Case
    placed: dict[str, list[str]] = field(default_factory=dict)  # ALT -> rsIDs placed on it
    elsewhere: set[str] = field(default_factory=set)  # rsIDs placed at another locus
    here: set[str] = field(default_factory=set)  # rsIDs placed at this locus, on any allele
    gnomad: dict[str, list[str]] = field(default_factory=dict)
    gnomad_all: dict[str, list[str]] = field(default_factory=dict)  # the same rows
    clinvar_own: dict[str, list[str]] = field(default_factory=dict)
    alts: set[str] = field(default_factory=set)  # the site's real ALTs, every record's

    @classmethod
    def of(cls, case) -> Site:
        case = as_case(case)
        s = cls(case)
        s.alts = {a for r in case.records for a in r.real()}
        if case.identity_wired:
            for rsid, pos, ref, alt in case.identity:
                if pos == P38:
                    s.here.add(rsid)
                if pos == P38 and ref == "G":
                    s.placed.setdefault(alt, []).append(rsid)
                else:
                    s.elsewhere.add(rsid)
        if case.build == "GRCh38":
            for rsid, ref, alt in case.gnomad:
                while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
                    ref, alt = ref[:-1], alt[:-1]  # GC>TC is the trimmed G>T
                if ref == "G":
                    s.gnomad.setdefault(alt, []).append(rsid)
                    s.gnomad_all.setdefault(alt, []).append(rsid)
        for rsid, alt in case.clinvar:
            if rsid:
                s.clinvar_own.setdefault(alt, []).append(rsid)
        return s

    def rejected_for(self, rsid: str, alt: str) -> bool:
        if rsid in self.placed.get(alt, []):
            return False
        on_site = any(rsid in self.placed.get(o, []) for o in self.alts if o != alt)
        return self.foreign(rsid) or on_site

    def foreign(self, rsid: str) -> bool:
        """The one locus rule: placed, and at no placement this locus."""
        return rsid in self.elsewhere and rsid not in self.here

    def placement_here(self, rsid: str) -> str | None:
        """The ALT the identity table places the rsID on at this locus, or None."""
        for alt, rsids in self.placed.items():
            if rsid in rsids:
                return alt
        return None


def _ordered(names: list[str], written: str, listed: list[str]) -> str:
    if written in names:
        return written
    first = [x for x in listed if x in names]
    return first[0] if first else min(names, key=number)


def written_and_listed(rid: str, multi_alt: bool) -> tuple[str, list[str]]:
    """A record's one written rsID, or its listed ones (a list names no ALT by itself)."""
    if ";" not in rid:
        return (rid if rid.startswith("rs") else ""), []
    rs = list(dict.fromkeys(x for x in rid.split(";") if x.startswith("rs")))
    if multi_alt or len(rs) > 1:
        return "", rs
    return (rs[0] if rs else ""), []


def several(case) -> bool:
    """A site of several real ALTs (rule 2), else a plain single-ALT record (rule 3)."""
    return len(Site.of(case).alts) > 1


def _facts(case: Case, site: Site, alt: str, rec: Rec) -> dict:
    written, listed = written_and_listed(rec.id, len(rec.real()) > 1)
    struck = {x for x in [written, *listed] if x and site.rejected_for(x, alt)}
    # ClinVar's own rsID the identity table places at another locus names nothing, anywhere
    own = [x for x in site.clinvar_own.get(alt, []) if x not in struck and not site.foreign(x)]
    if not several(case):
        own = [x for x in own if not site.rejected_for(x, alt)]
    return {
        "written": "" if written in struck else written,
        "listed": [x for x in listed if x not in struck],
        "own": own,
        "placed": site.placed.get(alt, []),
        "gnomad": [x for x in site.gnomad.get(alt, []) if not site.rejected_for(x, alt)],
    }


def sources(case) -> dict[tuple[int, str], str]:
    """Which rule named each (record, ALT): written, listed, clinvar, identity, gnomad or ""."""
    return _name(as_case(case))[1]


def names(case) -> dict[tuple[int, str], str]:
    """Each (record index, real ALT)'s one name."""
    return _name(as_case(case))[0]


def _name(case: Case) -> tuple[dict, dict]:
    site = Site.of(case)
    recs = case.records
    every = [(i, alt) for i, r in enumerate(recs) for alt in r.real()]
    out, why = {}, {}

    def bound(rsid: str, alt: str) -> bool:
        """Another ALT's placement or ClinVar own rsID carries the rsID."""
        return any(
            rsid in site.placed.get(o, []) + site.clinvar_own.get(o, [])
            for _j, o in every
            if o != alt
        )

    for i, alt in every:
        f = _facts(case, site, alt, recs[i])
        alone = len(recs[i].real()) == 1
        if not several(case) or alone:
            # rule 3; beside other ALTs, a written or listed rsID another ALT's placement or
            # ClinVar own rsID carries names nothing here
            free = not several(case)
            written = f["written"] if free or not bound(f["written"], alt) else ""
            listed = [x for x in f["listed"] if free or not bound(x, alt)]
            if written:
                out[(i, alt)], why[(i, alt)] = written, "written"
            elif listed:
                out[(i, alt)], why[(i, alt)] = listed[0], "listed"
            elif f["own"] and len(set(site.clinvar_own.get(alt, []))) == 1:
                # ClinVar names it only where exactly one distinct rsID is on the ALT
                out[(i, alt)], why[(i, alt)] = f["own"][0], "clinvar"
            elif len(f["placed"]) == 1:
                out[(i, alt)], why[(i, alt)] = f["placed"][0], "identity"
            elif f["gnomad"]:
                out[(i, alt)] = _ordered(f["gnomad"], f["written"], f["listed"])
                why[(i, alt)] = "gnomad"
            else:
                out[(i, alt)], why[(i, alt)] = "", ""
        elif f["own"]:
            out[(i, alt)], why[(i, alt)] = f["own"][0], "clinvar"
        elif f["placed"]:
            out[(i, alt)] = _ordered(f["placed"], f["written"], f["listed"])
            why[(i, alt)] = "identity"
        elif f["gnomad"]:
            out[(i, alt)] = _ordered(f["gnomad"], f["written"], f["listed"])
            why[(i, alt)] = "gnomad"
        elif f["written"]:
            ok = not bound(f["written"], alt)
            out[(i, alt)], why[(i, alt)] = (f["written"], "written") if ok else ("", "")
        else:
            out[(i, alt)], why[(i, alt)] = "", ""
    return out, why


def joined(case) -> bool:
    """Two passing single-ALT records whose GTs each call their ALT in the other's empty slot."""
    case = as_case(case)
    recs = case.records
    if len(recs) != 2 or not all(len(r.real()) == 1 and r.called() for r in recs):
        return False
    one = [{k for k, x in enumerate(r.slots()) if x == "1"} for r in recs]
    return len(one[0]) == len(one[1]) == 1 and not one[0] & one[1]


def calls(case) -> list[tuple[list[int], list[str]]]:
    """Each call the case gives: (its records, the ALTs it calls)."""
    case = as_case(case)
    if joined(case):
        return [([0, 1], [case.records[0].called()[0], case.records[1].called()[0]])]
    return [([i], r.called()) for i, r in enumerate(case.records) if r.called()]


def conflict_records(case) -> set[int]:
    """Records whose call is a whole-call conflict: every ALT it calls is the conflict."""
    case = as_case(case)
    bad = conflict_alts(case)
    return {
        i
        for i, r in enumerate(case.records)
        if r.called() and all((i, a) in bad for a in r.called())
    }


def conflict_alts(case) -> set[tuple[int, str]]:
    """(record, called ALT) pairs that are the conflict (see the module docstring).

    A record of several ALTs is decided per ALT, as its split form: only a failing ALT is the
    conflict, and a written or listed rsID that names another ALT the record calls survives.
    """
    case = as_case(case)
    site = Site.of(case)
    why = sources(case)
    out = set()
    for i, rec in enumerate(case.records):
        written, listed = written_and_listed(rec.id, len(rec.real()) > 1)
        ids = [x for x in (written, *listed) if x]
        for alt in rec.called():
            # a surviving written or listed rsID names the call, the first one that survives
            # (one that names another ALT of the record names that ALT only, never this one)
            survives = any(not site.rejected_for(x, alt) for x in ids)
            if (
                # decided as the record's copied-ID split form: this ALT's one-ALT record
                # a single written rsID foreign to the call (the one locus rule), rejected for
                # this ALT
                (written and site.foreign(written) and site.rejected_for(written, alt))
                # every rsID of the ID column rejected for this ALT, one of them foreign
                or (
                    ids
                    and all(site.rejected_for(x, alt) for x in ids)
                    and any(site.foreign(x) for x in ids)
                )
                # ClinVar's own rsID on the ALT, foreign, that is one of the record's own
                # rejected rsIDs (case 3)
                or any(
                    site.foreign(x) and site.rejected_for(x, alt) and x in ids
                    for x in site.clinvar_own.get(alt, [])
                )
                # ClinVar's own rsID on the ALT placed at another locus, or a recovered (gnomAD)
                # row none of whose rsIDs survives, one of them at another locus, with no written
                # or listed rsID left to name the call; a recovered row only where no other name
                # (the table's placement, ClinVar's own valid rsID) names it
                or (
                    not survives
                    and (
                        any(
                            site.foreign(x) and site.rejected_for(x, alt)
                            for x in site.clinvar_own.get(alt, [])
                        )
                        or (
                            any(
                                site.foreign(x) and site.rejected_for(x, alt)
                                for x in site.gnomad_all.get(alt, [])
                            )
                            and all(
                                site.rejected_for(x, alt) for x in site.gnomad_all.get(alt, [])
                            )
                            and why.get((i, alt)) not in ("identity", "clinvar")
                        )
                    )
                )
            ):
                out.add((i, alt))
    return out


def clinvar_findings(case, index: int, alt: str, name: str) -> list[str]:
    """The ClinVar finding rsIDs (distinct, sorted) of record ``index``'s called ALT ``alt``."""
    case = as_case(case)
    site = Site.of(case)
    rows = [r for r, a in case.clinvar if a == alt]
    if not rows:
        return []
    rec = case.records[index]
    written, listed = written_and_listed(rec.id, len(rec.real()) > 1)
    struck = {x for x in [written, *listed] if x and site.rejected_for(x, alt)}
    if not several(case) or len(rec.real()) == 1:
        # a record of one real ALT, plain or beside others: 2.7.1's row rule
        locus = {x for xs in site.clinvar_own.values() for x in xs}
        if name and name in locus:
            return sorted({r if r and r not in struck else name for r in rows})
        return [name]
    return sorted({r if r and r not in struck else name for r in rows})


def gwas_findings(case) -> list[tuple[str, str]]:
    """(risk allele read forward, rsID) per GWAS finding, with multiplicity."""
    case = as_case(case)
    site = Site.of(case)
    named = names(case)
    conflict = conflict_alts(case)
    out = []
    for recs, alts in calls(case):
        # rejection belongs to a source and an ALT: a conflict ALT gives nothing, and the other
        # ALTs of the call, in its record or another, keep theirs
        owners = {alt: i for i in recs for alt in case.records[i].called()}
        alts = [a for a in alts if (owners[a], a) not in conflict]
        for n in dict.fromkeys(named[(owners[a], a)] for a in alts):
            on = site.placement_here(n) if n else None
            if on is None or n in site.elsewhere:
                # the GWAS Catalog reads a risk allele on the forward strand of the rsID's one
                # locus: an rsID the table places at two loci has none, so no row is assessed
                continue
            forward = {"G", on}
            for g, risk in case.gwas:
                read = risk if risk in forward else COMPLEMENT[risk]
                if g == n and read in forward and read in alts:
                    out.append((read, n))
    return out


def counters(case) -> tuple[int, int]:
    """(listed_rsid_unnamed, listed_rsid_unbound) of the case."""
    case = as_case(case)
    site = Site.of(case)
    named, why = _name(case)
    conflict = conflict_records(case)
    unnamed = unbound = 0
    for i, rec in enumerate(case.records):
        _written, listed = written_and_listed(rec.id, len(rec.real()) > 1)
        if not listed or not rec.called() or i in conflict:
            # a whole-call conflict counts no listed counter
            continue
        mine = rec.called()
        unnamed += not any(named[(i, a)] for a in mine)
        # one rule for every record, plain or split: a listed rsID is bound by an identity
        # placement on one of the record's ALTs, or by a source other than the list: ClinVar's
        # or gnomAD's own exact row for one of them, or the chain's name for a called ALT from
        # any source but the list. Which listed rsID the list chose binds nothing by itself.
        given = {named[(i, a)] for a in mine if why[(i, a)] not in ("listed", "")} | {
            x
            for a in rec.real()
            for x in (*site.clinvar_own.get(a, []), *site.gnomad.get(a, []))
            if x and not site.rejected_for(x, a)
        }
        unbound += sum(
            not any(n in site.placed.get(a, []) for a in rec.real()) and n not in given
            for n in listed
        )
    return unnamed, unbound


def stamp_exempt(case, index: int, alt: str) -> bool:
    """A name never written into the ID column: ClinVar's own rsID placed elsewhere (ADR-0063)."""
    case = as_case(case)
    n = names(case)[(index, alt)]
    return sources(case)[(index, alt)] == "clinvar" and Site.of(case).rejected_for(n, alt)
