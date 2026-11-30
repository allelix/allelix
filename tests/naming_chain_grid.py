"""The split-site naming grid's 1,048 cases, as cases of the naming-chain model.

The grid crosses a merged record (``1/2``; ``0/1``), a bcftools pair (``1/0`` + ``0/1``), a vt pair
(``1/.`` + ``./1``) and halves (``0/1`` + ``0/1``) with the ID shapes (``IDS``), the identity table
on, off or partial, the sibling's quality, both record orders, both builds (stated subsets) and
ClinVar's rows; three further families add a merged record read as half calls beside a rejected
sibling, one called real ALT beside a symbolic or ``*`` ALT, and a listed single-ALT record. Each
case is built with its records, IDs, GTs, FILTER and sample quality, record order and build,
ClinVar's rows, the identity table's placements and the GWAS rows. ``grid_keys`` lists every case
as (family, parameters), in a fixed order, so the set can be checked one to one.
"""

from __future__ import annotations

import itertools

from naming_chain_model import P38, R1, R2, R3, A, Case, Rec, T
from revision_contract_helpers import P37

FMT = "GT:GQ:DP"
GRID_GWAS = ((R1, A), (R2, T), (R3, T))

IDS = {
    "two_listed": (f"{R1};{R2}", f"{R1};{R2}"),
    "own_listed_and_single": (f"{R1};{R2}", R3),
    "one_each": (R1, R2),
    "none": (".", "."),
    # one listed name on a multi-ALT record (merged only): still a list
    "one_listed_dot": (f"{R1};.", None),
    "one_listed_twice": (f"{R1};{R1}", None),
}
IDENTITY = {
    "on": {R1: "A", R2: "T", R3: "T"},
    "off": {},
    "partial_a": {R1: "A"},
    "partial_t": {R2: "T"},
}
ENCODINGS = {
    "merged_full": ("1/2", None),
    "merged_a": ("0/1", None),
    "bcftools_full": ("1/0", "0/1"),
    "vt_full": ("1/.", "./1"),
    "halves": ("0/1", "0/1"),
}
SIBLING = ("pass", "FILTER", "FT", "GQ", "nocall", "refmissing")
# ClinVar's rows: (rsID or "", ALT) per row; "own" rows carry their own rsID
CLINVAR = {
    "null_both": (("", "A"), ("", "T")),
    "null_t_only": (("", "T"),),
    "own_both": ((R1, "A"), (R2, "T")),
    "own_t_only": ((R2, "T"),),
}


def _main_params() -> list[tuple]:
    out = []
    for build, enc, ids, ident, sib, reverse, rows in itertools.product(
        ("GRCh38", "GRCh37"), ENCODINGS, IDS, IDENTITY, SIBLING, (False, True), CLINVAR
    ):
        merged = enc.startswith("merged")
        if merged and (sib != "pass" or reverse or ids == "own_listed_and_single"):
            continue  # a merged record has no sibling, one order and one ID column
        if not merged and IDS[ids][1] is None:
            continue  # a one-name list is a list only on a multi-ALT record
        if build == "GRCh37" and (ident not in ("on", "partial_a") or sib not in ("pass", "GQ")):
            continue  # GRCh37: a stated subset, to bound the run time
        if sib == "refmissing" and enc != "halves":
            continue  # a 0/. sibling is a half-call shape
        if rows != "null_both" and (
            build != "GRCh38" or sib not in ("pass", "FILTER") or ident not in ("on", "off")
        ):
            continue  # the ClinVar-row axis: a stated subset, to bound the run time
        out.append((build, enc, ids, ident, sib, reverse, rows))
    return out


CASES = _main_params()
BUILDS = [("GRCh38", P38), ("GRCh37", P37)]


def _product(*axes) -> list[tuple]:
    return [sum(combo, ()) for combo in itertools.product(*axes)]


def _sibling(rec: Rec, sib: str) -> Rec:
    if sib == "FILTER":
        return Rec(rec.id, rec.alts, rec.gt, "LowQual")
    if sib in ("FT", "GQ"):
        return Rec(rec.id, rec.alts, rec.gt, quality=sib)
    if sib == "nocall":
        return Rec(rec.id, rec.alts, "./.")
    if sib == "refmissing":
        return Rec(rec.id, rec.alts, "0/.")
    return rec


def _main(c: tuple) -> Case:
    build, enc, ids, ident, sib, reverse, rows = c
    placed = {
        r: a for r, a in IDENTITY[ident].items() if r != R3 or ids == "own_listed_and_single"
    }
    id_a, id_t = IDS[ids]
    gt_a, gt_t = ENCODINGS[enc]
    if gt_t is None:
        records = [Rec(id_a, "A,T", gt_a)]
    else:
        records = [Rec(id_a, "A", gt_a), _sibling(Rec(id_t, "T", gt_t), sib)]
        if reverse:
            records.reverse()
    return Case(
        key="grid main|" + "-".join(map(str, c)),
        cell="grid main",
        records=tuple(records),
        identity=tuple((r, P38, "G", a) for r, a in placed.items()),
        identity_wired=bool(placed),
        clinvar=tuple(CLINVAR[rows]),
        gwas=GRID_GWAS,
        build=build,
        fmt=FMT,
    )


def _merged_as_halves(c: tuple) -> Case:
    build, _pos, order, ident = c
    placed = {r: a for r, a in IDENTITY[ident].items() if r != R3}
    listed = f"{R1};{R2}" if order == (A, T) else f"{R2};{R1}"
    return Case(
        key="grid merged read as half calls|" + "-".join(map(str, c)),
        cell="grid merged read as half calls",
        records=(Rec(listed, ",".join(order), "1/2"), Rec(".", "C", "0/1", "LowQual")),
        identity=tuple((r, P38, "G", a) for r, a in placed.items()),
        identity_wired=bool(placed),
        clinvar=(("", A), ("", T)),
        gwas=((R1, A), (R2, T)),
        build=build,
        fmt=FMT,
    )


def _one_called_real(c: tuple) -> Case:
    build, _pos, other, gt, written = c
    return Case(
        key="grid one called real ALT|" + "-".join(map(str, c)),
        cell="grid one called real ALT",
        records=(Rec(written, f"A,{other}", gt),),
        identity=((R1, P38, "G", A),),
        clinvar=(("", A),),
        gwas=((R1, A),),
        build=build,
        fmt=FMT,
    )


def _listed_single(c: tuple) -> Case:
    build, _pos, which = c
    identity = {"first": ((R1, P38, "G", A),), "second": ((R2, P38, "G", A),), "fallback": ()}
    return Case(
        key="grid listed single-ALT record|" + "-".join(map(str, c)),
        cell="grid listed single-ALT record",
        records=(Rec(f"{R1};{R2}", "A", "0/1"),),
        identity=identity[which],
        identity_wired=bool(identity[which]),
        clinvar=(("", A),),
        gwas=((R1, A), (R2, A)),
        build=build,
        fmt=FMT,
    )


MAIN = "test_split_site_names_follow_their_own_records"
SIDE = {
    "test_a_merged_record_read_as_half_calls_names_each_alt_by_its_own": (
        _merged_as_halves,
        _product(BUILDS, [((A, T),), ((T, A),)], [("on",), ("off",)]),
    ),
    "test_one_called_real_alt_is_named_and_stamped_as_a_single_alt_record": (
        _one_called_real,
        _product(
            BUILDS,
            [("<NON_REF>", "0/1"), ("<*>", "0/1"), ("*", "1/2")],
            [(".",), (R1,), (f"{R1};{R2}",)],
        ),
    ),
    "test_a_listed_single_alt_record_keeps_its_list_and_its_name": (
        _listed_single,
        _product(BUILDS, [("first",), ("second",), ("fallback",)]),
    ),
}


def grid_keys() -> list[tuple[str, tuple]]:
    """Every grid case, as (family, its parameters); the family names are the grid's test names."""
    out = [(MAIN, c) for c in CASES]
    for name, (_build, params) in SIDE.items():
        out += [(name, c) for c in params]
    return out


def grid_cases() -> list[tuple[str, tuple, Case]]:
    """(family, its parameters, the model case) for every grid case, in grid order."""
    return [(n, c, _main(c) if n == MAIN else SIDE[n][0](c)) for n, c in grid_keys()]
