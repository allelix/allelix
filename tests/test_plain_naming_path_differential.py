"""The plain-call naming path equals the full reference path and the general path, call by call.

On every case of the naming sweep (the fast cases here, all of them in the
slow test) and on the one-record sites of ``test_naming_fast_path_equals_general``,
``plain_naming_differential.differences`` names each plain call by the
product's path, by the full reference and by the general path, from fresh
sources each, and finds no difference; no call the general path names as one
plain record is missed or taken wrongly. A product path that drops a
rejection, a ClinVar rsID or a call, or names wrongly, is caught.
"""

from __future__ import annotations

from dataclasses import replace

import pytest
from naming_chain_model import as_case, scenarios
from plain_naming_differential import calls, differences
from revision_contract_helpers import P38
from test_naming_chain_sweep import FAST, build

from allelix.annotators.clinvar import ClinVarAnnotator
from allelix.annotators.gnomad import GnomadAnnotator
from allelix.annotators.naming_chain import name_plain
from allelix.annotators.rsid_identity import RsidIdentityAnnotator


def _opener(data, stack):
    def open_sources():
        return tuple(
            stack.enter_context(s)
            for s in (
                ClinVarAnnotator(data, builds=("GRCh37", "GRCh38")),
                GnomadAnnotator(data),
                RsidIdentityAnnotator(data),
            )
        )

    return open_sources


def _case(tmp_path, monkeypatch, sc, plain=name_plain):
    import contextlib

    case = as_case(sc)
    data, source = build(tmp_path, monkeypatch, case)
    with contextlib.ExitStack() as stack:
        sample = "S1" if case.other_gt else None  # as the sweep selects S1
        return differences(
            calls(source, case.build, sample), case.build, _opener(data, stack), plain=plain
        )


@pytest.mark.parametrize("sc", FAST, ids=[s.key for s in FAST])
def test_the_plain_path_equals_the_reference_on_the_sweeps_fast_cases(tmp_path, monkeypatch, sc):
    counts, witnesses = _case(tmp_path, monkeypatch, sc)
    assert witnesses == []
    assert counts["differ"] == counts["missed"] == counts["taken wrongly"] == 0
    # the flanking records at 100001 and 999991 are plain calls of every case
    assert counts["plain"] >= 2


@pytest.mark.slow
@pytest.mark.parametrize("sc", scenarios(), ids=[s.key for s in scenarios()])
def test_the_plain_path_equals_the_reference_on_the_whole_sweep(tmp_path, monkeypatch, sc):
    _counts, witnesses = _case(tmp_path, monkeypatch, sc)
    assert witnesses == []


def _wrong(change):
    def plain(items, build, **sources):
        names = name_plain(items, build, **sources)
        return [change(n) for n in names]

    return plain


@pytest.mark.parametrize(
    "change",
    [
        pytest.param(
            lambda n: replace(n, rsid=n.rsid + "9" if n.rsid else "rs880271299"), id="name"
        ),
        pytest.param(
            lambda n: replace(n, source="identity" if n.source != "identity" else "gnomad"),
            id="source",
        ),
        pytest.param(lambda n: replace(n, clinvar=(*n.clinvar, "rs880271298")), id="clinvar row"),
        pytest.param(
            lambda n: replace(n, rejected={**n.rejected, "rs880271297": "gnomad"}), id="rejection"
        ),
    ],
)
def test_a_wrong_plain_output_is_caught(tmp_path, monkeypatch, change):
    counts, witnesses = _case(tmp_path, monkeypatch, FAST[0], plain=_wrong(change))
    assert counts["differ"] >= 1 and witnesses


def test_a_dropped_rejection_is_caught(tmp_path):
    import contextlib

    from revision_contract_helpers import P38, caches, vcf
    from test_naming_fast_path_equals_general import R1, R2, R3, R4, R5

    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, "G", "T"), (R3, "G", "T")],
        identity=[(R1, P38, "G", "A"), (R4, P38, "GA", "G"), (R3, 555555, "G", "T")],
        gnomad=[(R5, "G", "C"), (f"{R4};{R5}", "G", "T"), (R3, "G", "A")],
    )
    # G>T alone at its position: ClinVar's R2 and R3, R3 placed elsewhere and rejected
    rows = [(P38, ".", "G", "T", "0/1")]
    source = vcf(tmp_path / "in.vcf", rows)
    with contextlib.ExitStack() as stack:
        variants = calls(source, "GRCh38")
        counts, witnesses = differences(variants, "GRCh38", _opener(data, stack))
        assert witnesses == [] and counts["plain"] >= 3
        assert counts["with a rejection"] >= 1
        dropped, _ = differences(
            calls(source, "GRCh38"),
            "GRCh38",
            _opener(data, stack),
            plain=_wrong(lambda n: replace(n, rejected={})),
        )
    assert dropped["differ"] == counts["with a rejection"]


def test_a_dropped_call_is_caught(tmp_path, monkeypatch):
    counts, witnesses = _case(
        tmp_path,
        monkeypatch,
        FAST[0],
        plain=lambda items, build, **s: name_plain(items[1:], build, **s),
    )
    assert counts["differ"] >= 1 and witnesses[0]["kind"] == "length"


# ----- the named controls: each case alone at its own position -----

C1, C2, C3, C4 = "rs880271211", "rs880271212", "rs880271213", "rs880271214"
I1, I2, I3, I4, I5, I6 = (f"rs88027122{i}" for i in range(1, 7))
G7, G8, L9, L10 = "rs880271237", "rs880271238", "rs880271239", "rs880271240"
CASES = {
    # identity names G>A; ClinVar has two rsIDs on it, and a ClinVar row for G>T carries I1
    "label": P38 + 100,
    "rejected ClinVar, identity recovers": P38 + 200,
    "whole-call conflict": P38 + 300,
    "no source": P38 + 400,
    "two placements": P38 + 500,
    "written frame before trimmed": P38 + 600,
    "joined gnomAD": P38,
    "listed (general path)": P38 + 700,
}


def _controls(tmp_path):
    from revision_contract_helpers import caches, vcf

    at = CASES
    data = caches(
        tmp_path / "data",
        clinvar=[
            (C1, at["label"], "G", "A"),
            (C2, at["label"], "G", "A"),
            (I1, at["label"], "G", "T"),
            (C3, at["rejected ClinVar, identity recovers"], "G", "A"),
            (C4, at["whole-call conflict"], "G", "A"),
            (L9, at["listed (general path)"], "G", "A"),
        ],
        identity=[
            (I1, at["label"], "G", "A"),
            (C3, 555555, "G", "A"),
            (I2, at["rejected ClinVar, identity recovers"], "G", "A"),
            (C4, 555556, "G", "A"),
            (I3, at["two placements"], "G", "A"),
            (I4, at["two placements"], "G", "A"),
            (I5, at["written frame before trimmed"], "CGAT", "CGA"),
            (I6, at["written frame before trimmed"] + 2, "AT", "A"),
        ],
        gnomad=[(f"{G8};{G7}", "G", "C")],
    )
    rows = [
        (at["joined gnomAD"], ".", "G", "C", "0/1"),
        (at["label"], ".", "G", "A", "0/1"),
        (at["rejected ClinVar, identity recovers"], ".", "G", "A", "0/1"),
        (at["whole-call conflict"], ".", "G", "A", "0/1"),
        (at["no source"], ".", "G", "A", "0/1"),
        (at["two placements"], ".", "G", "A", "0/1"),
        (at["written frame before trimmed"], ".", "CGAT", "CGA", "0/1"),
        (at["listed (general path)"], f"{L9};{L10}", "G", "A", "0/1"),
    ]
    return vcf(tmp_path / "in.vcf", rows), data


def _run_controls(tmp_path, plain=name_plain):
    import contextlib

    source, data = _controls(tmp_path)
    trace: list = []
    with contextlib.ExitStack() as stack:
        counts, witnesses = differences(
            calls(source, "GRCh38"), "GRCh38", _opener(data, stack), plain=plain, trace=trace
        )
    return counts, witnesses, {x["pos"]: x for x in trace}


def test_the_named_controls_name_as_ruled_and_the_paths_agree(tmp_path):
    counts, witnesses, by = _run_controls(tmp_path)
    assert witnesses == [], witnesses
    at = CASES
    g = {name: by[pos]["general"] for name, pos in at.items() if pos in by}
    # the listed record is not plain: the general path names it, its counters are read
    assert at["listed (general path)"] not in by and counts["fallback"] >= 1
    assert (g["label"].rsid, g["label"].source, set(g["label"].clinvar)) == (
        I1,
        "identity",
        {C1, C2},
    )
    labels = by[at["label"]]["seen"]["plain"]["labels"]
    # I1 is a ClinVar rsID at the locus (G>T's row): G>A's rows keep their own rsIDs
    assert labels[(C1, "clinvar+name")] == C1 and labels[(C2, "clinvar+name")] == C2
    r = g["rejected ClinVar, identity recovers"]
    assert (r.rsid, r.source, r.rejected) == (I2, "identity", {C3: "clinvar"})
    c = by[at["whole-call conflict"]]["seen"]["plain"]["call"]
    assert c[2] is True and g["whole-call conflict"].rejected == {C4: "clinvar"}
    assert g["no source"].rsid == "" and g["two placements"].rsid == ""
    assert g["written frame before trimmed"].rsid == I5
    j, lazy = g["joined gnomAD"], by[at["joined gnomAD"]]["plain"]
    assert (j.rsid, j.source) == (G7, "gnomad")
    # the plain path keeps gnomAD's surviving rsIDs, as the general path does: its whole-call
    # conflict check reads them (a recovered row is the conflict only where none survives)
    assert j.gnomad and lazy.gnomad == j.gnomad


def test_the_listed_control_has_counter_records(tmp_path):
    import contextlib

    from allelix.annotators import _resolution
    from allelix.reports._pipeline import _listed_records

    source, data = _controls(tmp_path)
    variants = calls(source, "GRCh38")
    with contextlib.ExitStack() as stack:
        clinvar, gnomad, identity = _opener(data, stack)()
        _resolution.resolve_batch(variants, clinvar=clinvar, gnomad=gnomad, identity=identity)
    listed = [v for v in variants if v.position == CASES["listed (general path)"]]
    assert listed and _listed_records(listed[0]), "the general-path control reaches the counters"


@pytest.mark.parametrize(
    "case,change",
    [
        pytest.param(
            "label", lambda n: replace(n, clinvar=n.clinvar[:1]), id="a ClinVar rsID dropped"
        ),
        pytest.param(
            "whole-call conflict", lambda n: replace(n, rejected={}), id="a rejection dropped"
        ),
        pytest.param(
            "rejected ClinVar, identity recovers",
            lambda n: replace(n, rejected={k: "gnomad" for k in n.rejected}),
            id="a rejection's reason changed",
        ),
        pytest.param("joined gnomAD", lambda n: replace(n, rsid=G8), id="the other joined member"),
        pytest.param(
            "two placements",
            lambda n: replace(n, rsid=I3, source="identity"),
            id="an ambiguous name chosen",
        ),
        pytest.param(
            "written frame before trimmed",
            lambda n: replace(n, rsid=I6),
            id="the trimmed frame's row",
        ),
    ],
)
def test_a_wrong_control_is_caught_by_what_the_consumers_make_of_it(tmp_path, case, change):
    pos = CASES[case]

    def plain(items, build, **sources):
        return [
            change(n) if item[2] == pos else n
            for item, n in zip(items, name_plain(items, build, **sources), strict=True)
        ]

    counts, witnesses, _by = _run_controls(tmp_path, plain=plain)
    assert counts["differ"] == 1 and [w["pos"] for w in witnesses] == [pos]
