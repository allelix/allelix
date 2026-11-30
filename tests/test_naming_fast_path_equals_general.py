"""The one-record paths give the general path's names and rejections, and the run its output.

``name_alone`` (the full reference) and ``name_plain`` (the product's path)
name a site of one plain record of one real ALT with no rsID of its own. For
every such site here, each gives ``name_records``' name, source, ClinVar rsIDs
and rejections for the site of that one record, from the same sources; facts
no consumer reads are not compared. A changed name or rejection is caught.
Whole runs with the fast path, and with every call sent through the position
lookups first, write the same report and annotated VCF. What the consumers make
of each answer is compared in ``test_plain_naming_path_differential``.
"""

from dataclasses import replace

import pytest
from revision_contract_helpers import P38, R1, R2, analyze, caches, vcf

from allelix.annotators import _resolution
from allelix.annotators.clinvar import ClinVarAnnotator
from allelix.annotators.gnomad import GnomadAnnotator
from allelix.annotators.naming_chain import RecordIn, name_alone, name_records
from allelix.annotators.rsid_identity import RsidIdentityAnnotator

R3, R4, R5 = "rs880271203", "rs880271204", "rs880271205"

# (position, REF, ALT) sites of one record each, at and around the cached rows below
SITES = [
    (P38, "G", "A"),  # ClinVar one rsID, identity one placement
    (P38, "G", "T"),  # ClinVar two rsIDs: the chain goes on
    (P38, "G", "C"),  # gnomAD only
    (P38, "GA", "G"),  # an indel the identity table writes as the record does
    (P38, "GAA", "GA"),  # the same change spelled otherwise
    (P38, "GC", "TC"),  # a padded SNV: trimmed to G>T
    (P38 + 1, "A", "T"),  # nothing at all
]


@pytest.fixture
def sources(tmp_path):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, "G", "T"), (R3, "G", "T")],
        identity=[
            (R1, P38, "G", "A"),
            (R4, P38, "GA", "G"),
            (R3, 555555, "G", "T"),  # placed elsewhere: rejected where it would name
        ],
        gnomad=[(R5, "G", "C"), (f"{R4};{R5}", "G", "T"), (R3, "G", "A")],
    )
    with (
        ClinVarAnnotator(data, builds=("GRCh37", "GRCh38")) as clinvar,
        GnomadAnnotator(data) as gnomad,
        RsidIdentityAnnotator(data) as identity,
    ):
        yield clinvar, gnomad, identity


def _both(sources, build, sites):
    clinvar, gnomad, identity = sources
    items = [(i, "1", pos, ref, alt) for i, (pos, ref, alt) in enumerate(sites)]
    fast = name_alone(items, build, clinvar=clinvar, identity=identity, gnomad=gnomad)
    general = name_records(
        [[RecordIn(i, "1", pos, ref, (alt,))] for i, (pos, ref, alt) in enumerate(sites)],
        build,
        clinvar=clinvar,
        identity=identity,
        gnomad=gnomad,
    )
    return fast, [(facts[0], named[facts[0].key]) for facts, named in general]


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_the_full_reference_gives_the_general_paths_names_and_rejections(sources, build):
    fast, general = _both(sources, build, SITES)
    assert len(fast) == len(general) == len(SITES)
    assert [_outputs(n) for _f, n in fast] == [_outputs(n) for _f, n in general]
    # the cases are not all empty: names come from ClinVar, the identity table and gnomAD
    sources_seen = {named.source for _facts, named in fast}
    if build == "GRCh38":
        assert {"clinvar", "identity", "gnomad"} <= sources_seen
        assert any(named.rejected for _facts, named in fast)


def test_a_changed_name_or_rejection_is_caught(sources):
    fast, general = _both(sources, "GRCh38", SITES)
    (_f, f_named), (_g, g_named) = fast[2], general[2]
    assert _outputs(replace(f_named, rsid="rs880271299")) != _outputs(g_named)
    rejected = next(i for i, (_f, n) in enumerate(fast) if n.rejected)
    assert _outputs(replace(fast[rejected][1], rejected={})) != _outputs(general[rejected][1])


def _run(tmp_path, monkeypatch, name, fast, final):
    monkeypatch.setattr(_resolution, "FAST_PATH", fast)
    monkeypatch.setattr(_resolution, "CHAIN_FINAL", final)
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, "G", "T"), (R3, "G", "T"), ("", P38 + 3, "C", "T")],
        identity=[(R1, P38, "G", "A"), (R3, 555555, "G", "T"), (R4, P38 + 5, "C", "A")],
        gnomad=[(R5, "G", "C"), (f"{R4};{R5}", "G", "T")],
    )
    rows = [
        (P38, ".", "G", "A", "0/1"),
        (P38 + 3, ".", "C", "T", "1/1"),
        (P38 + 5, ".", "C", "A", "0/1"),
        (P38 + 5, ".", "C", "G", "./."),
        (P38 + 7, ".", "GA", "G", "0/1"),
        (P38 + 9, R2, "C", "T", "0/1"),
    ]
    out = tmp_path / f"{name}.vcf"
    report = analyze(
        data, vcf(tmp_path / "in.vcf", rows), tmp_path / f"{name}.json", "--vcf-out", out
    )
    report.pop("generated_at", None)
    # every line but the run's own date
    lines = [ln for ln in out.read_text().splitlines() if not ln.startswith("##ALLELIX_RunDate=")]
    return report, lines


def test_whole_runs_write_the_same_report_and_vcf_on_every_path(tmp_path, monkeypatch):
    runs = {
        (fast, final): _run(tmp_path / f"{fast}-{final}", monkeypatch, "o", fast, final)
        for fast in (True, False)
        for final in (True, False)
    }
    first = runs[(False, False)]
    for key, run in runs.items():
        assert run == first, key


def _outputs(named):
    """What a plain call's outputs read of its name: the name, its source, ClinVar's own
    rsIDs (the finding's row label), the rejections (the whole-call conflict)."""
    return (named.rsid, named.source, dict(named.rejected), tuple(named.clinvar))


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_the_plain_path_gives_the_general_paths_names_and_rejections(sources, build):
    from allelix.annotators.naming_chain import name_plain

    clinvar, gnomad, identity = sources
    items = [(i, "1", pos, ref, alt) for i, (pos, ref, alt) in enumerate(SITES)]
    plain = name_plain(items, build, clinvar=clinvar, identity=identity, gnomad=gnomad)
    _fast, general = _both(sources, build, SITES)
    assert [_outputs(n) for n in plain] == [_outputs(n) for _facts, n in general]


def test_a_changed_plain_output_is_caught(sources):
    from allelix.annotators.naming_chain import name_plain

    clinvar, gnomad, identity = sources
    items = [(i, "1", pos, ref, alt) for i, (pos, ref, alt) in enumerate(SITES)]
    plain = name_plain(items, "GRCh38", clinvar=clinvar, identity=identity, gnomad=gnomad)
    _fast, general = _both(sources, "GRCh38", SITES)
    rejected = next(i for i, n in enumerate(plain) if n.rejected)
    dropped = replace(plain[rejected], rejected={})
    assert _outputs(dropped) != _outputs(general[rejected][1])
    assert _outputs(replace(plain[0], rsid="rs880271299")) != _outputs(general[0][1])
