"""The plain one-record naming path matches ``name_records`` on every output consumers read.

``name_plain`` names a site of one plain record of one real ALT with no rsID of
its own. For every site here, it gives ``name_records``' name, source, ClinVar
rsIDs and rejections from the same sources; a changed name or rejection is
caught. What consumers make of each answer is compared in
``test_plain_naming_path_differential``.
"""

from dataclasses import replace

import pytest
from revision_contract_helpers import P38, R1, R2, analyze, caches, vcf

from allelix.annotators import _resolution
from allelix.annotators.clinvar import ClinVarAnnotator
from allelix.annotators.gnomad import GnomadAnnotator
from allelix.annotators.naming_chain import RecordIn, name_plain, name_records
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
    plain = name_plain(items, build, clinvar=clinvar, identity=identity, gnomad=gnomad)
    general = name_records(
        [[RecordIn(i, "1", pos, ref, (alt,))] for i, (pos, ref, alt) in enumerate(sites)],
        build,
        clinvar=clinvar,
        identity=identity,
        gnomad=gnomad,
    )
    return plain, [named[facts[0].key] for facts, named in general]


def _outputs(named):
    """What a plain call's outputs read of its name: the name, its source, ClinVar's own
    rsIDs (the finding's row label), the rejections (the whole-call conflict)."""
    return (named.rsid, named.source, dict(named.rejected), tuple(named.clinvar))


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_the_plain_path_gives_the_general_paths_names_and_rejections(sources, build):
    plain, general = _both(sources, build, SITES)
    assert len(plain) == len(general) == len(SITES)
    assert [_outputs(n) for n in plain] == [_outputs(n) for n in general]
    sources_seen = {named.source for named in plain}
    if build == "GRCh38":
        assert {"clinvar", "identity", "gnomad"} <= sources_seen
        assert any(named.rejected for named in plain)


def test_a_changed_plain_output_is_caught(sources):
    plain, general = _both(sources, "GRCh38", SITES)
    rejected = next(i for i, n in enumerate(plain) if n.rejected)
    dropped = replace(plain[rejected], rejected={})
    assert _outputs(dropped) != _outputs(general[rejected])
    assert _outputs(replace(plain[0], rsid="rs880271299")) != _outputs(general[0])


def _run(tmp_path, monkeypatch, name, use_cache):
    if not use_cache:
        monkeypatch.setattr(_resolution.BatchLookups, "of", classmethod(lambda cls, s: s))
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
    lines = [ln for ln in out.read_text().splitlines() if not ln.startswith("##ALLELIX_RunDate=")]
    return report, lines


def test_whole_runs_write_the_same_report_and_vcf_with_and_without_batch_cache(
    tmp_path, monkeypatch
):
    with monkeypatch.context() as m:
        cached = _run(tmp_path / "cached", m, "o", True)
    with monkeypatch.context() as m:
        direct = _run(tmp_path / "direct", m, "o", False)
    assert cached == direct
