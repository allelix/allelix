"""Every setting of the naming paths writes what the naming sweep expects.

The three switches: ``FAST_PATH`` (the plain path names a plain call),
``CHAIN_FINAL`` (the chain alone sets a plain call's rsID, the position
lookups skipped) and the batch lookups (``BatchLookups``: off, each source
is asked directly). Each of the eight settings runs the sweep's fast cases
through analyze --vcf-out, the reread, extract and export plink, every
surface checked against the model (``run_case``); the slow test runs the
whole sweep with all three off, the furthest setting from the product's.
"""

from __future__ import annotations

import itertools

import pytest
from naming_chain_model import scenarios
from test_naming_chain_sweep import FAST, run_case

from allelix.annotators import _resolution

SETTINGS = list(itertools.product((True, False), repeat=3))


def _set(monkeypatch, fast, final, cache):
    monkeypatch.setattr(_resolution, "FAST_PATH", fast)
    monkeypatch.setattr(_resolution, "CHAIN_FINAL", final)
    if not cache:
        monkeypatch.setattr(
            _resolution.BatchLookups, "of", classmethod(lambda cls, source: source)
        )


@pytest.mark.parametrize(
    "fast,final,cache", SETTINGS, ids=[f"fast={a}-final={b}-cache={c}" for a, b, c in SETTINGS]
)
@pytest.mark.parametrize("sc", FAST, ids=[s.key for s in FAST])
def test_every_path_setting_writes_what_the_sweep_expects(
    tmp_path, monkeypatch, sc, fast, final, cache
):
    _set(monkeypatch, fast, final, cache)
    assert run_case(tmp_path, monkeypatch, sc) == []


def test_the_cache_switch_reaches_resolution(monkeypatch):
    _set(monkeypatch, True, True, False)
    source = object()
    assert _resolution.BatchLookups.of(source) is source


@pytest.mark.slow
@pytest.mark.parametrize("sc", scenarios(), ids=[s.key for s in scenarios()])
def test_the_whole_sweep_with_every_path_off(tmp_path, monkeypatch, sc):
    _set(monkeypatch, False, False, False)
    assert run_case(tmp_path, monkeypatch, sc) == []


# The returned API result too: every setting gives run_analysis's VCF write inputs, the
# recovered rsIDs among them, exactly as the product's setting does (the CLI's outputs alone
# did not observe them, since they also carry the CSQ names).
API_INPUTS = {
    "plain call ClinVar names": [("2", 1000, ".", "G", "A", "0/1")],
    "merged record": [("2", 1000, ".", "G", "A,T", "1/2")],
    "split pair": [("2", 1000, ".", "G", "A", "1/0"), ("2", 1000, ".", "G", "T", "0/1")],
    "written rsID kept": [("2", 1000, "rs900227001", "G", "A", "0/1")],
}


def _api_inputs(tmp_path, rows):
    from sibling_naming_caches import caches

    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.parsers.vcf import VcfParser
    from allelix.reports._pipeline import run_analysis

    data = caches(
        tmp_path / "data",
        clinvar=[("rs900227001", "2", 1100, "G", "A"), ("rs900227002", "2", 1100, "G", "T")],
    )
    src = tmp_path / "input.vcf"
    src.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=2,length=243199373>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        + "".join(f"{c}\t{p}\t{i}\t{r}\t{a}\t50\tPASS\t.\tGT\t{g}\n" for c, p, i, r, a, g in rows)
    )
    result = run_analysis(
        src,
        VcfParser(),
        [ClinVarAnnotator(data)],
        build_override="GRCh37",
        collect_vcf_write_inputs=True,
    )
    wi = result.vcf_write_inputs
    return (dict(wi.recovered_rsids), dict(wi.record_recovered), dict(wi.csq_names))


@pytest.mark.parametrize("shape", list(API_INPUTS))
def test_every_path_setting_returns_the_same_recovered_names(tmp_path, monkeypatch, shape):
    seen = {}
    for fast, final, cache in SETTINGS:
        with monkeypatch.context() as m:
            _set(m, fast, final, cache)
            seen[(fast, final, cache)] = _api_inputs(
                tmp_path / f"{fast}-{final}-{cache}", API_INPUTS[shape]
            )
    product = seen[(True, True, True)]
    assert all(v == product for v in seen.values()), seen
    if shape == "plain call ClinVar names":
        assert product[0] == {("2", 1000, "G", "A"): "rs900227001"}, product
