"""Forward conflict checks leave definite readings and non-odds rows alone."""

import contextlib
import sqlite3

import pytest
from revision_contract_helpers import P37, P38, R1, caches

from allelix.annotators import get_annotators
from allelix.models import Variant


def _run(data, build, pos, alleles):
    sources = get_annotators(
        data,
        gwas_filter_traits=False,
        switched_off=frozenset(
            {"clinvar", "pharmgkb", "snpedia", "cadd", "alphamissense", "transcripts"}
        ),
    )
    try:
        source = next(s for s in sources if s.name == "gwas")
        call = Variant(R1, "1", pos, *alleles, build=build, ref="G")
        rows = source.annotate(call)
        return rows, source.run_counts()
    finally:
        for source in sources:
            source.close()


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("rare", [False, True])
@pytest.mark.parametrize("carried", [False, True])
def test_complementary_rows_after_rare_third_allele_reading(tmp_path, build, pos, rare, carried):
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "G", "A"), (R1, P38, "G", "T")],
        gnomad=[(R1, "G", "A"), (R1, "G", "T")],
        gwas=[(R1, "A"), (R1, "T")],
    )
    with contextlib.closing(sqlite3.connect(data / "gnomad.sqlite")) as con, con:
        con.execute(
            "UPDATE gnomad_frequencies SET af=?,af_popmax=? WHERE alt='T'",
            (0.0001 if rare else 0.01,) * 2,
        )
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as con, con:
        con.execute(
            "UPDATE gwas_associations SET or_beta=1.3,ci_text='[1.1-1.5]',"
            "mapped_trait_uri='http://example.org/same'"
        )
    rows, counts = _run(data, build, pos, ("A", "T") if carried else ("G", "A"))
    assert {a.alt for a in rows} == ({"A"} if rare and not carried else set())
    assert counts.get("forward_conflict", 0) == 0
    assert counts.get("both_fit", 0) == (0 if rare and not carried else 2)


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("effect,ci", [(0.8, "[0.6-0.9]"), (2.0, "increase")])
def test_non_odds_raising_row_never_votes_in_runtime_guard(tmp_path, build, pos, effect, ci):
    data = caches(tmp_path / "data", identity=[(R1, P38, "G", "A")], gwas=[(R1, "A"), (R1, "G")])
    with contextlib.closing(sqlite3.connect(data / "gwas.sqlite")) as con, con:
        con.execute(
            "UPDATE gwas_associations SET or_beta=1.3,ci_text='[1.1-1.5]',"
            "mapped_trait_uri='http://example.org/same'"
        )
        con.execute(
            "UPDATE gwas_associations SET or_beta=?,ci_text=? WHERE risk_allele='G'", (effect, ci)
        )
    rows, counts = _run(data, build, pos, ("G", "A"))
    assert rows
    assert counts.get("forward_conflict", 0) == 0
