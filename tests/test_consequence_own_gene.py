"""A finding's gene effects use its named genes; VCF entries keep every transcript."""

import contextlib
import sqlite3
from dataclasses import replace

import pytest
from test_consequence_integration_contract import _custom_data, _run, _summary
from test_csq_writer_contract import Genome, _entries, _line, _transcripts

from allelix.annotators.transcripts import TranscriptAnnotator
from allelix.consequence.cache import write_dropped
from allelix.models import Annotation
from allelix.reports._pipeline import _stamp_consequences

BUILDS = ("GRCh37", "GRCh38")


def _models(*, first_select=True):
    template = _transcripts()[1]
    specs = [
        ("OTHER", "MANE_Select", 100),
        ("FIRST", "MANE_Plus_Clinical", 202),
        ("SECOND", "MANE_Select", 301),
        ("SECOND", "MANE_Plus_Clinical", 302),
    ]
    if first_select:
        specs.append(("FIRST", "MANE_Select", 201))
    return [
        replace(
            template,
            transcript=f"ENST{n:011}.1",
            gene_id=f"ENSG{n // 100:011}.1",
            symbol=gene,
            mane_status=status,
        )
        for gene, status, n in specs
    ]


def _ready(tmp_path, monkeypatch, build, *, models=None, spans=True):
    return _custom_data(
        tmp_path,
        monkeypatch,
        build,
        transcripts=_models() if models is None else models,
        genome=Genome(),
        spans=[("1", 101, 109, "ENSG_SYNTHETIC", "protein_coding")] if spans else [],
    )


def _annotation(gene, *, source="clinvar", alt="A", position=104, ref="G"):
    return Annotation(
        source=source,
        rsid="rs880280901",
        significance=f"{source}_synthetic",
        category="clinical" if source == "clinvar" else "trait",
        magnitude=3.0,
        description="Synthetic finding",
        attribution="Synthetic source",
        genotype_match="AG",
        gene=gene,
        alt=alt,
        locus=("1", position),
        locus_ref=ref,
    )


def _stamp(data, build, annotations):
    with contextlib.closing(TranscriptAnnotator(data, build=build)) as annotator:
        assert annotator.cache_status(build).ready
        summary = _stamp_consequences(annotations, annotator, build, mt_rcrs=True)
    assert summary is not None
    return summary.to_dict()


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize(
    "gene,has_effect",
    [("SYNTHETIC", False), ("", False), ("OTHER;SYNTHETIC", True), ("SYNTHETIC|OTHER", True)],
)
def test_cli_never_substitutes_an_unnamed_overlap_but_vcf_keeps_it(
    tmp_path, monkeypatch, build, gene, has_effect
):
    from allelix.annotators.clinvar import clinvar_db_filename
    from allelix.databases.cache_state import (
        integrity_stamp_path,
        sha256_file,
        write_integrity_stamp,
    )

    retained = _models()[0]
    data = _ready(tmp_path, monkeypatch, build, models=[retained])
    with contextlib.closing(sqlite3.connect(data / clinvar_db_filename(build))) as conn, conn:
        conn.execute("UPDATE clinvar_variants SET gene=?", (gene,))
    tx_db = data / f"transcripts.{build}.sqlite"
    with contextlib.closing(sqlite3.connect(tx_db)) as conn, conn:
        write_dropped(conn, [(t.transcript, t.symbol, "rna_differs") for t in _transcripts()])
    import json

    stamp_data = json.loads(integrity_stamp_path(tx_db).read_text(encoding="utf-8"))
    write_integrity_stamp(
        tx_db, sha256=sha256_file(tx_db), source_sha256=stamp_data["source_sha256"]
    )
    report, text, records, _, _ = _run(tmp_path / "run", data, build, [_line(alt="A", gt="0/1")])
    findings = [a for a in report["annotations"] if a["source"] == "clinvar"]
    assert len(findings) == 1 and findings[0]["gene"] == gene
    effect = findings[0]["consequence"]
    if has_effect:
        assert effect is not None and effect["symbol"] == "OTHER"
        assert effect["other_entries"] == []
    else:
        assert effect is None, "An overlapping gene is not a substitute for the finding's gene"
    summary = _summary(report)
    assert summary["alleles"] == 1
    assert summary["with_consequence"] == int(has_effect)
    assert summary["no_mane_transcript"] == int(not has_effect)
    row = next(row for row in records if row[1] == "104")
    entries = _entries(text, row)
    assert {(e["SYMBOL"], e["Feature"], e["Allele"]) for e in entries} == {
        ("OTHER", retained.transcript, "A")
    }, "VCF CSQ must still describe the retained overlapping transcript"


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("source", ["clinvar", "gwas"])
@pytest.mark.parametrize("in_gene_span", [False, True])
def test_empty_gene_is_null_and_count_uses_gene_spans(
    tmp_path, monkeypatch, build, source, in_gene_span
):
    data = _ready(tmp_path, monkeypatch, build, spans=in_gene_span)
    annotation = _annotation("", source=source)
    summary = _stamp(data, build, [annotation])
    assert annotation.consequence is None
    assert summary["alleles"] == 1 and summary["with_consequence"] == 0
    assert summary["no_mane_transcript"] == int(in_gene_span)


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize(
    "gene,expected_main,allowed",
    [
        ("FIRST", 201, {201, 202}),
        ("SECOND;FIRST", 301, {201, 202, 301, 302}),
        ("FIRST|SECOND", 201, {201, 202, 301, 302}),
        (" SECOND ; FIRST | SECOND ", 301, {201, 202, 301, 302}),
        ("ABSENT;SECOND", 301, {301, 302}),
        ("SECOND|ABSENT", 301, {301, 302}),
        ("first", None, set()),
        ("first|SECOND", 301, {301, 302}),
        ("ABSENT;MISSING", None, set()),
    ],
)
def test_named_gene_order_case_and_membership_control_json_entries(
    tmp_path, monkeypatch, build, gene, expected_main, allowed
):
    data = _ready(tmp_path, monkeypatch, build)
    annotation = _annotation(gene)
    summary = _stamp(data, build, [annotation])
    if expected_main is None:
        assert annotation.consequence is None
    else:
        effect = annotation.consequence
        assert effect is not None
        assert effect["transcript"] == f"ENST{expected_main:011}.1"
        entries = [effect, *effect["other_entries"]]
        ids = [e["transcript"] for e in entries]
        assert set(ids) == {f"ENST{n:011}.1" for n in allowed}
        assert len(ids) == len(allowed), "Repeated named symbols must not duplicate entries"
        assert all(e["symbol"] in {"FIRST", "SECOND"} for e in entries)
    assert summary["no_mane_transcript"] == int(expected_main is None)
    assert summary["with_consequence"] == int(expected_main is not None)


@pytest.mark.parametrize("build", BUILDS)
def test_first_named_genes_plus_precedes_next_genes_select(tmp_path, monkeypatch, build):
    data = _ready(tmp_path, monkeypatch, build, models=_models(first_select=False))
    annotation = _annotation("FIRST;SECOND")
    summary = _stamp(data, build, [annotation])
    effect = annotation.consequence
    assert effect is not None and effect["transcript"] == "ENST00000000202.1"
    assert effect["mane"] == "plus_clinical"
    assert {e["transcript"] for e in effect["other_entries"]} == {
        "ENST00000000301.1",
        "ENST00000000302.1",
    }
    assert summary["no_mane_transcript"] == 0 and summary["with_consequence"] == 1


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("reverse", [False, True])
def test_missing_own_gene_counts_unique_alts_across_findings_and_sources(
    tmp_path, monkeypatch, build, reverse
):
    data = _ready(tmp_path, monkeypatch, build)
    annotations = [
        _annotation("MISSING", source=source, alt=alt)
        for source in ("clinvar", "gwas")
        for alt in ("A", "A", "C")
    ]
    annotations.append(_annotation("FIRST", alt="A"))
    if reverse:
        annotations.reverse()
    summary = _stamp(data, build, annotations)
    assert all(a.consequence is None for a in annotations if a.gene == "MISSING")
    assert all(a.consequence is not None for a in annotations if a.gene == "FIRST")
    assert summary["alleles"] == 2
    assert summary["no_mane_transcript"] == 2, "Count ALTs, not findings, conditions or sources"
    assert summary["with_consequence"] == 1


@pytest.mark.parametrize("build", BUILDS)
def test_reference_mismatch_is_not_relabelled_as_missing_transcript(tmp_path, monkeypatch, build):
    data = _ready(tmp_path, monkeypatch, build)
    annotation = _annotation("FIRST", ref="T")
    summary = _stamp(data, build, [annotation])
    assert annotation.consequence is None
    assert summary["ref_mismatches"] == 1
    assert summary["no_mane_transcript"] == 0 and summary["with_consequence"] == 0
