"""Gene-effect reports distinguish absent evidence, unique ALTs and VCF records.

The fixtures are synthetic. Only the download transport is replaced; analysis,
cache reads, consequence calling, diffing and report writers run normally.
"""

import contextlib
import copy
import gzip
import hashlib
import json
import sqlite3
from dataclasses import replace

import pytest
from click.testing import CliRunner
from test_csq_writer_contract import (
    HEADER,
    PLUS,
    RS_A,
    SELECT,
    _clinical,
    _data,
    _entries,
    _line,
    _transcripts,
)
from test_transcript_download_integrity import _api, _close, _new, _payloads, _transport

BUILDS = ("GRCh37", "GRCh38")
EFFECT = {"terms": ["missense_variant"], "hgvsp": "p.Glu2Lys"}


def _run(root, data, build, rows=None, *, previous=None, source=None):
    from allelix.cli import main

    root.mkdir()
    if source is None:
        source = root / "input.vcf"
        source.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">\n'
            '##FILTER=<ID=LowQual,Description="Synthetic rejection">\n'
            + HEADER
            + "\n".join(
                [
                    *(rows if rows is not None else [_line()]),
                    _line(alt="G", pos=108, ref="A", gt="0/1"),
                ]
            )
            + "\n"
        )
    output, report_path = root / "annotated.vcf", root / "report.json"
    args = [
        "analyze",
        str(source),
        "--build",
        build.lower(),
        "--data-dir",
        str(data),
        "--no-update",
        "--include-benign",
        "--min-magnitude",
        "0",
        "--output",
        str(report_path),
        "--vcf-out",
        str(output),
    ]
    if previous is not None:
        old = root / "previous.json"
        old.write_text(json.dumps(previous))
        args.extend(["--diff", str(old)])
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, (result.output, repr(result.exception))
    text = output.read_text()
    records = [line.split("\t") for line in text.splitlines() if line and line[0] != "#"]
    return json.loads(report_path.read_text()), text, records, result.output, output


def _summary(report):
    assert "consequence" in report["input"], "The input must state its gene-effect scope"
    assert report["input"]["consequence"] is not None, "The fixture's build has ready caches"
    return report["input"]["consequence"]


def _stats(text):
    lines = [s for s in text.splitlines() if s.startswith("##ALLELIX_CSQ_STATS=")]
    assert len(lines) == 1, "Exactly one final CSQ statistics header is required"
    assert text.index(lines[0]) < text.index("#CHROM\t")
    assert lines[0].endswith(">") and "=<" in lines[0]
    pairs = [item.split("=", 1) for item in lines[0].split("=<", 1)[1][:-1].split(",")]
    assert len(dict(pairs)) == len(pairs), "A statistics field must not repeat"
    return {key: int(value) for key, value in pairs}


def _clinic_rows(data, build, rows):
    """Replace the synthetic clinical rows: (position, REF, ALT, condition)."""
    from allelix.annotators.clinvar import clinvar_db_filename

    with contextlib.closing(sqlite3.connect(data / clinvar_db_filename(build))) as conn, conn:
        conn.execute("DELETE FROM clinvar_variants")
        for i, (pos, ref, alt, condition) in enumerate(rows):
            conn.execute(
                "INSERT INTO clinvar_variants (rsid, chromosome, position, ref, alt,"
                " clinical_significance, aggregate, condition, gene, review_status, allele_id,"
                " submitters_same, submitters_total, outside_aggregate)"
                " VALUES (?, '1', ?, ?, ?, 'Pathogenic', 'Pathogenic', ?, 'SYNTHETIC',"
                " 'criteria provided, single submitter', ?, 1, 1, 0)",
                (RS_A, pos, ref, alt, condition, 889000 + i),
            )
    # These fixtures test locus lookup, without an unrelated single-base identity row.
    (data / "rsid_identity.sqlite").unlink(missing_ok=True)


def _custom_data(tmp_path, monkeypatch, build, *, transcripts, genome, spans=()):
    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    source = tmp_path / "source"
    payloads = _payloads(source, build, "synthetic", transcripts=transcripts, genome=genome)
    if spans:
        tx = source / f"transcripts.{build}.sqlite"
        with contextlib.closing(sqlite3.connect(tx)) as conn, conn:
            conn.executemany("INSERT INTO gene_spans VALUES (?, ?, ?, ?, ?)", spans)
        payloads["transcripts"] = gzip.compress(tx.read_bytes(), mtime=0)
        window = source / f"transcript_windows.{build}.sqlite"
        with contextlib.closing(sqlite3.connect(window)) as conn, conn:
            conn.execute(
                "UPDATE source_files SET sha256=?, size=? WHERE name=?",
                (
                    hashlib.sha256(payloads["transcripts"]).hexdigest(),
                    len(payloads["transcripts"]),
                    f"transcripts.{build}.sqlite.gz",
                ),
            )
        payloads["transcript_windows"] = gzip.compress(window.read_bytes(), mtime=0)
    _transport(monkeypatch, loader, annotator, payloads, build, [])
    subject = _new(annotator, data, build)
    try:
        subject.setup()
        assert subject.is_ready(), "The real installer must accept the synthetic pair"
    finally:
        _close(subject)
    _clinical(data, build)
    return data


@pytest.mark.parametrize("cache_build", BUILDS)
@pytest.mark.parametrize("input_build", BUILDS)
def test_transcript_source_state_tracks_the_input_build(
    tmp_path, monkeypatch, cache_build, input_build
):
    data = _data(tmp_path, monkeypatch, cache_build)
    if input_build != cache_build:
        _clinical(data, input_build)
    report, _, _, _, _ = _run(tmp_path / "run", data, input_build)
    sources = [s for s in report["sources"] if s["name"] == "transcripts"]
    assert len(sources) == 1
    if input_build == cache_build:
        assert _summary(report)["with_consequence"] == 2
        assert sum(a["consequence"] is not None for a in report["annotations"]) == 2
        assert sources[0]["state"] == "used", "A queried transcript source is used"
    else:
        assert "consequence" in report["input"] and report["input"]["consequence"] is None
        assert all("consequence" in a and a["consequence"] is None for a in report["annotations"])
        assert (sources[0]["state"], sources[0]["reason"]) == ("skipped", "missing"), (
            "The other build's cache cannot make the input build ready"
        )


@pytest.mark.parametrize("build", BUILDS)
def test_json_uses_main_transcript_and_keeps_other_within_entries(tmp_path, monkeypatch, build):
    data = _data(tmp_path, monkeypatch, build)
    report, _, _, _, _ = _run(tmp_path / "run", data, build)
    effects = {a["alt"]: a.get("consequence") for a in report["annotations"]}
    assert set(effects) == {"A", "C"}
    for alt, protein in [("A", "p.Glu2Lys"), ("C", "p.Glu2Gln")]:
        effect = effects[alt]
        assert effect is not None, "The finding's coding ALT must have a gene effect"
        assert effect["transcript"] == SELECT and effect["mane"] == "select"
        assert effect["terms"] == ["missense_variant"]
        assert effect["hgvsp"].endswith(protein)
        assert [e["transcript"] for e in effect["other_entries"]] == [PLUS]
        assert effect["other_entries"][0]["mane"] == "plus_clinical"
    summary = _summary(report)
    assert (
        summary["alleles"],
        summary["with_consequence"],
        summary["no_mane_transcript"],
        summary["hgvs_window"],
        summary["ref_mismatches"],
    ) == (2, 2, 0, 0, 0)


@pytest.mark.parametrize("build", BUILDS)
def test_json_synonymous_protein_equality_is_not_percent_encoded(tmp_path, monkeypatch, build):
    data = _data(tmp_path, monkeypatch, build)
    _clinic_rows(data, build, [(106, "A", "G", "Synonymous control")])
    report, _, _, _, _ = _run(
        tmp_path / "run", data, build, [_line(pos=106, ref="A", alt="G", gt="0/1")]
    )
    assert len(report["annotations"]) == 1
    effect = report["annotations"][0].get("consequence")
    assert effect is not None
    assert effect["hgvsp"].endswith("p.Glu2=") and "%3D" not in effect["hgvsp"]


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("location", ["within_gene_far", "within_gene_upstream", "intergenic"])
def test_no_mane_counts_unique_finding_alts_inside_genes_only(
    tmp_path, monkeypatch, build, location
):
    from test_csq_writer_contract import Genome

    pos = 120 if location == "within_gene_upstream" else 10000
    spans = (
        [] if location == "intergenic" else [("1", pos - 2, pos + 2, "ENSG_SYNTHETIC", "lncRNA")]
    )
    data = _custom_data(
        tmp_path, monkeypatch, build, transcripts=_transcripts(), genome=Genome(), spans=spans
    )
    _clinic_rows(data, build, [(pos, "C", "A", "Condition one"), (pos, "C", "A", "Condition two")])
    report, _, _, _, _ = _run(
        tmp_path / "run",
        data,
        build,
        [
            _line(pos=pos, ref="C", alt="A", gt="0/1"),
            _line(pos=pos, ref="C", alt="A", gt="0/1"),
            _line(pos=pos + 1, ref="C", alt="G", gt="0/1"),  # In the gene, but no finding.
        ],
    )
    assert len(report["annotations"]) >= 2, "Two conditions must exercise ALT deduplication"
    summary = _summary(report)
    assert summary["alleles"] == 1, "Conditions and repeated records are not separate ALTs"
    assert summary["with_consequence"] == 0
    assert summary["no_mane_transcript"] == (0 if location == "intergenic" else 1)
    assert all(a.get("consequence") is None for a in report["annotations"])


@pytest.mark.parametrize("build", BUILDS)
def test_vcf_stats_count_records_while_json_counts_unique_finding_alts(
    tmp_path, monkeypatch, build
):
    data = _data(tmp_path, monkeypatch, build)
    _clinic_rows(data, build, [(104, "G", "A", "Matching"), (105, "C", "T", "Wrong reference")])
    good = _line(alt="A", gt="0/1")
    wrong = _line(pos=105, ref="C", alt="T", gt="0/1")  # Cached reference is A.
    report, text, rows, console, written = _run(
        tmp_path / "run", data, build, [good, good, wrong, wrong]
    )
    stats = _stats(text)
    assert stats["RecordsWithCSQ"] == 3, "Two repeated calls plus the nonfinding sentinel get CSQ"
    assert stats["RefMismatches"] == 2, "Each mismatching VCF record is counted"
    assert sum(any(v.startswith("CSQ=") for v in row[7].split(";")) for row in rows) == 3
    summary = _summary(report)
    assert (summary["alleles"], summary["with_consequence"], summary["ref_mismatches"]) == (
        2,
        1,
        1,
    )
    normalized = " ".join(console.split())
    assert "Gene effects (CSQ) on 3 record(s)" in normalized
    assert "2 with a REF other than the reference" in normalized
    # Re-annotation replaces the old statistics line with the actual new counts.
    _, again, _, _, _ = _run(tmp_path / "again", data, build, source=written)
    assert _stats(again) == stats


class RepeatGenome:
    def __init__(self, strand, open_end):
        self.strand, self.open_end = strand, open_end

    def sequence(self, chrom, start, end):
        def base(pos):
            if self.strand == 1:
                if 101 <= pos <= 103:
                    return "ATG"[pos - 101]
                return "A" if 104 <= pos <= (140 if self.open_end else 115) else "C"
            if 107 <= pos <= 109:
                return "CAT"[pos - 107]
            return "T" if (70 if self.open_end else 95) <= pos <= 106 else "C"

        return "".join(base(p) for p in range(start, end + 1))


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("kind", ["insertion", "deletion"])
@pytest.mark.parametrize("open_end", [True, False], ids=["beyond_window", "bounded_repeat"])
def test_indel_hgvs_requires_the_full_three_prime_shift_window(
    tmp_path, monkeypatch, build, strand, kind, open_end
):
    from allelix.consequence.model import Exon

    # The repeat extends from one exon into a long intron. A single-exon
    # transcript would stop the shift at its end, before the window edge.
    exons = (
        (Exon(1, 101, 109), Exon(2, 201, 209))
        if strand == 1
        else (Exon(1, 101, 109), Exon(2, 1, 9))
    )
    tx = [
        replace(
            t,
            strand=strand,
            exons=exons,
            cds_start=101 if strand == 1 else 1,
            cds_end=209 if strand == 1 else 109,
            flags=frozenset({"cds_end_NF"}),
        )
        for t in _transcripts()
    ]
    data = _custom_data(
        tmp_path, monkeypatch, build, transcripts=tx, genome=RepeatGenome(strand, open_end)
    )
    base = "A" if strand == 1 else "T"
    ref, alt = (base, base * 2) if kind == "insertion" else (base * 2, base)
    _clinic_rows(data, build, [(104, ref, alt, "Condition one"), (104, ref, alt, "Condition two")])
    record = _line(pos=104, ref=ref, alt=alt, gt="0/1")
    report, text, rows, _, _ = _run(tmp_path / "run", data, build, [record, record])
    assert len(report["annotations"]) >= 2, (
        "The indel must have findings before testing their effects"
    )
    summary = _summary(report)
    assert (summary["alleles"], summary["with_consequence"], summary["hgvs_window"]) == (
        1,
        1,
        int(open_end),
    )
    entries = [e for row in rows if int(row[1]) == 104 for e in _entries(text, row)]
    assert len(entries) == 4, "Two records, each on both synthetic MANE transcripts"
    for entry in entries:
        assert ("hgvs_window" in entry["FLAGS"].split("&")) == open_end
        if open_end:
            assert entry["HGVSc"] == entry["HGVSp"] == "", "No unsupported HGVS may escape"
        else:
            assert entry["HGVSc"], "A bounded repeat is a positive HGVS control"
    for annotation in report["annotations"]:
        effect = annotation["consequence"]
        assert effect is not None
        for entry in [effect, *effect["other_entries"]]:
            if open_end:
                assert entry["hgvsc"] is None and entry["hgvsp"] is None
            else:
                assert entry["hgvsc"]


def _annotation(effect, *, rsid=RS_A):
    from allelix.models import Annotation

    a = Annotation(
        source="clinvar",
        rsid=rsid,
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=7,
        description="synthetic",
        attribution="ClinVar",
        genotype_match="AG",
        alt="A",
    )
    # Also works on the feature baseline: absence of comparison must fail the
    # behavior assertion, not the Annotation constructor.
    a.consequence = copy.deepcopy(effect)
    return a


def _baseline(annotation, *, omit=False):
    from allelix.models import annotation_to_public_dict

    out = annotation_to_public_dict(annotation)
    if omit:
        out.pop("consequence", None)
    else:
        out["consequence"] = copy.deepcopy(annotation.consequence)
    return out


@pytest.mark.parametrize("field,value", [("terms", ["synonymous_variant"]), ("hgvsp", "p.Glu2=")])
def test_two_nonnull_gene_effects_are_compared_and_previous_effect_is_serialized(field, value):
    from allelix.reports.diff import compute_diff, diff_annotation_to_dict

    old = _annotation(EFFECT)
    new = _annotation({**EFFECT, field: value})
    diff = compute_diff([new], [_baseline(old)], "synthetic")
    assert not diff.new and not diff.removed
    assert len(diff.changed) == 1, "A real gene-effect difference is one changed finding"
    assert diff_annotation_to_dict(diff.changed[0])["previous_consequence"] == EFFECT
    assert not getattr(diff, "notes", [])


@pytest.mark.parametrize("missing_side", ["previous", "current", "legacy"])
def test_an_unavailable_gene_effect_is_not_a_per_finding_change(missing_side):
    from allelix.reports.diff import compute_diff

    old = _annotation(None if missing_side in ("previous", "legacy") else EFFECT)
    new = _annotation(None if missing_side == "current" else EFFECT)
    diff = compute_diff([new], [_baseline(old, omit=missing_side == "legacy")], "synthetic")
    assert not diff.new and not diff.removed and not diff.changed
    assert getattr(diff, "notes", []) == [
        "Gene effects not compared for 1 findings: one report has none."
    ]


@pytest.mark.parametrize("effect", [None, EFFECT])
def test_other_content_changes_do_not_invent_a_previous_consequence(effect):
    from allelix.reports.diff import compute_diff, diff_annotation_to_dict

    old, new = _annotation(effect), _annotation(effect)
    new.magnitude = 8
    diff = compute_diff([new], [_baseline(old)], "synthetic")
    assert len(diff.changed) == 1
    assert "previous_consequence" not in diff_annotation_to_dict(diff.changed[0])


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("missing_side", ["previous", "current", "legacy"])
def test_cli_diff_emits_one_plain_uncompared_note_without_changed_findings(
    tmp_path, monkeypatch, build, missing_side
):
    data = _data(tmp_path, monkeypatch, build)
    previous, _, _, _, _ = _run(tmp_path / "before", data, build)
    # This is a report-input fixture, not a mutation of the analysis result.
    for a in previous["annotations"]:
        a["consequence"] = {**EFFECT, "terms": ["frameshift_variant"]}
    if missing_side in ("previous", "legacy"):
        for a in previous["annotations"]:
            if missing_side == "legacy":
                a.pop("consequence", None)
            else:
                a["consequence"] = None
        if missing_side == "legacy":
            previous["schema_version"] = "15"
            previous["input"].pop("consequence", None)
    else:
        for kind in ("transcripts", "transcript_windows"):
            (data / f"{kind}.{build}.sqlite").unlink()
    report, _, _, _, _ = _run(tmp_path / "after", data, build, previous=previous)
    assert len(report["annotations"]) == 2
    assert report["diff"]["new"] == report["diff"]["removed"] == report["diff"]["changed"] == []
    note = "Gene effects not compared for 2 findings: one report has none."
    assert report["diff"].get("notes") == [note]
    from allelix.cli import main

    # JSON output puts the note in the report. Exercise terminal mode too,
    # rather than expecting the JSON command to render terminal diff tables.
    terminal = CliRunner().invoke(
        main,
        [
            "analyze",
            str(tmp_path / "after/input.vcf"),
            "--build",
            build.lower(),
            "--data-dir",
            str(data),
            "--no-update",
            "--include-benign",
            "--min-magnitude",
            "0",
            "--diff",
            str(tmp_path / "after/previous.json"),
        ],
    )
    assert terminal.exit_code == 0, (terminal.output, repr(terminal.exception))
    assert " ".join(terminal.output.split()).count(note) == 1, (
        "The note is emitted once, even without changes"
    )


def test_mixed_diff_counts_unavailable_effects_only_on_paired_findings():
    from allelix.reports.diff import compute_diff, diff_annotation_to_dict

    old = [_annotation(EFFECT, rsid=f"rs88028100{i}") for i in range(1, 6)]
    old[1].consequence = None
    new = [_annotation(EFFECT, rsid=f"rs88028100{i}") for i in range(1, 5)]
    new[0].consequence = None
    new[2].consequence = {**EFFECT, "hgvsp": "p.Glu2="}
    new.append(_annotation(None, rsid="rs880281009"))
    result = compute_diff(new, [_baseline(a) for a in old], "synthetic")
    assert [a.rsid for a in result.new] == ["rs880281009"]
    assert [a["rsid"] for a in result.removed] == ["rs880281005"]
    assert [a.current.rsid for a in result.changed] == ["rs880281003"]
    assert diff_annotation_to_dict(result.changed[0])["previous_consequence"] == EFFECT
    assert getattr(result, "notes", []) == [
        "Gene effects not compared for 2 findings: one report has none."
    ]


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("field,value", [("terms", ["synonymous_variant"]), ("hgvsp", "p.Glu2=")])
def test_cli_diff_serializes_only_a_real_previous_effect(
    tmp_path, monkeypatch, build, field, value
):
    data = _data(tmp_path, monkeypatch, build)
    previous, _, _, _, _ = _run(tmp_path / "before", data, build)
    chosen = next(a for a in previous["annotations"] if a["alt"] == "A")
    # Known old effect, distinct in just one compared field. The other ALT is unchanged.
    expected = copy.deepcopy(chosen.get("consequence") or EFFECT)
    expected[field] = value
    chosen["consequence"] = expected
    report, _, _, _, _ = _run(tmp_path / "after", data, build, previous=previous)
    assert report["diff"]["new"] == report["diff"]["removed"] == []
    assert len(report["diff"]["changed"]) == 1
    changed = report["diff"]["changed"][0]
    assert changed["alt"] == "A" and changed["previous_consequence"] == expected
    assert changed["consequence"][field] != expected[field]
    assert not report["diff"].get("notes")


@pytest.mark.parametrize("build", BUILDS)
def test_disabled_transcripts_produce_no_effects_or_stats(tmp_path, monkeypatch, build):
    data = _data(tmp_path, monkeypatch, build)
    (data / "config.toml").write_text("[sources]\ntranscripts = false\n")
    report, text, _, _, _ = _run(tmp_path / "run", data, build)
    source = next(s for s in report["sources"] if s["name"] == "transcripts")
    assert (source["state"], source["reason"]) == ("skipped", "disabled")
    assert "consequence" in report["input"] and report["input"]["consequence"] is None
    assert all("consequence" in a and a["consequence"] is None for a in report["annotations"])
    assert "##ALLELIX_CSQ_STATS=" not in text
    assert "##INFO=<ID=CSQ," not in text
