"""Preserve aggregate review status and submission tier separately."""

import json
import re
import sqlite3
from contextlib import closing

import pytest

from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_db_filename, clinvar_record_name
from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
from allelix.databases.manager import _SS_REQUIRED_COLUMNS, _VS_REQUIRED_COLUMNS, load_clinvar_tsv
from allelix.models import Variant
from allelix.reports._pipeline import AnalysisResult
from allelix.reports.html import render_html
from allelix.reports.json_report import render_json

RS = "rs880280401"
SINGLE = "criteria provided, single submitter"
MULTI = "criteria provided, multiple submitters, no conflicts"
CONFLICT = "criteria provided, conflicting classifications"
EXPERT = "reviewed by expert panel"
GUIDELINE = "practice guideline"
ZERO = "no assertion criteria provided"
UNKNOWN = "Synthetic future aggregate status"
POSITIONS = {"GRCh37": 104001, "GRCh38": 204001}


def header(required, size):
    return "#" + "\t".join(required.get(i, f"col{i}") for i in range(size))


def source_cache(
    root,
    build,
    aggregate_review,
    row_review=SINGLE,
    submitters=2,
    aggregate="Pathogenic",
    submissions_spec=None,
):
    root.mkdir(parents=True, exist_ok=True)
    variant = [""] * 43
    for i, value in {
        1: "single nucleotide variant",
        2: "NM_000001.1(SYNGENE):c.1G>A",
        4: "SYNGENE",
        6: aggregate,
        9: RS[2:],
        16: build,
        18: "1",
        24: aggregate_review,
        25: str(submitters),
        30: "80401",
        31: str(POSITIONS[build]),
        32: "G",
        33: "A",
    }.items():
        variant[i] = value
    vs = root / "variant.tsv"
    ss = root / "submission.tsv"
    vs.write_text(header(_VS_REQUIRED_COLUMNS, 43) + "\n" + "\t".join(variant) + "\n")
    submissions = []
    specs = submissions_spec or [("Pathogenic", row_review, "yes")] * submitters
    for i, (significance, review, contributes) in enumerate(specs):
        fields = [""] * 16
        for index, value in {
            0: "80401",
            1: significance,
            5: "C0000001:Synthetic condition",
            6: review,
            10: f"SCV{i + 1:09d}.1",
            15: contributes,
        }.items():
            fields[index] = value
        submissions.append("\t".join(fields))
    ss.write_text(header(_SS_REQUIRED_COLUMNS, 16) + "\n" + "\n".join(submissions) + "\n")
    db = root / clinvar_db_filename(build)
    load_clinvar_tsv(
        vs,
        ss,
        db,
        build,
        source_url="test://review-status",
        record_name=clinvar_record_name(build),
    )
    return db


def annotations(root, build, batch=False):
    call = Variant(RS, "1", POSITIONS[build], "G", "A", build=build, ref="G")
    with ClinVarAnnotator(root, builds=(build,)) as annotator:
        assert annotator.is_ready(), annotator.cache_status()
        return list(annotator.batch_annotate([call])) if batch else annotator.annotate(call)


def result(root, build, rows):
    return AnalysisResult(
        file_path=root / "synthetic.vcf",
        parser_name="vcf",
        parser_display_name="VCF",
        sample_id="synthetic",
        build=build,
        total_variants=1,
        skipped_count=0,
        annotators_used=[("clinvar", "synthetic")],
        annotations=rows,
    )


def panel_data(root, build, rows):
    output = root / "report.html"
    render_html(result(root, build, rows), output_path=output)
    match = re.search(
        r'<script[^>]*id="variant-data"[^>]*>(.*?)</script>', output.read_text(), re.S
    )
    assert match, "A real rendered report must carry its panel data"
    return [
        a
        for entry in json.loads(match.group(1))
        for a in entry["annotations"]
        if a["source"] == "clinvar"
    ]


@pytest.mark.parametrize("build", POSITIONS)
@pytest.mark.parametrize(
    "aggregate_review", [MULTI, CONFLICT, EXPERT, GUIDELINE, ZERO, UNKNOWN, ""]
)
def test_real_loader_stores_both_statuses_without_replacing_submission_tier(
    tmp_path, build, aggregate_review
):
    db = source_cache(tmp_path, build, aggregate_review)
    with closing(sqlite3.connect(db)) as c:
        c.row_factory = sqlite3.Row
        rows = [dict(r) for r in c.execute("SELECT * FROM clinvar_variants")]
    assert rows
    assert all(r["review_status"] == SINGLE for r in rows)
    assert all(r.get("aggregate_review_status") == aggregate_review for r in rows)


@pytest.mark.parametrize("build", POSITIONS)
@pytest.mark.parametrize("batch", [False, True])
def test_annotation_and_json_keep_aggregate_and_row_tier(tmp_path, build, batch):
    source_cache(tmp_path, build, MULTI)
    rows = annotations(tmp_path, build, batch)
    assert len(rows) == 1, "Agreeing submissions collapse to one finding, as before"
    row = rows[0]
    assert row.review_status == SINGLE
    assert getattr(row, "aggregate_review_status", None) == MULTI
    assert (row.submitters_same, row.submitters_total) == (2, 2)
    path = tmp_path / "report.json"
    render_json(result(tmp_path, build, rows), output_path=path)
    payload = json.loads(path.read_text())
    assert payload["schema_version"] == "18", "One shared 2.8 schema bump"
    (finding,) = payload["annotations"]
    assert finding["review_status"] == SINGLE
    assert finding.get("aggregate_review_status") == MULTI


@pytest.mark.parametrize("build", POSITIONS)
@pytest.mark.parametrize(
    "aggregate_review,stars",
    [
        (MULTI, "★★☆☆"),
        (CONFLICT, "★☆☆☆"),
        (EXPERT, "★★★☆"),
        (GUIDELINE, "★★★★"),
        (ZERO, "☆☆☆☆"),
        (UNKNOWN, UNKNOWN),
        ("", ""),
    ],
)
def test_html_uses_aggregate_status_not_submission_count_or_tier(
    tmp_path, build, aggregate_review, stars
):
    source_cache(tmp_path, build, aggregate_review, row_review=SINGLE, submitters=3)
    rows = annotations(tmp_path, build)
    assert rows and all(r.review_status == SINGLE for r in rows)
    panels = panel_data(tmp_path, build, rows)
    assert panels
    assert all(p.get("reviewStars", "") == stars for p in panels)
    assert all(p.get("reviewStatus", "") == aggregate_review for p in panels)
    # The row tier must be independently available to the panel, not used
    # as its aggregate label. Exact secondary property naming is not pinned.
    assert all(SINGLE in json.dumps(p) for p in panels)


@pytest.mark.parametrize("build", POSITIONS)
@pytest.mark.parametrize("batch", [False, True])
def test_outranked_pathogenic_row_keeps_tier_and_scoring_but_uses_aggregate_stars(
    tmp_path, build, batch
):
    source_cache(
        tmp_path,
        build,
        EXPERT,
        aggregate="drug response",
        submissions_spec=[
            ("drug response", EXPERT, "yes"),
            ("Pathogenic", SINGLE, "no"),
            ("Pathogenic", SINGLE, "no"),
        ],
    )
    rows = annotations(tmp_path, build, batch)
    pathogenic = [a for a in rows if a.significance == "clinvar_pathogenic"]
    assert len(pathogenic) == 1
    p = pathogenic[0]
    assert p.review_status == SINGLE
    assert (p.magnitude, p.aggregate_capped, p.outside_aggregate) == (9.0, False, True)
    assert (p.submitters_same, p.submitters_total) == (2, 2)
    assert p.clinvar_aggregate == "drug response"
    assert getattr(p, "aggregate_review_status", None) == EXPERT
    panels = panel_data(tmp_path, build, rows)
    shown = [a for a in panels if a.get("significance") == "clinvar_pathogenic"]
    assert len(shown) == 1
    assert shown[0].get("reviewStatus") == EXPERT
    assert shown[0].get("reviewStars") == "★★★☆"
    assert SINGLE in json.dumps(shown[0]), "The lower submission tier remains secondary text"


@pytest.mark.parametrize("build", POSITIONS)
def test_identical_submissions_do_not_invent_two_stars(tmp_path, build):
    source_cache(tmp_path, build, SINGLE, submitters=3)
    rows = annotations(tmp_path, build)
    output = tmp_path / "report.html"
    render_html(result(tmp_path, build, rows), output_path=output)
    match = re.search(
        r'<script[^>]*id="variant-data"[^>]*>(.*?)</script>', output.read_text(), re.S
    )
    panels = [a for e in json.loads(match.group(1)) for a in e["annotations"]]
    assert all(a.get("reviewStars") == "★☆☆☆" for a in panels if a["source"] == "clinvar")


@pytest.mark.parametrize("build", POSITIONS)
def test_old_interpreter_stamp_requires_rebuild(tmp_path, build):
    db = source_cache(tmp_path, build, MULTI)
    with closing(sqlite3.connect(db)) as c, c:
        c.execute("UPDATE database_versions SET local_version_tag='iv:10'")
    assert CLINVAR_INTERPRETER_VERSION > 10, "Aggregate status must reach existing caches"
    with ClinVarAnnotator(tmp_path, builds=(build,)) as annotator:
        assert not annotator.is_ready()
