"""The HTML detail panel shows a ClinVar row's own review status where it differs from the stars'.

The panel data carries both always. The panel script shows the
submission's status as a row of its own after the Review Status stars, but
only where it differs from the aggregate status: where they match, the row
would repeat what the stars say.
"""

import json
import re

import pytest

from allelix.models import Annotation
from allelix.reports._pipeline import AnalysisResult
from allelix.reports.html import render_html

SINGLE = "criteria provided, single submitter"
EXPERT = "reviewed by expert panel"


def _report(tmp_path, aggregate=EXPERT):
    ann = Annotation(
        source="clinvar",
        rsid="rs880280401",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="ClinVar classifies this allele as Pathogenic",
        attribution="ClinVar",
        genotype_match="G/A",
        review_status=SINGLE,
        aggregate_review_status=aggregate,
        alt="A",
    )
    result = AnalysisResult(
        file_path=tmp_path / "synthetic.vcf",
        parser_name="vcf",
        parser_display_name="VCF",
        sample_id="synthetic",
        build="GRCh38",
        total_variants=1,
        skipped_count=0,
        annotators_used=[("clinvar", "synthetic")],
        annotations=[ann],
    )
    out = tmp_path / "report.html"
    render_html(result, output_path=out)
    return out.read_text()


def test_the_panel_script_shows_the_submission_status_after_the_stars(tmp_path):
    html = _report(tmp_path)
    stars = html.find('fieldRow("Review Status", a.reviewStars')
    tier = html.find(
        'if (a.submissionReviewDiffers)\n          h += fieldRow("Submission Review", '
        "a.submissionReviewStatus)"
    )
    assert stars >= 0 and tier > stars


def _panel(tmp_path, aggregate):
    html = _report(tmp_path, aggregate)
    data = re.search(r'<script[^>]*id="variant-data"[^>]*>(.*?)</script>', html, re.S)
    assert data
    (panel,) = [a for entry in json.loads(data.group(1)) for a in entry["annotations"]]
    return panel


def test_a_differing_submission_status_is_held_and_marked_to_show(tmp_path):
    panel = _panel(tmp_path, EXPERT)
    assert (panel["reviewStatus"], panel["reviewStars"]) == (EXPERT, "★★★☆")
    assert panel["submissionReviewStatus"] == SINGLE
    assert panel.get("submissionReviewDiffers") is True


@pytest.mark.parametrize("aggregate", [SINGLE, "Criteria_provided,_single_submitter"])
def test_a_matching_submission_status_is_held_but_not_shown(tmp_path, aggregate):
    panel = _panel(tmp_path, aggregate)
    assert panel["reviewStars"] == "★☆☆☆"
    assert panel["submissionReviewStatus"] == SINGLE
    assert "submissionReviewDiffers" not in panel, "The row would repeat the stars"


def test_the_review_status_row_shows_the_aggregate_text_beside_its_stars(tmp_path):
    html = _report(tmp_path)
    at = html.find('fieldRow("Review Status"')
    script = html[at - 400 : at + 200]
    assert 'a.reviewStars + " " + a.reviewStatus' in script, (
        "The aggregate's own words, not only its stars, are the row's label"
    )
    assert "a.reviewStars === a.reviewStatus" in script, (
        "A status ClinVar does not define is its own text: shown once, with no stars"
    )
