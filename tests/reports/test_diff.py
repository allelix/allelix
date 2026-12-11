# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for the report diff engine."""

from __future__ import annotations

import json
from typing import TYPE_CHECKING

import pytest

if TYPE_CHECKING:
    from pathlib import Path

from allelix.models import Annotation, annotation_to_public_dict
from allelix.reports.diff import (
    ChangedAnnotation,
    DiffResult,
    compute_diff,
    diff_annotation_to_dict,
    load_previous_report,
    summarize_diff,
)


def _ann(
    source: str = "clinvar",
    rsid: str = "rs1801133",
    significance: str = "clinvar_pathogenic",
    magnitude: float = 9.0,
    condition: str = "MTHFR deficiency",
    gene: str = "MTHFR",
    description: str | None = None,
    **kwargs: object,
) -> Annotation:
    return Annotation(
        source=source,
        rsid=rsid,
        significance=significance,
        category="clinical",
        magnitude=magnitude,
        description=description if description is not None else f"{source}: test",
        attribution=source.title(),
        genotype_match="AG",
        condition=condition,
        gene=gene,
        **kwargs,
    )


def _ann_dict(
    source: str = "clinvar",
    rsid: str = "rs1801133",
    significance: str = "clinvar_pathogenic",
    magnitude: float = 9.0,
    condition: str = "MTHFR deficiency",
    gene: str = "MTHFR",
    description: str | None = None,
) -> dict:
    return {
        "source": source,
        "rsid": rsid,
        "significance": significance,
        "category": "clinical",
        "magnitude": magnitude,
        "description": description if description is not None else f"{source}: test",
        "attribution": source.title(),
        "genotype_match": "AG",
        "references": [],
        "condition": condition,
        "gene": gene,
        "is_must_include": False,
    }


class TestComputeDiff:
    """Tests for the core diff algorithm."""

    def test_identical_reports_no_changes(self) -> None:
        current = [_ann()]
        previous = [_ann_dict()]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert not diff.has_changes
        assert diff.new == []
        assert diff.removed == []
        assert diff.changed == []

    def test_new_annotation(self) -> None:
        current = [_ann(), _ann(rsid="rs4680", condition="COMT activity", gene="COMT")]
        previous = [_ann_dict()]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert len(diff.new) == 1
        assert diff.new[0].rsid == "rs4680"
        assert diff.removed == []
        assert diff.changed == []

    def test_removed_annotation(self) -> None:
        current = []
        previous = [_ann_dict()]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert diff.new == []
        assert len(diff.removed) == 1
        assert diff.removed[0]["rsid"] == "rs1801133"
        assert diff.changed == []

    def test_changed_significance(self) -> None:
        current = [_ann(significance="clinvar_likely_benign", magnitude=2.0)]
        previous = [_ann_dict(significance="clinvar_pathogenic", magnitude=9.0)]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert diff.new == []
        assert diff.removed == []
        assert len(diff.changed) == 1
        assert diff.changed[0].current.significance == "clinvar_likely_benign"
        assert diff.changed[0].previous_significance == "clinvar_pathogenic"
        assert diff.changed[0].previous_magnitude == 9.0

    def test_changed_magnitude_only(self) -> None:
        current = [_ann(magnitude=7.0)]
        previous = [_ann_dict(magnitude=9.0)]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert len(diff.changed) == 1
        assert diff.changed[0].current.magnitude == 7.0
        assert diff.changed[0].previous_magnitude == 9.0

    def test_magnitude_representation_noise_not_flagged(self) -> None:
        """JSON round-trip noise (7.5 vs 7.499999999999999) is not a
        change. Exact float `!=` flagged it; `math.isclose` lets only
        meaningful magnitude differences surface."""
        current = [_ann(magnitude=7.5)]
        previous = [_ann_dict(magnitude=7.5 - 1e-12)]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert diff.changed == []

    def test_missing_previous_magnitude_not_flagged_against_zero(self) -> None:
        """A baseline entry without a magnitude key used to be
        treated as previous_magnitude=0.0, so any current magnitude
        looked like a change. Now an absent previous magnitude (and
        unchanged significance) is NOT flagged."""
        prev = _ann_dict(magnitude=5.0)
        del prev["magnitude"]
        current = [_ann(magnitude=5.0)]
        diff = compute_diff(current, [prev], "2026-05-01T00:00:00")
        assert diff.changed == []

    def test_significance_changed_with_missing_previous_magnitude(self) -> None:
        """If significance changes, the entry is still flagged as
        changed even when previous_magnitude is absent.
        ``ChangedAnnotation.previous_magnitude`` carries ``None``."""
        prev = _ann_dict(magnitude=5.0, significance="clinvar_pathogenic")
        del prev["magnitude"]
        current = [_ann(magnitude=5.0, significance="clinvar_benign")]
        diff = compute_diff(current, [prev], "2026-05-01T00:00:00")
        assert len(diff.changed) == 1
        assert diff.changed[0].previous_magnitude is None
        assert diff.changed[0].previous_significance == "clinvar_pathogenic"

    def test_description_change_is_one_changed_finding(self) -> None:
        """Description is content, not identity (2.5.2): a reworded finding is changed."""
        current = [_ann()]
        prev = _ann_dict()
        prev["description"] = "clinvar: updated wording"
        diff = compute_diff(current, [prev], "2026-05-01T00:00:00")
        assert diff.has_changes
        assert len(diff.new) == 0
        assert len(diff.removed) == 0
        assert len(diff.changed) == 1

    def test_mixed_new_removed_changed(self) -> None:
        current = [
            _ann(significance="clinvar_likely_benign", magnitude=2.0),
            _ann(rsid="rs4680", condition="COMT", gene="COMT"),
        ]
        previous = [
            _ann_dict(significance="clinvar_pathogenic", magnitude=9.0),
            _ann_dict(rsid="rs5742904", condition="FH", gene="APOB"),
        ]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert len(diff.new) == 1
        assert len(diff.removed) == 1
        assert len(diff.changed) == 1

    def test_empty_previous_all_new(self) -> None:
        current = [_ann(), _ann(rsid="rs4680", condition="COMT", gene="COMT")]
        diff = compute_diff(current, [], "2026-05-01T00:00:00")
        assert len(diff.new) == 2
        assert diff.removed == []

    def test_empty_current_all_removed(self) -> None:
        previous = [_ann_dict(), _ann_dict(rsid="rs4680", condition="COMT")]
        diff = compute_diff([], previous, "2026-05-01T00:00:00")
        assert diff.new == []
        assert len(diff.removed) == 2

    def test_multi_condition_same_rsid(self) -> None:
        """Same rsid with different conditions should be independent entries."""
        current = [
            _ann(condition="MTHFR deficiency"),
            _ann(condition="Neural tube defects"),
        ]
        previous = [_ann_dict(condition="MTHFR deficiency")]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert len(diff.new) == 1
        assert diff.new[0].condition == "Neural tube defects"

    def test_same_rsid_condition_different_descriptions_no_collision(self) -> None:
        """Multiple annotations sharing (source, rsid, condition) but differing
        in description must not collide — each is tracked independently."""
        current = [
            _ann(condition="HIV", description="efavirenz side-effects"),
            _ann(condition="HIV", description="efavirenz PK"),
            _ann(condition="HIV", description="nevirapine PK"),
        ]
        previous = [
            _ann_dict(condition="HIV", description="efavirenz side-effects"),
            _ann_dict(condition="HIV", description="efavirenz PK"),
            _ann_dict(condition="HIV", description="nevirapine PK"),
        ]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert not diff.has_changes

    def test_one_of_colliding_keys_removed(self) -> None:
        """Removing one of several same-(source, rsid, condition) annotations
        surfaces as exactly 1 removed, not silently dropped."""
        current = [
            _ann(condition="HIV", description="efavirenz PK"),
        ]
        previous = [
            _ann_dict(condition="HIV", description="efavirenz side-effects"),
            _ann_dict(condition="HIV", description="efavirenz PK"),
        ]
        diff = compute_diff(current, previous, "2026-05-01T00:00:00")
        assert len(diff.removed) == 1
        assert diff.removed[0]["description"] == "efavirenz side-effects"
        assert len(diff.new) == 0

    def test_new_sorted_by_magnitude_desc(self) -> None:
        current = [
            _ann(rsid="rs1", magnitude=3.0, condition="low"),
            _ann(rsid="rs2", magnitude=9.0, condition="high"),
        ]
        diff = compute_diff(current, [], "2026-05-01T00:00:00")
        assert diff.new[0].rsid == "rs2"
        assert diff.new[1].rsid == "rs1"

    def test_previous_generated_at_preserved(self) -> None:
        diff = compute_diff([], [], "2026-05-01T12:00:00+00:00")
        assert diff.previous_generated_at == "2026-05-01T12:00:00+00:00"


class TestLoadPreviousReport:
    """Tests for JSON loading and validation."""

    def test_valid_report(self, tmp_path: Path) -> None:
        report = {
            "schema_version": "1",
            "generated_at": "2026-05-01T00:00:00",
            "annotations": [_ann_dict()],
        }
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        data = load_previous_report(path)
        assert data["schema_version"] == "1"
        assert len(data["annotations"]) == 1

    def test_invalid_json(self, tmp_path: Path) -> None:
        path = tmp_path / "bad.json"
        path.write_text("not json at all {{{")
        with pytest.raises(ValueError, match="Cannot parse"):
            load_previous_report(path)

    def test_wrong_schema_version(self, tmp_path: Path) -> None:
        report = {"schema_version": "99", "annotations": []}
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        with pytest.raises(ValueError, match="schema version"):
            load_previous_report(path)

    def test_accepts_v5_baseline(self, tmp_path: Path) -> None:
        """ADR-0035 cluster bump: v5 baselines load without error."""
        report = {
            "schema_version": "5",
            "generated_at": "2026-06-16T00:00:00",
            "annotations": [_ann_dict()],
        }
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        data = load_previous_report(path)
        assert data["schema_version"] == "5"

    def test_accepts_v6_baseline(self, tmp_path: Path) -> None:
        """v6 baselines (with panel_coverage) load without error."""
        report = {
            "schema_version": "6",
            "generated_at": "2026-06-18T00:00:00",
            "annotations": [_ann_dict()],
            "panel_coverage": {"requested": 1, "found": 1, "missing": [], "no_findings": []},
        }
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        data = load_previous_report(path)
        assert data["schema_version"] == "6"

    def test_missing_schema_version(self, tmp_path: Path) -> None:
        report = {"annotations": []}
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        with pytest.raises(ValueError, match="schema version"):
            load_previous_report(path)

    def test_missing_annotations_key(self, tmp_path: Path) -> None:
        report = {"schema_version": "1"}
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        with pytest.raises(ValueError, match="annotations"):
            load_previous_report(path)

    def test_annotations_not_a_list_raises_value_error(self, tmp_path: Path) -> None:
        """A baseline with `annotations` as a dict (e.g. someone
        edited the JSON by hand) used to flow through to `compute_diff`
        and raise a less helpful TypeError on iteration. Now caught at
        load with a ValueError."""
        report = {"schema_version": "1", "annotations": {"oops": "dict-not-list"}}
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        with pytest.raises(ValueError, match="must be a list"):
            load_previous_report(path)

    def test_annotation_entry_missing_source_raises_value_error(self, tmp_path: Path) -> None:
        """An entry without `source` is rejected at load with ValueError.
        Previously `compute_diff` indexed `d['source']` unguarded and
        raised KeyError."""
        ann = _ann_dict()
        del ann["source"]
        report = {"schema_version": "1", "annotations": [ann]}
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        with pytest.raises(ValueError, match="missing required key 'source'"):
            load_previous_report(path)

    def test_annotation_entry_missing_rsid_raises_value_error(self, tmp_path: Path) -> None:
        ann = _ann_dict()
        del ann["rsid"]
        report = {"schema_version": "1", "annotations": [ann]}
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        with pytest.raises(ValueError, match="missing required key 'rsid'"):
            load_previous_report(path)

    def test_annotation_entry_not_dict_raises_value_error(self, tmp_path: Path) -> None:
        report = {"schema_version": "1", "annotations": ["not-a-dict"]}
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        with pytest.raises(ValueError, match="must be an object"):
            load_previous_report(path)

    def test_v3_report_loads(self, tmp_path: Path) -> None:
        """Schema version 3 reports must load through diff without error."""
        report = {
            "schema_version": "3",
            "generated_at": "2026-06-10T00:00:00",
            "annotations": [_ann_dict()],
        }
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        data = load_previous_report(path)
        assert data["schema_version"] == "3"
        assert len(data["annotations"]) == 1

    def test_v2_vs_v3_cross_version_diff(self, tmp_path: Path) -> None:
        """Diffing a v2 report against v3 annotations works (diff ignores license_attributions)."""
        previous = {
            "schema_version": "2",
            "generated_at": "2026-05-01T00:00:00",
            "annotations": [_ann_dict()],
        }
        path = tmp_path / "prev.json"
        path.write_text(json.dumps(previous))
        data = load_previous_report(path)
        current = [_ann(), _ann(rsid="rs4680", condition="COMT", gene="COMT")]
        diff = compute_diff(current, data["annotations"], data["generated_at"])
        assert len(diff.new) == 1
        assert diff.new[0].rsid == "rs4680"

    def test_v4_report_loads(self, tmp_path: Path) -> None:
        """Schema version 4 reports must load through diff without error."""
        report = {
            "schema_version": "4",
            "generated_at": "2026-06-11T00:00:00",
            "annotations": [_ann_dict()],
        }
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        data = load_previous_report(path)
        assert data["schema_version"] == "4"
        assert len(data["annotations"]) == 1

    def test_v3_vs_v4_cross_version_diff(self, tmp_path: Path) -> None:
        """Diffing a v3 report against v4 annotations works."""
        previous = {
            "schema_version": "3",
            "generated_at": "2026-06-01T00:00:00",
            "annotations": [_ann_dict()],
        }
        path = tmp_path / "prev.json"
        path.write_text(json.dumps(previous))
        data = load_previous_report(path)
        current = [_ann(), _ann(rsid="rs4680", condition="COMT", gene="COMT")]
        diff = compute_diff(current, data["annotations"], data["generated_at"])
        assert len(diff.new) == 1
        assert diff.new[0].rsid == "rs4680"


class TestSummarizeDiff:
    """Tests for the human-readable summary."""

    def test_no_changes(self) -> None:
        diff = DiffResult(previous_generated_at="2026-05-01T00:00:00")
        assert summarize_diff(diff) == "No changes since previous report."

    def test_new_only(self) -> None:
        diff = DiffResult(
            new=[_ann(), _ann(rsid="rs4680", condition="COMT", gene="COMT")],
            previous_generated_at="2026-05-01T00:00:00",
        )
        result = summarize_diff(diff)
        assert "2 new" in result
        assert "2026-05-01" in result

    def test_removed_only(self) -> None:
        diff = DiffResult(
            removed=[_ann_dict()],
            previous_generated_at="2026-05-01T00:00:00",
        )
        result = summarize_diff(diff)
        assert "1 removed" in result

    def test_changed_only(self) -> None:
        diff = DiffResult(
            changed=[
                ChangedAnnotation(
                    current=_ann(), previous_significance="old", previous_magnitude=5.0
                )
            ],
            previous_generated_at="2026-05-01T00:00:00",
        )
        result = summarize_diff(diff)
        assert "1 changed" in result

    def test_mixed(self) -> None:
        diff = DiffResult(
            new=[_ann()],
            removed=[_ann_dict(rsid="rs999")],
            changed=[
                ChangedAnnotation(
                    current=_ann(rsid="rs888", condition="X"),
                    previous_significance="old",
                    previous_magnitude=1.0,
                )
            ],
            previous_generated_at="2026-06-01T00:00:00",
        )
        result = summarize_diff(diff)
        assert "1 new" in result
        assert "1 removed" in result
        assert "1 changed" in result
        assert "2026-06-01" in result

    def test_no_date(self) -> None:
        diff = DiffResult(new=[_ann()], previous_generated_at="")
        result = summarize_diff(diff)
        assert result.startswith("Changes:")


class TestDiffAnnotationToDict:
    def test_serializes_changed_annotation(self) -> None:
        changed = ChangedAnnotation(
            current=_ann(significance="clinvar_likely_benign", magnitude=2.0),
            previous_significance="clinvar_pathogenic",
            previous_magnitude=9.0,
        )
        d = diff_annotation_to_dict(changed)
        assert d["significance"] == "clinvar_likely_benign"
        assert d["previous_significance"] == "clinvar_pathogenic"
        assert d["previous_magnitude"] == 9.0
        assert "is_must_include" not in d


def _allele_ann(alt: str, genotype: str = "AT") -> Annotation:
    """A ClinVar finding for one ALT of a multi-allelic site (2:5000 G>A,T)."""
    return Annotation(
        source="clinvar",
        rsid="rs900960021",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="ClinVar classifies this allele as Pathogenic",
        attribution="ClinVar",
        genotype_match=genotype,
        condition="Test condition",
        gene="GENE",
        alt=alt,
    )


def _public(annotations: list[Annotation]) -> list[dict]:
    from allelix.models import annotation_to_public_dict

    return [annotation_to_public_dict(a) for a in annotations]


class TestDiffKeepsAllelesApart:
    """Two ALTs at one variant with the same condition are two findings."""

    def test_second_allele_is_new(self) -> None:
        diff = compute_diff([_allele_ann("A"), _allele_ann("T")], _public([_allele_ann("A")]), "")
        assert [a.alt for a in diff.new] == ["T"]
        assert diff.removed == [] and diff.changed == []

    def test_dropped_allele_is_removed(self) -> None:
        diff = compute_diff([_allele_ann("A")], _public([_allele_ann("A"), _allele_ann("T")]), "")
        assert [d["alt"] for d in diff.removed] == ["T"]
        assert diff.new == [] and diff.changed == []

    def test_genotype_only_change_is_changed(self) -> None:
        diff = compute_diff([_allele_ann("A", "AA")], _public([_allele_ann("A", "AG")]), "")
        assert [c.current.genotype_match for c in diff.changed] == ["AA"]
        assert diff.new == [] and diff.removed == []

    def test_previous_entry_without_alt_is_compared_the_old_way(self) -> None:
        legacy = _public([_allele_ann("A", "AG")])
        for entry in legacy:
            del entry["alt"]
        diff = compute_diff([_allele_ann("A", "AA")], legacy, "")
        # Matched on the key without the allele; no genotype comparison.
        assert not diff.has_changes

    def test_schema_9_report_from_2_5_0_still_diffs(self, tmp_path: Path) -> None:
        from allelix.reports.json_report import render_json
        from tests.reports.test_html import _result

        out = tmp_path / "baseline.json"
        render_json(_result([_allele_ann("A")]), output_path=out)
        payload = json.loads(out.read_text())
        # 2.5.0 wrote schema 9: the same annotation fields, without the
        # schema 10 additions (VCF counts, panel reasons).
        payload["schema_version"] = "9"
        out.write_text(json.dumps(payload))
        previous = load_previous_report(out)
        diff = compute_diff(
            [_allele_ann("A"), _allele_ann("T")], previous["annotations"], previous["generated_at"]
        )
        assert [a.alt for a in diff.new] == ["T"]
        assert diff.removed == [] and diff.changed == []


class TestDiffKeepsGenotypesApart:
    """One report can hold the same allele with two genotypes (two records)."""

    def test_dropped_genotype_is_removed(self) -> None:
        previous = _public([_allele_ann("A", "AG"), _allele_ann("A", "AA")])
        diff = compute_diff([_allele_ann("A", "AA")], previous, "")
        assert [d["genotype_match"] for d in diff.removed] == ["AG"]
        assert diff.new == [] and diff.changed == []

    def test_row_order_is_not_a_change(self) -> None:
        previous = _public([_allele_ann("A", "AG"), _allele_ann("A", "AA")])
        diff = compute_diff([_allele_ann("A", "AA"), _allele_ann("A", "AG")], previous, "")
        assert not diff.has_changes

    def test_one_of_two_genotypes_changing_is_changed(self) -> None:
        previous = _public([_allele_ann("A", "AG"), _allele_ann("A", "AA")])
        diff = compute_diff([_allele_ann("A", "AA"), _allele_ann("A", "GG")], previous, "")
        assert [c.current.genotype_match for c in diff.changed] == ["GG"]
        assert diff.new == [] and diff.removed == []


def _cli_diff(tmp_path: Path, baseline_rows: list[str], current_rows: list[str]) -> dict:
    from click.testing import CliRunner

    from allelix.cli import main
    from tests.test_clinvar_matching_batch import _vcf, _write_clinvar

    data = tmp_path / "data"
    data.mkdir()
    _write_clinvar(data)
    args = ["--data-dir", str(data), "--no-update", "--build", "grch37"]
    baseline, current = tmp_path / "baseline.json", tmp_path / "current.json"
    runner = CliRunner()
    first = runner.invoke(
        main,
        [
            "analyze",
            str(_vcf(tmp_path / "b.vcf", baseline_rows)),
            *args,
            "--output",
            str(baseline),
        ],
    )
    assert first.exit_code == 0, first.output
    second = runner.invoke(
        main,
        [
            "analyze",
            str(_vcf(tmp_path / "c.vcf", current_rows)),
            *args,
            "--output",
            str(current),
            "--diff",
            str(baseline),
        ],
    )
    assert second.exit_code == 0, second.output
    return json.loads(current.read_text())["diff"]


_HET = "2\t1000\trs900227001\tG\tA\t.\tPASS\t.\tGT:GQ\t0/1:99"
_HOM = "2\t1000\trs900227001\tG\tA\t.\tPASS\t.\tGT:GQ\t1/1:99"


def test_cli_diff_reports_a_dropped_genotype_as_removed(tmp_path: Path) -> None:
    diff = _cli_diff(tmp_path, [_HET, _HOM], [_HOM])
    assert [d["genotype_match"] for d in diff["removed"]] == ["AG"]
    assert diff["new"] == [] and diff["changed"] == []


def test_cli_diff_ignores_row_order(tmp_path: Path) -> None:
    diff = _cli_diff(tmp_path, [_HET, _HOM], [_HOM, _HET])
    assert diff["new"] == [] and diff["removed"] == [] and diff["changed"] == []


def test_cli_diff_shows_a_genotype_only_change(tmp_path: Path) -> None:
    diff = _cli_diff(tmp_path, [_HET], [_HOM])
    assert diff["new"] == [] and diff["removed"] == []
    (changed,) = diff["changed"]
    assert (changed["previous_genotype_match"], changed["genotype_match"]) == ("AG", "AA")
    assert changed["previous_significance"] == changed["significance"]


def test_terminal_diff_shows_both_genotypes() -> None:
    from io import StringIO

    from rich.console import Console

    from allelix.reports.terminal import render_terminal_diff

    diff = compute_diff([_allele_ann("A", "AA")], _public([_allele_ann("A", "AG")]), "")
    buf = StringIO()
    render_terminal_diff(diff, Console(file=buf, force_terminal=False, width=200))
    assert "AG -> AA" in buf.getvalue()


def _summary(diff) -> tuple:
    """A diff as plain data, for comparing two diffs."""
    return (
        sorted((a.alt, a.genotype_match) for a in diff.new),
        sorted((d["alt"], d["genotype_match"]) for d in diff.removed),
        sorted((c.current.genotype_match, c.previous_genotype_match) for c in diff.changed),
    )


class TestDiffDoesNotDependOnOrder:
    """Leftover findings under one key pair the same way in any row order."""

    def test_baseline_order_does_not_matter(self) -> None:
        previous = [_allele_ann("A", "AG"), _allele_ann("A", "AA")]
        current = [_allele_ann("A", "AT")]
        forward = compute_diff(current, _public(previous), "")
        backward = compute_diff(current, _public(previous[::-1]), "")
        assert _summary(forward) == _summary(backward)
        assert len(forward.changed) == 1 and len(forward.removed) == 1

    def test_current_order_does_not_matter(self) -> None:
        previous = _public([_allele_ann("A", "AG"), _allele_ann("A", "AA")])
        current = [_allele_ann("A", "AT"), _allele_ann("A", "AC")]
        forward = compute_diff(current, previous, "")
        backward = compute_diff(current[::-1], previous, "")
        assert _summary(forward) == _summary(backward)
        assert forward.new == [] and forward.removed == []
        assert len(forward.changed) == 2


class TestBaselineInputValidation:
    """Malformed `input` / `input.file` baseline shapes fail cleanly with ValueError."""

    @pytest.mark.parametrize("bad_input", [[], "file.vcf", 42, True])
    def test_non_object_input_rejected(self, tmp_path: Path, bad_input: object) -> None:
        baseline = tmp_path / "bad_input.json"
        baseline.write_text(
            json.dumps({"schema_version": "16", "annotations": [], "input": bad_input}),
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match="'input' must be an object"):
            load_previous_report(baseline)

    @pytest.mark.parametrize("bad_file", [[], {}, 42, True])
    def test_non_string_input_file_rejected(self, tmp_path: Path, bad_file: object) -> None:
        baseline = tmp_path / "bad_file.json"
        baseline.write_text(
            json.dumps({"schema_version": "16", "annotations": [], "input": {"file": bad_file}}),
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match=r"'input\.file' must be a string"):
            load_previous_report(baseline)

    @pytest.mark.parametrize(
        "valid_input",
        [None, {}, {"file": None}, {"file": "sample.vcf", "build": "GRCh38"}],
    )
    def test_valid_or_absent_input_accepted(self, tmp_path: Path, valid_input: object) -> None:
        payload: dict[str, object] = {"schema_version": "16", "annotations": []}
        if valid_input is not None:
            payload["input"] = valid_input
        baseline = tmp_path / "ok.json"
        baseline.write_text(json.dumps(payload), encoding="utf-8")
        loaded = load_previous_report(baseline)
        assert loaded["schema_version"] == "16"


class TestCrossBuildRsidlessPairing:
    """Cross-build --diff pairs rsID-less ClinVar findings by stable allele ID only."""

    @staticmethod
    def _rsidless_clinvar(
        *,
        pos: int,
        allele_id: str | None = "42",
        significance: str = "clinvar_pathogenic",
        magnitude: float = 8.0,
        alt: str = "A",
        genotype_match: str = "AG",
        condition: str = "Synthetic syndrome",
        gene: str = "SYN1",
    ) -> Annotation:
        refs = [f"clinvar:allele/{allele_id}"] if allele_id is not None else []
        return Annotation(
            source="clinvar",
            rsid="",
            significance=significance,
            category="clinical",
            magnitude=magnitude,
            description=f"{gene}: {condition}",
            attribution="ClinVar",
            genotype_match=genotype_match,
            gene=gene,
            condition=condition,
            alt=alt,
            locus=("1", pos),
            locus_ref="G",
            references=refs,
        )

    def test_same_allele_id_pairs_across_builds_as_unchanged(self) -> None:
        prev = _public([self._rsidless_clinvar(pos=200100, allele_id="777")])
        curr = [self._rsidless_clinvar(pos=300100, allele_id="777")]
        diff = compute_diff(curr, prev, "2026-01-01", ignore_sites=True)
        assert diff.new == [] and diff.removed == [] and diff.changed == []

    def test_same_allele_id_reclassification_pairs_as_changed_across_builds(self) -> None:
        prev = _public(
            [
                self._rsidless_clinvar(
                    pos=200100, allele_id="777", significance="clinvar_pathogenic", magnitude=8.0
                )
            ]
        )
        curr = [
            self._rsidless_clinvar(
                pos=300100, allele_id="777", significance="clinvar_benign", magnitude=1.0
            )
        ]
        diff = compute_diff(curr, prev, "2026-01-01", ignore_sites=True)
        assert diff.new == [] and diff.removed == []
        assert len(diff.changed) == 1
        assert diff.changed[0].previous_significance == "clinvar_pathogenic"
        assert diff.changed[0].current.significance == "clinvar_benign"

    def test_distinct_allele_ids_with_same_gene_condition_ref_alt_never_pair(self) -> None:
        prev = _public([self._rsidless_clinvar(pos=200100, allele_id="777")])
        curr = [self._rsidless_clinvar(pos=300100, allele_id="888")]
        diff = compute_diff(curr, prev, "2026-01-01", ignore_sites=True)
        assert len(diff.new) == 1 and len(diff.removed) == 1 and diff.changed == []

    def test_rsidless_without_stable_reference_never_pairs_heuristically(self) -> None:
        prev = _public([self._rsidless_clinvar(pos=200100, allele_id=None)])
        curr = [self._rsidless_clinvar(pos=300100, allele_id=None)]
        diff = compute_diff(curr, prev, "2026-01-01", ignore_sites=True)
        assert len(diff.new) == 1 and len(diff.removed) == 1 and diff.changed == []

    def test_multiplicity_and_multiallelic_distinctions_preserved_across_builds(self) -> None:
        prev = _public(
            [
                self._rsidless_clinvar(pos=200100, allele_id="777", alt="A", genotype_match="AG"),
                self._rsidless_clinvar(pos=200100, allele_id="777", alt="A", genotype_match="AA"),
                self._rsidless_clinvar(pos=200100, allele_id="778", alt="C", genotype_match="CG"),
            ]
        )
        curr = [
            self._rsidless_clinvar(pos=300100, allele_id="777", alt="A", genotype_match="AG"),
            self._rsidless_clinvar(pos=300100, allele_id="778", alt="C", genotype_match="CG"),
        ]
        diff = compute_diff(curr, prev, "2026-01-01", ignore_sites=True)
        assert diff.new == [] and diff.changed == []
        assert len(diff.removed) == 1 and diff.removed[0]["genotype_match"] == "AA"

    def test_same_build_still_uses_locus_even_when_allele_id_matches(self) -> None:
        prev = _public([self._rsidless_clinvar(pos=200100, allele_id="777")])
        curr = [self._rsidless_clinvar(pos=300100, allele_id="777")]
        diff = compute_diff(curr, prev, "2026-01-01", ignore_sites=False)
        assert len(diff.new) == 1 and len(diff.removed) == 1 and diff.changed == []


class TestUnchangedSiblingSiteLabeling:
    """Changed/new/removed rows show chrom:pos when another site of the same rsID is unchanged."""

    @staticmethod
    def _site_ann(pos: int, sig: str, mag: float) -> Annotation:
        return Annotation(
            source="clinvar",
            rsid="rs900529101",
            significance=sig,
            category="clinical",
            magnitude=mag,
            description=f"Site {pos}",
            attribution="ClinVar",
            genotype_match="AG",
            gene="GENE1",
            condition="Condition",
            alt="A",
            locus=("1", pos),
            locus_ref="G",
        )

    def test_changed_row_labeled_when_sibling_site_is_unchanged(self, tmp_path: Path) -> None:
        from io import StringIO

        from rich.console import Console

        from allelix.reports._pipeline import AnalysisResult
        from allelix.reports.diff import diff_site_label, diff_sites
        from allelix.reports.html import render_html
        from allelix.reports.terminal import render_terminal_diff

        prev = _public(
            [
                self._site_ann(1000, "clinvar_pathogenic", 8.0),
                self._site_ann(5000, "clinvar_benign", 1.0),
            ]
        )
        curr = [
            self._site_ann(1000, "clinvar_pathogenic", 8.0),  # unchanged!
            self._site_ann(5000, "clinvar_pathogenic", 8.0),  # changed!
        ]
        diff = compute_diff(curr, prev, "2026-01-01")
        assert len(diff.changed) == 1 and not diff.new and not diff.removed
        sites = diff_sites(diff)
        assert sites["rs900529101"] == {("1", 1000), ("1", 5000)}
        assert diff_site_label(annotation_to_public_dict(diff.changed[0].current), sites) == (
            "1:5000"
        )

        # Terminal diff shows 1:5000 under the rsID.
        buf = StringIO()
        render_terminal_diff(diff, Console(file=buf, force_terminal=False, width=200))
        term = buf.getvalue()
        assert "rs900529101" in term and "1:5000" in term

        # HTML diff banner shows "rs900529101 at 1:5000".
        result = AnalysisResult(
            file_path=tmp_path / "sample.vcf",
            parser_name="vcf",
            parser_display_name="VCF",
            sample_id="S1",
            build="GRCh38",
            total_variants=2,
            skipped_count=0,
            annotators_used=[("clinvar", "20260101")],
            annotations=curr,
        )
        out_html = tmp_path / "report.html"
        render_html(result, output_path=out_html, min_magnitude=0.0, diff=diff)
        assert "rs900529101 at 1:5000" in out_html.read_text(encoding="utf-8")

    def test_single_site_changed_row_stays_unlabeled(self) -> None:
        from allelix.reports.diff import diff_site_label, diff_sites

        prev = _public([self._site_ann(5000, "clinvar_benign", 1.0)])
        curr = [self._site_ann(5000, "clinvar_pathogenic", 8.0)]
        diff = compute_diff(curr, prev, "2026-01-01")
        sites = diff_sites(diff)
        assert diff_site_label(annotation_to_public_dict(diff.changed[0].current), sites) is None

    def test_cross_build_single_site_reclassification_is_not_falsely_labeled_ambiguous(
        self,
    ) -> None:
        from allelix.reports.diff import diff_site_label, diff_sites

        prev = _public([self._site_ann(200100, "clinvar_benign", 1.0)])
        curr = [self._site_ann(300100, "clinvar_pathogenic", 8.0)]
        diff = compute_diff(curr, prev, "2026-01-01", ignore_sites=True)
        assert len(diff.changed) == 1
        sites = diff_sites(diff)
        assert diff_site_label(annotation_to_public_dict(diff.changed[0].current), sites) is None

    def test_diff_bom_deep_nesting_numeric_versions_and_disjoint_summary(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import json

        from allelix.reports.diff import DiffResult, load_previous_report, summarize_diff

        # UTF-8 BOM baseline loads cleanly.
        bom_path = tmp_path / "bom.json"
        bom_path.write_bytes(
            b"\xef\xbb\xbf"
            b'{"schema_version": "19", "generated_at": "2026-12-09", '
            b'"filters": {"only": null}, "sources": [], "annotations": []}'
        )
        assert load_previous_report(bom_path)["schema_version"] == "19"

        # Unsupported schema version error lists supported versions in numeric order.
        bad_ver = tmp_path / "bad_ver.json"
        bad_ver.write_text('{"schema_version": "99", "annotations": []}', encoding="utf-8")
        with pytest.raises(ValueError, match=r"\['1', '2', '3'.*'18', '19'\]"):
            load_previous_report(bad_ver)

        # Deeply nested JSON raising RecursionError is converted to a clean ValueError.
        deep_path = tmp_path / "deep.json"
        deep_path.write_text("{}", encoding="utf-8")
        monkeypatch.setattr(
            json,
            "loads",
            lambda _s: (_ for _ in ()).throw(RecursionError("maximum recursion depth exceeded")),
        )
        with pytest.raises(ValueError, match="Cannot parse"):
            load_previous_report(deep_path)

        # Disjoint scopes summary does not falsely report "No changes since previous report."
        disjoint = DiffResult(no_common_sources=True)
        assert summarize_diff(disjoint) == "No primary sources in common; nothing compared."
