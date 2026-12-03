# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for the unified analysis pipeline."""

from __future__ import annotations

import contextlib
from typing import TYPE_CHECKING

import pytest

from allelix.annotators.clinvar import ClinVarAnnotator
from allelix.annotators.pharmgkb import PharmGKBAnnotator
from allelix.models import Variant
from allelix.parsers.myhappygenes import MyHappyGenesParser
from allelix.reports._pipeline import AnalysisResult, run_analysis
from allelix.utils.build_detect import (
    BUILD_GRCH36,
    BUILD_GRCH37,
    BUILD_GRCH38,
    KNOWN_SNP_POSITIONS,
    BuildDecisionError,
)

if TYPE_CHECKING:
    from pathlib import Path


def _ann(**overrides):
    from allelix.models import Annotation

    defaults = {
        "source": "clinvar",
        "rsid": "rs1",
        "significance": "clinvar_pathogenic",
        "category": "clinical",
        "magnitude": 5.0,
        "description": "x",
        "attribution": "ClinVar",
        "genotype_match": "A",
        "gene": "GENE1",
    }
    defaults.update(overrides)
    return Annotation(**defaults)


class TestAnalysisResultFilter:
    def _result(self, annotations) -> AnalysisResult:
        from pathlib import Path

        return AnalysisResult(
            file_path=Path("dummy.txt"),
            parser_name="x",
            parser_display_name="X",
            sample_id="S",
            build="GRCh37",
            total_variants=0,
            skipped_count=0,
            annotators_used=[],
            annotations=annotations,
        )

    def test_min_magnitude_excludes_low(self):
        r = self._result([_ann(rsid="lo", magnitude=2), _ann(rsid="hi", magnitude=8)])
        kept = r.filter(min_magnitude=5)
        assert [a.rsid for a in kept] == ["hi"]

    def test_category_filter(self):
        r = self._result([_ann(rsid="c", category="clinical"), _ann(rsid="p", category="pharma")])
        assert [a.rsid for a in r.filter(category="pharma")] == ["p"]

    def test_genes_filter_case_insensitive(self):
        r = self._result([_ann(rsid="m", gene="MTHFR"), _ann(rsid="b", gene="BRCA1")])
        kept = r.filter(genes={"mthfr"})
        assert [a.rsid for a in kept] == ["m"]

    def test_sort_is_magnitude_then_rsid(self):
        r = self._result(
            [
                _ann(rsid="rs2", magnitude=5),
                _ann(rsid="rs1", magnitude=5),
                _ann(rsid="rs3", magnitude=8),
            ]
        )
        kept = r.filter()
        assert [a.rsid for a in kept] == ["rs3", "rs1", "rs2"]

    def test_rsids_filter_case_insensitive(self):
        r = self._result([_ann(rsid="rs1801133"), _ann(rsid="rs4680")])
        kept = r.filter(rsids={"RS1801133"})
        assert [a.rsid for a in kept] == ["rs1801133"]

    def test_genes_and_rsids_combine_with_or(self):
        r = self._result(
            [
                _ann(rsid="rs1", gene="MTHFR"),
                _ann(rsid="rs4680", gene="COMT"),
                _ann(rsid="rsXX", gene="OTHER"),
            ]
        )
        kept = r.filter(genes={"MTHFR"}, rsids={"rs4680"})
        assert sorted(a.rsid for a in kept) == ["rs1", "rs4680"]

    def test_empty_genes_set_matches_nothing(self):
        """An empty filter set != None: explicit "match nothing", empty report."""
        r = self._result([_ann(rsid="rs1", gene="MTHFR")])
        kept = r.filter(genes=frozenset())
        assert kept == []

    def test_empty_rsids_set_matches_nothing(self):
        r = self._result([_ann(rsid="rs1", gene="MTHFR")])
        kept = r.filter(rsids=frozenset())
        assert kept == []

    def test_both_empty_sets_match_nothing(self):
        r = self._result([_ann(rsid="rs1", gene="MTHFR")])
        kept = r.filter(genes=frozenset(), rsids=frozenset())
        assert kept == []

    def test_none_means_no_filter(self):
        """None on both means no gene/rsid filter — every annotation passes."""
        r = self._result([_ann(rsid="rs1", gene="MTHFR"), _ann(rsid="rs2", gene="COMT")])
        kept = r.filter(genes=None, rsids=None)
        assert len(kept) == 2

    def test_gene_none_with_rsid_filter_does_not_crash(self):
        """GWAS/intergenic annotations have gene=None; filter must not crash."""
        r = self._result([_ann(rsid="rs1", gene=None), _ann(rsid="rs2", gene="MTHFR")])
        kept = r.filter(rsids={"rs1"})
        assert [a.rsid for a in kept] == ["rs1"]


class TestPanelCoverage:
    """Panel coverage distinguishes "not on chip" (state 3) from
    "genotyped but no findings" (state 2) from "genotyped with findings"
    (state 1)."""

    def _result(self, **kwargs) -> AnalysisResult:
        from pathlib import Path

        defaults = dict(
            file_path=Path("dummy.txt"),
            parser_name="x",
            parser_display_name="X",
            sample_id="S",
            build="GRCh37",
            total_variants=0,
            skipped_count=0,
            annotators_used=[],
            annotations=[],
        )
        defaults.update(kwargs)
        return AnalysisResult(**defaults)

    def test_no_panel_returns_none(self):
        """No filter-file supplied → panel_coverage() is None and
        nothing should render."""
        r = self._result()
        assert r.panel_coverage() is None

    def test_classifies_four_states(self):
        """A panel of 5 rsIDs: one with findings, one genotyped with no
        annotations, one a no-call, two not on the chip (ADR-0051)."""
        panel = frozenset({"rs1", "rs2", "rs3", "rs4", "rs5"})
        r = self._result(
            panel_rsids=panel,
            genotyped_panel_rsids=frozenset({"rs1", "rs2", "rs5"}),
            panel_annotated_rsids=frozenset({"rs1"}),
            no_call_panel_rsids=frozenset({"rs5"}),
            panel_genotypes={"rs1": "C/T", "rs2": "C/C", "rs5": "-/-"},
        )
        cov = r.panel_coverage()
        assert cov is not None
        assert cov["requested"] == 5
        assert cov["counts"] == {
            "annotated": 1,
            "typed_no_annotation": 1,
            "no_call": 1,
            "not_on_chip": 2,
        }
        assert [(v["rsid"], v["state"], v["genotype"]) for v in cov["variants"]] == [
            ("rs1", "annotated", "C/T"),
            ("rs2", "typed_no_annotation", "C/C"),
            ("rs5", "no_call", "-/-"),
            ("rs3", "not_on_chip", None),
            ("rs4", "not_on_chip", None),
        ]

    def test_annotated_wins_over_no_call(self):
        """A half call with a shown finding is annotated."""
        r = self._result(
            panel_rsids=frozenset({"rs1"}),
            genotyped_panel_rsids=frozenset({"rs1"}),
            no_call_panel_rsids=frozenset({"rs1"}),
            panel_genotypes={"rs1": "T/."},
            annotations=[_ann(rsid="rs1", magnitude=9.0)],
        )
        cov = r.panel_coverage(r.filter())
        assert cov is not None
        (variant,) = cov["variants"]
        assert (variant["state"], variant["genotype"], variant["annotation_count"]) == (
            "annotated",
            "T/.",
            1,
        )

    def test_all_genotyped_with_findings_clean_coverage(self):
        """Happy path: every panel rsID was both genotyped and produced
        an annotation. missing + no_findings are both empty."""
        panel = frozenset({"rs1", "rs2"})
        r = self._result(
            panel_rsids=panel,
            genotyped_panel_rsids=frozenset({"rs1", "rs2"}),
            panel_annotated_rsids=frozenset({"rs1", "rs2"}),
        )
        cov = r.panel_coverage()
        assert cov is not None
        assert cov["counts"] == {
            "annotated": 2,
            "typed_no_annotation": 0,
            "no_call": 0,
            "not_on_chip": 0,
        }

    def test_nothing_genotyped_all_missing(self):
        """The chip didn't carry any of the requested rsIDs."""
        panel = frozenset({"rs1", "rs2"})
        r = self._result(panel_rsids=panel)
        cov = r.panel_coverage()
        assert cov is not None
        assert cov["counts"]["not_on_chip"] == 2
        assert [v["rsid"] for v in cov["variants"]] == ["rs1", "rs2"]

    def test_run_analysis_populates_coverage(
        self, mock_mhg_path: Path, all_annotators_data_dir: Path
    ):
        """End-to-end: panel_rsids passed into run_analysis are
        recorded on AnalysisResult, and the genotyped/annotated sets
        come from the actual pipeline pass."""
        parser = MyHappyGenesParser()
        annotators = [
            ClinVarAnnotator(all_annotators_data_dir),
            PharmGKBAnnotator(all_annotators_data_dir),
        ]
        # rs1801133 is in the MHG fixture AND has ClinVar findings;
        # rs999999999 is a synthetic ClinVar rsID never on a real chip.
        panel = frozenset({"rs1801133", "rs999999999"})
        result = run_analysis(mock_mhg_path, parser, annotators, panel_rsids=panel)
        cov = result.panel_coverage()
        assert cov is not None
        assert cov["requested"] == 2
        states = {v["rsid"]: v["state"] for v in cov["variants"]}
        assert states["rs999999999"] == "not_on_chip"
        assert states["rs1801133"] == "annotated"

    def test_sub_floor_panel_rsid_is_typed_no_annotation(self):
        """The renderer's post-filter list decides "annotated".

        A panel rsID whose only annotation is below the display floor is
        ``typed_no_annotation``, not annotated, so it is never counted as
        a finding the report does not show. The four counts sum to
        ``requested``.
        """
        panel = frozenset({"rs_displayed", "rs_subfloor", "rs_notonchip"})
        r = self._result(
            panel_rsids=panel,
            genotyped_panel_rsids=frozenset({"rs_displayed", "rs_subfloor"}),
            panel_annotated_rsids=frozenset({"rs_displayed", "rs_subfloor"}),
            annotations=[
                _ann(rsid="rs_displayed", magnitude=9.0),
                _ann(rsid="rs_subfloor", magnitude=2.0),
            ],
        )
        filtered = r.filter(min_magnitude=5.0)
        assert [a.rsid for a in filtered] == ["rs_displayed"]
        cov = r.panel_coverage(filtered)
        assert cov is not None
        assert cov["counts"] == {
            "annotated": 1,
            "typed_no_annotation": 1,
            "no_call": 0,
            "not_on_chip": 1,
        }
        assert sum(cov["counts"].values()) == cov["requested"] == 3
        states = {v["rsid"]: v["state"] for v in cov["variants"]}
        assert states["rs_subfloor"] == "typed_no_annotation"


class TestRunAnalysis:
    def test_streams_and_collects(self, mock_mhg_path: Path, all_annotators_data_dir: Path):
        parser = MyHappyGenesParser()
        annotators = [
            ClinVarAnnotator(all_annotators_data_dir),
            PharmGKBAnnotator(all_annotators_data_dir),
        ]
        result = run_analysis(mock_mhg_path, parser, annotators)
        assert result.parser_name == "myhappygenes"
        assert result.sample_id == "MHG000001"
        assert result.total_variants == 2016
        assert any(a.source == "clinvar" for a in result.annotations)
        assert any(a.source == "pharmgkb" for a in result.annotations)
        # ADR-0021: composite version reports both builds when annotator
        # manages both. Single-build instances collapse to a single part.
        clinvar_versions = [v for name, v in result.annotators_used if name == "clinvar"]
        assert clinvar_versions, "ClinVar annotator missing from used set"
        assert "20260101" in clinvar_versions[0]

    def test_annotator_connections_closed_after_run(
        self,
        cm_stack,
        mock_mhg_path: Path,
        clinvar_data_dir: Path,
    ):
        parser = MyHappyGenesParser()
        ann = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        run_analysis(mock_mhg_path, parser, [ann])
        # ExitStack closed every per-build connection.
        assert ann._conns == {}


def _vcf_text(contigs: list[str], rows: list[tuple[str, int, str]]) -> str:
    """A one-sample VCF with the given ``##contig`` bodies and (chrom, pos, id) rows."""
    from allelix.utils.build_detect import _SEED_AT_LOCUS, KNOWN_SNP_ALLELES

    head = "".join(f"##contig=<{c}>\n" for c in contigs)
    lines = []
    for c, p, i in rows:
        bare = c[3:] if c.lower().startswith("chr") else c
        hit = _SEED_AT_LOCUS.get((bare, p)) if not i.startswith("rs") else None
        if hit is not None:
            ref, alts = KNOWN_SNP_ALLELES[hit[0]]
            alt = sorted(alts)[0]
        else:
            ref, alt = "A", "G"
        lines.append(f"{c}\t{p}\t{i}\t{ref}\t{alt}\t50\tPASS\t.\tGT\t0/1\n")
    body = "".join(lines)
    return (
        "##fileformat=VCFv4.2\n"
        + head
        + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + body
    )


def _seed_rows(build: str, *, prefix: str = "") -> list[tuple[str, int, str]]:
    return [
        (f"{prefix}{entry[build][0]}", entry[build][1], ".")
        for entry in KNOWN_SNP_POSITIONS.values()
        if build in entry
    ]


class TestBuildDecisionInPipeline:
    """ADR-0044: the build is decided before annotation, from the file's evidence."""

    @staticmethod
    def _chip(tmp_path: Path, label: str | None, rows: list[tuple[str, str, int]]) -> Path:
        header = f"# using human reference build {label} coordinates.\n" if label else ""
        lines = "".join(f"{r}\t{c}\t{p}\tA\tG\n" for r, c, p in rows)
        path = tmp_path / "chip.txt"
        path.write_text(
            "# MyHappyGenes [TEMPUS]\n"
            + header
            + "# Sample ID\tMHG1\n"
            + "SNP Name\tChr\tPosition\tAllele1 - Forward\tAllele2 - Forward\n"
            + lines
        )
        return path

    @staticmethod
    def _seed_chip_rows(build: str, *, noisy: int = 0) -> list[tuple[str, str, int]]:
        rows = []
        for n, (rsid, entry) in enumerate(KNOWN_SNP_POSITIONS.items()):
            chrom, pos = entry[build]
            rows.append((rsid, chrom, 99_999_999 if n < noisy else pos))
        return rows

    def test_four_of_five_overrides_disagreeing_label(self, tmp_path: Path) -> None:
        rows = self._seed_chip_rows(BUILD_GRCH38, noisy=1)[:5]
        result = run_analysis(self._chip(tmp_path, "37.1", rows), MyHappyGenesParser(), [])
        diag = result.build_diagnostics
        assert result.build == BUILD_GRCH38
        assert diag is not None
        assert (diag.source, diag.file_label, diag.mismatch) == ("seeds", BUILD_GRCH37, True)
        assert (diag.matched_count, diag.inspected_count) == (4, 5)

    def test_three_of_four_against_the_label_stops(self, tmp_path: Path) -> None:
        """2.4.0 used the label here and annotated with the wrong build."""
        rows = self._seed_chip_rows(BUILD_GRCH38, noisy=1)[:4]
        with pytest.raises(BuildDecisionError, match="point to GRCh38 but the file says GRCh37"):
            run_analysis(self._chip(tmp_path, "37.1", rows), MyHappyGenesParser(), [])

    def test_tentative_grch36_fails_safe(self, tmp_path: Path) -> None:
        grch36 = [r for r in KNOWN_SNP_POSITIONS if BUILD_GRCH36 in KNOWN_SNP_POSITIONS[r]]
        rows = [(r, *KNOWN_SNP_POSITIONS[r][BUILD_GRCH36]) for r in grch36[:3]]
        rows.append((grch36[3], KNOWN_SNP_POSITIONS[grch36[3]][BUILD_GRCH36][0], 99_999_999))
        result = run_analysis(self._chip(tmp_path, "37.1", rows), MyHappyGenesParser(), [])
        assert result.build == BUILD_GRCH36
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.tentative_grch36
        assert result.build_diagnostics.detected_build == BUILD_GRCH36
        assert result.build_diagnostics.mismatch

    def test_below_threshold_seeds_agreeing_with_the_label_keep_it(self, tmp_path: Path) -> None:
        """3/4 GRCh37 under a GRCh37 label: not confident, not contradicting."""
        rows = self._seed_chip_rows(BUILD_GRCH37, noisy=1)[:4]
        result = run_analysis(self._chip(tmp_path, "37.1", rows), MyHappyGenesParser(), [])
        diag = result.build_diagnostics
        assert result.build == BUILD_GRCH37
        assert diag is not None
        assert (diag.source, diag.position_confident, diag.mismatch) == (
            "file_label",
            False,
            False,
        )
        assert (diag.matched_count, diag.inspected_count) == (3, 4)

    @staticmethod
    def _tie_rows(first: str, second: str) -> list[tuple[str, str, int]]:
        """Two seeds on ``first``, two on ``second`` (seeds that have both builds)."""
        both = [r for r, e in KNOWN_SNP_POSITIONS.items() if first in e and second in e]
        rows = [(r, *KNOWN_SNP_POSITIONS[r][first]) for r in both[:2]]
        rows += [(r, *KNOWN_SNP_POSITIONS[r][second]) for r in both[2:4]]
        return sorted(rows, key=lambda r: (int(r[1]), r[2]))

    def test_chip_tie_including_the_label_proceeds_inconclusive(self, tmp_path: Path) -> None:
        rows = self._tie_rows(BUILD_GRCH37, BUILD_GRCH38)
        result = run_analysis(self._chip(tmp_path, "37.1", rows), MyHappyGenesParser(), [])
        diag = result.build_diagnostics
        assert result.build == BUILD_GRCH37
        assert diag is not None
        assert diag.source == "file_label"
        assert diag.inconclusive
        assert (diag.tied_builds, diag.tied_votes) == ((BUILD_GRCH37, BUILD_GRCH38), 2)
        assert diag.evidence()["seeds_tied"] == [BUILD_GRCH37, BUILD_GRCH38]

    def test_chip_tie_excluding_the_label_stops(self, tmp_path: Path) -> None:
        """No GRCh36 in the tie: a GRCh36 label against a 37/38 tie stops."""
        rows = self._tie_rows(BUILD_GRCH37, BUILD_GRCH38)
        with pytest.raises(BuildDecisionError, match="tied between GRCh37 and GRCh38"):
            run_analysis(self._chip(tmp_path, "36", rows), MyHappyGenesParser(), [])

    def test_chip_grch36_tie_takes_the_fail_safe(self, tmp_path: Path) -> None:
        """A 36/38 tie under a 37.1 label means GRCh36 (fail-safe), with the warning."""
        rows = self._tie_rows(BUILD_GRCH36, BUILD_GRCH38)
        result = run_analysis(self._chip(tmp_path, "37.1", rows), MyHappyGenesParser(), [])
        diag = result.build_diagnostics
        assert result.build == BUILD_GRCH36
        assert diag is not None
        assert (diag.source, diag.tentative_grch36, diag.mismatch) == ("seeds", True, True)
        assert diag.inconclusive
        assert diag.tied_builds == (BUILD_GRCH36, BUILD_GRCH38)

    def test_override_beats_a_grch36_tie(self, tmp_path: Path) -> None:
        rows = self._tie_rows(BUILD_GRCH36, BUILD_GRCH38)
        result = run_analysis(
            self._chip(tmp_path, "37.1", rows),
            MyHappyGenesParser(),
            [],
            build_override=BUILD_GRCH38,
        )
        assert result.build == BUILD_GRCH38
        assert result.build_diagnostics is not None
        assert not result.build_diagnostics.inconclusive

    def test_unlabelled_chip_tie_with_the_default_proceeds(self, tmp_path: Path) -> None:
        rows = self._tie_rows(BUILD_GRCH37, BUILD_GRCH38)
        result = run_analysis(self._chip(tmp_path, None, rows), MyHappyGenesParser(), [])
        assert result.build == BUILD_GRCH37
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.source == "default"
        assert result.build_diagnostics.inconclusive

    def test_unlabelled_chip_tie_without_the_default_takes_the_fail_safe(
        self, tmp_path: Path
    ) -> None:
        rows = self._tie_rows(BUILD_GRCH36, BUILD_GRCH38)
        result = run_analysis(self._chip(tmp_path, None, rows), MyHappyGenesParser(), [])
        assert result.build == BUILD_GRCH36
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.tentative_grch36
        assert result.build_diagnostics.inconclusive

    def _tie_vcf(self, tmp_path: Path, first: str, second: str, contigs: list[str]) -> Path:
        records = [(c, p, ".") for _, c, p in self._tie_rows(first, second)]
        vcf = tmp_path / "tie.vcf"
        vcf.write_text(_vcf_text(contigs, records))
        return vcf

    def test_vcf_late_tie_including_the_lengths_build_proceeds(self, tmp_path: Path) -> None:
        from allelix.parsers.vcf import VcfParser

        vcf = self._tie_vcf(tmp_path, BUILD_GRCH37, BUILD_GRCH38, ["ID=1,length=249250621"])
        result = run_analysis(vcf, VcfParser(), [])
        diag = result.build_diagnostics
        assert result.build == BUILD_GRCH37
        assert diag is not None
        assert diag.source == "contig_lengths"
        assert diag.inconclusive
        assert diag.tied_builds == (BUILD_GRCH37, BUILD_GRCH38)

    def test_vcf_late_tie_excluding_the_lengths_build_stops(self, tmp_path: Path) -> None:
        from allelix.parsers.vcf import VcfParser

        vcf = self._tie_vcf(tmp_path, BUILD_GRCH36, BUILD_GRCH38, ["ID=1,length=249250621"])
        with pytest.raises(BuildDecisionError, match="tied between GRCh36 and GRCh38"):
            run_analysis(vcf, VcfParser(), [])

    def test_vcf_assembly_tie(self, tmp_path: Path) -> None:
        """No contig lengths: the assembly label is the build that would decide."""
        from allelix.parsers.vcf import VcfParser

        ok = self._tie_vcf(tmp_path, BUILD_GRCH37, BUILD_GRCH38, ["ID=1,assembly=GRCh37"])
        result = run_analysis(ok, VcfParser(), [])
        assert result.build == BUILD_GRCH37
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.inconclusive
        grch36_tie = self._tie_vcf(tmp_path, BUILD_GRCH36, BUILD_GRCH38, ["ID=1,assembly=GRCh37"])
        result = run_analysis(grch36_tie, VcfParser(), [])
        assert result.build == BUILD_GRCH36  # no contig lengths: the GRCh36 fail-safe
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.tentative_grch36

    def test_vcf_late_grch36_tie_keeps_the_contig_length_build(self, tmp_path: Path) -> None:
        """Contig lengths decided, so no GRCh36 fail-safe: GRCh37 is in the 36/37 tie."""
        from allelix.parsers.vcf import VcfParser

        vcf = self._tie_vcf(tmp_path, BUILD_GRCH36, BUILD_GRCH37, ["ID=1,length=249250621"])
        result = run_analysis(vcf, VcfParser(), [])
        assert result.build == BUILD_GRCH37
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.source == "contig_lengths"
        assert result.build_diagnostics.inconclusive

    def test_zero_vote_seeds_stop_a_labelled_chip(self, tmp_path: Path) -> None:
        """Seed rsIDs at no build's position are evidence against the label: stop."""
        rows = [
            (r, KNOWN_SNP_POSITIONS[r][BUILD_GRCH37][0], 7) for r in list(KNOWN_SNP_POSITIONS)[:3]
        ]
        chip = self._chip(tmp_path, "37.1", sorted(rows, key=lambda r: int(r[1])))
        with pytest.raises(BuildDecisionError, match="match none of the supported builds"):
            run_analysis(chip, MyHappyGenesParser(), [])
        forced = run_analysis(chip, MyHappyGenesParser(), [], build_override=BUILD_GRCH37)
        assert forced.build == BUILD_GRCH37

    def test_zero_vote_seeds_do_not_stop_a_contig_length_decision(self, tmp_path: Path) -> None:
        from allelix.parsers.vcf import VcfParser

        records = [
            (KNOWN_SNP_POSITIONS[r][BUILD_GRCH37][0], 7, r) for r in list(KNOWN_SNP_POSITIONS)[:3]
        ]
        vcf = tmp_path / "lengths.vcf"
        vcf.write_text(_vcf_text(["ID=1,length=249250621"], sorted(records)))
        result = run_analysis(vcf, VcfParser(), [])
        diag = result.build_diagnostics
        assert result.build == BUILD_GRCH37
        assert diag is not None
        assert diag.source == "contig_lengths"
        assert (diag.detected_build, diag.inspected_count) == (None, 3)

    def test_unlabelled_chip_without_seeds_stops(self, tmp_path: Path) -> None:
        """An X-only export carries none of the autosomal seeds: stop."""
        rows = [(f"rs99{n:05d}", "X", 2_700_000 + n) for n in range(50)]
        chip = self._chip(tmp_path, None, rows)
        with pytest.raises(BuildDecisionError, match="carries no known-SNP positions"):
            run_analysis(chip, MyHappyGenesParser(), [])
        result = run_analysis(chip, MyHappyGenesParser(), [], build_override=BUILD_GRCH37)
        assert result.build == BUILD_GRCH37
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.source == "override"

    def test_override_passes_mixed_lengths_and_no_evidence(self, tmp_path: Path) -> None:
        """--build passes mixed contig lengths and a file with no evidence."""
        from pathlib import Path

        from allelix.parsers.vcf import VcfParser

        mixed = Path(__file__).parent.parent / "fixtures" / "mock_vcf_mixed_contigs.vcf"
        bare = tmp_path / "bare.vcf"
        bare.write_text(_vcf_text(["ID=1"], [("1", 1_000_000, ".")]))
        for vcf in (mixed, bare):
            result = run_analysis(vcf, VcfParser(), [], build_override=BUILD_GRCH38)
            assert result.build == BUILD_GRCH38, vcf.name
            assert result.build_diagnostics is not None
            assert result.build_diagnostics.source == "override"

    def test_override_against_contig_lengths_stops(self, tmp_path: Path) -> None:
        """contig lengths of another build stop --build, naming both."""
        from allelix.parsers.vcf import VcfParser

        lifted = tmp_path / "lifted.vcf"
        lifted.write_text(_vcf_text(["ID=1,length=249250621"], _seed_rows(BUILD_GRCH38)))
        with pytest.raises(
            BuildDecisionError,
            match="--build grch38 was given but the file's contig lengths are GRCh37",
        ):
            run_analysis(lifted, VcfParser(), [], build_override=BUILD_GRCH38)

    def test_override_against_late_seeds_stops(self, tmp_path: Path) -> None:
        """contig lengths agree with --build, the seeds met in the pass do not."""
        from allelix.parsers.vcf import VcfParser

        lifted = tmp_path / "lifted.vcf"
        lifted.write_text(_vcf_text(["ID=1,length=249250621"], _seed_rows(BUILD_GRCH38)))
        with pytest.raises(BuildDecisionError) as exc:
            run_analysis(lifted, VcfParser(), [], build_override=BUILD_GRCH37)
        message = str(exc.value)
        assert "--build grch37 was given but the file's known-SNP positions say GRCh38" in message
        assert "nothing was written" in message

    def test_override_against_confident_seeds_stops(self, tmp_path: Path) -> None:
        """confident seeds for another build stop --build, naming both."""
        chip = self._chip(tmp_path, None, self._seed_chip_rows(BUILD_GRCH38))
        with pytest.raises(
            BuildDecisionError,
            match="--build grch37 was given but the file's known-SNP positions say GRCh38",
        ):
            run_analysis(chip, MyHappyGenesParser(), [], build_override=BUILD_GRCH37)

    def test_override_grch36_is_exempt(self, tmp_path: Path) -> None:
        """ADR-0025: --build grch36 turns position lookups off, so it is never checked."""
        chip = self._chip(tmp_path, None, self._seed_chip_rows(BUILD_GRCH38))
        result = run_analysis(chip, MyHappyGenesParser(), [], build_override=BUILD_GRCH36)
        assert result.build == BUILD_GRCH36

    def test_override_against_tentative_seeds_runs(self, tmp_path: Path) -> None:
        """one or two contrary seeds warn (build_text) but do not stop."""
        chip = self._chip(tmp_path, None, self._seed_chip_rows(BUILD_GRCH38)[:2])
        result = run_analysis(chip, MyHappyGenesParser(), [], build_override=BUILD_GRCH37)
        diag = result.build_diagnostics
        assert result.build == BUILD_GRCH37
        assert diag is not None
        assert diag.override
        assert (diag.detected_build, diag.matched_count) == (BUILD_GRCH38, 2)

    def test_label_without_seeds_stops(self, tmp_path: Path) -> None:
        """a build line with nothing to check it against stops."""
        rows = [(f"rs99{n:05d}", "MT", 100 + n) for n in range(50)]
        chip = self._chip(tmp_path, "37.1", rows)
        with pytest.raises(
            BuildDecisionError, match="the file says GRCh37 but carries no known-SNP position"
        ):
            run_analysis(chip, MyHappyGenesParser(), [])
        result = run_analysis(chip, MyHappyGenesParser(), [], build_override=BUILD_GRCH37)
        assert result.build == BUILD_GRCH37

    def test_variants_carry_the_decided_build(self, tmp_path: Path) -> None:
        rows = self._seed_chip_rows(BUILD_GRCH38)
        result = run_analysis(
            self._chip(tmp_path, None, rows),
            MyHappyGenesParser(),
            [],
            high_value_rsids=set(KNOWN_SNP_POSITIONS),
        )
        assert result.build == BUILD_GRCH38
        assert {v.build for v in result.hv_variants} == {BUILD_GRCH38}

    def test_override_is_recorded(self, tmp_path: Path) -> None:
        rows = self._seed_chip_rows(BUILD_GRCH38)
        result = run_analysis(
            self._chip(tmp_path, "37.1", rows),
            MyHappyGenesParser(),
            [],
            build_override=BUILD_GRCH38,
        )
        assert result.build == BUILD_GRCH38
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.override

    def test_lengths_decide_and_late_seeds_are_counted(self, tmp_path: Path) -> None:
        from allelix.parsers.vcf import VcfParser

        vcf = tmp_path / "hg19.vcf"
        vcf.write_text(
            _vcf_text(["ID=chr1,length=249250621"], _seed_rows(BUILD_GRCH37, prefix="chr"))
        )
        result = run_analysis(vcf, VcfParser(), [])
        diag = result.build_diagnostics
        assert result.build == BUILD_GRCH37
        assert diag is not None
        assert diag.source == "contig_lengths"
        assert (diag.detected_build, diag.position_confident) == (BUILD_GRCH37, True)

    def test_late_seed_contradiction_stops_after_the_pass(self, tmp_path: Path) -> None:
        from allelix.parsers.vcf import VcfParser

        vcf = tmp_path / "lifted.vcf"
        vcf.write_text(_vcf_text(["ID=1,length=249250621"], _seed_rows(BUILD_GRCH38)))
        with pytest.raises(BuildDecisionError, match="annotation pass"):
            run_analysis(vcf, VcfParser(), [])

    def test_hg19_chrm_records_are_not_annotated(self, tmp_path: Path) -> None:
        from allelix.parsers.vcf import VcfParser

        vcf = tmp_path / "hg19_mt.vcf"
        vcf.write_text(
            _vcf_text(
                ["ID=chr1,length=249250621", "ID=chrM,length=16571"],
                [("chr1", 1_000_000, "rs9000001"), ("chrM", 8_800, "rs9000002")],
            )
        )
        result = run_analysis(vcf, VcfParser(), [], high_value_rsids={"rs9000002"})
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.mt_skipped == 1
        assert result.hv_variants == []

    def test_hg19_chrm_records_are_not_annotated_under_build_override(
        self, tmp_path: Path
    ) -> None:
        """The review's case: chrM declares the hg19 length, nothing else does, --build decides."""
        from allelix.parsers.vcf import VcfParser

        vcf = tmp_path / "hg19_mt_forced.vcf"
        vcf.write_text(
            _vcf_text(
                ["ID=chrM,length=16571"],
                [("chr1", 1_000_000, "rs9000001"), ("chrM", 3_243, "rs9000002")],
            )
        )
        result = run_analysis(
            vcf,
            VcfParser(),
            [],
            build_override=BUILD_GRCH37,
            high_value_rsids={"rs9000001", "rs9000002"},
        )
        assert result.build_diagnostics is not None
        assert result.build_diagnostics.override
        assert result.build_diagnostics.mt_skipped == 1
        assert [v.rsid for v in result.hv_variants] == ["rs9000001"]


class TestGnomadEnrichment:
    """gnomAD frequency enrichment stamps allele_frequency on annotations."""

    def test_enrichment_stamps_frequency(
        self,
        cm_stack,
        mock_mhg_path: Path,
        clinvar_data_dir: Path,
    ) -> None:
        """run_analysis with gnomAD annotator stamps allele_frequency."""
        import sqlite3

        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.annotators.gnomad import GnomadAnnotator
        from allelix.databases.gnomad_loader import GNOMAD_DB_FILENAME
        from allelix.databases.schema import GNOMAD_SCHEMA

        db_path = clinvar_data_dir / GNOMAD_DB_FILENAME
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            for stmt in GNOMAD_SCHEMA.split(";"):
                stmt = stmt.strip()
                if stmt:
                    conn.execute(stmt)
            conn.execute(
                "INSERT OR REPLACE INTO gnomad_frequencies"
                " (chrom, pos, ref, alt, rsid, af) VALUES (?, ?, ?, ?, ?, ?)",
                ("1", 11796321, "G", "A", "rs1801133", 0.35),
            )
            from allelix.databases._versions import GNOMAD_SCHEMA_VERSION

            conn.execute(
                "INSERT OR REPLACE INTO database_versions"
                " (name, source_url, version, downloaded_at, record_count,"
                "  local_version_tag)"
                " VALUES (?, ?, ?, ?, ?, ?)",
                (
                    "gnomad",
                    "test://mock",
                    "4.1",
                    "2026-01-01T00:00:00Z",
                    1,
                    f"sv:{GNOMAD_SCHEMA_VERSION}",
                ),
            )
            conn.commit()

        parser = MyHappyGenesParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        gnomad = cm_stack.enter_context(GnomadAnnotator(clinvar_data_dir))
        result = run_analysis(
            mock_mhg_path,
            parser,
            [clinvar],
            gnomad=gnomad,
        )
        mthfr = [a for a in result.annotations if a.rsid == "rs1801133"]
        assert any(a.allele_frequency is not None for a in mthfr)
        assert ("gnomad", "4.1") in result.annotators_used

    def test_no_gnomad_no_frequency(
        self,
        cm_stack,
        mock_mhg_path: Path,
        clinvar_data_dir: Path,
    ) -> None:
        """run_analysis without gnomAD leaves allele_frequency as None."""
        parser = MyHappyGenesParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        result = run_analysis(mock_mhg_path, parser, [clinvar])
        assert all(a.allele_frequency is None for a in result.annotations)
        assert all(name != "gnomad" for name, _ in result.annotators_used)


class TestGrch38OnlyEnrichmentGuards:
    """GRCh38-only caches must never receive GRCh37 coordinates or alleles."""

    def test_grch37_skips_all_enrichment_paths(self, tmp_path) -> None:
        """A real cross-build collision must not rewrite or enrich GRCh37 input.

        Without the cross-build identity table (ADR-0040) GRCh37 input has no
        way to reach GRCh38 coordinates, so nothing is enriched at all.

        In the production caches, GRCh37 chr6:26093236 G/A is rs1800758,
        while that same numeric coordinate in GRCh38 is rs2113764416 A/G.
        Previously, the gnomAD reverse resolver could rewrite an array probe
        at the GRCh37 locus to the unrelated GRCh38 rsID. The second variant
        pins the symmetric rsID→GRCh38-REF hazard used by strand matching.
        """
        from allelix.models import Variant

        class StaticGrch37Parser:
            name = "static-grch37"
            display_name = "Static GRCh37"

            def get_metadata(self, _file_path):
                return {
                    "format": self.name,
                    "sample_id": "cross-build",
                    "build": "GRCh37",
                }

            def input_stats(self):
                return None

            def parse(self, _file_path):
                yield Variant(
                    rsid="i-cross-build-probe",
                    chromosome="6",
                    position=26093236,
                    allele1="G",
                    allele2="A",
                )
                yield Variant(
                    rsid="rs74315323",
                    chromosome="1",
                    position=145416614,
                    allele1="G",
                    allele2="T",
                )

        class SpyGnomad:
            name = "gnomad"

            def __init__(self):
                self.calls = []

            def __enter__(self):
                return self

            def __exit__(self, *_args):
                return None

            def is_ready(self):
                return True

            def version(self):
                return "4.1"

            def bulk_resolve_rsids_from_positions(self, positions):
                self.calls.append(("reverse", positions))
                return {
                    ("6", 26093236): [
                        ("A", "G", "rs2113764416"),
                    ]
                }

            def bulk_resolve_coordinates(self, rsids):
                self.calls.append(("coordinates", rsids))
                return {
                    "rs74315323": [
                        ("1", 146018399, "C", "A"),
                    ]
                }

            def bulk_lookup_by_alt(self, keys):
                self.calls.append(("alt", keys))
                return {}

            def bulk_lookup_by_position(self, keys):
                self.calls.append(("position", keys))
                return {}

        class SpyAlphaMissense:
            name = "alphamissense"

            def __init__(self):
                self.calls = []

            def __enter__(self):
                return self

            def __exit__(self, *_args):
                return None

            def is_ready(self):
                return True

            def version(self):
                return "2023.2"

            def bulk_lookup_by_alt(self, keys):
                self.calls.append(("alt", keys))
                return {}

            def bulk_lookup_by_position(self, keys):
                self.calls.append(("position", keys))
                return {}

        class SpyCadd:
            name = "cadd"
            _full_mode = False

            def __init__(self):
                self.calls = []

            def __enter__(self):
                return self

            def __exit__(self, *_args):
                return None

            def is_ready(self):
                return True

            def version(self):
                return "v1.7"

            def bulk_lookup(self, keys):
                self.calls.append(("cadd", keys))
                return {}

        gnomad = SpyGnomad()
        alphamissense = SpyAlphaMissense()
        cadd = SpyCadd()
        result = run_analysis(
            tmp_path / "unused.txt",
            StaticGrch37Parser(),
            [],
            gnomad=gnomad,
            alphamissense=alphamissense,
            cadd=cadd,
            high_value_rsids={"rs2113764416"},
            # The probes carry no known-SNP position, so the label alone
            # would stop the run (ADR-0044); the build is forced instead.
            build_override="GRCh37",
        )

        assert result.build == "GRCh37"
        assert result.hv_variants == []
        assert gnomad.calls == []
        assert alphamissense.calls == []
        assert cadd.calls == []
        assert {name for name, _version in result.annotators_used}.isdisjoint(
            {"gnomad", "alphamissense", "cadd"}
        )


class TestAlphaMissenseEnrichment:
    """AlphaMissense enrichment stamps am_pathogenicity/am_class on annotations."""

    def test_enrichment_stamps_pathogenicity(
        self,
        cm_stack,
        mock_mhg_path: Path,
        clinvar_data_dir: Path,
    ) -> None:
        """run_analysis with AlphaMissense stamps am_pathogenicity and am_class."""
        import sqlite3

        from allelix.annotators.alphamissense import AlphaMissenseAnnotator
        from allelix.databases._versions import ALPHAMISSENSE_SCHEMA_VERSION
        from allelix.databases.alphamissense_loader import ALPHAMISSENSE_DB_FILENAME
        from allelix.databases.schema import ALPHAMISSENSE_SCHEMA

        db_path = clinvar_data_dir / ALPHAMISSENSE_DB_FILENAME
        with contextlib.closing(sqlite3.connect(db_path)) as conn:
            for stmt in ALPHAMISSENSE_SCHEMA.split(";"):
                stmt = stmt.strip()
                if stmt:
                    conn.execute(stmt)
            conn.execute(
                "INSERT OR REPLACE INTO alphamissense_scores"
                " (chrom, pos, ref, alt, rsid, uniprot_id, transcript_id,"
                " protein_variant, am_pathogenicity, am_class)"
                " VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    "1",
                    11796321,  # GRCh38: the MHG fixture is GRCh38
                    "G",
                    "A",
                    "rs1801133",
                    "P42898",
                    "ENST001",
                    "A222V",
                    0.72,
                    "ambiguous",
                ),
            )
            conn.execute(
                "INSERT OR REPLACE INTO database_versions"
                " (name, source_url, version, downloaded_at, record_count, local_version_tag)"
                " VALUES (?, ?, ?, ?, ?, ?)",
                (
                    "alphamissense",
                    "test://mock",
                    "2023.2",
                    "2026-01-01",
                    1,
                    f"sv:{ALPHAMISSENSE_SCHEMA_VERSION}",
                ),
            )
            conn.commit()

        parser = MyHappyGenesParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        am = cm_stack.enter_context(AlphaMissenseAnnotator(clinvar_data_dir))
        result = run_analysis(
            mock_mhg_path,
            parser,
            [clinvar],
            alphamissense=am,
        )
        mthfr = [a for a in result.annotations if a.rsid == "rs1801133"]
        assert any(a.am_pathogenicity is not None for a in mthfr)
        assert any(a.am_class == "ambiguous" for a in mthfr)
        assert ("alphamissense", "2023.2") in result.annotators_used

    def test_no_alphamissense_no_pathogenicity(
        self,
        cm_stack,
        mock_mhg_path: Path,
        clinvar_data_dir: Path,
    ) -> None:
        """run_analysis without AlphaMissense leaves am_pathogenicity as None."""
        parser = MyHappyGenesParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        result = run_analysis(mock_mhg_path, parser, [clinvar])
        assert all(a.am_pathogenicity is None for a in result.annotations)
        assert all(name != "alphamissense" for name, _ in result.annotators_used)


class TestEnrichmentExactVsFallback:
    """Pipeline splits exact (rsid, alt) lookups from MAX-by-rsid fallback."""

    def test_annotation_with_alt_uses_exact_lookup(self) -> None:
        """Annotations with alt set get exact (rsid, alt) enrichment."""
        from allelix.models import Annotation

        a = Annotation(
            source="clinvar",
            rsid="rs429358",
            significance="clinvar_pathogenic",
            category="clinical",
            magnitude=9.0,
            description="test",
            attribution="ClinVar",
            genotype_match="TC",
            alt="C",
        )
        assert a.alt == "C"
        exact_keys = {(x.rsid, x.alt) for x in [a] if x.alt}
        assert ("rs429358", "C") in exact_keys

    def test_annotation_without_alt_uses_max_fallback(self) -> None:
        """Annotations without alt fall back to MAX-by-rsid enrichment."""
        from allelix.models import Annotation

        a = Annotation(
            source="gwas",
            rsid="rs429358",
            significance="gwas_association",
            category="trait",
            magnitude=7.0,
            description="test",
            attribution="GWAS Catalog",
            genotype_match="TC",
            alt="",
        )
        max_rsids = {x.rsid for x in [a] if not x.alt}
        assert "rs429358" in max_rsids

    def test_gwas_annotations_have_no_alt(self, cm_stack) -> None:
        """GWAS annotations must not set alt (risk allele != VCF ALT)."""
        import sqlite3
        import tempfile
        from pathlib import Path as _Path

        from allelix.annotators.gwas import GWASCatalogAnnotator
        from allelix.databases.gwas_loader import load_gwas_tsv
        from allelix.databases.schema import GWAS_SCHEMA

        # these were previously `pytest.skip(...)` guards. The
        # mock fixture is committed (so the path-exists check should
        # never fail); is_ready() is exercised immediately after a
        # successful load (so it should never report not-ready). Silent
        # skips here would hide a real regression — fail loudly instead.
        db_path = _Path(__file__).parent.parent / "fixtures" / "mock_gwas_catalog.tsv"
        assert db_path.exists(), (
            f"committed mock fixture missing at {db_path} — "
            "did a git-clean / merge accidentally drop it?"
        )

        with tempfile.TemporaryDirectory() as td:
            tmp = _Path(td)
            gwas_db = tmp / "gwas.sqlite"
            with contextlib.closing(sqlite3.connect(gwas_db)) as conn:
                for stmt in GWAS_SCHEMA.split(";"):
                    stmt = stmt.strip()
                    if stmt:
                        conn.execute(stmt)
                conn.commit()
            load_gwas_tsv(db_path, gwas_db)
            ann = cm_stack.enter_context(GWASCatalogAnnotator(tmp))
            assert ann.is_ready(), (
                "GWAS annotator reported not-ready immediately after a "
                "successful load_gwas_tsv — loader or is_ready() has regressed"
            )
            v = Variant(
                rsid="rs1801133",
                chromosome="1",
                position=11796321,
                allele1="C",
                allele2="T",
            )
            results = ann.annotate(v)
            for r in results:
                assert r.alt == "", f"GWAS annotation should not set alt, got {r.alt!r}"
            ann.close()


class TestCaddEnrichment:
    """CADD enrichment stamps cadd_phred on annotations via gnomAD coordinate resolution."""

    def test_enrichment_stamps_cadd_phred(
        self,
        cm_stack,
        mock_mhg_path: Path,
        clinvar_data_dir: Path,
    ) -> None:
        """run_analysis with CADD + gnomAD stamps cadd_phred."""
        import sqlite3

        from allelix.annotators.cadd import CaddAnnotator
        from allelix.annotators.gnomad import GnomadAnnotator
        from allelix.databases.cadd_loader import CADD_DB_FILENAME
        from allelix.databases.gnomad_loader import GNOMAD_DB_FILENAME
        from allelix.databases.schema import CADD_SCHEMA, GNOMAD_SCHEMA

        gnomad_path = clinvar_data_dir / GNOMAD_DB_FILENAME
        with contextlib.closing(sqlite3.connect(gnomad_path)) as conn:
            for stmt in GNOMAD_SCHEMA.split(";"):
                stmt = stmt.strip()
                if stmt:
                    conn.execute(stmt)
            conn.execute(
                "INSERT OR REPLACE INTO gnomad_frequencies"
                " (chrom, pos, ref, alt, rsid, af) VALUES (?, ?, ?, ?, ?, ?)",
                ("1", 11796321, "G", "A", "rs1801133", 0.35),
            )
            from allelix.databases._versions import GNOMAD_SCHEMA_VERSION

            conn.execute(
                "INSERT OR REPLACE INTO database_versions"
                " (name, source_url, version, downloaded_at, record_count,"
                "  local_version_tag)"
                " VALUES (?, ?, ?, ?, ?, ?)",
                (
                    "gnomad",
                    "test://mock",
                    "4.1",
                    "2026-01-01T00:00:00Z",
                    1,
                    f"sv:{GNOMAD_SCHEMA_VERSION}",
                ),
            )
            conn.commit()

        cadd_path = clinvar_data_dir / CADD_DB_FILENAME
        with contextlib.closing(sqlite3.connect(cadd_path)) as conn:
            for stmt in CADD_SCHEMA.split(";"):
                stmt = stmt.strip()
                if stmt:
                    conn.execute(stmt)
            conn.execute(
                "INSERT INTO cadd_scores (chrom, pos, ref, alt, phred) VALUES (?, ?, ?, ?, ?)",
                ("1", 11796321, "G", "A", 24.3),
            )
            conn.execute(
                "INSERT INTO database_versions"
                " (name, source_url, version, downloaded_at, record_count,"
                "  local_version_tag)"
                " VALUES (?, ?, ?, ?, ?, ?)",
                ("cadd", "test://mock", "v1.7", "2026-01-01T00:00:00Z", 1, "sv:1"),
            )
            conn.commit()

        parser = MyHappyGenesParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        gnomad = cm_stack.enter_context(GnomadAnnotator(clinvar_data_dir))
        cadd = cm_stack.enter_context(CaddAnnotator(clinvar_data_dir))
        result = run_analysis(
            mock_mhg_path,
            parser,
            [clinvar],
            gnomad=gnomad,
            cadd=cadd,
        )
        mthfr = [a for a in result.annotations if a.rsid == "rs1801133"]
        assert any(a.cadd_phred is not None for a in mthfr)
        assert any(a.cadd_phred == pytest.approx(24.3) for a in mthfr if a.cadd_phred is not None)
        assert ("cadd", "v1.7") in result.annotators_used

    def test_no_cadd_no_phred(self, cm_stack, mock_mhg_path: Path, clinvar_data_dir: Path) -> None:
        """run_analysis without CADD leaves cadd_phred as None."""
        parser = MyHappyGenesParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        result = run_analysis(mock_mhg_path, parser, [clinvar])
        assert all(a.cadd_phred is None for a in result.annotations)
        assert all(name != "cadd" for name, _ in result.annotators_used)

    def test_cadd_without_gnomad_skips_enrichment(
        self,
        cm_stack,
        mock_mhg_path: Path,
        clinvar_data_dir: Path,
    ) -> None:
        """CADD enrichment requires gnomAD for coordinate resolution."""
        import sqlite3

        from allelix.annotators.cadd import CaddAnnotator
        from allelix.databases.cadd_loader import CADD_DB_FILENAME
        from allelix.databases.schema import CADD_SCHEMA

        cadd_path = clinvar_data_dir / CADD_DB_FILENAME
        with contextlib.closing(sqlite3.connect(cadd_path)) as conn:
            for stmt in CADD_SCHEMA.split(";"):
                stmt = stmt.strip()
                if stmt:
                    conn.execute(stmt)
            conn.execute(
                "INSERT INTO database_versions"
                " (name, source_url, version, downloaded_at, record_count,"
                "  local_version_tag)"
                " VALUES (?, ?, ?, ?, ?, ?)",
                ("cadd", "test://mock", "v1.7", "2026-01-01T00:00:00Z", 0, "sv:1"),
            )
            conn.commit()

        parser = MyHappyGenesParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        cadd = cm_stack.enter_context(CaddAnnotator(clinvar_data_dir))
        result = run_analysis(
            mock_mhg_path,
            parser,
            [clinvar],
            cadd=cadd,
        )
        assert all(a.cadd_phred is None for a in result.annotations)


class TestCaddMultiAllelic:
    """Enrichment at multi-allelic sites is keyed by the user's allele, never MAX.

    Since release 2.4 (ADR-0040) every annotation is enriched through one
    GRCh38 ``(chrom, pos, ref, alt)`` key built from its own locus, so the
    safety properties are pinned on ``_enrichment_keys`` and
    ``_enrich``.
    """

    @staticmethod
    def _annotation(alt: str, carried: tuple[str, str], ref: str = "A", pos: int = 100):
        from allelix.models import Annotation

        return Annotation(
            source="clinvar" if alt else "gwas",
            rsid="rs999",
            significance="clinvar_pathogenic" if alt else "gwas_association",
            category="clinical",
            magnitude=9.0,
            description="test",
            attribution="ClinVar",
            genotype_match="".join(sorted(carried)),
            alt=alt,
            locus_ref=ref,
            carried_alleles=carried,
            locus=("1", pos),
        )

    @staticmethod
    def _cadd(scores):
        class MockCadd:
            name = "cadd"

            def is_ready(self):
                return True

            def bulk_lookup(self, keys):
                return {k: v for k, v in scores.items() if k in keys}

        return MockCadd()

    def _run(self, annotations, scores):
        from allelix.reports._pipeline import _enrich, _enrichment_keys

        keyed = _enrichment_keys(annotations, "GRCh38", None)
        _enrich(keyed, None, None, self._cadd(scores))

    def test_multiallelic_uses_user_allele_not_max(self) -> None:
        """At a multi-allelic site, CADD score must match the user's allele."""
        ann = self._annotation("C", ("A", "C"))
        self._run([ann], {("1", 100, "A", "C"): 5.0, ("1", 100, "A", "G"): 30.0})
        assert ann.cadd_phred == pytest.approx(5.0)

    def test_alt_less_row_uses_the_single_carried_allele(self) -> None:
        """An alt-less row (GWAS without a reported risk allele) is
        enriched only through the allele the user actually carries, never
        the MAX across alts. Carrying one non-reference allele, that is
        unambiguous."""
        ann = self._annotation("", ("A", "C"))
        self._run([ann], {("1", 100, "A", "C"): 5.0, ("1", 100, "A", "G"): 30.0})
        assert ann.cadd_phred == pytest.approx(5.0)

    def test_alt_less_row_with_two_carried_alts_skips_enrichment(self) -> None:
        ann = self._annotation("", ("C", "G"))
        self._run([ann], {("1", 100, "A", "C"): 5.0, ("1", 100, "A", "G"): 30.0})
        assert ann.cadd_phred is None

    def test_no_direct_match_returns_none(self) -> None:
        """No complement fallback: ``T`` is not ``A``. Under the old
        code complement("T") = "A" would have stamped 12.5."""
        ann = self._annotation("T", ("C", "T"), ref="C", pos=200)
        self._run([ann], {("1", 200, "C", "A"): 12.5})
        assert ann.cadd_phred is None

    def test_allele_not_at_site_skips_enrichment(self) -> None:
        """Single-alt site C>T and the user carries A: nothing is stamped."""
        ann = self._annotation("A", ("C", "A"), ref="C", pos=300)
        self._run([ann], {("1", 300, "C", "T"): 25.0})
        assert ann.cadd_phred is None

    def test_unknown_reference_skips_enrichment(self) -> None:
        ann = self._annotation("C", ("A", "C"))
        ann.locus_ref = None
        self._run([ann], {("1", 100, "A", "C"): 5.0})
        assert ann.cadd_phred is None


class TestBatchedPipeline:
    """The two-phase batched pipeline produces the same results as the
    per-variant path and collects hv_variants in a single pass.

    Phase 1 (build detection) + Phase 2 (batched annotation) → results
    must be identical to what the old per-variant `annotate(v)` loop
    produced for the same inputs.
    """

    def test_hv_variants_collected_during_streaming(
        self,
        cm_stack,
        mock_mhg_path: Path,
        all_annotators_data_dir: Path,
    ):
        """High-value rsIDs accumulate on AnalysisResult.hv_variants.

        Eliminates the second parser.parse() pass that _run_analysis_command
        used to do for high-value no-call detection.
        """
        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.myhappygenes import MyHappyGenesParser

        parser = MyHappyGenesParser()
        ann = cm_stack.enter_context(ClinVarAnnotator(all_annotators_data_dir))
        # Pick rsIDs known to exist in the mock_mhg fixture.
        hv_rsids = {"rs1801133", "rs4680"}
        try:
            result = run_analysis(
                mock_mhg_path,
                parser,
                [ann],
                high_value_rsids=hv_rsids,
            )
        finally:
            ann.close()
        collected_rsids = {v.rsid for v in result.hv_variants}
        assert collected_rsids == hv_rsids
        # Each hv rsid appears exactly once (parser yields each variant once).
        assert len(result.hv_variants) == 2

    def test_hv_variants_empty_when_none_requested(
        self,
        cm_stack,
        mock_mhg_path: Path,
        all_annotators_data_dir: Path,
    ):
        """No high_value_rsids → empty hv_variants list (don't collect everything)."""
        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.myhappygenes import MyHappyGenesParser

        parser = MyHappyGenesParser()
        ann = cm_stack.enter_context(ClinVarAnnotator(all_annotators_data_dir))
        try:
            result = run_analysis(mock_mhg_path, parser, [ann])
        finally:
            ann.close()
        assert result.hv_variants == []

    def test_hv_variants_empty_for_unmatched_rsids(
        self,
        cm_stack,
        mock_mhg_path: Path,
        all_annotators_data_dir: Path,
    ):
        """Asking for rsIDs not in the file → empty hv_variants, no crash."""
        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.myhappygenes import MyHappyGenesParser

        parser = MyHappyGenesParser()
        ann = cm_stack.enter_context(ClinVarAnnotator(all_annotators_data_dir))
        try:
            result = run_analysis(
                mock_mhg_path,
                parser,
                [ann],
                high_value_rsids={"rs_not_present_in_file_99999"},
            )
        finally:
            ann.close()
        assert result.hv_variants == []

    def test_batch_crosses_size_boundary_produces_same_results(
        self,
        cm_stack,
        mock_mhg_path: Path,
        all_annotators_data_dir: Path,
        monkeypatch,
    ):
        """Forcing a tiny _BATCH_SIZE must not change the annotation set.

        Patches the pipeline's batch constant to 7 so a typical fixture
        produces many batch boundaries. The result set must match a
        single-batch run (default size 5000, larger than the fixture).
        """
        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.myhappygenes import MyHappyGenesParser
        from allelix.reports import _pipeline as pipeline_mod

        parser = MyHappyGenesParser()

        # Single-batch baseline
        ann1 = cm_stack.enter_context(ClinVarAnnotator(all_annotators_data_dir))
        try:
            baseline = run_analysis(mock_mhg_path, parser, [ann1])
        finally:
            ann1.close()

        # Many-batch run with a tiny batch size
        monkeypatch.setattr(pipeline_mod, "_BATCH_SIZE", 7)
        ann2 = cm_stack.enter_context(ClinVarAnnotator(all_annotators_data_dir))
        try:
            tiny_batched = run_analysis(mock_mhg_path, parser, [ann2])
        finally:
            ann2.close()

        # Annotations must match exactly — batching is a performance
        # technique, not a semantic change.
        assert baseline.annotations == tiny_batched.annotations
        assert baseline.total_variants == tiny_batched.total_variants

    def test_batch_size_one_works(
        self,
        cm_stack,
        mock_mhg_path: Path,
        all_annotators_data_dir: Path,
        monkeypatch,
    ):
        """_BATCH_SIZE=1 (each variant flushes immediately) is correct.

        Edge case — pipeline must produce identical results regardless
        of batch size. Pinned because a future change could accidentally
        require size > 1 (e.g., empty-buffer guards).
        """
        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.myhappygenes import MyHappyGenesParser
        from allelix.reports import _pipeline as pipeline_mod

        parser = MyHappyGenesParser()
        ann1 = cm_stack.enter_context(ClinVarAnnotator(all_annotators_data_dir))
        try:
            baseline = run_analysis(mock_mhg_path, parser, [ann1])
        finally:
            ann1.close()

        monkeypatch.setattr(pipeline_mod, "_BATCH_SIZE", 1)
        ann2 = cm_stack.enter_context(ClinVarAnnotator(all_annotators_data_dir))
        try:
            unit_batched = run_analysis(mock_mhg_path, parser, [ann2])
        finally:
            ann2.close()

        assert baseline.annotations == unit_batched.annotations


class TestRsidlessVcfResolution:
    """End-to-end: rsID-less VCFs from variant callers get annotated. .

    Real VCFs from GATK HaplotypeCaller, DeepVariant, etc. write `.` to the
    ID column. Before the resolver landed, every annotator returned zero
    hits because the rsID-keyed lookups had nothing to match. This class
    pins the round trip: parse a `.`-ID VCF, resolve through ClinVar by
    position, see annotations from every rsID-keyed source.
    """

    def test_rsidless_vcf_produces_annotations(self, cm_stack, clinvar_data_dir) -> None:
        """rsID-less VCF flows through resolution → ClinVar annotation appears."""
        from pathlib import Path

        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.vcf import VcfParser

        fixture_path = Path(__file__).parent.parent / "fixtures" / "mock_vcf_rsidless.vcf"
        parser = VcfParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        try:
            result = run_analysis(
                fixture_path,
                parser,
                [clinvar],
                build_override="GRCh37",
            )
        finally:
            clinvar.close()

        # MTHFR rs1801133 at chr1:11856378 G/A is in the fixture and in the
        # test ClinVar cache; resolution should let ClinVar annotate it.
        mthfr_hits = [a for a in result.annotations if a.rsid == "rs1801133"]
        assert mthfr_hits, "Expected MTHFR rs1801133 annotation after rsID resolution"

    def test_unknown_position_leaves_rsid_empty(
        self,
        cm_stack,
        tmp_path,
        clinvar_data_dir,
    ) -> None:
        """Positions not in ClinVar produce no annotations and don't error out."""
        from pathlib import Path

        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.vcf import VcfParser

        # VCF containing only a position that doesn't exist in test ClinVar.
        vcf_path = tmp_path / "rsidless_unknown.vcf"
        vcf_path.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=249250621,assembly=GRCh37>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
            "1\t99999999\t.\tA\tT\t100\tPASS\t.\tGT\t0/1\n"
        )
        parser = VcfParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        try:
            result = run_analysis(
                Path(vcf_path),
                parser,
                [clinvar],
                build_override="GRCh37",
            )
        finally:
            clinvar.close()

        assert result.total_variants == 1
        assert result.annotations == []

    def test_positional_synthetic_id_treated_as_rsidless(
        self,
        cm_stack,
        tmp_path,
        clinvar_data_dir,
    ) -> None:
        """1000 Genomes-style positional IDs (`22:10519265:CA:C`) trigger resolution.

        The ID column is non-empty so a naive ``if not v.rsid`` filter would
        skip resolution, but those IDs are not real rsIDs — no rsID-keyed
        annotator can match them. The filter pivots on "doesn't start with
        rs" instead. .
        """
        from pathlib import Path

        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.vcf import VcfParser

        vcf_path = tmp_path / "synthetic_id.vcf"
        vcf_path.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=249250621,assembly=GRCh37>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
            "1\t11856378\t1:11856378:G:A\tG\tA\t100\tPASS\t.\tGT\t0/1\n"
        )
        parser = VcfParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        try:
            result = run_analysis(
                Path(vcf_path),
                parser,
                [clinvar],
                build_override="GRCh37",
            )
        finally:
            clinvar.close()
        assert any(a.rsid == "rs1801133" for a in result.annotations)

    def test_high_value_rsid_matches_after_resolution(self, cm_stack, clinvar_data_dir) -> None:
        """High-value rsID list catches variants resolved via ClinPGx.

        Without this contract: a user passes ``high_value_rsids={"rs1801133"}``,
        the input VCF has the variant as ``ID=.`` at chr1:11856378 (resolves to
        rs1801133), and ``hv_variants`` ends up empty because the legacy
        per-variant match in ``_accept`` ran with ``v.rsid == ""`` before
        resolution had a chance to mutate it. . The hv_set check runs at
        the tail of ``_flush()`` instead, after ``bulk_resolve_rsids`` has
        settled v.rsid for the whole batch.
        """
        from pathlib import Path

        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.vcf import VcfParser

        fixture_path = Path(__file__).parent.parent / "fixtures" / "mock_vcf_rsidless.vcf"
        parser = VcfParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        try:
            result = run_analysis(
                fixture_path,
                parser,
                [clinvar],
                build_override="GRCh37",
                high_value_rsids={"rs1801133", "rs80357906"},
            )
        finally:
            clinvar.close()

        collected = {v.rsid for v in result.hv_variants}
        # rs1801133 (chr1:11856378 G→A) and rs80357906 (chr17:41209079 G→A)
        # are both in the rsidless fixture under ID=. and both resolve via
        # the test ClinVar cache.
        assert "rs1801133" in collected
        assert "rs80357906" in collected
        # Variant identity preserved through resolution: the same Variant
        # object that ends up in hv_variants is the one whose rsid was
        # mutated by the resolver — so its rsid field is the post-resolution
        # value, not the empty string it came in with.
        for v in result.hv_variants:
            assert v.rsid.startswith("rs")

    def test_high_value_rsid_no_match_when_unresolved(self, cm_stack, clinvar_data_dir) -> None:
        """Negative case: rsID-less variant that doesn't resolve stays out of hv_variants.

        Pins the symmetry: post-resolution hv_set check must not stamp
        anything when resolution found nothing — v.rsid stays empty,
        ``"" in hv_set`` is False, the variant is not collected.
        """
        from pathlib import Path

        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.vcf import VcfParser

        # Position not in test ClinVar — resolution returns nothing, v.rsid
        # stays empty.
        vcf_path = clinvar_data_dir / "rsidless_unknown_pos.vcf"
        vcf_path.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=249250621,assembly=GRCh37>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
            "1\t99999999\t.\tA\tT\t100\tPASS\t.\tGT\t0/1\n"
        )
        parser = VcfParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        try:
            result = run_analysis(
                Path(vcf_path),
                parser,
                [clinvar],
                build_override="GRCh37",
                high_value_rsids={"rs1801133"},
            )
        finally:
            clinvar.close()
        assert result.hv_variants == []

    def test_rsid_bearing_vcf_unchanged(self, cm_stack, clinvar_data_dir) -> None:
        """Regression: VCFs that already have rsIDs are unaffected by resolution.

        Resolution only triggers for variants whose ID column isn't an
        rs-prefixed identifier. Real rsIDs flow straight through.
        """
        from pathlib import Path

        from allelix.annotators.clinvar import ClinVarAnnotator
        from allelix.parsers.vcf import VcfParser

        fixture_path = Path(__file__).parent.parent / "fixtures" / "mock_vcf.vcf"
        parser = VcfParser()
        clinvar = cm_stack.enter_context(ClinVarAnnotator(clinvar_data_dir))
        try:
            result = run_analysis(fixture_path, parser, [clinvar])
        finally:
            clinvar.close()
        # Pre-existing fixture has rsIDs; ClinVar should annotate based on
        # those — no resolution required.
        assert result.annotations
        for a in result.annotations:
            assert a.rsid.startswith("rs"), f"unexpected rsid shape: {a.rsid!r}"


class TestResolvedCoordsMemory:
    """resolved_coords is allocated only when building annotated-VCF outputs."""

    _RSIDLESS_VCF = (
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "1\t11856378\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n"
    )

    @pytest.mark.parametrize("collect_vcf", [False, True])
    def test_resolved_coords_allocation_follows_vcf_collection(
        self,
        tmp_path: Path,
        clinvar_data_dir: Path,
        collect_vcf: bool,
    ) -> None:
        """Non-VCF runs pass resolved_coords=None; VCF runs retain recovered rsIDs."""
        from unittest.mock import patch

        from allelix.parsers.vcf import VcfParser
        from allelix.reports import _pipeline

        vcf_path = tmp_path / "sample.vcf"
        vcf_path.write_text(self._RSIDLESS_VCF)

        seen_coords: list[object] = []
        real_resolve = _pipeline.resolve_batch

        def _spy_resolve(variants, *, clinvar, gnomad, identity=None, resolved_coords=None):
            seen_coords.append(resolved_coords)
            return real_resolve(
                variants,
                clinvar=clinvar,
                gnomad=gnomad,
                identity=identity,
                resolved_coords=resolved_coords,
            )

        clinvar = ClinVarAnnotator(clinvar_data_dir)
        try:
            with patch.object(_pipeline, "resolve_batch", side_effect=_spy_resolve):
                result = run_analysis(
                    vcf_path,
                    VcfParser(),
                    [clinvar],
                    build_override="GRCh37",
                    collect_vcf_write_inputs=collect_vcf,
                )
        finally:
            clinvar.close()

        assert [a.rsid for a in result.annotations] == ["rs1801133"]
        if collect_vcf:
            assert len(seen_coords) == 1
            assert isinstance(seen_coords[0], dict)
            assert result.vcf_write_inputs is not None
            assert result.vcf_write_inputs.recovered_rsids == {
                ("1", 11856378, "G", "A"): "rs1801133"
            }
        else:
            assert seen_coords == [None]
            assert result.vcf_write_inputs is None


def test_identical_duplicate_rows_in_non_vcf_collapse_while_conflicts_survive(
    tmp_path: Path, build_synthetic_clinvar_cache
) -> None:
    """Identical duplicate rows in an rsID list collapse with a warning; differing calls stay."""
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases.rsid_identity_loader import write_identity_db
    from allelix.parsers.rsidlist import RsidGenotypeListParser

    data = tmp_path / "data"
    data.mkdir()
    build_synthetic_clinvar_cache(data / "clinvar.GRCh38.sqlite", "GRCh38")
    write_identity_db(
        [("rs1801133", "1", 11856378, "G", "A", 11796321, "G", "A", 0)],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://identity",
        downloaded_at="2026-12-01T00:00:00Z",
    )
    path = tmp_path / "dups.txt"
    # 500 identical rs1801133 AA rows plus 1 differing rs1801133 AG row.
    path.write_text("rs1801133\tAA\n" * 500 + "rs1801133\tAG\n", encoding="utf-8")

    clinvar = ClinVarAnnotator(data)
    identity = RsidIdentityAnnotator(data)
    try:
        result = run_analysis(path, RsidGenotypeListParser(), [clinvar], identity=identity)
    finally:
        clinvar.close()
        identity.close()

    assert result.total_variants == 501
    dup_warns = [w for w in result.report_warnings if w.code == "duplicate_calls_collapsed"]
    assert len(dup_warns) == 1
    assert dup_warns[0].count == 499
    # Both distinct genotypes (AA once, AG once) survive without 500x amplification.
    assert sorted(a.genotype_match for a in result.annotations if a.rsid == "rs1801133") == [
        "AA",
        "AG",
    ]


@pytest.mark.parametrize("rsid", ["rs1801133", "i4000001"], ids=["packed-rsid", "fallback-i-id"])
def test_haploid_and_diploid_at_same_site_are_not_collapsed_and_emit_contradictory_calls(
    tmp_path: Path, rsid: str
) -> None:
    """Haploid A and diploid AA at one locus must stay distinct and fire contradictory_calls."""
    from allelix.parsers.twentythreeandme import TwentyThreeAndMeParser

    path = tmp_path / "ploidy_conflict.txt"
    path.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2020\n"
        "# We are using reference human assembly build 37.\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        f"{rsid}\tX\t100000\tA\n"
        f"{rsid}\tX\t100000\tAA\n"
        f"{rsid}\tX\t100000\tAA\n",
        encoding="utf-8",
    )
    result = run_analysis(path, TwentyThreeAndMeParser(), [], build_override="GRCh37")

    # Exact duplicate diploid AA collapses (count=1), while haploid A + diploid AA remain distinct.
    dup_warns = [w for w in result.report_warnings if w.code == "duplicate_calls_collapsed"]
    assert len(dup_warns) == 1 and dup_warns[0].count == 1
    contra_warns = [w for w in result.report_warnings if w.code == "contradictory_calls"]
    assert len(contra_warns) == 1 and contra_warns[0].count == 2
