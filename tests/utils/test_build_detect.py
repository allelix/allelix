# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for genome build detection (ADR-0021)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from allelix.models import Variant
from allelix.utils.build_detect import (
    BUILD_GRCH36,
    BUILD_GRCH37,
    BUILD_GRCH38,
    KNOWN_SNP_POSITIONS,
    detect_build,
    normalize_build_label,
)


def _v(rsid: str, chrom: str, position: int) -> Variant:
    return Variant(rsid=rsid, chromosome=chrom, position=position, allele1="A", allele2="A")


class TestDetectBuild:
    def test_tie_reports_the_tied_builds(self):
        """Two GRCh37 and two GRCh38 votes: no winner, and the tie is named."""
        rsids = list(KNOWN_SNP_POSITIONS)
        variants = [_v(r, *KNOWN_SNP_POSITIONS[r][BUILD_GRCH37]) for r in rsids[:2]] + [
            _v(r, *KNOWN_SNP_POSITIONS[r][BUILD_GRCH38]) for r in rsids[2:4]
        ]
        result = detect_build(variants)
        assert (result.build, result.matched, result.inspected) == (None, 0, 4)
        assert (result.tied, result.tied_votes) == ((BUILD_GRCH37, BUILD_GRCH38), 2)
        assert not result.is_confident

    def test_a_winner_reports_no_tie(self):
        rsids = list(KNOWN_SNP_POSITIONS)
        result = detect_build([_v(r, *KNOWN_SNP_POSITIONS[r][BUILD_GRCH38]) for r in rsids[:3]])
        assert (result.tied, result.tied_votes) == ((), 0)

    def test_grch37_positions_detect_grch37(self):
        variants = [
            _v(rsid, *KNOWN_SNP_POSITIONS[rsid][BUILD_GRCH37])
            for rsid in ("rs1801133", "rs4680", "rs4149056")
        ]
        result = detect_build(variants)
        assert result.build == BUILD_GRCH37
        assert result.matched == 3
        assert result.inspected == 3
        assert result.is_confident

    def test_grch38_positions_detect_grch38(self):
        variants = [
            _v(rsid, *KNOWN_SNP_POSITIONS[rsid][BUILD_GRCH38])
            for rsid in ("rs1801133", "rs4680", "rs4149056")
        ]
        result = detect_build(variants)
        assert result.build == BUILD_GRCH38
        assert result.matched == 3
        assert result.inspected == 3

    def test_single_match_detects_but_not_confident(self):
        """One rsID returns a build but is_confident requires >= 3 matches."""
        variants = [_v("rs1801133", "1", 11796321)]  # GRCh38
        result = detect_build(variants)
        assert result.build == BUILD_GRCH38
        assert result.matched == 1
        assert not result.is_confident

    def test_no_known_snps_returns_none(self):
        variants = [_v("rs999000111", "5", 12345)]
        result = detect_build(variants)
        assert result.build is None
        assert result.matched == 0
        assert result.inspected == 0
        assert not result.is_confident

    def test_known_rsid_at_wrong_position_counted_as_inspected(self):
        """A known rsID at a non-canonical position is inspected but not matched."""
        variants = [_v("rs1801133", "1", 99999999)]
        result = detect_build(variants)
        assert result.build is None
        assert result.inspected == 1
        assert result.matched == 0

    def test_mixed_grch37_grch38_inconsistent_returns_none(self):
        """If half the rsIDs say GRCh37 and half say GRCh38, the file is
        internally inconsistent and detection refuses to pick.
        """
        v_g37 = _v("rs1801133", *KNOWN_SNP_POSITIONS["rs1801133"][BUILD_GRCH37])
        v_g38 = _v("rs4680", *KNOWN_SNP_POSITIONS["rs4680"][BUILD_GRCH38])
        result = detect_build([v_g37, v_g38])
        assert result.build is None
        assert result.inspected == 2

    def test_streaming_completes_early_when_table_exhausted(self):
        """detect_build doesn't drain the iterator — it bails once every
        entry in the table has been seen.
        """
        seen = []

        def gen():
            for rsid in KNOWN_SNP_POSITIONS:
                chrom, pos = KNOWN_SNP_POSITIONS[rsid][BUILD_GRCH38]
                seen.append(rsid)
                yield _v(rsid, chrom, pos)
            # Sentinel that should NOT be yielded if early-exit works.
            seen.append("SHOULD_NOT_BE_YIELDED")
            yield _v("rs999", "1", 1)

        result = detect_build(gen())
        assert result.build == BUILD_GRCH38
        assert "SHOULD_NOT_BE_YIELDED" not in seen

    def test_unknown_rsids_ignored(self):
        """Non-table rsIDs don't interfere with detection."""
        variants = [
            _v("rs999000001", "5", 12345),
            _v("rs999000002", "5", 67890),
            _v("rs1801133", *KNOWN_SNP_POSITIONS["rs1801133"][BUILD_GRCH37]),
            _v("rs4680", *KNOWN_SNP_POSITIONS["rs4680"][BUILD_GRCH37]),
            _v("rs4149056", *KNOWN_SNP_POSITIONS["rs4149056"][BUILD_GRCH37]),
        ]
        result = detect_build(variants)
        assert result.build == BUILD_GRCH37
        assert result.is_confident

    def test_grch36_positions_detect_grch36(self):
        variants = [
            _v(rsid, *KNOWN_SNP_POSITIONS[rsid][BUILD_GRCH36])
            for rsid in ("rs1801133", "rs4680", "rs4149056")
        ]
        result = detect_build(variants)
        assert result.build == BUILD_GRCH36
        assert result.matched == 3
        assert result.inspected == 3
        assert result.is_confident

    def test_grch36_single_match_not_confident(self):
        variants = [_v("rs4680", "22", 18331271)]  # GRCh36
        result = detect_build(variants)
        assert result.build == BUILD_GRCH36
        assert result.matched == 1
        assert not result.is_confident

    def test_grch36_majority_wins_over_minority(self):
        """Three GRCh36 + one GRCh37 → GRCh36 wins by majority."""
        variants = [
            _v("rs1801133", *KNOWN_SNP_POSITIONS["rs1801133"][BUILD_GRCH36]),
            _v("rs4680", *KNOWN_SNP_POSITIONS["rs4680"][BUILD_GRCH36]),
            _v("rs4149056", *KNOWN_SNP_POSITIONS["rs4149056"][BUILD_GRCH36]),
            _v("rs1800497", *KNOWN_SNP_POSITIONS["rs1800497"][BUILD_GRCH37]),
        ]
        result = detect_build(variants)
        assert result.build == BUILD_GRCH36
        assert result.matched == 3
        assert result.inspected == 4
        assert not result.is_confident

    def test_four_of_five_majority_is_confident(self):
        """One noisy seed is tolerated once the winning ratio reaches 80%."""
        rsids = list(KNOWN_SNP_POSITIONS)
        variants = [_v(rsid, *KNOWN_SNP_POSITIONS[rsid][BUILD_GRCH38]) for rsid in rsids[:4]]
        noisy_rsid = rsids[4]
        variants.append(
            _v(
                noisy_rsid,
                KNOWN_SNP_POSITIONS[noisy_rsid][BUILD_GRCH38][0],
                99_999_999,
            )
        )
        result = detect_build(variants)
        assert result.build == BUILD_GRCH38
        assert result.matched == 4
        assert result.inspected == 5
        assert result.is_confident

    def test_three_of_four_majority_is_below_confidence_ratio(self):
        """Three matches meet the count floor but 75% is below threshold."""
        rsids = list(KNOWN_SNP_POSITIONS)
        variants = [_v(rsid, *KNOWN_SNP_POSITIONS[rsid][BUILD_GRCH38]) for rsid in rsids[:3]]
        noisy_rsid = rsids[3]
        variants.append(
            _v(
                noisy_rsid,
                KNOWN_SNP_POSITIONS[noisy_rsid][BUILD_GRCH38][0],
                99_999_999,
            )
        )
        result = detect_build(variants)
        assert result.build == BUILD_GRCH38
        assert result.matched == 3
        assert result.inspected == 4
        assert not result.is_confident

    def test_two_of_two_remains_below_minimum_match_count(self):
        """A unanimous two-seed sample must not override other build signals."""
        variants = [
            _v(rsid, *KNOWN_SNP_POSITIONS[rsid][BUILD_GRCH38])
            for rsid in list(KNOWN_SNP_POSITIONS)[:2]
        ]
        result = detect_build(variants)
        assert result.build == BUILD_GRCH38
        assert result.matched == result.inspected == 2
        assert not result.is_confident


class TestNormalizeBuildLabel:
    def test_grch37_canonical(self):
        assert normalize_build_label("GRCh37") == BUILD_GRCH37
        assert normalize_build_label("grch37") == BUILD_GRCH37

    def test_grch38_canonical(self):
        assert normalize_build_label("GRCh38") == BUILD_GRCH38
        assert normalize_build_label("grch38") == BUILD_GRCH38

    def test_grch36_canonical(self):
        assert normalize_build_label("GRCh36") == BUILD_GRCH36
        assert normalize_build_label("grch36") == BUILD_GRCH36

    def test_hg_aliases(self):
        assert normalize_build_label("hg18") == BUILD_GRCH36
        assert normalize_build_label("HG18") == BUILD_GRCH36
        assert normalize_build_label("hg19") == BUILD_GRCH37
        assert normalize_build_label("HG19") == BUILD_GRCH37
        assert normalize_build_label("hg38") == BUILD_GRCH38

    def test_numeric_build(self):
        assert normalize_build_label("36") == BUILD_GRCH36
        assert normalize_build_label("build 36") == BUILD_GRCH36
        assert normalize_build_label("37") == BUILD_GRCH37
        assert normalize_build_label("38") == BUILD_GRCH38
        assert normalize_build_label("Build 37.1") == BUILD_GRCH37
        assert normalize_build_label("build 38") == BUILD_GRCH38

    def test_unknown_returns_none(self):
        assert normalize_build_label("CHM13") is None
        assert normalize_build_label("") is None
        assert normalize_build_label(None) is None
        assert normalize_build_label("   ") is None


class TestNormalizeBuildLabelTokenBoundaries:
    """Build labels use anchored tokenization and reject ambiguity.

    The previous implementation was first-substring-wins over a bare
    `"3X" in s` chain. A date like `2038-01-01` would match `38` and
    silently retag a file as GRCh38; `hg19/hg38` would match `hg19`
    first and pick GRCh37 even though hg38 was also present.
    """

    def test_date_does_not_match(self) -> None:
        # `2038` has no word boundary before `38` (digit-to-digit), so
        # the standalone-number token cannot fire from inside a year.
        assert normalize_build_label("2038-01-01") is None
        assert normalize_build_label("# downloaded 2037-12-31") is None
        assert normalize_build_label("v37 of platform") is None

    def test_ambiguous_returns_none(self) -> None:
        # Mentioning multiple distinct builds → no safe answer; the
        # previous first-substring-wins picked one arbitrarily.
        assert normalize_build_label("hg19/hg38") is None
        assert normalize_build_label("38 (37 liftover)") is None
        assert normalize_build_label("GRCh37 lifted to GRCh38") is None

    def test_unambiguous_repeated_token_still_matches(self) -> None:
        # Repeating the SAME build is unambiguous.
        assert normalize_build_label("GRCh37 (build 37, hg19)") == BUILD_GRCH37

    def test_grch_with_patch_suffix(self) -> None:
        # `GRCh37.p13` and `Build 37.1` — boundaries on `.` are fine.
        assert normalize_build_label("GRCh37.p13") == BUILD_GRCH37
        assert normalize_build_label("Build 37.1") == BUILD_GRCH37

    def test_ncbi_variants(self) -> None:
        # NCBI 36 / NCBI36 / NCBI 037 all canonicalize.
        assert normalize_build_label("NCBI 36") == BUILD_GRCH36
        assert normalize_build_label("NCBI36") == BUILD_GRCH36
        assert normalize_build_label("NCBI 037") == BUILD_GRCH37


class TestKnownSnpTable:
    """ADR-0021: the canonical SNP position table is authoritative.

    These tests pin invariants the table MUST satisfy. If any fails,
    the table is wrong — fix it against NCBI dbSNP before relaxing the
    assertion.
    """

    def test_every_entry_has_grch37_and_grch38(self):
        """GRCh36 is optional: rs80357906 has no placement in dbSNP b130."""
        for rsid, entry in KNOWN_SNP_POSITIONS.items():
            assert BUILD_GRCH37 in entry, f"{rsid} missing GRCh37 position"
            assert BUILD_GRCH38 in entry, f"{rsid} missing GRCh38 position"
        assert sum(BUILD_GRCH36 in entry for entry in KNOWN_SNP_POSITIONS.values()) >= 10

    def test_chromosomes_agree_across_builds(self):
        """A SNP's chromosome doesn't change between builds."""
        for rsid, entry in KNOWN_SNP_POSITIONS.items():
            chroms = {chrom for chrom, _ in entry.values()}
            assert len(chroms) == 1, f"{rsid}: chr differs across builds: {chroms}"

    def test_positions_differ_between_builds(self):
        """Positions must be unique across the builds of each SNP."""
        for rsid, entry in KNOWN_SNP_POSITIONS.items():
            positions = [pos for _, pos in entry.values()]
            assert len(set(positions)) == len(positions), (
                f"{rsid}: duplicate position across builds — useless for detection"
            )

    def test_positions_are_positive_integers(self):
        for rsid, entry in KNOWN_SNP_POSITIONS.items():
            for build, (_, pos) in entry.items():
                assert isinstance(pos, int) and pos > 0, f"{rsid}/{build}: bad position {pos!r}"

    def test_table_covers_multiple_chromosomes(self):
        """A single-chromosome table would fail to detect builds on files
        that happen to lack that chromosome's probes.
        """
        chroms = {entry[BUILD_GRCH37][0] for entry in KNOWN_SNP_POSITIONS.values()}
        assert len(chroms) >= 5, f"Table covers only {chroms} — need broader spread"


FIXTURES = Path(__file__).parent.parent / "fixtures"


@pytest.fixture(scope="module")
def placements() -> dict[str, dict[str, list | None]]:
    doc = json.loads((FIXTURES / "dbsnp_seed_placements.json").read_text())
    return doc["placements"]


class TestSeedTableAgainstDbsnp:
    """Every seed matches a dbSNP-derived snapshot (sources in the fixture)."""

    def test_same_seeds(self, placements) -> None:
        assert set(placements) == set(KNOWN_SNP_POSITIONS)

    @pytest.mark.parametrize("build", [BUILD_GRCH36, BUILD_GRCH37, BUILD_GRCH38])
    def test_every_placement_matches(self, placements, build: str) -> None:
        for rsid, entry in KNOWN_SNP_POSITIONS.items():
            expected = placements[rsid][build]
            actual = entry.get(build)
            assert (list(actual) if actual else None) == expected, f"{rsid} {build}"


class TestUnnamedSeedAlleleFiltering:
    """An unnamed record at a seed coordinate votes only when its alleles fit the seed."""

    def test_unrelated_alleles_at_seed_position_do_not_vote(self) -> None:
        from allelix.utils.build_detect import BuildDetectionResult, known_snp_seed

        # rs1801133 is G>A/C/T; an unrelated unnamed C>T record at its GRCh38 coordinate
        # must not cast a GRCh38 build vote.
        chrom, pos38 = KNOWN_SNP_POSITIONS["rs1801133"][BUILD_GRCH38]
        unrelated = Variant("", chrom, pos38, "C", "T", ref="C", input_alt="T")
        assert known_snp_seed(unrelated) is None
        assert detect_build([unrelated]) == BuildDetectionResult(
            build=None, matched=0, inspected=0
        )

    def test_matching_and_padded_unnamed_alleles_still_vote(self) -> None:
        from allelix.utils.build_detect import known_snp_seed

        chrom, pos38 = KNOWN_SNP_POSITIONS["rs1801133"][BUILD_GRCH38]
        exact = Variant("", chrom, pos38, "G", "A", ref="G", input_alt="A")
        padded = Variant("", chrom, pos38 - 1, "CG", "CA", ref="CG", input_alt="CA")
        assert known_snp_seed(exact) == "rs1801133"
        assert known_snp_seed(padded) == "rs1801133"
        res = detect_build([padded])
        assert res.build == BUILD_GRCH38 and res.matched == 1 and res.inspected == 1

    def test_grch37_vcf_with_unrelated_call_at_grch38_seed_is_not_refused(
        self, tmp_path: Path
    ) -> None:
        from allelix.parsers.vcf import VcfParser
        from allelix.reports._pipeline import decide_file_build

        chrom, pos38 = KNOWN_SNP_POSITIONS["rs1801133"][BUILD_GRCH38]
        vcf = tmp_path / "valid37.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=249250621>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            f"{chrom}\t{pos38}\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n",
            encoding="utf-8",
        )
        parser = VcfParser()
        decision = decide_file_build(parser, vcf, parser.get_metadata(vcf), override=None)
        assert decision.build == BUILD_GRCH37
        assert decision.seeds.inspected == 0

    def test_array_di_call_on_indel_seed_votes_while_di_on_snv_seed_does_not(self) -> None:
        from allelix.utils.build_detect import known_snp_seed

        # 23andMe encodes rs80357906 (T>TG) under an internal i-ID with D/I calls.
        c_indel, p_indel = KNOWN_SNP_POSITIONS["rs80357906"][BUILD_GRCH37]
        assert known_snp_seed(Variant("i4000378", c_indel, p_indel, "D", "D")) == "rs80357906"
        assert known_snp_seed(Variant("i4000378", c_indel, p_indel, "I", "D")) == "rs80357906"
        assert known_snp_seed(Variant("i4000378", c_indel, p_indel, "A", "A")) is None

        # A D/I call at an SNV seed must not vote.
        c_snv, p_snv = KNOWN_SNP_POSITIONS["rs1801133"][BUILD_GRCH37]
        assert known_snp_seed(Variant("i12345", c_snv, p_snv, "D", "D")) is None

    def test_lowercase_rs_prefix_vendor_id_votes_as_positional_seed_like_uppercase(self) -> None:
        """rspo1 is not a numeric rsID and must resolve positional seeds identically to RSPO1."""
        from allelix.utils.build_detect import known_snp_seed

        chrom, pos38 = KNOWN_SNP_POSITIONS["rs1801133"][BUILD_GRCH38]
        v_upper = Variant("RSPO1", chrom, pos38, "G", "A", ref="G", ref_from_input=True)
        v_lower = Variant("rspo1", chrom, pos38, "G", "A", ref="G", ref_from_input=True)
        v_other_rs = Variant("rs99999999", chrom, pos38, "G", "A", ref="G", ref_from_input=True)

        assert known_snp_seed(v_upper) == "rs1801133"
        assert known_snp_seed(v_lower) == "rs1801133"
        assert known_snp_seed(v_other_rs) is None

        res_upper = detect_build([v_upper])
        res_lower = detect_build([v_lower])
        assert res_lower.build == res_upper.build == BUILD_GRCH38
        assert res_lower.matched == res_upper.matched == 1
