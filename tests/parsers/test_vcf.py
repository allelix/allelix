# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for the VCF / gVCF parser."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from allelix.models import NO_CALL_MARKER
from allelix.parsers.vcf import (
    MultiSampleError,
    SampleNotFoundError,
    VcfParser,
    format_sample_list,
)

FIXTURES = str(Path(__file__).resolve().parents[1] / "fixtures")
MOCK_VCF = f"{FIXTURES}/mock_vcf.vcf"
MOCK_GVCF = f"{FIXTURES}/mock_gvcf.g.vcf"
MOCK_MULTISAMPLE = f"{FIXTURES}/mock_multisample.vcf"
# Full matrix of committed VCF fixtures — a v2.2.0 real-data
# battery exposed that gzipped + non-UTF-8 inputs crashed
# can_parse with a raw Python traceback because the test suite only ever
# carried plain ASCII .vcf files. CI now exercises the four-way matrix:
# {.vcf, .vcf.gz} x {UTF-8 only, non-UTF-8 header byte}. Each fixture is
# under 400 bytes — safe for every CI matrix leg.
MOCK_VCF_GZ = f"{FIXTURES}/mock_vcf.vcf.gz"
MOCK_VCF_NON_UTF8 = f"{FIXTURES}/mock_vcf_non_utf8_header.vcf"
MOCK_VCF_NON_UTF8_GZ = f"{FIXTURES}/mock_vcf_non_utf8_header.vcf.gz"
MOCK_VCF_BOM = f"{FIXTURES}/mock_vcf_bom.vcf"
MOCK_VCF_BOM_GZ = f"{FIXTURES}/mock_vcf_bom.vcf.gz"
MOCK_VCF_PREAMBLE = f"{FIXTURES}/mock_vcf_preamble.vcf"
MOCK_VCF_BOM_PREAMBLE = f"{FIXTURES}/mock_vcf_bom_preamble.vcf"


def _path(rel: str) -> Path:
    from pathlib import Path

    return Path(rel)


# ── Auto-detection ──────────────────────────────────────────────


class TestCanParse:
    def test_recognizes_plain_vcf(self) -> None:
        assert VcfParser().can_parse(_path(MOCK_VCF))

    def test_recognizes_gvcf(self) -> None:
        assert VcfParser().can_parse(_path(MOCK_GVCF))

    def test_recognizes_multisample_vcf(self) -> None:
        assert VcfParser().can_parse(_path(MOCK_MULTISAMPLE))

    def test_rejects_non_vcf(self, tmp_path: Path) -> None:
        f = tmp_path / "not_a_vcf.txt"
        f.write_text("# Just some text\nrs123\t1\t100\tA\tG\n")
        assert not VcfParser().can_parse(f)

    def test_rejects_empty_file(self, tmp_path: Path) -> None:
        f = tmp_path / "empty.vcf"
        f.write_text("")
        assert not VcfParser().can_parse(f)

    def test_recognizes_gzipped_vcf(self, tmp_path: Path) -> None:
        gz = tmp_path / "small.vcf.gz"
        with gzip.open(gz, "wt") as h:
            h.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        assert VcfParser().can_parse(gz)


class TestRobustInputMatrix:
    """Full matrix of committed-fixture inputs a v2.2.0
    real-data battery showed crashed the parser before this
    fix. Every combination of {plain .vcf, .vcf.gz} x {UTF-8 only,
    non-UTF-8 header byte} must:

      1. Be recognized by ``can_parse`` (no traceback escape).
      2. Yield ``Variant`` objects from ``parse`` (no decoder crash
         mid-iteration; non-UTF-8 bytes substituted in the header
         stream don't poison the data lines).

    Previously, the parser opened files in strict UTF-8 text mode and
    ``can_parse`` only caught ``OSError``, so a single non-UTF-8 byte
    anywhere in the header (typical in GATK / DeepVariant / bcftools
    output — they emit ``©``/``0xa9`` in ``##CL=`` lines) leaked a
    ``UnicodeDecodeError`` traceback all the way to the CLI. ``.vcf.gz``
    files (the standard distribution format for every public VCF) had
    the same fate the moment a header byte was non-ASCII.
    """

    def test_can_parse_plain_utf8_vcf(self) -> None:
        """Baseline: pristine ASCII .vcf — the only shape the test
        suite covered previously."""
        assert VcfParser().can_parse(_path(MOCK_VCF))

    def test_can_parse_plain_non_utf8_vcf(self) -> None:
        """A latin-1 ``©`` (0xa9) in a ``##CL=`` header used to crash
        with ``UnicodeDecodeError``; now it's substituted (errors=
        "replace") and the file recognizes cleanly."""
        assert VcfParser().can_parse(_path(MOCK_VCF_NON_UTF8))

    def test_can_parse_gzipped_utf8_vcf(self) -> None:
        """Committed .vcf.gz fixture — the format every public VCF
        (GIAB, 1000G, dbSNP, gnomAD) ships in."""
        assert VcfParser().can_parse(_path(MOCK_VCF_GZ))

    def test_can_parse_gzipped_non_utf8_vcf(self) -> None:
        """The combined real-world case: gzipped GATK output with a
        non-UTF-8 byte in the command-line header. The v2.0.0-era
        parser crashed on this exact shape from day one."""
        assert VcfParser().can_parse(_path(MOCK_VCF_NON_UTF8_GZ))

    @pytest.mark.parametrize(
        "fixture",
        [MOCK_VCF, MOCK_VCF_NON_UTF8, MOCK_VCF_GZ, MOCK_VCF_NON_UTF8_GZ],
    )
    def test_parse_yields_variants_across_full_matrix(self, fixture: str) -> None:
        """End-to-end parse across the full matrix. Each fixture has
        at least one data line for rs1801133 on chr1 — verify the
        parser walks past the header (where the non-UTF-8 substitution
        happens) and emits the expected Variant."""
        variants = list(VcfParser().parse(_path(fixture)))
        rsids = {v.rsid for v in variants}
        assert "rs1801133" in rsids, (
            f"{fixture} should yield rs1801133 from the chr1:11856378 data "
            f"line; non-UTF-8 substitution in the header must not poison "
            f"the ASCII data-line decode. Got: {sorted(rsids)}"
        )

    def test_binary_garbage_does_not_crash_can_parse(self, tmp_path: Path) -> None:
        """A truncated tabix index or other binary file with a gzip
        magic prefix but non-VCF content must return False from
        can_parse — never escape a traceback. A real-data
        battery hit this with a mislabeled ``.vcf.gz`` that was
        actually a .tbi index file."""
        f = tmp_path / "fake.vcf.gz"
        # Gzip magic + garbage payload (decompresses, but not VCF).
        with gzip.open(f, "wb") as h:
            h.write(b"\x00\xff\xfe" * 100)
        # Must return False cleanly — no traceback.
        assert VcfParser().can_parse(f) is False

    def test_truncated_gzip_does_not_crash_can_parse(self, tmp_path: Path) -> None:
        """A truncated .vcf.gz (incomplete gzip stream) must also
        return False cleanly. EOFError on read mid-decompression
        is the failure mode."""
        f = tmp_path / "truncated.vcf.gz"
        # First few bytes of a gzip stream — incomplete, will EOFError
        # on read.
        f.write_bytes(b"\x1f\x8b\x08\x00\x00\x00\x00\x00")
        assert VcfParser().can_parse(f) is False


class TestBomAndPreambleHardening:
    """Sequencing.com (DRAGEN-pipeline) VCFs were reported to
    fail format detection. The most-plausible root cause we could
    identify without a sample header was a leading UTF-8 BOM
    (``\\xef\\xbb\\xbf``) before ``##fileformat=VCFv4.2`` — Windows /
    Excel round-trips and some download flows add one silently, and
    ``startswith("##fileformat=VCF")`` returns False on
    ``\\ufeff##fileformat=VCFv4.2``. The defensive hardening landing
    here is correct independent of root cause:

      - ``_open_vcf`` uses ``utf-8-sig`` codec. Strips a leading
        UTF-8 BOM transparently; identical to ``utf-8`` on BOM-less
        input. Zero risk on pre-existing fixtures.

      - ``can_parse`` scans the first ``_PREAMBLE_SCAN_LINES`` (=10)
        non-blank lines for ``##fileformat=VCF`` rather than
        requiring it on line 1. Covers the orthogonal failure mode
        where some tool prepended a banner / comment / blank line
        before the format declaration.

    The full matrix:
      {plain .vcf, .vcf.gz} x {BOM only, preamble only, BOM+preamble}
    """

    @pytest.mark.parametrize(
        "fixture",
        [MOCK_VCF_BOM, MOCK_VCF_BOM_GZ, MOCK_VCF_PREAMBLE, MOCK_VCF_BOM_PREAMBLE],
    )
    def test_can_parse_recognizes_each_shape(self, fixture: str) -> None:
        """Every {BOM, preamble, BOM+preamble} variant — plain and
        gzipped — must be claimed by VcfParser. Pre-fix all four of
        these failed format detection silently."""
        assert VcfParser().can_parse(_path(fixture)), (
            f"{fixture} should be recognized after the BOM / preamble "
            f"hardening; can_parse returned False"
        )

    @pytest.mark.parametrize(
        "fixture",
        [MOCK_VCF_BOM, MOCK_VCF_BOM_GZ, MOCK_VCF_PREAMBLE, MOCK_VCF_BOM_PREAMBLE],
    )
    def test_parse_yields_variants_across_bom_and_preamble_matrix(self, fixture: str) -> None:
        """End-to-end parse: the BOM strip and preamble scan must
        not corrupt the data-line stream. Each fixture carries the
        same data lines as ``mock_vcf.vcf``; rs1801133 on chr1
        must come through."""
        variants = list(VcfParser().parse(_path(fixture)))
        rsids = {v.rsid for v in variants}
        assert "rs1801133" in rsids, (
            f"{fixture} should yield rs1801133 from chr1:11796321; got: {sorted(rsids)[:5]}"
        )

    def test_preamble_scan_cap_rejects_pathological_input(self, tmp_path: Path) -> None:
        """A file that buries ``##fileformat`` past the
        ``_PREAMBLE_SCAN_LINES`` cap is rejected rather than
        accepted at unbounded scan cost. Pin the contract so
        a future bump of the cap is a conscious decision."""
        f = tmp_path / "buried_fileformat.vcf"
        # 20 preamble lines before the format declaration — well past
        # the 10-line scan cap.
        text = (
            "\n".join(f"# preamble line {i}" for i in range(20))
            + "\n##fileformat=VCFv4.2\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        )
        f.write_text(text)
        assert VcfParser().can_parse(f) is False

    def test_chrom_header_before_fileformat_rejects(self, tmp_path: Path) -> None:
        """A file that reaches the ``#CHROM`` data-header line without
        having seen ``##fileformat=VCF`` is rejected immediately,
        without consuming the full cap of scan lines. Belt-and-braces
        against scanning into the data block of a malformed input."""
        f = tmp_path / "chrom_before_format.vcf"
        f.write_text("# some comment\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        assert VcfParser().can_parse(f) is False


# ── vcf_type detection ──────────────────────────────────────────


class TestVcfType:
    def test_plain_vcf_detected(self) -> None:
        assert VcfParser().vcf_type(_path(MOCK_VCF)) == "plain"

    def test_gvcf_detected_via_non_ref_alt_header(self) -> None:
        """##ALT=<ID=NON_REF,...> is the strong gVCF marker."""
        assert VcfParser().vcf_type(_path(MOCK_GVCF)) == "gvcf"

    def test_gvcf_detected_via_end_tag_in_data(self, tmp_path: Path) -> None:
        """END= in INFO is the fallback gVCF signal when header lacks NON_REF."""
        f = tmp_path / "endtag.g.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            "1\t10\t.\tA\t<NON_REF>\t.\t.\tEND=20\tGT\t0/0\n"
        )
        assert VcfParser().vcf_type(f) == "gvcf"


# ── list_samples ────────────────────────────────────────────────


class TestListSamples:
    def test_single_sample(self) -> None:
        assert VcfParser().list_samples(_path(MOCK_VCF)) == ["NA12878"]

    def test_multi_sample(self) -> None:
        assert VcfParser().list_samples(_path(MOCK_MULTISAMPLE)) == [
            "SAMPLE_A",
            "SAMPLE_B",
            "SAMPLE_C",
        ]


# ── get_metadata ────────────────────────────────────────────────


class TestGetMetadata:
    def test_extracts_build_from_contig_assembly(self) -> None:
        meta = VcfParser().get_metadata(_path(MOCK_VCF))
        assert meta["build"] == "GRCh38"
        assert meta["format"] == "vcf"
        assert meta["sample_id"] == "NA12878"

    def test_multisample_unbound_returns_empty_sample_id(self) -> None:
        """Multi-sample without a --sample binding leaves sample_id empty.

        Doesn't raise — get_metadata is cheap and side-effect-free.
        The CLI raises on parse() instead, when actually consuming data.
        """
        meta = VcfParser().get_metadata(_path(MOCK_MULTISAMPLE))
        assert meta["sample_id"] == ""

    def test_multisample_bound_returns_chosen_sample(self) -> None:
        meta = VcfParser(sample="SAMPLE_B").get_metadata(_path(MOCK_MULTISAMPLE))
        assert meta["sample_id"] == "SAMPLE_B"

    def test_build_assembly_strips_hg19_alias(self, tmp_path: Path) -> None:
        f = tmp_path / "hg19.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=hg19>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        )
        assert VcfParser().get_metadata(f)["build"] == "GRCh37"

    def test_contig_lengths_are_collected_whatever_the_naming(self, tmp_path: Path) -> None:
        """ADR-0044: lengths are the evidence; ``chr`` naming is not."""
        f = tmp_path / "lengths.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=249250621>\n"
            "##contig=<ID=22,assembly=hg19,length=51304566>\n"
            "##contig=<ID=chrM,length=16571>\n"
            "##contig=<ID=chr1_KI270706v1_random,length=175055>\n"
            "##contig=<ID=chrUn>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        )
        meta = VcfParser().get_metadata(f)
        assert meta["contig_lengths"] == {
            "chr1": 249_250_621,
            "22": 51_304_566,
            "chrM": 16_571,
            "chr1_KI270706v1_random": 175_055,
        }
        assert meta["build"] == "GRCh37"

    def test_no_assembly_is_no_build(self, tmp_path: Path) -> None:
        """No ``assembly=``: ``build`` is None, not a default or a guess."""
        f = tmp_path / "bare.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        )
        meta = VcfParser().get_metadata(f)
        assert meta["build"] is None
        assert meta["contig_lengths"] == {"chr1": 248_956_422}


# ── parse: single-sample plain VCF ─────────────────────────────


class TestParsePlainVcf:
    def test_yields_carrier_variants(self) -> None:
        variants = list(VcfParser().parse(_path(MOCK_VCF)))
        rsids = [v.rsid for v in variants]
        # Carriers: rs1801133 (0/1), rs1801131 (1/1), rs4680 (1/1),
        # rs7412 (0/1), rs900000001 (1/2), rs900000002 (0/1),
        # rs900000003 (1/1), rs900000004 (1 haploid), rs900000006 (0/1 indel),
        # rs900000007 (0/1)
        assert "rs1801133" in rsids
        assert "rs4680" in rsids
        assert "rs1801131" in rsids
        assert "rs7412" in rsids

    def test_skips_homozygous_reference(self) -> None:
        """User carries no ALT → nothing for annotators to bind to."""
        variants = list(VcfParser().parse(_path(MOCK_VCF)))
        # rs429358 (T) is 0/0 in the fixture
        assert "rs429358" not in [v.rsid for v in variants]
        # rs900000005 (A) is 0/0 in the fixture
        assert "rs900000005" not in [v.rsid for v in variants]

    def test_skips_alt_dot(self) -> None:
        """ALT='.' is a reference-only record. Always skipped."""
        variants = list(VcfParser().parse(_path(MOCK_VCF)))
        # The mock has rs900000005 with ALT=. (and GT=0/0 — already
        # hom-ref so doubly skipped). Test passes via absence.
        assert all(v.rsid != "rs900000005" for v in variants)

    def test_normalizes_chromosome(self) -> None:
        """chr-prefixed and bare chromosomes both reach canonical form."""
        by_rsid = {v.rsid: v for v in VcfParser().parse(_path(MOCK_VCF))}
        # Bare '1' stays '1'
        assert by_rsid["rs1801133"].chromosome == "1"
        # 'chr1' becomes '1'
        assert by_rsid["rs900000002"].chromosome == "1"

    def test_populates_ref_from_vcf_ref_column(self) -> None:
        """ADR-0035: VCF parser carries REF onto Variant.ref."""
        by_rsid = {v.rsid: v for v in VcfParser().parse(_path(MOCK_VCF))}
        # rs1801133: REF=G, ALT=A (verified against the mock fixture)
        assert by_rsid["rs1801133"].ref == "G"
        # rs4680: REF=G, ALT=A
        assert by_rsid["rs4680"].ref == "G"
        # rs900000006: indel, REF=ATTC, ALT=A
        assert by_rsid["rs900000006"].ref == "ATTC"
        # 'chrX' becomes 'X'
        assert by_rsid["rs900000003"].chromosome == "X"
        # 'chrM' becomes 'MT'
        assert by_rsid["rs900000004"].chromosome == "MT"

    def test_haploid_call_duplicated(self) -> None:
        """GT='1' (haploid, MT/Y) → diploid (C, C) for downstream uniformity."""
        by_rsid = {v.rsid: v for v in VcfParser().parse(_path(MOCK_VCF))}
        # rs900000004 on chrM: REF=T, ALT=C, GT=1 → C/C
        v = by_rsid["rs900000004"]
        assert v.allele1 == "C"
        assert v.allele2 == "C"

    def test_multi_allelic_gt_1_2(self) -> None:
        """GT='1/2' resolves to (first ALT, second ALT)."""
        by_rsid = {v.rsid: v for v in VcfParser().parse(_path(MOCK_VCF))}
        # rs900000001: REF=A, ALT=G,C, GT=1/2 → G/C
        v = by_rsid["rs900000001"]
        assert {v.allele1, v.allele2} == {"G", "C"}

    def test_no_call_genotype_yielded_as_no_call(self) -> None:
        """./. GT yields a Variant with NO_CALL_MARKER alleles.

        Matches the array-parser convention: parsers yield no-call
        variants and the annotator pipeline checks ``is_no_call``.
        Keeping the variant in the stream means high-value-SNP no-call
        detection can pick it up downstream.
        """
        by_rsid = {v.rsid: v for v in VcfParser().parse(_path(MOCK_VCF))}
        v = by_rsid["rs121918506"]
        assert v.allele1 == NO_CALL_MARKER
        assert v.allele2 == NO_CALL_MARKER
        assert v.is_no_call

    def test_indel_yields_correctly(self) -> None:
        """REF=ATTC, ALT=A, GT=0/1 → (ATTC, A)."""
        by_rsid = {v.rsid: v for v in VcfParser().parse(_path(MOCK_VCF))}
        v = by_rsid["rs900000006"]
        assert {v.allele1, v.allele2} == {"ATTC", "A"}

    def test_empty_rsid_from_dot(self) -> None:
        """ID='.' yields a Variant with empty rsid (uncatalogued site)."""
        variants = list(VcfParser().parse(_path(MOCK_VCF)))
        empty = [v for v in variants if v.rsid == ""]
        # One variant in mock_vcf has ID='.' (the 1\t400000 line)
        assert len(empty) == 1
        assert empty[0].chromosome == "1"
        assert empty[0].position == 400000

    def test_semicolon_separated_ids_picks_rs_prefix(self) -> None:
        """ID='rs900000007;COSV12345' uses the rs-prefixed one."""
        by_rsid = {v.rsid: v for v in VcfParser().parse(_path(MOCK_VCF))}
        assert "rs900000007" in by_rsid
        assert "COSV12345" not in by_rsid

    def test_uppercase_rs_normalized_to_lowercase(self, tmp_path: Path) -> None:
        """ID='RS1801133' normalizes to 'rs1801133'.

        Annotation SQL lookups all assume the lowercase 'rs' convention.
        Returning the original-case ID would silently miss every
        annotation hit on these variants.
        """
        f = tmp_path / "uppercase_rs.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\t100\tRS1801133\tG\tA\t100\tPASS\t.\tGT\t0/1\n"
            "1\t200\tRs4680\tA\tG\t100\tPASS\t.\tGT\t0/1\n"
            "1\t300\trs429358;RS7412\tT\tC\t100\tPASS\t.\tGT\t0/1\n"
        )
        variants = list(VcfParser().parse(f))
        rsids = [v.rsid for v in variants]
        assert "rs1801133" in rsids
        assert "RS1801133" not in rsids
        assert "rs4680" in rsids
        # When multiple semicolon-separated IDs exist, the first rs-prefixed
        # one wins — and is lowercased.
        assert "rs429358" in rsids

    def test_non_rs_id_preserves_case(self, tmp_path: Path) -> None:
        """COSMIC IDs (COSV*) preserve case — they have their own conventions."""
        f = tmp_path / "cosmic.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\t100\tCOSV12345\tG\tA\t100\tPASS\t.\tGT\t0/1\n"
        )
        variants = list(VcfParser().parse(f))
        assert variants[0].rsid == "COSV12345"


class TestEdgeCases:
    """Tests for the awkward corners: half-no-calls, missing GT, sites-only."""

    def test_half_no_call_yields_asymmetric_variant(self, tmp_path: Path) -> None:
        """GT='0/.' → variant with one called allele and one no-call.

        Matches the array-parser convention: an asymmetric no-call is
        not the same as a hom-ref, not the same as a full no-call. The
        carrier-rule check (ADR-0007) treats it as a no-call because
        is_no_call returns True if either allele is the marker.
        """
        f = tmp_path / "half_no_call.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\t100\trs1\tG\tA\t100\tPASS\t.\tGT\t0/.\n"
            "1\t200\trs2\tG\tA\t100\tPASS\t.\tGT\t./0\n"
        )
        variants = list(VcfParser().parse(f))
        assert len(variants) == 2
        for v in variants:
            assert v.is_no_call
            # One allele called as REF, the other no-call
            alleles = {v.allele1, v.allele2}
            assert "G" in alleles
            assert NO_CALL_MARKER in alleles

    def test_format_without_gt_subfield_skipped(self, tmp_path: Path) -> None:
        """FORMAT field without GT (e.g., just 'DP') → record skipped.

        The parser can't yield a variant without genotype information,
        but it shouldn't crash either. The line is silently dropped.
        """
        f = tmp_path / "no_gt.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\t100\trs1\tG\tA\t100\tPASS\t.\tDP\t30\n"
            "1\t200\trs2\tG\tA\t100\tPASS\t.\tGT\t0/1\n"
        )
        variants = list(VcfParser().parse(f))
        # rs1 (no GT) is dropped; rs2 still yields normally
        rsids = [v.rsid for v in variants]
        assert "rs1" not in rsids
        assert "rs2" in rsids

    def test_sites_only_vcf_yields_nothing(self, tmp_path: Path) -> None:
        """Sites-only VCF (no FORMAT/sample columns) → no variants yielded.

        Allelix annotates on the carrier rule (ADR-0007); without
        genotype information there's nothing to bind. The parser
        doesn't crash on the missing columns.
        """
        f = tmp_path / "sites_only.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "1\t100\trs1\tG\tA\t100\tPASS\t.\n"
            "1\t200\trs2\tG\tA\t100\tPASS\t.\n"
        )
        variants = list(VcfParser().parse(f))
        assert variants == []

    def test_malformed_line_short_columns_skipped(self, tmp_path: Path) -> None:
        """Lines with fewer than 8 columns are logged and skipped."""
        f = tmp_path / "short.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\t100\trs_bad\tG\tA\n"  # 5 columns, malformed
            "1\t200\trs_good\tG\tA\t100\tPASS\t.\tGT\t0/1\n"
        )
        variants = list(VcfParser().parse(f))
        rsids = [v.rsid for v in variants]
        assert "rs_bad" not in rsids
        assert "rs_good" in rsids

    def test_malformed_line_non_numeric_position_skipped(self, tmp_path: Path) -> None:
        """Non-numeric POS column → line skipped."""
        f = tmp_path / "bad_pos.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\tNOT_A_NUMBER\trs_bad\tG\tA\t100\tPASS\t.\tGT\t0/1\n"
            "1\t200\trs_good\tG\tA\t100\tPASS\t.\tGT\t0/1\n"
        )
        variants = list(VcfParser().parse(f))
        rsids = [v.rsid for v in variants]
        assert "rs_bad" not in rsids
        assert "rs_good" in rsids


class TestPhasedGenotypes:
    """GT delimiter '|' (phased) vs '/' (unphased) — semantically equivalent
    for Allelix's carrier-rule annotation. Phasing tells you which
    chromosome each allele lives on, which the annotation pipeline doesn't
    use. The parser must accept both delimiters.
    """

    def test_phased_heterozygote(self, tmp_path: Path) -> None:
        """GT='0|1' resolves the same as '0/1'."""
        f = tmp_path / "phased.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\t1000\trs1801133\tG\tA\t100\tPASS\t.\tGT\t0|1\n"
        )
        variants = list(VcfParser().parse(f))
        assert len(variants) == 1
        v = variants[0]
        assert v.rsid == "rs1801133"
        assert {v.allele1, v.allele2} == {"G", "A"}

    def test_phased_homozygous_alt(self, tmp_path: Path) -> None:
        """GT='1|1' resolves the same as '1/1'."""
        f = tmp_path / "phased_hom.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\t1000\trs1801133\tG\tA\t100\tPASS\t.\tGT\t1|1\n"
        )
        variants = list(VcfParser().parse(f))
        assert len(variants) == 1
        v = variants[0]
        assert v.allele1 == "A"
        assert v.allele2 == "A"

    def test_phased_multi_allelic(self, tmp_path: Path) -> None:
        """GT='1|2' on a multi-allelic site resolves to (first ALT, second ALT)."""
        f = tmp_path / "phased_multi.vcf"
        f.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
            "1\t1000\trs900000001\tA\tG,C\t100\tPASS\t.\tGT\t1|2\n"
        )
        variants = list(VcfParser().parse(f))
        assert len(variants) == 1
        v = variants[0]
        assert {v.allele1, v.allele2} == {"G", "C"}

    def test_phased_and_unphased_yield_identical_variants(self, tmp_path: Path) -> None:
        """Phasing is metadata; the carrier-rule-relevant alleles are identical."""
        f_phased = tmp_path / "phased.vcf"
        f_unphased = tmp_path / "unphased.vcf"
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=100,assembly=GRCh38>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n"
        )
        f_phased.write_text(header + "1\t1000\trs1801133\tG\tA\t100\tPASS\t.\tGT\t0|1\n")
        f_unphased.write_text(header + "1\t1000\trs1801133\tG\tA\t100\tPASS\t.\tGT\t0/1\n")
        v_phased = list(VcfParser().parse(f_phased))
        v_unphased = list(VcfParser().parse(f_unphased))
        assert v_phased == v_unphased


# ── parse: gVCF reference-block skipping ───────────────────────


class TestParseGvcf:
    def test_reference_blocks_are_skipped(self) -> None:
        """gVCF reference blocks (<NON_REF> + END) are NOT yielded as variants.

        An earlier test phrasing said "yielded as homozygous
        reference" but the corrected v2.0 behavior is SKIP entirely —
        reference blocks match nothing in any annotation database and
        would burn pipeline cycles for zero hits. The
        tested-vs-untested distinction is reserved for v2.1+.
        """
        variants = list(VcfParser().parse(_path(MOCK_GVCF)))
        # No variant should have ALT containing < or be the placeholder
        # reference block (REF-only).
        for v in variants:
            assert "<" not in v.allele1
            assert "<" not in v.allele2

    def test_gvcf_reference_block_skipped_even_when_spanning_known_rsid(self) -> None:
        """Reference block spanning a position with a known rsid is still skipped.

        The mock has block 1:11796322-11854475 immediately after the
        rs1801133 variant call (which IS yielded). The block itself,
        even though it spans positions that have rsIDs in dbSNP,
        produces no Variant.
        """
        variants = list(VcfParser().parse(_path(MOCK_GVCF)))
        rsids = [v.rsid for v in variants]
        # The variant line for rs1801133 IS yielded:
        assert "rs1801133" in rsids
        # But the reference block lines (which have ID='.') produce no
        # variants.
        empty_rsid_variants = [v for v in variants if not v.rsid]
        assert empty_rsid_variants == []

    def test_gvcf_variant_lines_with_non_ref_alt_yield_correctly(self) -> None:
        """ALT='A,<NON_REF>' on a variant line resolves GT=0/1 to (REF, A).

        The <NON_REF> is the second ALT (index 2 in 1-based GT), so
        GT=0/1 picks REF and the first ALT. <NON_REF> itself should
        never appear in the resulting Variant.
        """
        variants = list(VcfParser().parse(_path(MOCK_GVCF)))
        by_rsid = {v.rsid: v for v in variants}
        # rs1801133: REF=G, ALT=A,<NON_REF>, GT=0/1 → G/A
        v = by_rsid["rs1801133"]
        assert {v.allele1, v.allele2} == {"G", "A"}


# ── parse: multi-sample handling ───────────────────────────────


class TestMultiSample:
    def test_raises_without_sample_binding(self) -> None:
        with pytest.raises(MultiSampleError) as exc_info:
            list(VcfParser().parse(_path(MOCK_MULTISAMPLE)))
        msg = str(exc_info.value)
        assert "SAMPLE_A" in msg
        assert "SAMPLE_B" in msg
        assert "SAMPLE_C" in msg

    def test_raises_on_unknown_sample(self) -> None:
        with pytest.raises(SampleNotFoundError) as exc_info:
            list(VcfParser(sample="NOT_A_SAMPLE").parse(_path(MOCK_MULTISAMPLE)))
        assert "NOT_A_SAMPLE" in str(exc_info.value)

    def test_picks_sample_a_correctly(self) -> None:
        """SAMPLE_A: rs1801133 0/1 (carrier), rs4680 0/0 (skip), rs1801131 0/1."""
        variants = list(VcfParser(sample="SAMPLE_A").parse(_path(MOCK_MULTISAMPLE)))
        rsids = {v.rsid for v in variants}
        assert "rs1801133" in rsids
        assert "rs4680" not in rsids
        assert "rs1801131" in rsids

    def test_picks_sample_b_correctly(self) -> None:
        """SAMPLE_B: rs1801133 1/1, rs4680 0/1, rs1801131 0/0 (skip)."""
        variants = list(VcfParser(sample="SAMPLE_B").parse(_path(MOCK_MULTISAMPLE)))
        rsids = {v.rsid for v in variants}
        assert "rs1801133" in rsids
        assert "rs4680" in rsids
        assert "rs1801131" not in rsids

    def test_picks_sample_c_correctly(self) -> None:
        """SAMPLE_C: rs1801133 0/0 (skip), rs4680 1/1, rs1801131 1/1."""
        variants = list(VcfParser(sample="SAMPLE_C").parse(_path(MOCK_MULTISAMPLE)))
        rsids = {v.rsid for v in variants}
        assert "rs1801133" not in rsids
        assert "rs4680" in rsids
        assert "rs1801131" in rsids


# ── parse: gzipped VCF ─────────────────────────────────────────


class TestGzippedVcf:
    def test_parse_round_trip_through_gz(self, tmp_path: Path) -> None:
        """gzip-compressed VCF yields the same variants as uncompressed."""
        uncompressed = list(VcfParser().parse(_path(MOCK_VCF)))
        gz = tmp_path / "mock_vcf.vcf.gz"
        with open(MOCK_VCF, "rb") as src, gzip.open(gz, "wb") as dst:
            dst.write(src.read())
        compressed = list(VcfParser().parse(gz))
        assert uncompressed == compressed

    def test_detect_gzip_by_magic_not_extension(self, tmp_path: Path) -> None:
        """File without .gz extension but with gzip magic bytes still parses.

        Sniffs ``1f 8b`` magic, not the extension — robust to misnaming.
        """
        # Note: the parser detects gzip by magic bytes, regardless of
        # the file extension.
        misnamed = tmp_path / "misnamed.vcf"
        with open(MOCK_VCF, "rb") as src:
            content = src.read()
        with gzip.open(misnamed, "wb") as dst:
            dst.write(content)
        variants = list(VcfParser().parse(misnamed))
        assert len(variants) > 0


# ── Registry integration ───────────────────────────────────────


class TestRegistryRegistration:
    def test_vcf_parser_in_registry(self) -> None:
        """VcfParser is registered in parsers/__init__.py:PARSERS."""
        from allelix.parsers import PARSERS, get_parser_by_name

        names = [p.name for p in PARSERS]
        assert "vcf" in names
        # Lookup by name works
        parser = get_parser_by_name("vcf")
        assert isinstance(parser, VcfParser)

    def test_auto_detect_picks_vcf_parser(self) -> None:
        """detect_parser() resolves mock_vcf.vcf to VcfParser."""
        from allelix.parsers import detect_parser

        parser = detect_parser(_path(MOCK_VCF))
        assert isinstance(parser, VcfParser)


# ── NO_CALL_MARKER export check ────────────────────────────────


class TestNoCallEncoding:
    def test_no_call_marker_constant(self) -> None:
        """NO_CALL_MARKER stays at '-' across the codebase."""
        assert NO_CALL_MARKER == "-"


class TestFormatSampleList:
    """1000 Genomes-scale sample lists are truncated for human-readable errors."""

    def test_under_threshold_shows_all(self) -> None:
        assert format_sample_list(["A", "B", "C"]) == "A, B, C"

    def test_at_threshold_shows_all(self) -> None:
        samples = [f"S{i}" for i in range(10)]
        assert format_sample_list(samples, max_shown=10) == ", ".join(samples)

    def test_over_threshold_truncates(self) -> None:
        samples = [f"S{i}" for i in range(15)]
        result = format_sample_list(samples, max_shown=10)
        assert "S0" in result and "S9" in result
        assert "S10" not in result and "S14" not in result
        assert "... and 5 more" in result

    def test_thousand_genomes_scale(self) -> None:
        """3,202 samples render to under 200 chars instead of 30KB."""
        samples = [f"HG{i:05d}" for i in range(3202)]
        result = format_sample_list(samples)
        assert result.startswith("HG00000, HG00001")
        assert "... and 3192 more" in result
        assert len(result) < 200

    def test_empty_list(self) -> None:
        assert format_sample_list([]) == ""

    def test_message_in_sample_error_uses_helper(self) -> None:
        """The error path actually routes through the helper end-to-end."""
        # The committed mock_multisample.vcf has 3 samples — under threshold.
        # Construct a parser with a sample binding that won't match, exercising
        # the SampleNotFoundError path with a small list.
        with pytest.raises(SampleNotFoundError) as exc_info:
            list(VcfParser(sample="NOPE").parse(_path(MOCK_MULTISAMPLE)))
        # All three sample names appear (3 ≤ default max_shown=10)
        for s in ("SAMPLE_A", "SAMPLE_B", "SAMPLE_C"):
            assert s in str(exc_info.value)
        assert "... and" not in str(exc_info.value)


class TestCanonicalRsid:
    """Parser-layer normalization of the VCF ID column."""

    def test_dot_returns_empty(self) -> None:
        from allelix.parsers.vcf import _canonical_rsid

        assert _canonical_rsid(".") == ""

    def test_empty_returns_empty(self) -> None:
        from allelix.parsers.vcf import _canonical_rsid

        assert _canonical_rsid("") == ""

    def test_rs_lowercased(self) -> None:
        from allelix.parsers.vcf import _canonical_rsid

        assert _canonical_rsid("RS1801133") == "rs1801133"
        assert _canonical_rsid("rs1801133") == "rs1801133"

    def test_rs_prefix_non_rsid_preserves_case(self) -> None:
        """Non-rsID tokens starting with RS (e.g., RSPO1) are never lowercased."""
        from allelix.parsers.vcf import _canonical_rsid

        assert _canonical_rsid("RSPO1") == "RSPO1"
        assert _canonical_rsid("rspo1") == "rspo1"
        assert _canonical_rsid("RSPO1;RS1801133") == "rs1801133"

    def test_cosmic_preserved(self) -> None:
        """Non-rs external-DB IDs pass through unchanged."""
        from allelix.parsers.vcf import _canonical_rsid

        assert _canonical_rsid("COSV12345") == "COSV12345"

    def test_positional_synthetic_returns_empty(self) -> None:
        """1000 Genomes positional IDs (`22:10519265:CA:C`) → empty.

        The variant is then routed through ClinVar position-keyed
        resolution rather than carrying a meaningless string in its
        rsid field.
        """
        from allelix.parsers.vcf import _canonical_rsid

        assert _canonical_rsid("22:10519265:CA:C") == ""
        assert _canonical_rsid("1:11856378:G:A") == ""

    def test_rs_in_semicolon_list_wins(self) -> None:
        """If the ID column has multiple ;-separated values, first rs wins."""
        from allelix.parsers.vcf import _canonical_rsid

        assert _canonical_rsid("COSV1;rs1801133") == "rs1801133"
        assert _canonical_rsid("rs1801133;RCV000123") == "rs1801133"


class TestValidateSample:
    """validate_sample() pre-flight without consuming variant data."""

    def test_single_sample_does_not_raise(self) -> None:
        VcfParser().validate_sample(_path(MOCK_VCF))

    def test_multi_sample_unbound_raises(self) -> None:
        with pytest.raises(MultiSampleError):
            VcfParser().validate_sample(_path(MOCK_MULTISAMPLE))

    def test_multi_sample_with_valid_binding_does_not_raise(self) -> None:
        VcfParser(sample="SAMPLE_A").validate_sample(_path(MOCK_MULTISAMPLE))

    def test_unknown_sample_raises(self) -> None:
        with pytest.raises(SampleNotFoundError):
            VcfParser(sample="NOPE").validate_sample(_path(MOCK_MULTISAMPLE))


def test_stray_single_hash_comment_before_chrom_raises_clear_error(tmp_path: Path) -> None:
    from allelix.parsers import DamagedFileError

    vcf = tmp_path / "stray_comment.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "# stray comment after meta\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "1\t100\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    with pytest.raises(DamagedFileError, match="stray comment line before #CHROM"):
        list(VcfParser().parse(vcf))


class TestFastPathSlowPathParity:
    """Differential parity: VcfParser fast paths match the general slow path identically."""

    @staticmethod
    def _run_parse(
        vcf: Path,
        *,
        keep_filtered: bool,
        watch_loci: set[tuple[str, int]],
        ref_targets: set[tuple[str, int]],
        block_targets: set[tuple[str, int]] | None = None,
        panel_rsids: frozenset[str] = frozenset(),
        panel_placements: dict[str, frozenset[tuple[str, int, str]]] | None = None,
        panel_snv_placements: dict[str, frozenset[tuple[str, int, str]]] | None = None,
        min_gq: int = 20,
    ) -> dict[str, object]:
        parser = VcfParser(keep_filtered=keep_filtered, min_gq=min_gq)
        if watch_loci:
            parser.watch(watch_loci, set())
        if ref_targets or block_targets:
            by_chrom: dict[str, list[int]] = {}
            for chrom, pos in sorted(ref_targets):
                by_chrom.setdefault(chrom, []).append(pos)
            by_chrom_block: dict[str, list[int]] = {}
            for chrom, pos in sorted(block_targets or ()):
                by_chrom_block.setdefault(chrom, []).append(pos)
            parser.watch_reference_targets(by_chrom, block_loci=by_chrom_block)
        if panel_rsids:
            parser.watch_panel(
                panel_rsids,
                panel_placements,
                snv_placements=panel_snv_placements,
            )
        variants = list(parser.parse(vcf))
        stats = parser.quality_stats
        assert stats is not None
        return {
            "variants": [
                (
                    v.rsid,
                    v.chromosome,
                    v.position,
                    v.allele1,
                    v.allele2,
                    v.ref,
                    v.haploid,
                    v.input_alt,
                    v.star_half,
                    v.listed_rsids,
                    v.source_id_tokens,
                    v.phased,
                    v.phase_set,
                )
                for v in variants
            ],
            "genotype_records": stats.genotype_records,
            "hom_ref_calls": stats.hom_ref_calls,
            "non_reference_calls": stats.non_reference_calls,
            "filtered_rows": stats.filtered_rows,
            "filtered_by_label": dict(stats.filtered_by_label),
            "low_quality_calls": stats.low_quality_calls,
            "half_calls": stats.half_calls,
            "spanning_deletion_calls": stats.spanning_deletion_calls,
            "no_genotype_rows": stats.no_genotype_rows,
            "unusable_genotype_calls": stats.unusable_genotype_calls,
            "is_gvcf": stats.is_gvcf,
            "gvcf_block_target_calls": stats.gvcf_block_target_calls,
            "gvcf_block_low_quality_targets": stats.gvcf_block_low_quality_targets,
            "gvcf_block_hits": {k: list(v) for k, v in parser.gvcf_block_hits.items()},
            "gvcf_block_hits_wide": list(parser.gvcf_block_hits_wide),
            "panel_observations": dict(parser.panel_observations),
            "reference_calls": {k: dict(v) for k, v in stats.reference_calls.items()},
            "reference_record_index": dict(stats.reference_record_index),
            "reference_target_calls": list(parser.reference_target_calls),
            "reference_target_blocked": set(parser.reference_target_blocked),
            "locus_states": dict(stats.locus_states),
            "rsid_states": dict(stats.rsid_states),
        }

    @pytest.mark.parametrize(
        "keep_filtered", [False, True], ids=["drop-filtered", "keep-filtered"]
    )
    def test_fast_path_matches_slow_path_across_edge_cases(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, keep_filtered: bool
    ) -> None:
        """0/0 want_state=False, FT edge strings, FORMAT=GTT:GQ, low GQ, DP=0, spanning *."""
        from allelix.parsers import vcf as vcf_mod

        vcf = tmp_path / "parity.g.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            '##ALT=<ID=NON_REF,Description="Represents any possible alternative allele">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=GTT,Number=1,Type=String,Description="Malformed tag">\n'
            '##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
            '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            # Explicit 0/0 SNV (both passing and low GQ / DP=0) at watched & unwatched loci
            "1\t100\trs100\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/0:40:20\n"
            "1\t101\trs101\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/0:5:20\n"
            "1\t102\trs102\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/0:40:0\n"
            # FT values that must NOT be treated as failed filters
            "1\t200\trs200\tA\tG\t50\tPASS\t.\tGT:FT:GQ:DP\t0/1:PASS;PASS:40:20\n"
            "1\t201\trs201\tA\tG\t50\tPASS\t.\tGT:FT:GQ:DP\t0/1:PASS;:40:20\n"
            "1\t202\trs202\tA\tG\t50\tPASS\t.\tGT:FT:GQ:DP\t1/1:;:40:20\n"
            "1\t203\trs203\tA\tG\t50\tPASS\t.\tGT:FT:GQ:DP\t0/0:PASS;PASS:40:20\n"
            "1\t204\trs204\tA\tG\t50\tPASS\t.\tGT:FT:GQ:DP\t0/0:PASS;:40:20\n"
            "1\t205\trs205\tA\tG\t50\tPASS\t.\tGT:FT:GQ:DP\t0/0:;:40:20\n"
            # FT real filter failure (alone and combined with PASS)
            "1\t206\trs206\tA\tG\t50\tPASS\t.\tGT:FT:GQ:DP\t0/1:PASS;LowQual:40:20\n"
            "1\t207\trs207\tA\tG\t50\tPASS\t.\tGT:FT:GQ:DP\t0/0:LowQual:40:20\n"
            # Low GQ and DP=0 on non-ref biallelic SNVs
            "1\t300\trs300\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:10:20\n"
            "1\t301\trs301\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t1/1:40:0\n"
            # Malformed FORMAT starting with GT (GTT:GQ) on gVCF block & variant row
            "1\t400\t.\tA\t<NON_REF>\t.\tPASS\tEND=450\tGTT:GQ\t0/0:30\n"
            "1\t405\t.\tA\tG\t50\tPASS\t.\tGTT:GQ\t0/1:30\n"
            "1\t460\t.\tA\t<NON_REF>\t.\tPASS\tEND=470\tGT:GQ\t0/0:30\n"
            "1\t480\t.\tA\t<NON_REF>\t.\tPASS\tEND=490\tGT:GQ\t0/0:5\n"
            # Spanning deletions (*)
            "1\t500\trs500\tA\tG,*\t50\tPASS\t.\tGT:GQ:DP\t1/2:40:20\n"
            "1\t501\trs501\tA\t*\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:20\n"
            # REF == "-" (NO_CALL_MARKER) must fall through to slow path as half-call
            "1\t550\trs550\t-\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:20\n"
            "1\t551\trs551\t-\tA\t50\tPASS\t.\tGT:GQ:DP\t1/0:40:20\n"
            "1\t552\trs552\t-\tA\t50\tPASS\t.\tGT:GQ:DP\t0|1:40:20\n"
            "1\t553\trs553\t-\tA\t50\tPASS\t.\tGT:GQ:DP\t1|0:40:20\n"
            # Phased + PS parity across valid, missing, invalid, unphased, low-GQ, haploid, 1|2
            "1\t600\trs600\tA\tG\t50\tPASS\t.\tGT:GQ:DP:PS\t0|1:40:20:600\n"
            "1\t601\trs601\tC\tT\t50\tPASS\t.\tGT:GQ:DP:PS\t1|0:40:20:600\n"
            "1\t602\trs602\tG\tA\t50\tPASS\t.\tGT:GQ:DP:PS\t0|1:40:20:.\n"
            "1\t603\trs603\tT\tC\t50\tPASS\t.\tGT:GQ:DP:PS\t0|1:40:20:bad\n"
            "1\t604\trs604\tA\tT\t50\tPASS\t.\tGT:GQ:DP:PS\t0/1:40:20:600\n"
            "1\t605\trs605\tA\tC\t50\tPASS\t.\tGT:GQ:DP:PS\t0|1:5:20:600\n"
            "1\t606\trs606\tG\tC\t50\tPASS\t.\tGT:GQ:DP:PS\t1|1:40:20:600\n"
            "1\t607\trs607\tC\tA\t50\tPASS\t.\tGT:GQ:DP:PS\t1:40:20:600\n"
            "1\t608\trs608\tA\tG,T\t50\tPASS\t.\tGT:GQ:DP:PS\t1|2:40:20:600\n"
            "1\t609\trs609\tA\tG\t50\tPASS\t.\tGT:PS:PS\t0|1:600:700\n"
            # Mixed rsID + vendor ID and non-rsID aliases exercise source_id_tokens parity
            "1\t610\trs1801133;VG01S1234\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:20\n"
            "1\t611\tRSPO1;ProbeX\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:20\n",
            encoding="utf-8",
        )
        watch_loci = {
            ("1", 100),
            ("1", 101),
            ("1", 425),
            ("1", 465),
            ("1", 485),
            ("1", 550),
        }
        ref_targets = {("1", 100), ("1", 101), ("1", 102), ("1", 203), ("1", 204), ("1", 205)}

        fast = self._run_parse(
            vcf, keep_filtered=keep_filtered, watch_loci=watch_loci, ref_targets=ref_targets
        )

        # Force every record onto the general slow path and compare 1-for-1.
        monkeypatch.setattr(vcf_mod, "_format_layout", lambda _fmt: None)
        monkeypatch.setattr(vcf_mod, "_FAST_REF_BLOCK_ALTS", frozenset())
        slow = self._run_parse(
            vcf, keep_filtered=keep_filtered, watch_loci=watch_loci, ref_targets=ref_targets
        )

        assert fast == slow
        # Spot-check key invariants directly:
        # 1. Explicit 0/0 with want_state=False still registers reference_target_calls.
        target_loci = {c.locus for c in fast["reference_target_calls"]}
        assert {("1", 100), ("1", 203), ("1", 204), ("1", 205)} <= target_loci
        # Low-GQ / DP=0 0/0 calls must not emit confident reference target calls.
        assert ("1", 101) not in target_loci
        assert ("1", 102) not in target_loci
        # 2. FT in {"PASS;PASS", "PASS;", ";"} were NOT counted as filtered.
        kept_rsids = {v[0] for v in fast["variants"]}
        assert {"rs200", "rs201", "rs202"} <= kept_rsids
        # 3. Malformed FORMAT="GTT:GQ" was not misread as GT (block ignored, variant no_gt).
        assert ("1", 425) not in fast["locus_states"]
        assert fast["no_genotype_rows"] == 1
        # 4. REF == "-" rows fall through and count as half_calls matching the slow path.
        assert fast["half_calls"] >= 4
        assert fast["locus_states"][("1", 550)] == (vcf_mod.NO_CALL, "no_call")
        # 5. Mixed-ID and vendor-ID ALT rows emit non-empty source_id_tokens on both paths.
        vendor_by_pos = {v[2]: (v[0], v[10]) for v in fast["variants"] if v[2] in (610, 611)}
        assert vendor_by_pos == {
            610: ("rs1801133", ("VG01S1234",)),
            611: ("RSPO1", ("RSPO1", "ProbeX")),
        }

    @pytest.mark.parametrize("min_gq", [20, 0], ids=["min_gq20", "min_gq0"])
    @pytest.mark.parametrize("keep_filtered", [False, True], ids=["drop-filt", "keep-filt"])
    def test_gvcf_block_fast_path_matches_slow_path_across_callers_and_panels(
        self,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        min_gq: int,
        keep_filtered: bool,
    ) -> None:
        """Fast-path and slow-path parity across GATK, DeepVariant, DRAGEN, and panel blocks."""
        from allelix.parsers import vcf as vcf_mod

        vcf = tmp_path / "gvcf_parity.g.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            '##ALT=<ID=NON_REF,Description="Any non-reference allele">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
            '##INFO=<ID=BLOCKAVG_min30p3a,Number=0,Type=Flag,Description="DRAGEN block">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
            '##FORMAT=<ID=GQX,Number=1,Type=Integer,Description="DRAGEN GQX">\n'
            '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Min DP">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            # GATK passing block covering anchor pos 100 plus interior pos 105 and pos 110
            "1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=120\tGT:DP:GQ:MIN_DP\t0/0:25:45:18\n"
            # DeepVariant block (GQ + MIN_DP, no DP): passing vs MIN_DP=0
            "1\t200\t.\tC\t<*>\t.\tPASS\tEND=250\tGT:GQ:MIN_DP\t0/0:30:12\n"
            "1\t260\t.\tG\t<*>\t.\tPASS\tEND=290\tGT:GQ:MIN_DP\t0/0:30:0\n"
            # DRAGEN multi-tag INFO with GQX < min_gq and GQX=.
            "1\t300\t.\tT\t<NON_REF>\t.\tPASS\tEND=340;BLOCKAVG_min30p3a\tGT:GQ:GQX:DP\t0/0:40:10:20\n"
            "1\t350\t.\tA\t<NON_REF>\t.\tPASS\tBLOCKAVG_min30p3a;END=390\tGT:GQ:GQX:DP\t0/0:40:.:20\n"
            # Missing GQ=. and missing DP (fail closed on blocks)
            "1\t400\t.\tC\t<NON_REF>\t.\tPASS\tEND=430\tGT:GQ:DP\t0/0:.:20\n"
            "1\t440\t.\tG\t<NON_REF>\t.\tPASS\tEND=470\tGT:GQ\t0/0:40\n"
            # Filtered block
            "1\t500\t.\tT\t<NON_REF>\t.\tLowQual\tEND=530\tGT:GQ:DP\t0/0:40:20\n"
            # 1-bp <NON_REF> without END= and ALT=. with END=
            "1\t600\t.\tA\t<NON_REF>\t.\tPASS\t.\tGT:GQ:DP\t0/0:40:20\n"
            "1\t620\t.\tC\t.\t.\tPASS\tEND=640\tGT:GQ:DP\t0/0:40:20\n"
            # Overlapping variant after block overrides 105
            "1\t105\t.\tG\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:20\n"
            # Out-of-order block (triggers unsorted fallback) + haploid block on X
            "1\t150\t.\tA\t<NON_REF>\t.\tPASS\tEND=160\tGT:GQ:DP\t0/0:40:20\n"
            "X\t700\t.\tG\t<NON_REF>\t.\tPASS\tEND=750\tGT:GQ:DP\t0:40:20\n",
            encoding="utf-8",
        )
        block_targets = {
            ("1", 100),
            ("1", 105),
            ("1", 110),
            ("1", 155),
            ("1", 210),
            ("1", 270),
            ("1", 310),
            ("1", 360),
            ("1", 410),
            ("1", 450),
            ("1", 510),
            ("1", 600),
            ("1", 630),
            ("X", 720),
        }
        panel_placements = {
            "rs1": frozenset({("1", 110, "G")}),
            "rs2": frozenset({("1", 105, "G")}),  # overridden by 0/1 variant
            "rs3": frozenset({("1", 270, "A")}),  # MIN_DP=0 -> low_gq_block
            "rs4": frozenset({("1", 510, "C")}),  # filtered block
            "rs5": frozenset({("1", 220, "AT")}),  # non-SNV indel -> reference_block_or_symbolic
            "rs6": frozenset({("X", 720, "C")}),  # haploid block -> C
        }
        panel_snv = {k: v for k, v in panel_placements.items() if k != "rs5"}
        panel_rsids = frozenset(panel_placements)

        fast = self._run_parse(
            vcf,
            keep_filtered=keep_filtered,
            watch_loci={("1", 110), ("1", 310), ("1", 410)},
            ref_targets=block_targets,
            block_targets=block_targets,
            panel_rsids=panel_rsids,
            panel_placements=panel_placements,
            panel_snv_placements=panel_snv,
            min_gq=min_gq,
        )
        monkeypatch.setattr(vcf_mod, "_format_layout", lambda _fmt: None)
        monkeypatch.setattr(vcf_mod, "_FAST_REF_BLOCK_ALTS", frozenset())
        slow = self._run_parse(
            vcf,
            keep_filtered=keep_filtered,
            watch_loci={("1", 110), ("1", 310), ("1", 410)},
            ref_targets=block_targets,
            block_targets=block_targets,
            panel_rsids=panel_rsids,
            panel_placements=panel_placements,
            panel_snv_placements=panel_snv,
            min_gq=min_gq,
        )
        assert fast == slow
        obs = fast["panel_observations"]
        assert isinstance(obs, dict)
        assert obs["rs1"].state == "reference" and obs["rs1"].genotype == "G/G"
        assert obs["rs2"].state == "called" and obs["rs2"].genotype == "G/T"
        assert obs["rs3"].state == "no_call" and obs["rs3"].reason == "low_gq_block"
        assert obs["rs5"].state == "no_call" and obs["rs5"].reason == "reference_block_or_symbolic"
        assert obs["rs6"].state == "reference" and obs["rs6"].genotype == "C"
        if keep_filtered:
            assert obs["rs4"].state == "reference" and obs["rs4"].genotype == "C/C"
        else:
            assert obs["rs4"].state == "no_call" and obs["rs4"].reason == "filtered"

    def test_parse_record_hom_ref_returns_state_even_when_want_state_false(self) -> None:
        """_parse_record on 0/0 SNV returns (REFERENCE, '') or LOW_GQ even if want_state=False."""
        from allelix.parsers.vcf import (
            NO_CALL,
            REASON_LOW_GQ_BLOCK,
            REFERENCE,
            VcfQualityStats,
            _parse_record,
        )

        stats = VcfQualityStats()
        row_ok = ["1", "100", "rs1", "A", "G", "50", "PASS", ".", "GT:GQ:DP", "0/0:40:20"]
        v_ok, s_ok = _parse_record(row_ok, "\t".join(row_ok), 0, stats, want_state=False)
        assert v_ok is None and s_ok == (REFERENCE, "")

        row_low = ["1", "101", "rs2", "A", "G", "50", "PASS", ".", "GT:GQ:DP", "0/0:5:20"]
        v_low, s_low = _parse_record(row_low, "\t".join(row_low), 0, stats, want_state=False)
        assert v_low is None and s_low == (NO_CALL, REASON_LOW_GQ_BLOCK)

    def test_split_vs_merged_phase_parity_duplicate_ps_and_32bit_bounds(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Split 1|.:7 + .|1:7 matches merged 1|2:7; conflicting/out-of-range PS clears phase."""
        from allelix.parsers import vcf as vcf_mod

        hdr = (
            "##fileformat=VCFv4.2\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        )
        merged = tmp_path / "merged.vcf"
        merged.write_text(hdr + "17\t1000\trs1\tA\tG,T\t50\tPASS\t.\tGT:PS\t1|2:7\n")
        split = tmp_path / "split.vcf"
        split.write_text(
            hdr
            + "17\t1000\trs1\tA\tG\t50\tPASS\t.\tGT:PS\t1|.:7\n"
            + "17\t1000\trs1\tA\tT\t50\tPASS\t.\tGT:PS\t.|1:7\n"
        )
        p_merged = VcfParser()
        p_merged.combine_split_sites = True
        p_split = VcfParser()
        p_split.combine_split_sites = True
        vm = list(p_merged.parse(merged))
        vs = list(p_split.parse(split))
        assert len(vm) == len(vs) == 1
        assert (vm[0].allele1, vm[0].allele2, vm[0].phased, vm[0].phase_set) == (
            "G",
            "T",
            True,
            7,
        )
        assert (vs[0].allele1, vs[0].allele2, vs[0].phased, vs[0].phase_set) == (
            "G",
            "T",
            True,
            7,
        )

        # Duplicate conflicting GT:PS:PS and 32-bit PS bounds match across fast vs slow paths
        edge = tmp_path / "ps_edges.vcf"
        edge.write_text(
            hdr
            + "1\t100\trs10\tA\tG\t50\tPASS\t.\tGT:PS:PS\t0|1:7:8\n"
            + "1\t101\trs11\tA\tG\t50\tPASS\t.\tGT:PS:PS\t0|1:7:7\n"
            + "1\t102\trs12\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:2147483647\n"
            + "1\t103\trs13\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:2147483648\n"
            + "1\t104\trs14\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:99999999999\n"
        )
        fast_vars = [(v.rsid, v.phased, v.phase_set) for v in VcfParser().parse(edge)]
        monkeypatch.setattr(vcf_mod, "_format_layout", lambda _fmt: None)
        slow_vars = [(v.rsid, v.phased, v.phase_set) for v in VcfParser().parse(edge)]
        assert (
            fast_vars
            == slow_vars
            == [
                ("rs10", False, None),
                ("rs11", True, 7),
                ("rs12", True, 2147483647),
                ("rs13", False, None),
                ("rs14", False, None),
            ]
        )
