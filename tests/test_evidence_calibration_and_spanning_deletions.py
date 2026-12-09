# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for ADR-0076 hemizygous spanning deletions and evidence calibration.

Covers:
- Hemizygous spanning deletions (zygosity, display, 1|2 vs 2|1 phasing into
  same_gene_het_groups, copies=1 plausibility, PLINK export, ClinPGx warning via
  rsID and MANE transcript gene overlap, and 0/2 disposition).
- ClinVar 1-star single-submitter common-allele calibration badge.
- Per-finding imputed rare-call cue across imputed input methods, INFO/TYPED and
  INFO/TYPED_ONLY exemptions (fast path, slow path, split sites), chrX/chrY
  coding NO_FREQUENCY, and MT/non-coding/hom-ref abstention.
- CPIC boolean column validation, copy-number/structural exclusion, reference
  backbone protection, and NAT2 *1 preservation.
- Two-line single-SNP PGx limitation notice across HTML, print summary, terminal.
- Unplaced/unknown contig counts across JSON, HTML, and console.
- Annotated VCF ALLELIX_GWAS INFO header description.
"""

from __future__ import annotations

import contextlib
import io
import json
import sqlite3
from typing import TYPE_CHECKING

import pytest
from click.testing import CliRunner
from rich.console import Console

from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
from allelix.annotators.gnomad import GnomadAnnotator
from allelix.annotators.pharmgkb import PharmGKBAnnotator
from allelix.cli import main
from allelix.consequence.cache import TranscriptCache
from allelix.databases import cpic_loader
from allelix.databases._versions import (
    CLINVAR_INTERPRETER_VERSION,
    GNOMAD_SCHEMA_VERSION,
    PHARMGKB_INTERPRETER_VERSION,
    TRANSCRIPT_SCHEMA_VERSION,
)
from allelix.databases.cpic_loader import (
    FUNCTION_CLASS_DECREASED,
    FUNCTION_CLASS_INCREASED,
    FUNCTION_CLASS_NORMAL,
    CpicIncompleteError,
    _check_whole_table,
    fetch_cpic_allele_functions,
)
from allelix.databases.schema import (
    CLINVAR_SCHEMA,
    GNOMAD_SCHEMA,
    PHARMGKB_SCHEMA,
    TRANSCRIPT_SCHEMA,
    TRANSCRIPT_WINDOWS_SCHEMA,
)
from allelix.exporters.plink import _BED_MISSING, export_plink
from allelix.models import (
    HEMIZYGOUS_DELETION,
    Annotation,
    Variant,
    annotation_to_public_dict,
)
from allelix.parsers.vcf import VcfParser
from allelix.reports import SINGLE_SNP_PGX_NOTICE, unplaced_contig_line
from allelix.reports._pipeline import (
    AnalysisResult,
    _flag_imputed_rare_calls,
    _flag_plausibility,
    _flag_single_submitter_common_allele,
    run_analysis,
)
from allelix.reports.html import render_html
from allelix.reports.json_report import render_json
from allelix.reports.same_gene_hets import compute_same_gene_het_groups
from allelix.reports.terminal import render_terminal
from allelix.reports.vcf import render_vcf
from allelix.utils.plausibility import DEFAULT_THRESHOLDS

if TYPE_CHECKING:
    from pathlib import Path


def _seed_clinvar(cache: Path, rows: list[tuple], *, build: str = "GRCh38") -> None:
    db = cache / f"clinvar.{build}.sqlite"
    with contextlib.closing(sqlite3.connect(db)) as conn:
        conn.executescript(CLINVAR_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                clinvar_record_name(build),
                "https://example.org/clinvar",
                "2026-01-01",
                "2026-01-01T00:00:00Z",
                len(rows),
                f"iv:{CLINVAR_INTERPRETER_VERSION}",
            ),
        )
        conn.executemany(
            "INSERT INTO clinvar_variants "
            "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
            "review_status, aggregate_review_status, allele_id, aggregate) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            rows,
        )
        conn.commit()


def _seed_gnomad(cache: Path, rows: list[tuple]) -> None:
    db = cache / "gnomad.sqlite"
    with contextlib.closing(sqlite3.connect(db)) as conn:
        conn.executescript(GNOMAD_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                "gnomad",
                "https://example.org/gnomad",
                "4.1",
                "2026-01-01T00:00:00Z",
                len(rows),
                f"sv:{GNOMAD_SCHEMA_VERSION}",
            ),
        )
        conn.executemany(
            "INSERT INTO gnomad_frequencies "
            "(chrom, pos, ref, alt, rsid, af, af_popmax, faf95_max) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            rows,
        )
        conn.commit()


def _seed_pharmgkb(cache: Path, rows: list[tuple]) -> None:
    db = cache / "pharmgkb.sqlite"
    with contextlib.closing(sqlite3.connect(db)) as conn:
        conn.executescript(PHARMGKB_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                "pharmgkb",
                "https://example.org/pharmgkb",
                "2026-01-01",
                "2026-01-01T00:00:00Z",
                len(rows),
                f"iv:{PHARMGKB_INTERPRETER_VERSION}",
            ),
        )
        conn.executemany(
            "INSERT INTO pharmgkb_annotations "
            "(rsid, genotype, gene, drugs, phenotype, phenotype_category, annotation_text, "
            "level_of_evidence, score, pgkb_annotation_id, allele_function, function_class, "
            "is_nonfinding) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            rows,
        )
        conn.commit()


def _seed_transcripts(
    cache: Path, *, chrom: str, start: int, end: int, symbol: str
) -> TranscriptCache:
    tx_db = cache / "transcripts.GRCh38.sqlite"
    win_db = cache / "transcript_windows.GRCh38.sqlite"
    with contextlib.closing(sqlite3.connect(tx_db)) as conn:
        conn.executescript(TRANSCRIPT_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                "transcripts_grch38",
                "https://example.org/tx",
                "2026-01-01",
                "2026-01-01T00:00:00Z",
                1,
                f"sv:{TRANSCRIPT_SCHEMA_VERSION}",
            ),
        )
        conn.execute(
            "INSERT INTO transcripts "
            "(id, transcript, refseq, gene_id, symbol, hgnc_id, chrom, strand, "
            "tx_start, tx_end, cds_start, cds_end, mane_status, transcript_set, biotype, "
            "codon_table, protein, flags, sec_positions) "
            "VALUES (1, 'ENST00000360608.5', 'NM_000106.6', 'ENSG00000100197', ?, "
            "'HGNC:2625', ?, -1, ?, ?, ?, ?, 'MANE_Select', 'MANE v1.5', 'protein_coding', "
            "1, 'ENSP00000353820.1', '', '')",
            (symbol, chrom, start, end, start, end),
        )
        conn.execute(
            "INSERT INTO exons (transcript_id, number, start, end) VALUES (1, 1, ?, ?)",
            (start, end),
        )
        conn.commit()
    with contextlib.closing(sqlite3.connect(win_db)) as conn:
        conn.executescript(TRANSCRIPT_WINDOWS_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                "transcript_windows_grch38",
                "https://example.org/tx",
                "2026-01-01",
                "2026-01-01T00:00:00Z",
                0,
                f"sv:{TRANSCRIPT_SCHEMA_VERSION}",
            ),
        )
        conn.commit()
    return TranscriptCache(tx_db, win_db)


# ---------------------------------------------------------------------------
# 1. Hemizygous spanning deletions (ADR-0076 section 1)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("del_gt", "gt", "expected_pair", "expected_phase"),
    [
        ("0|1", "1|2", ("G", "-"), "in_cis"),
        ("1|0", "2|1", ("-", "G"), "in_trans"),
    ],
    ids=["alt_on_hap0_cis", "alt_on_hap1_trans"],
)
def test_spanning_deletion_phasing_and_same_gene_het_pairing(
    tmp_path: Path, del_gt: str, gt: str, expected_pair: tuple[str, str], expected_phase: str
) -> None:
    """1|2 vs 2|1 keeps haplotype slot order and resolves cis/trans against an independent het."""
    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_clinvar(
        cache,
        [
            (
                "rs9001001",
                "17",
                43057100,
                "C",
                "T",
                "Pathogenic",
                "Hereditary cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "10001",
                "Pathogenic",
            ),
            (
                "rs9001002",
                "17",
                43057002,
                "A",
                "G",
                "Pathogenic",
                "Hereditary cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "10002",
                "Pathogenic",
            ),
        ],
    )
    vcf = tmp_path / "phased_span.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"17\t43057000\t.\tATA\tA\t50\tPASS\t.\tGT:PS\t{del_gt}:43057000\n"
        f"17\t43057002\trs9001002\tA\tG,*\t50\tPASS\t.\tGT:PS\t{gt}:43057000\n"
        "17\t43057100\trs9001001\tC\tT\t50\tPASS\t.\tGT:PS\t1|0:43057000\n",
        encoding="utf-8",
    )
    parser = VcfParser()
    variants = list(parser.parse(vcf))
    span_v = next(v for v in variants if v.rsid == "rs9001002")
    assert span_v.star_half is True
    assert (span_v.allele1, span_v.allele2) == expected_pair
    assert span_v.phased is True
    assert span_v.phase_set == 43057000
    assert parser.quality_stats.spanning_deletion_calls == 1
    assert parser.quality_stats.half_calls == 0

    with ClinVarAnnotator(cache, builds=("GRCh38",)) as cv:
        res = run_analysis(vcf, VcfParser(), [cv], build_override="GRCh38")
    span_ann = next(a for a in res.annotations if a.rsid == "rs9001002")
    assert span_ann.zygosity_code == HEMIZYGOUS_DELETION
    assert span_ann.zygosity == "Hemizygous (over deletion)"
    assert span_ann.genotype_match == "G/del"
    assert span_ann.phased is True
    assert span_ann.phase_set == 43057000
    pub = annotation_to_public_dict(span_ann)
    assert "star_half" not in pub
    assert "info_typed" not in pub
    json_out = tmp_path / "span.json"
    render_json(res, output_path=json_out)
    json_doc = json.loads(json_out.read_text(encoding="utf-8"))
    json_span = next(a for a in json_doc["annotations"] if a["rsid"] == "rs9001002")
    assert json_span["zygosity"] == HEMIZYGOUS_DELETION
    assert json_span["genotype_match"] == "G/del"

    groups = compute_same_gene_het_groups(res.annotations)
    assert len(groups) == 1
    assert groups[0].gene == "BRCA1"
    assert groups[0].phase_status == expected_phase


@pytest.mark.parametrize(
    ("af", "expected_status"),
    [
        (0.0, "suspicious"),
        (0.05, "plausible"),
    ],
    ids=["zero_af_suspicious", "common_af_plausible"],
)
def test_spanning_deletion_plausibility_uses_copies_one(af: float, expected_status: str) -> None:
    """Hemizygous deletion evaluates plausibility at copies=1, never skipped as half_call."""
    ann = Annotation(
        source="clinvar",
        rsid="rs9001002",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="Pathogenic",
        attribution="ClinVar",
        genotype_match="G/del",
        alt="G",
        locus_ref="A",
        carried_alleles=("G", "-"),
        locus=("17", 43057002),
        allele_frequency=af,
        star_half=True,
    )
    _flag_plausibility(
        [ann], [(ann, ("17", 43057002, "A", "G"))], DEFAULT_THRESHOLDS, gnomad_ran=True
    )
    assert ann.plausibility == expected_status
    assert ann.plausibility_reason != "half_call"


def test_spanning_deletion_plink_export_and_indel_skip(tmp_path: Path) -> None:
    """SNV spanning deletions write missing 0b01 and increment hemizygous_deletions."""
    snv_span = Variant(
        rsid="rs9002001",
        chromosome="1",
        position=1000,
        allele1="G",
        allele2="-",
        ref="A",
        ref_from_input=True,
        star_half=True,
    )
    indel_span = Variant(
        rsid="rs9002002",
        chromosome="1",
        position=2000,
        allele1="GA",
        allele2="-",
        ref="G",
        ref_from_input=True,
        star_half=True,
    )
    prefix = tmp_path / "out"
    counts = export_plink(iter([snv_span, indel_span]), prefix, "GRCh38")
    assert counts.written == 1
    assert counts.hemizygous_deletions == 1
    assert counts.indels == 1
    bim = (tmp_path / "out.bim").read_text(encoding="utf-8").strip().splitlines()
    assert len(bim) == 1
    assert bim[0].split("\t") == ["1", "rs9002001", "0", "1000", "A", "G"]
    bed = (tmp_path / "out.bed").read_bytes()
    assert bed == bytes([0x6C, 0x1B, 0x01, _BED_MISSING])


@pytest.mark.parametrize(
    ("record_id", "pos", "expect_warning"),
    [
        ("rs1065852", 42130692, True),  # Direct ClinPGx rsID hit
        (".", 42126500, True),  # rsID-less spanning deletion inside MANE CYP2D6 transcript
        (".", 100000, False),  # Outside ClinPGx rsIDs and curated genes
    ],
    ids=["rsid_match", "mane_gene_overlap", "outside_clinpgx"],
)
def test_clinpgx_spanning_deletion_unassessed_warning(
    tmp_path: Path, record_id: str, pos: int, expect_warning: bool
) -> None:
    """Abstained G/del emits clinpgx_spanning_deletion_unassessed on rsID or gene overlap."""
    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_pharmgkb(
        cache,
        [
            (
                "rs1065852",
                "AA",
                "CYP2D6",
                "codeine",
                "Metabolism",
                "Metabolism/PK",
                "Decreased CYP2D6 metabolism",
                "1A",
                25.0,
                "1001",
                "",
                "decreased",
                0,
            ),
        ],
    )
    tx_cache = _seed_transcripts(cache, chrom="22", start=42126000, end=42131000, symbol="CYP2D6")

    class _TxProvider:
        name = "transcripts"

        def __enter__(self) -> _TxProvider:
            return self

        def __exit__(self, *_exc: object) -> None:
            return None

        def open(self, build: str) -> TranscriptCache | None:
            return tx_cache if build == "GRCh38" else None

        def dropped(self, _build: str) -> int:
            return 0

    vcf = tmp_path / "cyp2d6_span.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=50818468>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"22\t{pos}\t{record_id}\tG\tA,*\t50\tPASS\t.\tGT\t1/2\n",
        encoding="utf-8",
    )
    pgx = PharmGKBAnnotator(cache)
    with pgx:
        res = run_analysis(
            vcf,
            VcfParser(),
            [pgx],
            build_override="GRCh38",
            transcripts=_TxProvider(),  # type: ignore[arg-type]
        )
    codes = [w.code for w in res.report_warnings]
    assert ("clinpgx_spanning_deletion_unassessed" in codes) is expect_warning
    assert [a for a in res.annotations if a.source == "pharmgkb"] == []


# ---------------------------------------------------------------------------
# 2. ClinVar 1-star single-submitter common-allele badge (ADR-0076 section 2)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("review_status", "faf95", "capped", "expected"),
    [
        ("criteria provided, single submitter", 0.08, False, True),
        ("criteria provided, single submitter", 0.05, False, True),
        ("criteria provided, single submitter", 0.049, False, False),
        ("criteria provided, single submitter", None, False, False),
        ("criteria provided, multiple submitters, no conflicts", 0.12, False, False),
        ("no assertion criteria provided", 0.12, False, False),
        ("criteria provided, single submitter", 0.12, True, False),
    ],
    ids=[
        "1star_common_flagged",
        "1star_exact_boundary_flagged",
        "1star_below_threshold",
        "1star_missing_faf95",
        "2star_not_flagged",
        "0star_not_flagged",
        "aggregate_capped_not_flagged",
    ],
)
def test_single_submitter_common_allele_flag_and_rendering(
    tmp_path: Path, review_status: str, faf95: float | None, capped: bool, expected: bool
) -> None:
    """1-star single-submitter common P/LP keeps magnitude and sets calibration badge."""
    ann = Annotation(
        source="clinvar",
        rsid="rs1800562",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="ClinVar: Hemochromatosis",
        attribution="ClinVar",
        genotype_match="GA",
        gene="HFE",
        review_status=review_status,
        aggregate_review_status=review_status,
        alt="A",
        locus_ref="G",
        carried_alleles=("G", "A"),
        locus=("6", 26092913),
        gnomad_faf95=faf95,
        aggregate_capped=capped,
    )
    _flag_single_submitter_common_allele([ann], "GRCh38", None, None, None)
    assert ann.single_submitter_common_allele is expected
    assert ann.magnitude == 9.0  # Magnitude is never lowered on >= 1-star claims.

    if expected:
        p = tmp_path / "sample.vcf"
        p.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
        res = AnalysisResult(
            file_path=p,
            parser_name="vcf",
            parser_display_name="VCF",
            build="GRCh38",
            total_variants=1,
            skipped_count=0,
            annotations=[ann],
            annotators_used=[("clinvar", "2026-01-01")],
            sample_id="S1",
        )
        html_out = tmp_path / "common_1star.html"
        render_html(res, output_path=html_out)
        html_text = html_out.read_text(encoding="utf-8")
        assert "cue-common" in html_text
        assert "1-star single submitter" in html_text
        assert "Calibration" in html_text

        buf = io.StringIO()
        render_terminal(res, Console(file=buf, width=200, no_color=True))
        assert "1-star single submitter" in buf.getvalue()


# ---------------------------------------------------------------------------
# 3. Per-finding imputed rare-call cue (ADR-0076 section 3)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("method", ["low-pass-wgs-imputed", "array-imputed", "vcf-imputed"])
def test_imputed_rare_call_fires_across_all_imputed_methods(method: str) -> None:
    """All imputed input methods flag point outbred AF < 1%, honoring popmax."""
    rare = Annotation(
        source="clinvar",
        rsid="rs1",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="",
        attribution="ClinVar",
        genotype_match="AG",
        alt="G",
        locus_ref="A",
        carried_alleles=("A", "G"),
        locus=("1", 1000),
        allele_frequency=0.002,
    )
    popmax_common = Annotation(
        source="clinvar",
        rsid="rs2",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="",
        attribution="ClinVar",
        genotype_match="AG",
        alt="G",
        locus_ref="A",
        carried_alleles=("A", "G"),
        locus=("1", 2000),
        allele_frequency=0.005,
    )
    _flag_imputed_rare_calls(
        [rare, popmax_common],
        [(rare, ("1", 1000, "A", "G")), (popmax_common, ("1", 2000, "A", "G"))],
        input_method=method,
        gnomad_ran=True,
        rarity_afs={id(rare): 0.004, id(popmax_common): 0.02},
    )
    assert rare.imputed_rare_call is True
    assert popmax_common.imputed_rare_call is False


@pytest.mark.parametrize(
    ("chrom", "consequence", "hom_ref", "info_typed", "expected"),
    [
        ("X", {"mane": "select", "terms": ["missense_variant"]}, False, False, True),
        ("Y", {"mane": "plus_clinical", "terms": ["splice_donor_variant"]}, False, False, True),
        (
            "1",
            {
                "mane": "none",
                "terms": ["intron_variant"],
                "other_entries": [{"mane": "select", "terms": ["synonymous_variant"]}],
            },
            False,
            False,
            True,
        ),
        ("MT", {"mane": "select", "terms": ["missense_variant"]}, False, False, False),
        ("1", {"mane": "select", "terms": ["intron_variant"]}, False, False, False),
        ("1", {"mane": "none", "terms": ["missense_variant"]}, False, False, False),
        ("1", None, False, False, False),
        ("1", {"mane": "select", "terms": ["missense_variant"]}, True, False, False),
        ("1", {"mane": "select", "terms": ["missense_variant"]}, False, True, False),
    ],
    ids=[
        "chrX_mane_select_missense",
        "chrY_mane_plus_clinical_splice",
        "other_entries_mane_coding",
        "MT_abstains",
        "non_coding_intron_abstains",
        "non_mane_abstains",
        "no_transcripts_abstains",
        "hom_ref_exempt",
        "info_typed_exempt",
    ],
)
def test_imputed_rare_call_no_frequency_structural_rules(
    chrom: str,
    consequence: dict | None,
    hom_ref: bool,
    info_typed: bool,
    expected: bool,
) -> None:
    """NO_FREQUENCY coding MANE rule covers chrX/Y and other_entries; abstains on MT/non-coding."""
    ann = Annotation(
        source="gwas" if hom_ref else "clinvar",
        rsid="rs999",
        significance="gwas_association" if hom_ref else "clinvar_pathogenic",
        category="trait" if hom_ref else "clinical",
        magnitude=9.0,
        description="",
        attribution="GWAS Catalog" if hom_ref else "ClinVar",
        genotype_match="AA" if hom_ref else "AG",
        alt="A" if hom_ref else "G",
        locus_ref="A",
        carried_alleles=("A", "A") if hom_ref else ("A", "G"),
        locus=(chrom, 1000),
        allele_frequency=None,
        consequence=consequence,
        info_typed=info_typed,
    )
    _flag_imputed_rare_calls(
        [ann],
        [(ann, (chrom, 1000, "A", "A" if hom_ref else "G"))],
        input_method="vcf-imputed",
        gnomad_ran=True,
        rarity_afs={},
    )
    assert ann.imputed_rare_call is expected


@pytest.mark.parametrize(
    ("info_field", "expected_typed"),
    [
        ("AF=0.001;TYPED", True),
        ("TYPED_ONLY;R2=0.99", True),
        ("IMPUTED;R2=0.95", False),
        ("UNTYPED=1", False),
    ],
    ids=["TYPED", "TYPED_ONLY", "IMPUTED", "substring_not_matched"],
)
def test_vcf_info_typed_exemption_end_to_end(
    tmp_path: Path, info_field: str, expected_typed: bool
) -> None:
    """INFO/TYPED and INFO/TYPED_ONLY exempt directly genotyped scaffold calls in imputed VCFs."""
    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_clinvar(
        cache,
        [
            (
                "rs9003001",
                "17",
                43057062,
                "A",
                "G",
                "Pathogenic",
                "Hereditary cancer",
                "BRCA1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "20001",
                "Pathogenic",
            ),
        ],
    )
    _seed_gnomad(cache, [("17", 43057062, "A", "G", "rs9003001", 0.0001, 0.0002, 0.00005)])
    vcf = tmp_path / "imputed.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=IMPUTED,Number=0,Type=Flag,Description="Imputed">\n'
        '##INFO=<ID=TYPED,Number=0,Type=Flag,Description="Directly genotyped">\n'
        '##INFO=<ID=TYPED_ONLY,Number=0,Type=Flag,Description="Directly genotyped only">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"17\t43057062\trs9003001\tA\tG\t50\tPASS\t{info_field}\tGT:DS\t0/1:1.0\n",
        encoding="utf-8",
    )
    with ClinVarAnnotator(cache, builds=("GRCh38",)) as cv, GnomadAnnotator(cache) as gn:
        res = run_analysis(vcf, VcfParser(), [cv], build_override="GRCh38", gnomad=gn)
    assert res.input_method == "vcf-imputed"
    assert len(res.annotations) == 1
    ann = res.annotations[0]
    assert ann.imputed_rare_call is (not expected_typed)

    json_out = tmp_path / "imputed.json"
    render_json(res, output_path=json_out)
    doc = json.loads(json_out.read_text(encoding="utf-8"))
    assert doc["annotations"][0]["imputed_rare_call"] is (not expected_typed)

    if not expected_typed:
        html_out = tmp_path / "imputed.html"
        render_html(res, output_path=html_out)
        html_text = html_out.read_text(encoding="utf-8")
        assert "cue-imputed" in html_text
        assert "Imputed rare call" in html_text
        buf = io.StringIO()
        render_terminal(res, Console(file=buf, width=200, no_color=True))
        assert "(imputed rare)" in buf.getvalue()


# ---------------------------------------------------------------------------
# 4. CPIC copy-number exclusion & boolean validation (ADR-0076 section 4)
# ---------------------------------------------------------------------------


def test_cpic_boolean_validation_and_copy_number_exclusion(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Boolean columns validate cleanly; *1x2 and structural variations never poison *1."""
    # 1. Direct _check_whole_table boolean checks
    good_defs = [
        {
            "id": 1,
            "genesymbol": "CYP2D6",
            "name": "*1",
            "matchesreferencesequence": True,
            "structuralvariation": False,
        }
    ]
    _check_whole_table("https://api.cpicpgx.org/v1/allele_definition", good_defs, "0-0/1")

    with pytest.raises(CpicIncompleteError, match="not a bool"):
        _check_whole_table(
            "https://api.cpicpgx.org/v1/allele_definition",
            [{**good_defs[0], "matchesreferencesequence": 1}],
            "0-0/1",
        )
    with pytest.raises(CpicIncompleteError, match="not a int"):
        _check_whole_table(
            "https://api.cpicpgx.org/v1/allele_definition",
            [{**good_defs[0], "id": True}],
            "0-0/1",
        )

    # 2. End-to-end join: CYP2D6 *1 vs *1x2, *10 multi-SNP backbone, SV allele, and NAT2 *1
    tables = {
        "sequence_location": [
            {"id": 1, "dbsnpid": "rs1065852"},
            {"id": 2, "dbsnpid": "rs16947"},
            {"id": 3, "dbsnpid": "rs1801280"},
        ],
        "allele_definition": [
            {
                "id": 10,
                "genesymbol": "CYP2D6",
                "name": "*1",
                "matchesreferencesequence": True,
                "structuralvariation": False,
            },
            {
                "id": 11,
                "genesymbol": "CYP2D6",
                "name": "*10",
                "matchesreferencesequence": False,
                "structuralvariation": False,
            },
            {
                "id": 12,
                "genesymbol": "CYP2D6",
                "name": "*5",
                "matchesreferencesequence": False,
                "structuralvariation": True,
            },
            {
                "id": 20,
                "genesymbol": "NAT2",
                "name": "*1",
                "matchesreferencesequence": True,
                "structuralvariation": False,
            },
        ],
        "allele": [
            {
                "id": 100,
                "genesymbol": "CYP2D6",
                "name": "*1",
                "definitionid": 10,
                "clinicalfunctionalstatus": "Normal function",
            },
            {
                "id": 101,
                "genesymbol": "CYP2D6",
                "name": "*1x2",
                "definitionid": 10,
                "clinicalfunctionalstatus": "Increased function",
            },
            {
                "id": 102,
                "genesymbol": "CYP2D6",
                "name": "*10",
                "definitionid": 11,
                "clinicalfunctionalstatus": "Decreased function",
            },
            {
                "id": 103,
                "genesymbol": "CYP2D6",
                "name": "*5",
                "definitionid": 12,
                "clinicalfunctionalstatus": "No function",
            },
            {
                "id": 200,
                "genesymbol": "NAT2",
                "name": "*1",
                "definitionid": 20,
                "clinicalfunctionalstatus": "Increased function",
            },
        ],
        "allele_location_value": [
            # CYP2D6 *1 reference bases
            {"alleledefinitionid": 10, "locationid": 1, "variantallele": "G"},
            {"alleledefinitionid": 10, "locationid": 2, "variantallele": "C"},
            # CYP2D6 *10 carries variant A at rs1065852 and reference C at rs16947
            {"alleledefinitionid": 11, "locationid": 1, "variantallele": "A"},
            {"alleledefinitionid": 11, "locationid": 2, "variantallele": "C"},
            # CYP2D6 *5 structural variation (must be excluded)
            {"alleledefinitionid": 12, "locationid": 1, "variantallele": "T"},
            # NAT2 *1 genuine reference Increased function (must be preserved)
            {"alleledefinitionid": 20, "locationid": 3, "variantallele": "T"},
        ],
    }

    def fake_get_json(url: str, timeout: float = 60) -> list[dict]:
        endpoint = url.split("?", 1)[0].rsplit("/", 1)[-1]
        rows = tables[endpoint]
        _check_whole_table(url, rows, f"0-{len(rows) - 1}/{len(rows)}")
        return rows

    monkeypatch.setattr(cpic_loader, "_http_get_json", fake_get_json)
    lookup = fetch_cpic_allele_functions("https://fixture.invalid/v1")

    assert lookup[("rs1065852", "G")] == FUNCTION_CLASS_NORMAL
    assert lookup[("rs1065852", "A")] == FUNCTION_CLASS_DECREASED
    assert lookup[("rs16947", "C")] == FUNCTION_CLASS_NORMAL
    assert ("rs1065852", "T") not in lookup
    assert lookup[("rs1801280", "T")] == FUNCTION_CLASS_INCREASED


# ---------------------------------------------------------------------------
# 5. Single-SNP PGx notice, unplaced contigs, and VCF GWAS INFO header
# ---------------------------------------------------------------------------


def test_single_snp_pgx_notice_across_html_print_and_terminal(tmp_path: Path) -> None:
    """Two-line single-SNP PGx notice renders across HTML, print summary, and terminal."""
    p = tmp_path / "pgx.vcf"
    p.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
    pgx_ann = Annotation(
        source="pharmgkb",
        rsid="rs4244285",
        significance="pharmgkb_loe_1a",
        category="pharma",
        magnitude=6.5,
        description="Reduced clopidogrel activation",
        attribution="ClinPGx",
        genotype_match="GA",
        gene="CYP2C19",
        alt="A",
        locus_ref="G",
        carried_alleles=("G", "A"),
        locus=("10", 94781859),
    )
    res = AnalysisResult(
        file_path=p,
        parser_name="vcf",
        parser_display_name="VCF",
        build="GRCh38",
        total_variants=1,
        skipped_count=0,
        annotations=[pgx_ann],
        annotators_used=[("pharmgkb", "2026-01-01")],
        sample_id="S1",
    )
    line1, line2 = SINGLE_SNP_PGX_NOTICE.splitlines()

    html_out = tmp_path / "pgx.html"
    render_html(res, output_path=html_out)
    html_text = html_out.read_text(encoding="utf-8")
    # Appears once in the screen legend (hidden in print) and once in the
    # print-frame scope banner (visible on screen and inside @media print).
    assert html_text.count(line1) == 2
    assert line1 in html_text[html_text.index('<tbody class="print-page-frame-body">') :]
    assert line2 in html_text

    buf = io.StringIO()
    render_terminal(res, Console(file=buf, width=200, no_color=True))
    term_text = buf.getvalue()
    assert line1 in term_text
    assert line2 in term_text


def test_unplaced_contig_counts_across_json_html_and_cli(tmp_path: Path) -> None:
    """Unplaced/unknown contig calls are counted in JSON input and noted in HTML and console."""
    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_clinvar(
        cache,
        [
            (
                "rs9009001",
                "1",
                9999,
                "A",
                "G",
                "Pathogenic",
                "Test condition",
                "TEST1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "90001",
                "Pathogenic",
            )
        ],
    )
    vcf = tmp_path / "unplaced.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        "##contig=<ID=chrUn_KI270742v1,length=186739>\n"
        "##contig=<ID=GL000220.1,length=161802>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t1000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
        "chrUn_KI270742v1\t200\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n"
        "GL000220.1\t300\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_json = tmp_path / "out.json"
    out_html = tmp_path / "out.html"
    cli = CliRunner(env={"COLUMNS": "200"}).invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--data-dir",
            str(cache),
            "--build",
            "grch38",
            "--no-update",
            "--output",
            str(out_json),
        ],
    )
    assert cli.exit_code == 0, cli.output
    cli_html = CliRunner(env={"COLUMNS": "200"}).invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--data-dir",
            str(cache),
            "--build",
            "grch38",
            "--no-update",
            "--output",
            str(out_html),
        ],
    )
    assert cli_html.exit_code == 0, cli_html.output
    doc = json.loads(out_json.read_text(encoding="utf-8"))
    assert doc["input"]["unplaced_contig_calls"] == 2
    expected_note = unplaced_contig_line(2)
    assert expected_note in cli.output
    assert expected_note in out_html.read_text(encoding="utf-8")
    assert unplaced_contig_line(0) == ""


def test_annotated_vcf_gwas_info_header_describes_source(tmp_path: Path) -> None:
    """ALLELIX_GWAS INFO header documents the actual third pipe field (source, not study)."""
    src_vcf = tmp_path / "in.vcf"
    src_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t1000\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    gwas_ann = Annotation(
        source="gwas",
        rsid="rs1",
        significance="gwas_association",
        category="trait",
        magnitude=3.5,
        description="GWAS: Height",
        attribution="GWAS Catalog",
        genotype_match="AG",
        alt="G",
        locus_ref="A",
        carried_alleles=("A", "G"),
        locus=("1", 1000),
        p_value=1e-12,
        record_index=0,
    )
    out_vcf = tmp_path / "annotated.vcf"
    render_vcf(
        input_path=src_vcf,
        output_path=out_vcf,
        build="GRCh38",
        annotators_used=[("gwas", "2026-01-01")],
        annotations_by_key={("1", 1000, "A", "G"): [gwas_ann]},
    )
    header = out_vcf.read_text(encoding="utf-8")
    assert "GWAS Catalog trait | p_value | source" in header
    assert "GWAS Catalog trait | p_value | study" not in header


def test_calibration_helpers_fallback_and_hook_paths(tmp_path: Path) -> None:
    """Cover _clinvar_allele_keys fallback, gwas_genome_afs hook, and ClinPGx gene fallback."""
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases._versions import RSID_IDENTITY_SCHEMA_VERSION
    from allelix.databases.rsid_identity_loader import RSID_IDENTITY_SCHEMA
    from allelix.reports._pipeline import _clinpgx_spanning_deletion_warning

    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_clinvar(
        cache,
        [
            (
                "rs1800562",
                "6",
                26093141,
                "G",
                "A",
                "Pathogenic",
                "Hemochromatosis",
                "HFE",
                "criteria provided, single submitter",
                "criteria provided, single submitter",
                "1001",
                "Pathogenic",
            )
        ],
        build="GRCh37",
    )
    _seed_clinvar(
        cache,
        [
            (
                "rs1800562",
                "6",
                26092913,
                "G",
                "A",
                "Pathogenic",
                "Hemochromatosis",
                "HFE",
                "criteria provided, single submitter",
                "criteria provided, single submitter",
                "1001",
                "Pathogenic",
            )
        ],
        build="GRCh38",
    )
    _seed_gnomad(cache, [("6", 26092913, "G", "A", "rs1800562", 0.08, 0.09, 0.07)])
    with contextlib.closing(sqlite3.connect(cache / "rsid_identity.sqlite")) as conn:
        conn.executescript(RSID_IDENTITY_SCHEMA)
        conn.execute(
            "INSERT INTO rsid_identity (rsid, chrom, pos37, ref37, alt37, "
            "pos38, ref38, alt38, palindromic) "
            "VALUES ('rs1800562', '6', 26093141, 'G', 'A', 26092913, 'G', 'A', 0)"
        )
        conn.execute(
            "INSERT INTO database_versions (name, source_url, version, downloaded_at, "
            "record_count, local_version_tag) "
            "VALUES ('rsid_identity', 'https://example.invalid', '2026', '2026-01-01', 1, ?)",
            (f"sv:{RSID_IDENTITY_SCHEMA_VERSION}",),
        )
        conn.commit()

    ann = Annotation(
        source="clinvar",
        rsid="rs1800562",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="ClinVar: Hemochromatosis",
        attribution="ClinVar",
        genotype_match="GA",
        gene="HFE",
        review_status="criteria provided, single submitter",
        aggregate_review_status="criteria provided, single submitter",
        alt="A",
        locus_ref="G",
        carried_alleles=("G", "A"),
        locus=("6", 26092913),
        gnomad_faf95=None,
    )
    with (
        ClinVarAnnotator(cache, builds=("GRCh37", "GRCh38")) as cv,
        RsidIdentityAnnotator(cache) as identity,
        GnomadAnnotator(cache) as gn,
    ):
        _flag_single_submitter_common_allele([ann], "GRCh38", cv, identity, gn)
    assert ann.single_submitter_common_allele is True

    # gwas_genome_afs hook (< 0.01 flags, >= 0.01 clears) + non-dict other_entries ignored.
    a_rare = Annotation(
        source="gwas",
        rsid="rs10",
        significance="gwas_association",
        category="trait",
        magnitude=3.0,
        description="",
        attribution="GWAS Catalog",
        genotype_match="AG",
        alt="G",
        locus_ref="A",
        carried_alleles=("A", "G"),
        locus=("1", 100),
    )
    a_common = Annotation(
        source="gwas",
        rsid="rs11",
        significance="gwas_association",
        category="trait",
        magnitude=3.0,
        description="",
        attribution="GWAS Catalog",
        genotype_match="AG",
        alt="G",
        locus_ref="A",
        carried_alleles=("A", "G"),
        locus=("1", 200),
    )
    a_nondict = Annotation(
        source="clinvar",
        rsid="rs12",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="",
        attribution="ClinVar",
        genotype_match="AG",
        alt="G",
        locus_ref="A",
        carried_alleles=("A", "G"),
        locus=("1", 300),
        consequence={"mane": "none", "terms": [], "other_entries": ["not-a-dict"]},
    )
    _flag_imputed_rare_calls(
        [a_rare, a_common, a_nondict],
        [
            (a_rare, ("1", 100, "A", "G")),
            (a_common, ("1", 200, "A", "G")),
            (a_nondict, ("1", 300, "A", "G")),
        ],
        input_method="array-imputed",
        gnomad_ran=True,
        rarity_afs={},
        gwas_genome_afs={id(a_rare): 0.004, id(a_common): 0.08, id(a_nondict): None},
    )
    assert a_rare.imputed_rare_call is True
    assert a_common.imputed_rare_call is False
    assert a_nondict.imputed_rare_call is False

    # _clinpgx_spanning_deletion_warning matches via annotation gene tokens and deduplicates sites.
    _seed_pharmgkb(
        cache,
        [
            (
                "rs1065852",
                "AA",
                "CYP2D6",
                "codeine",
                "Metabolism",
                "Metabolism/PK",
                "Reduced CYP2D6 activity",
                "1A",
                10.0,
                "PA1",
                "Decreased function",
                "decreased",
                0,
            )
        ],
    )
    v1 = Variant("chr22:42128945", "22", 42128945, "A", "-", ref="G")
    v1.record_index = 7
    v1_dup = Variant("chr22:42128945", "22", 42128945, "A", "-", ref="G")
    v1_dup.record_index = 7
    blank_gene = Annotation(
        source="clinvar",
        rsid="rs1",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="",
        attribution="ClinVar",
        genotype_match="A/del",
        gene="",
    )
    punct_gene = Annotation(
        source="clinvar",
        rsid="rs2",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="",
        attribution="ClinVar",
        genotype_match="A/del",
        gene="---",
    )
    cyp_ann = Annotation(
        source="clinvar",
        rsid="rs3",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="",
        attribution="ClinVar",
        genotype_match="A/del",
        gene="CYP2D6",
        record_index=7,
        locus=("22", 42128945),
    )
    with PharmGKBAnnotator(cache) as pgx:
        warn = _clinpgx_spanning_deletion_warning(
            [v1, v1_dup], [blank_gene, punct_gene, cyp_ann], pgx, None, "GRCh38"
        )
    assert warn is not None and warn.code == "clinpgx_spanning_deletion_unassessed"


def test_plink_multiallelic_gnomad_spanning_deletion_writes_verified_alt(tmp_path: Path) -> None:
    """For REF=A, ALT=G,*, GT=1/2 with gnomAD (A>C, A>G), PLINK writes BIM A G + missing BED."""
    from allelix.exporters.plink import resolve_ref_alt_via_gnomad_records

    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_gnomad(
        cache,
        [
            ("1", 5000, "A", "C", "rs999001", 0.1, 0.1, 0.08),
            ("1", 5000, "A", "G", "rs999001", 0.02, 0.03, 0.01),
            ("1", 6000, "C", "T", "rs999002", 0.05, 0.05, 0.04),
        ],
    )
    vcf = tmp_path / "span_multi.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t5000\trs999001\tA\tG,*\t50\tPASS\t.\tGT\t1/2\n",
        encoding="utf-8",
    )
    variants = list(VcfParser().parse(vcf))
    assert len(variants) == 1 and variants[0].star_half is True
    record_alleles = resolve_ref_alt_via_gnomad_records(variants, cache)
    assert record_alleles is not None
    assert list(record_alleles.values()) == [("A", "G")]

    prefix = tmp_path / "out_plink"
    counts = export_plink(variants, prefix, "GRCh38", record_alleles=record_alleles)
    assert counts.written == 1
    assert counts.hemizygous_deletions == 1
    bim_fields = prefix.with_suffix(".bim").read_text(encoding="utf-8").strip().split("\t")
    assert bim_fields[4:] == ["A", "G"]
    bed_bytes = prefix.with_suffix(".bed").read_bytes()
    assert bed_bytes[3] == _BED_MISSING

    from allelix.exporters.plink import _plink_site_alleles

    no_ref_star = Variant("rs1", "1", 10, "G", "-", ref=None, ref_from_input=True, star_half=True)
    assert _plink_site_alleles(no_ref_star) == ("G", "G")


def test_cpic_null_or_empty_definition_name_never_contaminates_reference_base(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Unnamed CPIC definitions cannot bypass allele.name != definition.name copy-number filter."""
    tables = {
        "sequence_location": [
            {"id": 1, "dbsnpid": "rs1065852"},
            {"id": 2, "dbsnpid": "rs1801280"},
        ],
        "allele_definition": [
            {
                "id": 10,
                "genesymbol": "CYP2D6",
                "name": None,
                "matchesreferencesequence": True,
                "structuralvariation": False,
            },
            {
                "id": 20,
                "genesymbol": "NAT2",
                "name": "*1",
                "matchesreferencesequence": True,
                "structuralvariation": False,
            },
        ],
        "allele": [
            {
                "id": 100,
                "genesymbol": "CYP2D6",
                "name": "*1",
                "definitionid": 10,
                "clinicalfunctionalstatus": "Normal function",
            },
            {
                "id": 101,
                "genesymbol": "CYP2D6",
                "name": "*1x2",
                "definitionid": 10,
                "clinicalfunctionalstatus": "Increased function",
            },
            {
                "id": 200,
                "genesymbol": "NAT2",
                "name": "*1",
                "definitionid": 20,
                "clinicalfunctionalstatus": "Increased function",
            },
        ],
        "allele_location_value": [
            {"alleledefinitionid": 10, "locationid": 1, "variantallele": "G"},
            {"alleledefinitionid": 20, "locationid": 2, "variantallele": "T"},
        ],
    }

    def fake_get_json(url: str, timeout: float = 60) -> list[dict]:
        endpoint = url.split("?", 1)[0].rsplit("/", 1)[-1]
        rows = tables[endpoint]
        _check_whole_table(url, rows, f"0-{len(rows) - 1}/{len(rows)}")
        return rows

    monkeypatch.setattr(cpic_loader, "_http_get_json", fake_get_json)
    lookup = fetch_cpic_allele_functions("https://fixture.invalid/v1")
    assert ("rs1065852", "G") not in lookup
    assert lookup[("rs1801280", "T")] == FUNCTION_CLASS_INCREASED


def test_unplaced_contig_rsid_reaches_annotators_without_false_identity_conflict(
    tmp_path: Path,
) -> None:
    """GL000220.1:70 rs1 A>G is never dropped by identity_locus_conflict; canonical checks stay."""
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db

    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_clinvar(
        cache,
        [
            (
                "rs9100001",
                "1",
                105,
                "A",
                "G",
                "Pathogenic",
                "Test condition",
                "TEST1",
                "reviewed by expert panel",
                "reviewed by expert panel",
                "70001",
                "Pathogenic",
            )
        ],
    )
    _seed_pharmgkb(
        cache,
        [
            (
                "rs9100001",
                "AG",
                "CYP2C19",
                "clopidogrel",
                "Efficacy",
                "Efficacy",
                "Reduced activation",
                "1A",
                10.0,
                "PA99",
                "Decreased function",
                "decreased",
                0,
            )
        ],
    )
    rows = build_identity_rows(
        {"rs9100001": [("rs9100001", "1", 105, "A", ("G",))]},
        {"rs9100001": [("rs9100001", "1", 105, "A", ("G",))]},
    )
    write_identity_db(
        rows,
        cache / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )

    vcf = tmp_path / "unplaced_rsid.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        "##contig=<ID=2,length=242193529>\n"
        "##contig=<ID=GL000220.1,length=161802>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "GL000220.1\t70\trs9100001\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
        "2\t70\trs9100001\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    with (
        ClinVarAnnotator(cache, builds=("GRCh38",)) as cv,
        PharmGKBAnnotator(cache) as pgx,
        RsidIdentityAnnotator(cache) as identity,
    ):
        res = run_analysis(
            vcf,
            VcfParser(),
            [cv, pgx],
            build_override="GRCh38",
            identity=identity,
            collect_vcf_write_inputs=True,
        )
    assert res.unplaced_contig_calls == 1
    # Only the canonical chr2 misplaced call triggers identity_locus_conflict (not GL000220.1).
    id_warns = [w for w in res.report_warnings if w.code == "identity_locus_conflict"]
    assert len(id_warns) == 1 and id_warns[0].count == 1
    # rsID-keyed annotators (ClinPGx) match without a canonical locus; ClinVar is locus-keyed.
    assert {a.source for a in res.annotations} == {"pharmgkb"}
    for ann in res.annotations:
        assert ann.locus == ("GL000220.1", 70)
    # Raw contig is preserved in JSON and --vcf-out round-trip.
    json_out = tmp_path / "unplaced.json"
    render_json(res, output_path=json_out)
    doc = json.loads(json_out.read_text(encoding="utf-8"))
    assert all(a["chromosome"] == "GL000220.1" and a["position"] == 70 for a in doc["annotations"])
    assert res.vcf_write_inputs is not None
    vcf_out = tmp_path / "unplaced_out.vcf"
    render_vcf(
        input_path=vcf,
        output_path=vcf_out,
        build="GRCh38",
        annotators_used=res.annotators_used,
        annotations_by_key=res.vcf_write_inputs.annotations_by_key,
    )
    out_lines = [
        ln for ln in vcf_out.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")
    ]
    assert out_lines[0].startswith("GL000220.1\t70\t")


@pytest.mark.parametrize("typed_first", [True, False], ids=["typed_rec0", "imputed_rec0"])
def test_split_site_diploid_info_typed_never_inherits_single_typed_record(
    tmp_path: Path, typed_first: bool
) -> None:
    """Split two-ALT call (one TYPED, one imputed) keeps pair_info_typed=False for diploid rows."""
    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_pharmgkb(
        cache,
        [
            (
                "rs9200001",
                "GT",
                "CYP2C19",
                "clopidogrel",
                "Efficacy",
                "Efficacy",
                "Reduced activation",
                "1A",
                10.0,
                "PA200",
                "Decreased function",
                "decreased",
                0,
            )
        ],
    )
    _seed_gnomad(
        cache,
        [
            ("1", 1000, "A", "G", "rs9200001", 0.0005, 0.0006, 0.0002),
            ("1", 1000, "A", "T", "rs9200001", 0.0005, 0.0006, 0.0002),
        ],
    )
    rec_g = "1\t1000\trs9200001\tA\tG\t50\tPASS\tTYPED\tGT:DS\t1|0:1.0\n"
    rec_t = "1\t1000\trs9200001\tA\tT\t50\tPASS\tIMPUTED\tGT:DS\t0|1:1.0\n"
    rows = (rec_g + rec_t) if typed_first else (rec_t + rec_g)
    vcf = tmp_path / f"split_typed_{typed_first}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##INFO=<ID=TYPED,Number=0,Type=Flag,Description="Typed">\n'
        '##INFO=<ID=IMPUTED,Number=0,Type=Flag,Description="Imputed">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + rows,
        encoding="utf-8",
    )
    with PharmGKBAnnotator(cache) as pgx, GnomadAnnotator(cache) as gn:
        res = run_analysis(vcf, VcfParser(), [pgx], build_override="GRCh38", gnomad=gn)
    assert len(res.annotations) == 1
    ann = res.annotations[0]
    assert ann.genotype_match == "GT"
    assert ann.info_typed is False
    # Note: because a.alt == "" and carried_alleles == ("G", "T") has two non-ref alleles,
    # also test direct _mark_haploid fallback with a trimmed padded-indel annotation.
    from allelix.reports._pipeline import _mark_haploid

    split_parser = VcfParser()
    split_parser.combine_split_sites = True
    split_v = next(iter(split_parser.parse(vcf)))
    assert split_v.split_site is not None and split_v.info_typed is False
    padded_ann = Annotation(
        source="gwas",
        rsid="rs9200001",
        significance="gwas_association",
        category="trait",
        magnitude=3.0,
        description="GWAS",
        attribution="GWAS Catalog",
        genotype_match="GT",
        alt="X",  # does not match raw allele_records -> must keep pair_info_typed=False
        locus=("1", 1000),
    )
    _mark_haploid([padded_ann], [split_v])
    assert padded_ann.info_typed is False


def test_cpic_unnamed_reference_definition_preserves_wt_backbone_guard(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Unnamed matchesreferencesequence=True definition skips projection yet guards WT bases."""
    payloads = {
        "sequence_location": [
            {"id": 1, "dbsnpid": "rs101"},
            {"id": 2, "dbsnpid": "rs102"},
        ],
        "allele_definition": [
            {
                "id": 10,
                "genesymbol": "CYP2C19",
                "name": None,
                "matchesreferencesequence": True,
                "structuralvariation": False,
            },
            {
                "id": 20,
                "genesymbol": "CYP2C19",
                "name": "*2",
                "matchesreferencesequence": False,
                "structuralvariation": False,
            },
        ],
        "allele_location_value": [
            {"alleledefinitionid": 10, "locationid": 1, "variantallele": "G"},
            {"alleledefinitionid": 10, "locationid": 2, "variantallele": "C"},
            # *2 shares unchanged WT G at rs101 and carries changed T at rs102.
            {"alleledefinitionid": 20, "locationid": 1, "variantallele": "G"},
            {"alleledefinitionid": 20, "locationid": 2, "variantallele": "T"},
        ],
        "allele": [
            {
                "id": 100,
                "genesymbol": "CYP2C19",
                "name": "",
                "definitionid": 10,
                "clinicalfunctionalstatus": "Normal function",
            },
            {
                "id": 200,
                "genesymbol": "CYP2C19",
                "name": "*2",
                "definitionid": 20,
                "clinicalfunctionalstatus": "Decreased function",
            },
        ],
    }

    def _fake_get(url: str) -> list[dict]:
        for key, rows in payloads.items():
            if f"/{key}?" in url:
                return rows
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr("allelix.databases.cpic_loader._http_get_json", _fake_get)
    lookup = fetch_cpic_allele_functions("https://fixture.invalid/v1")
    # Unchanged WT base G at rs101 must NOT inherit decreased function from *2,
    # and the unnamed reference definition itself projects no function rows.
    assert ("rs101", "G") not in lookup
    assert ("rs102", "C") not in lookup
    assert lookup[("rs102", "T")] == "decreased"


def test_unplaced_contig_padded_call_in_multirecord_batch_preserves_locus_and_vcf_out(
    tmp_path: Path,
) -> None:
    """Padded unplaced-contig SNVs surface across ClinPGx, GWAS, and SNPedia with forward_sites."""
    from allelix.annotators.gwas import GWASCatalogAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.annotators.snpedia import SNPediaAnnotator
    from allelix.databases._versions import GWAS_CATEGORIZER_VERSION, SNPEDIA_PARSER_VERSION
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db
    from allelix.databases.schema import GWAS_SCHEMA
    from allelix.databases.snpedia_parser import _STRUCTURED_SCHEMA as SNPEDIA_SCHEMA

    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_pharmgkb(
        cache,
        [
            (
                "rs9100001",
                "CT",
                "CYP2C19",
                "clopidogrel",
                "Efficacy",
                "Efficacy",
                "Reduced activation",
                "1A",
                10.0,
                "PA99",
                "Decreased function",
                "decreased",
                0,
            ),
            (
                "rs9100003",
                "GG",
                "CYP2C19",
                "clopidogrel",
                "Efficacy",
                "Efficacy",
                "Reverse-strand homozygous",
                "1A",
                10.0,
                "PA101",
                "Decreased function",
                "decreased",
                0,
            ),
            (
                "rs9100002",
                "AT",
                "CYP2D6",
                "codeine",
                "Efficacy",
                "Efficacy",
                "Altered metabolism",
                "1A",
                10.0,
                "PA100",
                "Decreased function",
                "decreased",
                0,
            ),
        ],
    )
    with contextlib.closing(sqlite3.connect(cache / "gwas.sqlite")) as conn:
        conn.executescript(GWAS_SCHEMA)
        conn.execute(
            "INSERT INTO gwas_associations "
            "(rsid, risk_allele, trait, p_value, pvalue_mlog, or_beta, gene, study_accession, "
            "pubmed_id, trait_category) "
            "VALUES ('rs9100001', 'T', 'Trait Unplaced', 1e-12, 12.0, 1.4, 'CYP2C19', "
            "'GCST1', '12345', 'metabolic')"
        )
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES ('gwas', 'https://example.invalid', '2026-01', '2026-01-01', 1, ?)",
            (f"cv:{GWAS_CATEGORIZER_VERSION}",),
        )
        conn.commit()
    with contextlib.closing(sqlite3.connect(cache / "snpedia.sqlite")) as conn:
        conn.executescript(SNPEDIA_SCHEMA)
        conn.execute(
            "INSERT INTO snpedia_genotypes "
            "(rsid, allele1, allele2, magnitude, repute, summary, gene, orientation) "
            "VALUES ('rs9100001', 'C', 'T', 3.0, 'Bad', 'Unplaced padded SNPedia', "
            "'CYP2C19', 'plus')"
        )
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES ('snpedia', 'https://example.invalid', '2026-01', '2026-01-01', 1, ?)",
            (f"pv:{SNPEDIA_PARSER_VERSION}",),
        )
        conn.commit()
    rows = build_identity_rows(
        {
            "rs9100001": [("rs9100001", "1", 105, "C", ("T",))],
            "rs9100002": [("rs9100002", "1", 500, "A", ("T",))],
            "rs9100003": [("rs9100003", "1", 700, "C", ("T",))],
        },
        {
            "rs9100001": [("rs9100001", "1", 105, "C", ("T",))],
            "rs9100002": [("rs9100002", "1", 500, "A", ("T",))],
            "rs9100003": [("rs9100003", "1", 700, "C", ("T",))],
        },
    )
    write_identity_db(
        rows,
        cache / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    vcf = tmp_path / "unplaced_padded.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        "##contig=<ID=GL000220.1,length=161802>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "GL000220.1\t70\trs9100001\tACG\tATG\t50\tPASS\t.\tGT\t0/1\n"
        "GL000220.1\t90\trs9100003\tATG\tACG\t50\tPASS\t.\tGT\t1/1\n"
        "1\t500\trs9100002\tA\tT\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    with (
        RsidIdentityAnnotator(cache) as identity,
        PharmGKBAnnotator(cache, forward_site_provider=identity.forward_sites) as pgx,
        GWASCatalogAnnotator(cache, forward_site_provider=identity.forward_sites) as gwas,
        SNPediaAnnotator(cache, forward_site_provider=identity.forward_sites) as snp,
    ):
        res = run_analysis(
            vcf,
            VcfParser(),
            [pgx, gwas, snp],
            build_override="GRCh38",
            identity=identity,
            collect_vcf_write_inputs=True,
        )
    by_source_rsid = {(a.source, a.rsid): a for a in res.annotations}
    assert ("pharmgkb", "rs9100001") in by_source_rsid
    assert ("pharmgkb", "rs9100003") in by_source_rsid
    assert ("pharmgkb", "rs9100002") in by_source_rsid
    assert ("gwas", "rs9100001") in by_source_rsid
    assert ("snpedia", "rs9100001") in by_source_rsid
    unplaced_ann = by_source_rsid[("pharmgkb", "rs9100001")]
    assert unplaced_ann.locus == ("GL000220.1", 71)
    assert unplaced_ann.record_key == ("GL000220.1", 70, "ACG", "ATG")
    assert unplaced_ann.record_index == 0
    assert unplaced_ann.call_index == 0
    assert res.vcf_write_inputs is not None
    assert ("GL000220.1", 70, "ACG", "ATG") in res.vcf_write_inputs.annotations_by_key
    vcf_out = tmp_path / "unplaced_padded_out.vcf"
    render_vcf(
        input_path=vcf,
        output_path=vcf_out,
        build="GRCh38",
        annotators_used=res.annotators_used,
        annotations_by_key=res.vcf_write_inputs.annotations_by_key,
    )
    out_lines = [
        ln for ln in vcf_out.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")
    ]
    assert out_lines[0].startswith("GL000220.1\t70\t")
    assert "ALLELIX_CLINPGX=" in out_lines[0]


@pytest.mark.parametrize("id_col", ["rs9100001;rs9100002", "rs9100002;rs9100001"])
def test_unplaced_contig_listed_multi_alt_never_picks_by_list_order(
    tmp_path: Path, id_col: str
) -> None:
    """Listed rs1;rs2 vs rs2;rs1 on unplaced multi-ALT C>A,T 0/2 stays order-independent."""
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db

    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_pharmgkb(
        cache,
        [
            (
                "rs9100001",
                "CT",
                "CYP2C19",
                "clopidogrel",
                "Efficacy",
                "Efficacy",
                "Reduced activation",
                "1A",
                10.0,
                "PA99",
                "Decreased function",
                "decreased",
                0,
            ),
            (
                "rs9100002",
                "CT",
                "CYP2D6",
                "codeine",
                "Efficacy",
                "Efficacy",
                "Altered metabolism",
                "1A",
                10.0,
                "PA100",
                "Decreased function",
                "decreased",
                0,
            ),
        ],
    )
    rows = build_identity_rows(
        {
            "rs9100001": [("rs9100001", "1", 105, "C", ("A",))],
            "rs9100002": [("rs9100002", "1", 105, "C", ("T",))],
        },
        {
            "rs9100001": [("rs9100001", "1", 105, "C", ("A",))],
            "rs9100002": [("rs9100002", "1", 105, "C", ("T",))],
        },
    )
    write_identity_db(
        rows,
        cache / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    vcf = tmp_path / f"unplaced_listed_{id_col.replace(';', '_')}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        "##contig=<ID=GL000220.1,length=161802>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"GL000220.1\t70\t{id_col}\tC\tA,T\t50\tPASS\t.\tGT\t0/2\n",
        encoding="utf-8",
    )
    with PharmGKBAnnotator(cache) as pgx, RsidIdentityAnnotator(cache) as identity:
        res = run_analysis(
            vcf,
            VcfParser(),
            [pgx],
            build_override="GRCh38",
            identity=identity,
        )
    assert res.annotations == []
    warn_counts = {w.code: w.count for w in res.report_warnings}
    assert warn_counts.get("listed_rsid_unnamed") == 1
    assert warn_counts.get("listed_rsid_unbound") == 2


def test_vcf_out_csq_emits_enrichment_provenance_without_primary_findings(tmp_path: Path) -> None:
    """--vcf-out with zero primary findings still emits CSQ enrichment provenance."""
    from allelix.annotators.alphamissense import AlphaMissenseAnnotator
    from allelix.annotators.cadd import CaddAnnotator
    from allelix.databases._versions import ALPHAMISSENSE_SCHEMA_VERSION, CADD_SCHEMA_VERSION
    from allelix.databases.schema import ALPHAMISSENSE_SCHEMA, CADD_SCHEMA
    from allelix.reports._sources import build_sources

    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_clinvar(cache, [], build="GRCh38")
    tx_cache = _seed_transcripts(cache, chrom="1", start=100, end=200, symbol="GENE1")

    class _TxProvider:
        name = "transcripts"

        def __enter__(self) -> _TxProvider:
            return self

        def __exit__(self, *_exc: object) -> None:
            return None

        def open(self, build: str) -> TranscriptCache | None:
            return tx_cache if build == "GRCh38" else None

        def dropped(self, _build: str) -> int:
            return 0

    _seed_gnomad(cache, [("1", 105, "A", "G", "rs9910001", 0.01, 0.02, 0.015)])
    with contextlib.closing(sqlite3.connect(cache / "alphamissense.sqlite")) as conn:
        conn.executescript(ALPHAMISSENSE_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES ('alphamissense', 'https://example.org/am', '1.0', "
            "'2026-01-01T00:00:00Z', 1, ?)",
            (f"sv:{ALPHAMISSENSE_SCHEMA_VERSION}",),
        )
        conn.execute(
            "INSERT INTO alphamissense_scores "
            "(chrom, pos, ref, alt, uniprot_id, transcript_id, protein_variant, "
            "am_pathogenicity, am_class) "
            "VALUES ('1', 105, 'A', 'G', 'P1', 'ENST00000000001', 'p.K2E', "
            "0.85, 'likely_pathogenic')"
        )
        conn.commit()
    with contextlib.closing(sqlite3.connect(cache / "cadd.sqlite")) as conn:
        conn.executescript(CADD_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES ('cadd', 'https://example.org/cadd', '1.7', '2026-01-01T00:00:00Z', 1, ?)",
            (f"sv:{CADD_SCHEMA_VERSION}",),
        )
        conn.execute(
            "INSERT INTO cadd_scores (chrom, pos, ref, alt, phred) "
            "VALUES ('1', 105, 'A', 'G', 25.0)"
        )
        conn.commit()

    vcf = tmp_path / "csq_zero_findings.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t105\trs9910001\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    with (
        ClinVarAnnotator(cache) as cv,
        GnomadAnnotator(cache) as gnomad,
        AlphaMissenseAnnotator(cache) as am,
        CaddAnnotator(cache) as cadd,
    ):
        res = run_analysis(
            vcf,
            VcfParser(),
            [cv],
            build_override="GRCh38",
            gnomad=gnomad,
            alphamissense=am,
            cadd=cadd,
            transcripts=_TxProvider(),  # type: ignore[arg-type]
            collect_vcf_write_inputs=True,
        )
    assert res.annotations == []
    used_names = {name for name, _ in res.annotators_used}
    assert {"gnomad", "alphamissense", "cadd"} <= used_names
    sources = {
        rec.name: rec.state
        for rec in build_sources(
            [("gnomad", "gnomAD"), ("alphamissense", "AlphaMissense"), ("cadd", "CADD")],
            choices={},
            failures={},
            used=dict(res.annotators_used),
        )
    }
    assert sources == {"gnomad": "used", "alphamissense": "used", "cadd": "used"}
    assert res.vcf_write_inputs is not None and res.vcf_write_inputs.csq is not None
    vcf_out = tmp_path / "csq_zero_findings_out.vcf"
    try:
        render_vcf(
            input_path=vcf,
            output_path=vcf_out,
            build="GRCh38",
            annotators_used=res.annotators_used,
            annotations_by_key=res.vcf_write_inputs.annotations_by_key,
            csq=res.vcf_write_inputs.csq,
        )
    finally:
        res.vcf_write_inputs.csq.close()
    hdrs = [ln for ln in vcf_out.read_text(encoding="utf-8").splitlines() if ln.startswith("##")]
    assert any(ln.startswith("##ALLELIX_Database=<Name=gnomad,") for ln in hdrs)
    assert any(ln.startswith("##ALLELIX_Database=<Name=alphamissense,") for ln in hdrs)
    assert any(ln.startswith("##ALLELIX_Database=<Name=cadd,") for ln in hdrs)
    assert any(ln.startswith("##ALLELIX_Attribution=") and "ODbL-1.0" in ln for ln in hdrs)
    assert any(ln.startswith("##ALLELIX_Attribution=") and "CC-BY-4.0" in ln for ln in hdrs)
    assert any(ln.startswith("##ALLELIX_Attribution=") and "LicenseRef-CADD" in ln for ln in hdrs)


@pytest.mark.parametrize(
    ("case", "build", "vcf_row", "expect_used"),
    [
        # 1. total == 0 from 0/0 exonic A>G -> CSQ still enriches and emits provenance.
        ("hom_ref_exonic", "GRCh38", "1\t105\trs9910001\tA\tG\t50\tPASS\t.\tGT\t0/0\n", True),
        # 2. total == 0 from FILTER=LowQual exonic A>G -> CSQ still enriches and emits provenance.
        ("lowqual_exonic", "GRCh38", "1\t105\trs9910001\tA\tG\t50\tLowQual\t.\tGT\t0/1\n", True),
        # 3. total > 0 intergenic 0/1 A>G -> outside MANE windows; stays ready_not_used.
        (
            "intergenic_called",
            "GRCh38",
            "1\t900000\trs9910099\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
            False,
        ),
        # 4. total > 0 ALT=. ./. and <DEL> -> no CSQ entries; stays ready_not_used.
        (
            "alt_dot_and_del",
            "GRCh38",
            "1\t105\trs9910098\tA\t.\t50\tPASS\t.\tGT\t./.\n"
            "1\t105\trs9910097\tA\t<DEL>\t50\tPASS\tEND=120\tGT\t0/1\n",
            False,
        ),
        # 5. total > 0 GRCh37 untranslated exonic 0/1 A>G (absent from rsid_identity).
        (
            "grch37_untranslated_exonic",
            "GRCh37",
            "1\t105\trs9910096\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
            False,
        ),
    ],
)
def test_vcf_out_csq_provenance_exact_across_zero_total_intergenic_symbolic_and_grch37(
    tmp_path: Path,
    case: str,
    build: str,
    vcf_row: str,
    expect_used: bool,
) -> None:
    """--vcf-out CSQ provenance matches actual enrichment queries with zero false pos/neg."""
    from allelix.annotators.alphamissense import AlphaMissenseAnnotator
    from allelix.annotators.cadd import CaddAnnotator
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.consequence.csq import CsqRecord
    from allelix.databases._versions import ALPHAMISSENSE_SCHEMA_VERSION, CADD_SCHEMA_VERSION
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db
    from allelix.databases.schema import ALPHAMISSENSE_SCHEMA, CADD_SCHEMA
    from allelix.reports._sources import build_sources

    cache = tmp_path / f"cache_{case}"
    cache.mkdir()
    _seed_clinvar(cache, [], build=build)
    tx_cache = _seed_transcripts(cache, chrom="1", start=100, end=200, symbol="GENE1")

    class _TxProvider:
        name = "transcripts"

        def __enter__(self) -> _TxProvider:
            return self

        def __exit__(self, *_exc: object) -> None:
            return None

        def open(self, req_build: str) -> TranscriptCache | None:
            return tx_cache if req_build == build else None

        def dropped(self, _build: str) -> int:
            return 0

    _seed_gnomad(cache, [("1", 105, "A", "G", "rs9910001", 0.01, 0.02, 0.015)])
    with contextlib.closing(sqlite3.connect(cache / "alphamissense.sqlite")) as conn:
        conn.executescript(ALPHAMISSENSE_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES ('alphamissense', 'https://example.org/am', '1.0', "
            "'2026-01-01T00:00:00Z', 1, ?)",
            (f"sv:{ALPHAMISSENSE_SCHEMA_VERSION}",),
        )
        conn.execute(
            "INSERT INTO alphamissense_scores "
            "(chrom, pos, ref, alt, uniprot_id, transcript_id, protein_variant, "
            "am_pathogenicity, am_class) "
            "VALUES ('1', 105, 'A', 'G', 'P1', 'ENST00000000001', 'p.K2E', "
            "0.85, 'likely_pathogenic')"
        )
        conn.commit()
    with contextlib.closing(sqlite3.connect(cache / "cadd.sqlite")) as conn:
        conn.executescript(CADD_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES ('cadd', 'https://example.org/cadd', '1.7', '2026-01-01T00:00:00Z', 1, ?)",
            (f"sv:{CADD_SCHEMA_VERSION}",),
        )
        conn.execute(
            "INSERT INTO cadd_scores (chrom, pos, ref, alt, phred) "
            "VALUES ('1', 105, 'A', 'G', 25.0)"
        )
        conn.commit()
    # Seed rsid_identity with an unrelated locus so identity.is_ready() is True on GRCh37
    # while 1:105 A>G does NOT translate to GRCh38.
    id_rows = build_identity_rows(
        {"rs9999999": [("rs9999999", "2", 5000, "C", ("T",))]},
        {"rs9999999": [("rs9999999", "2", 5000, "C", ("T",))]},
    )
    write_identity_db(
        id_rows,
        cache / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )

    contig_len = 248956422 if build == "GRCh38" else 249250621
    vcf = tmp_path / f"{case}.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=1,length={contig_len}>\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + vcf_row,
        encoding="utf-8",
    )
    with (
        ClinVarAnnotator(cache) as cv,
        GnomadAnnotator(cache) as gnomad,
        AlphaMissenseAnnotator(cache) as am,
        CaddAnnotator(cache) as cadd,
        RsidIdentityAnnotator(cache) as ident,
    ):
        res = run_analysis(
            vcf,
            VcfParser(),
            [cv],
            build_override=build,
            gnomad=gnomad,
            alphamissense=am,
            cadd=cadd,
            identity=ident,
            transcripts=_TxProvider(),  # type: ignore[arg-type]
            collect_vcf_write_inputs=True,
        )
        assert res.vcf_write_inputs is not None and res.vcf_write_inputs.csq is not None
        sources = {
            rec.name: rec.state
            for rec in build_sources(
                [("gnomad", "gnomAD"), ("alphamissense", "AlphaMissense"), ("cadd", "CADD")],
                choices={},
                failures={},
                used=dict(res.annotators_used),
            )
        }
        expected_state = "used" if expect_used else "ready_not_used"
        assert sources == {
            "gnomad": expected_state,
            "alphamissense": expected_state,
            "cadd": expected_state,
        }
        vcf_out = tmp_path / f"{case}_out.vcf"
        try:
            render_vcf(
                input_path=vcf,
                output_path=vcf_out,
                build=build,
                annotators_used=res.annotators_used,
                annotations_by_key=res.vcf_write_inputs.annotations_by_key,
                csq=res.vcf_write_inputs.csq,
            )
            if case == "intergenic_called":
                # Uncalled/unnamed intergenic record directly through RecordCsq.values()
                # skips _chain_names and keeps gnomad.queried False.
                assert res.vcf_write_inputs.csq.values(
                    [CsqRecord("1", 900000, "A", ("G",), (None,), id_column=".", index=0)]
                ) == [""]
        finally:
            res.vcf_write_inputs.csq.close()
        if not expect_used:
            assert gnomad.queried is False

    hdrs = [ln for ln in vcf_out.read_text(encoding="utf-8").splitlines() if ln.startswith("##")]
    has_odbl = any(ln.startswith("##ALLELIX_Attribution=") and "ODbL-1.0" in ln for ln in hdrs)
    has_am = any(ln.startswith("##ALLELIX_Attribution=") and "CC-BY-4.0" in ln for ln in hdrs)
    has_cadd = any(
        ln.startswith("##ALLELIX_Attribution=") and "LicenseRef-CADD" in ln for ln in hdrs
    )
    assert (has_odbl, has_am, has_cadd) == (expect_used, expect_used, expect_used)


def test_gnomad_queried_tracks_fallback_resolution_and_faf95_with_empty_enrichment(
    tmp_path: Path,
) -> None:
    """ReferenceCarriedFallback, resolve_batch, and GRCh37 FAF95 fallback all mark gnomAD used."""
    from allelix.annotators.reference_fallback import ReferenceCarriedFallback
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db
    from allelix.reports.clinvar_text import detail_fields

    # 1. ReferenceCarriedFallback suppressing all PharmGKB calls via gnomAD sites_frequencies.
    c1 = tmp_path / "c_fallback"
    c1.mkdir()
    _seed_pharmgkb(
        c1,
        [
            (
                "rs9920001",
                "CC",
                "F5",
                "hormonal",
                "Toxicity",
                "Toxicity",
                "Normal",
                "1A",
                10.0,
                "PA1",
                "Normal",
                "normal",
                0,
            ),
        ],
    )
    _seed_gnomad(c1, [("1", 1000, "C", "T", "rs9920001", 0.02, 0.02, 0.01)])
    rows1 = build_identity_rows(
        {"rs9920001": [("rs9920001", "1", 1000, "T", ("C",))]},
        {"rs9920001": [("rs9920001", "1", 1000, "C", ("T",))]},
    )
    write_identity_db(
        rows1,
        c1 / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    vcf1 = tmp_path / "fallback_suppressed.vcf"
    vcf1.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t1000\trs9920001\tC\tT\t50\tPASS\t.\tGT\t0/0\n",
        encoding="utf-8",
    )
    with (
        ClinVarAnnotator(c1) as cv,
        RsidIdentityAnnotator(c1) as ident,
        GnomadAnnotator(c1) as gnomad,
    ):
        fb = ReferenceCarriedFallback(cv, ident, gnomad)
        with PharmGKBAnnotator(
            c1,
            clinvar_ref_provider=fb.reference_at,
            normal_allele_provider=fb.normal_allele_for,
            reference_prefetch=fb.prefetch,
        ) as pgx:
            res1 = run_analysis(
                vcf1,
                VcfParser(),
                [pgx],
                build_override="GRCh38",
                gnomad=gnomad,
                identity=ident,
            )
    assert res1.annotations == []
    assert any(name == "gnomad" for name, _ in res1.annotators_used)

    # 2. resolve_batch rsID recovery via gnomAD with zero findings marks gnomAD used.
    c2 = tmp_path / "c_resolve"
    c2.mkdir()
    _seed_clinvar(c2, [], build="GRCh38")
    _seed_gnomad(c2, [("1", 2000, "A", "G", "rs9920002", 0.05, 0.06, 0.04)])
    vcf2 = tmp_path / "resolve_only.vcf"
    vcf2.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t2000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    with ClinVarAnnotator(c2) as cv, GnomadAnnotator(c2) as gnomad:
        res2 = run_analysis(vcf2, VcfParser(), [cv], build_override="GRCh38", gnomad=gnomad)
    assert res2.annotations == []
    assert any(name == "gnomad" for name, _ in res2.annotators_used)

    # 3. GRCh37 single-submitter common-allele fallback: a second rsID shares the
    #    GRCh37 coordinate and lifts elsewhere, so translate_to_grch38() abstains
    #    (empty enrichment_keys -> _enrich never queries gnomAD), and
    #    _flag_single_submitter_common_allele falls back to _clinvar_allele_keys ->
    #    gnomad.bulk_lookup_faf95_by_position, marking gnomAD used AND populating
    #    a.gnomad_faf95 for detail_fields().
    c3 = tmp_path / "c_faf95_fb"
    c3.mkdir()
    _seed_clinvar(
        c3,
        [
            (
                "rs9920003",
                "1",
                3000,
                "C",
                "G",
                "Pathogenic",
                "Condition Z",
                "GENEZ",
                "criteria provided, single submitter",
                "criteria provided, single submitter",
                30001,
                "Pathogenic",
            )
        ],
        build="GRCh37",
    )
    _seed_clinvar(
        c3,
        [
            (
                "rs9920003",
                "1",
                3500,
                "C",
                "G",
                "Pathogenic",
                "Condition Z",
                "GENEZ",
                "criteria provided, single submitter",
                "criteria provided, single submitter",
                30001,
                "Pathogenic",
            )
        ],
        build="GRCh38",
    )
    rows3 = build_identity_rows(
        {
            "rs9920003": [("rs9920003", "1", 3000, "C", ("G",))],
            "rs9920099": [("rs9920099", "1", 3000, "C", ("G",))],
        },
        {
            "rs9920003": [("rs9920003", "1", 3500, "C", ("G",))],
            "rs9920099": [("rs9920099", "1", 3999, "C", ("G",))],
        },
    )
    write_identity_db(
        rows3,
        c3 / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    _seed_gnomad(c3, [("1", 3500, "C", "G", "rs9920003", 0.08, 0.09, 0.075)])
    vcf3 = tmp_path / "grch37_faf95_fallback.vcf"
    vcf3.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t3000\trs9920003\tC\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    with (
        ClinVarAnnotator(c3) as cv,
        RsidIdentityAnnotator(c3) as ident3,
        GnomadAnnotator(c3) as gnomad,
    ):
        res3 = run_analysis(
            vcf3, VcfParser(), [cv], build_override="GRCh37", gnomad=gnomad, identity=ident3
        )
    assert len(res3.annotations) == 1
    ann = res3.annotations[0]
    assert ann.allele_frequency is None
    assert ann.single_submitter_common_allele is True
    assert ann.gnomad_faf95 == pytest.approx(0.075)
    assert any("gnomAD FAF95 0.075" in val for _label, val in detail_fields(ann))
    assert any(name == "gnomad" for name, _ in res3.annotators_used)


def test_imputed_rare_call_flags_homozygous_reference_carried_allele_only() -> None:
    """Homozygous rare reference-carried allele is flagged; ordinary 0/0 stays False."""
    from allelix.models import Annotation
    from allelix.reports._pipeline import _flag_imputed_rare_calls

    rc_ann = Annotation(
        source="clinvar",
        rsid="rs6025",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="Ref-carried rare allele",
        attribution="ClinVar",
        genotype_match="T/T",
        alt="T",
        locus=("1", 169519049),
        locus_ref="T",
        carried_alleles=("T", "T"),
        reference_carries_alt=True,
    )
    ordinary_homref = Annotation(
        source="pharmgkb",
        rsid="rs1801133",
        significance="pharmgkb_loe_1a",
        category="pharma",
        magnitude=7.0,
        description="Ordinary 0/0",
        attribution="ClinPGx",
        genotype_match="G/G",
        alt="",
        locus=("1", 11796321),
        locus_ref="G",
        carried_alleles=("G", "G"),
        reference_carries_alt=False,
    )
    _flag_imputed_rare_calls(
        [rc_ann, ordinary_homref],
        [(rc_ann, ("1", 169549811, "C", "T")), (ordinary_homref, ("1", 11796321, "G", "A"))],
        input_method="array-imputed",
        gnomad_ran=True,
        rarity_afs={id(rc_ann): 0.0005, id(ordinary_homref): 0.0005},
    )
    assert rc_ann.imputed_rare_call is True
    assert ordinary_homref.imputed_rare_call is False


def test_enrichment_allele_excludes_no_call_marker_for_null_risk_gwas() -> None:
    """ALT/del and ./1 keep their single carried ALT; 0/. returns None instead of '-'."""
    from allelix.models import Annotation
    from allelix.reports._pipeline import _enrichment_allele

    hemi_del = Annotation(
        source="gwas",
        rsid="rs9930001",
        significance="gwas_significant",
        category="trait",
        magnitude=9.5,
        description="GWAS null risk",
        attribution="GWAS Catalog",
        genotype_match="G/del",
        alt="",
        locus=("1", 500),
        locus_ref="A",
        carried_alleles=("G", "-"),
        star_half=True,
    )
    alt_half = Annotation(
        source="gwas",
        rsid="rs9930002",
        significance="gwas_significant",
        category="trait",
        magnitude=9.5,
        description="GWAS null risk",
        attribution="GWAS Catalog",
        genotype_match="-/G",
        alt="",
        locus=("1", 600),
        locus_ref="A",
        carried_alleles=("-", "G"),
    )
    ref_half = Annotation(
        source="gwas",
        rsid="rs9930003",
        significance="gwas_significant",
        category="trait",
        magnitude=9.5,
        description="GWAS null risk",
        attribution="GWAS Catalog",
        genotype_match="A/-",
        alt="",
        locus=("1", 700),
        locus_ref="A",
        carried_alleles=("A", "-"),
    )
    assert _enrichment_allele(hemi_del) == "G"
    assert _enrichment_allele(alt_half) == "G"
    assert _enrichment_allele(ref_half) is None


def test_spanning_deletion_warning_uses_full_ref_span_and_vcf_quality_prose(
    tmp_path: Path,
) -> None:
    """Deletion anchored upstream of a pharmacogene triggers warning; quality prose is neutral."""
    from allelix.models import Variant
    from allelix.parsers.vcf import VcfQualityStats
    from allelix.reports import vcf_quality_lines
    from allelix.reports._pipeline import _clinpgx_spanning_deletion_warning

    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_pharmgkb(
        cache,
        [
            (
                "rs9940001",
                "AG",
                "CYP2C19",
                "clopidogrel",
                "Efficacy",
                "Efficacy",
                "Reduced",
                "1A",
                10.0,
                "PA2",
                "Decreased",
                "decreased",
                0,
            )
        ],
    )
    tx_cache = _seed_transcripts(cache, chrom="10", start=1000, end=2000, symbol="CYP2C19")

    class _TxProvider:
        def open(self, build: str) -> TranscriptCache | None:
            return tx_cache if build == "GRCh38" else None

    # Anchored at 999 (1 bp upstream of tx_start=1000) with 3-bp REF spanning 999..1001.
    v = Variant(
        rsid="",
        chromosome="10",
        position=999,
        allele1="C",
        allele2="-",
        build="GRCh38",
        ref="CTG",
        ref_from_input=True,
        star_half=True,
    )
    with PharmGKBAnnotator(cache) as pgx:
        warn = _clinpgx_spanning_deletion_warning(
            [v],
            [],
            pgx,
            _TxProvider(),  # type: ignore[arg-type]
            "GRCh38",
        )
    assert warn is not None
    assert warn.code == "clinpgx_spanning_deletion_unassessed"
    assert warn.count == 1

    lines = vcf_quality_lines(VcfQualityStats(reference_carried_calls=2))
    assert any("were reconstructed with the ploidy declared by the file" in ln for ln in lines)
    assert all("were made for ClinVar" not in ln for ln in lines)


def test_unplaced_23andme_internal_probe_reaches_snpedia(tmp_path: Path) -> None:
    """23andMe i-probe on unplaced chromosome '0' reaches SNPediaAnnotator."""
    from allelix.annotators.snpedia import SNPediaAnnotator
    from allelix.databases._versions import SNPEDIA_PARSER_VERSION
    from allelix.databases.snpedia_parser import _STRUCTURED_SCHEMA as SNPEDIA_SCHEMA
    from allelix.parsers.twentythreeandme import TwentyThreeAndMeParser

    cache = tmp_path / "cache"
    cache.mkdir()
    with contextlib.closing(sqlite3.connect(cache / "snpedia.sqlite")) as conn:
        conn.executescript(SNPEDIA_SCHEMA)
        conn.execute(
            "INSERT INTO snpedia_genotypes "
            "(rsid, allele1, allele2, magnitude, repute, summary, gene, orientation) "
            "VALUES ('i3002507', 'A', 'A', 2.5, 'Bad', 'Internal probe hit', 'GENE1', 'plus')"
        )
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES ('snpedia', 'https://example.invalid', '2026-01', '2026-01-01', 1, ?)",
            (f"pv:{SNPEDIA_PARSER_VERSION}",),
        )
        conn.commit()
    raw = tmp_path / "23andme.txt"
    raw.write_text(
        "# This data file generated by 23andMe\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "i3002507\t0\t0\tAA\n",
        encoding="utf-8",
    )
    with SNPediaAnnotator(cache) as snp:
        res = run_analysis(raw, TwentyThreeAndMeParser(), [snp], build_override="GRCh37")
    assert len(res.annotations) == 1
    assert res.annotations[0].source == "snpedia"
    assert res.annotations[0].rsid == "i3002507"


@pytest.mark.parametrize(
    "fmt_and_sample",
    [
        "GT:GQ:DP\t1|2:5:30",
        "GT:GQ:DP\t1|2:40:0",
    ],
)
def test_quality_rejected_spanning_deletion_clears_star_half_and_phased(
    tmp_path: Path, fmt_and_sample: str
) -> None:
    """Quality-rejected 1|2 ALT/* emits -/- with hemizygous_deletion=False and phased=False."""
    from allelix.models import PublicVariant, Variant

    vcf = tmp_path / "lowq_span.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"1\t1000\trs9950001\tA\tG,*\t50\tPASS\t.\t{fmt_and_sample}\n",
        encoding="utf-8",
    )
    variants = list(VcfParser(min_gq=20).parse(vcf))
    assert len(variants) == 1
    v = variants[0]
    assert v.genotype == "-/-"
    assert v.star_half is False
    assert v.hemizygous_deletion is False
    assert v.phased is False
    assert isinstance(v, PublicVariant)
    pub: PublicVariant = v
    assert pub.hemizygous_deletion is False

    # Model-level guard also blocks hemizygous_deletion on -/- even if star_half were forced.
    forced = Variant("rs9950001", "1", 1000, "-", "-", ref="A", star_half=True)
    assert forced.hemizygous_deletion is False


def test_grch37_export_plink_summary_counts_star_half_fallback_and_own_alleles(
    tmp_path: Path,
) -> None:
    """GRCh37 export plink console summary matches _write_plink for star_half and own_alleles."""
    from click.testing import CliRunner

    from allelix.cli import main
    from allelix.databases.rsid_identity_loader import build_identity_rows, write_identity_db
    from allelix.exporters.plink import coded_against
    from allelix.models import Variant

    # Direct unit check of coded_against on star_half: fits vs mismatch fallback.
    sh = Variant("rs1", "1", 100, "G", "-", ref="A", ref_from_input=True, star_half=True)
    assert coded_against(sh, ("A", "G")) is True
    assert coded_against(sh, ("A", "C")) is False

    cache = tmp_path / "cache"
    cache.mkdir()
    # rs9960001: star_half A>G,* where identity has (A, C) -> writer falls back to (A, G).
    # rs9960002: ClinVar names A>G as rs9960002, while identity places rs9960002 on A>T
    #            -> plink_names.own_alleles removes it from identity_map & gnomad_map -> fallback.
    # rs9960003: ordinary SNV coded from identity (C, T).
    _seed_clinvar(
        cache,
        [
            (
                "rs9960002",
                "1",
                2000,
                "A",
                "G",
                "Pathogenic",
                "Cond",
                "GENE",
                "criteria provided, single submitter",
                "criteria provided, single submitter",
                1234,
                "Pathogenic",
            ),
        ],
        build="GRCh37",
    )
    rows = build_identity_rows(
        {
            "rs9960001": [("rs9960001", "1", 1000, "A", ("C",))],
            "rs9960002": [("rs9960002", "1", 2000, "A", ("T",))],
            "rs9960003": [("rs9960003", "1", 3000, "C", ("T",))],
        },
        {
            "rs9960001": [("rs9960001", "1", 1000, "A", ("C",))],
            "rs9960002": [("rs9960002", "1", 2000, "A", ("T",))],
            "rs9960003": [("rs9960003", "1", 3000, "C", ("T",))],
        },
    )
    write_identity_db(
        rows,
        cache / "rsid_identity.sqlite",
        version="2026-01-01",
        source_url="https://example.invalid",
        downloaded_at="2026-01-01T00:00:00Z",
    )
    _seed_gnomad(cache, [("1", 2000, "A", "T", "rs9960002", 0.01, 0.01, 0.005)])
    vcf = tmp_path / "grch37_summary.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t1000\trs9960001\tA\tG,*\t50\tPASS\t.\tGT\t1/2\n"
        "1\t2000\t.\tA\tG,T\t50\tPASS\t.\tGT\t0/1\n"
        "1\t3000\trs9960003\tC\tT\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    prefix = tmp_path / "plink_out"
    result = CliRunner().invoke(
        main,
        [
            "export",
            "plink",
            str(vcf),
            "--output-prefix",
            str(prefix),
            "--build",
            "GRCh37",
            "--data-dir",
            str(cache),
        ],
    )
    assert result.exit_code == 0, result.output
    assert (
        "Allele coding: 1 site(s) from the rsID identity table, 0 from gnomAD, "
        "2 with fallback coding."
    ) in " ".join(result.output.split())


@pytest.mark.parametrize("info_field", ["END=abc", "END", "END=100;END=200"])
def test_corrupt_info_end_fails_closed_for_half_call_and_vcf_out_clinvar_ref(
    tmp_path: Path, info_field: str
) -> None:
    """Corrupt INFO/END fails closed on 0/. ALT=. half-calls and --vcf-out ALLELIX_CLINVAR_REF."""
    from allelix.models import Annotation
    from allelix.parsers.vcf import _reference_half_call

    cols = ["1", "100", ".", "A", ".", "50", "PASS", info_field, "GT", "0/."]
    assert _reference_half_call(".", ["0", "."], cols) is False

    # Also verify --vcf-out never stamps ALLELIX_CLINVAR_REF onto a corrupt-END reference block.
    vcf = tmp_path / "corrupt_end.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=248956422>\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"1\t100\trs9970001\tT\t.\t50\tPASS\t{info_field}\tGT\t0/0\n",
        encoding="utf-8",
    )
    rc_ann = Annotation(
        source="clinvar",
        rsid="rs9970001",
        significance="clinvar_pathogenic",
        category="clinical",
        magnitude=9.0,
        description="Ref-carried",
        attribution="ClinVar",
        genotype_match="T/T",
        alt="T",
        locus=("1", 100),
        locus_ref="T",
        carried_alleles=("T", "T"),
        reference_carries_alt=True,
    )
    vcf_out = tmp_path / "corrupt_end_out.vcf"
    render_vcf(
        input_path=vcf,
        output_path=vcf_out,
        build="GRCh38",
        annotators_used=[("clinvar", "2026-01")],
        annotations_by_key={("1", 100, "T", "T"): [rc_ann]},
        reference_rows={("1", "100", "T", ".", "PASS", "GT", "0/0"): (("1", 100),)},
    )
    data_lines = [
        ln for ln in vcf_out.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")
    ]
    assert len(data_lines) == 1
    assert "ALLELIX_CLINVAR_REF" not in data_lines[0]


def test_duplicate_rsid_unplaced_contig_records_preserve_distinct_coordinates(
    tmp_path: Path,
) -> None:
    """Two unplaced-contig records sharing an rsID each keep their own contig and position."""
    from allelix.models import Annotation, Variant
    from allelix.reports._pipeline import _restore_unplaced_coordinates

    # 1. End-to-end via run_analysis with two alt contigs sharing rs9100099.
    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_pharmgkb(
        cache,
        [
            (
                "rs9100099",
                "CT",
                "CYP2C19",
                "clopidogrel",
                "Efficacy",
                "Efficacy",
                "Reduced activation",
                "1A",
                10.0,
                "PA201",
                "Decreased function",
                "decreased",
                0,
            ),
        ],
    )
    vcf = tmp_path / "dup_unplaced.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=GL000220.1,length=161802>\n"
        "##contig=<ID=GL000221.1,length=155397>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "GL000220.1\t70\trs9100099\tC\tT\t50\tPASS\t.\tGT\t0/1\n"
        "GL000221.1\t90\trs9100099\tC\tT\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    with PharmGKBAnnotator(cache) as pgx:
        res = run_analysis(vcf, VcfParser(), [pgx], build_override="GRCh38")
    loci = sorted(a.locus for a in res.annotations if a.locus is not None)
    assert loci == [("GL000220.1", 70), ("GL000221.1", 90)]

    # 2. Direct _restore_unplaced_coordinates: record_key, carried_alleles, ambiguous.
    o1 = Variant("rs9", "GL000220.1", 70, "C", "T", ref="C", input_alt="T")
    o2 = Variant("rs9", "GL000221.1", 90, "A", "G", ref="A", input_alt="G")
    a_rk = Annotation(
        source="pharmgkb",
        rsid="rs9",
        significance="pharmgkb_loe_1a",
        category="pharma",
        magnitude=9.0,
        description="rk",
        attribution="ClinPGx",
        genotype_match="C/T",
        record_key=("", 0, "C", "T"),
        locus=("", 0),
    )
    a_ca = Annotation(
        source="pharmgkb",
        rsid="rs9",
        significance="pharmgkb_loe_1a",
        category="pharma",
        magnitude=9.0,
        description="ca",
        attribution="ClinPGx",
        genotype_match="A/G",
        carried_alleles=("A", "G"),
        locus=("", 0),
    )
    a_amb = Annotation(
        source="pharmgkb",
        rsid="rs9",
        significance="pharmgkb_loe_1a",
        category="pharma",
        magnitude=9.0,
        description="amb",
        attribution="ClinPGx",
        genotype_match="C/T",
        locus=("", 0),
    )
    _restore_unplaced_coordinates([a_rk, a_ca, a_amb], [o1, o2])
    assert a_rk.locus == ("GL000220.1", 70)
    assert a_rk.record_key == ("GL000220.1", 70, "C", "T")
    assert a_ca.locus == ("GL000221.1", 90)
    assert a_amb.locus == ("", 0)


def test_reference_fallback_batch_scope_checks_cache_generation_once_per_batch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """PharmGKB and SNPedia batch_annotate check ClinVar cache_generation() once per batch."""
    from allelix.annotators.reference_fallback import ReferenceCarriedFallback
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator
    from allelix.annotators.snpedia import SNPediaAnnotator
    from allelix.databases._versions import SNPEDIA_PARSER_VERSION
    from allelix.databases.snpedia_parser import _STRUCTURED_SCHEMA as SNPEDIA_SCHEMA
    from allelix.models import Variant

    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_clinvar(cache, [], build="GRCh38")
    _seed_pharmgkb(
        cache,
        [
            (
                f"rs88800{i}",
                "CT",
                "CYP2C19",
                "clopidogrel",
                "Efficacy",
                "Efficacy",
                "Effect",
                "1A",
                10.0,
                f"PA{i}",
                "Decreased",
                "decreased",
                0,
            )
            for i in range(5)
        ],
    )
    with contextlib.closing(sqlite3.connect(cache / "snpedia.sqlite")) as conn:
        conn.executescript(SNPEDIA_SCHEMA)
        conn.executemany(
            "INSERT INTO snpedia_genotypes "
            "(rsid, allele1, allele2, magnitude, repute, summary, gene, orientation) "
            "VALUES (?, 'C', 'T', 3.0, 'Bad', 'Hit', 'GENE1', 'plus')",
            [(f"rs88800{i}",) for i in range(5)],
        )
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES ('snpedia', 'https://example.invalid', '2026-01', '2026-01-01', 5, ?)",
            (f"pv:{SNPEDIA_PARSER_VERSION}",),
        )
        conn.commit()
    batch = [
        Variant(f"rs88800{i}", "1", 1000 + i, "C", "T", build="GRCh38", ref="C") for i in range(5)
    ]
    with (
        ClinVarAnnotator(cache) as cv,
        RsidIdentityAnnotator(cache) as ident,
        GnomadAnnotator(cache) as gn,
    ):
        calls = 0
        orig_gen = cv.cache_generation

        def _spy_gen() -> int:
            nonlocal calls
            calls += 1
            return orig_gen()

        monkeypatch.setattr(cv, "cache_generation", _spy_gen)
        fb = ReferenceCarriedFallback(cv, ident, gn)
        with (
            PharmGKBAnnotator(
                cache,
                clinvar_ref_provider=fb.reference_at,
                normal_allele_provider=fb.normal_allele_for,
                reference_prefetch=fb.prefetch,
            ) as pgx,
            SNPediaAnnotator(
                cache,
                clinvar_ref_provider=fb.reference_at,
                normal_allele_provider=fb.normal_allele_for,
                reference_prefetch=fb.prefetch,
            ) as snp,
        ):
            pgx_hits = list(pgx.batch_annotate(batch))
            assert len(pgx_hits) == 5
            # First batch calls cache_generation() once on batch_scope entry + once in reads_build.
            assert calls <= 2
            calls = 0
            snp_hits = list(snp.batch_annotate(batch))
            assert len(snp_hits) == 5
            # Second batch has _reads[GRCh38] memoized, so cache_generation() runs once.
            assert calls == 1
            # Standalone call outside batch_scope still checks cache_generation() live.
            calls = 0
            fb.reference_at("rs888000", "GRCh38", ("1", 1000))
            assert calls == 1
