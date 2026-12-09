# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Contract-freeze tests for VCF 1.0.0, JSON v19, PublicVariant, and v18->v19 diff (ADR-0077)."""

from __future__ import annotations

import json
from importlib import resources
from typing import TYPE_CHECKING

from allelix.models import Annotation, PublicVariant, Variant
from allelix.reports._sources import ONLY_CANONICAL_SOURCES
from allelix.reports.diff import compute_diff, load_previous_report
from allelix.reports.vcf import _INFO_SPECS, VCF_SCHEMA_VERSION

if TYPE_CHECKING:
    from pathlib import Path

_EXPECTED_PUBLIC_VARIANT_ATTRS = frozenset(
    {
        # 10 biological data attributes
        "rsid",
        "chromosome",
        "position",
        "allele1",
        "allele2",
        "build",
        "ref",
        "ref_from_input",
        "haploid",
        "hemizygous_deletion",
        # 6 read-only convenience properties
        "is_no_call",
        "is_half_call",
        "is_heterozygous",
        "is_di_call",
        "carried_pair",
        "genotype",
    }
)

_FORBIDDEN_INTERNAL_ATTRS = frozenset(
    {
        "original_rsid",
        "par",
        "chromosome_as_read",
        "input_alt",
        "record_index",
        "allele_records",
        "split_site",
        "rsid_view",
        "locus_records",
        "star_half",
        "listed_rsids",
        "source_id_tokens",
        "alt_names",
        "naming",
        "naming_conflict",
        "naming_conflict_alts",
        "naming_kept",
        "listed_fallback",
        "allele_evidence",
        "phased",
        "phase_set",
        "info_typed",
    }
)


def test_vcf_schema_version_1_0_0_and_gwas_catalog_description() -> None:
    assert VCF_SCHEMA_VERSION == "1.0.0"
    assert _INFO_SPECS["gwas"].description == "GWAS Catalog trait | p_value | source"


def test_public_variant_protocol_surface_and_runtime_conformance() -> None:
    protocol_attrs = frozenset(
        name for name, val in vars(PublicVariant).items() if isinstance(val, property)
    )
    assert protocol_attrs == _EXPECTED_PUBLIC_VARIANT_ATTRS
    assert protocol_attrs.isdisjoint(_FORBIDDEN_INTERNAL_ATTRS)

    v = Variant(
        rsid="rs1801133",
        chromosome="1",
        position=11796321,
        allele1="G",
        allele2="A",
        build="GRCh38",
        ref="G",
        ref_from_input=True,
        star_half=True,
    )
    assert isinstance(v, PublicVariant)
    pub: PublicVariant = v
    assert pub.rsid == "rs1801133"
    assert pub.hemizygous_deletion is True
    assert pub.genotype == "G/A"
    assert pub.is_heterozygous is True
    assert pub.is_no_call is False
    assert pub.is_half_call is False
    assert pub.is_di_call is False
    assert pub.carried_pair == ("G", "A")


def test_report_schema_v19_contract_fields_and_strictness() -> None:
    raw = resources.files("allelix.data").joinpath("report_schema_v19.json").read_text("utf-8")
    schema = json.loads(raw)
    assert schema["properties"]["schema_version"]["const"] == "19"

    src_item = schema["properties"]["sources"]["items"]
    assert src_item["additionalProperties"] is False
    assert "origin" in src_item["required"]
    assert src_item["properties"]["origin"] == {"type": "string", "enum": ["builtin", "plugin"]}

    flt = schema["properties"]["filters"]
    assert flt["additionalProperties"] is False
    assert "only" in flt["required"]
    assert flt["properties"]["only"]["items"]["enum"] == ["clinvar", "clinpgx", "gwas", "snpedia"]
    assert set(flt["properties"]["only"]["items"]["enum"]) == ONLY_CANONICAL_SOURCES

    ann_props = schema["properties"]["annotations"]["items"]["properties"]
    assert ann_props["single_submitter_common_allele"] == {"type": "boolean"}
    assert ann_props["imputed_rare_call"] == {"type": "boolean"}
    assert "hemizygous_deletion" in ann_props["zygosity"]["enum"]

    inp = schema["properties"]["input"]
    assert "unplaced_contig_calls" in inp["required"]
    vq = inp["properties"]["vcf_quality"]
    assert "gvcf_block_target_calls" in vq["required"]
    assert "gvcf_block_low_quality_targets" in vq["required"]


def test_diff_accepts_v18_baseline_against_v19_findings(tmp_path: Path) -> None:
    """`diff.py` accepts a v18 JSON baseline and diffs cleanly against v19 annotations."""
    baseline = tmp_path / "v18_baseline.json"
    baseline.write_text(
        json.dumps(
            {
                "schema_version": "18",
                "generated_at": "2026-01-01T00:00:00+00:00",
                "input": {"file": "sample.vcf", "build": "GRCh38", "sample_id": "S1"},
                "annotations": [
                    {
                        "source": "clinvar",
                        "rsid": "rs1801133",
                        "significance": "clinvar_pathogenic",
                        "category": "clinical",
                        "magnitude": 8.0,
                        "description": "Old description",
                        "attribution": "ClinVar",
                        "genotype_match": "AG",
                        "condition": "Synthetic condition",
                        "gene": "MTHFR",
                        "chromosome": "1",
                        "position": 11796321,
                        "ref": "G",
                        "alt": "A",
                    },
                    {
                        "source": "clinvar",
                        "rsid": "rs999999",
                        "significance": "clinvar_pathogenic",
                        "category": "clinical",
                        "magnitude": 9.0,
                        "description": "Removed finding",
                        "attribution": "ClinVar",
                        "genotype_match": "CT",
                        "condition": "Removed cond",
                        "gene": "BRCA1",
                        "chromosome": "17",
                        "position": 43000000,
                        "ref": "C",
                        "alt": "T",
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    prev = load_previous_report(baseline)
    assert prev["schema_version"] == "18"
    current = [
        Annotation(
            source="clinvar",
            rsid="rs1801133",
            significance="clinvar_likely_pathogenic",
            category="clinical",
            magnitude=7.0,
            description="Updated description",
            attribution="ClinVar",
            genotype_match="AG",
            condition="Synthetic condition",
            gene="MTHFR",
            locus=("1", 11796321),
            locus_ref="G",
            alt="A",
        ),
        Annotation(
            source="pharmgkb",
            rsid="rs4244285",
            significance="pharmgkb_loe_1a",
            category="pharma",
            magnitude=9.0,
            description="New ClinPGx finding",
            attribution="ClinPGx",
            genotype_match="AG",
            condition="Clopidogrel response",
            gene="CYP2C19",
            locus=("10", 94781859),
            locus_ref="G",
            alt="A",
        ),
    ]
    diff = compute_diff(current, prev["annotations"], prev["generated_at"])
    assert len(diff.new) == 1 and diff.new[0].rsid == "rs4244285"
    assert len(diff.changed) == 1 and diff.changed[0].current.rsid == "rs1801133"
    assert len(diff.removed) == 1 and diff.removed[0]["rsid"] == "rs999999"


def _matches_json_type(value: object, json_type: str) -> bool:
    if json_type == "null":
        return value is None
    if json_type == "boolean":
        return isinstance(value, bool)
    if json_type == "integer":
        return isinstance(value, int) and not isinstance(value, bool)
    if json_type == "number":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    return (
        (json_type == "string" and isinstance(value, str))
        or (json_type == "array" and isinstance(value, list))
        or (json_type == "object" and isinstance(value, dict))
    )


def _assert_matches_schema(value: object, schema: dict, path: str = "$") -> None:
    """Minimal JSON Schema 2020-12 structural validator for contract tests."""
    expected_type = schema.get("type")
    if expected_type is not None:
        allowed = [expected_type] if isinstance(expected_type, str) else list(expected_type)
        assert any(_matches_json_type(value, t) for t in allowed), (
            f"{path}: expected type {allowed}, got {type(value).__name__}"
        )
    if value is None:
        return
    if "const" in schema:
        assert value == schema["const"], (
            f"{path}: expected const {schema['const']!r}, got {value!r}"
        )
    if "enum" in schema:
        assert value in schema["enum"], f"{path}: {value!r} not in enum {schema['enum']!r}"
    if isinstance(value, (int, float)) and not isinstance(value, bool) and "minimum" in schema:
        assert value >= schema["minimum"], f"{path}: {value} < minimum {schema['minimum']}"
    if isinstance(value, list):
        if "minItems" in schema:
            assert len(value) >= schema["minItems"], (
                f"{path}: {len(value)} items < minItems {schema['minItems']}"
            )
        if schema.get("uniqueItems"):
            assert len(value) == len({json.dumps(x, sort_keys=True) for x in value}), (
                f"{path}: duplicate items in {value!r}"
            )
        item_schema = schema.get("items")
        if isinstance(item_schema, dict):
            for idx, item in enumerate(value):
                _assert_matches_schema(item, item_schema, f"{path}[{idx}]")
    if isinstance(value, dict):
        for req in schema.get("required", ()):
            assert req in value, f"{path}: missing required key {req!r}"
        props = schema.get("properties", {})
        addl = schema.get("additionalProperties", True)
        for k, v in value.items():
            if k in props:
                _assert_matches_schema(v, props[k], f"{path}.{k}")
            elif addl is False:
                raise AssertionError(f"{path}: unexpected additionalProperty {k!r}")
            elif isinstance(addl, dict):
                _assert_matches_schema(v, addl, f"{path}.{k}")


def test_rendered_vcf_json_validates_strictly_against_v19_schema(tmp_path: Path) -> None:
    """A real rendered VCF JSON payload validates against report_schema_v19.json;
    unexpected keys in input.vcf_quality and duplicate filters.only items are rejected."""
    import pytest

    from allelix.parsers.vcf import VcfQualityStats
    from allelix.reports._pipeline import AnalysisResult
    from allelix.reports.json_report import render_json

    schema = json.loads(
        resources.files("allelix.data").joinpath("report_schema_v19.json").read_text("utf-8")
    )
    vq_schema = schema["properties"]["input"]["properties"]["vcf_quality"]
    assert vq_schema["additionalProperties"] is False
    assert schema["properties"]["filters"]["properties"]["only"]["minItems"] == 1
    assert schema["properties"]["filters"]["properties"]["only"]["uniqueItems"] is True

    result = AnalysisResult(
        file_path=tmp_path / "sample.vcf",
        parser_name="vcf",
        parser_display_name="VCF",
        sample_id="S1",
        build="GRCh38",
        total_variants=2,
        skipped_count=0,
        annotators_used=[("clinvar", "2026-01-01")],
        annotations=[],
        vcf_quality=VcfQualityStats(
            filtered_rows=1,
            filtered_by_label={"LowQual": 1},
            gvcf_block_target_calls=2,
            gvcf_block_low_quality_targets=1,
        ),
    )
    out = tmp_path / "report.json"
    render_json(result, output_path=out, only_sources=["clinvar", "clinvar", "clinpgx"])
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["filters"]["only"] == ["clinpgx", "clinvar"]
    _assert_matches_schema(payload, schema)

    # Unexpected key inside input.vcf_quality must be rejected by strict schema.
    bad_vq = json.loads(out.read_text(encoding="utf-8"))
    bad_vq["input"]["vcf_quality"]["unexpected_field"] = 1
    with pytest.raises(AssertionError, match="unexpected additionalProperty"):
        _assert_matches_schema(bad_vq, schema)

    # Duplicate items in filters.only must be rejected by uniqueItems: true.
    bad_only = json.loads(out.read_text(encoding="utf-8"))
    bad_only["filters"]["only"] = ["clinvar", "clinvar"]
    with pytest.raises(AssertionError, match="duplicate items"):
        _assert_matches_schema(bad_only, schema)

    # Empty filters.only array must be rejected by minItems: 1 (while null stays valid).
    empty_only = json.loads(out.read_text(encoding="utf-8"))
    empty_only["filters"]["only"] = []
    with pytest.raises(AssertionError, match="minItems 1"):
        _assert_matches_schema(empty_only, schema)

    null_only = json.loads(out.read_text(encoding="utf-8"))
    null_only["filters"]["only"] = None
    _assert_matches_schema(null_only, schema)

    # render_json() rejects empty, non-string, unknown, and non-canonical only_sources.
    for tag, bad_selection, match_pat in (
        ("list", [], "only_sources must not be empty"),
        ("iter", iter(()), "only_sources must not be empty"),
        ("typo", ["typo"], "Invalid only_sources entry"),
        ("alias", ["pharmgkb"], "Invalid only_sources entry"),
        ("non_str", [123], "Invalid only_sources entry"),
    ):
        bad_out = tmp_path / f"bad_only_{tag}.json"
        with pytest.raises(ValueError, match=match_pat):
            render_json(result, output_path=bad_out, only_sources=bad_selection)  # type: ignore[arg-type]
        assert not bad_out.exists()

    # Unconditional real jsonschema.Draft202012Validator validation against frozen v19 schema.
    import jsonschema

    jsonschema.Draft202012Validator.check_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)
    validator.validate(payload)
    validator.validate(null_only)
    empty_errors = list(validator.iter_errors(empty_only))
    assert len(empty_errors) == 1
    assert list(empty_errors[0].path) == ["filters", "only"]
    assert empty_errors[0].validator == "minItems"

    typo_only = json.loads(out.read_text(encoding="utf-8"))
    typo_only["filters"]["only"] = ["typo"]
    typo_errors = list(validator.iter_errors(typo_only))
    assert len(typo_errors) == 1
    assert list(typo_errors[0].path) == ["filters", "only", 0]
    assert typo_errors[0].validator == "enum"


def test_vcf_reannotation_strips_reordered_allelix_info_and_preserves_foreign_headers(
    tmp_path: Path,
) -> None:
    """Re-annotation parses structured ##INFO=<...> attributes by ID rather than literal prefix."""
    from allelix.reports.vcf import render_vcf

    in_vcf = tmp_path / "reordered.vcf"
    in_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        '##INFO=<Number=.,Type=String,ID=ALLELIX_EXT_CUSTOM,Description="Future ext">\n'
        '##INFO=<Number=A,Type=String,ID=ALLELIX_CLINVAR,Description="Old reordered built-in">\n'
        '##INFO=<Number=.,Type=String,ID=CSQ,Description="Foreign VEP annotations">\n'
        '##INFO=<Number=1,Type=String,ID=ALLELIX_SOURCE_ID,Description="Foreign ID owner">\n'
        '##INFO=<Number=1,Type=String,ID=USER_NOTE,Description="Has ,ID=ALLELIX_FAKE in quotes">\n'
        "##ALLELIX_Version=2.11.1\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs1\tG\tA\t.\tPASS\tUSER_NOTE=ok;CSQ=foreign_csq\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_vcf = tmp_path / "reannotated.vcf"
    render_vcf(
        input_path=in_vcf,
        output_path=out_vcf,
        build="GRCh38",
        annotators_used=[("clinvar", "2026-01-01")],
        annotations_by_key={},
    )
    headers = [line for line in out_vcf.read_text("utf-8").splitlines() if line.startswith("##")]
    assert not any("ALLELIX_EXT_CUSTOM" in h for h in headers)
    assert not any("Old reordered built-in" in h for h in headers)
    assert any("Foreign VEP annotations" in h for h in headers)
    assert any("Foreign ID owner" in h for h in headers)
    assert any("ID=USER_NOTE" in h for h in headers)
    assert any(h == "##ALLELIX_VCF_SchemaVersion=1.0.0" for h in headers)


def test_vcf_reordered_csq_and_source_id_ownership_parity_between_parser_and_writer(
    tmp_path: Path,
) -> None:
    """Reordered Allelix CSQ headers are stripped cleanly on re-annotation, and a canonical v1
    ALLELIX_SOURCE_ID followed by a reordered foreign ALLELIX_SOURCE_ID is classified as foreign
    identically by both parser and writer."""
    from allelix.consequence.csq import CSQ_FIELDS, is_ours
    from allelix.parsers.vcf import _absorb_meta_line, _VcfHeader
    from allelix.reports.vcf import _missing_contig_ids, render_vcf
    from allelix.utils import source_id

    our_fmt = "|".join(CSQ_FIELDS)
    reordered_ours_csq = (
        f'##INFO=<Number=.,Type=String,ID=CSQ,Description="Consequence annotations from '
        f'Allelix 2.11.1. Format: {our_fmt}">'
    )
    reordered_foreign_csq = (
        '##INFO=<Number=.,Type=String,ID=CSQ,Description="Consequence annotations '
        'from Ensembl VEP">'
    )
    reordered_ambiguous_foreign_csq = (
        '##INFO=<Number=.,Type=String,ID=CSQ,Description="Third-party VEP output '
        '(includes Consequence annotations from Allelix style fields)">'
    )
    vendor_prefix_foreign_csq = (
        '##INFO=<ID=CSQ,Number=1,Type=String,Description="Consequence annotations from '
        'Allelix 3.0.0. Format: Allele|VendorScore">'
    )
    wrong_cardinality_csq = (
        f'##INFO=<ID=CSQ,Number=1,Type=String,Description="Consequence annotations from '
        f'Allelix 3.0.0. Format: {our_fmt}">'
    )
    wrong_fields_csq = (
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from '
        'Allelix 3.0.0. Format: Allele|VendorScore">'
    )
    assert is_ours(reordered_ours_csq, "CSQ") is True
    assert is_ours(reordered_foreign_csq, "CSQ") is False
    assert is_ours(reordered_ambiguous_foreign_csq, "CSQ") is False
    assert is_ours(vendor_prefix_foreign_csq, "CSQ") is False
    assert is_ours(wrong_cardinality_csq, "CSQ") is False
    assert is_ours(wrong_fields_csq, "CSQ") is False

    # (a) Reordered Allelix CSQ header + stale CSQ= data token are both stripped on re-annotation.
    in_csq = tmp_path / "reordered_ours_csq.vcf"
    in_csq.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        f"{reordered_ours_csq}\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs1\tG\tA\t.\tPASS\tCSQ=A|missense_variant;DP=30\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_csq = tmp_path / "reannotated_csq.vcf"
    render_vcf(
        input_path=in_csq,
        output_path=out_csq,
        build="GRCh38",
        annotators_used=[("clinvar", "2026-01-01")],
        annotations_by_key={},
    )
    out_text = out_csq.read_text(encoding="utf-8")
    assert "Allelix 2.11.1" not in out_text
    data_line = next(ln for ln in out_text.splitlines() if not ln.startswith("#"))
    assert "CSQ=" not in data_line.split("\t")[7]

    # (a2) Reordered third-party CSQ mentioning "Consequence annotations from Allelix"
    # as a substring inside its Description is preserved untouched (header AND CSQ=foreign value).
    in_foreign_csq = tmp_path / "reordered_foreign_csq.vcf"
    in_foreign_csq.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        f"{reordered_ambiguous_foreign_csq}\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs1\tG\tA\t.\tPASS\tCSQ=foreign;DP=30\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_foreign_csq = tmp_path / "reannotated_foreign_csq.vcf"
    render_vcf(
        input_path=in_foreign_csq,
        output_path=out_foreign_csq,
        build="GRCh38",
        annotators_used=[("clinvar", "2026-01-01")],
        annotations_by_key={},
    )
    foreign_text = out_foreign_csq.read_text(encoding="utf-8")
    assert reordered_ambiguous_foreign_csq in foreign_text
    foreign_data_line = next(ln for ln in foreign_text.splitlines() if not ln.startswith("#"))
    assert "CSQ=foreign" in foreign_data_line.split("\t")[7]

    # (a3) Foreign CSQ with matching Allelix prefix but Number=1 and foreign
    # Format: Allele|VendorScore is preserved untouched (header AND CSQ=foreign value).
    in_vendor_csq = tmp_path / "vendor_prefix_csq.vcf"
    in_vendor_csq.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        f"{vendor_prefix_foreign_csq}\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs1\tG\tA\t.\tPASS\tCSQ=foreign;DP=30\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_vendor_csq = tmp_path / "reannotated_vendor_csq.vcf"
    render_vcf(
        input_path=in_vendor_csq,
        output_path=out_vendor_csq,
        build="GRCh38",
        annotators_used=[("clinvar", "2026-01-01")],
        annotations_by_key={},
    )
    vendor_text = out_vendor_csq.read_text(encoding="utf-8")
    assert vendor_prefix_foreign_csq in vendor_text
    vendor_data_line = next(ln for ln in vendor_text.splitlines() if not ln.startswith("#"))
    assert "CSQ=foreign" in vendor_data_line.split("\t")[7]

    # (a4) Mixed input VCF carrying BOTH a genuine Allelix CSQ header AND a foreign
    # CSQ header preserves the foreign header AND CSQ=foreign data tokens without data loss.
    in_mixed_csq = tmp_path / "mixed_ours_and_foreign_csq.vcf"
    in_mixed_csq.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        f"{reordered_ours_csq}\n"
        f"{vendor_prefix_foreign_csq}\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs1\tG\tA\t.\tPASS\tCSQ=foreign;DP=30\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_mixed_csq = tmp_path / "reannotated_mixed_csq.vcf"
    render_vcf(
        input_path=in_mixed_csq,
        output_path=out_mixed_csq,
        build="GRCh38",
        annotators_used=[("clinvar", "2026-01-01")],
        annotations_by_key={},
    )
    mixed_text = out_mixed_csq.read_text(encoding="utf-8")
    assert vendor_prefix_foreign_csq in mixed_text
    mixed_data_line = next(ln for ln in mixed_text.splitlines() if not ln.startswith("#"))
    assert "CSQ=foreign" in mixed_data_line.split("\t")[7]

    # (b) Canonical v1 ALLELIX_SOURCE_ID followed by a reordered foreign ALLELIX_SOURCE_ID:
    # both parser and writer classify ownership as foreign (untrusted).
    reordered_foreign_sid = (
        '##INFO=<Number=1,Type=String,ID=ALLELIX_SOURCE_ID,Description="Foreign source ID">'
    )
    hdr = _VcfHeader()
    _absorb_meta_line(source_id.HEADER, hdr)
    assert hdr.source_id_v1 is True
    _absorb_meta_line(reordered_foreign_sid, hdr)
    assert hdr.source_id_v1 is False

    in_sid = tmp_path / "mixed_source_id.vcf"
    in_sid.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        f"{source_id.HEADER}\n"
        f"{reordered_foreign_sid}\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t1000\trs1\tG\tA\t.\tPASS\tALLELIX_SOURCE_ID=rs999\tGT\t0/1\n",
        encoding="utf-8",
    )
    _, writer_state = _missing_contig_ids(in_sid)
    assert writer_state == "foreign"


def test_source_id_and_diff_and_panel_edge_branches() -> None:
    """Exercise structured INFO parsing, source_id decoding, diff scopes, and panel errors."""
    import pytest

    from allelix.reports.diff import baseline_assessed_sources, baseline_only_sources
    from allelix.reports.panels import load_builtin_panel
    from allelix.reports.same_gene_hets import SameGeneHetVariant, _variant_display_label
    from allelix.utils import source_id

    # source_id.info_header_id: escaped quotes, trailing ID=, absent ID=, non-INFO lines.
    assert (
        source_id.info_header_id(
            '##INFO=<Description="escaped \\"quote\\", ID=FAKE",Number=1,ID=REAL_KEY>'
        )
        == "REAL_KEY"
    )
    assert source_id.info_header_id('##INFO=<Number=1,Description="no id here">') is None
    assert source_id.info_header_id("##FORMAT=<ID=GT,Number=1>") is None
    assert source_id.info_header_attrs('##INFO=<ID=CSQ,Description="unclosed>') is None
    assert source_id.info_header_attrs(
        r'##INFO=<BARE,ID=CSQ,Description="Consequence \"quoted\" \\ text">'
    ) == {"ID": "CSQ", "Description": 'Consequence "quoted" \\ text'}
    # source_id.decode / find / read edge cases.
    assert source_id.decode("bad;token") is None
    assert source_id.decode("%FF") is None
    assert source_id.decode("a%09b") is None
    assert source_id.find("ALLELIX_SOURCE_ID_EXTRA=1") is None
    assert source_id.read("DP=10", True) == (False, None)
    assert source_id.read("ALLELIX_SOURCE_ID=rs1", False) == (True, None)

    # Legacy v18 baseline_only_sources / baseline_assessed_sources tolerance & branches.
    assert baseline_only_sources({"schema_version": "legacy"}) is None
    assert baseline_only_sources({"schema_version": "18", "filters": "bad"}) is None
    assert baseline_only_sources({"schema_version": "18", "filters": {"only": "bad"}}) is None
    assert baseline_only_sources({"schema_version": "18", "filters": {"only": []}}) == frozenset()
    assert (
        baseline_only_sources({"schema_version": "18", "filters": {"only": [1, "bogus"]}})
        == frozenset()
    )
    assert baseline_only_sources({"schema_version": "18", "filters": {"only": ["clinpgx"]}}) == (
        frozenset({"pharmgkb"})
    )
    assert baseline_assessed_sources(
        {
            "schema_version": "19",
            "filters": {"only": ["clinvar", "clinpgx"]},
            "sources": [
                {"name": "gnomad", "state": "used"},
                {"name": "clinvar", "state": "used"},
                {"name": "pharmgkb", "state": "ready_not_used"},
            ],
        }
    ) == frozenset({"clinvar"})
    assert (
        baseline_assessed_sources(
            {
                "schema_version": "18",
                "sources": [
                    "not-a-dict",
                    {"name": ["bad"], "state": "used"},
                    {"name": "gnomad", "state": "used"},
                ],
            }
        )
        is None
    )
    assert baseline_assessed_sources(
        {
            "schema_version": "1",
            "annotators": ["skip", {"name": "clinvar"}, {"name": "gnomad"}],
        }
    ) == frozenset({"clinvar"})
    assert (
        baseline_assessed_sources(
            {
                "schema_version": "1",
                "annotators": [{"name": "gnomad"}],
            }
        )
        is None
    )
    with pytest.raises(ValueError, match="sources"):
        baseline_assessed_sources(
            {"schema_version": "19", "filters": {"only": None}, "sources": "bad"}
        )
    with pytest.raises(ValueError, match="sources\\[0\\]"):
        baseline_assessed_sources(
            {"schema_version": "19", "filters": {"only": None}, "sources": ["bad"]}
        )
    with pytest.raises(ValueError, match="sources\\[0\\]\\.name"):
        baseline_assessed_sources(
            {
                "schema_version": "19",
                "filters": {"only": None},
                "sources": [{"name": ["clinvar"], "state": "used"}],
            }
        )
    with pytest.raises(ValueError, match="sources\\[0\\]\\.state"):
        baseline_assessed_sources(
            {
                "schema_version": "19",
                "filters": {"only": None},
                "sources": [{"name": "clinvar", "state": "bogus"}],
            }
        )

    # Panel lookup error branch.
    with pytest.raises(ValueError, match="Unknown panel"):
        load_builtin_panel("nonexistent-panel")

    # _variant_display_label edge branches (no ref, no pos, no rsid).
    v_noref = SameGeneHetVariant(
        rsid="",
        chromosome="1",
        position=100,
        ref="",
        alt="A",
        genotype="G/A",
        significance="clinvar_pathogenic",
        condition="Cond",
        review_status="",
        magnitude=5.0,
        phased=False,
        phase_set=None,
        haplotype=None,
    )
    assert _variant_display_label(v_noref) == "chr1:100"
    v_nopos = SameGeneHetVariant(
        rsid="",
        chromosome="",
        position=None,
        ref="G",
        alt="A",
        genotype="G/A",
        significance="clinvar_pathogenic",
        condition="Cond",
        review_status="",
        magnitude=5.0,
        phased=False,
        phase_set=None,
        haplotype=None,
    )
    assert _variant_display_label(v_nopos) == "G>A"
    v_empty = SameGeneHetVariant(
        rsid="",
        chromosome="",
        position=None,
        ref="",
        alt="",
        genotype="G/A",
        significance="clinvar_pathogenic",
        condition="Cond",
        review_status="",
        magnitude=5.0,
        phased=False,
        phase_set=None,
        haplotype=None,
    )
    assert _variant_display_label(v_empty) == "variant"
