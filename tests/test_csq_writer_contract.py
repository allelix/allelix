"""CSQ preserves record alleles, transcript identity and foreign annotations.

Only synthetic caches and VCFs are used. The loader transport helper is
shipped alongside this file; no production serializer supplies expectations.
"""

import contextlib
import json
import re
import sqlite3
from dataclasses import replace

import pytest
from click.testing import CliRunner
from test_transcript_download_integrity import _api, _close, _new, _payloads, _transport

FIELDS = [
    "Allele",
    "Consequence",
    "IMPACT",
    "SYMBOL",
    "Gene",
    "Feature_type",
    "Feature",
    "BIOTYPE",
    "EXON",
    "INTRON",
    "HGVSc",
    "HGVSp",
    "cDNA_position",
    "CDS_position",
    "Protein_position",
    "Amino_acids",
    "Codons",
    "Existing_variation",
    "ALLELE_NUM",
    "DISTANCE",
    "STRAND",
    "FLAGS",
    "SYMBOL_SOURCE",
    "HGNC_ID",
    "CANONICAL",
    "MANE_SELECT",
    "MANE_PLUS_CLINICAL",
    "CLIN_SIG",
    "gnomADe_AF",
    "gnomADe_AFR_AF",
    "gnomADe_AMR_AF",
    "gnomADe_ASJ_AF",
    "gnomADe_EAS_AF",
    "gnomADe_FIN_AF",
    "gnomADe_NFE_AF",
    "gnomADe_SAS_AF",
    "MAX_AF",
    "MAX_AF_POPS",
    "CADD_PHRED",
    "am_class",
    "am_pathogenicity",
    "am_transcript_id",
    "am_uniprot_id",
    "am_protein_variant",
]
RS_A, RS_C = "rs880280901", "rs880280902"
SELECT, PLUS = "ENST00000888001.1", "ENST00000888002.2"
REFSEQ_SELECT, REFSEQ_PLUS = "NM_00888001.1", "NM_00888002.2"
HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n"


class Genome:
    def sequence(self, chrom, start, end):
        coding = "ATGGAATAA"
        return "".join(coding[p - 101] if 101 <= p <= 109 else "C" for p in range(start, end + 1))


def _transcripts(symbol="SYNTHETIC"):
    from allelix.consequence.model import Exon, Transcript

    selected = Transcript(
        SELECT,
        "ENSG00000888001.1",
        symbol,
        "1",
        1,
        (Exon(1, 101, 109),),
        cds_start=101,
        cds_end=109,
        refseq=REFSEQ_SELECT,
        hgnc_id="HGNC:888001",
        protein="ENSP00000888001.1",
    )
    plus = replace(
        selected,
        transcript=PLUS,
        refseq=REFSEQ_PLUS,
        protein="ENSP00000888002.2",
        mane_status="MANE_Plus_Clinical",
    )
    return [plus, selected]  # Deliberately not Feature order.


def _clinical(data, build):
    from allelix.annotators.clinvar import clinvar_db_filename, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.rsid_identity_loader import write_identity_db
    from allelix.databases.schema import CLINVAR_SCHEMA

    with contextlib.closing(sqlite3.connect(data / clinvar_db_filename(build))) as conn, conn:
        conn.executescript(CLINVAR_SCHEMA)
        for allele_id, rsid, alt, sig in (
            (888001, RS_A, "A", "Pathogenic"),
            (888002, RS_C, "C", "Benign"),
        ):
            conn.execute(
                "INSERT INTO clinvar_variants (rsid, chromosome, position, ref, alt,"
                " clinical_significance, aggregate, condition, gene, review_status, allele_id,"
                " submitters_same, submitters_total, outside_aggregate)"
                " VALUES (?, '1', 104, 'G', ?, ?, ?, 'Synthetic', 'SYNTHETIC',"
                " 'criteria provided, single submitter', ?, 1, 1, 0)",
                (rsid, alt, sig, sig, allele_id),
            )
        conn.execute(
            "INSERT INTO database_versions (name, source_url, version, downloaded_at,"
            " record_count, local_version_tag) VALUES (?, 'synthetic', 'synthetic',"
            " '2026-01-01', 2, ?)",
            (clinvar_record_name(build), f"iv:{CLINVAR_INTERPRETER_VERSION}"),
        )
    write_identity_db(
        [
            (RS_A, "1", 104, "G", "A", 104, "G", "A", 0),
            (RS_C, "1", 104, "G", "C", 104, "G", "C", 0),
        ],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="synthetic",
        downloaded_at="2026-01-01",
    )


def _data(tmp_path, monkeypatch, build, symbol="SYNTHETIC", *, transcripts=None):
    loader, annotator = _api()
    data = tmp_path / "data"
    data.mkdir()
    payloads = _payloads(
        tmp_path / "source",
        build,
        "synthetic",
        transcripts=_transcripts(symbol) if transcripts is None else transcripts,
        genome=Genome(),
    )
    _transport(monkeypatch, loader, annotator, payloads, build, [])
    subject = _new(annotator, data, build)
    try:
        subject.setup()
        assert subject.is_ready(), "The synthetic transcript pair must be ready"
    finally:
        _close(subject)
    _clinical(data, build)
    return data


def _line(alt="A,C", gt="1/2", filt="PASS", info=".", fmt="GT", pos=104, ref="G", rsid="."):
    return f"1\t{pos}\t{rsid}\t{ref}\t{alt}\t.\t{filt}\t{info}\t{fmt}\t{gt}"


def _run(root, data, build, rows=None, *, meta="", source=None):
    from allelix.cli import main

    root.mkdir()
    if source is None:
        source = root / "input.vcf"
        # A valid unrelated record prevents quality/ref/no-call-only refusal
        # from masking the writer behavior of the target record.
        sentinel = _line(alt="G", pos=108, ref="A", gt="0/1")
        source.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">\n'
            '##FILTER=<ID=LowQual,Description="Synthetic rejection">\n'
            + meta
            + HEADER
            + "\n".join([*(rows or [_line()]), sentinel])
            + "\n"
        )
    output, report = root / "annotated.vcf", root / "report.json"
    result = CliRunner().invoke(
        main,
        [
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
            str(report),
            "--vcf-out",
            str(output),
        ],
    )
    assert result.exit_code == 0, (result.output, repr(result.exception))
    text = output.read_text()
    record_rows = [line.split("\t") for line in text.splitlines() if line and line[0] != "#"]
    return text, record_rows, json.loads(report.read_text()), output


def _entries(text, row, key="CSQ"):
    declarations = [line for line in text.splitlines() if line.startswith(f"##INFO=<ID={key},")]
    assert len(declarations) == 1, f"Expected exactly one {key} declaration"
    declaration = declarations[0]
    assert "Number=.,Type=String," in declaration
    assert "Consequence annotations from Allelix" in declaration
    match = re.search(r'Format: ([^"\n]+)', declaration)
    assert match and match.group(1).split("|") == FIELDS
    tokens = [token.split("=", 1)[1] for token in row[7].split(";") if token.startswith(key + "=")]
    assert len(tokens) == 1, f"Expected one {key} value on the target record"
    entries = []
    for entry in tokens[0].split(","):
        values = entry.split("|")
        assert len(values) == len(FIELDS), "Escaping or trailing empty fields broke the CSQ shape"
        entries.append(dict(zip(FIELDS, values, strict=True)))
    return entries


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_csq_declares_schema_sources_and_each_alts_own_transcript_and_name(
    tmp_path, monkeypatch, build
):
    data = _data(tmp_path, monkeypatch, build)
    text, rows, report, _ = _run(tmp_path / "run", data, build)
    assert "##ALLELIX_VCF_SchemaVersion=0.8.0\n" in text
    assert report["schema_version"] == "18"
    source = (
        "Name=MANE,Version=1.5,Build=GRCh38,Sets=MANE_Select;MANE_Plus_Clinical"
        if build == "GRCh38"
        else "Name=MANE_lift37,Version=1.5,Source=GENCODE_50lift37,Build=GRCh37"
    )
    assert f"##ALLELIX_CSQ_Transcripts=<{source}>" in text
    entries = _entries(text, rows[0])
    assert [(e["ALLELE_NUM"], e["Feature"]) for e in entries] == [
        ("1", SELECT),
        ("1", PLUS),
        ("2", SELECT),
        ("2", PLUS),
    ]
    for e in entries:
        first = e["ALLELE_NUM"] == "1"
        assert (e["Allele"], e["Existing_variation"], e["CLIN_SIG"]) == (
            ("A", RS_A, "pathogenic") if first else ("C", RS_C, "benign")
        )
        assert e["Feature_type"] == "Transcript"
        assert e["Consequence"] == "missense_variant" and e["IMPACT"] == "MODERATE"
        assert e["STRAND"] == "1" and e["SYMBOL_SOURCE"] == "HGNC"
        select = e["Feature"] == SELECT
        assert e["CANONICAL"] == ("YES" if select else "")
        assert e["MANE_SELECT"] == (REFSEQ_SELECT if select else "")
        assert e["MANE_PLUS_CLINICAL"] == ("" if select else REFSEQ_PLUS)
        assert e["HGVSp"].endswith("p.Glu2Lys" if first else "p.Glu2Gln")
        assert all(e[field] == "" for field in FIELDS[28:]), (
            "Unavailable enrichment must stay empty"
        )


@pytest.mark.parametrize(
    "gt,filt,fmt",
    [
        ("0/0", "PASS", "GT"),
        ("./.", "PASS", "GT"),
        ("0/1", "PASS", "GT"),
        ("1/.", "PASS", "GT"),
        ("1/2", "LowQual", "GT"),
        ("1/2:LowQual", "PASS", "GT:FT"),
    ],
)
def test_csq_ignores_genotype_and_filters_without_changing_them(
    tmp_path, monkeypatch, gt, filt, fmt
):
    data = _data(tmp_path, monkeypatch, "GRCh38")
    _enrichment(data)
    baseline, baseline_rows, _, _ = _run(tmp_path / "called", data, "GRCh38")
    expected = _entries(baseline, baseline_rows[0])
    assert all(e["gnomADe_AF"] and e["CADD_PHRED"] for e in expected)
    assert sum(bool(e["am_pathogenicity"]) for e in expected) == 2
    raw = _line(gt=gt, filt=filt, fmt=fmt)
    text, rows, _, _ = _run(tmp_path / "target", data, "GRCh38", [raw])
    assert _entries(text, rows[0]) == expected
    original = raw.split("\t")
    assert rows[0][:2] == original[:2]
    assert rows[0][3:7] == original[3:7]
    assert rows[0][8:] == original[8:]


@pytest.mark.parametrize(
    "alts,gt,index,allele",
    [
        ("*,A", "2/2", "2", "A"),
        ("A,*", "1/1", "1", "A"),
        ("<NON_REF>,C", "2/2", "2", "C"),
        ("C,<NON_REF>", "1/1", "1", "C"),
    ],
)
def test_skipped_alt_slots_never_renumber_real_alleles(
    tmp_path, monkeypatch, alts, gt, index, allele
):
    data = _data(tmp_path, monkeypatch, "GRCh38")
    text, rows, _, _ = _run(tmp_path / "run", data, "GRCh38", [_line(alt=alts, gt=gt)])
    entries = _entries(text, rows[0])
    assert [(e["Allele"], e["ALLELE_NUM"]) for e in entries] == [(allele, index)] * 2


@pytest.mark.parametrize("foreign", [False, True])
def test_reannotation_replaces_ours_and_preserves_foreign_csq_exactly(
    tmp_path, monkeypatch, foreign
):
    data = _data(tmp_path, monkeypatch, "GRCh38")
    header = '##INFO=<ID=CSQ,Number=.,Type=String,Description="Foreign. Format: Allele|SYMBOL">\n'
    foreign_value = "A|KEEP%3Bforeign,C|UNCHANGED"
    meta = header if foreign else ""
    raw = _line(info=f"CSQ={foreign_value};KEEP=literal" if foreign else "KEEP=literal")
    text, rows, _, output = _run(tmp_path / "first", data, "GRCh38", [raw], meta=meta)
    key = "ALLELIX_CSQ" if foreign else "CSQ"
    first = _entries(text, rows[0], key)
    # Replace one computed field with a recognizable stale marker to prove
    # the next pass recomputes rather than simply preserving its own data.
    stale = output.with_name("stale.vcf")
    stale.write_text(text.replace("missense_variant", "STALE_ENTRY"))
    second, second_rows, _, _ = _run(tmp_path / "second", data, "GRCh38", source=stale)
    assert _entries(second, second_rows[0], key) == first
    assert "STALE_ENTRY" not in second
    for contents, record in ((text, rows[0]), (second, second_rows[0])):
        assert "KEEP=literal" in record[7].split(";")
        if foreign:
            assert header.strip() in contents.splitlines()
            assert f"CSQ={foreign_value}" in record[7].split(";")


def test_delimiters_are_escaped_and_synonymous_equals_is_encoded_once(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch, "GRCh38", symbol="A,B;C=D|E F")
    text, rows, _, _ = _run(
        tmp_path / "run", data, "GRCh38", [_line(pos=106, ref="A", alt="G", gt="0/1")]
    )
    entries = _entries(text, rows[0])
    assert len(entries) == 2
    for e in entries:
        assert e["SYMBOL"] == "A%2CB%3BC%3DD%7CE_F"
        assert e["Consequence"] == "synonymous_variant"
        assert e["HGVSp"].endswith("p.Glu2%3D")
        assert "%253D" not in e["HGVSp"]


@pytest.mark.parametrize("pos,ref,alt", [(104, "C", "A"), (8000, "C", "A"), (104, "G", "<DEL>")])
def test_mismatched_reference_absent_transcript_or_symbolic_alt_has_no_csq(
    tmp_path, monkeypatch, pos, ref, alt
):
    data = _data(tmp_path, monkeypatch, "GRCh38")
    text, rows, _, _ = _run(
        tmp_path / "run", data, "GRCh38", [_line(pos=pos, ref=ref, alt=alt, gt="0/1")]
    )
    assert not any(token.startswith(("CSQ=", "ALLELIX_CSQ=")) for token in rows[0][7].split(";"))
    assert len(_entries(text, rows[1])) == 2, "The valid control must still be annotated"


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("reverse", [False, True])
def test_split_exact_pair_csq_keeps_each_records_own_alt_name(
    tmp_path, monkeypatch, build, reverse
):
    data = _data(tmp_path, monkeypatch, build)
    records = [_line(alt="A", gt="1/.", rsid=RS_A), _line(alt="C", gt="./1", rsid=RS_C)]
    if reverse:
        records.reverse()
    text, rows, _, _ = _run(tmp_path / "run", data, build, records)
    for row in rows[:2]:
        expected = RS_A if row[4] == "A" else RS_C
        entries = _entries(text, row)
        assert [(e["Allele"], e["Existing_variation"], e["ALLELE_NUM"]) for e in entries] == [
            (row[4], expected, "1"),
            (row[4], expected, "1"),
        ]


def test_unbound_alt_does_not_borrow_the_other_alts_name(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch, "GRCh38")
    text, rows, _, _ = _run(tmp_path / "run", data, "GRCh38", [_line(alt="A,T")])
    entries = _entries(text, rows[0])
    assert [(e["Allele"], e["Existing_variation"]) for e in entries] == [
        ("A", RS_A),
        ("A", RS_A),
        ("T", ""),
        ("T", ""),
    ]


def _enrichment(data, position=104, *, cadd_enabled=True):
    from allelix.databases._versions import (
        ALPHAMISSENSE_SCHEMA_VERSION,
        CADD_SCHEMA_VERSION,
        GNOMAD_SCHEMA_VERSION,
    )
    from allelix.databases.schema import ALPHAMISSENSE_SCHEMA, CADD_SCHEMA, GNOMAD_SCHEMA

    if cadd_enabled:
        (data / "config.toml").write_text("[sources]\ncadd = true\n")
    for name, schema, version in (
        ("gnomad", GNOMAD_SCHEMA, GNOMAD_SCHEMA_VERSION),
        ("alphamissense", ALPHAMISSENSE_SCHEMA, ALPHAMISSENSE_SCHEMA_VERSION),
        ("cadd", CADD_SCHEMA, CADD_SCHEMA_VERSION),
    ):
        with contextlib.closing(sqlite3.connect(data / f"{name}.sqlite")) as conn, conn:
            conn.executescript(schema)
            for n, (rsid, alt) in enumerate(((RS_A, "A"), (RS_C, "C"))):
                if name == "gnomad":
                    conn.execute(
                        "INSERT INTO gnomad_frequencies"
                        " (chrom, pos, ref, alt, rsid, af, af_popmax, popmax, af_afr, af_amr,"
                        " af_asj, af_eas, af_fin, af_nfe, af_sas)"
                        " VALUES ('1', ?, 'G', ?, ?, ?, ?, 'sas', ?, ?, ?, ?, ?, ?, ?)",
                        (
                            position,
                            alt,
                            rsid,
                            0.01 + n / 10,
                            0.08 + n / 10,
                            *(i / 100 + n / 10 for i in range(2, 9)),
                        ),
                    )
                elif name == "cadd":
                    conn.execute(
                        "INSERT INTO cadd_scores VALUES ('1', ?, 'G', ?, ?)",
                        (position, alt, 12 if n == 0 else 34),
                    )
                else:
                    # Matching stable ID, different version; the other entry
                    # on this ALT must not inherit the score.
                    feature = SELECT if n == 0 else PLUS
                    conn.execute(
                        "INSERT INTO alphamissense_scores"
                        " VALUES ('1', ?, 'G', ?, ?, ?, ?, ?, ?, ?)",
                        (
                            position,
                            alt,
                            rsid,
                            f"SYNTH{n}",
                            feature.split(".")[0] + ".99",
                            "E2K" if n == 0 else "E2Q",
                            0.8 if n == 0 else 0.1,
                            "likely_pathogenic" if n == 0 else "likely_benign",
                        ),
                    )
            conn.execute(
                "INSERT INTO database_versions (name, source_url, version, downloaded_at,"
                " record_count, local_version_tag) VALUES (?, 'synthetic', 'synthetic',"
                " '2026-01-01', 2, ?)",
                (name, f"sv:{version}"),
            )


@pytest.mark.parametrize(
    ("build", "mapped_alts", "cache_position"),
    [
        ("GRCh37", "AC", 204),
        ("GRCh37", "A", 204),
        ("GRCh37", "A", 104),
        ("GRCh37", "", 104),
        ("GRCh38", "", 104),
    ],
)
def test_enrichment_belongs_to_alt_and_alphamissense_to_transcript(
    tmp_path, monkeypatch, build, mapped_alts, cache_position
):
    from allelix.databases.rsid_identity_loader import write_identity_db

    data = _data(tmp_path, monkeypatch, build)
    _enrichment(data, cache_position)
    # Offset coordinates catch untranslated lookups; equal coordinates catch
    # accidental raw-position fallback. Only mapped ALTs may use either key.
    write_identity_db(
        [
            (rsid, "1", 104, "G", alt, cache_position, "G", alt, 0)
            for rsid, alt in ((RS_A, "A"), (RS_C, "C"))
            if alt in mapped_alts
        ],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="synthetic",
        downloaded_at="2026-01-01",
    )
    text, rows, _, _ = _run(tmp_path / "run", data, build)
    entries = _entries(text, rows[0])
    assert len(entries) == 4, "Missing identity must not remove transcript consequences"
    for e in entries:
        n = int(e["ALLELE_NUM"]) - 1
        if build == "GRCh37" and "AC"[n] not in mapped_alts:
            assert all(e[field] == "" for field in FIELDS[FIELDS.index("gnomADe_AF") :]), (
                "An ALT without a translated key must not borrow enrichment"
            )
            continue
        assert float(e["gnomADe_AF"]) == pytest.approx(0.01 + n / 10)
        assert float(e["MAX_AF"]) == pytest.approx(0.08 + n / 10)
        assert e["MAX_AF_POPS"].lower() == "sas"
        assert float(e["CADD_PHRED"]) == (12 if n == 0 else 34)
        for i, group in enumerate(("AFR", "AMR", "ASJ", "EAS", "FIN", "NFE", "SAS"), 2):
            assert float(e[f"gnomADe_{group}_AF"]) == pytest.approx(i / 100 + n / 10)
        expected_feature = SELECT if n == 0 else PLUS
        if e["Feature"] == expected_feature:
            assert float(e["am_pathogenicity"]) == pytest.approx(0.8 if n == 0 else 0.1)
            assert e["am_class"] == ("likely_pathogenic" if n == 0 else "likely_benign")
            assert e["am_transcript_id"] == expected_feature.split(".")[0] + ".99"
            assert e["am_uniprot_id"] == f"SYNTH{n}"
            assert e["am_protein_variant"] == ("E2K" if n == 0 else "E2Q")
        else:
            assert all(e[field] == "" for field in FIELDS if field.startswith("am_"))


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("explicit", [False, True])
def test_disabled_cadd_has_no_csq_values_or_lookups(tmp_path, monkeypatch, build, explicit):
    from allelix.annotators.cadd import CaddAnnotator

    data = _data(tmp_path, monkeypatch, build)
    _enrichment(data, cadd_enabled=False)
    if explicit:
        (data / "config.toml").write_text("[sources]\ncadd = false\n")
    else:
        assert not (data / "config.toml").exists(), "Exercise the actual default-off state"

    def forbidden(*args, **kwargs):
        raise AssertionError("A disabled CADD source must not be queried")

    monkeypatch.setattr(CaddAnnotator, "bulk_lookup", forbidden)
    text, rows, _, _ = _run(tmp_path / "run", data, build)
    entries = _entries(text, rows[0])
    assert len(entries) == 4
    assert all(e["CADD_PHRED"] == "" for e in entries)
    assert all(e["gnomADe_AF"] for e in entries), "The enabled source must still enrich"
    assert sum(bool(e["am_pathogenicity"]) for e in entries) == 2
    assert "cadd:disabled" in text


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("pos,ref,alt", [(104, "GA", "AA"), (103, "GG", "GA")])
def test_padded_allele_retains_its_clinvar_csq_fields(tmp_path, monkeypatch, build, pos, ref, alt):
    data = _data(tmp_path, monkeypatch, build)
    plain_text, plain_rows, plain_report, _ = _run(
        tmp_path / "plain", data, build, [_line(alt="A", gt="0/1")]
    )
    padded_text, padded_rows, padded_report, _ = _run(
        tmp_path / "padded", data, build, [_line(pos=pos, ref=ref, alt=alt, gt="0/1")]
    )
    assert [a["source"] for a in plain_report["annotations"]] == ["clinvar"]
    assert [a["source"] for a in padded_report["annotations"]] == ["clinvar"]
    fields = ("Feature", "CLIN_SIG", "Existing_variation")
    expected = [tuple(e[f] for f in fields) for e in _entries(plain_text, plain_rows[0])]
    actual = [tuple(e[f] for f in fields) for e in _entries(padded_text, padded_rows[0])]
    assert actual == expected, "Padding must not erase a known allele's ClinVar CSQ fields"


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_each_json_clinvar_finding_names_and_classifies_its_own_csq_alt(
    tmp_path, monkeypatch, build
):
    data = _data(tmp_path, monkeypatch, build)
    text, rows, report, _ = _run(
        tmp_path / "run", data, build, [_line(ref="GA", alt="AA,CA", gt="1/2")]
    )
    findings = [a for a in report["annotations"] if a["source"] == "clinvar"]
    assert {(a["rsid"], a["alt"]) for a in findings} == {(RS_A, "A"), (RS_C, "C")}
    entries = _entries(text, rows[0])
    assert len(entries) == 4
    for finding in findings:
        number = "1" if finding["alt"] == "A" else "2"
        own = [e for e in entries if e["ALLELE_NUM"] == number]
        assert len(own) == 2
        assert {e["Existing_variation"] for e in own} == {finding["rsid"]}
        assert {e["CLIN_SIG"] for e in own} == {finding["clinvar_aggregate"].lower()}


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_mitochondrial_overlapping_genes_keep_both_canonical_entries(tmp_path, monkeypatch, build):
    selected = _transcripts()[1]
    mt_a = replace(
        selected,
        transcript="ENST00000888901.1",
        gene_id="ENSG00000888901.1",
        symbol="MT-SYNTA",
        chrom="MT",
        mane_status="none",
        transcript_set="Ensembl 116 MT",
        refseq="",
        protein="ENSP00000888901.1",
        codon_table=2,
    )
    mt_b = replace(
        mt_a,
        transcript="ENST00000888902.1",
        gene_id="ENSG00000888902.1",
        symbol="MT-SYNTB",
        protein="ENSP00000888902.1",
    )
    data = _data(tmp_path, monkeypatch, build, transcripts=[mt_b, selected, mt_a])
    raw = _line(alt="A", gt="1").replace("1\t", "MT\t", 1)
    text, rows, _, _ = _run(
        tmp_path / "run", data, build, [raw], meta="##contig=<ID=MT,length=16569>\n"
    )
    entries = _entries(text, rows[0])
    assert [(e["Feature"], e["SYMBOL"]) for e in entries] == [
        (mt_a.transcript, mt_a.symbol),
        (mt_b.transcript, mt_b.symbol),
    ]
    assert "##ALLELIX_CSQ_Transcripts=<Name=Ensembl_MT,Version=116,Build=rCRS>" in text
    for e in entries:
        assert e["CANONICAL"] == "YES"
        assert e["MANE_SELECT"] == e["MANE_PLUS_CLINICAL"] == ""
        assert e["ALLELE_NUM"] == "1"
        assert e["Consequence"] == "missense_variant"
        assert e["HGVSp"].endswith("p.Glu2Lys")
        assert e["Gene"] in {mt_a.gene_id, mt_b.gene_id}
