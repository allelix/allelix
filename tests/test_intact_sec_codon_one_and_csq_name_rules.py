"""An intact Sec codon, an MT codon-1 class with no name, and CSQ's one name per ALT.

- An in-frame insertion or deletion that keeps a Sec codon's three bases whole
  and in frame, in either spelling, is Sec for terms and names: never
  ``stop_gained``, MODERATE, and no HGVSp where VEP 116's name, built from the
  3'-shifted allele that reaches the Sec codon, would read it as a stop.
- On the mitochondrial code, an insertion that leaves the old start whole one
  codon later and a deletion of the whole codon 1, each ``start_lost`` by this
  code's reading, have no HGVSp, on MT-ND2 too and in either spelling.
- CSQ's ``Existing_variation`` is the ALT's one name at every genotype; only
  the ClinVar finding keeps its row label.
"""

import contextlib
import json
import re
import sqlite3
from pathlib import Path

import pytest
from click.testing import CliRunner
from consequence_output_helpers import transcripts
from consequence_shape_helpers import PROTEIN, Scene
from test_partial_stop_crossing_gene_end import model_reference

from allelix.annotators.clinvar import clinvar_db_filename, clinvar_record_name
from allelix.cli import main
from allelix.consequence.caller import call
from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
from allelix.databases.schema import CLINVAR_SCHEMA

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = Path(__file__).parent / "fixtures"
MT = {
    m["model"]["symbol"]: m
    for m in json.loads((FIXTURES / "mt_codon_one_start_vep116.json").read_text())[
        "models"
    ].values()
}
P38 = 777201


def docs(name):
    return " ".join((ROOT / name).read_text().split())


# ----- an intact Sec codon -----

SEC_SCENE = "ATGGCTCAGTGAAAGCCCTAA"  # M A Q U K P *, Sec at residue 4 (CDS 101-121)


@pytest.mark.parametrize("strand", [1, -1])
def test_a_codon_inserted_before_sec_that_stays_off_the_tga_keeps_its_name(strand):
    scene = Scene([(101, SEC_SCENE)], [(101, 135)], (101, 121), strand, sec=(4,))
    entry = scene.entry(110, "", "GGT")
    assert entry.hgvsp == f"{PROTEIN}:p.Gln3_Sec4insGly"
    assert entry.terms == frozenset({"inframe_insertion"})


@pytest.mark.parametrize("strand", [1, -1])
def test_deleting_a_codon_whose_shift_stays_off_the_sec_keeps_its_name(strand):
    scene = Scene([(101, SEC_SCENE)], [(101, 135)], (101, 121), strand, sec=(4,))
    entry = scene.entry(107, "CAG", "")
    assert entry.hgvsp == f"{PROTEIN}:p.Gln3del"
    assert entry.terms == frozenset({"inframe_deletion"})


# ----- the MT codon-1 classes have no name -----


def _mt_entry(symbol, pos, ref, alt):
    tx, genome = model_reference(MT[symbol])
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    return entry


@pytest.mark.parametrize("alt", ["AAAA", "AGAA", "ACCA", "AAAAAAA"])
def test_an_nd2_insertion_leaving_the_old_start_whole_has_no_name(alt):
    entry = _mt_entry("MT-ND2", 4470, "A", alt)
    assert {"start_lost", "start_retained_variant"} <= set(entry.terms)
    assert entry.hgvsp == "", entry.hgvsp


@pytest.mark.parametrize(
    ("symbol", "left", "right"),
    [
        ("MT-ATP6", (8526, "AATG", "A"), (8527, "ATGA", "A")),
        ("MT-CYB", (14746, "AATG", "A"), (14747, "ATGA", "A")),
        ("MT-CO3", (9206, "AATG", "A"), (9207, "ATGA", "A")),
        ("MT-ND2", (4469, "AATT", "A"), (4470, "ATTA", "A")),
    ],
)
def test_a_whole_codon_one_deletion_has_no_name_in_either_spelling(symbol, left, right):
    a, b = _mt_entry(symbol, *left), _mt_entry(symbol, *right)
    assert a.hgvsc == b.hgvsc
    assert {"start_lost", "inframe_deletion"} <= set(a.terms) & set(b.terms)
    assert (a.hgvsp, b.hgvsp) == ("", "")


# ----- CSQ carries the ALT's one name -----


def _data(root, rows):
    root.mkdir(parents=True, exist_ok=True)
    for build in ("GRCh37", "GRCh38"):
        with contextlib.closing(sqlite3.connect(root / clinvar_db_filename(build))) as c, c:
            c.executescript(CLINVAR_SCHEMA)
            for i, (rid, ref, alt) in enumerate(rows):
                c.execute(
                    "INSERT INTO clinvar_variants(rsid,chromosome,position,ref,alt,gene,"
                    "clinical_significance,aggregate,condition,review_status,allele_id) VALUES "
                    "(?,'1',?,?,?,'VERIFYGENE','Pathogenic','Pathogenic',?,"
                    "'criteria provided, single submitter',?)",
                    (rid, P38 if build == "GRCh38" else P38 - 100, ref, alt, f"S {i}", 88101 + i),
                )
            c.execute(
                "INSERT INTO database_versions(name,source_url,version,downloaded_at,"
                "record_count,local_version_tag) VALUES (?,'test://offline','synthetic',"
                "'2026-01-01',?,?)",
                (clinvar_record_name(build), len(rows), f"iv:{CLINVAR_INTERPRETER_VERSION}"),
            )
    cfg = dict.fromkeys(
        ("rsid_identity", "gnomad", "gwas", "pharmgkb", "snpedia", "cadd", "alphamissense"), False
    )
    (root / "config.toml").write_text(
        "[sources]\nclinvar=true\ntranscripts=false\n"
        + "".join(f"{k}={str(v).lower()}\n" for k, v in cfg.items())
    )
    return root


def _vcf(path, rows):
    text = (
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    for pos, rid, ref, alt, gt in [*rows, (999991, ".", "G", "T", "0/1")]:
        text += f"1\t{pos}\t{rid}\t{ref}\t{alt}\t99\tPASS\t.\tGT\t{gt}\n"
    path.write_text(text)
    return path


def _analyze(data, source, root):
    out_json, out_vcf = root / "o.json", root / "o.vcf"
    result = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(
        main,
        [
            "analyze",
            str(source),
            "--data-dir",
            str(data),
            "--no-update",
            "--build",
            "GRCh38",
            "--min-magnitude",
            "0",
            "--include-benign",
            "--output",
            str(out_json),
            "--vcf-out",
            str(out_vcf),
        ],
    )
    assert result.exit_code == 0, result.output[-2000:]
    return json.loads(out_json.read_text()), out_vcf


def _csq(out_vcf):
    """{ALT: Existing_variation} over the CSQ entries at P38."""
    text = out_vcf.read_text()
    header = next(ln for ln in text.splitlines() if ln.startswith("##INFO=<ID=CSQ"))
    fields = header.split("Format: ")[1].rstrip('">').split("|")
    out = {}
    for line in text.splitlines():
        cols = line.split("\t")
        if line.startswith("#") or cols[1] != str(P38):
            continue
        m = re.search(r"(?:^|;)CSQ=([^;\t]+)", cols[7])
        for entry in (m.group(1) if m else "").split(","):
            row = dict(zip(fields, entry.split("|"), strict=True))
            out.setdefault(row["Allele"], set()).add(row["Existing_variation"])
    return out


def test_csq_carries_the_alts_name_where_the_finding_keeps_its_row_label(tmp_path, monkeypatch):
    # ClinVar's T>A row carries the written rsID, its T>C row another
    data = _data(tmp_path / "data", [("rs880000301", "T", "A"), ("rs880000302", "T", "C")])
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "TAG")
    report, out_vcf = _analyze(
        data, _vcf(tmp_path / "in.vcf", [(P38, "rs880000301", "T", "C", "0/1")]), tmp_path
    )
    (finding,) = [a for a in report["annotations"] if a["source"] == "clinvar"]
    assert finding["rsid"] == "rs880000302"
    assert _csq(out_vcf)["C"] == {"rs880000301"}


@pytest.mark.parametrize("gts", [("0/1", "0/1"), ("0/1", "0/0"), ("0/0", "0/1"), ("0/0", "0/0")])
def test_a_split_sites_alt_name_does_not_depend_on_the_siblings_genotype(
    tmp_path, monkeypatch, gts
):
    # A's record writes the rsID ClinVar's T>C row carries: A is unnamed at every genotype pair
    data = _data(tmp_path / "data", [("rs880000803", "T", "C"), ("", "T", "A")])
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "TAG")
    rows = [(P38, "rs880000803", "T", "A", gts[0]), (P38, ".", "T", "C", gts[1])]
    report, out_vcf = _analyze(data, _vcf(tmp_path / "in.vcf", rows), tmp_path)
    assert _csq(out_vcf)["A"] == {""}
    assert not [
        a
        for a in report["annotations"]
        if a["source"] == "clinvar" and a["alt"] == "A" and a["rsid"] == "rs880000803"
    ]


# ----- the documents say so -----


def test_the_docs_state_that_sec_follows_vep_116_with_padded_parity():
    text = docs("docs/formats.md")
    assert (
        "reads every TGA there as a stop, a Sec codon the edit leaves unchanged included" in text
    )
    assert "padded with unchanged flanking bases that span a selenocysteine codon" in text
    assert "padded and minimal spellings agree" in text
    for gone in (
        "remains Sec where",
        "kept Sec",
        "kept-selenocysteine",
        "minimal spelling of the same edit",
    ):
        assert gone not in text, gone
    changelog = docs("CHANGELOG.md").split("## [2.7.1]", 1)[0]
    known = changelog.split("### Known issues", 1)[1]
    assert "follow VEP 116 at selenocysteine (Sec) codons in the 25 selenoprotein genes" in known


def test_formats_narrows_vep_s_codon_one_answer_and_withholds_both_spellings():
    text = docs("docs/formats.md")
    assert "though not on MT-ND2" in text
    assert "in either spelling of the deletion" in text
    assert "left spellings, including MT-ND2" in docs("CHANGELOG.md")


def test_formats_states_csq_s_one_name():
    text = docs("docs/formats.md")
    assert "the rsID the ALT's finding carries" not in text
    assert "`Existing_variation` is the ALT's one name" in text


def test_changelog_announces_the_source_id_field_and_its_warning():
    section = (ROOT / "CHANGELOG.md").read_text().split("## [2.8.0]", 1)[1].split("\n## [", 1)[0]
    text = " ".join(section.split())
    assert "`--vcf-out` writes `ALLELIX_SOURCE_ID`, declared in its own header line" in text
    assert "`position_found_rsid_dropped` and `source_id_unreadable`" in text


def test_full_test_protocol_names_the_schema_written():
    from allelix.reports.json_report import SCHEMA_VERSION

    text = (ROOT / "test_data" / "FULL_TEST_PROTOCOL.md").read_text()
    found = re.findall(r"JSON report has schema version (\d+)", text)
    assert found and all(v == str(SCHEMA_VERSION) for v in found), (found, SCHEMA_VERSION)


def test_formats_states_the_codon_one_classes_as_an_exception_to_the_identical_names_rule():
    text = docs("docs/formats.md")
    assert (
        "as an explicit exception to the identical-names rule, the two codon-1 classes above have"
        " no HGVSp when the mitochondrial reading gives `start_lost`, even where VEP 116 writes"
        " `p.Met1?`, so that one variant has one answer in every spelling" in text
    )
