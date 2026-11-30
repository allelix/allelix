"""``--vcf-out`` files each split-pair finding on the record that carries it, whatever its REF.

Records split from one merged record may each write the REF their own ALT
needs (``GAC>G 1/0`` + ``GA>G 0/1``; ``G>A`` + ``GT>G``). The site is read in
the frame of the longest REF, but each record of the annotated VCF carries its
own ALT's findings: its ``ALLELIX_CLINVAR`` value and its CSQ
``Existing_variation``, as the JSON report has them.
"""

import contextlib
import sqlite3

import pytest
from single_locus_source_caches import P38, R1, R2, analyze, caches, found, records, vcf
from test_csq_writer_contract import _data, _entries, _line, _run

from allelix.annotators.clinvar import clinvar_db_filename
from allelix.databases.rsid_identity_loader import write_identity_db


@pytest.mark.parametrize(
    ("rows", "clinvar", "short"),
    [
        (
            [(P38, ".", "GAC", "G", "1/0"), (P38, ".", "GA", "G", "0/1")],
            [(R1, "GAC", "G"), (R2, "GA", "G")],
            ("GA", "G", R2),
        ),
        (
            [(P38, ".", "G", "A", "1/0"), (P38, ".", "GT", "G", "0/1")],
            [(R1, "G", "A"), (R2, "GT", "G")],
            ("G", "A", R1),
        ),
        (
            [(P38, ".", "G", "A", "1/."), (P38, ".", "GT", "G", "./1")],
            [(R1, "G", "A"), (R2, "GT", "G")],
            ("G", "A", R1),
        ),
        (
            [(P38, ".", "GA", "G", "0|1"), (P38, ".", "GAC", "G", "1|0")],
            [(R1, "GAC", "G"), (R2, "GA", "G")],
            ("GA", "G", R2),
        ),
    ],
)
def test_vcf_out_stamps_each_finding_on_its_trimmed_split_record(tmp_path, rows, clinvar, short):
    data = caches(tmp_path / "data", clinvar=clinvar)
    out_vcf = tmp_path / "out.vcf"
    report = analyze(
        data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json", "--vcf-out", out_vcf
    )
    ref, alt, rsid = short
    assert rsid in {r for r, _a, _z in found(report, "clinvar")}, "the report has the finding"
    (row,) = [c for c in records(out_vcf) if c[1] == str(P38) and c[3] == ref and c[4] == alt]
    assert f"ALLELIX_CLINVAR=clinvar_pathogenic|{rsid}|" in row[7], row[7]


RS_LONG, RS_SHORT = "rs880281001", "rs880281002"


def _indel_clinvar(data, build):
    """ClinVar and identity rows for GAA>G and GA>G at 104 (the synthetic transcript's exon)."""
    with contextlib.closing(sqlite3.connect(data / clinvar_db_filename(build))) as conn, conn:
        for allele_id, rsid, ref in ((888101, RS_LONG, "GAA"), (888102, RS_SHORT, "GA")):
            conn.execute(
                "INSERT INTO clinvar_variants (rsid, chromosome, position, ref, alt,"
                " clinical_significance, aggregate, condition, gene, review_status, allele_id,"
                " submitters_same, submitters_total, outside_aggregate)"
                " VALUES (?, '1', 104, ?, 'G', 'Pathogenic', 'Pathogenic', 'Synthetic',"
                " 'SYNTHETIC', 'criteria provided, single submitter', ?, 1, 1, 0)",
                (rsid, ref, allele_id),
            )
    write_identity_db(
        [
            (RS_LONG, "1", 104, "GAA", "G", 104, "GAA", "G", 0),
            (RS_SHORT, "1", 104, "GA", "G", 104, "GA", "G", 0),
        ],
        data / "rsid_identity.sqlite",
        version="synthetic",
        source_url="synthetic",
        downloaded_at="2026-01-01",
    )


@pytest.mark.parametrize("gts", [("1/0", "0/1"), ("1/.", "./1"), ("1|0", "0|1")])
@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_csq_names_each_trimmed_split_record_by_its_own_alt(tmp_path, monkeypatch, build, gts):
    data = _data(tmp_path, monkeypatch, build)
    _indel_clinvar(data, build)
    records_in = [
        _line(alt="G", ref="GAA", gt=gts[0]),
        _line(alt="G", ref="GA", gt=gts[1]),
    ]
    text, rows, report, _ = _run(tmp_path / "run", data, build, records_in)
    named = {
        (a["ref"], a["alt"], a["rsid"]) for a in report["annotations"] if a["source"] == "clinvar"
    }
    assert {RS_LONG, RS_SHORT} <= {r for _ref, _alt, r in named}, named
    for row in rows[:2]:
        expected = RS_LONG if row[3] == "GAA" else RS_SHORT
        assert f"ALLELIX_CLINVAR=clinvar_pathogenic|{expected}|" in row[7], row[7]
        names = {e["Existing_variation"] for e in _entries(text, row)}
        assert names == {expected}, (row[3], names)
