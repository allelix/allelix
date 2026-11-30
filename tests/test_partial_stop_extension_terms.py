"""Changes inside a partial stop retain ordinary completed-codon severity."""

import contextlib
import itertools
import sqlite3
from dataclasses import replace

import pytest
from consequence_shape_helpers import Scene
from revision_contract_helpers import R1, analyze, caches
from test_partial_stop_crossing_gene_end import MODELS, model_reference
from test_transcript_download_integrity import _api, _close, _new, _payloads, _transport

from allelix.annotators.clinvar import clinvar_db_filename
from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

TABLE = dict(
    zip(
        ("".join(c) for c in itertools.product("TCAG", repeat=3)),
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        strict=True,
    )
)
CASES = [
    ("MT-ND1", 4261, "T", "TCCTA", "S"),
    ("MT-ND1", 4261, "T", "TCTAG", "S"),
    ("MT-ND1", 4262, "A", "CCT", "S"),
    ("MT-ND2", 5511, "T", "CCTAG", "P"),
    ("MT-ND3", 10404, "T", "CCTAG", "P"),
    ("MT-ND4", 12137, "T", "CCTAG", "P"),
    ("MT-CO3", 9990, "T", "CCTAG", "P"),
    ("MT-CYB", 15887, "T", "CCTAG", "P"),
]


def completed(cds):
    sequence = cds + "A" * (-len(cds) % 3) + "A" * 120
    peptide = []
    for i in range(0, len(sequence) - 2, 3):
        residue = TABLE[sequence[i : i + 3]]
        if residue == "*":
            return "".join(peptide)
        peptide.append(residue)
    raise AssertionError("this pinned change must reach a stop")


def model(symbol):
    return model_reference(next(m for m in MODELS if m["model"]["symbol"] == symbol))


def ordinary_terms(ref, alt, table):
    # A complete stop with a poly-A tail, without incomplete-stop dispatch.
    scene = Scene([(101, "ATGACCTAA" + "A" * 60)], [(101, 169)], (101, 109))
    scene.tx = replace(scene.tx, codon_table=table)
    entry = scene.entry(108 if ref == "A" else 107, ref, alt)
    return set(entry.terms), entry.impact


@pytest.mark.parametrize("ref,alt", [("T", "TCCTA"), ("T", "TCTAG"), ("A", "CCT"), ("T", "CCTAG")])
@pytest.mark.parametrize("table", [1, 2])
def test_complete_stop_control_pins_the_ordinary_path(ref, alt, table):
    expected = {"stop_lost"}
    if alt == "TCCTA" or (table == 2 and alt in {"TCTAG", "CCTAG"}):
        expected.add("inframe_insertion")
    terms, impact = ordinary_terms(ref, alt, table)
    assert terms == expected
    assert impact == "HIGH"


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("symbol,pos,ref,alt,added", CASES)
def test_partial_stop_extension_matches_the_ordinary_completed_codon(
    symbol, pos, ref, alt, added, output
):
    tx, genome = model(symbol)
    cds = genome.sequence("MT", tx.cds_start, tx.cds_end)
    offset = pos - tx.cds_start
    assert cds[offset : offset + len(ref)] == ref
    edited = cds[:offset] + alt + cds[offset + len(ref) :]
    assert completed(edited) == completed(cds) + added
    (entry,) = call(pos, ref, alt, [tx], genome)
    if output == "caller":
        terms, impact, name = set(entry.terms), entry.impact, entry.hgvsp
    elif output == "json":
        row = entry_dict(entry, ("MT", pos, ref, alt))
        terms, impact, name = set(row["terms"]), row["impact"], row["hgvsp"]
    else:
        row = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        terms, impact, name = set(row["Consequence"].split("&")), row["IMPACT"], row["HGVSp"]
    expected, _ = ordinary_terms(ref, alt, 2)
    assert terms == expected | {"incomplete_terminal_codon_variant"}
    assert impact == "HIGH"
    assert not name


def test_equal_completed_proteins_do_not_require_equal_dna_effect_terms():
    tx, genome = model("MT-ND1")
    cds = genome.sequence("MT", tx.cds_start, tx.cds_end)
    offset = 4261 - tx.cds_start
    proteins = []
    impacts = []
    for alt in ("TCCT", "TCCTA"):
        proteins.append(completed(cds[:offset] + alt + cds[offset + 1 :]))
        (entry,) = call(4261, "T", alt, [tx], genome)
        impacts.append(entry.impact)
    assert proteins[0] == proteins[1]
    assert impacts[0] == "MODERATE"
    assert impacts[1] in {"MODERATE", "HIGH"}


def test_clinvar_json_and_written_csq_keep_completed_stop_severity(tmp_path, monkeypatch):
    tx, genome = model("MT-ND1")
    data = caches(tmp_path / "data", clinvar=[(R1, "T", "TCCTA")])
    with contextlib.closing(sqlite3.connect(data / clinvar_db_filename("GRCh38"))) as conn, conn:
        conn.execute("UPDATE clinvar_variants SET chromosome='MT',position=4261,gene='MT-ND1'")
    loader, annotator = _api()
    payloads = _payloads(tmp_path / "tx", "GRCh38", "synthetic", transcripts=[tx], genome=genome)
    _transport(monkeypatch, loader, annotator, payloads, "GRCh38", [])
    subject = _new(annotator, data, "GRCh38")
    try:
        subject.setup()
        assert subject.cache_status("GRCh38").ready
    finally:
        _close(subject)
    config = data / "config.toml"
    config.write_text(config.read_text().replace("transcripts=false", "transcripts=true"))
    source = tmp_path / "input.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chrM\t4261\t.\tT\tTCCTA\t99\tPASS\t.\tGT\t1\n"
        "chrM\t16560\t.\tC\tA\t99\tPASS\t.\tGT\t1\n"
    )
    output = tmp_path / "output.vcf"
    report = analyze(data, source, tmp_path / "report.json", "--vcf-out", output)
    (finding,) = [a for a in report["annotations"] if a["source"] == "clinvar"]
    consequence = finding["consequence"]
    assert consequence is not None
    rows = [s.split("\t") for s in output.read_text().splitlines() if not s.startswith("#")]
    assert len(rows) == 2 and rows[0][1] == "4261"
    info = dict(s.split("=", 1) for s in rows[0][7].split(";") if "=" in s)
    (csq,) = [dict(zip(CSQ_FIELDS, s.split("|"), strict=True)) for s in info["CSQ"].split(",")]
    expected = {"inframe_insertion", "stop_lost", "incomplete_terminal_codon_variant"}
    assert set(consequence["terms"]) == set(csq["Consequence"].split("&")) == expected
    assert consequence["impact"] == csq["IMPACT"] == "HIGH"
    assert not consequence["hgvsp"] and not csq["HGVSp"]
