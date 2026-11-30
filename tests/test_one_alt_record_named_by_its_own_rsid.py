"""A record that carries one real ALT is named as 2.7.1 named it, at a site of several ALTs too.

Two records at one position, each with one real ALT (an insertion beside a
deletion or a second insertion, each a half call): the record's own written
rsID, where no rule rejects it, names its ALT first, ahead of ClinVar's own
rsID, the identity table and gnomAD, which name the ALT only when its record
writes no usable rsID. The one name is the ID column's, CSQ's and the GWAS
Catalog's, so a GWAS row of the written rsID with no risk allele is found for
the half call, as 2.7.1 found it. Its ClinVar rows keep 2.7.1's rule: under
their own rsIDs where the call's name is among ClinVar's rsIDs at the locus,
else under the call's name. A merged record of several ALTs keeps the chain: its written rsID names
an ALT only where nothing else does.
"""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, analyze, caches, records, vcf

W = "rs880271301"  # the insertion record's written rsID; no source places it
C = "rs880271302"  # ClinVar's own rsID for both ALTs
G = "rs880271303"  # gnomAD's rsID for both ALTs
POS = {"GRCh38": P38, "GRCh37": P37}
FEATURE = "ENST00000888001.1"


def _info(row):
    return dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)


def _run(tmp_path, monkeypatch, rows, build="GRCh38", risk=None, **sources):
    data = caches(tmp_path / "data", gwas=[(W, risk)], **sources)
    transcripts(data, tmp_path / "tx", monkeypatch, build, POS[build], "G")
    source = vcf(tmp_path / "in.vcf", rows)
    out = tmp_path / "out.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", out, build=build)
    text = out.read_text()
    header = next(s for s in text.splitlines() if s.startswith("##INFO=<ID=CSQ,"))
    fields = header.split("Format: ", 1)[1].removesuffix('">').split("|")
    seen = {}
    for row in records(out):
        if row[1] != str(POS[build]):
            continue
        names = set()
        for raw in _info(row).get("CSQ", "").split(","):
            entry = dict(zip(fields, raw.split("|"), strict=True))
            if entry["Feature"] == FEATURE and entry["Existing_variation"]:
                names.add(entry["Existing_variation"])
        seen[(row[3], row[4])] = (row[2], names)
    found = {
        (a["source"], a["rsid"])
        for a in report["annotations"]
        if a["source"] in ("gwas", "clinvar") and a["position"] == POS[build]
    }
    return seen, found


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("deletion_id", [".", C])
def test_a_written_rsid_names_its_insertion_ahead_of_clinvars_own(
    tmp_path, monkeypatch, build, deletion_id
):
    pos = POS[build]
    rows = [(pos, W, "G", "GTT", "./1"), (pos, deletion_id, "GC", "G", "1/.")]
    seen, found = _run(
        tmp_path, monkeypatch, rows, build, clinvar=[(C, "G", "GTT"), (C, "GC", "G")]
    )
    assert seen[("G", "GTT")] == (W, {W}), seen
    assert seen[("GC", "G")][1] == {C}, seen
    assert ("gwas", W) in found, found
    # 2.7.1's row rule: the insertion's row under its call's name, the deletion's under its own
    assert ("clinvar", W) in found, found
    assert ("clinvar", C) in found, found


def test_a_written_rsid_names_its_insertion_ahead_of_gnomads(tmp_path, monkeypatch):
    rows = [(P38, W, "G", "GTT", "./1"), (P38, ".", "GC", "G", "1/.")]
    seen, found = _run(tmp_path, monkeypatch, rows, gnomad=[(G, "G", "GTT"), (G, "GC", "G")])
    assert seen[("G", "GTT")] == (W, {W}), seen
    assert seen[("GC", "G")][1] == {G}, seen
    assert ("gwas", W) in found, found


def test_a_written_rsid_names_one_of_two_insertions_ahead_of_gnomads(tmp_path, monkeypatch):
    rows = [(P38, W, "G", "GTT", "1/."), (P38, ".", "G", "GTTTT", "./1")]
    seen, found = _run(tmp_path, monkeypatch, rows, gnomad=[(G, "G", "GTT"), (G, "G", "GTTTT")])
    assert seen[("G", "GTT")] == (W, {W}), seen
    assert seen[("G", "GTTTT")][1] == {G}, seen
    assert ("gwas", W) in found, found


def test_a_record_that_writes_no_rsid_is_named_by_the_chain(tmp_path, monkeypatch):
    rows = [(P38, ".", "G", "GTT", "./1"), (P38, ".", "GC", "G", "1/.")]
    seen, found = _run(tmp_path, monkeypatch, rows, gnomad=[(G, "G", "GTT"), (G, "GC", "G")])
    assert seen[("G", "GTT")][1] == {G}, seen
    assert ("gwas", W) not in found, found


def test_a_merged_record_keeps_the_chain(tmp_path, monkeypatch):
    # one written ID on two ALTs: gnomAD names the ALT it has a row for, the written rsID the other
    rows = [(P38, W, "G", "GTT,GTTTT", "1/2")]
    seen, _found = _run(tmp_path, monkeypatch, rows, gnomad=[(G, "G", "GTT")])
    assert seen[("G", "GTT,GTTTT")][1] == {G, W}, seen


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize(("risk", "found"), [("G", True), ("A", False)])
def test_a_risk_allele_counts_against_the_joined_call(tmp_path, monkeypatch, build, risk, found):
    # the insertion and deletion records are one call, GTT/G: a risk allele of the insertion's
    # rsID is counted against both alleles, so the deletion's one-base ALT carries G, where 2.7.1
    # read the insertion's half call alone and found no G
    pos = POS[build]
    rows = [(pos, W, "G", "GTT", "./1"), (pos, ".", "GC", "G", "1/.")]
    # the identity table places W at this locus, which gives its risk allele's strand
    seen, got = _run(
        tmp_path, monkeypatch, rows, build, risk=risk, identity=[(W, P38, "G", "GTT")]
    )
    assert seen[("G", "GTT")][0] == W, seen
    assert (("gwas", W) in got) is found, got
