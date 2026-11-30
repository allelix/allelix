"""One rsID can name two ALTs of a split site when the sources give it to both.

An SNV record writes W; its sibling insertion record writes X, which the
identity table places on the SNV, so X names nothing on the insertion. The
identity table places W only on a repeat spelling that trims to the
insertion, which names no indel; gnomAD's exact row for the insertion is W.
ClinVar's row for the SNV is X, and its rsIDs at the locus include W. Rule 3
names the SNV by its written W (no identity placement or ClinVar own row
carries W on the insertion) and the insertion by gnomAD's W: both ALTs are W
in CSQ, the call, the GWAS Catalog and extract (one joined call, C/GCC). Only
the SNV's ClinVar finding is labelled X, by its row.
"""

from pathlib import Path

from allele_naming_contract_helpers import at, findings, names
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, analyze, caches, invoke, vcf
from test_naming_chain_sweep import _extract_rows, _spy_calls

W = "rs880271321"
X = "rs880271322"
FORMATS = Path(__file__).resolve().parents[1] / "docs" / "formats.md"


def _data(root, monkeypatch):
    data = caches(
        root / "data",
        identity=[(X, P38, "G", "C"), (W, P38, "GCC", "GCCCC")],
        gnomad=[(X, "G", "C"), (W, "G", "GCC")],
        clinvar=[(X, "G", "C"), (W, P38, "G", "GC")],
        gwas=[(W, None)],
    )
    transcripts(data, root / "tx", monkeypatch, "GRCh38", P38, "GC")
    return data


def test_one_rsid_names_an_snv_and_its_sibling_insertion(tmp_path, monkeypatch):
    data = _data(tmp_path, monkeypatch)
    source = vcf(tmp_path / "in.vcf", [(P38, W, "G", "C", "1/."), (P38, X, "G", "GCC", "./1")])
    for attempt in range(2):
        out = tmp_path / f"out-{attempt}.vcf"
        seen: list = []
        with _spy_calls(seen, P38):
            report = analyze(data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", out)
        for row in at(out, P38):
            assert set(names(out, row).values()) == {W}, (row[2], row[4], names(out, row))
        carried = {}
        for call in seen:
            for alt in call["carried"]:
                carried[alt] = call["alt_names"][alt] if call["alt_names"] else call["rsid"]
                # each ALT's unrejected bindings at the site are W alone; X is rejected on GCC
                mine = {b[2] for b in call["bindings"] or () if b[1] == alt and not b[3]}
                assert mine == {W}, (alt, call["bindings"])
        assert carried == {"C": W, "GCC": W}, carried
        # the GWAS Catalog finds the calls under W and under no other rsID (its row has no
        # risk allele: the sources place W on the insertion only, so an SNV risk allele
        # would not read as W's)
        gwas = findings(report, "gwas")
        assert gwas and {rsid for rsid, _alt in gwas} == {W}, gwas
        assert (X, "C") in findings(report, "clinvar"), findings(report, "clinvar")
        result = invoke(["extract", source, "--data-dir", data, "--build", "GRCh38", "--snps", W])
        assert result.exit_code == 0, result.output[-800:]
        # the two records' 1/. and ./1 are one joined call, shown once under its one name
        assert _extract_rows(result.output)[W][:3] == ("1", f"{P38:,}", "C/GCC"), result.output
        source = out


def test_formats_states_that_one_rsid_can_name_two_alts():
    text = " ".join(FORMATS.read_text().split())
    assert (
        "Two ALTs at one site can carry the same rsID when that rsID covers both; for example,"
        " one record writes it and gnomAD's exact row names the other." in text
    )
