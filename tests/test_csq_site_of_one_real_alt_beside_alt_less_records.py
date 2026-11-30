"""A record of one real ALT beside records with none is named as it is alone.

The consequence entries name a record together with every record at its
position and REF. A decomposed or gVCF-style file writes records there that
carry no real ALT: a reference record (``.``), a spanning deletion (``*``) or a
symbolic ALT. They give the site no allele, so the site has one real ALT and is
a plain single-ALT record: its ClinVar row names it, in the ID column, the CSQ
entries and the findings, exactly as when the record stands alone, and
analyze --vcf-out writes the file.
"""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, analyze, caches, records, vcf

POS = {"GRCh38": P38, "GRCh37": P37}
FEATURE = "ENST00000888001.1"
PARTNERS = [
    pytest.param(".", "0/0", id="reference"),
    pytest.param("*", "0/1", id="spanning_deletion"),
    pytest.param("<NON_REF>", "0/0", id="symbolic"),
    pytest.param("*,<NON_REF>", "1/1", id="two_alt_less"),
]


def _info(row):
    return dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)


def _seen(tmp_path, data, build, rows, tag):
    """The real ALT's ID column, CSQ names and ClinVar finding rsIDs."""
    pos = POS[build]
    source = vcf(tmp_path / f"{tag}.vcf", rows)
    out = tmp_path / f"{tag}.out.vcf"
    report = analyze(data, source, tmp_path / f"{tag}.json", "--vcf-out", out, build=build)
    text = out.read_text()
    header = next(s for s in text.splitlines() if s.startswith("##INFO=<ID=CSQ,"))
    fields = header.split("Format: ", 1)[1].removesuffix('">').split("|")
    (row,) = [r for r in records(out) if r[1] == str(pos) and r[4] == "A"]
    names = set()
    for raw in _info(row).get("CSQ", "").split(","):
        entry = dict(zip(fields, raw.split("|"), strict=True))
        if entry["Feature"] == FEATURE:
            names.add(entry["Existing_variation"])
    found = {
        a["rsid"]
        for a in report["annotations"]
        if a["source"] == "clinvar" and a.get("alt") == "A"
    }
    return row[2], names, found


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("first", [True, False], ids=["called_first", "called_second"])
@pytest.mark.parametrize("alt,gt", PARTNERS)
def test_the_called_record_is_named_as_it_is_alone(tmp_path, monkeypatch, build, first, alt, gt):
    data = caches(tmp_path / "data", clinvar=[(R1, "G", "A")])
    pos = POS[build]
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "G")
    called = (pos, ".", "G", "A", "0/1")
    partner = (pos, ".", "G", alt, gt)
    alone = _seen(tmp_path, data, build, [called], "alone")
    assert alone == (R1, {R1}, {R1}), alone
    rows = [called, partner] if first else [partner, called]
    assert _seen(tmp_path, data, build, rows, "beside") == alone
