"""gnomAD's row can carry several rsIDs joined by ``;``: each is a name, and one names the ALT.

dbSNP merges leave some gnomAD rows with a value such as ``rsA;rsB``. The
value is split on ``;``. An rsID the identity table places elsewhere is
dropped; of the rest, the record's written rsID names the ALT, else its first
listed one, else the lowest-numbered. That one name is the ID column's, CSQ's
and the report's findings'; ``rsA;rsB`` is never written as a name. The
joined value here is in text order, which is not numeric order. The report's
finding is ClinPGx's, which reads the call's rsID: a GWAS finding also needs
the identity table to place the rsID on the ALT, and that placement names
the ALT before gnomAD does.
"""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, analyze, caches, invoke, records, vcf

HIGH, LOW = "rs880271299", "rs8802713"  # LOW is the lower number, HIGH sorts first as text
JOINED = f"{HIGH};{LOW}"
FEATURE = "ENST00000888001.1"


def _info(row):
    return dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)


def _run(tmp_path, monkeypatch, rows, *, identity=(), pharmgkb=()):
    data = caches(
        tmp_path / "data",
        gnomad=[(JOINED, "G", "A"), (JOINED, "G", "T")],
        identity=identity,
        pharmgkb=pharmgkb,
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "G")
    source = vcf(tmp_path / "in.vcf", rows)
    out = tmp_path / "out.vcf"
    report = analyze(data, source, tmp_path / "out.json", "--vcf-out", out)
    text = out.read_text()
    header = next(s for s in text.splitlines() if s.startswith("##INFO=<ID=CSQ,"))
    fields = header.split("Format: ", 1)[1].removesuffix('">').split("|")
    seen = {}
    for row in records(out):
        if row[1] != str(P38):
            continue
        names = set()
        for raw in _info(row).get("CSQ", "").split(","):
            entry = dict(zip(fields, raw.split("|"), strict=True))
            if entry["Feature"] == FEATURE and entry["Existing_variation"]:
                names.add(entry["Existing_variation"])
        seen[row[4]] = (row[2], names)
    return seen, report


def test_an_unnamed_record_takes_the_lowest_numbered_rsid(tmp_path, monkeypatch):
    seen, _ = _run(tmp_path, monkeypatch, [(P38, ".", "G", "A", "0/1")])
    assert seen["A"] == (LOW, {LOW}), seen


def test_an_rsid_the_identity_table_places_elsewhere_is_dropped(tmp_path, monkeypatch):
    seen, _ = _run(
        tmp_path, monkeypatch, [(P38, ".", "G", "A", "0/1")], identity=[(LOW, 555555, "C", "G")]
    )
    assert seen["A"] == (HIGH, {HIGH}), seen


def test_the_written_rsid_among_them_names_the_alt(tmp_path, monkeypatch):
    seen, _ = _run(tmp_path, monkeypatch, [(P38, HIGH, "G", "A", "0/1")])
    assert seen["A"] == (HIGH, {HIGH}), seen


def test_an_uncalled_alt_of_a_site_is_named_by_one_rsid(tmp_path, monkeypatch):
    # two records at one position, one carried, one 0/0: each ALT's CSQ name is one rsID
    seen, _ = _run(
        tmp_path, monkeypatch, [(P38, ".", "G", "A", "0|1"), (P38, ".", "G", "T", "0|0")]
    )
    assert seen["T"][1] == {LOW}, seen
    assert seen["A"] == (LOW, {LOW}), seen
    assert all(
        ";" not in i and all(";" not in n and "%3B" not in n for n in ns)
        for i, ns in seen.values()
    )


def test_the_report_finds_the_call_under_the_one_name(tmp_path, monkeypatch):
    _, report = _run(
        tmp_path,
        monkeypatch,
        [(P38, ".", "G", "A", "0/1")],
        identity=[("rs880271298", 555555, "C", "G")],  # the table is on; it places neither
        pharmgkb=[(LOW, "AG"), (LOW, "GA")],
    )
    found = {a["rsid"] for a in report["annotations"] if a["source"] == "pharmgkb"}
    assert found == {LOW}, found
    assert all(";" not in a["rsid"] for a in report["annotations"]), report["annotations"]


def test_the_first_listed_rsid_among_them_names_an_alt_of_a_site(tmp_path, monkeypatch):
    # a site of two ALTs, named by gnomAD: of its rsIDs, the first the record lists
    seen, _ = _run(tmp_path, monkeypatch, [(P38, f"rs880271298;{HIGH}", "G", "A,T", "0/1")])
    assert seen["A,T"][1] == {HIGH}, seen


def test_a_lookup_by_one_of_the_rsids_finds_the_joined_row(tmp_path):
    from allelix.annotators.gnomad import GnomadAnnotator

    data = caches(tmp_path / "data", gnomad=[(JOINED, "G", "A")])
    with GnomadAnnotator(data) as gnomad:
        rows = gnomad.bulk_resolve_rsids_from_positions({("1", P38)})
        assert sorted(r for _ref, _alt, r in rows[("1", P38)]) == sorted([HIGH, LOW])
        assert gnomad.bulk_resolve_coordinates({LOW}) == {LOW: [("1", P38, "G", "A")]}
        assert gnomad.bulk_lookup({LOW}) == {LOW: 0.01}
        assert gnomad.bulk_lookup_by_alt({(LOW, "A")}) == {(LOW, "A"): 0.01}
        assert gnomad.lookup(HIGH) == 0.01


@pytest.mark.parametrize("ask", ["first", "middle", "last"])
def test_a_fresh_lookup_by_any_of_the_rsids_finds_the_joined_row(tmp_path, ask):
    # no position read comes first: a lookup by one name alone finds the row
    from allelix.annotators.gnomad import GnomadAnnotator

    names = ["rs880271297", "rs880271298", LOW]
    rsid = names[["first", "middle", "last"].index(ask)]
    data = caches(tmp_path / "data", gnomad=[(";".join(names), "G", "A")])
    with GnomadAnnotator(data) as gnomad:
        assert gnomad.bulk_resolve_coordinates({rsid}) == {rsid: [("1", P38, "G", "A")]}
    with GnomadAnnotator(data) as gnomad:
        assert gnomad.bulk_lookup({rsid}) == {rsid: 0.01}
    with GnomadAnnotator(data) as gnomad:
        assert gnomad.bulk_lookup_by_alt({(rsid, "A")}) == {(rsid, "A"): 0.01}
    with GnomadAnnotator(data) as gnomad:
        assert gnomad.lookup(rsid) == 0.01


def test_export_plink_codes_the_one_name_by_gnomads_ref_and_alt(tmp_path):
    # the .bim row takes gnomAD's pair, REF first, as the joined text found it before
    data = caches(tmp_path / "data", gnomad=[(JOINED, "G", "A"), (JOINED, "G", "T")])
    source = vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A", "1/0")])
    prefix = tmp_path / "out"
    args = ["export", "plink", source, "-o", prefix, "--data-dir", data, "--build", "GRCh38"]
    result = invoke(args)
    assert result.exit_code == 0, result.output[-800:]
    rows = [r.split("\t") for r in prefix.with_suffix(".bim").read_text().splitlines()]
    assert [(r[1], r[4], r[5]) for r in rows if r[3] == str(P38)] == [(LOW, "G", "A")], rows
