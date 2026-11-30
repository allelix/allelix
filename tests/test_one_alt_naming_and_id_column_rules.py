"""A record of one real ALT, its ID column and its findings, by the naming chain's rules.

Synthetic caches and VCFs only. Each case states one rule:

- a padded one-ALT indel is looked up in its trimmed form, as 2.7.1 looked it
  up (ADR-0061); only a multi-ALT record matches identity indel rows as written;
- a written rsID rejected only because the identity table places it on a
  sibling record's ALT at the same position drops the name and keeps the call,
  whose finding is reported without an rsID; one record's rejection is counted
  once;
- where ``ALLELIX_SOURCE_ID`` was read, the ID column is the current result:
  the current name, else the decoded source ID;
- CSQ names a record with every record the analysis reads at its position, and
  a no-call's ALTs by the chain, at every genotype;
- ClinVar names a one-ALT record only where exactly one distinct rsID is on
  its ALT; otherwise the chain goes on;
- the indexed ``extract`` reads ``ALLELIX_SOURCE_ID`` as the sequential path
  does;
- a listed rsID is bound by any non-list source that ties it to the record's
  ALT, gnomAD's exact row included;
- beside other records, a listed name another ALT's placement or ClinVar own
  row carries is skipped, as a written one is;
- the documented changes from 2.7.1: a first listed rsID placed elsewhere
  gives way to the next, a no-call sibling's rsID is answered by ``extract``,
  and a recovered name replaces a rejected written one in the ID column and in
  ``export plink``.
"""

import contextlib
import gzip
import json
import re
import sqlite3
from pathlib import Path
from types import SimpleNamespace

import pytest
from click.testing import CliRunner
from consequence_output_helpers import transcripts

from allelix.annotators.clinvar import clinvar_db_filename, clinvar_record_name
from allelix.cli import main
from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION, GNOMAD_SCHEMA_VERSION
from allelix.databases.gwas_loader import _CATEGORIZER_VERSION
from allelix.databases.rsid_identity_loader import write_identity_db
from allelix.databases.schema import CLINVAR_SCHEMA, GNOMAD_SCHEMA, GWAS_SCHEMA

ROOT = Path(__file__).resolve().parents[1]
P38 = 777201
R1, R2, R3 = "rs880271201", "rs880271202", "rs880271203"
RX = "rs880271209"
RD = "rs880271205"
RM = "rs880000201"


def _stamp(c, name, n, tag):
    c.execute(
        "INSERT INTO database_versions(name,source_url,version,downloaded_at,record_count,"
        "local_version_tag) VALUES (?,?,?,?,?,?)",
        (name, "test://offline", "synthetic", "2026-01-01", n, tag),
    )


def caches(d, *, clinvar=(), identity=(), gwas=(), gnomad=(), identity_on=None):
    """clinvar/identity rows: (rsid, pos38, ref, alt) on chr1, GRCh37 = pos38 - 100;
    gnomad rows: (pos38, ref, alt, rsid); gwas rows: (rsid, risk allele)."""
    d.mkdir(parents=True, exist_ok=True)
    for build in ("GRCh37", "GRCh38"):
        with contextlib.closing(sqlite3.connect(d / clinvar_db_filename(build))) as c, c:
            c.executescript(CLINVAR_SCHEMA)
            for i, (rid, pos38, ref, alt) in enumerate(clinvar):
                c.execute(
                    "INSERT INTO clinvar_variants(rsid,chromosome,position,ref,alt,gene,"
                    "clinical_significance,aggregate,condition,review_status,allele_id) VALUES "
                    "(?,'1',?,?,?,'VERIFYGENE','Pathogenic','Pathogenic',?,"
                    "'criteria provided, single submitter',?)",
                    (
                        rid,
                        pos38 if build == "GRCh38" else pos38 - 100,
                        ref,
                        alt,
                        f"Synthetic verification {i}",
                        88101 + i,
                    ),
                )
            _stamp(
                c, clinvar_record_name(build), len(clinvar), f"iv:{CLINVAR_INTERPRETER_VERSION}"
            )
    write_identity_db(
        [(r, "1", p - 100, ref, alt, p, ref, alt, 0) for r, p, ref, alt in identity],
        d / "rsid_identity.sqlite",
        version="synthetic",
        source_url="test://offline",
        downloaded_at="2026-01-01",
    )
    with contextlib.closing(sqlite3.connect(d / "gnomad.sqlite")) as c, c:
        c.executescript(GNOMAD_SCHEMA)
        for pos, ref, alt, rsid in gnomad:
            c.execute(
                "INSERT INTO gnomad_frequencies(chrom,pos,ref,alt,rsid,af,af_popmax) "
                "VALUES ('1',?,?,?,?,0.01,0.01)",
                (pos, ref, alt, rsid),
            )
        _stamp(c, "gnomad", len(gnomad), f"sv:{GNOMAD_SCHEMA_VERSION}")
    with contextlib.closing(sqlite3.connect(d / "gwas.sqlite")) as c, c:
        c.executescript(GWAS_SCHEMA)
        for rid, risk in gwas:
            c.execute(
                "INSERT INTO gwas_associations(rsid,risk_allele,trait,p_value,gene,"
                "study_accession,trait_category) VALUES (?,?,?,1e-30,'VERIFYGENE',?,'disease')",
                (rid, risk, f"Verification trait {rid}", f"GCST{rid[-4:]}"),
            )
        _stamp(c, "gwas", len(gwas), f"cv:{_CATEGORIZER_VERSION}")
    cfg = {
        "clinvar": bool(clinvar),
        "rsid_identity": bool(identity) if identity_on is None else identity_on,
        "gnomad": bool(gnomad),
        "gwas": bool(gwas),
        "pharmgkb": False,
        "snpedia": False,
        "cadd": False,
        "alphamissense": False,
        "transcripts": False,
    }
    (d / "config.toml").write_text(
        "[sources]\n" + "".join(f"{k}={str(v).lower()}\n" for k, v in cfg.items())
    )
    return d


LENGTHS = {"GRCh38": 248956422, "GRCh37": 249250621}


def vcf(path, rows, build="GRCh38"):
    """rows: (pos, id, ref, alt, gt[, filter]) on chr1; unrelated flanks keep it analyzable."""
    text = (
        f"##fileformat=VCFv4.2\n##contig=<ID=1,length={LENGTHS[build]}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    for row in [(100001, ".", "G", "T", "0/1"), *rows, (999991, ".", "G", "T", "0/1")]:
        pos, rid, ref, alt, gt = row[:5]
        filt = row[5] if len(row) > 5 else "PASS"
        text += f"1\t{pos}\t{rid}\t{ref}\t{alt}\t99\t{filt}\t.\tGT:GQ:DP\t{gt}:99:30\n"
    path.write_text(text, encoding="utf-8")
    return path


def invoke(args):
    return CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(main, [str(a) for a in args])


def analyze(data, source, out, *extra, build="GRCh38"):
    result = invoke(
        [
            "analyze",
            source,
            "--data-dir",
            data,
            "--no-update",
            "--build",
            build,
            "--gwas-all",
            "--gwas-min-magnitude",
            "0",
            "--min-magnitude",
            "0",
            "--include-benign",
            "--output",
            out,
            *extra,
        ]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    return json.loads(out.read_text())


def extract_genotypes(data, source, snps, build="grch38"):
    """{rsid: genotype cell} from extract's table ('not in file' where it says so)."""
    result = invoke(
        ["extract", source, "--data-dir", data, "--snps", ",".join(snps), "--build", build]
    )
    assert result.exit_code == 0, result.output[-2000:]
    out = {}
    for line in result.output.splitlines():
        cells = [c.strip() for c in re.split(r"[│|]", line)]
        for s in snps:
            if s in cells:
                rest = [c for c in cells[cells.index(s) + 1 :] if c]
                out[s] = rest[2] if len(rest) >= 3 else ""
    return out


def findings(report, source):
    return {(a["rsid"], a.get("alt")) for a in report["annotations"] if a["source"] == source}


def warning(report, code):
    return next(
        (w.get("count") for w in report.get("report_warnings", []) if w["code"] == code), 0
    )


def data_lines(path, pos):
    return [
        line.split("\t")
        for line in path.read_text().splitlines()
        if line and line[0] != "#" and line.split("\t")[1] == str(pos)
    ]


def info(cols, key):
    m = re.search(r"(?:^|;)" + key + r"=([^;\t]+)", cols[7])
    return m.group(1) if m else None


def csq_names(out_vcf, cols):
    """{ALT: set of Existing_variation} from CSQ."""
    header = next(ln for ln in out_vcf.read_text().splitlines() if ln.startswith("##INFO=<ID=CSQ"))
    fields = header.split("Format: ")[1].rstrip('">').split("|")
    at = fields.index("Existing_variation")
    names = {}
    for entry in (info(cols, "CSQ") or "").split(","):
        if entry:
            parts = entry.split("|")
            names.setdefault(parts[0], set()).add(parts[at])
    return names


def docs(name):
    return " ".join((ROOT / name).read_text().split())


# ----- a padded one-ALT indel is looked up in its trimmed form -----


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_padded_one_alt_indel_keeps_the_identity_tables_name(tmp_path, build):
    # GAT>GT, as a split multi-allelic record writes it, trims to GA>G, which the table places
    pos = P38 if build == "GRCh38" else P38 - 100
    data = caches(
        tmp_path / "data",
        identity=[(RD, P38, "GA", "G")],
        clinvar=[("", 555555, "G", "T")],
        gwas=[(RD, "G")],
    )
    src = vcf(tmp_path / "in.vcf", [(pos, ".", "GAT", "GT", "0/1")], build)
    out_vcf = tmp_path / "o.vcf"
    analyze(data, src, tmp_path / "o.json", "--vcf-out", out_vcf, build=build)
    (rec,) = data_lines(out_vcf, pos)
    got = extract_genotypes(data, src, [RD], build=build.lower())
    assert (rec[2], got[RD]) == (RD, "GAT/GT"), (rec[2], got)


# ----- a rejection only from a sibling's ALT keeps the call -----

SIBLING = {
    "beside_nocall": [(P38, R1, "C", "G", "0/1"), (P38, ".", "C", "T", "./.")],
    "beside_filtered": [(P38, R1, "C", "G", "0/1"), (P38, ".", "C", "T", "0/1", "LowQual")],
    "two_hets": [(P38, R1, "C", "G", "0/1"), (P38, ".", "C", "T", "0/1")],
    "nocall_first": [(P38, ".", "C", "T", "./."), (P38, R1, "C", "G", "0/1")],
}


def _sibling_data(root):
    return caches(
        root,
        identity=[(R1, P38, "C", "T")],
        clinvar=[("", P38, "C", "G"), ("", P38, "C", "T")],
    )


@pytest.mark.parametrize("case", list(SIBLING))
def test_a_half_call_keeps_its_finding_when_its_rsid_is_placed_on_a_siblings_alt(tmp_path, case):
    # the identity table places the G record's written rsID on the C>T sibling only
    report = analyze(
        _sibling_data(tmp_path / "data"),
        vcf(tmp_path / "in.vcf", SIBLING[case]),
        tmp_path / "o.json",
    )
    assert ("", "G") in findings(report, "clinvar"), findings(report, "clinvar")
    assert (R1, "G") not in findings(report, "clinvar")


def test_one_records_rejected_written_name_is_counted_once(tmp_path):
    report = analyze(
        _sibling_data(tmp_path / "data"),
        vcf(tmp_path / "in.vcf", SIBLING["two_hets"]),
        tmp_path / "o.json",
    )
    assert warning(report, "identity_locus_conflict") == 1, report["report_warnings"]


# ----- a reread writes the current result into the ID column -----


@pytest.mark.parametrize("later", ["no_placement_now", "placed_elsewhere_now"])
def test_reannotating_writes_no_stale_rsid_into_the_id_column(tmp_path, later):
    data1 = caches(tmp_path / "d1", identity=[(R1, P38, "C", "G")], clinvar=[("", P38, "C", "G")])
    first = tmp_path / "o1.vcf"
    analyze(
        data1,
        vcf(tmp_path / "in.vcf", [(P38, ".", "C", "G", "0/1")]),
        tmp_path / "o1.json",
        "--vcf-out",
        first,
    )
    assert data_lines(first, P38)[0][2] == R1
    ident = [] if later == "no_placement_now" else [(R1, 555000, "C", "G")]
    data2 = caches(
        tmp_path / "d2", identity=ident, identity_on=True, clinvar=[("", P38, "C", "G")]
    )
    second = tmp_path / "o2.vcf"
    report = analyze(data2, first, tmp_path / "o2.json", "--vcf-out", second)
    assert {rsid for rsid, alt in findings(report, "clinvar") if alt == "G"} == {""}
    (rec,) = data_lines(second, P38)
    # the current result names nothing: the ID column is the decoded source ID
    assert rec[2] == ".", rec[2]
    assert info(rec, "ALLELIX_SOURCE_ID") is not None


# ----- CSQ names do not depend on the genotype -----


def _csq_case(root, monkeypatch, rows, sequence, identity, clinvar, alt):
    data = caches(root / "data", identity=identity, clinvar=clinvar)
    transcripts(data, root / "tx", monkeypatch, "GRCh38", P38, sequence)
    out_vcf = root / "o.vcf"
    analyze(data, vcf(root / "in.vcf", rows), root / "o.json", "--vcf-out", out_vcf)
    rec = next(c for c in data_lines(out_vcf, P38) if alt in c[4].split(","))
    return csq_names(out_vcf, rec).get(alt, set())


@pytest.mark.parametrize("gt", ["0/0", "0/1", "./."])
def test_an_uncalled_padded_record_is_named_with_its_site_in_csq(tmp_path, monkeypatch, gt):
    # CA>GA is C>G with a padding base, beside C>T 0/1; the table places R1 on C>T only
    names = _csq_case(
        tmp_path,
        monkeypatch,
        [(P38, R1, "CA", "GA", gt), (P38, ".", "C", "T", "0/1")],
        "CAG",
        [(R1, P38, "C", "T")],
        [("", P38, "C", "G"), ("", P38, "C", "T")],
        "GA",
    )
    assert R1 not in names, names


@pytest.mark.parametrize("gt", ["0/1", "0/2", "0/0", "./."])
def test_a_no_call_multi_alt_record_is_named_by_the_chain_in_csq(tmp_path, monkeypatch, gt):
    # RM is written, placed elsewhere by the table, and ClinVar's T>A row carries it: at every
    # genotype the ALTs have the chain's names
    data = caches(
        tmp_path / "data",
        identity=[(RM, 555000, "T", "A")],
        clinvar=[(RM, P38, "T", "A"), ("", P38, "T", "C")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "TAG")
    out_vcf = tmp_path / "o.vcf"
    analyze(
        data,
        vcf(tmp_path / "in.vcf", [(P38, RM, "T", "A,C", gt)]),
        tmp_path / "o.json",
        "--vcf-out",
        out_vcf,
    )
    (rec,) = data_lines(out_vcf, P38)
    reference = tmp_path / "ref"
    data_ref = caches(
        reference / "data",
        identity=[(RM, 555000, "T", "A")],
        clinvar=[(RM, P38, "T", "A"), ("", P38, "T", "C")],
    )
    transcripts(data_ref, reference / "tx", monkeypatch, "GRCh38", P38, "TAG")
    ref_vcf = reference / "o.vcf"
    analyze(
        data_ref,
        vcf(reference / "in.vcf", [(P38, RM, "T", "A,C", "0/1")]),
        reference / "o.json",
        "--vcf-out",
        ref_vcf,
    )
    (ref_rec,) = data_lines(ref_vcf, P38)
    assert csq_names(out_vcf, rec) == csq_names(ref_vcf, ref_rec)


# ----- ClinVar names a one-ALT record only by one rsID -----


def test_a_one_alt_record_clinvar_holds_under_two_rsids_goes_on_to_the_identity_table(tmp_path):
    data = caches(
        tmp_path / "data",
        clinvar=[(R2, P38, "G", "A"), (R1, P38, "G", "A")],
        identity=[(R1, P38, "G", "A")],
        gwas=[(R1, "A"), (R2, "A")],
    )
    report = analyze(
        data, vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A", "0/1")]), tmp_path / "o.json"
    )
    assert findings(report, "gwas") == {(R1, "A")}, findings(report, "gwas")


def test_a_one_alt_record_clinvar_holds_under_two_rsids_is_unnamed_without_other_sources(
    tmp_path,
):
    data = caches(tmp_path / "data", clinvar=[(R2, P38, "G", "A"), (R1, P38, "G", "A")])
    out_vcf = tmp_path / "o.vcf"
    analyze(
        data,
        vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A", "0/1")]),
        tmp_path / "o.json",
        "--vcf-out",
        out_vcf,
    )
    assert data_lines(out_vcf, P38)[0][2] == "."


def test_a_one_alt_record_clinvar_holds_under_one_rsid_is_named_by_it(tmp_path):
    data = caches(tmp_path / "data", clinvar=[(R2, P38, "G", "A"), (R2, P38, "G", "A")])
    out_vcf = tmp_path / "o.vcf"
    analyze(
        data,
        vcf(tmp_path / "in.vcf", [(P38, ".", "G", "A", "0/1")]),
        tmp_path / "o.json",
        "--vcf-out",
        out_vcf,
    )
    assert data_lines(out_vcf, P38)[0][2] == R2


# ----- the indexed extract reads the source ID as the sequential path does -----


class _Index:
    """A tabix double over the rows of one file."""

    def __init__(self, path):
        opener = gzip.open if Path(path).suffix == ".gz" else open
        with opener(path, "rt") as handle:
            self.rows = [line.rstrip("\n") for line in handle if not line.startswith("#")]
        self.contigs = tuple(dict.fromkeys(r.split("\t")[0] for r in self.rows))

    def fetch(self, chrom, start, stop):
        if chrom not in self.contigs:
            raise ValueError("contig absent from index")
        return [
            r
            for r in self.rows
            if r.split("\t")[0] == chrom
            and int(r.split("\t")[1]) - 1 < stop
            and int(r.split("\t")[1]) + len(r.split("\t")[3]) - 1 > start
        ]

    def close(self):
        pass


def test_indexed_extract_reads_the_input_id_as_the_sequential_path_does(tmp_path):
    from allelix.cli import utility
    from allelix.parsers.vcf import VcfParser

    d0 = caches(tmp_path / "d0", gnomad=[(P38, "C", "G", R1)], clinvar=[("", P38, "C", "G")])
    first = tmp_path / "o1.vcf"
    analyze(
        d0,
        vcf(tmp_path / "in.vcf", [(P38, ".", "C", "G", "0/1")]),
        tmp_path / "o1.json",
        "--vcf-out",
        first,
    )
    d1 = caches(tmp_path / "d1", gnomad=[(P38, "C", "T", R1)], clinvar=[("", P38, "C", "G")])
    seq = utility._sequential_extract(VcfParser(), first, {R1}, d1, "GRCh38")
    idx = utility._execute_tabix_extract(
        first, {R1}, None, d1, SimpleNamespace(TabixFile=_Index), "GRCh38"
    )
    assert idx is not None

    def pack(found):
        return {k: (v.position, v.allele1, v.allele2) for k, v in found.items()}

    assert pack(idx) == pack(seq), (pack(idx), pack(seq))


# ----- a listed rsID is bound by any non-list source -----


def test_a_listed_rsid_gnomads_row_ties_to_the_alt_is_bound_on_a_one_alt_record(tmp_path):
    data = caches(tmp_path / "data", gnomad=[(P38, "G", "T", R3)], clinvar=[("", P38, "G", "T")])
    report = analyze(
        data, vcf(tmp_path / "in.vcf", [(P38, f"{R3};{R2}", "G", "T", "0/1")]), tmp_path / "o.json"
    )
    assert warning(report, "listed_rsid_unbound") == 1, report["report_warnings"]


# ----- beside other records a listed name gets the written name's guard -----


def test_a_split_records_finding_is_never_labelled_by_another_alts_listed_rsid(tmp_path):
    data = caches(
        tmp_path / "data", clinvar=[("", P38, "C", "A"), (R3, P38, "C", "T")], identity_on=True
    )
    rows = [(P38, f"{R3};{R2}", "C", "A", "1/0"), (P38, f"{R3};{R2}", "C", "T", "0/1")]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json")
    assert (R3, "A") not in findings(report, "clinvar"), findings(report, "clinvar")
    assert (R3, "T") in findings(report, "clinvar")


def test_a_split_sites_clinvar_own_row_placed_at_another_locus_is_its_records_conflict(
    tmp_path, monkeypatch
):
    # ClinVar's C>G row carries RX, which the table places at another locus; the file never
    # wrote RX. G's record is the whole-call conflict, as in 2.7.1: no G finding, RX nowhere,
    # counted once with no dropped name; rejection belongs to a source and an ALT, so T's
    # record keeps its own call
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "C", "T"), (RX, 555000, "C", "G")],
        clinvar=[(RX, P38, "C", "G"), ("", P38, "C", "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "CAG")
    out_vcf = tmp_path / "o.vcf"
    rows = [(P38, ".", "C", "T", "1/0"), (P38, ".", "C", "G", "0/1")]
    report = analyze(
        data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json", "--vcf-out", out_vcf
    )
    g_rec = next(c for c in data_lines(out_vcf, P38) if c[4] == "G")
    assert not [f for f in findings(report, "clinvar") if f[1] == "G"], findings(report, "clinvar")
    assert RX not in {a["rsid"] for a in report["annotations"]}
    assert RX not in csq_names(out_vcf, g_rec).get("G", set())
    assert warning(report, "identity_locus_conflict") == 1
    assert warning(report, "position_found_rsid_dropped") == 0
    assert (R1, "T") in findings(report, "clinvar"), findings(report, "clinvar")


# ----- the documented changes from 2.7.1 -----


def test_a_first_listed_rsid_placed_elsewhere_gives_way_to_the_next(tmp_path):
    data = caches(
        tmp_path / "data", identity=[(RX, 555000, "G", "T")], clinvar=[("", P38, "G", "T")]
    )
    out_vcf = tmp_path / "o.vcf"
    report = analyze(
        data,
        vcf(tmp_path / "in.vcf", [(P38, f"{RX};{R2}", "G", "T", "0/1")]),
        tmp_path / "o.json",
        "--vcf-out",
        out_vcf,
    )
    assert (R2, "T") in findings(report, "clinvar"), findings(report, "clinvar")
    assert warning(report, "identity_locus_conflict") == 0


@pytest.mark.parametrize("gt", ["1/1", "0/1"])
def test_extract_answers_a_no_call_siblings_rsid_beside_a_passing_call(tmp_path, gt):
    data = caches(tmp_path / "data", identity_on=True, clinvar=[("", 555555, "G", "T")])
    src = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A", gt), (P38, R2, "G", "T", "./.")])
    assert extract_genotypes(data, src, [R2])[R2] == "-/-"


def test_a_recovered_name_replaces_a_written_one_rejected_by_a_sibling_alt_in_the_id_column(
    tmp_path,
):
    # G's written R1 is placed on the sibling record's T at this position: the name is dropped
    # and the call goes on under the table's R3 on G, which replaces R1 in the ID column
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "C", "T"), (R3, P38, "C", "G")],
        clinvar=[("", P38, "C", "G"), ("", P38, "C", "T")],
    )
    out_vcf = tmp_path / "o.vcf"
    rows = [(P38, ".", "C", "T", "1/0"), (P38, R1, "C", "G", "0/1")]
    analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json", "--vcf-out", out_vcf)
    g_rec = next(c for c in data_lines(out_vcf, P38) if c[4] == "G")
    assert g_rec[2] == R3, g_rec[2]
    assert info(g_rec, "ALLELIX_SOURCE_ID") is not None


def test_a_written_rsid_placed_at_another_locus_is_its_records_conflict_and_keeps_its_id(tmp_path):
    # G's written RX is placed at another locus: G's record is the whole-call conflict, as in
    # 2.7.1, and the table's R3 on G does not rescue it; its ID column stays as written
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "C", "T"), (R3, P38, "C", "G"), (RX, 555000, "C", "G")],
        clinvar=[("", P38, "C", "G"), ("", P38, "C", "T")],
    )
    out_vcf = tmp_path / "o.vcf"
    rows = [(P38, R1, "C", "T", "1/0"), (P38, RX, "C", "G", "0/1")]
    report = analyze(
        data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json", "--vcf-out", out_vcf
    )
    g_rec = next(c for c in data_lines(out_vcf, P38) if c[4] == "G")
    assert g_rec[2] == RX, g_rec[2]
    assert warning(report, "identity_locus_conflict") == 1
    assert not [f for f in findings(report, "clinvar") if f[1] == "G"]


def test_export_plink_writes_the_generated_id_for_a_rejected_written_rsid(tmp_path):
    data = caches(
        tmp_path / "data", identity=[(RX, 555000, "G", "A")], clinvar=[("", P38, "G", "A")]
    )
    src = vcf(tmp_path / "in.vcf", [(P38, RX, "G", "A", "0/1")])
    prefix = tmp_path / "pl"
    result = invoke(
        ["export", "plink", src, "--data-dir", data, "-o", prefix, "--build", "grch38"]
    )
    assert result.exit_code == 0, result.output[-2000:]
    ids = [
        ln.split("\t")[1]
        for ln in Path(f"{prefix}.bim").read_text().splitlines()
        if ln.split("\t")[3] == str(P38)
    ]
    assert ids == [f"1:{P38}:G:A"], ids


# ----- the documents say so -----


def test_formats_scopes_the_written_spelling_identity_rule_to_multi_alt_records():
    text = docs("docs/formats.md")
    assert "An identity row names an indel ALT of a multi-ALT record only when" in text
    assert "A record of one real ALT is looked up in its trimmed form" in text


def test_formats_states_the_one_alt_rule_without_claiming_2_7_1_s_exact_naming():
    text = docs("docs/formats.md")
    assert "is named exactly as 2.7.1 named it" not in text
    assert "the build (or there is no identity table), as 2.7.1 named it" not in text
    assert "else by ClinVar's own rsID for the ALT where exactly one is on it" in text
    assert (
        "else by its first listed rsID that the check does not reject and, beside other records,"
        " that no other ALT's identity placement or ClinVar own rsID carries" in text
    )


def test_formats_says_a_clinvar_own_row_placed_at_another_locus_names_nothing():
    text = docs("docs/formats.md")
    assert "ClinVar's row for the ALT included" not in text
    assert (
        "that the identity table places at another locus names nothing, judged by that placement"
        in text
    )
    assert (
        "ClinVar's own rsID placed only on another ALT at the same position still names its ALT"
        in text
    )


def test_formats_counts_a_listed_name_bound_by_gnomads_exact_row():
    text = docs("docs/formats.md")
    assert "or gnomAD's exact row for that ALT carries the same unrejected rsID" in text


def test_formats_states_the_plink_id_of_a_rejected_written_rsid():
    text = docs("docs/formats.md")
    assert "IDs the input supplies are not changed." not in text
    assert "except a written rsID the identity table places elsewhere" in text


def test_adr_0063_amendment_states_the_rewritten_id_column():
    text = docs("docs/adr/0063-identity-contradiction-rejects-a-call.md")
    assert "the input ID column stays as written" not in text
    assert "the record's input ID is kept in `ALLELIX_SOURCE_ID`" in text


def test_changelog_lists_the_changes_from_2_7_1():
    text = docs("CHANGELOG.md")
    assert "in five cases where 2.7.1 did not" in text
    assert "beside a passing call of another record at its position" in text
    assert (
        "whose first listed rsID the identity table places elsewhere is named by its next"
        " listed rsID" in text
    )
