# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Mixed indexed/fallback lookup parity with synthetic VCFs and caches."""

from __future__ import annotations

import contextlib
import gzip
import sqlite3
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from click.testing import CliRunner

from allelix.cli import main, utility
from allelix.databases.schema import GNOMAD_SCHEMA
from allelix.parsers.vcf import VcfParser, _parse_data_line


def _row(pos, rsid, *, chrom="1", ref="A", alt="G", gt="0/1:99:10", filt="PASS", info="."):
    return f"{chrom}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\t{filt}\t{info}\tGT:GQ:DP\t{gt}\n"


def _write(path, rows, *, samples=("S",), contigs=None):
    if contigs is None:
        contigs = list(dict.fromkeys(row.split("\t")[0] for row in rows))
    text = "##fileformat=VCFv4.2\n"
    for chrom in contigs:
        length = 16569 if chrom in ("M", "MT", "chrM", "chrMT") else 248956422
        text += f"##contig=<ID={chrom},length={length}>\n"
    text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
    text += "".join(rows)
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(text.encode(), mtime=0))
    else:
        path.write_text(text)
    return path


def _cache(path, coords):
    path.mkdir(exist_ok=True)
    with contextlib.closing(sqlite3.connect(path / "gnomad.sqlite")) as conn:
        conn.executescript(GNOMAD_SCHEMA)
        conn.executemany(
            "INSERT INTO gnomad_frequencies (chrom,pos,ref,alt,rsid,af) VALUES (?,?,?,?,?,0.1)",
            coords,
        )
        from allelix.databases._versions import GNOMAD_SCHEMA_VERSION

        conn.execute(
            "INSERT INTO database_versions "
            "(name,source_url,version,downloaded_at,record_count,local_version_tag) "
            "VALUES ('gnomad','test://','synthetic','2001-01-01',?,?)",
            (len(coords), f"sv:{GNOMAD_SCHEMA_VERSION}"),
        )
        conn.commit()
    return path


class _Index:
    def __init__(self, path):
        opener = gzip.open if Path(path).suffix == ".gz" else open
        with opener(path, "rt") as handle:
            self.rows = [line.rstrip() for line in handle if not line.startswith("#")]
        self.contigs = tuple(dict.fromkeys(row.split("\t")[0] for row in self.rows))
        self.queries = []
        self.closed = False

    def fetch(self, chrom, start, stop):
        self.queries.append((chrom, start, stop))
        if chrom not in self.contigs:
            raise ValueError("contig absent from index")
        out = []
        for row in self.rows:
            cols = row.split("\t")
            if cols[0] != chrom:
                continue
            row_start = int(cols[1]) - 1
            row_end = row_start + len(cols[3])
            if len(cols) >= 8:
                for item in cols[7].split(";"):
                    if item.startswith("END="):
                        with contextlib.suppress(ValueError):
                            row_end = max(row_end, int(item[4:]))
            if row_start < stop and row_end > start:
                out.append(row)
        return out

    def close(self):
        self.closed = True


def _pack(found):
    return {
        rsid: (v.chromosome, v.position, v.allele1, v.allele2, v.ref, v.build, v.haploid)
        for rsid, v in found.items()
    }


@pytest.mark.parametrize("mapped", ["hit", "miss", "empty"])
def test_all_requested_but_unfound_ids_share_one_fallback_pass(tmp_path, monkeypatch, mapped):
    path = _write(tmp_path / "mixed.vcf", [_row(100, "rs900500001"), _row(200, "rs900500002")])
    data = _cache(
        tmp_path / "data", [("1", 100 if mapped == "hit" else 110, "A", "G", "rs900500001")]
    )
    if mapped == "empty":
        from allelix.annotators.gnomad import GnomadAnnotator

        monkeypatch.setattr(
            GnomadAnnotator, "bulk_resolve_coordinates", lambda *a: {"rs900500001": []}
        )
    wanted = {"rs900500001", "rs900500002", "rs900500099"}
    original = utility._sequential_extract
    calls = []

    def sequential(parser, source, pending, *args):
        calls.append(set(pending))
        return original(parser, source, pending, *args)

    monkeypatch.setattr(utility, "_sequential_extract", sequential)
    indexed = utility._execute_tabix_extract(
        path, wanted, None, data, SimpleNamespace(TabixFile=_Index), "GRCh38"
    )
    assert indexed is not None
    assert _pack(indexed) == _pack(original(VcfParser(), path, wanted, data, "GRCh38"))
    assert calls == [wanted - {"rs900500001"} if mapped == "hit" else wanted]


def test_pending_fallback_preserves_an_indexed_no_call(tmp_path, monkeypatch):
    path = _write(
        tmp_path / "mixed.vcf",
        [
            _row(100, "rs900500001", gt="./.:99:10"),
            _row(110, "rs900500001", gt="1/1:99:10"),
            _row(200, "rs900500002"),
        ],
    )
    data = _cache(tmp_path / "data", [("1", 100, "A", "G", "rs900500001")])
    original = utility._sequential_extract
    pending = []

    def sequential(parser, source, wanted, *args):
        pending.append(set(wanted))
        return original(parser, source, wanted, *args)

    monkeypatch.setattr(utility, "_sequential_extract", sequential)
    found = utility._execute_tabix_extract(
        path,
        {"rs900500001", "rs900500002"},
        None,
        data,
        SimpleNamespace(TabixFile=_Index),
        "GRCh38",
    )
    assert found is not None and set(found) == {"rs900500001", "rs900500002"}
    assert found["rs900500001"].is_no_call and found["rs900500001"].position == 100
    assert pending == [{"rs900500002"}]


@pytest.mark.parametrize(
    "actual,query",
    [("1", "chr1"), ("chr1", "1"), ("M", "MT"), ("MT", "chrM"), ("chrM", "MT"), ("chrMT", "M")],
)
def test_fetch_uses_actual_index_contigs_in_both_alias_directions(tmp_path, actual, query):
    path = _write(tmp_path / "alias.vcf", [_row(100, "rs900500001", chrom=actual)])
    index = _Index(path)
    found = utility._fetch_rows(index, query, 100, 0, _parse_data_line)
    assert len(found) == 1 and found[0].rsid == "rs900500001"
    assert index.queries == [(actual, 99, 100)]


def test_missing_index_contig_does_not_guess_a_name(tmp_path):
    path = _write(tmp_path / "one.vcf", [_row(100, "rs900500001")], contigs=["1", "chr2"])
    index = _Index(path)
    assert utility._fetch_rows(index, "2", 100, 0, _parse_data_line) == []
    assert index.queries == []


def test_alias_traversal_follows_index_order_and_filters_overlaps(tmp_path):
    path = _write(
        tmp_path / "aliases.vcf",
        [
            _row(99, "rs900500099", chrom="chrM", ref="AA", alt="A"),
            _row(100, "rs900500001", chrom="chrM"),
            _row(100, "rs900500002", chrom="MT"),
        ],
    )
    index = _Index(path)
    found = utility._fetch_rows(index, "M", 100, 0, _parse_data_line)
    assert [v.rsid for v in found] == ["rs900500001", "rs900500002"]
    assert index.queries == [("chrM", 99, 100), ("MT", 99, 100)]


@pytest.mark.parametrize(
    "gt,alt,filt",
    [
        ("0/1:99:10", "G", "PASS"),
        ("0/1:99:10", "G", "q10"),
        ("0/1:3:10", "G", "PASS"),
        ("0/1:99:0", "G", "PASS"),
        ("./1:99:10", "G", "PASS"),
        ("./.:99:10", "G", "PASS"),
        ("1:99:10", "G", "PASS"),
        ("1/2:99:10", "G,C", "PASS"),
        ("0/0:99:10", "G", "PASS"),
        ("0/1:99:10", "<DEL>", "PASS"),
        ("0/0:99:10", "<NON_REF>", "PASS"),
    ],
)
def test_mixed_indexed_fallback_preserves_quality_rules(tmp_path, gt, alt, filt):
    path = _write(
        tmp_path / "quality.vcf",
        [
            _row(100, "rs900500001", gt=gt, alt=alt, filt=filt, info="END=105"),
            _row(200, "rs900500002", gt=gt, alt=alt, filt=filt, info="END=205"),
            _row(300, "rs900500090"),
        ],
    )
    data = _cache(tmp_path / "data", [("1", 100, "A", "G", "rs900500001")])
    wanted = {"rs900500001", "rs900500002"}
    indexed = utility._execute_tabix_extract(
        path, wanted, None, data, SimpleNamespace(TabixFile=_Index), "GRCh38"
    )
    assert indexed is not None
    assert _pack(indexed) == _pack(
        utility._sequential_extract(VcfParser(), path, wanted, data, "GRCh38")
    )


def test_repeated_interval_queries_are_fetched_once(tmp_path):
    path = _write(
        tmp_path / "same-site.vcf", [_row(100, "rs900500001"), _row(100, "rs900500002", alt="C")]
    )
    data = _cache(
        tmp_path / "data",
        [("1", 100, "A", alt, r) for alt, r in (("G", "rs900500001"), ("C", "rs900500002"))],
    )
    opened = []

    def index(source):
        obj = _Index(source)
        opened.append(obj)
        return obj

    found = utility._execute_tabix_extract(
        path,
        {"rs900500001", "rs900500002"},
        None,
        data,
        SimpleNamespace(TabixFile=index),
        "GRCh38",
    )
    assert found is not None and len(found) == 2
    assert opened[0].queries.count(("1", 99, 100)) == 1
    assert opened[0].closed


@pytest.mark.parametrize("placed", [False, True])
@pytest.mark.parametrize("indexed", [False, True])
def test_cli_plain_and_indexed_mixed_lookup_have_identical_tables(
    tmp_path, monkeypatch, placed, indexed
):
    rows = [_row(100, "rs900500001"), _row(200, "rs900500002")]
    plain = _write(tmp_path / "same.vcf", rows)
    compressed = _write(tmp_path / "same.vcf.gz", rows)
    if indexed:
        compressed.with_suffix(".gz.tbi").write_bytes(b"synthetic index double")
    data = _cache(
        tmp_path / "data", [("1", 100, "A", "G", "rs900500001" if placed else "rs900500088")]
    )
    monkeypatch.setitem(
        sys.modules, "pysam", SimpleNamespace(TabixFile=_Index, set_verbosity=lambda _level: 0)
    )
    outputs = []
    for path in (plain, compressed):
        result = CliRunner(env={"COLUMNS": "140"}).invoke(
            main,
            [
                "extract",
                str(path),
                "--snps",
                "rs900500001,rs900500002,rs900500099",
                "--data-dir",
                str(data),
                "--build",
                "grch38",
            ],
        )
        assert result.exit_code == 0, result.output
        outputs.append(" ".join(result.output.replace(path.name, "source").split()))
    assert outputs[0] == outputs[1]
    assert outputs[1].count("rs900500001") == outputs[1].count("rs900500002") == 1


@pytest.mark.parametrize("sample", [None, "absent", "S2"])
def test_mixed_indexed_sample_binding_matches_stream(tmp_path, sample):
    rows = [
        _row(pos, rsid).rstrip() + "\t1/1:99:10\n"
        for pos, rsid in ((100, "rs900500001"), (200, "rs900500002"))
    ]
    path = _write(tmp_path / "samples.vcf", rows, samples=("S1", "S2"))
    data = _cache(tmp_path / "data", [("1", 100, "A", "G", "rs900500001")])
    wanted = {"rs900500001", "rs900500002"}
    found = utility._execute_tabix_extract(
        path, wanted, sample, data, SimpleNamespace(TabixFile=_Index), "GRCh38"
    )
    if sample != "S2":
        assert found is None
    else:
        assert found is not None
        assert _pack(found) == _pack(
            utility._sequential_extract(VcfParser(sample="S2"), path, wanted, data, "GRCh38")
        )
        assert all(v.allele1 == v.allele2 == "G" for v in found.values())


def test_indexed_rsidless_hit_and_unplaced_named_hit_match_stream(tmp_path):
    path = _write(tmp_path / "rsidless.vcf", [_row(100, "."), _row(200, "rs900500002")])
    data = _cache(tmp_path / "data", [("1", 100, "A", "G", "rs900500001")])
    wanted = {"rs900500001", "rs900500002"}
    found = utility._execute_tabix_extract(
        path, wanted, None, data, SimpleNamespace(TabixFile=_Index), "GRCh38"
    )
    assert found is not None and set(found) == wanted
    assert _pack(found) == _pack(
        utility._sequential_extract(VcfParser(), path, wanted, data, "GRCh38")
    )


@pytest.mark.parametrize("actual", ["1", "chr1", "M", "MT", "chrM", "chrMT"])
def test_real_tabix_mixed_lookup_matches_stream(tmp_path, actual):
    pysam = pytest.importorskip("pysam")
    plain = _write(
        tmp_path / "real.vcf",
        [
            _row(100, "rs900500001", chrom=actual),
            _row(200, "rs900500002", chrom=actual),
        ],
    )
    compressed = tmp_path / "real.vcf.gz"
    pysam.tabix_compress(str(plain), str(compressed), force=True)
    pysam.tabix_index(str(compressed), preset="vcf", force=True)
    canonical = "MT" if actual in ("M", "MT", "chrM", "chrMT") else "1"
    data = _cache(tmp_path / "data", [(canonical, 100, "A", "G", "rs900500001")])
    wanted = {"rs900500001", "rs900500002"}
    indexed = utility._try_tabix_extract(compressed, wanted, None, data, "GRCh38")
    assert indexed is not None
    assert _pack(indexed) == _pack(
        utility._sequential_extract(VcfParser(), compressed, wanted, data, "GRCh38")
    )


@pytest.mark.parametrize("use_index", [False, True])
@pytest.mark.parametrize("snps_arg", ["RS1801133", "Rs1801133", "RS1801133,rs1801133"])
def test_extract_normalizes_rsid_capitalization(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, use_index: bool, snps_arg: str
) -> None:
    """Mixed-case rsIDs normalize to lowercase and deduplicate in both extract paths."""
    vcf_name = "case.vcf.gz" if use_index else "case.vcf"
    path = _write(
        tmp_path / vcf_name,
        [_row(11796321, "rs1801133", chrom="1", ref="G", alt="A", gt="0/1:99:20")],
    )
    data = _cache(tmp_path / "data", [("1", 11796321, "G", "A", "rs1801133")])
    index: _Index | None = None
    if use_index:
        (tmp_path / f"{vcf_name}.tbi").write_bytes(b"idx")
        index = _Index(path)
        monkeypatch.setitem(
            sys.modules,
            "pysam",
            SimpleNamespace(TabixFile=lambda p: index, set_verbosity=lambda _v: 0),
        )

    res = CliRunner().invoke(
        main,
        ["extract", str(path), "--snps", snps_arg, "--data-dir", str(data)],
    )
    assert res.exit_code == 0, res.output
    assert res.output.count("rs1801133") == 1
    assert "RS1801133" not in res.output
    assert "not in file" not in res.output
    assert "G/A" in res.output
    if index is not None:
        assert index.queries


def test_extract_matches_uppercase_array_rsid_and_exact_vendor_ids(tmp_path: Path) -> None:
    """Uppercase array rsIDs match normalized requests; non-rsID probes match exact casing."""
    array = tmp_path / "chip.txt"
    array.write_text(
        "# This data file generated by 23andMe\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "RS1801133\t1\t11856378\tAG\n"
        "i713426\t17\t41276045\tDD\n"
        "VG01S1234\t1\t200000\tCC\n"
        "RSPO1\t1\t300000\tTT\n",
        encoding="utf-8",
    )
    res = CliRunner().invoke(
        main,
        [
            "extract",
            str(array),
            "--snps",
            "RS1801133,rs1801133,i713426,VG01S1234,RSPO1,vg01s1234",
            "--data-dir",
            str(tmp_path / "empty_data"),
        ],
    )
    assert res.exit_code == 0, res.output
    row_by_id = {}
    for line in res.output.splitlines():
        cells = [c.strip() for c in line.split("│") if c.strip()]
        if cells and cells[0] in ("rs1801133", "i713426", "VG01S1234", "RSPO1", "vg01s1234"):
            row_by_id[cells[0]] = cells
    assert res.output.count("rs1801133") == 1
    assert "RS1801133" not in res.output
    assert row_by_id["rs1801133"][3:6] == ["A/G", "yes", "no"]
    assert row_by_id["i713426"][3:6] == ["D/D", "no", "no"]
    assert row_by_id["VG01S1234"][3:6] == ["C/C", "no", "no"]
    assert row_by_id["RSPO1"][3:6] == ["T/T", "no", "no"]
    # Case-sensitive exact lookup for non-rsID tokens: wrong casing does not match VG01S1234.
    assert row_by_id["vg01s1234"][3] == "not in file"


@pytest.mark.parametrize("use_index", [False, True])
def test_extract_preserves_haploid_alt_ref_block_and_diploid(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, use_index: bool
) -> None:
    """Sequential and real BGZF/tabix extract (no fallback) preserve haploid vs diploid calls."""
    plain = _write(
        tmp_path / "ploidy.vcf",
        [
            "1\t100\trs900600001\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/0:99:20\t1:99:20\n",
            "1\t200\trs900600002\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/0:99:20\t1/1:99:20\n",
            "1\t300\trs900600003\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:99:20\t0:99:20\n",
            "1\t400\trs900600004\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:99:20\t0/0:99:20\n",
            "1\t500\trs900600005\tC\t.\t.\tPASS\t.\tGT:GQ:DP\t0/0:99:20\t0:99:20\n",
            "1\t600\t.\tT\t<NON_REF>\t.\tPASS\tEND=650\tGT:GQ:DP\t0/0:99:20\t0:99:20\n",
        ],
        samples=("S1", "S2"),
    )
    data = _cache(
        tmp_path / "data",
        [
            ("1", 100, "A", "G", "rs900600001"),
            ("1", 200, "A", "G", "rs900600002"),
            ("1", 300, "A", "G", "rs900600003"),
            ("1", 400, "A", "G", "rs900600004"),
            ("1", 500, "C", "T", "rs900600005"),
            ("1", 620, "G", "A", "rs900600006"),
        ],
    )
    target = plain
    if use_index:
        import pysam

        target = tmp_path / "ploidy.vcf.gz"
        pysam.tabix_compress(str(plain), str(target), force=True)
        pysam.tabix_index(str(target), preset="vcf", force=True)

        def _forbid_fallback(*_args: object, **_kwargs: object) -> None:
            raise AssertionError("indexed test unexpectedly fell back to sequential scan")

        monkeypatch.setattr(utility, "_sequential_extract", _forbid_fallback)

    res = CliRunner().invoke(
        main,
        [
            "extract",
            str(target),
            "--sample",
            "S2",
            "--snps",
            "rs900600001,rs900600002,rs900600003,rs900600004,rs900600005,rs900600006",
            "--data-dir",
            str(data),
        ],
    )
    assert res.exit_code == 0, res.output
    row_by_id = {}
    for line in res.output.splitlines():
        if "rs90060000" in line:
            cells = [c.strip() for c in line.split("│") if c.strip()]
            row_by_id[cells[0]] = cells
    assert row_by_id["rs900600001"][3:6] == ["G", "no", "no"]
    assert row_by_id["rs900600002"][3:6] == ["G/G", "no", "no"]
    assert row_by_id["rs900600003"][3:6] == ["A", "no", "no"]
    assert row_by_id["rs900600004"][3:6] == ["A/A", "no", "no"]
    assert row_by_id["rs900600005"][3:6] == ["C", "no", "no"]
    assert row_by_id["rs900600006"][3:6] == ["G", "no", "no"]


@pytest.mark.parametrize(("sample_val", "expected_gt"), [("0/0:0", "A"), ("0:0/0", "A/A")])
def test_duplicate_gt_format_key_haploid_ref_parity(
    tmp_path: Path, sample_val: str, expected_gt: str
) -> None:
    """Malformed FORMAT=GT:GT uses the last GT consistently across parser, panel, and extract."""
    from allelix.reports._pipeline import run_analysis

    path = _write(
        tmp_path / "dup_gt.vcf",
        [f"1\t100\trs900600020\tA\tG\t.\tPASS\t.\tGT:GT\t{sample_val}\n"],
    )
    ext = CliRunner().invoke(
        main,
        [
            "extract",
            str(path),
            "--snps",
            "rs900600020",
            "--data-dir",
            str(tmp_path / "empty"),
        ],
    )
    assert ext.exit_code == 0, ext.output
    (row,) = [line for line in ext.output.splitlines() if "rs900600020" in line]
    cells = [c.strip() for c in row.split("│") if c.strip()]
    assert cells[3] == expected_gt

    res = run_analysis(
        path, VcfParser(), [], build_override="GRCh38", panel_rsids=frozenset({"rs900600020"})
    )
    cov = res.panel_coverage([])
    assert cov is not None
    assert cov["variants"][0]["genotype"] == expected_gt


def test_extract_help_describes_declared_ploidy() -> None:
    """extract --help describes file-declared ploidy rather than only diploid genotypes."""
    res = CliRunner().invoke(main, ["extract", "--help"])
    assert res.exit_code == 0
    assert "Print diploid genotypes" not in res.output
    assert "haploid" in res.output


def test_extract_array_haploid_and_stats_clarification(tmp_path: Path) -> None:
    """1-letter array haploid call displays as single allele in extract; stats clarifies label."""
    array = tmp_path / "haploid_chip.txt"
    array.write_text(
        "# This data file generated by 23andMe\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "rs1801133\t1\t11856378\tAG\n"
        "rs900600010\tX\t100000\tG\n"
        "rs900600011\t1\t200000\tCC\n",
        encoding="utf-8",
    )
    ext = CliRunner().invoke(
        main,
        [
            "extract",
            str(array),
            "--snps",
            "rs900600010,rs900600011",
            "--data-dir",
            str(tmp_path / "empty"),
        ],
    )
    assert ext.exit_code == 0, ext.output
    row_by_id = {}
    for line in ext.output.splitlines():
        if "rs90060001" in line:
            cells = [c.strip() for c in line.split("│") if c.strip()]
            row_by_id[cells[0]] = cells
    assert row_by_id["rs900600010"][3:6] == ["G", "no", "no"]
    assert row_by_id["rs900600011"][3:6] == ["C/C", "no", "no"]

    st = CliRunner().invoke(main, ["stats", str(array), "--data-dir", str(tmp_path / "empty")])
    assert st.exit_code == 0, st.output
    assert "Homozygous (incl. haploid)" in st.output
    assert "2 (66.67%)" in st.output


@pytest.mark.parametrize("gt,expected", [("0/0", "G/G"), ("0/1", "G/A"), ("1", "A")])
def test_extract_vcf_vendor_alias_matches_ref_alt_and_haploid(
    tmp_path: Path, gt: str, expected: str
) -> None:
    """VCF ID=rs1801133;VG01S1234 matches --snps VG01S1234 across 0/0, 0/1, and haploid 1."""
    vcf = _write(
        tmp_path / "alias.vcf",
        [f"1\t11796321\trs1801133;VG01S1234\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t{gt}:99:20\n"],
    )
    res = CliRunner().invoke(
        main,
        ["extract", str(vcf), "--snps", "VG01S1234", "--data-dir", str(tmp_path / "empty")],
    )
    assert res.exit_code == 0, res.output
    (row,) = [line for line in res.output.splitlines() if "VG01S1234" in line]
    cells = [c.strip() for c in row.split("│") if c.strip()]
    assert cells[3] == expected


@pytest.mark.parametrize(
    ("with_cache", "use_index"),
    [(False, False), (True, False), (True, True)],
    ids=["no-cache", "gnomad-seq", "gnomad-tabix"],
)
def test_extract_vcf_sole_vendor_id_survives_gnomad_rsid_resolution(
    tmp_path: Path, with_cache: bool, use_index: bool
) -> None:
    """Sole VCF ID=VG01S1234 still matches --snps VG01S1234 even when gnomAD recovers an rsID."""
    plain = _write(
        tmp_path / "vendor.vcf",
        ["1\t11796321\tVG01S1234\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:99:20\n"],
    )
    data = (
        _cache(tmp_path / "data", [("1", 11796321, "G", "A", "rs1801133")])
        if with_cache
        else tmp_path / "empty"
    )
    target = plain
    if use_index:
        import pysam

        target = tmp_path / "vendor.vcf.gz"
        pysam.tabix_compress(str(plain), str(target), force=True)
        pysam.tabix_index(str(target), preset="vcf", force=True)

    snps = "rs1801133,VG01S1234" if with_cache else "VG01S1234"
    res = CliRunner().invoke(
        main,
        ["extract", str(target), "--snps", snps, "--data-dir", str(data)],
    )
    assert res.exit_code == 0, res.output
    row_by_id = {}
    for line in res.output.splitlines():
        cells = [c.strip() for c in line.split("│") if c.strip()]
        if cells and cells[0] in ("rs1801133", "VG01S1234"):
            row_by_id[cells[0]] = cells
    assert row_by_id["VG01S1234"][3:6] == ["G/A", "yes", "no"]
    if with_cache:
        assert row_by_id["rs1801133"][3:6] == ["G/A", "yes", "no"]


@pytest.mark.parametrize("gt,expected", [("0/0", "G/G"), ("0/1", "G/A")])
def test_extract_vcf_rspo1_enforces_exact_case(tmp_path: Path, gt: str, expected: str) -> None:
    """VCF ID=RSPO1 is not an rsID: matches exact RSPO1 and rejects wrong-case rspo1."""
    vcf = _write(
        tmp_path / "rspo1.vcf",
        [f"1\t100\tRSPO1\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t{gt}:99:20\n"],
    )
    res = CliRunner().invoke(
        main,
        ["extract", str(vcf), "--snps", "RSPO1,rspo1", "--data-dir", str(tmp_path / "empty")],
    )
    assert res.exit_code == 0, res.output
    row_by_id = {}
    for line in res.output.splitlines():
        cells = [c.strip() for c in line.split("│") if c.strip()]
        if cells and cells[0] in ("RSPO1", "rspo1"):
            row_by_id[cells[0]] = cells
    assert row_by_id["RSPO1"][3] == expected
    assert row_by_id["rspo1"][3] == "not in file"


def test_extract_vcf_secondary_uppercase_rsid_on_hom_ref(tmp_path: Path) -> None:
    """ID=rs10;RS20 at GT=0/0 matches --snps RS20 even without a placement cache."""
    vcf = _write(
        tmp_path / "secondary_rs.vcf",
        ["1\t100\trs10;RS20\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/0:99:20\n"],
    )
    res = CliRunner().invoke(
        main,
        ["extract", str(vcf), "--snps", "RS20", "--data-dir", str(tmp_path / "empty")],
    )
    assert res.exit_code == 0, res.output
    (row,) = [line for line in res.output.splitlines() if "rs20" in line]
    cells = [c.strip() for c in row.split("│") if c.strip()]
    assert cells[3:6] == ["G/G", "no", "no"]


def test_extract_vcf_lowercase_rs_prefix_vendor_id_allows_rsid_resolution(tmp_path: Path) -> None:
    """Lowercase vendor ID=rspo1 is not an rsID: recovers rs1801133, keeps exact rspo1."""
    vcf = _write(
        tmp_path / "lower_vendor.vcf",
        ["1\t11796321\trspo1\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:99:20\n"],
    )
    data = _cache(tmp_path / "data", [("1", 11796321, "G", "A", "rs1801133")])
    res = CliRunner().invoke(
        main,
        ["extract", str(vcf), "--snps", "rspo1,rs1801133,RSPO1", "--data-dir", str(data)],
    )
    assert res.exit_code == 0, res.output
    row_by_id = {}
    for line in res.output.splitlines():
        cells = [c.strip() for c in line.split("│") if c.strip()]
        if cells and cells[0] in ("rspo1", "rs1801133", "RSPO1"):
            row_by_id[cells[0]] = cells
    assert row_by_id["rspo1"][3:6] == ["G/A", "yes", "no"]
    assert row_by_id["rs1801133"][3:6] == ["G/A", "yes", "no"]
    assert row_by_id["RSPO1"][3] == "not in file"


def test_extract_withheld_split_site_preserves_vendor_aliases(tmp_path: Path) -> None:
    """Contradictory split records report -/- and contradiction notice for rsID and probes."""
    vcf = _write(
        tmp_path / "withheld_alias.vcf",
        [
            "1\t11796321\trs1801133;ProbeA\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t1/1:99:20\n",
            "1\t11796321\trs1801133;ProbeB\tG\tT\t.\tPASS\t.\tGT:GQ:DP\t0/1:99:20\n",
        ],
    )
    res = CliRunner().invoke(
        main,
        [
            "extract",
            str(vcf),
            "--snps",
            "rs1801133,ProbeA,ProbeB,probea",
            "--data-dir",
            str(tmp_path / "empty"),
        ],
    )
    assert res.exit_code == 0, res.output
    row_by_id = {}
    for line in res.output.splitlines():
        cells = [c.strip() for c in line.split("│") if c.strip()]
        if cells and cells[0] in ("rs1801133", "ProbeA", "ProbeB", "probea"):
            row_by_id[cells[0]] = cells
    flat = " ".join(res.output.split())
    for ident in ("rs1801133", "ProbeA", "ProbeB"):
        assert row_by_id[ident][3:6] == ["-/-", "no", "yes"]
        assert f"{ident}: {utility.WITHHELD_SPLIT_SITE_NOTE}" in flat
    assert row_by_id["probea"][3] == "not in file"


def test_extract_withheld_split_site_preserves_multiple_numeric_rsids_and_probes(
    tmp_path: Path,
) -> None:
    """Contradictory split record listing multiple rsIDs retains every numeric rsID and probe."""
    vcf = _write(
        tmp_path / "withheld_multi_rsid.vcf",
        [
            "1\t11796321\trs10;RS20;ProbeA\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t1/1:99:20\n",
            "1\t11796321\trs30;ProbeB\tG\tT\t.\tPASS\t.\tGT:GQ:DP\t0/1:99:20\n",
        ],
    )
    res = CliRunner().invoke(
        main,
        [
            "extract",
            str(vcf),
            "--snps",
            "rs10,RS20,rs30,ProbeA,ProbeB",
            "--data-dir",
            str(tmp_path / "empty"),
        ],
    )
    assert res.exit_code == 0, res.output
    expected_ids = ("rs10", "rs20", "rs30", "ProbeA", "ProbeB")
    row_by_id = {}
    for line in res.output.splitlines():
        cells = [c.strip() for c in line.split("│") if c.strip()]
        if cells and cells[0] in expected_ids:
            row_by_id[cells[0]] = cells
    flat = " ".join(res.output.split())
    for ident in expected_ids:
        assert row_by_id[ident][3:6] == ["-/-", "no", "yes"]
        assert f"{ident}: {utility.WITHHELD_SPLIT_SITE_NOTE}" in flat


def test_unicode_digit_rs_prefix_is_not_treated_as_rsid(tmp_path: Path) -> None:
    """Arabic-Indic digit tokens are not ASCII rsIDs: case is preserved across helpers/extract."""
    from allelix.parsers.vcf import _canonical_rsid, _exact_vendor_tokens
    from allelix.utils.allele import is_rsid, normalize_rsid

    token = "RS\u0661\u0662\u0663"
    wrong_case = token.lower()

    assert not is_rsid(token, case_sensitive=False)
    assert not is_rsid(wrong_case, case_sensitive=False)
    assert normalize_rsid(token) == token
    assert _canonical_rsid(token) == token
    assert _exact_vendor_tokens(token) == (token,)
    assert utility._canonical_extract_id(token) == token

    array = tmp_path / "unicode_id.txt"
    array.write_text(
        "# This data file generated by 23andMe\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        f"{token}\t1\t100000\tAG\n",
        encoding="utf-8",
    )
    arr_res = CliRunner().invoke(
        main,
        [
            "extract",
            str(array),
            "--build",
            "grch38",
            "--snps",
            f"{token},{wrong_case}",
            "--data-dir",
            str(tmp_path / "empty"),
        ],
    )
    assert arr_res.exit_code == 0, arr_res.output
    arr_rows = {}
    for line in arr_res.output.splitlines():
        cells = [c.strip() for c in line.split("│") if c.strip()]
        if cells and cells[0] in (token, wrong_case):
            arr_rows[cells[0]] = cells
    assert arr_rows[token][3:6] == ["A/G", "yes", "no"]
    assert arr_rows[wrong_case][3] == "not in file"

    vcf = _write(
        tmp_path / "unicode_id.vcf",
        [f"1\t11796321\t{token}\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:99:20\n"],
    )
    data = _cache(tmp_path / "data", [("1", 11796321, "G", "A", "rs1801133")])
    vcf_res = CliRunner().invoke(
        main,
        [
            "extract",
            str(vcf),
            "--snps",
            f"{token},{wrong_case},rs1801133",
            "--data-dir",
            str(data),
        ],
    )
    assert vcf_res.exit_code == 0, vcf_res.output
    vcf_rows = {}
    for line in vcf_res.output.splitlines():
        cells = [c.strip() for c in line.split("│") if c.strip()]
        if cells and cells[0] in (token, wrong_case, "rs1801133"):
            vcf_rows[cells[0]] = cells
    assert vcf_rows[token][3:6] == ["G/A", "yes", "no"]
    assert vcf_rows["rs1801133"][3:6] == ["G/A", "yes", "no"]
    assert vcf_rows[wrong_case][3] == "not in file"
