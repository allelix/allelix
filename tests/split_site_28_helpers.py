"""Synthetic 2.8 split-site surfaces, with real tabix and explicit fast-path proof."""

import json
import sqlite3
from contextlib import closing

import pysam
from click.testing import CliRunner
from synthetic_call_fixtures import caches, diploid_sources, write_vcf

from allelix.cli import main, utility


def data(path, bindings, *, resolver="all", genotype="AT"):
    cv = bindings if resolver in ("all", "clinvar") else []
    ident = bindings if resolver in ("all", "identity") else []
    gn = bindings if resolver in ("all", "gnomad") else []
    root = caches(path, cv if bindings else [("rs880271299", "A")], ident, gn, bindings)
    if not bindings:
        for name in ("clinvar.GRCh37.sqlite", "clinvar.GRCh38.sqlite"):
            with closing(sqlite3.connect(root / name)) as c, c:
                c.execute("UPDATE clinvar_variants SET position=position+100")
    for rid in dict.fromkeys(r for r, _a in bindings):
        # The helper creates tables; append the second rsID by duplicating the selected row below.
        if not (root / "pharmgkb.sqlite").exists():
            diploid_sources(root, rid)
            for name, table in (
                ("pharmgkb.sqlite", "pharmgkb_annotations"),
                ("snpedia.sqlite", "snpedia_genotypes"),
            ):
                with closing(sqlite3.connect(root / name)) as c, c:
                    if name.startswith("pharm"):
                        c.execute(f"DELETE FROM {table} WHERE genotype<>?", (genotype,))
                    else:
                        c.execute(f"DELETE FROM {table} WHERE allele1||allele2<>?", (genotype,))
        else:
            with closing(sqlite3.connect(root / "pharmgkb.sqlite")) as c, c:
                cols = [r[1] for r in c.execute("PRAGMA table_info(pharmgkb_annotations)")]
                row = dict(
                    zip(
                        cols,
                        c.execute("SELECT * FROM pharmgkb_annotations LIMIT 1").fetchone(),
                        strict=True,
                    )
                )
                row.pop("id", None)
                row["rsid"] = rid
                row["pgkb_annotation_id"] = str(int(row["pgkb_annotation_id"]) + 100)
                c.execute(
                    f"INSERT INTO pharmgkb_annotations ({','.join(row)}) "
                    f"VALUES ({','.join('?' for _ in row)})",
                    tuple(row.values()),
                )
            with closing(sqlite3.connect(root / "snpedia.sqlite")) as c, c:
                c.execute(
                    "INSERT INTO snpedia_genotypes "
                    "(rsid,allele1,allele2,magnitude,repute,summary,gene,orientation) "
                    "VALUES (?,?,?,6,'Bad','Synthetic full genotype','VERIFYGENE','plus')",
                    (rid, *genotype),
                )
    return root


def source(path, build, shape, ids, *, alts="AT", reverse=False):
    gts = {
        "split": ("1/0", "0/1"),
        "half": ("1/.", "./1"),
        "phased": ("1|0", "0|1"),
        "phased_half": ("1|.", ".|1"),
    }
    if shape == "merged":
        rows = [dict(id=ids[0], alt=",".join(alts), gt="1/2")]
    else:
        rows = [
            dict(id=r, alt=a, gt=g, ps="7" if "phased" in shape else ".")
            for r, a, g in zip(ids, alts, gts[shape], strict=True)
        ]
        if reverse:
            rows.reverse()
    return write_vcf(path, build, rows)


def analyze(root, source, output, build, *, auto=False, extra=()):
    args = [
        "analyze",
        str(source),
        "--data-dir",
        str(root),
        "--no-update",
        "--build",
        "auto" if auto else build,
        "--min-magnitude",
        "0",
        "--gwas-min-magnitude",
        "0",
        "--snpedia-min-magnitude",
        "0",
        "--gwas-all",
        "--output",
        str(output),
        *map(str, extra),
    ]
    result = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(main, args)
    assert result.exit_code == 0, (result.output, repr(result.exception))
    return json.loads(output.read_text()), result.output


def extract(root, path, build, wanted, monkeypatch, *, indexed=False, auto=False):
    if indexed:
        gz = path.with_suffix(".vcf.gz")
        pysam.tabix_compress(str(path), str(gz), force=True)
        pysam.tabix_index(str(gz), preset="vcf", force=True)
        path = gz
    original = utility._try_tabix_extract
    fast = []

    def traced(*args, **kwargs):
        result = original(*args, **kwargs)
        fast.append(result is not None)
        return result

    with monkeypatch.context() as m:
        m.setattr(utility, "_try_tabix_extract", traced)
        result = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(
            main,
            [
                "extract",
                str(path),
                "--data-dir",
                str(root),
                "--snps",
                ",".join(wanted),
                "--build",
                "auto" if auto else build,
            ],
        )
    assert result.exit_code == 0, (result.output, repr(result.exception))
    if indexed:
        assert any(fast), "The GRCh38 indexed case must actually use tabix"
    cells = {}
    for line in result.output.splitlines():
        if "│" in line:
            cols = [c.strip() for c in line.split("│")[1:-1]]
            if cols and cols[0] in wanted:
                cells[cols[0]] = cols
    assert set(cells) == set(wanted), result.output
    return cells, " ".join(result.output.split())
