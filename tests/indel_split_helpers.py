"""Synthetic indel fixtures; no source downloads and no product normalization oracle."""

import json
import sqlite3
from contextlib import closing

from click.testing import CliRunner
from synthetic_call_fixtures import LENGTH, OTHER, POS, RS, caches

from allelix.cli import main

FAMILIES = {
    "insertions": ("G", ("GA", "GT")),
    "deletions": ("GAC", ("G", "GC")),
    "mixed": ("GA", ("G", "GAT")),
    "padded": ("GAC", ("GC", "GTC")),
}
GTS = {
    "bcftools": ("1/0", "0/1"),
    "vt": ("1/.", "./1"),
    "phased": ("1|0", "0|1"),
    "phased_half": ("1|.", ".|1"),
}


def minimal(pos, ref, alt):
    # Fixture construction only: retain an anchor, remove common suffix,
    # then prefix. No reference genome, left alignment or product function.
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos, ref, alt = pos + 1, ref[1:], alt[1:]
    return pos, ref, alt


def data(path, ref, alts, *, resolver="clinvar"):
    # Seed ready caches using the existing repository helper, then replace
    # only synthetic rows with their independently minimized indel keys.
    bindings = [(RS, alts[0]), (OTHER, alts[1])]
    root = caches(path, bindings, [], bindings, [(RS, None), (OTHER, None)])
    for build in POS:
        with closing(sqlite3.connect(root / f"clinvar.{build}.sqlite")) as conn, conn:
            for rid, alt in bindings:
                p, r, a = minimal(POS[build], ref, alt)
                conn.execute(
                    "UPDATE clinvar_variants SET position=?,ref=?,alt=? WHERE rsid=?",
                    (p, r, a, rid),
                )
    with closing(sqlite3.connect(root / "gnomad.sqlite")) as conn, conn:
        for rid, alt in bindings:
            p, r, a = minimal(POS["GRCh38"], ref, alt)
            conn.execute(
                "UPDATE gnomad_frequencies SET pos=?,ref=?,alt=? WHERE rsid=?",
                (p, r, a, rid),
            )
    if resolver == "gnomad":
        config = root / "config.toml"
        config.write_text(config.read_text().replace("clinvar=true", "clinvar=false"))
    elif resolver == "clinvar":
        # gnomAD stays ready for the indexed extract entry precondition,
        # but cannot resolve either ALT: it holds unrelated rows instead.
        with closing(sqlite3.connect(root / "gnomad.sqlite")) as conn, conn:
            conn.execute("UPDATE gnomad_frequencies SET pos=pos+10000")
    else:
        assert resolver == "both"
    return root


def source(
    path,
    build,
    ref,
    alts,
    *,
    shape="bcftools",
    ids=(".", "."),
    reverse=False,
    gts=None,
    filters=("PASS", "PASS"),
    phase_sets=("7", "7"),
    rows=None,
):
    if rows is None:
        if shape == "merged":
            rows = [(ref, ",".join(alts), ids[0], "1/2", "PASS", ".")]
        else:
            calls = gts or GTS[shape]
            rows = [
                (ref, alt, rid, gt, filt, ps if "|" in gt else ".")
                for alt, rid, gt, filt, ps in zip(
                    alts, ids, calls, filters, phase_sets, strict=True
                )
            ]
        if reverse:
            rows.reverse()
    header = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=1,length={LENGTH[build]}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        '##FILTER=<ID=LowQual,Description="Rejected">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    flank = "1\t{}\t.\tG\tT\t99\tPASS\t.\tGT:GQ:PS\t0/1:99:.\n"
    text = header + flank.format(100001)
    for r, a, rid, gt, filt, ps in rows:
        text += f"1\t{POS[build]}\t{rid}\t{r}\t{a}\t99\t{filt}\t.\tGT:GQ:PS\t{gt}:99:{ps}\n"
    path.write_text(text + flank.format(999991))
    return path


def analyze(root, path, output, build, *, auto=False, extra=()):
    result = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(
        main,
        [
            "analyze",
            str(path),
            "--data-dir",
            str(root),
            "--no-update",
            "--build",
            "auto" if auto else build,
            "--min-magnitude",
            "0",
            "--gwas-min-magnitude",
            "0",
            "--gwas-all",
            "--output",
            str(output),
            *map(str, extra),
        ],
    )
    assert result.exit_code == 0, (result.output, repr(result.exception))
    return json.loads(output.read_text())


def findings(report, source_name):
    return [a for a in report["annotations"] if a["source"] == source_name]


def signature(report):
    return sorted(json.dumps(a, sort_keys=True) for a in report["annotations"])


def full(report):
    assert report["input"]["total_variants"] == 3, "Two flanks and one full site call"
    quality = report["input"]["vcf_quality"]
    assert quality["half_calls"] == quality["split_site_half_calls"] == 0
    assert not any(w["code"] == "split_site_calls" for w in report["report_warnings"])
