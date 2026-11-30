"""The effective-build copy writes what ``dataclasses.replace`` wrote, on every streaming command.

``with_effective_build`` hands each call on as a shallow copy with the file's
build. It used to be ``replace(variant, build=...)``. Here every command that
streams calls through it (stats, sequential extract, export plink and compare)
runs twice on the same inputs, once as it is and once with every streamed call
replaced by a fresh ``replace`` of it, as before. The outputs must be the same:
the PLINK .bed/.bim/.fam byte for byte, and the command output (the tables and
the compare report) as written, with the run's directory as its one difference.

The inputs hold what keeps calls beyond the stream: a split site's two records
(``SplitSite.calls``, export plink's decided sites), a multi-ALT record, a
no-call, a reference call and plain calls, on a GRCh37 and a GRCh38 file.
compare reads both files, the same file twice, and the two builds side by side.
The late build check's evidence is pinned in ``test_batch_lookups_and_build_copy``.
"""

from __future__ import annotations

import dataclasses

import pytest
from click.testing import CliRunner
from revision_contract_helpers import P37, P38, caches

from allelix.cli import main
from allelix.reports import _pipeline

LENGTH = {"GRCh37": 249250621, "GRCh38": 248956422}
R = [f"rs8802713{i:02d}" for i in range(10)]


def _vcf(path, build):
    base = P38 if build == "GRCh38" else P37
    rows = [
        (100001 - base, ".", "G", "T", "0/1"),
        (0, ".", "G", "A", "0/1"),  # a split site: G>A and G>T, one ALT each
        (0, ".", "G", "T", "0/1"),
        (10, ".", "G", "A,T", "1/2"),  # a multi-ALT record
        (20, ".", "G", "A", "./."),
        (30, ".", "G", "A", "0/0"),
        (40, R[9], "C", "T", "1/1"),
        (999991 - base, ".", "G", "T", "0/1"),
    ]
    text = (
        f"##fileformat=VCFv4.2\n##contig=<ID=1,length={LENGTH[build]}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    for off, rid, ref, alt, gt in rows:
        text += f"1\t{base + off}\t{rid}\t{ref}\t{alt}\t99\tPASS\t.\tGT\t{gt}\n"
    path.write_text(text)
    return path


def _data(root):
    return caches(
        root / "data",
        identity=[
            (R[0], P38, "G", "A"),
            (R[1], P38, "G", "T"),
            (R[2], P38 + 10, "G", "A"),
            (R[3], P38 + 10, "G", "T"),
            (R[4], P38 + 20, "G", "A"),
            (R[5], P38 + 30, "G", "A"),
        ],
        gnomad=[(R[1], "G", "T")],
    )


def _as_replace(monkeypatch):
    real = _pipeline.with_effective_build

    def replaced(*args, **kwargs):
        for out in real(*args, **kwargs):
            # a fresh dataclass of the same fields, as ``replace(variant, build=...)`` gave
            yield dataclasses.replace(out)

    monkeypatch.setattr(_pipeline, "with_effective_build", replaced)


def _outputs(root, build, monkeypatch, *, old):
    if old:
        _as_replace(monkeypatch)
    data = _data(root)
    a = _vcf(root / f"a.{build}.vcf", build)
    other = "GRCh37" if build == "GRCh38" else "GRCh38"
    b = _vcf(root / f"b.{other}.vcf", other)
    runner = CliRunner(env={"COLUMNS": "200"})
    out = {}

    def run(name, args):
        result = runner.invoke(main, args)
        assert result.exit_code == 0, (name, result.output, result.exception)
        # the run's own directory is the one difference: "new" and "old" are the same length,
        # so every table wraps alike and the rest is compared as written
        out[name] = result.output.replace(str(root), "ROOT")

    d = ["--data-dir", str(data)]
    run("stats", ["stats", str(a), *d, "--build", build])
    run("extract", ["extract", str(a), *d, "--build", build, "--snps", ",".join(R)])
    run("plink", ["export", "plink", str(a), "-o", str(root / "p"), *d, "--build", build])
    for ext in ("bed", "bim", "fam"):
        out[f"plink.{ext}"] = (root / f"p.{ext}").read_bytes()
    run("compare two builds", ["compare", str(a), str(b), "--build1", build, "--build2", other])
    run(
        "compare the same file",
        ["compare", str(a), str(a), "--build1", build, "--build2", build],
    )
    return out


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_every_streaming_command_writes_the_same_as_with_replace(tmp_path, monkeypatch, build):
    new = _outputs(tmp_path / "new", build, monkeypatch, old=False)
    with monkeypatch.context() as m:
        old = _outputs(tmp_path / "old", build, m, old=True)
    assert new.keys() == old.keys()
    for key in new:
        assert new[key] == old[key], key
    # the inputs reach what they are for: names in the extract table, rows in the .bim
    assert R[0] in new["extract"] and R[9] in new["extract"]
    assert new["plink.bim"].count(b"\n") >= 4


def test_the_replace_control_is_the_one_that_ran(tmp_path, monkeypatch):
    seen = []
    real = dataclasses.replace

    def counted(obj, **kw):
        seen.append(type(obj).__name__)
        return real(obj, **kw)

    _as_replace(monkeypatch)
    monkeypatch.setattr(dataclasses, "replace", counted)
    data = _data(tmp_path)
    a = _vcf(tmp_path / "a.vcf", "GRCh38")
    result = CliRunner().invoke(
        main, ["stats", str(a), "--data-dir", str(data), "--build", "GRCh38"]
    )
    assert result.exit_code == 0, result.output
    assert seen.count("Variant") >= 6, seen
