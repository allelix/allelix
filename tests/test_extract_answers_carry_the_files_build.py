"""Every extract answer carries its file's effective build, on the sequential and the indexed path.

A call answers an rsID by its own name, as the record a split site gives no
call of its own (a no-call beside a called record), as a reference or
filtered record at a placement, as a plain no-call at a placement, or as a
contradicting site's no-call. Each answer is the file's call on the file's
build: GRCh37 or GRCh38 as the file is read, never the model's default. What
the table shows, and the build, are the same on both paths. A GRCh38 file
with a real tabix index is answered by the index, with no sequential pass.
"""

from __future__ import annotations

import pytest
from click.testing import CliRunner
from revision_contract_helpers import P37, P38, caches
from test_extract_withheld_split_site import _run as _withheld_run

from allelix.cli import main, utility

LENGTH = {"GRCh37": 249250621, "GRCh38": 248956422}
RC, RF, RS1, RS2, RR, RN = (f"rs88027125{i}" for i in range(1, 7))
OFFSET = {"called": 0, "filtered": 10, "sibling": 20, "reference": 30, "no-call": 40}


def _input(tmp_path, build, *, indexed):
    base = P38 if build == "GRCh38" else P37
    rows = [
        (OFFSET["called"], "G", "A", "PASS", "0/1"),
        (OFFSET["filtered"], "G", "A", "LowQual", "0/1"),
        (OFFSET["sibling"], "G", "A", "PASS", "0/1"),
        (OFFSET["sibling"], "G", "T", "PASS", "./."),
        (OFFSET["reference"], "G", "A", "PASS", "0/0"),
        (OFFSET["no-call"], "G", "A", "PASS", "./."),
    ]
    text = (
        f"##fileformat=VCFv4.2\n##contig=<ID=1,length={LENGTH[build]}>\n"
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    for off, ref, alt, filt, gt in rows:
        text += f"1\t{base + off}\t.\t{ref}\t{alt}\t99\t{filt}\t.\tGT\t{gt}\n"
    plain = tmp_path / f"in.{build}.vcf"
    plain.write_text(text)
    if not indexed:
        return plain
    pysam = pytest.importorskip("pysam")
    gz = tmp_path / f"in.{build}.vcf.gz"
    pysam.tabix_compress(str(plain), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    return gz


def _data(tmp_path):
    # the identity table places each rsID on its ALT (GRCh37 100 bases before GRCh38)
    placed = [
        (RC, OFFSET["called"], "G", "A"),
        (RF, OFFSET["filtered"], "G", "A"),
        (RS1, OFFSET["sibling"], "G", "A"),
        (RS2, OFFSET["sibling"], "G", "T"),
        (RR, OFFSET["reference"], "G", "A"),
        (RN, OFFSET["no-call"], "G", "A"),
    ]
    return caches(
        tmp_path / "data",
        identity=[(r, P38 + off, ref, alt) for r, off, ref, alt in placed],
        gnomad=[("rs880271299", "C", "T")],
    )


def _extract(tmp_path, monkeypatch, build, *, indexed):
    data = _data(tmp_path)
    source = _input(tmp_path, build, indexed=indexed)
    captured: list = []
    monkeypatch.setattr(utility, "_render_extract_table", lambda _p, _w, f: captured.append(f))
    if indexed and build == "GRCh38":
        # the index answers every rsID here: no sequential pass at all
        def no_fallback(*args, **kwargs):
            raise AssertionError("the indexed path fell back to the sequential pass")

        monkeypatch.setattr(utility, "_sequential_extract", no_fallback)
    snps = ",".join((RC, RF, RS1, RS2, RR, RN))
    args = ["extract", str(source), "--data-dir", str(data), "--snps", snps, "--build", build]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, (result.output, result.exception)
    (found,) = captured
    return found


def _shown(found):
    return {k: (v.chromosome, v.position, v.allele1, v.allele2) for k, v in found.items()}


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("indexed", [False, True])
def test_every_answer_carries_the_files_build(tmp_path, monkeypatch, build, indexed):
    found = _extract(tmp_path, monkeypatch, build, indexed=indexed)
    assert set(found) == {RC, RF, RS1, RS2, RR, RN}, sorted(found)
    assert {k: v.build for k, v in found.items()} == dict.fromkeys(found, build)


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
def test_the_two_paths_show_the_same_answers_on_the_same_build(tmp_path, monkeypatch, build):
    seq = _extract(tmp_path / "s", monkeypatch, build, indexed=False)
    idx = _extract(tmp_path / "i", monkeypatch, build, indexed=True)
    assert _shown(idx) == _shown(seq)
    assert {k: v.build for k, v in idx.items()} == {k: v.build for k, v in seq.items()}
    # the answers are what each record holds: the uncalled sibling and the no-calls as -/-
    assert seq[RS2].is_no_call and seq[RN].is_no_call and seq[RF].is_no_call
    assert (seq[RR].allele1, seq[RR].allele2) == ("G", "G")


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("indexed", [False, True])
def test_a_contradicting_sites_no_call_carries_the_files_build(
    tmp_path, monkeypatch, build, indexed
):
    found, _text = _withheld_run(tmp_path, monkeypatch, build, ("1/1", "0/1"), indexed=indexed)
    (answer,) = found.values()
    assert answer.is_no_call and answer.build == build
