"""Equivalent explicit deletion spans cannot support a reference genotype inside them."""

import json

import pytest
from click.testing import CliRunner
from validated_call_helpers import BUILDS, RSID, SOURCES, analyze, reference_effect

from allelix.cli import main
from allelix.parsers.vcf import VcfParser

KINDS = ("svlen", "cn0", "cn_info", "cn_format")
LENGTH = {"GRCh37": 249250621, "GRCh38": 248956422}


def _struct(pos, kind, *, called=True, chrom="1", end=None):
    end = pos + 10 if end is None else end
    alt, info, fmt, sample = "<DEL>", f"END={end}", "GT", "0/1"
    if kind == "svlen":
        info = f"SVTYPE=DEL;SVLEN=-{end - (pos - 10)}"
    elif kind == "cn0":
        alt, sample = "<CN0>", "0|1"
    elif kind == "cn_info":
        alt, info, sample = "<CNV>", f"END={end};CN=0", "1/1"
        if not called:
            info = f"END={end};CN=2"
    elif kind == "cn_format":
        alt, fmt, sample = "<CNV>", "GT:CN", "1/1:0"
        if not called:
            sample = "0/0:2"
    if not called and kind != "cn_format":
        sample = "0/0"
    return [chrom, str(pos - 10), ".", "G", alt, ".", "PASS", info, fmt, sample]


def _ref(pos, gt="0/0"):
    return ["1", str(pos), RSID, "G", "A", ".", "PASS", ".", "GT", gt]


def _write(path, build, rows, samples=("SAMPLE",)):
    path.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=1,length={LENGTH[build]}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length change">\n'
        '##INFO=<ID=CN,Number=1,Type=Integer,Description="Copy number">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(samples)
        + "\n"
        + "".join("\t".join(r) + "\n" for r in rows)
    )
    return path


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("kind", (*KINDS, "end"))
@pytest.mark.parametrize("reverse", [False, True])
def test_all_four_reference_sources_are_blocked_by_an_equivalent_deletion(
    tmp_path, build, kind, reverse
):
    data = tmp_path / "data"
    pos = reference_effect(data, build)
    alone = analyze(data, _write(tmp_path / "alone.vcf", build, [_ref(pos)]), build, SOURCES)
    assert {a.source for a in alone.annotations} == set(SOURCES)
    rows = [_struct(pos, kind), _ref(pos)]
    result = analyze(
        data,
        _write(tmp_path / "input.vcf", build, rows[::-1] if reverse else rows),
        build,
        SOURCES,
    )
    assert not result.annotations, (
        "A reference call inside an explicit deletion cannot give reference findings; "
        "apply the same span to ClinVar's watcher and the other sources' reference calls"
    )


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("kind", KINDS)
def test_the_last_deleted_base_and_haploid_reference_are_blocked(tmp_path, build, kind):
    data = tmp_path / "data"
    pos = reference_effect(data, build)
    result = analyze(
        data,
        _write(tmp_path / "input.vcf", build, [_struct(pos, kind, end=pos), _ref(pos, "0")]),
        build,
        SOURCES,
    )
    assert not result.annotations, "END, or POS + absolute deletion SVLEN, is included"


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("control", ["other_chromosome", "after_end", "uncarried"])
def test_nonoverlaps_and_confidently_uncarried_records_keep_reference_findings(
    tmp_path, build, kind, control
):
    data = tmp_path / "data"
    pos = reference_effect(data, build)
    sv = _struct(
        pos,
        kind,
        chrom="2" if control == "other_chromosome" else "1",
        end=pos - 1 if control == "after_end" else None,
        called=control != "uncarried",
    )
    result = analyze(data, _write(tmp_path / "input.vcf", build, [sv, _ref(pos)]), build, SOURCES)
    assert {a.source for a in result.annotations} == set(SOURCES)


@pytest.mark.parametrize("kind", ["cn0", "cn_format"])
@pytest.mark.parametrize("sample,blocked", [("DELETION", True), ("REFERENCE", False)])
def test_only_the_selected_samples_deletion_blocks_reference_calls(
    tmp_path, kind, sample, blocked
):
    build = "GRCh38"
    data = tmp_path / "data"
    pos = reference_effect(data, build)
    sv = _struct(pos, kind)
    sv.append("0/0:2" if kind == "cn_format" else "0/0")
    ref = _ref(pos)
    ref.append("0/0")
    path = _write(tmp_path / "samples.vcf", build, [sv, ref], samples=("DELETION", "REFERENCE"))
    result = analyze(data, path, build, SOURCES, parser=VcfParser(sample=sample))
    assert {a.source for a in result.annotations} == (set() if blocked else set(SOURCES))


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("auto", [False, True])
def test_cli_json_and_vcf_do_not_publish_reference_findings_inside_the_span(
    tmp_path, build, kind, auto
):
    data = tmp_path / "data"
    pos = reference_effect(data, build)
    (data / "config.toml").write_text(
        "[sources]\nclinvar=true\npharmgkb=true\nsnpedia=true\ngwas=true\n"
        "gnomad=false\nalphamissense=false\ncadd=false\nrsid_identity=true\n"
    )
    path = _write(tmp_path / "input.vcf", build, [_struct(pos, kind), _ref(pos)])
    output, annotated = tmp_path / "report.json", tmp_path / "annotated.vcf"
    args = [
        "analyze",
        str(path),
        "--data-dir",
        str(data),
        "--no-update",
        "--min-magnitude",
        "0",
        "--gwas-min-magnitude",
        "0",
        "--snpedia-min-magnitude",
        "0",
        "--output",
        str(output),
        "--vcf-out",
        str(annotated),
    ]
    if not auto:
        args += ["--build", build.lower()]
    run = CliRunner().invoke(main, args)
    assert run.exit_code == 0, (run.output, repr(run.exception))
    report = json.loads(output.read_text())
    assert report["input"]["build"] == build
    snv = next(
        line.split("\t")
        for line in annotated.read_text().splitlines()
        if not line.startswith("#") and line.split("\t")[1] == str(pos)
    )
    stamps = [
        key
        for key in snv[7].split(";")
        if key.startswith(
            (
                "ALLELIX_CLINVAR=",
                "ALLELIX_CLINVAR_REF=",
                "ALLELIX_GWAS=",
                "ALLELIX_SNPEDIA=",
                "ALLELIX_CLINPGX=",
            )
        )
    ]
    assert not report["annotations"] and not stamps, (
        "Neither the JSON nor the annotated reference record may claim a reference finding",
        {a["source"] for a in report["annotations"]},
        stamps,
    )


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("kind", KINDS)
def test_a_reference_block_does_not_override_the_equivalent_deletion(tmp_path, build, kind):
    data = tmp_path / "data"
    pos = reference_effect(data, build)
    block = [
        "1",
        str(pos - 2),
        ".",
        "G",
        "<NON_REF>",
        ".",
        "PASS",
        f"END={pos + 2}",
        "GT:GQ:DP",
        "0/0:50:20",
    ]
    alone = analyze(data, _write(tmp_path / "alone.vcf", build, [block]), build, SOURCES)
    assert {a.source for a in alone.annotations} == set(SOURCES)
    result = analyze(
        data, _write(tmp_path / "input.vcf", build, [_struct(pos, kind), block]), build, SOURCES
    )
    assert not result.annotations, (
        "A gVCF reference block is contradicted by a carried deletion too"
    )


@pytest.mark.parametrize("build", BUILDS)
@pytest.mark.parametrize("kind", ["svlen", "cn0"])
@pytest.mark.parametrize("selected", [1, 2])
def test_a_multiallelic_record_uses_the_carried_deletion_alt_only(tmp_path, build, kind, selected):
    data = tmp_path / "data"
    pos = reference_effect(data, build)
    sv = _struct(pos, kind)
    sv[4] += ",<INV>"
    sv[9] = f"0/{selected}"
    if kind == "svlen":
        sv[7] = "SVLEN=-20,0"
    result = analyze(data, _write(tmp_path / "input.vcf", build, [sv, _ref(pos)]), build, SOURCES)
    assert {a.source for a in result.annotations} == (set() if selected == 1 else set(SOURCES))
