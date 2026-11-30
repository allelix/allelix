"""Frequency evidence must not remove the input call's reference allele."""

import json

import pytest
from click.testing import CliRunner
from test_gwas_rare_third_allele_strand import LENGTH, POS, RS, caches, run

from allelix.cli import main


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("batch", [False, True])
def test_input_reference_is_never_pruned_when_identity_ref_differs(tmp_path, build, batch):
    root = caches(tmp_path, ref="G")  # identity G/T/A; rare A measured at G>A
    # A>T, 1/1: A is the input REF, not a carried allele. Identity's REF
    # differs, so the frequency must not be used to remove this REF.
    rows, counts = run(root, build, ref="A", alleles=("T", "T"), batch=batch)
    assert rows == []
    assert counts["both_fit"] == 1


@pytest.mark.parametrize("build", POS)
@pytest.mark.parametrize("auto", [False, True])
def test_cli_retains_input_ref_in_strand_evidence(tmp_path, build, auto):
    root = caches(tmp_path / "db", ref="G")
    source = tmp_path / "synthetic.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=1,length={LENGTH[build]}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n"
        f"1\t{POS[build]}\t{RS}\tA\tT\t100\tPASS\t.\tGT\t1/1\n"
    )
    output = tmp_path / "report.json"
    result = CliRunner().invoke(
        main,
        [
            "analyze",
            str(source),
            "--data-dir",
            str(root),
            "--no-update",
            "--build",
            "auto" if auto else build,
            "--gwas-all",
            "--gwas-min-magnitude",
            "0",
            "--min-magnitude",
            "0",
            "--output",
            str(output),
        ],
    )
    assert result.exit_code == 0, result.output
    report = json.loads(output.read_text())
    assert [a for a in report["annotations"] if a["source"] == "gwas"] == []
