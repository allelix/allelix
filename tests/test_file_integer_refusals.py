"""Unreadable file numbers cannot abort reading, reference recovery or chromosome ordering."""

from array import array

import pytest
from click.testing import CliRunner

from allelix.cli import main
from allelix.cli._helpers import _chrom_sort_key
from allelix.parsers.vcf import ReferenceTargetCall, VcfParser, _absorb_meta_line, _VcfHeader
from allelix.reports._pipeline import _reference_target_variants, _rsid_number

BAD = ["²", "9" * 5000]
BAD_IDS = ["superscript", "overlong"]
HEADER = (
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
)


def write_vcf(path, rows, extra_header=""):
    header = HEADER.replace("##fileformat=VCFv4.2\n", "##fileformat=VCFv4.2\n" + extra_header)
    path.write_text(header + "".join("\t".join(row) + "\n" for row in rows))
    return path


def row(chrom="1", pos="100", rid="rs5", alt="A", info=".", gt="0/1"):
    return [chrom, pos, rid, "G", alt, ".", "PASS", info, "GT:DP", gt + ":30"]


@pytest.mark.parametrize("bad", BAD, ids=BAD_IDS)
@pytest.mark.parametrize(
    "bad_field,prefix", [("pos", ""), ("end", ""), ("pos", "X=1;"), ("end", "X=1;")]
)
def test_reference_block_unreadable_bound_is_one_malformed_row(tmp_path, bad, bad_field, prefix):
    pos = bad if bad_field == "pos" else "100"
    end = bad if bad_field == "end" else "150"
    source = write_vcf(
        tmp_path / "in.vcf",
        [
            row(pos=pos, rid=".", alt="<NON_REF>", info=prefix + "END=" + end, gt="0/0"),
            row(pos="200"),
        ],
    )
    parser = VcfParser()
    parser.watch_reference_targets({"1": [120]}, [5])
    calls = list(parser.parse(source))
    assert [(v.position, v.allele1, v.allele2) for v in calls] == [(200, "G", "A")]
    assert parser.quality_stats.malformed_rows == 1
    assert not parser.reference_target_calls


@pytest.mark.parametrize("pos,end", [("100", "150"), ("\u0661\u0660\u0660", "\u0661\u0665\u0660")])
@pytest.mark.parametrize("prefix", ["", "X=1;"])
def test_readable_reference_block_bounds_keep_their_value(tmp_path, pos, end, prefix):
    source = write_vcf(
        tmp_path / "in.vcf",
        [
            row(pos=pos, rid=".", alt="<NON_REF>", info=prefix + "END=" + end, gt="0/0"),
            row(pos="200"),
        ],
    )
    parser = VcfParser()
    parser.watch_reference_targets({"1": [120]}, [5])
    assert [v.position for v in parser.parse(source)] == [200]
    assert parser.quality_stats.malformed_rows == 0
    assert not parser.reference_target_calls


@pytest.mark.parametrize(
    "digits,matched",
    [(BAD[0], False), (BAD[1], False), ("5", True), ("\u0665", False), ("0" * 30 + "5", True)],
    ids=[*BAD_IDS, "ascii", "arabic-indic", "long-readable"],
)
def test_reference_reader_refuses_only_unreadable_rsid_number(tmp_path, digits, matched):
    """Only genuine ASCII ``rs[0-9]+`` IDs with readable integers match watched rsID targets."""
    source = write_vcf(tmp_path / "in.vcf", [row(rid="rs" + digits, gt="0/0"), row(pos="200")])
    parser = VcfParser()
    parser.watch_reference_targets({"1": [999]}, [5])
    assert [v.position for v in parser.parse(source)] == [200]
    assert len(parser.reference_target_calls) == int(matched)
    if matched:
        assert parser.reference_target_calls[0].rsid == "rs" + digits
    assert parser.quality_stats.malformed_rows == 0


@pytest.mark.parametrize(
    "digits,number",
    [(BAD[0], None), (BAD[1], None), ("5", 5), ("\u0665", None), ("0" * 30 + "5", 5)],
    ids=[*BAD_IDS, "ascii", "arabic-indic", "long-readable"],
)
def test_reference_pipeline_has_no_number_for_an_unreadable_name(digits, number):
    """Non-ASCII and unreadable rsID suffixes yield no rsID number in the reference pipeline."""
    call = ReferenceTargetCall(("1", 100), "G", False, "rs" + digits, 1, own_site=True)
    variants = _reference_target_variants(
        [call],
        {},
        array("q", [5]),
        "GRCh38",
        skip=set(),
        blocked=set(),
        skip_mt=False,
        not_base=set(),
    )
    assert _rsid_number("rs" + digits) == number
    assert [(v.rsid, v.position, v.allele1, v.allele2) for v in variants] == (
        [("rs" + digits, 100, "G", "G")] if number is not None else []
    )


@pytest.mark.parametrize(
    "length,expected",
    [(BAD[1], None), ("33", 33), ("\u0663\u0663", 33)],
    ids=["overlong", "ascii", "arabic-indic"],
)
def test_contig_length_refusal_is_absent_not_a_crash(tmp_path, length, expected):
    line = f"##contig=<ID=1,length={length}>\n"
    header = _VcfHeader()
    _absorb_meta_line(line, header)
    assert header.contig_lengths == ({} if expected is None else {"1": expected})
    source = write_vcf(tmp_path / "in.vcf", [row()], extra_header=line)
    assert [(v.position, v.allele1, v.allele2) for v in VcfParser().parse(source)] == [
        (100, "G", "A")
    ]


@pytest.mark.parametrize("bad", BAD, ids=BAD_IDS)
def test_unreadable_chromosomes_sort_after_numbered_chromosomes(bad):
    keys = ["10", bad, "2", "X", "MT"]
    ordered = sorted(keys, key=_chrom_sort_key)
    assert ordered[:2] == ["2", "10"]
    assert ordered.index(bad) > ordered.index("10")
    assert sorted(keys[::-1], key=_chrom_sort_key) == ordered


def test_readable_chromosome_number_keeps_numeric_order():
    assert _chrom_sort_key("\u0663") == _chrom_sort_key("3")
    assert sorted(["10", "\u0663", "2"], key=_chrom_sort_key) == ["2", "\u0663", "10"]


def data_dir(path):
    path.mkdir()
    sources = [
        "clinvar",
        "pharmgkb",
        "snpedia",
        "gwas",
        "gnomad",
        "cadd",
        "alphamissense",
        "rsid_identity",
        "transcripts",
    ]
    (path / "config.toml").write_text("[sources]\n" + "".join(f"{s}=false\n" for s in sources))
    return path


@pytest.mark.parametrize("command", ["stats", "compare", "plink"])
@pytest.mark.parametrize("chrom", [*BAD, "3", "\u0663"], ids=[*BAD_IDS, "ascii", "arabic-indic"])
def test_chromosome_commands_keep_readable_calls_and_handle_unreadable_numbers(
    tmp_path, command, chrom
):
    source = write_vcf(
        tmp_path / "in.vcf",
        [row(chrom=chrom, rid="rs5"), row(chrom="10", rid="rs10"), row(chrom="2", rid="rs2")],
    )
    data = data_dir(tmp_path / "data")
    if command == "compare":
        args = [command, str(source), str(source), "--build1", "grch38", "--build2", "grch38"]
    elif command == "plink":
        args = [
            "export",
            command,
            str(source),
            "--build",
            "grch38",
            "--data-dir",
            str(data),
            "--output-prefix",
            str(tmp_path / "out"),
        ]
    else:
        args = [command, str(source), "--build", "grch38", "--data-dir", str(data)]
    result = CliRunner(env={"COLUMNS": "150"}).invoke(main, args)
    assert result.exit_code == 0, (type(result.exception).__name__, result.output[-1000:])
    if command == "plink":
        rows = [x.split() for x in (tmp_path / "out.bim").read_text().splitlines()]
        ids = [x[1] for x in rows]
        assert ids == (["rs2", "rs10", "rs5"] if chrom in BAD else ["rs2", "rs5", "rs10"])
        assert len((tmp_path / "out.fam").read_text().splitlines()) == 1
