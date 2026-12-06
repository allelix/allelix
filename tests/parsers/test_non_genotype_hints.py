# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for refusal-path hints on common non-genotype consumer exports."""

from __future__ import annotations

import gzip
import zipfile
from typing import TYPE_CHECKING

import pytest
from click.testing import CliRunner

from allelix.cli import main
from allelix.parsers import ParserNotFoundError, detect_parser

if TYPE_CHECKING:
    from pathlib import Path


_TWENTYTHREE_ANCESTRY = (
    "Ancestry,Copy,Chromosome,Start Point,End Point\n"
    "British & Irish,1,chr1,1000000,25000000\n"
    "French & German,2,chr1,25000001,50000000\n"
)

_TWENTYTHREE_COMPUTED = (
    "name,data\n"
    'ancestry_composition,"{""regions"": [{""label"": ""European""}]}"\n'
    "maternal_haplogroup,H1a\n"
)

_TWENTYTHREE_RELATIVES = (
    "Display Name,Surname,Predicted Relationship,Percent DNA Shared,Segments Shared\n"
    "Jane Doe,Doe,2nd Cousin,3.12%,14\n"
)

_ANCESTRY_ETHNICITY_CSV = (
    "Region,Percentage,Range,Parent 1,Parent 2\nScotland,42%,30%-55%,22%,20%\n"
)

_ANCESTRY_MATCHES_CSV = (
    "Match Name,Predicted Relationship,Shared cM,Shared Segments\nAlex Smith,1st Cousin,845,32\n"
)

_ANCESTRY_ETHNICITY_JSON = (
    '{"ethnicityRegions": [{"regionName": "Ireland", "percentage": 48}], "geneticCommunities": []}'
)

_ANCESTRY_MATCHES_JSON = (
    '{"dnaMatches": [{"matchGuid": "abc-123", "sharedCentimorgans": 412, '
    '"relationship": "1st Cousin 1x Removed"}]}'
)

_PROMETHEASE_HTML = (
    "<!DOCTYPE html><html><head><title>Promethease Report</title></head>"
    "<body><div id='ui2_promethease'>Summary</div></body></html>"
)

_PROMETHEASE_CSV = (
    "rsid,geno,Magnitude,Repute,Summary\nrs1801133,(C;T),2.5,Bad,Reduced MTHFR enzyme activity\n"
)


def _write_variant(tmp_path: Path, name: str, text: str, container: str) -> Path:
    raw = text.encode("utf-8")
    if container == "bom":
        path = tmp_path / name
        path.write_bytes(b"\xef\xbb\xbf" + raw)
        return path
    if container == "gz":
        path = tmp_path / f"{name}.gz"
        path.write_bytes(gzip.compress(raw))
        return path
    if container == "zip":
        path = tmp_path / f"{name}.zip"
        with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr(name, raw)
        return path
    if container == "zip_gz":
        path = tmp_path / f"{name}.gz.zip"
        with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr(f"{name}.gz", gzip.compress(raw))
        return path
    path = tmp_path / name
    path.write_bytes(raw)
    return path


@pytest.mark.parametrize(
    ("filename", "body", "expected_phrase"),
    [
        ("ancestry_composition.csv", _TWENTYTHREE_ANCESTRY, "genome_*.txt"),
        ("computed_data.csv", _TWENTYTHREE_COMPUTED, "genome_*.txt"),
        ("dna_relatives.csv", _TWENTYTHREE_RELATIVES, "genome_*.txt"),
        ("ancestry_ethnicity.csv", _ANCESTRY_ETHNICITY_CSV, "AncestryDNA.txt"),
        ("ancestry_matches.csv", _ANCESTRY_MATCHES_CSV, "AncestryDNA.txt"),
        ("ancestry_ethnicity.json", _ANCESTRY_ETHNICITY_JSON, "AncestryDNA.txt"),
        ("ancestry_matches.json", _ANCESTRY_MATCHES_JSON, "AncestryDNA.txt"),
        ("promethease_report.html", _PROMETHEASE_HTML, "Promethease"),
        ("promethease_table.csv", _PROMETHEASE_CSV, "Promethease"),
    ],
)
@pytest.mark.parametrize("container", ["plain", "bom", "gz", "zip", "zip_gz"])
def test_non_genotype_exports_refused_with_specific_hint(
    tmp_path: Path,
    filename: str,
    body: str,
    expected_phrase: str,
    container: str,
) -> None:
    path = _write_variant(tmp_path, filename, body, container)
    with pytest.raises(ParserNotFoundError) as exc:
        detect_parser(path)
    msg = str(exc.value)
    assert "doesn't recognise the format" in msg
    assert expected_phrase in msg
    # Never advise forcing a genotype parser onto a summary export.
    assert "--format <name>" not in msg


def test_truncated_ancestry_json_still_matches(tmp_path: Path) -> None:
    # Large JSON truncated past the sniff window still yields the AncestryDNA hint.
    truncated = '{"ethnicityRegions": [{"regionName": "Norway", "percentage": 35}, ' + (" " * 9000)
    path = tmp_path / "export.json"
    path.write_text(truncated, encoding="utf-8")
    with pytest.raises(ParserNotFoundError, match=r"AncestryDNA\.txt"):
        detect_parser(path)


def test_invalid_utf8_bytes_after_header_still_matches(tmp_path: Path) -> None:
    path = tmp_path / "computed.csv"
    path.write_bytes(_TWENTYTHREE_COMPUTED.encode("utf-8") + b"\xff\xfeinvalid\n")
    with pytest.raises(ParserNotFoundError, match="genome_\\*\\.txt"):
        detect_parser(path)


@pytest.mark.parametrize(
    ("filename", "payload"),
    [
        ("random.csv", b"col_a,col_b,col_c\n1,2,3\n"),
        ("generic_name_data.csv", b"name,data\nfoo,bar\nbaz,qux\n"),
        ("generic.html", b"<!DOCTYPE html><html><head><title>Notes</title></head></html>\n"),
        ("generic.json", b'{"items": [1, 2, 3], "status": "ok"}\n'),
        ("empty.txt", b""),
        ("binary.bin", b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR"),
    ],
)
def test_unrecognized_files_keep_generic_refusal(
    tmp_path: Path, filename: str, payload: bytes
) -> None:
    path = tmp_path / filename
    path.write_bytes(payload)
    with pytest.raises(ParserNotFoundError) as exc:
        detect_parser(path)
    msg = str(exc.value)
    assert "doesn't recognise the format" in msg
    assert "--format <name>" in msg


def test_valid_23andme_file_still_detected(tmp_path: Path) -> None:
    path = tmp_path / "genome_user.txt"
    path.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "rs1801133\t1\t11856378\tAG\n",
        encoding="utf-8",
    )
    parser = detect_parser(path)
    assert parser.name == "23andme"


def test_analyze_cli_fails_closed_with_non_genotype_hint(tmp_path: Path) -> None:
    path = tmp_path / "ancestry_composition.csv"
    path.write_text(_TWENTYTHREE_ANCESTRY, encoding="utf-8")
    out = tmp_path / "report.json"
    result = CliRunner().invoke(
        main,
        ["analyze", str(path), "--no-update", "--data-dir", str(tmp_path), "--output", str(out)],
        env={"COLUMNS": "300"},
    )
    assert result.exit_code != 0
    assert "genome_*.txt" in result.output
    assert not out.exists()


def test_detection_probes_bound_decompression_and_handle_hostile_json_safely(
    tmp_path: Path,
) -> None:
    """Detection probes bound gzip inflation, fall back on hostile JSON, and keep damage errors."""
    from allelix.parsers._helpers import DamagedFileError, open_probe_text
    from allelix.parsers._non_genotype import sniff_non_genotype_hint

    # 1. Highly compressible 4 MiB single-line gzip stream: probe stops at budget.
    big_gz = tmp_path / "bomb_like.txt.gz"
    big_gz.write_bytes(gzip.compress(b"A" * (4 * 1024 * 1024)))
    with open_probe_text(big_gz, max_bytes=4096) as fh:
        data = fh.read()
    assert len(data) == 4096
    with pytest.raises(ParserNotFoundError):
        detect_parser(big_gz)

    # 2. Deeply nested JSON (RecursionError) and oversized integer JSON (ValueError) fall back.
    deep_json = tmp_path / "deep.json"
    deep_json.write_text('{"a":' * 1500 + "1" + "}" * 1500, encoding="utf-8")
    assert sniff_non_genotype_hint(deep_json) is None

    big_int_json = tmp_path / "bigint.json"
    big_int_json.write_text('{"n": ' + ("9" * 5000) + "}", encoding="utf-8")
    assert sniff_non_genotype_hint(big_int_json) is None

    # 3. ZIP-wrapped damaged gzip raises DamagedFileError (not misclassified as normal refusal)
    valid_gz = gzip.compress(b"col1,col2\n1,2\n" * 20)
    cut_gz = valid_gz[: len(valid_gz) // 2]
    zip_gz = tmp_path / "cut_inner.zip"
    with zipfile.ZipFile(zip_gz, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("inner.txt.gz", cut_gz)
    with pytest.raises(DamagedFileError):
        detect_parser(zip_gz)


def test_long_header_metadata_zip_gzip_eof_validation_and_probe_budget_rsidlist(
    tmp_path: Path,
) -> None:
    """Long headers keep full metadata; ZIP+gzip validates EOF; probe cap keeps rsidlist."""
    from allelix.parsers._helpers import (
        _GZIP_PROBE_BYTES,
        DamagedFileError,
        open_genotype_text,
    )
    from allelix.parsers.genesforgood import GenesForGoodParser
    from allelix.parsers.myheritage import MyHeritageParser
    from allelix.parsers.rsidlist import RsidGenotypeListParser

    # 1. MyHeritage >64 KiB preceding comment does not drop ##reference/##method
    mh = tmp_path / "long_mh.csv"
    mh.write_text(
        "# MyHeritage DNA raw data.\n"
        f"# {'x' * 70000}\n"
        "##reference=build38\n"
        "##method=low_pass_imputed\n"
        "RSID,CHROMOSOME,POSITION,RESULT\n"
        '"rs1801133","1","11856378","AG"\n',
        encoding="utf-8",
    )
    meta_mh = MyHeritageParser().get_metadata(mh)
    assert meta_mh["build"] == "GRCh38"
    assert meta_mh["method"] == "low_pass_imputed"

    # Genes for Good >64 KiB first line still detects imputed method in get_metadata()
    gfg = tmp_path / "long_gfg.txt"
    gfg.write_text(
        f"# Genes for Good v1 {'x' * 70000} imputed genotype calls\nrs1801133\t1\t11856378\tAG\n",
        encoding="utf-8",
    )
    assert GenesForGoodParser().can_parse(gfg) is True
    assert GenesForGoodParser().get_metadata(gfg)["method"] == "array-imputed"

    # 2. Full read of ZIP-wrapped gzip with >1 MiB tail validates outer ZIP CRC/size
    inner_bytes = gzip.compress(b"RSID,CHROMOSOME,POSITION,RESULT\n") + (b"P" * (1_500_000))
    zip_ok = tmp_path / "tail_ok.zip"
    with zipfile.ZipFile(zip_ok, "w", compression=zipfile.ZIP_STORED) as zf:
        zf.writestr("inner.csv.gz", inner_bytes)
    with open_genotype_text(zip_ok) as fh:
        assert fh.read() == "RSID,CHROMOSOME,POSITION,RESULT\n"

    # Flip one bit near the end of the 1.5 MiB tail -> full parse hits ZIP CRC mismatch.
    raw_zip = bytearray(zip_ok.read_bytes())
    tail_pos = raw_zip.rindex(b"PPPPPPPP")
    raw_zip[tail_pos] ^= 0x01
    zip_bad_crc = tmp_path / "tail_bad_crc.zip"
    zip_bad_crc.write_bytes(bytes(raw_zip))
    with (
        pytest.raises(DamagedFileError, match="corrupt zip member"),
        open_genotype_text(zip_bad_crc) as fh,
    ):
        fh.read()

    # 3. rsidlist cut mid-line by 64 KiB probe budget still recognized on complete rows.
    row = "rs1000001\tAA\n"
    pad_len = _GZIP_PROBE_BYTES - (len(row) * 3) - 6  # budget lands ~3 bytes into row 4
    rlist = tmp_path / "budget_rsidlist.txt"
    rlist.write_text(
        f"# {'c' * pad_len}\nrs1000001\tAA\nrs1000002\tGG\nrs1000003\tCT\nrs1000004\tAG\n",
        encoding="utf-8",
    )
    assert RsidGenotypeListParser().can_parse(rlist) is True

    # 4. 12,000-byte truncated unknown text raises DamagedFileError both as .gz and in .zip
    payload = "".join(f"unknown_col_{i:04d},val_{i:04d}\n" for i in range(500)).encode("utf-8")
    assert 10000 < len(payload) < _GZIP_PROBE_BYTES
    gz_full = gzip.compress(payload)
    gz_cut = gz_full[: len(gz_full) - 50]
    raw_cut = tmp_path / "cut_12k.csv.gz"
    raw_cut.write_bytes(gz_cut)
    with pytest.raises(DamagedFileError):
        detect_parser(raw_cut)
    zip_cut = tmp_path / "cut_12k.zip"
    with zipfile.ZipFile(zip_cut, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("unknown.csv.gz", gz_cut)
    with pytest.raises(DamagedFileError):
        detect_parser(zip_cut)


def test_exact_budget_eof_split_utf8_and_multimember_gzip_damage(tmp_path: Path) -> None:
    """Exact 65,536-byte EOF, split UTF-8 at probe boundary, and multi-member gzip damage."""
    from allelix.parsers._helpers import _GZIP_PROBE_BYTES, DamagedFileError
    from allelix.parsers.rsidlist import RsidGenotypeListParser

    # 1. Three-row rsID list with NO final newline at exactly 65,535 and 65,536 bytes -> accepted
    body = "rs1000001\tAA\nrs1000002\tGG\nrs1000003\tCT"
    for target_size in (_GZIP_PROBE_BYTES - 1, _GZIP_PROBE_BYTES):
        pad = target_size - len(body) - len("# \n")
        exact = tmp_path / f"exact_{target_size}.txt"
        exact.write_bytes(f"# {'a' * pad}\n{body}".encode())
        assert exact.stat().st_size == target_size
        assert RsidGenotypeListParser().can_parse(exact) is True
        assert detect_parser(exact).name == "rsid-genotype"

    # 2. Three complete rows followed by a comment with 'é' (0xC3 0xA9) split at byte 65,536
    rows = b"rs1000001\tAA\nrs1000002\tGG\nrs1000003\tCT\n# "
    pad_bytes = _GZIP_PROBE_BYTES - len(rows) - 1  # puts 0xC3 at byte 65,536 and 0xA9 at 65,537
    split_utf8 = tmp_path / "split_utf8_rsidlist.txt"
    split_utf8.write_bytes(rows + (b"x" * pad_bytes) + "é\nrs1000004\tAG\n".encode())
    assert split_utf8.read_bytes()[_GZIP_PROBE_BYTES - 1 : _GZIP_PROBE_BYTES + 1] == b"\xc3\xa9"
    assert RsidGenotypeListParser().can_parse(split_utf8) is True
    assert detect_parser(split_utf8).name == "rsid-genotype"

    # Control: truncated invalid UTF-8 at physical EOF (no byte 65,537) is still rejected
    bad_eof = tmp_path / "bad_utf8_eof.txt"
    bad_eof.write_bytes(rows + b"\xc3")
    assert RsidGenotypeListParser().can_parse(bad_eof) is False

    # 3. Standalone multi-member gzip: intact 12k member 1 + truncated member 2 -> DamagedFileError
    m1_text = "".join(f"unknown_col_{i:04d},val_{i:04d}\n" for i in range(500)).encode("utf-8")
    m2_text = "".join(f"more_col_{i:04d},val_{i:04d}\n" for i in range(200)).encode("utf-8")
    m1_gz = gzip.compress(m1_text)
    m2_gz = gzip.compress(m2_text)
    multi_cut = tmp_path / "multimember_cut.csv.gz"
    multi_cut.write_bytes(m1_gz + m2_gz[: len(m2_gz) // 2])
    with pytest.raises(DamagedFileError):
        detect_parser(multi_cut)

    # 4. 3-byte UTF-8 '€' (E2 82 AC) crossing BOTH gzip member 1/2 boundary AND byte 65,536
    prefix = b"rs1000001\tAA\nrs1000002\tGG\nrs1000003\tCT\n# "
    # E2 at byte 65,535 (end of m1), 82 at byte 65,536 (start of m2), AC in lookahead
    pad_len = _GZIP_PROBE_BYTES - len(prefix) - 2
    euro = "€".encode()
    assert euro == b"\xe2\x82\xac"
    m1_euro = prefix + (b"x" * pad_len) + euro[:1]
    assert len(m1_euro) == _GZIP_PROBE_BYTES - 1
    m2_euro = euro[1:] + b"\nrs1000004\tAG\n"
    euro_gz = tmp_path / "split_euro_multimember.txt.gz"
    euro_gz.write_bytes(gzip.compress(m1_euro) + gzip.compress(m2_euro))
    assert RsidGenotypeListParser().can_parse(euro_gz) is True
    assert detect_parser(euro_gz).name == "rsid-genotype"

    # 5. Damage observed during 1-byte lookahead at exact 65,536 bytes -> DamagedFileError
    first_member = b"unknown_alpha_beta_gamma\n" * 480  # 12,000 bytes
    second_member = b"unknown_delta_epsilon___\n" * 2141 + b"X" * 11  # total = 65,536 bytes
    assert len(first_member) + len(second_member) == _GZIP_PROBE_BYTES
    m2_damaged = gzip.compress(second_member)[:-1]  # missing final footer byte
    exact_64k_dmg = tmp_path / "exact_64k_footer_cut.csv.gz"
    exact_64k_dmg.write_bytes(gzip.compress(first_member) + m2_damaged)
    with pytest.raises(DamagedFileError):
        detect_parser(exact_64k_dmg)

    # 6. Malformed UTF-8 surrogate ED A0 80 (plus overlong / >U+10FFFF) split across member +
    # budget boundary must raise UnicodeDecodeError and fail rsID detection.
    from allelix.parsers._helpers import open_probe_text

    for name, bad_seq in (
        ("surrogate", b"\xed\xa0\x80"),
        ("overlong", b"\xe0\x80\x80"),
        ("above_max", b"\xf4\x90\x80\x80"),
    ):
        # byte 0 at 65,535 (end of m1), byte 1 at 65,536 (start of m2), rest in lookahead
        bad_pad = _GZIP_PROBE_BYTES - len(prefix) - 2
        m1_bad = prefix + (b"x" * bad_pad) + bad_seq[:1]
        m2_bad = bad_seq[1:] + b"\nrs1000004\tAG\n"
        bad_gz = tmp_path / f"malformed_{name}_split.txt.gz"
        bad_gz.write_bytes(gzip.compress(m1_bad) + gzip.compress(m2_bad))
        with pytest.raises(UnicodeDecodeError), open_probe_text(bad_gz) as fh:
            fh.read()
        assert RsidGenotypeListParser().can_parse(bad_gz) is False
        with pytest.raises(ParserNotFoundError):
            detect_parser(bad_gz)

    # 7. Consecutive CR (\r\r) split across a gzip member boundary preserves both blank lines
    # identically to single-member input (201 preamble lines refused; 200 accepted).
    rows_3 = b"rs1000001\tAA\nrs1000002\tGG\nrs1000003\tCT\n"
    for preamble_lines, expected in ((201, False), (200, True)):
        part1 = b"\r" * preamble_lines  # ends in \r\r
        single_gz = tmp_path / f"cr_single_{preamble_lines}.txt.gz"
        split_gz = tmp_path / f"cr_split_{preamble_lines}.txt.gz"
        single_gz.write_bytes(gzip.compress(part1 + rows_3))
        split_gz.write_bytes(gzip.compress(part1) + gzip.compress(rows_3))
        with open_probe_text(single_gz) as fh1, open_probe_text(split_gz) as fh2:
            assert fh1.read() == fh2.read()
        assert RsidGenotypeListParser().can_parse(single_gz) is expected
        assert RsidGenotypeListParser().can_parse(split_gz) is expected

    # 8. Short gzip reads across 3 members: F0 | 9F | 98 58 and truncated F0 | 9F | 98 at EOF
    # must raise UnicodeDecodeError; valid F0 | 9F | 98 80 across 3 members must still pass.
    pad_f0 = _GZIP_PROBE_BYTES - len(prefix) - 1  # places F0 at exact byte 65,536
    m1_f0 = prefix + (b"x" * pad_f0) + b"\xf0"
    assert len(m1_f0) == _GZIP_PROBE_BYTES

    bad_3m = tmp_path / "three_member_bad_utf8.txt.gz"
    bad_3m.write_bytes(gzip.compress(m1_f0) + gzip.compress(b"\x9f") + gzip.compress(b"\x98X\n"))
    with pytest.raises(UnicodeDecodeError), open_probe_text(bad_3m) as fh:
        fh.read()
    assert RsidGenotypeListParser().can_parse(bad_3m) is False

    eof_3m = tmp_path / "three_member_eof_utf8.txt.gz"
    eof_3m.write_bytes(gzip.compress(m1_f0) + gzip.compress(b"\x9f") + gzip.compress(b"\x98"))
    with pytest.raises(UnicodeDecodeError), open_probe_text(eof_3m) as fh:
        fh.read()
    assert RsidGenotypeListParser().can_parse(eof_3m) is False

    ok_3m = tmp_path / "three_member_ok_emoji.txt.gz"
    ok_3m.write_bytes(gzip.compress(m1_f0) + gzip.compress(b"\x9f") + gzip.compress(b"\x98\x80\n"))
    assert RsidGenotypeListParser().can_parse(ok_3m) is True
    assert detect_parser(ok_3m).name == "rsid-genotype"

    # 9. Replacement-mode hint probe: trailing NBSP (\xc2\xa0) split at byte 8,192 of a
    # Promethease CSV header must discard the split character cleanly (no U+FFFD in column name).
    from allelix.parsers._non_genotype import _SNIFF_BYTES, sniff_non_genotype_hint

    nbsp = "\u00a0".encode()
    assert nbsp == b"\xc2\xa0"
    hdr_prefix = b"Magnitude,Summary,"
    hdr_tail = b"Repute"
    pad_spaces = _SNIFF_BYTES - len(hdr_prefix) - len(hdr_tail) - 1
    prom_split = tmp_path / "promethease_nbsp_split.csv"
    prom_split.write_bytes(
        hdr_prefix + (b" " * pad_spaces) + hdr_tail + nbsp + b"\n3.0,test,Good\n"
    )
    assert prom_split.read_bytes()[_SNIFF_BYTES - 1 : _SNIFF_BYTES + 1] == nbsp
    hint = sniff_non_genotype_hint(prom_split)
    assert hint is not None and "Promethease" in hint
