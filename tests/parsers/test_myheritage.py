# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for the MyHeritage DNA parser."""

from __future__ import annotations

from pathlib import Path

import pytest

from allelix.parsers.myheritage import MyHeritageParser


@pytest.fixture
def parser() -> MyHeritageParser:
    return MyHeritageParser()


def _write(tmp_path: Path, contents: str, name: str = "f.csv") -> Path:
    f = tmp_path / name
    f.write_text(contents, encoding="utf-8")
    return f


class TestParserAttributes:
    def test_required_metadata(self, parser: MyHeritageParser) -> None:
        assert parser.name == "myheritage"
        assert parser.display_name == "MyHeritage DNA"
        assert ".csv" in parser.file_extensions
        assert parser.url


class TestCanParse:
    def test_recognizes_real_fixture(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        assert parser.can_parse(mock_myheritage_path) is True

    def test_rejects_ftdna_file(self, parser: MyHeritageParser, mock_ftdna_path: Path) -> None:
        assert parser.can_parse(mock_ftdna_path) is False

    def test_rejects_23andme_file(self, parser: MyHeritageParser, mock_23andme_path: Path) -> None:
        assert parser.can_parse(mock_23andme_path) is False

    def test_rejects_ancestrydna_file(
        self, parser: MyHeritageParser, mock_ancestrydna_path: Path
    ) -> None:
        assert parser.can_parse(mock_ancestrydna_path) is False

    def test_rejects_empty_file(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(tmp_path, "")
        assert parser.can_parse(f) is False

    def test_rejects_missing_file(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        assert parser.can_parse(tmp_path / "does_not_exist.csv") is False

    def test_rejects_binary_file(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = tmp_path / "binary.csv"
        f.write_bytes(b"\x00\x01\x02\xff\xfe")
        assert parser.can_parse(f) is False


class TestParse:
    def test_yields_variants_from_fixture(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        variants = list(parser.parse(mock_myheritage_path))
        assert len(variants) == 11

    def test_known_mthfr_variant(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        variants = list(parser.parse(mock_myheritage_path))
        mthfr = next(v for v in variants if v.rsid == "rs1801133")
        assert mthfr.chromosome == "1"
        assert mthfr.position == 11856378
        assert mthfr.allele1 == "G"
        assert mthfr.allele2 == "A"
        assert mthfr.is_heterozygous

    def test_concatenated_genotype_split(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        variants = list(parser.parse(mock_myheritage_path))
        comt = next(v for v in variants if v.rsid == "rs4680")
        assert comt.allele1 == "G"
        assert comt.allele2 == "A"
        assert comt.is_heterozygous

    def test_homozygous_variant(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        variants = list(parser.parse(mock_myheritage_path))
        v = next(v for v in variants if v.rsid == "rs3999990011")
        assert v.allele1 == "C"
        assert v.allele2 == "C"
        assert not v.is_heterozygous

    def test_no_calls_preserved(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        variants = list(parser.parse(mock_myheritage_path))
        no_call = next(v for v in variants if v.rsid == "rs3999990001")
        assert no_call.is_no_call
        assert no_call.allele1 == "-"
        assert no_call.allele2 == "-"

    def test_mt_chromosome_haploid(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        variants = list(parser.parse(mock_myheritage_path))
        mt = next(v for v in variants if v.rsid == "rs3999990002")
        assert mt.chromosome == "MT"
        assert mt.allele1 == "G"
        assert mt.allele2 == "G"

    def test_x_chromosome(self, parser: MyHeritageParser, mock_myheritage_path: Path) -> None:
        variants = list(parser.parse(mock_myheritage_path))
        x = next(v for v in variants if v.rsid == "rs3999990003")
        assert x.chromosome == "X"
        assert x.allele1 == "C"
        assert x.allele2 == "T"

    def test_y_chromosome_haploid(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        variants = list(parser.parse(mock_myheritage_path))
        y = next(v for v in variants if v.rsid == "rs3999990004")
        assert y.chromosome == "Y"
        assert y.allele1 == "T"
        assert y.allele2 == "T"

    def test_strips_double_quotes(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(
            tmp_path,
            '# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n"rs1","1","100","AG"\n',
        )
        variants = list(parser.parse(f))
        assert len(variants) == 1
        assert variants[0].rsid == "rs1"
        assert variants[0].position == 100

    def test_double_double_quoted_fields(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        """MyHeritage's "extra quotes" variant wraps fields in double-double-quotes."""
        f = _write(
            tmp_path,
            '# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n""rs1"",""1"",""100"",""AG""\n',
        )
        variants = list(parser.parse(f))
        assert len(variants) == 1
        assert variants[0].rsid == "rs1"
        assert variants[0].allele1 == "A"
        assert variants[0].allele2 == "G"

    def test_unquoted_data_rows(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(
            tmp_path,
            "# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\nrs1,1,100,AG\nrs2,2,200,CT\n",
        )
        variants = list(parser.parse(f))
        assert len(variants) == 2

    def test_skips_comment_lines(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(
            tmp_path,
            "# MyHeritage\n# extra\nRSID,CHROMOSOME,POSITION,RESULT\n"
            '# data comment\n"rs1","1","100","AG"\n',
        )
        variants = list(parser.parse(f))
        assert len(variants) == 1

    def test_skips_blank_lines(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(
            tmp_path,
            '# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n\n"rs1","1","100","AG"\n\n',
        )
        variants = list(parser.parse(f))
        assert len(variants) == 1

    def test_skips_malformed_column_count(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(
            tmp_path,
            '# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n"rs1","1","100","AG"\n'
            "malformed\n"
            '"rs2","2","200","CT"\n',
        )
        variants = list(parser.parse(f))
        assert [v.rsid for v in variants] == ["rs1", "rs2"]

    def test_skips_invalid_position(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(
            tmp_path,
            '# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n"rs1","1","BAD","AG"\n'
            '"rs2","2","200","CT"\n',
        )
        variants = list(parser.parse(f))
        assert [v.rsid for v in variants] == ["rs2"]

    def test_handles_crlf_line_endings(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(
            tmp_path,
            '# MyHeritage\r\nRSID,CHROMOSOME,POSITION,RESULT\r\n"rs1","1","100","AG"\r\n',
        )
        variants = list(parser.parse(f))
        assert len(variants) == 1
        assert variants[0].allele1 == "A"

    def test_streaming_returns_iterator(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        result = parser.parse(mock_myheritage_path)
        assert iter(result) is result or hasattr(result, "__next__")


class TestMetadata:
    def test_no_build_statement_is_none(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        meta = parser.get_metadata(mock_myheritage_path)
        assert meta["build"] is None
        assert meta["format"] == "myheritage"
        assert meta["sample_id"] == ""

    @pytest.mark.parametrize(
        "name", ["myheritage_tab_delimited.txt", "myheritage_spreadsheet_resaved.csv"]
    )
    def test_prose_build_line_is_the_label(self, parser: MyHeritageParser, name: str) -> None:
        """'... with respect to the human reference build 37.', with or without
        the '#' a spreadsheet strips."""
        meta = parser.get_metadata(Path(__file__).parent.parent / "fixtures" / name)
        assert meta["build"] == "GRCh37"

    def test_metadata_has_no_snp_count_field(
        self, parser: MyHeritageParser, mock_myheritage_path: Path
    ) -> None:
        meta = parser.get_metadata(mock_myheritage_path)
        assert "snp_count" not in meta


class TestEdgeCases:
    def test_header_only_file_yields_zero_variants(
        self, parser: MyHeritageParser, tmp_path: Path
    ) -> None:
        f = _write(tmp_path, "# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n")
        assert list(parser.parse(f)) == []

    def test_empty_genotype_is_no_call(self, parser: MyHeritageParser, tmp_path: Path) -> None:
        f = _write(
            tmp_path,
            '# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n"rs1","1","100",""\n',
        )
        variants = list(parser.parse(f))
        assert len(variants) == 1
        assert variants[0].is_no_call

    def test_three_char_genotype_is_no_call(
        self, parser: MyHeritageParser, tmp_path: Path
    ) -> None:
        f = _write(
            tmp_path,
            '# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n"rs1","1","100","ABC"\n',
        )
        variants = list(parser.parse(f))
        assert len(variants) == 1
        assert variants[0].is_no_call


class TestAutoDetection:
    def test_registry_detects_myheritage(self, mock_myheritage_path: Path) -> None:
        from allelix.parsers import detect_parser

        parser = detect_parser(mock_myheritage_path)
        assert parser.name == "myheritage"

    def test_registry_lookup_by_name(self) -> None:
        from allelix.parsers import get_parser_by_name

        parser = get_parser_by_name("myheritage")
        assert isinstance(parser, MyHeritageParser)

    def test_ftdna_not_confused_with_myheritage(self, mock_ftdna_path: Path) -> None:
        from allelix.parsers import detect_parser

        parser = detect_parser(mock_ftdna_path)
        assert parser.name == "ftdna"

    def test_myheritage_detected_and_ftdna_rejects(self, mock_myheritage_path: Path) -> None:
        """FTDNA and MyHeritage share the same column header, so
        the registry used to depend on its own ordering to route
        correctly. FTDNA now rejects files carrying the MyHeritage
        signature comment, making detection mutually exclusive —
        `detect_parser` returns MyHeritage regardless of registry order.
        """
        from allelix.parsers.ftdna import FTDNAParser

        ftdna = FTDNAParser()
        assert ftdna.can_parse(mock_myheritage_path) is False

        from allelix.parsers import detect_parser

        parser = detect_parser(mock_myheritage_path)
        assert parser.name == "myheritage"


def test_myheritage_edge_branches(tmp_path: Path) -> None:
    """Cover sniff limit, preamble warning cap, and metadata header edge cases."""
    from allelix.parsers.myheritage import PREAMBLE_WARNING_LIMIT, SNIFF_LINE_LIMIT

    parser = MyHeritageParser()

    # Over SNIFF_LINE_LIMIT comments without signature -> can_parse False, get_metadata safe.
    many_comments = tmp_path / "comments.csv"
    many_comments.write_text("# comment\n" * (SNIFF_LINE_LIMIT + 5), encoding="utf-8")
    assert parser.can_parse(many_comments) is False
    assert parser.get_metadata(many_comments)["build"] is None

    # Empty file & missing file -> get_metadata returns default without raising.
    empty = tmp_path / "empty.csv"
    empty.write_text("", encoding="utf-8")
    assert parser.get_metadata(empty)["build"] is None
    assert parser.get_metadata(tmp_path / "missing.csv")["build"] is None

    # Metadata with ##method, ##reference (valid & unknown), and prose after build is already set.
    meta_file = tmp_path / "meta.csv"
    meta_file.write_text(
        "##method=wgs\n"
        "##other=ignored\n"
        "##reference=unknown_ref\n"
        "##reference=build38\n"
        "# already set build 37 prose\n"
        "RSID,CHROMOSOME,POSITION,RESULT\n",
        encoding="utf-8",
    )
    meta = parser.get_metadata(meta_file)
    assert meta["method"] == "wgs"
    assert meta["build"] == "GRCh38"

    # Non-comment spreadsheet preamble lines exceeding PREAMBLE_WARNING_LIMIT before header.
    preamble = "\n".join(f"junk preamble {i}" for i in range(PREAMBLE_WARNING_LIMIT + 2))
    csv_file = tmp_path / "preamble.csv"
    csv_file.write_text(
        f'{preamble}\nRSID,CHROMOSOME,POSITION,RESULT\n"rs1","1","100","AG"\n',
        encoding="utf-8",
    )
    rows = list(parser.parse(csv_file))
    assert len(rows) == 1
    assert rows[0].rsid == "rs1"
