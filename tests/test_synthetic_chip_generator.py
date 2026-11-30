"""test_data/make_synthetic_chip.py writes a full-size synthetic 23andMe chip file.

The same rows write the same bytes. The file is read as 23andMe raw data on GRCh37 from its
known-SNP positions, with every row the generator wrote, sorted by chromosome and position. Its
rsIDs, other than the known-SNP sites, are in a range dbSNP does not use.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

from allelix.cli import _helpers
from allelix.reports._pipeline import decide_file_build

GENERATOR = Path(__file__).resolve().parents[1] / "test_data" / "make_synthetic_chip.py"


@pytest.fixture(scope="module")
def make():
    spec = importlib.util.spec_from_file_location("make_synthetic_chip", GENERATOR)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _rows(path):
    return [line.split("\t") for line in path.read_text().splitlines() if not line.startswith("#")]


def test_the_same_rows_write_the_same_bytes(tmp_path, make):
    make.write(tmp_path / "a.txt", 3000)
    make.write(tmp_path / "b.txt", 3000)
    assert (tmp_path / "a.txt").read_bytes() == (tmp_path / "b.txt").read_bytes()
    make.write(tmp_path / "c.txt", 3001)
    assert (tmp_path / "c.txt").read_bytes() != (tmp_path / "a.txt").read_bytes()


def test_every_row_is_written_sorted_with_the_known_snps(tmp_path, make):
    make.write(tmp_path / "chip.txt", 6000)
    rows = _rows(tmp_path / "chip.txt")
    assert len(rows) == 6000
    order = list(make.LENGTHS)
    keys = [(order.index(chrom), int(pos)) for _rsid, chrom, pos, _gt in rows]
    assert keys == sorted(keys) and len(set(keys)) == len(keys)
    assert {(r, c, int(p)) for r, c, p, _g in rows} >= {(r, c, p) for r, c, p, _g in make.KNOWN}
    assert len(make.KNOWN) == 10 and "rs4680" not in {r for r, _c, _p, _g in rows}
    invented = [int(r[2:]) for r, _c, _p, _g in rows if r not in {k[0] for k in make.KNOWN}]
    assert min(invented) >= 4000000000
    assert all(int(p) <= make.LENGTHS[c] for _r, c, p, _g in rows)
    assert {len(g) for _r, c, _p, g in rows if c in ("Y", "MT")} == {1}


def test_the_file_is_read_as_23andme_on_grch37_from_its_positions(tmp_path, make):
    path = tmp_path / "chip.txt"
    make.write(path, 6000)
    parser = _helpers._resolve_parser(path, None)
    assert parser.name == "23andme"
    read = {"records": 0, "exhausted": False}
    real = parser.parse

    def counted(*args, **kwargs):
        for variant in real(*args, **kwargs):
            read["records"] += 1
            yield variant
        read["exhausted"] = True

    parser.parse = counted
    decision = decide_file_build(parser, path, parser.get_metadata(path), override=None)
    assert (decision.build, decision.source) == ("GRCh37", "seeds")
    assert (decision.seeds.inspected, decision.seeds.matched) == (10, 10)
    # with one known-SNP site left out, the build decision reads every record to the end
    assert read == {"records": 6000, "exhausted": True}
