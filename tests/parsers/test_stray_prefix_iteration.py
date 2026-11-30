# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Iterating a genotype file checks line one for stray characters, then reads lines straight.

``open_genotype_text`` wraps the file so a few characters typed before line one's ``#`` are
dropped. Only the first non-blank line can have them, so once it is read the lines come from
the inner text stream without a wrapper call per line. Every way the readers take lines gives
the same text as before: ``for`` loops (one after another, as the VCF header and data loops
do), ``readline`` and ``next``, on plain and gzipped files.
"""

from __future__ import annotations

import gzip
from typing import TYPE_CHECKING

import pytest

from allelix.parsers import _helpers
from allelix.parsers._helpers import open_genotype_text

if TYPE_CHECKING:
    from pathlib import Path

BODIES = {
    "plain": "##fileformat=VCFv4.2\n#CHROM\tPOS\n1\t100\n1\t200\n",
    "stray": "xy##fileformat=VCFv4.2\n#CHROM\tPOS\n1\t100\n",
    "blank_first": "\n  \n##fileformat=VCFv4.2\n1\t100\n",
    "stray_after_blank": "\n\nab#c\n1\t2\n",
    "crlf": "##a\r\n#CHROM\r\n1\t2\r\n",
    "no_final_newline": "##a\n1\t2",
    "only_blank": "\n\n\n",
    "empty": "",
    "far_hash": "x" * 40 + "#late\n1\t2\n",
}


def _expected(body: str) -> list[str]:
    # The file is read with universal newlines.
    lines = body.replace("\r\n", "\n").splitlines(keepends=True)
    for n, line in enumerate(lines):
        if line.strip():
            hash_at = line.find("#")
            if 0 < hash_at <= _helpers.STRAY_PREFIX_MAX:
                lines[n] = line[hash_at:]
            break
    return lines


@pytest.fixture(params=sorted(BODIES))
def made(request, tmp_path: Path) -> tuple[list[Path], list[str]]:
    body = BODIES[request.param]
    plain = tmp_path / f"{request.param}.vcf"
    plain.write_bytes(body.encode())
    packed = tmp_path / f"{request.param}.vcf.gz"
    packed.write_bytes(gzip.compress(body.encode()))
    return [plain, packed], _expected(body)


def test_a_for_loop_gives_the_lines(made):
    paths, want = made
    for path in paths:
        with open_genotype_text(path) as fh:
            assert list(fh) == want


def test_two_loops_in_turn_give_the_lines_once(made):
    paths, want = made
    for path in paths:
        with open_genotype_text(path) as fh:
            got = []
            for line in fh:
                got.append(line)
                if line.startswith("#CHROM") or len(got) == 2:
                    break
            got += list(fh)
            assert got == want


def test_readline_next_and_iteration_mix(made):
    paths, want = made
    for path in paths:
        with open_genotype_text(path) as fh:
            got = [fh.readline()] if want else []
            if len(want) > 1:
                got.append(next(fh))
            got += list(fh)
            assert got == want


def test_after_line_one_the_wrapper_is_not_called_per_line(tmp_path: Path, monkeypatch):
    path = tmp_path / "many.vcf"
    path.write_text("\n##fileformat=VCFv4.2\n" + "".join(f"1\t{n}\n" for n in range(1, 500)))
    calls = []
    real = _helpers._StrayPrefixText.readline

    def counting(self, size=-1):
        calls.append(size)
        return real(self, size)

    monkeypatch.setattr(_helpers._StrayPrefixText, "readline", counting)
    with open_genotype_text(path) as fh:
        assert sum(1 for _ in fh) == 501
    assert len(calls) <= 2


def test_iterating_a_closed_file_raises(tmp_path: Path):
    path = tmp_path / "a.vcf"
    path.write_text("##a\n1\t2\n")
    fh = open_genotype_text(path)
    fh.close()
    with pytest.raises(ValueError):
        iter(fh)
