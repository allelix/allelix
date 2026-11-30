# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""``normalize_chromosome`` is memoised: the same answer as the plain function, in a bounded cache.

The parser calls it for every record, and it is a pure function of the string, so a cache keyed
on the string changes nothing but the time. The cache is bounded, so a file that names a new
contig on every line cannot grow it without limit.
"""

from __future__ import annotations

import gzip
from pathlib import Path

from allelix.parsers._helpers import normalize_chromosome

TESTS = Path(__file__).resolve().parent.parent


def _fixture_contigs() -> set[str]:
    """Every CHROM value and ##contig ID in the repository's VCF test files."""
    names: set[str] = set()
    for path in sorted([*TESTS.rglob("*.vcf"), *TESTS.rglob("*.vcf.gz")]):
        opener = gzip.open if path.suffix == ".gz" else open
        try:
            with opener(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
                for line in fh:
                    if line.startswith("##contig=<ID="):
                        names.add(line[len("##contig=<ID=") :].split(",", 1)[0].rstrip(">\n"))
                    elif line and not line.startswith("#"):
                        names.add(line.split("\t", 1)[0])
        except (OSError, EOFError):
            continue
    return names


def _generated_contigs() -> set[str]:
    bases = [str(n) for n in range(30)] + ["X", "Y", "M", "MT", "XY", "PAR", "Un", "un_gl000220"]
    bases += ["GL000192.1", "hs37d5", "NC_000001.11", "KI270706v1_random", "1_KI270706v1_random"]
    names = {""}
    for base in bases:
        for prefix in ("", "chr", "CHR", "Chr", "cHr", "ch", "chrchr"):
            for spelt in {base, base.lower(), base.upper(), base.capitalize()}:
                names.add(prefix + spelt)
                names.add(" " + prefix + spelt)
    return names


SPELLINGS = sorted(_fixture_contigs() | _generated_contigs())


def test_the_function_is_memoised_in_a_bounded_cache():
    info = normalize_chromosome.cache_info()
    assert info.maxsize is not None and 0 < info.maxsize <= 65536


def test_every_spelling_gets_the_plain_function_s_answer_cold_and_warm():
    plain = normalize_chromosome.__wrapped__
    assert len(SPELLINGS) > 500
    normalize_chromosome.cache_clear()
    for _ in range(2):  # the first pass fills the cache, the second reads it back
        for name in SPELLINGS:
            assert normalize_chromosome(name) == plain(name), name


def test_a_new_contig_on_every_line_does_not_grow_the_cache_past_its_bound():
    normalize_chromosome.cache_clear()
    maxsize = normalize_chromosome.cache_info().maxsize
    for n in range(maxsize + 5000):
        assert normalize_chromosome(f"chrUn_contig{n}") == f"Un_contig{n}"
    assert normalize_chromosome.cache_info().currsize <= maxsize
