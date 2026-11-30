# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The genetic codes the caller translates with: NCBI tables 1 and 2."""

from __future__ import annotations

_BASES = "TCAG"
# NCBI's tables in their own order: codon i is _BASES[i // 16], _BASES[i // 4 % 4],
# _BASES[i % 4]. ``*`` is a stop.
_TABLE_1 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_TABLE_2 = "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"

STANDARD = 1
VERTEBRATE_MITOCHONDRIAL = 2

STOP = "*"


def _codons(table: str) -> dict[str, str]:
    return {
        a + b + c: table[16 * i + 4 * j + k]
        for i, a in enumerate(_BASES)
        for j, b in enumerate(_BASES)
        for k, c in enumerate(_BASES)
    }


_CODES = {STANDARD: _codons(_TABLE_1), VERTEBRATE_MITOCHONDRIAL: _codons(_TABLE_2)}

# Codons read as Met at codon 1 (a start), by table: NCBI's start codons.
START_CODONS = {
    STANDARD: frozenset({"ATG"}),
    VERTEBRATE_MITOCHONDRIAL: frozenset({"ATT", "ATC", "ATA", "ATG", "GTG"}),
}

THREE_LETTER = {
    "A": "Ala",
    "R": "Arg",
    "N": "Asn",
    "D": "Asp",
    "C": "Cys",
    "Q": "Gln",
    "E": "Glu",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "L": "Leu",
    "K": "Lys",
    "M": "Met",
    "F": "Phe",
    "P": "Pro",
    "S": "Ser",
    "T": "Thr",
    "W": "Trp",
    "Y": "Tyr",
    "V": "Val",
    "U": "Sec",
    STOP: "Ter",
}


def translate_codon(codon: str, table: int = STANDARD) -> str | None:
    """One codon's amino acid (``*`` for a stop), or None for a codon with a non-ACGT base."""
    return _CODES[table].get(codon.upper())


def translate(sequence: str, table: int = STANDARD) -> str | None:
    """A whole number of codons as one-letter amino acids, or None if any codon is unknown."""
    if len(sequence) % 3:
        raise ValueError(f"not a whole number of codons: {len(sequence)} bases")
    out = []
    for i in range(0, len(sequence), 3):
        amino = translate_codon(sequence[i : i + 3], table)
        if amino is None:
            return None
        out.append(amino)
    return "".join(out)


def complement(sequence: str) -> str:
    """The reverse complement of a DNA sequence (``N`` stays ``N``)."""
    return sequence.upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
