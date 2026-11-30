# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The closed list of consequence terms.

Sequence Ontology terms as VEP writes them, with VEP's impact and rank
(Ensembl 116). These 26 and no others: ``join`` refuses any other term.
Terms VEP has but Allelix does not emit in 2.8 (structural, regulatory,
NMD, mature miRNA, intergenic) are left out on purpose; see
docs/formats.md.
"""

from __future__ import annotations

HIGH, MODERATE, LOW, MODIFIER = "HIGH", "MODERATE", "LOW", "MODIFIER"

# In VEP's rank order, most severe first.
TERMS: tuple[tuple[str, str], ...] = (
    ("splice_acceptor_variant", HIGH),
    ("splice_donor_variant", HIGH),
    ("stop_gained", HIGH),
    ("frameshift_variant", HIGH),
    ("stop_lost", HIGH),
    ("start_lost", HIGH),
    ("inframe_insertion", MODERATE),
    ("inframe_deletion", MODERATE),
    ("missense_variant", MODERATE),
    ("protein_altering_variant", MODERATE),
    ("splice_donor_5th_base_variant", LOW),
    ("splice_region_variant", LOW),
    ("splice_donor_region_variant", LOW),
    ("splice_polypyrimidine_tract_variant", LOW),
    ("incomplete_terminal_codon_variant", LOW),
    ("start_retained_variant", LOW),
    ("stop_retained_variant", LOW),
    ("synonymous_variant", LOW),
    ("coding_sequence_variant", MODIFIER),
    ("5_prime_UTR_variant", MODIFIER),
    ("3_prime_UTR_variant", MODIFIER),
    ("non_coding_transcript_exon_variant", MODIFIER),
    ("intron_variant", MODIFIER),
    ("non_coding_transcript_variant", MODIFIER),
    ("upstream_gene_variant", MODIFIER),
    ("downstream_gene_variant", MODIFIER),
)

RANK = {term: i for i, (term, _impact) in enumerate(TERMS)}
IMPACT = dict(TERMS)
_IMPACT_ORDER = (HIGH, MODERATE, LOW, MODIFIER)


def join(terms: set[str] | frozenset[str]) -> tuple[str, str]:
    """An entry's ``Consequence`` (terms joined with ``&``, in rank order) and its ``IMPACT``.

    Raises ValueError for an empty set or a term outside the closed list.
    """
    unknown = set(terms) - RANK.keys()
    if unknown or not terms:
        raise ValueError(f"not in the closed consequence list: {sorted(unknown) or 'none given'}")
    ordered = sorted(terms, key=RANK.__getitem__)
    impact = min((IMPACT[t] for t in ordered), key=_IMPACT_ORDER.index)
    return "&".join(ordered), impact
