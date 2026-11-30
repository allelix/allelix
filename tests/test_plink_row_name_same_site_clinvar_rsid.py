# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""A PLINK row's name: a ClinVar rsID the identity table places at another locus is dropped.

ClinVar's own rsID that the table places only on another ALT of the same site
still names its ALT on every surface, the .bim row included; only a name the
table places at another locus is blanked (ADR-0063).

All identifiers in this module are synthetic.
"""

from __future__ import annotations

from allelix.annotators.naming_chain import Named
from allelix.cli.utility import _row_name

RS = "rs900262001"


def test_a_clinvar_rsid_placed_on_another_alt_of_the_site_names_the_row():
    named = Named(
        rsid=RS, source="clinvar", rejected={RS: "clinvar"}, clinvar_rejected=frozenset({RS})
    )
    assert _row_name(named) == RS


def test_a_clinvar_rsid_placed_at_another_locus_is_dropped_from_the_row():
    named = Named(
        rsid=RS,
        source="clinvar",
        rejected={RS: "clinvar"},
        clinvar_rejected=frozenset({RS}),
        foreign=frozenset({RS}),
    )
    assert _row_name(named) == ""


def test_an_unrejected_name_names_the_row():
    assert _row_name(Named(rsid=RS, source="written")) == RS
