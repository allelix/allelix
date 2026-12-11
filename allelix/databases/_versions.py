# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Interpreter version stamps for annotator cache invalidation.

Increment the constant for an annotator when its emit/suppression logic
changes in a way that should invalidate prior reports built against
existing caches.  The stamp is stored in the ``local_version_tag``
column of ``database_versions`` (e.g. ``iv:1``) so ``is_ready()`` can
reject stale caches without forcing a full re-download.
"""

# v2.2: per-SCV TSV loader (variant_summary + submission_summary)
# v2.2 follow-up: iv:3→iv:4 invalidates
# caches built by the broken loader that left placeholder CLNSIG values
# ("-", "not specified", "no classification provided", etc.) in the cache.
# Without this bump, existing iv:3 caches stay poisoned — is_ready() would
# treat them as current and the fix would only reach fresh / --force builds.
# iv:4→iv:5: the loader classifies records by their HGVS name (2.4.2).
# Normal-allele records (c.N=) lose their REF == ALT rows and their
# Pathogenic / Likely pathogenic rows, and REF == ALT non-SNV rows are
# dropped, so a REF == ALT row means this build's reference carries the
# variant allele. An iv:4 cache still holds the old rows and must not be
# read with the new rule.
# iv:5→iv:6 (2.5): flagged submissions are not loaded, and a GeneSymbol
# placeholder sentence ("covers 10 genes, ...") is stored as no gene.
# iv:6→iv:7 (2.5): each row carries ClinVar's aggregate classification and
# the submitter split, with outranked P/LP submissions kept where ADR-0045
# says so. An iv:6 cache lacks those columns and must be rebuilt. Every
# loader change bumps the version; users still rebuild once per release.
# iv:7→iv:8 (2.5): variants without an rsID are kept with an empty rsid
# (ADR-0046). An iv:7 cache lacks those rows and must be rebuilt.
# iv:8→iv:9 (2.5): normal-allele SNV records written REF == ALT are kept
# (CASP12 rs497116 on GRCh37), so a record reads the same on both builds,
# and every row carries ``normal_allele``. An iv:8 cache lacks both.
# iv:9→iv:10 (2.7): every placement of a VariationID on a build is kept
# (a pseudo-autosomal variant on X and on Y), each with its own copy of the
# variant's submissions. An iv:9 cache holds only the first placement.
CLINVAR_INTERPRETER_VERSION = 11
# Also bump for a change to how CPIC allele-function data is loaded: a bump
# makes existing ClinPGx caches not ready, and `allelix db update` rebuilds
# them, fetching the CPIC table again, so the change reaches them.
# iv:1->iv:2 (ADR-0076): exclude CPIC copy-number duplications and structural
# variations so CYP2D6 *1x2 does not overwrite *1 wild-type bases.
# Note: 3.0.1's deterministic non-Normal function_class precedence intentionally
# keeps iv:2 because downstream ClinPGx filtering only checks Normal vs.
# non-Normal (is_nonfinding is unchanged), avoiding unnecessary cache rebuilds.
PHARMGKB_INTERPRETER_VERSION = 2
# cv:8 stores per-(rsid, risk_allele, trait) rows with odds_raising_count for
# runtime direction resolution and post-carrier multi-ALT keying (ADR-0074).
GWAS_CATEGORIZER_VERSION = 8
# pv:7 records orientation metadata and sequence genotypes from raw SNPedia
# wiki pages.
SNPEDIA_PARSER_VERSION = 7
# sv:2 adds ``faf95_max`` (gnomAD v4.1 outbred continental 95% lower-bound
# filtering allele frequency, ``fafmax_faf95_max``) for BA1 common-allele
# decisions while keeping missing singletons as NULL.
GNOMAD_SCHEMA_VERSION = 2
# sv:1 stores gnomAD v4.1 whole-genome AFs and site AN at GWAS/multi-allelic
# loci for RareThirdAlleles and non-coding imputed-rarity lookups.
GWAS_GENOME_AF_SCHEMA_VERSION = 1
ALPHAMISSENSE_SCHEMA_VERSION = 1
CADD_SCHEMA_VERSION = 1
RSID_IDENTITY_SCHEMA_VERSION = 1

# sv:1 (2.8): the consequence caller's transcript cache and its reference
# windows (MANE v1.5 and Ensembl 116's MT genes). A schema change bumps it.
TRANSCRIPT_SCHEMA_VERSION = 1
