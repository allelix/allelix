# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""SQLite schemas for cached reference databases.

Each annotator owns its own SQLite file (e.g. `clinvar.sqlite`, `pharmgkb.sqlite`).
Every per-annotator schema embeds the shared `database_versions` table so that
`get_database_info(db_path, name)` works uniformly across them.
"""

from __future__ import annotations

_DATABASE_VERSIONS_TABLE = """
CREATE TABLE IF NOT EXISTS database_versions (
    name TEXT PRIMARY KEY,
    source_url TEXT NOT NULL,
    version TEXT,
    downloaded_at TEXT NOT NULL,
    record_count INTEGER NOT NULL,
    remote_signal TEXT,
    local_version_tag TEXT
);
"""

CLINVAR_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS clinvar_variants (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    -- Empty for a variant dbSNP has no rsID for (ADR-0046).
    rsid TEXT NOT NULL,
    chromosome TEXT NOT NULL,
    position INTEGER NOT NULL,
    ref TEXT NOT NULL,
    alt TEXT NOT NULL,
    clinical_significance TEXT,
    condition TEXT,
    gene TEXT,
    -- The submission's own review status (its tier), and ClinVar's
    -- aggregate review status of the variant (variant_summary
    -- ReviewStatus), from which its stars come.
    review_status TEXT,
    aggregate_review_status TEXT,
    allele_id INTEGER,
    -- ClinVar's aggregate classification of the variant (variant_summary
    -- ClinicalSignificance), and how many of the submitters it counts gave
    -- this row's classification, of how many. ``outside_aggregate``: 0 the
    -- submission counts toward the aggregate, 1 or 2 an outranked P/LP
    -- submission kept by ADR-0045 whose tier agrees (1) or conflicts (2).
    aggregate TEXT,
    submitters_same INTEGER,
    submitters_total INTEGER,
    outside_aggregate INTEGER NOT NULL DEFAULT 0,
    -- 1 for a normal-allele record (HGVS ``c.N=``): it names the reference
    -- sequence's allele. Written REF == ALT on a build whose reference is
    -- that allele (CASP12 rs497116 G>G on GRCh37).
    normal_allele INTEGER NOT NULL DEFAULT 0
);

CREATE INDEX IF NOT EXISTS idx_clinvar_rsid ON clinvar_variants(rsid);
CREATE INDEX IF NOT EXISTS idx_clinvar_position
    ON clinvar_variants(chromosome, position);
"""
    + _DATABASE_VERSIONS_TABLE
)

PHARMGKB_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS pharmgkb_annotations (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    rsid TEXT NOT NULL,
    genotype TEXT NOT NULL,
    gene TEXT,
    drugs TEXT,
    phenotype TEXT,
    phenotype_category TEXT,
    annotation_text TEXT,
    level_of_evidence TEXT,
    score REAL,
    pgkb_annotation_id TEXT,
    allele_function TEXT,
    function_class TEXT NOT NULL,
    is_nonfinding INTEGER NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_pharmgkb_rsid ON pharmgkb_annotations(rsid);

-- ADR-0018: per-allele function extracted from ClinPGx's canonical CPIC
-- template sentence ("The {allele} allele of {rsid} is assigned {function}
-- function by CPIC."). Populated at load time by a pre-pass over the
-- annotation rows. Drives is_nonfinding classification for SNV rows where
-- the `Allele Function` column is empty (i.e., every in-scope row).
CREATE TABLE IF NOT EXISTS pharmgkb_allele_function (
    rsid TEXT NOT NULL,
    allele TEXT NOT NULL,
    function_class TEXT NOT NULL,
    source TEXT NOT NULL DEFAULT 'cpic_template',
    PRIMARY KEY (rsid, allele)
);
"""
    + _DATABASE_VERSIONS_TABLE
)

GWAS_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS gwas_associations (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    rsid TEXT NOT NULL,
    risk_allele TEXT,
    trait TEXT NOT NULL,
    p_value REAL,
    pvalue_mlog REAL,
    or_beta REAL,
    or_or_beta_text TEXT,
    ci_text TEXT,
    gene TEXT,
    study_accession TEXT,
    pubmed_id TEXT,
    risk_allele_frequency REAL,
    context TEXT,
    mapped_trait_uri TEXT,
    trait_category TEXT,
    odds_raising_count INTEGER NOT NULL DEFAULT 0
);

CREATE INDEX IF NOT EXISTS idx_gwas_rsid ON gwas_associations(rsid);

CREATE TABLE IF NOT EXISTS gwas_direction_votes (
    rsid TEXT NOT NULL,
    group_kind TEXT NOT NULL,
    group_value TEXT NOT NULL,
    risk_allele TEXT NOT NULL,
    odds_raising_count INTEGER NOT NULL,
    PRIMARY KEY (rsid, group_kind, group_value, risk_allele)
) WITHOUT ROWID;
"""
    + _DATABASE_VERSIONS_TABLE
)

GNOMAD_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS gnomad_frequencies (
    chrom TEXT NOT NULL,
    pos INTEGER NOT NULL,
    ref TEXT NOT NULL,
    alt TEXT NOT NULL,
    rsid TEXT,
    af REAL,
    af_popmax REAL,
    popmax TEXT,
    af_afr REAL,
    af_amr REAL,
    af_asj REAL,
    af_eas REAL,
    af_fin REAL,
    af_nfe REAL,
    af_sas REAL,
    faf95_max REAL,
    PRIMARY KEY (chrom, pos, ref, alt)
);

CREATE INDEX IF NOT EXISTS idx_gnomad_rsid ON gnomad_frequencies(rsid);
CREATE INDEX IF NOT EXISTS idx_gnomad_position
    ON gnomad_frequencies(chrom, pos);
"""
    + _DATABASE_VERSIONS_TABLE
)

# ADR-0074: compact whole-genome gnomAD v4.1 companion cache for GWAS Catalog
# and multi-allelic non-coding SNV sites, keyed on GRCh38 coordinates.
GWAS_GENOME_AF_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS gwas_genome_af (
    chrom TEXT NOT NULL,
    pos INTEGER NOT NULL,
    ref TEXT NOT NULL,
    alt TEXT NOT NULL,
    af REAL,
    af_grpmax REAL,
    max_group_af REAL,
    PRIMARY KEY (chrom, pos, ref, alt)
) WITHOUT ROWID;

CREATE TABLE IF NOT EXISTS site_an (
    chrom TEXT NOT NULL,
    pos INTEGER NOT NULL,
    ref TEXT NOT NULL,
    an INTEGER NOT NULL,
    PRIMARY KEY (chrom, pos, ref)
) WITHOUT ROWID;
"""
    + _DATABASE_VERSIONS_TABLE
)

ALPHAMISSENSE_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS alphamissense_scores (
    chrom TEXT NOT NULL,
    pos INTEGER NOT NULL,
    ref TEXT NOT NULL,
    alt TEXT NOT NULL,
    rsid TEXT,
    uniprot_id TEXT,
    transcript_id TEXT,
    protein_variant TEXT,
    am_pathogenicity REAL NOT NULL,
    am_class TEXT NOT NULL,
    PRIMARY KEY (chrom, pos, ref, alt)
);

CREATE INDEX IF NOT EXISTS idx_am_rsid ON alphamissense_scores(rsid);
"""
    + _DATABASE_VERSIONS_TABLE
)

CADD_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS cadd_scores (
    chrom TEXT NOT NULL,
    pos INTEGER NOT NULL,
    ref TEXT NOT NULL,
    alt TEXT NOT NULL,
    phred REAL NOT NULL,
    PRIMARY KEY (chrom, pos, ref, alt)
);
"""
    + _DATABASE_VERSIONS_TABLE
)

# Release 2.4 (cross-build rsID identity, ADR-0040). One row per allele of an
# rsID that has a single primary-assembly placement on both GRCh37 and GRCh38.
# ``alt37`` / ``alt38`` are the SAME allele written on each build's forward
# strand; either may equal its build's REF where the reference allele changed
# between assemblies. ``palindromic`` = 1 when the allele set is its own
# complement, so the strand relation between builds cannot be decided from
# sequence and translation must abstain.
RSID_IDENTITY_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS rsid_identity (
    rsid TEXT NOT NULL,
    chrom TEXT NOT NULL,
    pos37 INTEGER NOT NULL,
    ref37 TEXT NOT NULL,
    alt37 TEXT NOT NULL,
    pos38 INTEGER NOT NULL,
    ref38 TEXT NOT NULL,
    alt38 TEXT NOT NULL,
    palindromic INTEGER NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_rsid_identity_rsid ON rsid_identity(rsid);
CREATE INDEX IF NOT EXISTS idx_rsid_identity_pos37 ON rsid_identity(chrom, pos37);
CREATE INDEX IF NOT EXISTS idx_rsid_identity_pos38 ON rsid_identity(chrom, pos38);
"""
    + _DATABASE_VERSIONS_TABLE
)

# The consequence caller's transcripts (2.8): MANE v1.5 and Ensembl 116's MT
# genes, one row per transcript, with its exons and the gene spans that tell
# "no main transcript here" from "no gene here". ``sec_positions`` lists the
# protein positions read as selenocysteine, comma-separated.
TRANSCRIPT_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS transcripts (
    id INTEGER PRIMARY KEY,
    transcript TEXT NOT NULL UNIQUE,
    refseq TEXT NOT NULL,
    gene_id TEXT NOT NULL,
    symbol TEXT NOT NULL,
    hgnc_id TEXT NOT NULL,
    chrom TEXT NOT NULL,
    strand INTEGER NOT NULL,
    tx_start INTEGER NOT NULL,
    tx_end INTEGER NOT NULL,
    cds_start INTEGER,
    cds_end INTEGER,
    mane_status TEXT NOT NULL,
    transcript_set TEXT NOT NULL,
    biotype TEXT NOT NULL,
    codon_table INTEGER,
    protein TEXT,
    flags TEXT NOT NULL,
    sec_positions TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_transcripts_locus ON transcripts(chrom, tx_start);

CREATE TABLE IF NOT EXISTS exons (
    transcript_id INTEGER NOT NULL,
    number INTEGER NOT NULL,
    start INTEGER NOT NULL,
    end INTEGER NOT NULL,
    cds_start INTEGER,
    cds_end INTEGER,
    phase INTEGER
);

CREATE INDEX IF NOT EXISTS idx_exons_transcript ON exons(transcript_id, number);

CREATE TABLE IF NOT EXISTS gene_spans (
    chrom TEXT NOT NULL,
    start INTEGER NOT NULL,
    end INTEGER NOT NULL,
    gene_id TEXT NOT NULL,
    biotype TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_gene_spans_locus ON gene_spans(chrom, start);

CREATE TABLE IF NOT EXISTS source_files (
    name TEXT NOT NULL,
    url TEXT NOT NULL,
    sha256 TEXT NOT NULL,
    size INTEGER NOT NULL,
    release TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS build_checks (
    "check" TEXT PRIMARY KEY,
    count INTEGER NOT NULL
);

-- Each MANE transcript the build left out, and why (GRCh37: not carried
-- over whole by lift37, or not MANE's sequence on hg19). No gene effect is
-- reported for it on this build; another kept transcript of its gene (its
-- MANE Select or Plus Clinical) can still give one.
CREATE TABLE IF NOT EXISTS dropped_transcripts (
    transcript TEXT PRIMARY KEY,
    symbol TEXT NOT NULL,
    reason TEXT NOT NULL
);
"""
    + _DATABASE_VERSIONS_TABLE
)

# The reference sequence around each transcript's exons, 2-bit packed (four
# bases a byte, A=0 C=1 G=2 T=3), with the runs of N listed apart as
# ``start:length`` pairs (0-based in the window), comma-separated.
TRANSCRIPT_WINDOWS_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS windows (
    transcript TEXT NOT NULL,
    start INTEGER NOT NULL,
    end INTEGER NOT NULL,
    seq BLOB NOT NULL,
    n_runs TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_windows_transcript ON windows(transcript, start);

CREATE TABLE IF NOT EXISTS source_files (
    name TEXT NOT NULL,
    url TEXT NOT NULL,
    sha256 TEXT NOT NULL,
    size INTEGER NOT NULL,
    release TEXT NOT NULL
);
"""
    + _DATABASE_VERSIONS_TABLE
)
