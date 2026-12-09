# ADR-0074: GWAS whole-genome allele frequency rescue and multi-ALT keying

**Status:** Accepted
**Date:** 2026-12-07
**Builds on:** ADR-0024 (GWAS magnitude scoring), ADR-0029 (download integrity verification), ADR-0040 (rsID identity table), ADR-0066 (both strand readings together), ADR-0067 (switched-off source is fully off), ADR-0073 (gnomAD frequency by direction)
**Supersedes in part:** ADR-0024 (`(rsid, trait)` build-time deduplication and build-time `direction_conflict` voting), ADR-0066 (exome-only rare third-allele frequency source)

## Context

Under ADR-0066, GWAS Catalog risk alleles are evaluated on both forward and
complement strand readings against the build's reference and every dbSNP
alternative allele in `rsid_identity.sqlite`. When dbSNP `b157` lists an
ultra-rare singleton 3rd or 4th allele (e.g. `{G, A, C, T}` at a biologically
biallelic `G/A` SNP), both strand readings fit and the row abstains as
`both_fit`.

Empirical audit of the `v2.11.1` GWAS Catalog (`344,971` distinct `(rsid,
single-base risk_allele)` pairs on GRCh38) shows:

1. **`123,030` pairs (`35.7%`, across `115,115` sites) abstain as `both_fit`**,
   including iconic loci such as `rs9271366`, `rs10737680`, and *CHRNA3*
   `rs1051730`.
2. **`RareThirdAlleles` (`allelix/annotators/rare_alleles.py`) already rescues
   exome-covered sites** without risky palindromic RAF guessing by pruning
   singleton 3rd/4th ALTs with `max_group_af < 0.001`, **but `83.8%`
   (`96,438 / 115,115`) of `both_fit` GWAS sites are non-coding** and absent
   from `gnomad.sqlite` (exomes only).
3. EBI does not publish a single strand-harmonized lead-SNP TSV (full
   `harmonised/*.h.tsv.gz` summary statistics cover only ~15–20% of cataloged
   studies), and pre-collapsing `gwas.sqlite` onto GRCh38 `(chrom, pos, ref,
   alt)` at build time would break GRCh37 consumer arrays across `1,662+`
   `diff_ref` (`ref37 != ref38`) GWAS loci.
4. Meanwhile, `gwas_loader.py` (`cv:7`) collapses rows at build time on
   `(rsid, trait)` and runs 2-class `AT` vs `CG` majority voting
   (`_direction_winners`) without `rsid_identity`. Across `639,496` `(rsid,
   trait)` pairs in the catalog, `12,334` carry more than one reported risk
   allele (`6,023` spanning both `AT` and `CG` classes at `>= 3`-allele sites).
   Removing build-time 2-class elimination without preserving per-allele
   odds-raising vote counts would collapse a 50-study vs 1-outlier biallelic
   majority into a 1-vs-1 tie inside runtime `_forward_conflicts`, and would
   falsely suppress two distinct odds-raising non-REF ALTs at genuine
   multi-allelic sites (*ABO*, *APOE*, *HLA*).

## Decision

### 1. Compact, Pinned `gwas_genome_af.sqlite` Companion Cache
- Publish a pinned, SHA-256-verified HuggingFace dataset (ADR-0029) built from
  gnomAD v4.1 whole-genome VCFs (`gnomad.genomes.v4.1.sites.chr{chrom}.vcf.bgz`)
  covering the union of all GWAS Catalog GRCh38 SNV loci (`409,477`) and
  additional multi-allelic non-coding `rsid_identity` SNVs across ClinPGx and
  SNPedia (`30,757`) — **`440,234` loci** (`751,389` `(chrom, pos38, ref38,
  alt38)` identity ALT rows).
- Use a compact `WITHOUT ROWID` SQLite schema consisting of:
  1. `gwas_genome_af(chrom, pos, ref, alt, af, af_grpmax, max_group_af)` keyed
     on GRCh38 `(chrom, pos, ref, alt)`, and
  2. `site_an(chrom, pos, ref, an)` keyed on GRCh38 `(chrom, pos, ref)` (~25–35
     MB uncompressed, ~10–14 MB `.sqlite.gz`), stamped with
     `GWAS_GENOME_AF_SCHEMA_VERSION = 1` in `allelix/databases/_versions.py`.
- **Distinct frequency column semantics:**
  - `af`: gnomAD v4.1 genome global allele frequency (`INFO/AF`).
  - `af_grpmax`: gnomAD v4.1 genome outbred continental group maximum
    (`INFO/AF_grpmax`, excluding bottlenecked founder groups), so ADR-0076's
    imputed rare-call check computes exact ADR-0073 `point_outbred_af =
    max(af, af_grpmax)`.
  - `max_group_af`: precomputed maximum across `INFO/AF_grpmax` and all gnomAD
    v4.1 genome genetic ancestry groups (`afr`, `amr`, `ami`, `asj`, `eas`,
    `fin`, `mid`, `nfe`, `sas`), falling back to global `AF` only when every
    group AF is absent, matching `RareThirdAlleles._frequency()`.
- **Ownership, upgrade lifecycle, and ADR-0067 compliance:**
  - `gwas_genome_af.sqlite` is a companion cache owned by `GWASCatalogAnnotator`
    (owned by `db clean`, WAL-converted with `gwas`).
  - `GWASCatalogAnnotator` overrides `is_update_ready()` and
    `setup_write_destinations()` (mirroring `TranscriptAnnotator`): when
    `gwas.sqlite` is already current (including after an offline `prepare_cache`
    rebuild from `gwas_catalog_associations.tsv` or an unchanged EBI
    `remote_signal`), `db update` still detects a missing or outdated
    `gwas_genome_af.sqlite` and downloads only the companion cache.
  - When gnomAD is disabled (`--no-gnomad` or `sources.gnomad = false`),
    `GWASCatalogAnnotator.is_update_ready()` and `setup()` skip downloading
    `gwas_genome_af.sqlite`, and `RareThirdAlleles` MUST NOT query either
    `gnomad.sqlite` or `gwas_genome_af.sqlite` (ADR-0067).
  - If `gwas_genome_af.sqlite` is absent or offline (`--no-update`),
    `GWASCatalogAnnotator` remains ready and `RareThirdAlleles` degrades
    gracefully to exome-only `gnomad.sqlite`.

### 2. Rare Third-Allele Pruning with Chromosome-Aware Site `AN` Guards
- `RareThirdAlleles` queries `gwas_genome_af.sqlite` (falling back to
  `gnomad.sqlite` for exome sites) using GRCh38 `(chrom, pos38, ref38)`
  placements from `rsid_identity.sqlite`, preserving `_grch38_site()`'s strict
  cross-build allele-equality guard on GRCh37 (`(ref37, alt37) == (ref38,
  alt38)`).
- A dbSNP 3rd/4th ALT at a `>= 3`-allele site is pruned for strand resolution
  when:
  1. It is measured in gnomAD v4.1 genomes or exomes with
     `max_group_af < 0.001` (`RARE_ALT_FREQUENCY`), **or**
  2. It is absent from gnomAD v4.1 genomes **and** `site_an` at
     `(chrom, pos38, ref38)` meets the chromosome-aware coverage floor:
     - Autosomes and PAR: `AN >= 50,000`
     - Non-PAR `X`: `AN >= 37,500`
     - `Y`: `AN >= 15,000`
     - `MT` and sites with no `site_an` row: abstain (`NO_FREQUENCY` is never
       treated as `AF = 0`).
- Existing `prune_rare_alleles()` guardrails remain unchanged: never prune REF,
  never prune an allele the call carries, and never prune down to fewer than
  two alleles or to a palindromic `A/T` or `C/G` pair.

### 3. Build-Neutral Per-Allele Storage, Runtime Direction Resolution & Post-Carrier Keying
- Keep `gwas.sqlite` keyed on `rsid` + author-reported `risk_allele` (never
  pre-collapsed onto GRCh38 coordinates) so GRCh37 and GRCh38 resolve strand
  cleanly per build.
- Bump `GWAS_CATEGORIZER_VERSION` from `7` to `8` (consolidated in
  `allelix/databases/_versions.py`).
- **Build-time retention (`gwas_loader.py`, `cv:8`):**
  - Remove build-time 2-class `_direction_winners()` elimination completely.
  - Retain the single most significant (lowest `p_value` / highest
    `pvalue_mlog`) row per `(rsid, risk_allele, trait)` (preserving
    `risk_allele IS NULL` rows).
  - Persist `odds_raising_count` per `(rsid, risk_allele, vote_group)` in
    `gwas.sqlite` (counting all odds-raising `OR > 1` catalog rows matching
    that `(rsid, risk_allele, vote_group)`).
  - Update `gwas_source_skips` / `docs/formats.md`: `gwas_source_skips` records
    build-time `other_snp` and `unattributed` skips (`gwas_direction_conflict`
    is no longer eliminated at build time; directional `OR > 1` abstentions are
    counted at runtime under `strand_abstentions.gwas.forward_conflict`).
- **Runtime direction resolution (`GWASCatalogAnnotator`):**
  - After `rsid_identity` + `RareThirdAlleles` resolve the site's common
    forward alleles on the effective build:
    - On resolved **biallelic** `{REF, ALT}` sites: for each `vote_group`, sum
      `odds_raising_count` by resolved forward allele (combining plus and
      complement studies). Keep only rows matching the strict majority forward
      allele; abstain as `strand_abstentions.gwas.forward_conflict` on ties.
    - On resolved **`>= 3`-allele** sites: do **not** treat distinct non-REF
      ALTs that both carry `OR > 1` as a `forward_conflict`, preserving
      independent risk ALTs at *ABO*, *APOE*, and *HLA*.
- **Post-carrier biallelic dedup and multi-ALT keying:**
  - Run carrier matching against the user's genotype **first**, then deduplicate
    carried rows:
    - **Resolved biallelic `{REF, ALT}` sites:** Group carried opposite-allele
      rows under `(rsid, frozenset({REF, ALT}), trait)` and emit the single
      most significant row **with its original author-reported allele and
      effect text** — never fabricate `1/OR` or `-BETA` (ADR-0003). Performing
      this collapse *after* carrier matching deduplicates `0/1` heterozygotes
      while guaranteeing that `1/1` and `0/0` homozygotes never suffer false
      negatives when an opposite-allele protective study has a smaller p-value.
      Align `_gwas_twin_key()` in `rollup_gwas_duplicates` so opposite-allele
      MTAG twins on biallelic heterozygotes roll up cleanly.
    - **Resolved multi-allelic sites (`>= 2` common non-REF ALTs):** Key
      carried rows on `(rsid, resolved_forward_allele_or_empty, trait)`,
      preserving distinct non-REF ALT rows as well as `REF` risk alleles (such
      as `rs9271366` `G`) and `risk_allele IS NULL` rows.

### 4. Palindromic RAF-vs-AF Rescue Explicitly Excluded
- Default `RAF`-vs-global-`AF` strand guessing on palindromic (`A/T`, `C/G`)
  SNPs (`18,208` pairs) is **not** enabled. Continental major/minor frequency
  inversions across EUR/EAS/AFR make global `0.40–0.60` AF matching unsafe.

## Consequences

- Rescues the majority of `96,438` non-coding `both_fit` GWAS sites (including
  `rs9271366`, `rs10737680`, and `rs1051730`) without introducing palindromic
  strand flips or breaking GRCh37 consumer arrays.
- Eliminates contradictory duplicate rows on biallelic heterozygotes without
  dropping homozygote findings, while preserving genuine multi-allelic biology.
- Existing `cv:7` `gwas.sqlite` caches rebuild cleanly via `allelix db update`
  and fetch the compact ~10–14 MB `gwas_genome_af.sqlite` companion cache when
  gnomAD is enabled; the 7 GB `gnomad.sqlite` and 8 GB `alphamissense.sqlite`
  caches remain untouched.
- Partially supersedes ADRs `0024` and `0066` (status headers and `docs/adr/README.md`
  updated per ADR-0072).
