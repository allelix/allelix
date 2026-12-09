# ADR-0076: Hemizygous spanning deletions and evidence calibration

**Status:** Accepted
**Date:** 2026-12-07
**Builds on:** ADR-0020 (CPIC API allele function), ADR-0041 (plausibility flag), ADR-0045 (ClinVar aggregate-aware scoring), ADR-0047 (VCF calls dropped silently), ADR-0050 (zygosity codes and haploid calls), ADR-0052 (zero-star P/LP on a common allele), ADR-0073 (gnomAD frequency by direction), ADR-0074 (GWAS whole-genome AF cache)
**Supersedes in part:** ADR-0047 (`ALT/*` spanning-deletion half-call zygosity and display), ADR-0020 (CPIC copy-number / structural projection filter)

## Context

Four independent evidence-calibration gaps affect variant interpretation today:

1. **Spanning-deletion hemizygotes (`ALT/*`, e.g. `1/2` or `2|1` on
   `ALT=G,*`):** ADR-0047 rewrites `*` to `"-"` (`Variant.star_half = True`),
   displaying the call as a generic half-call (`"G/."`, `zygosity_code =
   "half_call"`). That conflates an assay no-call (`./1`) with a known deletion
   on the homologous chromosome (`G/del`), prevents `same_gene_het_groups` from
   pairing `G/del` with the upstream deletion (`same_gene_hets.py:312` filters
   strictly on `HETEROZYGOUS`, `vcf.py:2931` drops `phased`/`PS` when `"-"` is
   present, and `_pipeline.py:1219` gates phasing propagation on
   `origin.is_heterozygous`), double-counts `star_half` in
   `VcfQualityStats.half_calls`, and routes `G/del` to
   `plausibility_reason = "half_call"`.
2. **ClinVar 1-star single-submitter common variants:** ADR-0052 and ADR-0073
   deliberately protect `>= 1-star` P/LP claims from BA1 score-down so founder
   and hypomorphic alleles (*HFE* C282Y, *HBB* HbS, *G6PD* A- `rs1050828`) stay
   visible. However, single-submitter 1-star P/LP submissions with gnomAD
   `faf95_max >= 0.05` currently render without any visual or machine-readable
   common-allele calibration cue.
3. **Imputed rare calls:** Imputed inputs (`is_imputed(input.method)`, covering
   `low-pass-wgs-imputed`, `array-imputed`, and `vcf-imputed`) carry only a
   report-level provenance banner; individual rare calls (where SNP-array and
   low-pass WGS imputation PPV drops sharply) carry no per-finding cue. Naively flagging `AF is None` on exome-only `gnomad.sqlite`
   would falsely label common non-coding variants (*CYP2C19*\*17, *VKORC1*) as
   rare, while gating on `plausibility_reason == "no_frequency"` misses `chrX`,
   `chrY`, and half-calls (where `plausibility.classify()` returns
   `"chromosome"` / `"half_call"` before checking `allele_frequency is None`)
   and risks false positives on `MT` (where `gnomad.sqlite` has zero rows).
4. **CPIC copy-number contamination (`cpic_loader.py`):** Live audit of
   `https://api.cpicpgx.org/v1/` confirmed `24` `CYP2D6` copy-number `allele`
   rows (`*1x2`, `*1x≥3`, `*2x2`, `*17x2`, `*29x2`, etc.) whose `allele.name !=
   allele_definition.name` share the exact same `definitionid` as the
   single-copy base allele. Last-row-wins overwrote `CYP2D6 *1` (`777936`) from
   `Normal function` to `Increased function` — poisoning **135 / 135 (`100%`)
   `CYP2D6` wild-type `(rsid, base)` pairs** — and overwrote `CYP2D6 *17` and
   `*29` from `Decreased function` to `Normal function`. Meanwhile, `NAT2 *1`
   (`47` bases) is genuinely `"Increased function"` (`Rapid` acetylator) in
   CPIC and must stay `"increased"`.

## Decision

### 1. Hemizygous Spanning Deletions (`hemizygous_deletion`)
- **Model, positional allele preservation & display:** Upgrade
  `Variant.star_half` (`1/2`, `1|2`, `2|1` carrying a real ALT beside `*`) to
  an explicit zygosity code:
  - `HEMIZYGOUS_DELETION = "hemizygous_deletion"`
  - Display label: `"Hemizygous (over deletion)"`
  - Genotype display (`display_genotype`, `diploid_label`, `genotype_match`,
    and `extract` in `allelix/cli/utility.py:1412-1425`): `"<ALT>/del"` (e.g.
    `"G/del"`).
  - **Preserve haplotype slot order:** Keep `NO_CALL_MARKER` (`"-"`) in the
    deleted haplotype's exact slot (`allele1 = "G", allele2 = "-"` on `1|2`;
    `allele1 = "-", allele2 = "G"` on `2|1`) rather than forcing `allele2 =
    "-"`, so `G` is never doubled into `"GG"` and `haplotype_index` (`0` for
    `1|2`, `1` for `2|1`) is never inverted.
  - Propagate `star_half` onto `Annotation` (adding it to
    `_INTERNAL_ANNOTATION_FIELDS`) so `Annotation.zygosity_code` returns
    `"hemizygous_deletion"`.
  - **Quality-stat accounting:** Count `star_half` calls in
    `VcfQualityStats.spanning_deletion_calls` and stop double-counting them in
    `VcfQualityStats.half_calls` (which tracks caller-missing `./1` half
    calls).
- **Per-source & downstream semantics:**
  - **ClinVar & GWAS:** Assess the carried ALT (`G`) once with
    `zygosity_code = "hemizygous_deletion"`.
  - **`same_gene_het_groups` & phasing:** Widen eligibility in
    `same_gene_hets.py:312` to `{HETEROZYGOUS, HEMIZYGOUS_DELETION}` so
    `G/del` pairs with the upstream deletion record in the same gene. Update
    **both** `vcf.py:2931` (preserve `phased` and `phase_set` when `star_half`
    is True) and `_mark_haploid` (`_pipeline.py:1219`, widening
    `origin.is_heterozygous` to `origin.is_heterozygous or origin.star_half`)
    so `a.phased`, `a.phase_set`, and exact `a.haplotype_index` (`0` vs `1`)
    propagate cleanly onto `Annotation`.
  - **Plausibility QC:** Evaluate `hemizygous_deletion` under the `copies = 1`
    rule (matching hemizygous allele dosage) rather than skipping as
    `"half_call"`.
  - **ClinPGx & SNPedia:** **Abstain** (evaluating `G/del` as `"AG"` or `"GG"`
    is scientifically invalid). Emit a dedicated `report_warnings` code
    `clinpgx_spanning_deletion_unassessed` whenever an abstained `G/del` locus
    matches either `v.rsid in pharmgkb_annotations` **or** a ClinPGx-curated
    gene symbol via locus/MANE transcript overlap (catching rare or rsID-less
    *CYP2D6* / *DPYD* spanning deletions).
  - **Exporters:**
    - `export plink`: emit `.bim`/`.bed` with missing genotype `0b01`
      (`_BED_MISSING`), taking `.bim` `A1`/`A2` from `record_alleles` /
      `ref_alt_map` or fallback `(v.ref, carried_alt)` when both are
      single-base `ACGT` (multi-base indels skip into `PlinkCounts.indels`),
      and count written missing spanning-deletion sites in
      `PlinkCounts.hemizygous_deletions: int = 0` (appended with default `0`
      for backward compatibility).
    - `--vcf-out`: preserve the raw input `ALT` and `GT` untouched without
      injecting `*` into `Number=A` INFO slots.
- **`0/2` (`REF/*`) disposition:** Keep `0/2` (`REF/*`) as `(NO_CALL,
  REASON_SPANNING_DELETION)` in standard variant streaming; it never emits a
  hom-ref `0/0` call and remains counted in `spanning_deletion_calls` and
  `high_value_no_calls` (`spanning_deletion`).

### 2. ClinVar 1-Star Single-Submitter Common-Allele Badge
- Preserve all `>= 1-star` ClinVar magnitudes intact (reject static ClinGen
  BA1 allowlist down-weighting, which is European-skewed and risks suppressing
  non-EUR founder/hypomorphic variants such as *G6PD* A- `rs1050828`).
- Emit required boolean `single_submitter_common_allele: bool = False` on every
  `annotations[]` entry in JSON `v19` (matching `common_allele_capped`), and
  render an HTML/console badge (*"1-star single submitter · common in gnomAD
  (`FAF95 >= 5%`)"*) strictly when **all** of the following hold:
  1. `a.source == "clinvar"` and `a.significance in PATHOGENIC_SIGNIFICANCES`
     (prefixed `Annotation.significance` constants from
     `allelix/reports/clinvar_text.py`),
  2. `not a.aggregate_capped and not a.common_allele_capped and not a.outside_aggregate`,
  3. normalized `a.aggregate_review_status` equals
     `"criteria provided, single submitter"` (space-separated as stored in
     `clinvar.sqlite`, never per-submission `review_status`), and
  4. `faf95 >= 0.05`, where `faf95` comes from `a.gnomad_faf95` (populated by
     `_enrich(_enrichment_keys(...))`, supporting single-build installs and
     rsID-less GRCh38 VCFs) with `_clinvar_allele_keys` fallback strictly when
     `a.gnomad_faf95 is None`.

### 3. Per-Finding Imputed Rare-Call Cue
- Emit required boolean `imputed_rare_call: bool = False` on every
  `annotations[]` entry in JSON `v19`.
- On imputed inputs (`is_imputed(input.method)` from `allelix/reports/__init__.py`,
  covering `low-pass-wgs-imputed`, `array-imputed`, and `vcf-imputed` so
  MyHeritage ~2x low-pass WGS imputed inputs are included), set
  `imputed_rare_call = True` when the originating call is **not** directly
  genotyped and **any** of the following rarity conditions holds:
  1. `point_outbred_af < 0.01` (`max(af, af_popmax)` per ADR-0073) from
     `gnomad.sqlite`, **or**
  2. `gnomad_ran` is True (honoring ADR-0067 when gnomAD is disabled) and
     `point_outbred_af < 0.01` (`max(af, af_grpmax)` per ADR-0073) from
     `gwas_genome_af.sqlite` (ADR-0074) on the GRCh38 allele key, **or**
  3. `point_outbred_af is None` **and** `gnomad_ran and id(a) in keyed_ids and
     grch38_key[0] != "MT"` (direct structural check — works on `chrX`, `chrY`,
     and half-calls without depending on `plausibility_reason == "no_frequency"`,
     and never false-flags `MT` where gnomAD has zero rows) **and**
     `a.consequence is not None` **and** at least one entry in
     `[a.consequence, *a.consequence.get("other_entries", ())]` satisfies
     `entry.get("mane") in {"select", "plus_clinical"}` with at least one term
     in `entry.get("terms", ())` belonging to the closed set of coding and
     canonical-splice SO terms from `allelix/consequence/terms.py`:
     - `splice_acceptor_variant`, `splice_donor_variant`, `stop_gained`,
       `frameshift_variant`, `stop_lost`, `start_lost`, `inframe_insertion`,
       `inframe_deletion`, `missense_variant`, `protein_altering_variant`,
       `incomplete_terminal_codon_variant`, `start_retained_variant`,
       `stop_retained_variant`, `synonymous_variant`,
       `coding_sequence_variant`.
     - Abstain when `transcripts` is absent (`a.consequence is None`), on
       non-MANE/MT transcripts, on UTR/intronic/non-canonical-splice/modifier
       terms, or on hom-ref `0/0` calls.
- **Direct-typed scaffold exemption:** Parse per-record VCF `INFO` for exact
  flags `TYPED` and `TYPED_ONLY` (Michigan/TOPMed Minimac4 emits `TYPED_ONLY`
  for directly genotyped scaffold probes absent from the imputation panel),
  stored as internal-only `Variant.info_typed: bool` (reconciled across split
  sites). Calls with `info_typed = True` MUST NOT be flagged
  `imputed_rare_call = True`.

### 4. CPIC Copy-Number Exclusion & Single-SNP PGx Limitation Notice
- Update `cpic_loader.py` to fetch `/allele_definition`
  (`id,genesymbol,name,matchesreferencesequence,structuralvariation`) and
  `/allele` (`id,genesymbol,name,definitionid,clinicalfunctionalstatus`), adding
  `"matchesreferencesequence": bool`, `"structuralvariation": bool`, and
  `"name": str` to `_COLUMN_TYPES`.
- **Boolean type-check fix (`cpic_loader.py:167`):** Update `_check_whole_table`
  from `not isinstance(value, kind) or isinstance(value, bool)` to
  `not isinstance(value, kind) or (kind is not bool and isinstance(value,
  bool))` so `bool` columns validate cleanly instead of raising
  `CpicIncompleteError` and silently wiping CPIC data on upgrade.
- Exclude any `allele_definition` with `structuralvariation = true` and any
  `allele` row where `allele.name != allele_definition.name` (filtering all 24
  `CYP2D6` `*Nx2` / `*Nx≥3` copy-number duplications cleanly without fragile
  name regexes).
- As defense in depth, for non-reference definitions
  (`matchesreferencesequence = false`), skip any `allele_location_value` base
  matching the gene's `matchesreferencesequence = true` reference base at that
  location, while preserving legitimate reference-allele statuses such as
  `NAT2 *1` (`Increased function` / rapid acetylator).
- Bump `PHARMGKB_INTERPRETER_VERSION` from `1` to `2` in
  `allelix/databases/_versions.py` so existing `pharmgkb.sqlite` caches rebuild
  cleanly on `allelix db update`.
- Add a concise 2-line research & educational notice to ClinPGx sections
  (HTML, print summary, terminal) stating that single-SNP lookups do not phase
  multi-variant star alleles or detect *CYP2D6* copy-number or hybrid
  structural variants.

## Consequences

- `G/del` spanning deletions preserve exact `1|2` vs `2|1` phasing and are
  represented honestly across JSON, HTML, terminal, `extract`,
  `same_gene_het_groups`, plausibility QC, PLINK, and `--vcf-out` without false
  ClinPGx/SNPedia genotype matches.
- ClinVar 1-star common variants remain fail-open while giving clear
  calibration context; imputed rare calls cover `chrX`/`chrY`, never false-flag
  `MT` or non-coding `NO_FREQUENCY`, and exempt both `INFO/TYPED` and
  `INFO/TYPED_ONLY`.
- `CYP2D6` wild-type CPIC poisoning drops from `135` to `0`, and `CYP2D6 *17`
  and `*29` recover their true `decreased` CPIC status safely on upgrade.
- Partially supersedes ADRs `0020` and `0047` (status headers and `docs/adr/README.md`
  updated per ADR-0072).
