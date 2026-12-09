# ADR-0075: gVCF SNV reference-block coverage and reference-record identity precedence

**Status:** Accepted
**Date:** 2026-12-07
**Builds on:** ADR-0042 (VCF quality gate), ADR-0055 (explicit VCF panel observations), ADR-0059 (annotated VCF reference calls), ADR-0063 (identity contradiction rejects a call), ADR-0064 (explicit reference calls reach every genotype source)
**Supersedes in part:** ADR-0064 (gVCF reference blocks no longer ignored for SNV targets), ADR-0055 (passing gVCF SNV blocks establish `typed_no_annotation` panel coverage)

## Context

ADR-0064 routes explicit single-position VCF `0/0` and haploid `0` records to
genotype-matching sources (ClinPGx, SNPedia, GWAS Catalog), but leaves gVCF
`<NON_REF>` / `<*>` / `.` `END=` reference blocks unexpanded. On whole-genome
gVCFs from GATK HaplotypeCaller, DeepVariant, and DRAGEN, nearly every
homozygous-reference site lies inside an `END=` block, leaving pharmacogenomic
(`0/0` metabolizer rows), SNPedia, GWAS reference-risk alleles, ClinVar
reference-carried alleles (ADR-0059, e.g. GRCh37 *F5* `rs6025`), and
`--filter-file` panel SNVs unreported or marked `"not in file"`.

Empirical prototyping on `HG00187_gatkhc.g.vcf.gz` (`19,276,671` rows,
`19,232,666` blocks) and local caches surfaced four hard engineering
constraints:

1. **Quality-gate gaps on gVCF reference records:** `_low_confidence()`
   (`vcf.py:3519`) only checks `gq is not None and gq < min_gq` and `DP == 0`.
   On gVCF reference blocks (including 1-bp `<NON_REF>` / `<*>` hom-ref records
   that omit `END=`), missing `GQ=.` currently passes, DeepVariant
   `GT:GQ:MIN_DP:PL` (no `DP`) lets `MIN_DP=0` pass, and DRAGEN `GQX` is
   ignored. However, making missing `GQ`/`DP` fail closed globally would break
   imputed `GT:DS:GP` VCFs on `0/1`/`1/1` variant rows.
2. **Memory and wall-time budgets without display-floor leakage:**
   Materializing per-locus Python dicts/objects across `317,304`
   ref-allele-matching SNVs spiked peak RSS from `128.7 MB` to `353.7 MB`
   (`+175%`). Conversely, storing the **full filter-agnostic ref-actionable SNV
   set (`~317k` sites)** and block hits in compact `dict[str, array('q')]`
   buffers (`~2.5 MB` targets + `< 2 MB` hits) with an O(1) sorted-cursor sweep
   inside the fast path kept peak RSS under `+4%` (`102.5 MB` vs `128.7 MB`
   baseline) and batch annotation of `52,212` passing hits to `4.02s` (`+4.7%`
   of `85.51s` E2E), eliminating any need to couple `_reference_targets()` to
   CLI display floors.
3. **Interior REF bases:** A gVCF block only carries its 1-bp anchor `REF` at
   `POS`; interior bases (`POS < target <= END`) must be sourced from
   `rsid_identity.sqlite` on the effective build.
4. **Reference-record precedence:** Physical non-reference records must always
   override `0/0` blocks even if the non-reference record's written `ID` failed
   ADR-0063 identity validation, and padded explicit `0/0` records carrying a
   foreign written rsID must also trigger ADR-0063 identity rejection.

## Decision

### 1. Strict SNV-Only Block Evidence Boundary
- Passing gVCF `<NON_REF>` / `<*>` hom-ref records (with or without explicit
  `END=`) and `ALT=.` `END=` reference blocks provide homozygous-reference (or
  haploid-reference) evidence **strictly for SNV target sites** (`len(ref) == 1`
  and single-base `ACGT` ALT in `rsid_identity.sqlite`) — never for indels or
  MNVs.
- **Interior `REF` base sourcing:** For `POS < target <= END`, reconstruct the
  reference base strictly from `rsid_identity.sqlite` on the effective build
  (`GRCh37` or `GRCh38`). If `rsid_identity` is unavailable or `build ==
  "GRCh36"`, interior block positions abstain. At `target == POS`, cross-check
  `cols[3][0].upper()` against `rsid_identity` and abstain on mismatch.
- **ClinVar reference-carried SNV loci (`rc_sites`, ADR-0059):** Passing,
  unblocked gVCF SNV blocks also emit reference-carried ClinVar SNV calls
  (`191` GRCh37 / `5` GRCh38 loci), keeping gVCF behavior consistent and
  fail-visible with explicit `0/0` records.

### 2. Fail-Closed Reference-Block Quality Gate (Block-Only)
- Apply a dedicated fail-closed block quality gate **strictly to all
  `<NON_REF>` / `<*>` hom-ref records (with or without explicit `END=`) and
  `ALT=.` records with `END=`** — never to `0/1` / `1/1` variant rows,
  preserving imputed `GT:DS:GP` and `GT`-only VCFs:
  - `effective_gq = min(GQ, GQX)` when both are present and finite, else
    whichever is present. When `min_gq > 0`, missing/`"."` `effective_gq` or
    `effective_gq < min_gq` **fails closed** as `(NO_CALL, "low_gq_block")`.
  - `effective_dp = MIN_DP` when present and non-`"."`, else `DP`. Missing
    both `MIN_DP` and `DP`, or `effective_dp <= 0`, **fails closed** as
    `(NO_CALL, "low_gq_block")`.
  - `FILTER` and sample `FORMAT/FT` honor existing ADR-0042 / ADR-0060 rules
    (`--keep-filtered`).
- This gate governs gVCF block target evidence, high-value `locus_states`, and
  `watch_panel` block observations consistently.

### 3. Physical Variant Override & Reference-Record Identity Precedence
- **Physical override (unconditional):** Any overlapping non-reference record
  — including `FILTER`ed calls, low-GQ calls, indel anchors, spanning
  deletions, or carried/uncertain symbolic `<DEL>`/`<CN0>` `END` spans — blocks
  the reference block at every affected base in `reference_target_blocked`,
  even if the overlapping non-reference record's written `ID` later fails
  ADR-0063 identity validation. Never fabricate a `0/0` call at a physically
  variant or uncertain site.
- **Explicit `0/0` foreign rsIDs (ADR-0063):** Both single-base (`len(ref) ==
  1`) and padded (`len(ref) > 1`) explicit `0/0` records carrying a written
  rsID placed elsewhere on the build are rejected as `identity_locus_conflict`
  with zero fallback rescue from site placement or unnamed siblings.

### 4. Haploid Preservation, `contradictory_calls`, and `watch_panel` Sync
- Preserve haploid block calls (`haploid = ("/" not in gt and "|" not in gt)`,
  e.g. DRAGEN/DeepVariant `0` on male non-PAR X/Y).
- Evaluate block ploidy strictly at **unblocked target SNV loci**, never across
  the whole `[POS, END]` interval, so a block adjacent to a differently-ploid
  record never inflates `contradictory_calls`.
- **`watch_panel` synchronization (`--filter-file`):**
  - Passing, unblocked gVCF blocks covering a requested SNV panel rsID report
    `typed_no_annotation` (`REF/REF`, or `REF` when haploid) rather than
    `"not in file"`.
  - Block-derived panel observations are buffered until EOF and reconciled
    against `reference_target_blocked` so a later overlapping variant or
    deletion record overrides an earlier block.
  - Low-GQ or filtered blocks at SNV panel rsIDs report `no_call`
    (`low_gq_block` / `filtered`); blocks spanning non-SNV (indel/MNV) panel
    rsIDs remain `no_call` (`reference_block_or_symbolic`).

### 5. Filter-Agnostic Lean Streaming Architecture, Fast-Path Parity & `--vcf-out`
- **No display-floor coupling in `_reference_targets()`:** `run_analysis()`
  remains completely display-floor-independent so `result.annotations`,
  `strand_abstentions`, `panel_coverage`, and `--diff` never mutate across
  `--min-magnitude` / `--gwas-min-magnitude` / `--diff` invocations and stay in
  exact parity with explicit-`0/0` VCFs.
- Watch the full filter-agnostic ref-actionable SNV set (`~317k` sites):
  - GWAS: `risk_allele IS NULL OR risk_allele IN (REF, comp(REF))`
  - SNPedia: homozygous `allele1 == allele2 AND allele1 IN (REF, comp(REF))`
  - ClinPGx: `is_nonfinding = 0` homozygous `REF/REF` or haploid `REF` (forward
    or complement)
  - ClinVar: `rc_sites` (`REF == ALT`, SNV, `normal_allele = 0`).
- Store watched gVCF block targets as compact `dict[str, array('q')]` sorted
  position arrays and block hits as compact `dict[str, array('q')]` packed
  `(pos << 4) | (anchor << 1) | haploid` integers; resolve `(rsid, ref)` from
  `rsid_identity.sqlite` in bounded batches at EOF. Never retain a per-locus
  Python dict across all watched sites during streaming.
- Run an O(1) sorted-cursor sweep inside `VcfParser`'s gVCF block fast path
  (supporting both bare `END=<n>` and multi-tag `INFO` containing `END=`, plus
  cached `FORMAT`-key index tuples, without disabling the fast path on
  `has_panel`). Track watched-target block counters strictly on
  **watched-target-intersecting blocks** (`gvcf_block_target_calls` and
  `gvcf_block_low_quality_targets` in `VcfQualityStats` / JSON
  `input.vcf_quality`, see ADR-0077) so the fast path never parses `FORMAT` on
  non-overlapping blocks. Maintain full fast-path vs slow-path differential
  parity tests across emitted calls, panel states, and `VcfQualityStats`.
- **`--vcf-out` invariant:** Findings derived from interior gVCF `END=` blocks
  are **never** stamped onto multi-kilobase `<NON_REF>` block lines in
  `--vcf-out` (matching ADR-0059).

## Consequences

- Unlocks real ClinPGx, SNPedia, GWAS, ClinVar reference-carried, and
  `--filter-file` SNV coverage across GATK, DeepVariant, and DRAGEN gVCFs
  with zero display-floor leakage:
  - The `<= +15%` wall-time and `<= +10%` peak RSS budgets govern gVCF parsing
    and block-sweep overhead on real whole-genome gVCFs (verified on 19.2M-row
    `HG00187` at `+12.27%` wall-time and `+2.61%` peak RSS against the matched
    baseline).
  - High-coverage 30× gVCFs unlocking `150k+` passing reference targets retain
    filter-agnostic `Annotation` objects across `AnalysisResult.annotations`
    proportional to newly unlocked findings; `@dataclass(slots=True)` on
    `Variant` and `Annotation`, compact array indices, and pre-enrichment
    buffer release bound total RSS well below `300 MB` (cutting `-97.4 MB` /
    `-28.1%` on the 500k-block DeepVariant benchmark).
- Synthetic `<NON_REF> END=` test fixtures across 8 existing test files that
  omitted `GQ` or `DP`/`MIN_DP` will be updated to declare explicit quality
  fields (or test the fail-closed rejection explicitly).
- Establishes the reference-block foundation required for pure-Python CPIC
  star-allele calling in `v3.1`.
- Partially supersedes ADRs `0055` and `0064` (status headers and `docs/adr/README.md`
  updated per ADR-0072).
