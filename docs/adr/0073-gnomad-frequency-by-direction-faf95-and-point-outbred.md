# ADR-0073: gnomAD frequency by direction — FAF95 for BA1 commonness, point outbred AF for rarity and plausibility

**Status:** Accepted
**Date:** 2026-12-01
**Supersedes in part:** ADR-0050 (frequency metric for rarity and plausibility checks), ADR-0052 (frequency metric for zero-star P/LP BA1 common-allele demotion)

## Context

Allelix previously used gnomAD's global overall allele frequency (`AF`) for two
opposite clinical directions:

1. **Common-allele (BA1) demotion (ADR-0052):** scoring down zero-star ClinVar
   P/LP submissions when frequency `>= 0.05`. Using global `AF` suffers from
   two opposing defects:
   - *Ancestry dilution:* an allele common in one outbred continental ancestry
     group (e.g. `AF_afr = 0.08`) can have global `AF < 0.05` and escape BA1.
   - *Low-`AN` sampling noise:* a singleton at a low-coverage site (for example
     `AC = 1, AN = 2` -> `AF = 0.50` in gnomAD v4.1 exomes) exceeds `0.05` and
     risks falsely suppressing a rare pathogenic variant.
2. **Rarity and plausibility checks (ADR-0041, ADR-0050):** flagging homozygous
   calls below `homozygous_max_af`, heterozygous calls at or below
   `heterozygous_max_af`, and counting rare autosomal homozygous P/LP calls for
   `multiple_homozygous_plp`. Using global `AF` alone dilutes ancestry-enriched
   variants (flagging real carriers in underrepresented ancestries), whereas
   using gnomAD's filtering allele frequency (`FAF95`) for rarity would fail
   because gnomAD v4.1 omits `fafmax_faf95_max` (`NULL`) and sets per-group
   `faf95 = 0.0` for all singletons (`AC <= 1`, Whiffin et al. 2017).

## Decision

Choose the gnomAD v4.1 frequency metric by the direction of the clinical claim:

1. **Common-allele BA1 demotion uses `faf95_max` (`INFO/fafmax_faf95_max`):**
   - Store gnomAD v4.1's `fafmax_faf95_max` (the 95% Poisson lower confidence
     bound across outbred continental genetic ancestry groups) in
     `gnomad_frequencies.faf95_max` and bump `GNOMAD_SCHEMA_VERSION` from `1`
     to `2`.
   - Store absent or `"."` `fafmax_faf95_max` values (including all singletons)
     as `NULL`, never `0.0`.
   - Zero-star ClinVar P/LP demotion (ADR-0052) compares `faf95_max >= 0.05`.
     A `NULL` value means "not common" and never demotes a finding. Every other
     ADR-0052 guardrail (zero-star only, unambiguous rsID and allele identity,
     1-star-or-better founder/exception variants such as *HFE* C282Y and *HBB*
     HbS untouched) remains unchanged.
2. **Rarity and plausibility checks use point outbred `max(af, af_popmax)`:**
   - `_flag_plausibility` and `_multiple_homozygous_plp` evaluate
     `point_outbred_af(af, af_popmax)` (`max(af, af_popmax)`, using whichever
     is present when only one is populated, and `None` when both are absent).
   - Never use `faf95_max` for rarity or plausibility.
   - Never treat `NO_FREQUENCY` (`None`) as `AF = 0.0` in per-variant
     plausibility classification: missing exome/rsID coverage stays
     `not_assessed` (`no_frequency`).
3. **Display enrichment stays global `af`:**
   - `Annotation.allele_frequency` (and VCF `ALLELIX_GNOMAD`) continues to
     report gnomAD's global `af`. `Annotation.clinvar_allele_af` records the
     `faf95_max` value used for the ADR-0052 check when present.

## Consequences

- Zero-star BA1 demotion catches ancestry-specific common alleles without
  falsely demoting low-`AN` singletons.
- Plausibility and `multiple_homozygous_plp` stop over-flagging
  ancestry-enriched alleles while keeping singletons assessed on their point
  frequencies.
- Existing `sv:1` gnomAD caches are rejected as outdated on upgrade and
  rebuilt cleanly via `allelix db update`.
