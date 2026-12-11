# ADR-0078: `FORMAT/PL`-Derived `GQ` Fallback for gVCF Reference Blocks

**Status:** Accepted
**Date:** 2026-12-10

## Context

Under [ADR-0075](0075-gvcf-snv-reference-block-coverage.md), gVCF reference blocks (`<NON_REF>`, `<*>`, or `ALT=.` with `END=`) must pass a fail-closed quality gate requiring both positive depth (`FORMAT/MIN_DP`, falling back to `FORMAT/DP`, then `INFO/MIN_DP` / `INFO/MinDP`) and `effective_gq >= --min-gq` (default `20`) whenever `--min-gq > 0`.

`bcftools mpileup -a DP | bcftools call -g --keep-unseen-allele` gVCFs (and similar pipelines) omit `FORMAT/GQ` and `FORMAT/GQX` on reference blocks unless `-f GQ` is passed, emitting `ALT=<*>` with `FORMAT=GT:PL:DP` (and `INFO/MIN_DP` / `INFO/MinDP`) instead. Under ADR-0075 alone, those blocks failed closed at default `--min-gq 20` unless the user opted into depth-only evaluation via `--min-gq 0`. Accepting depth alone without genotype likelihood separation would be clinically unsafe (1× read depth has ~50% missed-heterozygote risk), whereas `FORMAT/PL` directly encodes the Phred-scaled genotype likelihoods from which VCF `GQ` is defined. (Plain `bcftools call -g` without `--keep-unseen-allele` emits monomorphic `ALT=.` blocks with `GT:DP` and no `PL`, which rightly continue to fail closed at `--min-gq 20`.)

## Decision

Extend the gVCF reference-block quality gate in `_block_low_confidence` and `_block_low_confidence_fast` (`allelix/parsers/vcf.py`, with cached `PL` index in `_block_format_layout`) as follows:

1. **Strict fallback precedence:** When either `GQ` or `GQX` is present (not absent and not `.`), compute `effective_gq` from `GQ`/`GQX` exactly as in ADR-0075. `FORMAT/PL` never overrides an explicit `GQ`/`GQX` value (low or malformed).
2. **Exact VCF `Number=G` derivation:** When both `GQ` and `GQX` are absent or `.` on a homozygous-reference block (`0/0`/`0|0` diploid or `0` haploid) and `--min-gq > 0`, derive `effective_gq` from `FORMAT/PL`:
   - Require `ALT` to list at least one valid allele (non-empty, not `.`; monomorphic `ALT=.` blocks have `G = 1` with no alternative genotype likelihood and therefore fail closed).
   - Require exact `Number=G` cardinality: `A` entries for haploid blocks and `A * (A + 1) // 2` entries for diploid blocks, where `A = 1 + n_alt`.
   - Require every entry to be a non-negative ASCII integer (bounded to 18 digits; rejecting `.`, negatives, decimals, whitespace, or non-ASCII digits).
   - Require `PL[0] == 0`, confirming homozygous-reference is the most likely genotype.
   - Set `effective_gq = min(PL[1:])` — the standard VCF Phred-scaled margin to the next most likely genotype.
3. **Fail-closed on every violation:** Missing, truncated, extra-element, unnormalized (`PL[0] != 0`), all-zero (`0,0,0` → `effective_gq = 0 < min_gq`), or malformed `PL` returns `None` and fails closed as `low_gq_block`. Depth gating (`FORMAT/MIN_DP` → `FORMAT/DP` → `INFO/MinDP`, `> 0`) remains mandatory in all cases.
4. **Fast/slow differential parity:** Both `_block_low_confidence` and `_block_low_confidence_fast` invoke the shared `_pl_derived_gq` helper and are tested across valid, low-confidence, haploid, multi-ALT, monomorphic `ALT=.`, unnormalized, truncated, and malformed inputs.

## Consequences

- `bcftools call -g --keep-unseen-allele` gVCFs (`ALT=<*>`, `GT:PL:DP`, `INFO/MIN_DP` / `INFO/MinDP`) now evaluate reference-block confidence accurately at default `--min-gq 20` without weakening clinical safety or requiring `--min-gq 0`.
- Plain `bcftools call -g` (`ALT=.`, `GT:DP` without `PL`) and other `GQ`-less blocks that lack valid `FORMAT/PL` (or have `PL` margin `< --min-gq`) still fail closed as `low_gq_block`, preserving ADR-0075's fail-visible guarantees.
- No JSON report schema (`v19`), VCF output (`1.0.0`), or SQLite cache schema changes are required.
