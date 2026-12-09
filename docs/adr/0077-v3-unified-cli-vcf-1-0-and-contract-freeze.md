# ADR-0077: v3 unified CLI, VCF 1.0.0, JSON v19, and contract freeze

**Status:** Accepted
**Date:** 2026-12-07
**Builds on:** ADR-0003 (source-attributed annotations), ADR-0028 (local version tag convention), ADR-0033 (schema version bump policy), ADR-0036 (annotated VCF output contract), ADR-0048 (caches read-only at analyze time), ADR-0049 (sources block and report warnings), ADR-0055 (explicit VCF panel observations), ADR-0067 (switched-off source is fully off)
**Supersedes in part:** ADR-0024 (focused subcommand GWAS defaults), ADR-0028 (version constants split across three modules), ADR-0036 (`VCF_SCHEMA_VERSION = "0.8.0"` experimental status)

## Context

Entering `v3.0.0`, Allelix carries several `v0.x`/`v2.x` interface seams that
create user confusion or would force unnecessary `v4.0.0` churn when `v3.1+`
adds pure-Python star-allele PGx, local custom annotator plugins, and optional
splice predictors:

1. **Fragmented analysis CLI:** `allelix methylation` and
   `allelix pharmacogenomics` (`allelix/cli/focused.py`) duplicate `analyze`
   with hidden per-command floors (`_FOCUSED_MIN_MAG_OPT = 3.0`), omit
   `--min-gq`, `--keep-filtered`, `--panel`, `--filter-file`, and `--vcf-out`,
   and carry 55+ lines of `_PharmacogenomicsCommand` option-refusal boilerplate
   while still running ClinVar and SNPedia across the genome.
2. **Experimental `--vcf-out` contract:** `VCF_SCHEMA_VERSION = "0.8.0"` is
   still labeled experimental, its `GWAS` INFO description mislabels the
   source, and no extension namespace is reserved for future optional sources.
3. **Unseparated `Variant` model & strict JSON schema:** `Variant` mixes 10
   biological fields with 19 internal VCF/split-site bookkeeping attributes,
   and `report_schema_v18.json` enforces `"additionalProperties": false` on
   `input`, `filters`, `annotators[]`, and `annotations[]`, requiring every
   JSON `v19` field name, type, and requiredness to be locked before coding.
4. **Scattered version constants & pre-`2.x` shims:** `_CATEGORIZER_VERSION`
   (`gwas_loader.py`) and `_PARSER_VERSION` (`snpedia_parser.py`) live outside
   `allelix/databases/_versions.py`, no CI guard catches silent loader output
   drift without a version bump, and legacy `|iv:`/`|cv:`/`|pv:` and
   `legacy_temp=True` shims remain from `v0.4.1`/`v1.x`.

## Decision

### 1. Unified `allelix analyze` CLI (`--panel` & `--only`)
- **Remove both `allelix methylation` and `allelix pharmacogenomics`** in
  `v3.0.0`, deleting `allelix/cli/focused.py` and `_FOCUSED_MIN_MAG_OPT`.
- **Built-in gene panels (`--panel <name>`):** Add `methylation` alongside
  `acmg-sf` in `allelix/reports/panels.py` (`allelix/data/methylation.yaml`
  with honest non-diagnostic educational metadata). `--panel` remains strictly
  a gene-symbol filter (`filters.panel`, never rsID-level `panel_coverage`,
  which stays on `--filter-file`).
- **Global defaults everywhere:** Every `--panel` and `--only` invocation uses
  Allelix's standard global defaults (`--min-magnitude 5.0`, standard per-source
  floors, all enabled sources) unless overridden explicitly (`--min-magnitude
  3.0`, etc.).
- **Finding-source filter (`--only <source>`):** Add repeatable/comma-separated
  `--only` on `allelix analyze` accepting `clinvar`, `clinpgx` (plus hidden
  compatibility alias `pharmgkb`), `gwas`, and `snpedia`:
  - `--only` gates **only primary finding emission** (skipping primary
    annotation passes for non-selected finding sources).
  - `--only` **NEVER** marks `clinvar`, `rsid_identity`, `gnomad`,
    `alphamissense`, `cadd`, or `transcripts` as ADR-0067 `switched_off`. Pass
    `clinvar_resolver` independently into `run_analysis()` whenever ClinVar is
    ready and not `switched_off` so `PharmGKBAnnotator` retains
    `ReferenceCarriedFallback(clinvar_ref, identity, gnomad_ref)`, rsID-less
    VCFs retain ClinVar rsID recovery, gVCF blocks retain `rsid_identity`
    interior `REF` bases, and `--vcf-out` retains `RecordCsq` `CLIN_SIG`.
  - **Clinical disclosure invariant (ADR-0049):** Primary finding sources
    omitted by `--only` are recorded in `sources[]` with `state = "skipped",
    reason = "excluded"` (firing `clinvar_skipped` and `--vcf-out`
    `##ALLELIX_SkippedSources` whenever ClinVar findings were not emitted,
    without firing `source_dependency_unavailable`).
  - Contradictory flags (e.g. `--only snpedia --exclude-snpedia`) raise a clear
    `click.UsageError`. `--only` composes cleanly with `--category`
    (intersection), `--panel`, `--filter-file`, `--min-gq`, `--keep-filtered`,
    and `--vcf-out`.
  - Document migration commands (`allelix analyze <file> --panel methylation
    [--min-magnitude 3.0]` and `allelix analyze <file> --only clinpgx
    [--min-magnitude 3.0]`) in the `v2 -> v3` migration guide.

### 2. Branded Printable Summary (`@media print`, Zero Truncation)
- Keep printable PDF output 100% browser-native CSS `@media print` with an
  embedded offline inline SVG Allelix logo & wordmark (zero external network
  fetches, zero headless browser/WeasyPrint dependencies).
- Tune `@page` typography and margins so typical reports fit naturally on 1 US
  Letter / A4 page.
- **Hard fail-visible rule & pagination frame:** Never truncate `>= 2-star`
  ClinVar P/LP rows, `same_gene_het_groups`, `high_value_no_calls`, or
  `high_value_unchecked` safety disclosures to force a 1-page cap. Render
  repeated multi-page non-diagnostic header/footer disclaimers using a semantic
  `<table class="print-page-frame"><thead>...</thead><tfoot>...</tfoot>`
  layout — **never** overlapping `position: fixed` footers — verified on
  multi-page overflow across Chromium, Firefox, and Safari.

### 3. Locked JSON `v19`, VCF `1.0.0`, and `PublicVariant` Contracts
- **JSON report `schema_version = "19"`:** Keep monotonic integer strings per
  ADR-0033 (`"18"` -> `"19"`, never `"3.0"`), ship `report_schema_v19.json`
  (removing `report_schema_v18.json`), and bump `_SUPPORTED_SCHEMA_VERSIONS` in
  `diff.py` to `range(1, 20)` so `--diff` continues reading `v1`–`v18`
  baselines. Document in `docs/formats.md` that additive `v3.x` keys (such as
  future `pgx_diplotypes` or splice scores) bump monotonic `schema_version`
  (`"19"` -> `"20"`) inside `3.x` minors without breaking SemVer.
- **Exact JSON `v19` schema additions (`"additionalProperties": false` enforced on the root object and all `v19`-modified objects: `input`, `input.vcf_quality`, `sources[]`, `filters`, `annotations[]`):**

| Parent Object | Field Name | JSON Schema Type | Required | Semantics |
|---|---|---|---|---|
| `annotations[]` | `single_submitter_common_allele` | `boolean` | Yes (default `false`) | 1-star single-submitter ClinVar P/LP with `FAF95 >= 0.05` (ADR-0076) |
| `annotations[]` | `imputed_rare_call` | `boolean` | Yes (default `false`) | Rare imputed call not carrying `INFO/TYPED` or `INFO/TYPED_ONLY` (ADR-0076) |
| `annotations[]` | `zygosity` | `string` (enum) | Yes | Adds `"hemizygous_deletion"` alongside existing zygosity codes (ADR-0076) |
| `sources[]` | `origin` | `string` | Yes | `"builtin"` for all built-in sources (`"plugin"` reserved for `v3.1`) |
| `filters` | `only` | `array[string] \| null` | Yes | Sorted canonical `--only` source names (`["clinpgx"]`, etc.), or `null` |
| `input` | `unplaced_contig_calls` | `integer` (`>= 0`) | Yes (default `0`) | Calls on unplaced/unknown contigs (`0`, `GL...`, `KI...`, `chrUn_...`); rsID-bearing calls still reach rsID-keyed annotators without a canonical locus |
| `input.vcf_quality` | `gvcf_block_target_calls` | `integer` (`>= 0`) | Yes (when `vcf_quality != null`) | Passing, unblocked watched-target SNV calls from gVCF reference blocks (ADR-0075) |
| `input.vcf_quality` | `gvcf_block_low_quality_targets` | `integer` (`>= 0`) | Yes (when `vcf_quality != null`) | Watched-target SNV intersections rejected by the block-only `GQ`/`GQX`/`MIN_DP`/`DP` gate (never forces `FORMAT` parsing on non-overlapping blocks) |

  *(Note: `Annotation.is_mtag` is not added because `_gwas_mtag_base(a.trait)`
  already reads structured `a.trait` with zero residual `description` parsing.)*
- **`--progress-json` NDJSON:** Remains 100% backward-compatible with `v2.11.0`.
- **Annotated VCF `VCF_SCHEMA_VERSION = "1.0.0"`:** Graduate `--vcf-out` from
  `"0.8.0"` to `"1.0.0"`, correct the `GWAS` INFO header description, reserve
  `ALLELIX_EXT_<NAME>` for future optional/plugin INFO keys, preserve raw
  `ALT`/`GT` on spanning deletions without stamping `*` in `Number=A` slots,
  and keep gVCF `END=` blocks unstamped (ADR-0075).
- **Public `Variant` contract boundary:** Define an explicit read-only
  `PublicVariant` Protocol/view exposing the 10 biological data attributes
  (`rsid`, `chromosome`, `position`, `allele1`, `allele2`, `build`, `ref`,
  `ref_from_input`, `haploid`, `hemizygous_deletion`) plus the 6 read-only
  convenience properties (`is_no_call`, `is_half_call`, `is_heterozygous`,
  `is_di_call`, `carried_pair`, `genotype`) as the stable `v3.1` plugin
  contract while keeping internal VCF/split-site fields off the public API
  without churning parser hot loops.

### 4. Version Consolidation, CI Cache-Fingerprint Guard, Locking & Packaging
- Consolidate all 10 database content/schema version constants into
  `allelix/databases/_versions.py` (`CLINVAR_INTERPRETER_VERSION`,
  `PHARMGKB_INTERPRETER_VERSION`, `GWAS_CATEGORIZER_VERSION`,
  `SNPEDIA_PARSER_VERSION`, `GNOMAD_SCHEMA_VERSION`,
  `GWAS_GENOME_AF_SCHEMA_VERSION`, `ALPHAMISSENSE_SCHEMA_VERSION`,
  `CADD_SCHEMA_VERSION`, `RSID_IDENTITY_SCHEMA_VERSION`,
  `TRANSCRIPT_SCHEMA_VERSION`).
- Add an offline CI cache-output fingerprint guard hashing canonical sorted SQL
  row dumps (excluding timestamps, URLs, `remote_signal`, and autoincrement
  `id`) on fixed synthetic fixtures so any loader behavior change without a
  `_versions.py` bump fails CI immediately.
- Retire pre-`2.x` cache compatibility shims (`v0.4.1` untagged cache
  fallbacks, `|iv:`/`|cv:`/`|pv:` suffixes embedded in `remote_signal`, and
  `legacy_temp=True` output-path handling) and their shim-only tests.
- Harden cache/CLI operations:
  - **Shared-writer / exclusive-clean OS advisory lock** guarding live `db
    update` vs `db clean` crash-staging sweeps: `fcntl.flock` (`LOCK_SH` for
    concurrent writers, `LOCK_EX` for `db clean`) on POSIX, and Win32
    `LockFileEx` via `ctypes` (`0` shared / `LOCKFILE_EXCLUSIVE_LOCK`
    exclusive) on Windows (`msvcrt.locking` is explicitly not used because it
    lacks shared locks for concurrent writers); OS kernel locks release
    automatically on `SIGKILL`.
  - **`analyze --no-update` strictly read-only on missing `--data-dir`** and
    **installed SHA-256 provenance recorded on code-driven caches**.
  - Explicit failure reasons on `db update` network/checksum failures and
    linear-time `--diff` pairing.
- Automate core-dependency Homebrew tap packaging
  (`brew install allelix/tap/allelix`, using a tap-scoped fine-grained token
  triggered after PyPI publish confirms the sdist SHA-256).

## Consequences

- Single, consistent analysis CLI (`allelix analyze`) with zero hidden
  per-command magic floors, preserved ADR-0049 clinical disclosures under
  `--only`, and full gVCF/`--vcf-out`/`--panel` parity.
- Stable, fully specified `VCF 1.0.0`, JSON `v19`, `--progress-json`, and
  `PublicVariant` contracts allow `v3.1` star-allele PGx, custom plugins, and
  optional splice predictors to ship purely additively without `v4.0.0` churn.
- Breaking `v2 -> v3` changes (`allelix methylation` / `allelix
  pharmacogenomics` removal, `analyze --no-update` no longer creating missing
  data dirs, pre-`2.x` cache shim removal) are clean, intentional, and
  documented in the migration guide.
- When a source omitted by `--only` is also disabled in `config.toml` or excluded
  under `license.commercial = true`, the stronger `disabled` / `license` reason takes
  precedence over `excluded`.
- Partially supersedes ADRs `0024`, `0028`, and `0036` (status headers and
  `docs/adr/README.md` updated per ADR-0072).
