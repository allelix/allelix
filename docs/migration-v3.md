# Migrating from Allelix 2.x to 3.0

Allelix 3.0 unifies the analysis CLI, stabilizes the annotated-VCF and JSON report
contracts, expands gVCF and whole-genome GWAS allele-frequency coverage, and adds
core-dependency Homebrew packaging. All genotype processing remains strictly local,
offline-first, and informational (non-diagnostic).

## 1. CLI Changes (`allelix analyze`)

The standalone `allelix methylation` and `allelix pharmacogenomics` subcommands are
retired in 3.0. All genotype analysis runs through `allelix analyze`, composed with
`--panel` and `--only`.

| Allelix 2.x command | Allelix 3.0 equivalent |
| --- | --- |
| `allelix methylation FILE` | `allelix analyze FILE --panel methylation --only clinvar,clinpgx,snpedia --min-magnitude 3` |
| `allelix methylation --include-gwas FILE` | `allelix analyze FILE --panel methylation --min-magnitude 3` |
| `allelix pharmacogenomics FILE` | `allelix analyze FILE --only clinpgx --min-magnitude 3` |

### Key behavioral details

- **Magnitude floor:** `allelix analyze` keeps its default `--min-magnitude 5.0`. Pass
  `--min-magnitude 3` when you want focused-level findings such as ClinPGx Level 3 rows
  (magnitude `4.0`).
- **`--only <source>` syntax:** Accepts `clinvar`, `clinpgx`, `gwas`, and `snpedia`
  (repeatable or comma-separated, e.g. `--only clinvar,clinpgx`). `pharmgkb` is accepted
  as a compatibility alias and normalized to `clinpgx` in JSON output (`filters.only`).
- **Supporting dependencies stay active:** Omitting a source with `--only` restricts
  emitted findings only. Installed supporting databases remain active for cross-source
  resolution — for example, under `--only clinpgx`, ClinVar continues to provide
  reference-allele resolution (`ReferenceCarriedFallback`), rsID recovery on `ID=.` VCF
  calls, and `CSQ` `CLIN_SIG` annotations on `--vcf-out`, while gVCF interior reference
  blocks continue to assess ClinPGx sites.
- **Transparent disclosures & precedence:** Omitted primary sources are recorded in JSON
  `sources[]` with `state: "skipped"` and `reason: "excluded"` (and in `--vcf-out`
  `##ALLELIX_SkippedSources`). Omitting ClinVar triggers the `clinvar_skipped` report
  warning ("Primary ClinVar findings were excluded from this report (`--only`)...") so a
  partial report never reads as a full clinical lookup, without triggering
  `source_dependency_unavailable` (which remains reserved for sources explicitly disabled
  in `config.toml` or via `--no-*`). When an omitted source is also turned off in
  `config.toml` or excluded under `license.commercial = true`, the stronger `disabled` /
  `license` reason takes precedence over `excluded`.
- **Fail-closed startup & `--diff` scoping:** `analyze --only <source>` stops before
  parsing or writing output if none of the requested `--only` source(s) are ready, even
  when other local caches exist. When `--diff` compares two runs with different or
  disjoint `--only` scopes (including unrestricted `v18` baselines), only common primary
  sources are compared and an explicit scope note is emitted.
- **Read-only `--no-update` & output safety:** `analyze --no-update` no longer creates a
  missing `--data-dir` or default `config.toml` (it stays strictly read-only and exits
  with an error naming the missing directory). Writable cache operations (`db update`,
  `db clean`, and `analyze` without `--no-update`) coordinate via an advisory lock file
  `<data-dir>/.allelix.lock` (falling back to read-only `O_RDONLY` locking when another
  user created `.allelix.lock` in a shared directory). Output-path alias checks now
  validate actual destination paths directly; the retired pre-2.x fixed `.tmp` sibling
  check is removed because writers allocate unique owned temporary files.
- **Strict gVCF reference-block quality gate (ADR-0075, ADR-0078):** gVCF reference blocks
  now fail closed as `low_gq_block` when read depth (`FORMAT/MIN_DP`, falling back to
  `FORMAT/DP`, then bcftools `INFO/MIN_DP` / `INFO/MinDP`) is missing or `<= 0`, or when
  `GQ`/`GQX` is missing or below `--min-gq` (default `20`). As of `3.0.1`,
  `bcftools call -g --keep-unseen-allele` gVCFs (and other gVCFs emitting `ALT=<*>` with
  valid `FORMAT/PL`) derive `effective_gq = min(PL[1:])` automatically at default
  `--min-gq 20`; `--min-gq 0` is still required for plain `bcftools call -g` blocks
  (`ALT=.`, `GT:DP` without `PL`) or any block missing both `GQ`/`GQX` and `PL`.
- **Contradictory flags fail early:** Combining `--only snpedia` with `--exclude-snpedia`
  or requesting a source disabled in `config.toml` / `license.commercial = true` exits
  with a usage error before analysis starts.

## 2. JSON Report Schema (`v18` -> `v19`)

JSON reports advance from `schema_version` `"18"` to `"19"` (packaged at
`allelix/data/report_schema_v19.json` and inspectable via `allelix schema`):

| Field | Type | Meaning |
| --- | --- | --- |
| `sources[].origin` | `"builtin" \| "plugin"` | Provenance of each registered source (`"builtin"` for all built-in sources). |
| `filters.only` | `string[] \| null` | Sorted canonical `--only` source list, or `null` when all active sources emit findings. |
| `annotations[].single_submitter_common_allele` | `boolean` | Informational cue for 1-star single-submitter ClinVar P/LP claims whose gnomAD outbred continental `FAF95 >= 0.05`. |
| `annotations[].imputed_rare_call` | `boolean` | Informational cue for rare alleles (`AF < 0.01`, or unmeasured MANE coding/canonical-splice alleles) on imputed inputs; directly genotyped `INFO/TYPED` / `TYPED_ONLY` scaffold probes are exempt. |
| `annotations[].zygosity` | enum | Adds `"hemizygous_deletion"` for single-copy `ALT/*` spanning-deletion calls (`<ALT>/del`). |
| `input.unplaced_contig_calls` | `integer` | Count of input records on unplaced/decoy contigs. |
| `input.vcf_quality.gvcf_block_target_calls` | `integer` | Ref-actionable SNV targets assessed from passing gVCF reference blocks. |
| `input.vcf_quality.gvcf_block_low_quality_targets` | `integer` | Ref-actionable SNV targets inside gVCF reference blocks withheld due to low `GQ`/`GQX` or missing/low `MIN_DP`/`DP`. |

- **`--diff` compatibility:** `allelix analyze --diff` reads `v1` through `v19` JSON
  baselines directly, so existing `v18` baselines compare cleanly against `v19` runs.
- **3.x stability policy:** Schema changes during the 3.x series are strictly additive
  with monotonic integer `schema_version` bumps; no existing field is removed or
  retyped.

## 3. Annotated VCF Output (`0.8.0` -> `1.0.0`)

- `##ALLELIX_VCF_SchemaVersion` graduates from `0.8.0` (experimental) to `1.0.0`
  (stable SemVer contract, ADR-0036 / ADR-0077).
- The `ALLELIX_GWAS` `##INFO` description is corrected to
  `"GWAS Catalog trait | p_value | source"`.
- Future non-breaking extension fields use the reserved `ALLELIX_EXT_<NAME>` prefix.
- Eligible real ALTs on `ALT/*` records can be assessed as `hemizygous_deletion`
  (`<ALT>/del`); the spanning-deletion `*` slot stays unstamped (`.`) in `Number=A`
  fields, and gVCF reference blocks (`END=`) remain unstamped.

## 4. Database Caches & Upgrade Steps

After upgrading to Allelix 3.0, run one database refresh:

```bash
allelix db update
```

This updates:

- `gnomad.sqlite` (`sv:2`, introduced in `2.9.0`): adds gnomAD outbred continental
  `FAF95` (`fafmax_faf95_max`) columns used by BA1 calibration and single-submitter
  common-allele cues (only rebuilds when upgrading from pre-`2.9.0`).
- `gwas.sqlite` (`cv:8`): per-`(rsid, risk_allele, trait)` rows and runtime direction
  resolution for multi-allelic GWAS fidelity (ADR-0074).
- `gwas_genome_af.sqlite` (`sv:1`, ~14 MB compressed): compact pinned gnomAD v4.1
  whole-genome allele-frequency companion cache (including `site_an` site allele
  number coverage) used for GWAS rare-third-allele pruning and non-coding
  imputed-rarity checks (automatically skipped when gnomAD is disabled).
- `pharmgkb.sqlite` (`iv:2`): excludes CPIC copy-number duplication rows from overriding
  wild-type base calls (ADR-0076).

Pre-`2.x` untagged caches and caches with legacy `|iv:`, `|cv:`, or `|pv:` tags baked
into `remote_signal` are no longer silently migrated; `allelix db update` rebuilds them
cleanly.

## 5. Python Integration Surface (`PublicVariant`)

Downstream Python tools inspecting parsed genotype calls should type against
`allelix.models.PublicVariant` — a read-only `typing.Protocol` exposing the 10 stable
biological fields (`rsid`, `chromosome`, `position`, `allele1`, `allele2`, `build`,
`ref`, `ref_from_input`, `haploid`, `hemizygous_deletion`) and 6 read-only convenience
properties (`is_no_call`, `is_half_call`, `is_heterozygous`, `is_di_call`,
`carried_pair`, `genotype`) without exposing internal VCF or split-site bookkeeping
fields. `Variant` and `Annotation` now use `@dataclass(slots=True)` for lower memory
footprint, so dynamic ad-hoc attribute assignment on instances is not supported.

## 6. Installation via Homebrew

macOS and Linux Homebrew users can install Allelix with core pure-Python dependencies:

```bash
brew install allelix/tap/allelix
```

Optional `pysam` / `htslib` extras (for CADD full tabix mode or indexed VCF extraction)
remain available via pip (`pip install 'allelix[cadd]'` or `pip install 'allelix[vcf-index]'`).
