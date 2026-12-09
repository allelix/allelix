# ADR-0036: Annotated VCF Output Contract

**Status:** Superseded in part by ADR-0077 (`VCF_SCHEMA_VERSION = "1.0.0"` stable contract and reserved `ALLELIX_EXT_<NAME>` prefix)
**Date:** 2026-07-02

## Context

The v2.3.0 headline feature is an annotated VCF
output mode alongside the existing HTML and JSON reports. Bioinformatics
users work in VCF-in / VCF-out pipelines and won't rearchitect around
HTML or a bespoke JSON schema — an annotated VCF is what slots into
their existing tooling and positions Allelix as a lightweight,
deterministic alternative to VEP.

The design forces three architectural commitments the codebase
hasn't made before:

- **A third output format** with its own governance surface (INFO field
  names, provenance line format, attribution format, schema version).
- **A two-pass write** — the existing analyze pipeline is genotype-aware
  (parser only yields ALTs the sample carries; drops ref/ref sites)
  which is correct for DTC reporting but wrong for pipeline-integration
  users who need every input line preserved.
- **A distinct schema-version namespace** from the JSON report. ADR-0033
  governs `SCHEMA_VERSION` in `allelix.reports.json_report`; that
  policy does not extend to the VCF writer's contract. Coupling them
  would force a JSON bump for every VCF-only tweak (and vice versa),
  training reviewers to ignore schema bumps as noise.

## Decision

### Two-pass writer architecture

The pipeline runs pass 1 unchanged: existing parser + annotator chain
produces annotations for the ALTs the sample carries. The pipeline
groups those annotations into a `(chrom, pos, ref, alt) → [Annotation]`
lookup dict (plus an optional `(...) → recovered_rsid` map). The writer
performs pass 2: opens the source VCF, streams line by line, preserves
every header and blank line verbatim, injects the provenance /
attribution / `##INFO` block immediately before `#CHROM`, and stamps
INFO fields onto each data line using the lookup.

Consequences of this shape:

- **Parser is untouched.** DTC report semantics (genotype-aware
  yielding, symbolic-ALT filtering, gVCF handling) are unchanged.
- **Multi-sample VCFs pass through for free.** Sample columns and
  FORMAT fields are byte-for-byte preserved because the writer only
  rewrites columns 3 (ID) and 8 (INFO).
- **Non-carried ALTs are covered.** At a het site (`0/1` on `C→A,T`)
  the ALT the sample doesn't carry still appears in the output VCF
  with its ALT-column slot; annotations for both ALTs are looked up
  independently. The parser dropping non-carried ALTs from DTC
  reports is orthogonal.
- **gVCF reference blocks (`END=…`) pass through unchanged.** Symbolic
  ALTs (`<NON_REF>`, `<DEL>`, `<*>`, `<CNV>`) skip annotation lookup
  and preserve their column slot.
- **Cost model is honest.** Annotation cost is unchanged from analyze;
  the second pass adds a sequential file re-read plus dict lookups —
  I/O bound, not compute bound. No `<Nx current analyze time`
  performance commitment is offered.

### Per-allele `Number=A` semantics

Every Allelix-emitted INFO field is declared `Number=A` in the VCF
header. Multi-allelic rows emit one comma-joined value per ALT in
column order; empty slots render as `.`. This is the VCF-standard
per-allele shape (matches how gnomAD, VEP, and bcftools consume
allele-tagged annotations) and it's the failure mode we can't afford:
if the writer picked `Number=1` (joint) semantics, multi-allelic sites
would silently drop the second ALT's annotation and bcftools would
still validate the file.

### Provenance and attribution header block

Injected immediately before `#CHROM`, structured to be parseable by any
VCF-conformant reader:

```
##ALLELIX_Version=<allelix version string>
##ALLELIX_VCF_SchemaVersion=<VCF_SCHEMA_VERSION constant>
##ALLELIX_License=AGPL-3.0-or-later
##ALLELIX_RunDate=<ISO 8601 UTC timestamp>
##ALLELIX_Build=<GRCh37 | GRCh38>
##ALLELIX_Database=<Name=<annotator name>,Version=<pinned version>>
##ALLELIX_Attribution=<Name=<display name>,License=<SPDX>,URL=<source URL>>
```

`##ALLELIX_Database` is emitted per entry in `annotators_used`.
`##ALLELIX_Attribution` mirrors the `license_attributions` block from
`allelix.reports.html._license_attributions` and
`allelix.reports.json_report._license_attributions` — three output
formats, three matching lists. Extraction into a shared helper waits
for a fourth call site per project convention (Rule of Three plus one).

### rsID recovery: ID column stamp with `ALLELIX_ORIGINAL_ID` provenance

When the pipeline recovers an rsID for a variant that arrived with
`.` in the ID column (via ClinVar or gnomAD position lookup), the writer stamps the recovered rsID into
the output ID column and stashes the pre-recovery value under
`ALLELIX_ORIGINAL_ID` in INFO. `ALLELIX_ORIGINAL_ID` is declared only
when the caller passes a non-empty recovered-rsID map; a file with no
recovery activity has no declaration.

### `VCF_SCHEMA_VERSION`: distinct namespace, experimental 0.x

The VCF output contract's schema version is a semver string starting
at `0.1.0` (`allelix.reports.vcf.VCF_SCHEMA_VERSION`). It is **not**
coupled to the JSON report `SCHEMA_VERSION` (ADR-0033) — a JSON-only
change does not bump the VCF version and vice versa.

**Bump rule.** Any change to the following surfaces bumps
`VCF_SCHEMA_VERSION`:

- Adding, removing, or renaming an Allelix-emitted `##INFO=<>` field
- Changing the pipe-delimited value layout of an existing INFO field
- Changing the `##ALLELIX_*` provenance line format (keys, structure,
  value grammar)
- Changing the `##ALLELIX_Attribution=<>` field grammar
- Changing `ALLELIX_ORIGINAL_ID` semantics or its declaration gate

While the schema is 0.x it is explicitly experimental. Reviewers may
approve INFO-shape churn without ceremony because 0.x conveys that
churn is expected. The 1.0.0 graduation is a follow-up ADR after real
user feedback; it will lock the contract and revoke the 0.x churn
freedom.

### Malformed-row tolerance

Data rows with fewer than 8 columns or a non-integer POS pass through
unchanged rather than raising. The writer never fails a whole file on
one bad row; downstream `bcftools view` will flag the malformed row
if the user cares. This matches how the existing VCF parser handles
partial-line garbage in production files.

## Consequences

- **New governance surface: `VCF_SCHEMA_VERSION` bump discipline.**
  Contributors touching `allelix/reports/vcf.py`'s INFO / provenance /
  attribution shape must bump the constant and note the change in
  the PR body. Cross-referenced from `CONTRIBUTING.md` § Release-content
  discipline.
- **JSON schema (ADR-0033) and VCF schema evolve independently.** No
  fan-out obligation across formats; each contract is versioned on
  its own axis.
- **`_license_attributions` duplication reaches three call sites.**
  `allelix/reports/html.py`, `allelix/reports/json_report.py`,
  `allelix/reports/vcf.py`. Extraction into a shared helper is
  explicitly deferred until a fourth call site materializes (Rule of
  Three plus one — no premature abstraction).
- **Parser and `AnalysisResult` remain untouched.** The pipeline hook
  builds the annotation dict inside the existing
  `_flush()` path without model changes.
- **Multi-sample and gVCF users get correct behavior without extra
  code paths.** Two-pass writer sidesteps the genotype-aware parser
  entirely for the write.
- **`bcftools view` becomes a CI gate.** `bcftools view` validation
  runs in the CI matrix; it adds a tooling dependency but is the
  standard round-trip check.

## Explicit non-goals for v2.3.0

- **BCF binary output** (via `pysam`/`htslib`). Deferred until real
  demand appears; text VCF is what pipelines default to.
- **`.vcf.gz` compressed output.** Same rationale as BCF — deferred.
- **Consequence annotation** (missense_variant, synonymous_variant,
  etc. per SO terms). Real VEP-replacement pitch
  eventually includes this; v2.3.0 ships annotation without
  consequence prediction and pitches on that basis honestly.
- **Full VCF 4.3 §1.6 percent-encoding of INFO values.** The v0.1
  writer substitutes underscore for `;`, `,`, `=`, whitespace — safe
  minimum. Percent-encoding lands when a real user file surfaces text
  that round-trips poorly through underscore substitution.

## Related

- ADR-0033 — JSON schema version bump policy (parallel discipline,
  independent contract)
- ADR-0031 — Centralized license descriptors (the source of truth for
  `##ALLELIX_Attribution` values)
- ADR-0035 — Variant.ref + per-Annotation alt threading (the field
  the writer keys on for per-allele lookup)
- ADR-0043 — Shared rsID resolution: rsID recovery from ClinVar /
  gnomAD positions (the source of the writer's recovered-rsID input)
- Variant consequence annotation: an explicit non-goal for v2.3.0 (see
  above)

*Amended by ADR-0049:* the provenance block gains `##ALLELIX_SkippedSources=`, each registered source that did not run with its reason, or `none` (`VCF_SCHEMA_VERSION` 0.4.0).

*Amended (2.5):* where a source has several rows at one variant, its slot holds the row the report lists first (highest magnitude, then rsID; ties keep the pipeline order), not the last one. The INFO shape is unchanged, so `VCF_SCHEMA_VERSION` stays 0.4.0.

*Amended by ADR-0056:* the direct writer refuses input aliases and streams into
an owned unique same-directory temp, closing successfully before publication.
A prepublication failure preserves prior permitted output or leaves no newly
named output. The CLI continues to refuse any existing VCF destination. The
VCF content contract and schema version are unchanged.

*Amended by ADR-0059:* re-annotation replaces owned INFO and provenance,
including stale tags on blocks. Eligible explicit reference calls use
the existing ClinVar field with a Description explaining REF; the
Number/Type, value grammar and provenance shapes remain unchanged, and
`VCF_SCHEMA_VERSION` goes to 0.5.0 for the change in meaning.

*Amended by ADR-0059 (2.5.2):* the per-source fields stay `Number=A`, one
value per ALT. Three record-level fields are `Number=1`:
`ALLELIX_ORIGINAL_ID` (the ID before rsID recovery), `ALLELIX_FILTER` (the
FILTER of a row kept with `--keep-filtered`) and, new here,
`ALLELIX_CLINVAR_REF`, which holds a ClinVar finding for the allele the
reference itself carries, on a record whose call carries REF. Reference
findings no longer occupy ALT slots. Every field is written only on the record
the analysis read a carrying call from. `VCF_SCHEMA_VERSION` goes to 0.6.0.

## Amendment 2.6.0 (2026-11-01): `##ALLELIX_InputMethod`

An imputed input (`array-imputed`, `low-pass-wgs-imputed`, `vcf-imputed`)
adds `##ALLELIX_InputMethod=<ID=...,Description="...">` to the provenance
block, as the JSON report's `input.method` says; a measured input has no
such line. `VCF_SCHEMA_VERSION` goes to 0.7.0.

## Amendment 2.6.0 (2026-11-02): a record takes only its own call's findings

The lookup stays keyed by `(chrom, pos, ref, alt)`, but a key is not a
record. Pass 1 files each annotation under the key of the record that
produced it, with that record's REF: two records at one position can carry
one ALT on different REFs (`G>A` and `GA>A`), and each keeps its own
finding. Pass 2 stamps a record only with the annotations its own call
produced, matched by `Annotation.record_index` (ADR-0062) against the
writer's count of data records, which numbers them as the parser does.
This applies to every field: the four primary sources, the gnomAD,
AlphaMissense and CADD values taken from those annotations, and
`ALLELIX_CLINVAR_REF` on a call that carries REF. Before, every record whose
call carried the allele took every annotation at the key: a `1/1` duplicate
of a `0/1` record showed the `0/1` genotype's finding. A record rejected for
an identity conflict (ADR-0063) produced none and gets none. Findings at an
explicit reference record keep their own rule (ADR-0059). The field grammar
and `VCF_SCHEMA_VERSION` (0.7.0) do not change.

## Amendment 2.6.0 (2026-11-03): the header, rsID recovery and pass 2 as built

- **`##ALLELIX_Build`.** Since schema 0.3.0 the line is
  `##ALLELIX_Build=<ID=<build>,Source=<build_source>>`: the build decision's
  source (ADR-0044, ADR-0069), or `unknown`.
- **Undeclared contigs.** Before `#CHROM` the writer also adds
  `##contig=<ID=...>` for each contig the data lines use that the header
  does not declare, spelled as in the CHROM column, in order of first use
  (`_missing_contig_ids`).
- **rsID recovery.** A recovered rsID comes from the shared resolver chain
  (ADR-0043): ClinVar's positions, then the rsID identity table's, then
  gnomAD's.
- **Governance.** The `CONTRIBUTING.md` section is "Output-contract schema
  bumps", not "Release-content discipline".
- **Pass 2's inputs.** The parser and `AnalysisResult` are no longer
  untouched. The writer takes its inputs from
  `AnalysisResult.vcf_write_inputs`, and it numbers data records with the
  parser's `is_data_line`, the number `Variant.record_index` and
  `Annotation.record_index` carry (ADR-0062, and the amendment of
  2026-11-02 above). DTC report semantics are unchanged.
