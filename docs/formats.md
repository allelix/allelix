# Provider file formats

What each provider delivers, which file Allelix needs, and what Allelix
does with the provider-specific parts of the file. The general format
table is in the [README](../README.md#supported-formats).

## Compressed files and other wrapping

Every format below can be passed gzipped (`.gz`, or a gzipped file under
any name; Allelix checks the content, not the extension). A UTF-8 byte
order mark at the start of the file and blank lines before the first line
are ignored. Family Tree DNA, for example, delivers its raw data as a
`.csv.gz`, which Allelix reads without unpacking it first.

A zip download (23andMe and AncestryDNA deliver one) can be passed as it
is, when it holds one genotype file. The file is read from inside the zip,
never unpacked to disk, and may itself be gzipped. Folders and the hidden
entries macOS adds when it makes a zip (`__MACOSX/…`, `.DS_Store`) are not
counted as files. Allelix stops with a message saying what to do when the
zip:

- holds several files (it names them): unzip it and pass the genotype file;
- is password-protected, or uses a compression method Python cannot read
  (such as Deflate64, which Windows uses for very large zips): unzip it
  first;
- holds a file over 4 GiB once unzipped (for a gzipped file in the zip,
  that is the size of the `.gz` file itself): unzip it, or gzip it instead
  (a gzipped file has no size limit);
- holds another zip file: unzip it until you reach the genotype file;
- is damaged (its directory is missing, a file's checksum fails, or a
  file's data is longer or shorter than its zip entry declares): the same
  "looks truncated or damaged" error as a damaged gzip file.

Windows (CRLF), Linux (LF) and classic Mac OS (CR only) line endings are
all read, in every format, plain, gzipped or zipped.

In every array format a no-call may be `--`, `00` or `NN` (or `-`, `0`,
`N` in a one-letter or two-column file); all are read as no-calls. An rsID
and genotype list is the exception: it takes only `--`, `-`, `00` and `0`
(see [rsID and genotype lists](#rsid-and-genotype-lists)).

A compressed file that was cut short (an interrupted download or copy) or
damaged is not read as if it were complete:

- If the file ends in the middle of its compressed data, or the data is
  corrupt, Allelix stops with an error naming the file ("looks truncated or
  damaged"). Download or copy the file again. This includes a gzip file cut
  within its first bytes, before any line can be read: it gets the same
  error, not "doesn't recognise the format".
- A bgzipped file (the usual `.vcf.gz`) that was cut exactly between two
  of its blocks still reads without error, so Allelix checks for the
  end-of-file block that every complete bgzipped file ends with. If it is
  missing, the records before the cut are used and a warning says the file
  may be truncated. The same check runs on a bgzipped file inside a zip.
- Bytes after the end of the compressed data that are not compressed data
  themselves (for example a web page saved onto the end of the file) are
  ignored with a warning; every complete record is read.

Both warnings are printed once on the console, and an `analyze` report
lists them at the top with its other warnings (JSON `report_warnings`,
codes `input_possibly_truncated` and `input_trailing_bytes`).

A few characters typed before the `#` of a file's first line (for example
`X#AncestryDNA raw data download`, an edited download) are ignored, up to
8 of them, with a warning (`input_stray_characters`). The rest of the line
still has to be the vendor's banner, so this never makes Allelix read a
file it would not otherwise recognise.

Identical duplicate call rows in array and rsID-list inputs (matching
rsID, chromosome, position, and genotype) are collapsed to their first
occurrence during `analyze`, with a warning (`duplicate_calls_collapsed`,
carrying the collapsed count). Rows at the same rsID with differing
genotypes or coordinates are preserved.

## Chromosome names

Allelix reads each chromosome under one name, whatever the file calls it:
`1`-`22`, `X`, `Y` and `MT`. A `chr` prefix in any case is dropped, `M`,
`chrM` and `chrMT` are `MT`, and the numeric codes that PLINK, Illumina
GenomeStudio and AncestryDNA write are read as the chromosomes they stand
for: `23` is `X`, `24` is `Y`, `26` is `MT`, and `25` and `XY` (the
pseudo-autosomal region, given in X coordinates) are `X`. Every source
lookup, the plausibility check, the build check from VCF contig lengths
and the per-chromosome counts of `stats` and `compare` use that name, so a
file that writes `23` gets the same findings as one that writes `X`.

ClinVar lists a variant in a pseudo-autosomal region once on X and once on
Y, under one VariationID. Both placements are kept, each with the variant's
submissions, so a call written on Y coordinates (a male's PAR call, as some
callers write it) is matched as well as one on X.

Outputs keep the file's own spelling: `--vcf-out` copies the CHROM column
and the contig lines as they are, and `export plink` writes 23, 24 and 26
for X, Y and MT and keeps 25 for a call the file names `25` or `XY`. The
ID `export plink` makes for a call without an rsID names the chromosome as
2.6.2 did for that format: a VCF record on `23` or `chr23` gets
`23:3000001:G:A`, and AncestryDNA's 23 to 26, which its reader has always
read as X, Y and MT, get `X:…`, `Y:…` and `MT:…` IDs (a 25 call's `.bim`
row is still coded 25). A VCF contig declared as `25`
or `XY` is part of X, so its length does not take part in the build
check.

`0` (PLINK's and GenomeStudio's code for an unplaced call) and other
contigs (`GL…`, `chrUn_…`, alt and decoy contigs) are not mapped to standard
chromosomes. Lookups drop a `chr` prefix from them as from every name
(`chrUn_x` is looked up as `Un_x`). Coordinate-based lookups run on canonical
chromosomes (`1`–`22`, `X`, `Y`, `MT`) only: calls on unplaced, alt, or decoy
contigs are never matched by contig coordinates, while named calls (rsIDs and
23andMe internal probes) still reach rsID-keyed sources with their contig
coordinates preserved on the emitted annotation and `--vcf-out` record.
An array row at position 0 is unplaced in the same way, on any chromosome:
it is read as the named call, with no warning, and nothing looks it up by
position. A negative array position, any position above 2^63 - 1 and a VCF
POS below 1 are malformed rows, skipped with a warning.
`--vcf-out` keeps their spelling; `export plink` writes them as the reader
gives them, as in 2.6.2: the VCF, deCODEme, FTDNA Illumina and FamFinder
readers drop a `chr` prefix (`chrUn_x` as `Un_x`), and the other readers
keep the name as the file writes it.
Their calls count in the report's input total, are counted separately in
`input.unplaced_contig_calls` (JSON schema 19) with a console and HTML input
note when non-zero, and `stats` and `compare` list them as the reader gives
them.

## Forcing a format

Allelix reads a file only when it recognises its source: each reader checks
the file's header and layout first. A file no reader recognises is
rejected: "Allelix doesn't recognise the format of …". When a rejected file
matches a common non-genotype summary export (such as 23andMe
`computed_data.csv` / `ancestry_composition.csv`, AncestryDNA ethnicity or
matches CSV/JSON exports, or a Promethease HTML/CSV report — plain, gzipped,
or inside a single-file zip), Allelix still refuses the file and adds a
specific hint pointing to the raw genotype download instead. Use the original
file exactly as your testing company provided it, not edited or re-saved
(opened and saved again in a spreadsheet, for example). Zipped or gzipped
is fine.

`--format <name>` reads a file with the reader you name even when that
reader does not recognise it (`analyze`, `stats`, `extract`, `export
plink`; `--format1` and `--format2` for
`compare`, each file checked on its own). The reader names are
`myhappygenes`, `genesforgood`, `23andme`, `ancestrydna`, `livingdna`,
`decodeme`, `myheritage`, `ftdna`, `ftdna_famfinder`, `ftdna_illumina`,
`vcf` and `rsid-genotype` (an rsID and genotype list, read only by
`analyze`). This is an expert override, at your own risk. Allelix cannot check what it would normally check:

- **layout:** the reader takes the columns where its format puts them, so
  a file laid out differently is misread;
- **strand:** the calls are taken to be on the strand that format uses; a
  file on the other strand gives wrong ClinVar results, at A/T and C/G
  sites and elsewhere;
- **build label:** the build line the reader looks for may be missing or
  mean something else, so the format's default build can apply. Known-SNP
  positions still check the build, as for any file.

A forced file that its reader does not recognise gets a warning before
anything else in the terminal, and on every report the run writes: the
terminal summary, the top of the HTML report, and JSON `report_warnings`
(code `forced_format`). When the named reader does recognise the file,
`--format` only chooses between readers, and there is no warning.

Zip checks still apply under `--format`: a zip with several files, a
password-protected zip and a damaged zip stop as they do without it.

## Reference calls in VCFs

An explicit homozygous-reference call (`0/0`, `0|0`, or a haploid `0`;
ALT a base or `.`) that passes the quality gate is read by ClinPGx,
SNPedia and the GWAS Catalog as the same call from a chip file would be:
a GWAS association whose effect allele is the reference base, or a ClinPGx
or SNPedia row for that genotype. This applies at the placements of their
rsIDs, which come from the rsID identity table. A record is evidence only
for the variant it describes: a single-base change from any record with
that REF base at the position, an insertion, deletion or MNV only from a
record whose trimmed REF/ALT is the target's (no left-alignment), called
as its full REF, homozygous (one copy when the record is haploid). A record naming an rsID stands for that rsID
where the table places it; an unnamed record stands for every rsID placed
at its position that it is evidence for; a single-base record
naming an rsID stands for it at its own position even without the
identity table, and a placement elsewhere is counted as an identity
conflict. Where another record changes the position (a carried or unknown
ALT, as in a split multi-allelic site; a record the quality gate rejects;
a carried insertion at its anchor base; shared padding is no change), no
reference call is made. The `contradictory_calls` ploidy warning counts
records: every non-reference record, and an explicit reference record
only at a target site of an enabled source (a watched placement, a
single-base record naming a source rsID, or a ClinVar reference-carried
site), at the trimmed site of a padded single-base record and the written
position of any other. A reference record elsewhere is not counted. Positions
the file does not mention are never read as reference (ADR-0064); for gVCF
reference blocks (`<NON_REF>` / `<*>` or `ALT=.` with `END`), SNV target sites
inside the block span are evaluated under ADR-0075 as described below.

A homozygous-reference call (`0/0`, or a haploid `0`) is assessed where
the reference genome itself carries a ClinVar variant allele, such as
Factor V Leiden on GRCh37. Its input REF must agree with the known base
at that position; a disagreement is counted in
`input.vcf_quality.clinvar_ref_mismatches` and described on the console
and in the HTML input-quality notes. Reference sources are checked first:
single-base A/C/G/T REF evidence from the same identity-table build,
chromosome and position is used regardless of its rsID. If those rows
conflict with one another or with ClinVar's reference base, the call is
not reconstructed and `input.vcf_quality.reference_source_conflicts`
counts it. The note describes source ambiguity rather than blaming the
input REF. Duplicate alias rows do not multiply that count. Missing,
noncanonical, multi-base, or differently placed evidence does not create
a conflict. These rejection checks do not assign rsIDs or infer an array
probe's strand. Haploid calls keep one allele and
are shown as Hemizygous. Reconstructed calls follow the same mitochondrial
coordinate exclusions as other VCF calls.

When determining whether a homozygous-reference call may be suppressed as a
non-finding for ClinPGx or SNPedia, Allelix checks all co-located single-base
ClinVar rows at the variant's locus (both on the input build and across
builds, including both strand orientations when strand is unresolved). If
co-located ClinVar evidence contradicts the candidate reference allele (for
example, when a reference-carried or multi-allelic ClinVar entry disagrees
with treating the reference base as normal), Allelix abstains from
suppressing the call and keeps it visible.

Matching reference observations must also agree about ploidy. If usable
observations disagree between haploid and diploid, the site is left
unassessed in either row order. JSON schema 10 adds the count of
rejected matching observations in `input.vcf_quality.reference_ploidy_conflicts`,
with a note on the console and in HTML. REF-mismatching observations are
counted separately and do not establish ploidy. Reference-source conflicts
take precedence; alias rows never multiply observation counts. Repeated
and overlapping records retain only bounded base/ploidy counts per watched
position, including a separate state for unusable explicit REF bases.
With `--vcf-out`, the explicit reference records at watched positions are
also remembered, one entry each, so the annotated VCF can stamp them.

A reference block has ALT `<NON_REF>` or `<*>` (with or without `END`), or
`ALT=.` with a valid `END` position, and a homozygous-reference genotype
(`0/0` or haploid `0`). Under ADR-0075, Allelix expands gVCF reference blocks
at known SNV target loci inside `[POS, END]` without reading a reference FASTA:

- **Block quality gate (fail-closed):** the block must pass `FILTER` and sample
  `FT` (unless `--keep-filtered`), satisfy `effective_gq >= --min-gq` when
  `--min-gq > 0` (the default `20`) — using `min(GQ, GQX)` when either `GQ` or
  `GQX` is present, and otherwise deriving `min(PL[1:])` from `FORMAT/PL` under
  ADR-0078 (requiring non-monomorphic `ALT`, exact VCF `Number=G` cardinality,
  non-negative integers, and `PL[0] == 0`; any absent, unnormalized, truncated,
  or malformed `PL` fails closed) — and have positive read depth
  (`FORMAT/MIN_DP > 0` when present, falling back to `FORMAT/DP > 0`, then
  bcftools `INFO/MIN_DP > 0` / `INFO/MinDP > 0`). Blocks that fail the quality gate do not supply
  reference calls and count their per-block rejected target intersections during
  streaming in `input.vcf_quality.gvcf_block_low_quality_targets` (so if a
  low-GQ block and a passing record or block overlap the same locus, the low-GQ
  block still increments `gvcf_block_low_quality_targets` while the passing call
  or block determines the locus state).
- **Interior REF validation:** at `POS`, the record's own `REF` base is checked;
  at interior positions (`POS < target <= END`), the reference base comes from
  the `rsid_identity` cache for the active build, abstaining on any rsID whose
  build placement mixes SNV and indel alleles or has conflicting REF evidence.
- **Scope and accounting:** passing blocks assess all reference-actionable SNV
  targets across ClinPGx, SNPedia, the GWAS Catalog, and ClinVar
  reference-carried SNV loci (all counted in
  `input.vcf_quality.gvcf_block_target_calls`), record explicit reference
  coverage for watched panel SNVs (`watch_panel`), and keep indel targets
  unassessed (indels cannot be inferred from a block anchor base). Because a
  reference block spans many positions, `--vcf-out` never stamps any
  block-derived annotation (`ALLELIX_CLINPGX`, `ALLELIX_GWAS`, `ALLELIX_SNPEDIA`,
  or `ALLELIX_CLINVAR_REF`) onto an `END=` block row (including malformed `END`
  tokens).

Structural-variant alleles such as `<DEL>`, `<DUP>` and breakends never provide
reference coverage over their `END` span. Their unassessed-record counts are
still reported.
A symbolic deletion (`<DEL>`, `<DEL:...>`) does say something about its
span when the selected sample's genotype carries it: the bases after POS
through `END` are removed on that haplotype. When the genotype may carry
it, because an allele is unknown (`./.`, `0/.`) or the quality gate
rejects the call (FILTER or FT unless `--keep-filtered`, GQ below
`--min-gq`, DP 0), those bases may be removed. Either way a `0/0` call at
a position inside that span, ClinVar's reference-carried calls included,
is not read as a reference call, as for a literal deletion whose REF
spans it. A deletion the genotype confidently does not carry (a passing
call of REF, or of another ALT of the record, symbolic or `*` included),
another sample's deletion, other symbolic ALTs and a missing or earlier
`END` change nothing.

A VCF containing only reference calls is analysed and says
"This file has no non-reference calls." So is a VCF whose only calls
are split-site records left uncalled and counted as `split_site_calls`.
A VCF with no genotype records still stops. `allelix stats` displays genotype-record, reference-call and
non-reference-call counts, before filtering. JSON schema 10 adds the same
counts as `genotype_records`, `hom_ref_calls` and `non_reference_calls`
under `input.vcf_quality`. Reference blocks count as records, not as one
record for every base they span. Non-reference counts include symbolic
ALT genotypes; they do not imply those structural calls were assessed.
Schema 10 also adds a nullable `reason` to panel coverage entries.
Reports in schemas 1–19 can be used as `--diff` baselines; versions 20
and later are rejected. `--diff` identifies a finding by its source, variant
(rsID, or locus without one), condition, allele and site (the chromosome
and position the report gives it), whatever the order of either report.
Since 2.7.0, one rsID at two sites is two findings: two sites that swap
classifications are two changed findings, and a finding whose position
changed is removed and new, not changed. When an rsID appears at two or
more sites across the compared reports (including unchanged sites), diff
tables and HTML changed-finding summaries label each row with its
published `chrom:pos` site so the changed site is unambiguous. Its
classification, magnitude, genotype and the text
generated from them are compared, not used to identify it: a ClinVar
reclassification or a reworded SNPedia, ClinPGx or GWAS text is one changed
finding, not a removed and a new one. An entry from an older report without
an allele, or without a position, is matched without it, by a finding that
has no exact counterpart in the baseline. A baseline from the other genome
build (its `input.build` GRCh37 where the run is GRCh38, or the reverse)
has other positions for the same variants, so its findings are matched
without the site, and the run says once that the builds differ. An
rsID-less ClinVar finding that carries a stable build-independent ClinVar
allele ID (`clinvar:allele/<id>` in `references`) pairs across builds by
that allele ID rather than its build-specific locus; findings without an
rsID or stable allele ID are never paired heuristically by gene, condition,
or REF/ALT text and can still show as removed and new across builds. A baseline
whose build is missing or unknown is matched by site as before.

A baseline finding is removed only when the current run has no finding with
its identity at all, before the display floors. A finding still there but
now scored below `--min-magnitude` (a Pathogenic 9.0 now capped to 4.0, say)
is changed, shown with its old and new magnitude, and marked below the
display floor; it stays out of the annotation list. New findings are the
ones the report shows. Schema 11 adds `below_display_floor` to each changed
entry in the JSON `diff` block, which also carries `previous_genotype_match`
(null when the baseline entry had none); the terminal shows `AG -> AA` when
it differs. A SNPedia finding on a sequence allele from a report before
2.6.0 shows as changed here once (`GACGAC -> GAC/GAC`): its genotype now
keeps a slash between the alleles, as every source writes it. When the baseline was made from a different input file, the run
says so with a warning.

## One site written over several records

A two-ALT call can be written as one record (`G` `A,T` `1/2`) or split
over two (`G` `A` `1/0` and `G` `T` `0/1`, as `bcftools norm -m-` writes
it). `analyze` reads the records
at one position together, as one person's genotype: single-base records,
and since 2.8 insertions, deletions and padded records too. Records split
from one merged record write the REF their own ALT needs, so their ALTs
are compared in the frame of the longest REF, as the merged record writes
them: `G` `GA` and `GA` `GAT` are the merged `GA` `GAA,GAT`, and the pair
gives the call `GAA/GAT`.

- Records that all name one ALT (one record, repeats, or calls of one
  allele that disagree, such as `0/1` and `1/1`, which `contradictory_calls`
  counts when their ploidy differs) give their calls as before, and so do
  records whose REFs share no frame (neither REF a prefix of the other).
- An exact complementary pair gives the call the merged record gives
  (`A/T`), for every source: two records of one frame and one different
  ALT each, both called, the two ALTs on different haplotypes. That is
  `1/0` and `0/1`, or `1/.` and `./1` (as `vt decompose` writes `1/2`),
  unphased, or the same phased in one phase set: the same `PS`, or no
  `PS` on either (a phased call without `PS` is in the file's one
  default phase set). No ID keeps two such records from being the pair:
  a missing ID, a positional or other ID such as the 1000 Genomes
  `22:11924846:G:C`, or two different rsIDs (2.8). Each ALT is then named
  on its own: each record keeps the rsID it names, and a record naming
  none has its ALT looked up alone by position, in its trimmed form
  (`GAC` `GC` is looked up as `GA` `G`), and then as its own record
  writes it. A merged `1/2` record of two ALTs is named the same way, one
  ALT at a time, whatever uncalled `<NON_REF>` or `*` ALTs it also lists
  (every multi-allelic call of a GATK gVCF): only the two called ALTs,
  written in bases, take part.
  - An ID column listing rsIDs where the list cannot say which ALT each
    names (`rs1;rs2`, or `rs1;.`) names no ALT of a record of several real
    ALTs on its own: each ALT is looked up by position, so each listed rsID
    names the ALT it belongs to, whatever the order, and several listed
    rsIDs placed on one ALT name it by the first of them. A listed rsID that
    binds to no ALT of its record is counted in the `listed_rsid_unbound`
    report warning and is never guessed onto an ALT. A record of one real
    ALT (read on its own, or one record of a split site) is named by its
    first listed rsID that the identity table does not place elsewhere on
    the build (or there is no identity table) and, on a split site, that no
    other ALT's identity placement or ClinVar own row carries, even where a
    later listed rsID is placed on its ALT. Where the first listed rsID is
    placed elsewhere, the next one names the record; 2.7.1 read the record
    under the first and withheld the call as the identity conflict. That
    listed name is still counted as unbound unless the identity table places
    it on the record's ALT, or ClinVar's own exact row or gnomAD's exact row
    for that ALT carries the same unrejected rsID. A
    multi-ALT record whose listed rsIDs nothing places is left unnamed:
    nothing says which rsID belongs to which ALT.
    Each called input record left with no rsID is counted once in
    `listed_rsid_unnamed`, unbound occurrences are counted per input
    record. In `--vcf-out` a name that is one of a record's own listed rsIDs
    is never written over its list: the record keeps the list as written. A
    no-call record keeps the list's first rsID, as before. One rsID among other IDs on a single-ALT
    record (`COSV1;rs1`) still names it. A symbolic ALT (`<NON_REF>`,
    `<*>`) or `*` is not an ALT in these rules: a gVCF's `A,<NON_REF>` is
    named as the single-ALT record `A`, at every genotype.
  - Exactly one rsID: the full call takes it, even where the other ALT
    belongs to no known rsID, for every source. None: the call has no
    rsID, and only the sources that read by position read it.
  - Two different rsIDs (written, found by position, or one of each):
    the call stays the person's genotype (`A/T`). ClinVar reads it once
    and names each ALT's rows by that ALT's own name (below); the GWAS Catalog
    reads it under each rsID, so each risk allele is counted against the
    whole genotype; ClinPGx and SNPedia, which need one rsID to explain
    the genotype, do not read it. It is one call in
    `input.total_variants` and is not counted in `split_site_calls` or
    `split_site_half_calls`. `extract` shows the genotype under each
    rsID.

  In `--vcf-out` each allele's findings are stamped on that allele's own
  record. A recovered rsID is written only into the ID column of the record
  whose ALT it names: at a pair where one rsID names one ALT, the other
  record keeps its own ID (`.`, a positional ID or another label), and each
  record of a two-rsID pair carries its own ALT's rsID. The call's rsID is
  written into the ID column of a record with exactly one called real ALT,
  its other ALTs uncalled, symbolic (`<NON_REF>`, `<*>`) or `*`, as a gVCF
  writes a variant (`T,<NON_REF>`), as 2.7.1 did. A record calling several
  real ALTs keeps its ID as written, its per-ALT names in CSQ's
  `Existing_variation` and in `ALLELIX_CLINVAR`. Where the ID column is
  rewritten, and only there, the record gets `ALLELIX_ORIGINAL_ID` (the ID
  as written, informational) and `ALLELIX_SOURCE_ID`; a record whose ID
  already is its rsID gets neither. Read back, the annotated file names its
  ALTs again by position, with the same caches, and from the IDs
  `ALLELIX_SOURCE_ID` holds.
- **`ALLELIX_SOURCE_ID`** (v1) holds the record's ID column exactly as its
  input wrote it, percent-encoded: `%`, `;`, `=`, `,`, space and every
  non-ASCII character (as UTF-8 bytes); `.` stays `.`. The header declares
  it with its version (`Allelix source ID v1:`). On a later pass the decoded
  text is the record's written and listed IDs, on every consumer, and the
  names are found again from the current sources, so the rewritten ID
  column is not read as a written name: that pass writes the ID column from
  its own result, the current name, else the decoded text, where its own
  naming of the record finds no name (a rejected name or a conflict
  included). A record of unknown current naming, one the pass does not name,
  such as a record it now filters, keeps the ID column the earlier pass
  wrote. `listed_rsid_unbound` and
  `listed_rsid_unnamed` count what the first pass counted. Where it writes
  the decoded text back over another ID column, that column is rewritten
  too: the record gets `ALLELIX_ORIGINAL_ID`, the ID column it replaces
  (the earlier pass's name), and its `ALLELIX_SOURCE_ID` stays as it was. A value that
  does not decode, or a header that declares the key otherwise, is not
  read: the ID column is read instead and the record is counted in
  `source_id_unreadable`. `ALLELIX_ORIGINAL_ID` writes `;`, `,`, `=` and
  whitespace as `_`, so two different ID columns can give one value; it is
  never read.
- **One name per ALT.** A record that carries one real ALT, read on its own
  or one record of a split site, is named in 2.7.1's order: by the rsID its
  record writes that the identity check does not reject (beside other
  records, also one that no other ALT's identity placement or ClinVar own
  rsID carries); else by its first listed rsID that the check does not
  reject and, beside other records, that no other ALT's identity placement
  or ClinVar own rsID carries; else by ClinVar's own rsID for the ALT where
  exactly one is on it (two leave the call to the next source, as 2.7.1 left
  it); else by the identity table's placement where it places exactly one;
  else by gnomAD's row (below); else by none. The rejection
  check still reads every record at the position. The ALT has that one name
  everywhere: the ID column, CSQ's `Existing_variation`, the GWAS Catalog,
  `extract` and `export plink`. The single exception is the ClinVar finding,
  in the report and in `ALLELIX_CLINVAR`, labelled by 2.7.1's row rule:
  under the row's own rsID where the ALT's name is among ClinVar's rsIDs at
  the locus, else under the ALT's name. Two ALTs at one site can carry the
  same rsID when that rsID covers both; for example, one record writes it
  and gnomAD's exact row names the other.
  The ALTs of a multi-ALT record, called or not, are named by the chain:
  by ClinVar's own rsID for the ALT where a row has one; else by the rsID the identity table
  places on it; else, only where the table places none on it, by gnomAD's
  row for its exact REF and ALT, which names that ALT and no other; else by
  the one rsID its own record writes (not a list), unless the identity table
  or a ClinVar row's own rsID gives that name to a different ALT; else by
  none. gnomAD's rows bind no written name away from an ALT: a row for one
  ALT is no evidence that its rsID excludes another, as one dbSNP rsID often
  covers every allele at a site. A gnomAD row whose value joins several
  rsIDs (`rs1;rs2`, left by dbSNP merges) gives each of them, and one names
  the ALT: an rsID the identity table places elsewhere is dropped, then the
  record's written rsID among the rest, else its first listed one, else the
  lowest-numbered; the joined text is never a name. An identity row names an indel ALT of a
  multi-ALT record only when it is written as the record writes the ALT
  (ADR-0061); a row spelling the same change another way names nothing
  there. A record of one real ALT is looked up in its trimmed form, as 2.7.1
  looked it up: `GAT>GT` is named by a row for `GA>G`. Each ClinVar row there is named by its own
  rsID, else by its ALT's name, and never by an rsID that belongs to another
  ALT. The report, `ALLELIX_CLINVAR` and CSQ give each ALT that one name,
  keyed by the ALT as its record writes it.
- **Several rsIDs placed on one ALT** are resolved in one order, whatever
  order the identity table holds them in: the record's own written rsID
  where it is one of them, else the first of the record's listed rsIDs that
  is, else, on an ALT of a multi-ALT record, the lowest-numbered. An ALT
  whose record carries one real ALT, with no usable written or listed rsID,
  takes a placement only where there is exactly one: two leave it unnamed,
  as 2.7.1 left it. The report, `ALLELIX_CLINVAR`, CSQ, the GWAS Catalog and
  the ID column all give that name.
- **A rejected name names nothing.** A name the record writes or lists that
  the identity check rejects names no ALT anywhere: no finding, no
  `ALLELIX_CLINVAR` field and no CSQ `Existing_variation`, and it is never
  written into an ID column as a recovered name. The record's written or
  listed rsIDs name the call by the first that the identity check does not
  reject; where none is left and one of them is placed only at other loci, the
  call is the whole-call conflict, as in 2.7.1, even where the identity table
  places another rsID on its ALT. ClinVar's own rsID that the identity table
  places at another locus names nothing, judged by that placement whichever
  source carried it first: the call it is on is the whole-call conflict, as in
  2.7.1, at any site; in a record of several ALTs only that ALT is the
  conflict, as in the record's split form, unless the first written or listed
  rsID the identity check does not reject names the call. Where ClinVar's own
  rsID is itself one of the record's rejected written or listed rsIDs, the
  call is the conflict all the same, and the identity table's placement of
  another rsID on the ALT does not save it. A name recovered by position
  (gnomAD's exact row) that the table places at another locus names nothing
  either, and makes the call the whole-call conflict only where no other name
  names it: a written or listed rsID the check does not reject, the table's
  placement on the ALT, or ClinVar's own rsID it does not reject. The same
  rule reads a recovered row that joins several rsIDs (gnomAD's `rs1;rs2`):
  its first rsID not rejected names the call, the dropped one counted once in
  `position_found_rsid_dropped`, and only where none survives is the call the
  whole-call conflict. A whole-call conflict is counted once in
  `identity_locus_conflict`, names nothing on any surface, CSQ included, and
  counts no dropped or listed name. At a split site the conflict belongs to
  its record: in an exact pair the other record keeps its own call and
  findings, and the site is still a two-name site, so ClinPGx and SNPedia do
  not read it. A merged record of several ALTs is decided per ALT, as its
  split form: an ALT whose name fails is the conflict on its own, counted once
  in `identity_locus_conflict`, and the record's other ALT keeps its name and
  findings; the call is still a two-name call, so ClinPGx and SNPedia do not
  read it. A written or listed rsID that names another ALT the call carries
  names that ALT only: it is no rejection of the call, and it never saves a
  different ALT whose own name fails, which is then the conflict, as in the
  bcftools and vt split forms, which copy the ID column to each record. The
  record's identity decision is its split form's: each ALT judged as its own
  one-ALT record with the same ID column, by the names that form gives it, its
  dropped names counted as that form counts them; the record's ALTs keep the
  names of a record of several ALTs, which can differ from the split form's. A
  call that carries no ALT beside a missing allele (`0/.`, `.|0`) is named,
  and decided by the identity guard, as the same record called `0/0`: by the
  rsID its ID column gives, the first for a list, never by the chain, so
  whether it is the conflict, the counters and what extract answers under an
  rsID are the 0/0 record's. Its genotype stays a half call (`G/-`) for every
  reading of the genotype: the GWAS Catalog, ClinPGx, SNPedia, the reports and
  `export plink`. An rsID is foreign to a call only where none of its
  placements is at the call's locus: one the table places here on another
  allele, and at another locus too, is dropped for this ALT and the call is
  kept, the drop counted once. A merged record repeated at one position gets
  the same decision as one alone. Each copy is counted as its own record in
  `identity_locus_conflict`, as a repeated record of one ALT is; a conflict
  ALT's names are never counted in `position_found_rsid_dropped`, through any
  copy. A written rsID rejected only because the table places it on a sibling
  record's ALT at the same position drops the name and keeps the call: its
  findings are reported without an rsID, and the rejection is counted once.
  ClinVar's own rsID placed only on another ALT at the same position still
  names its ALT, on every surface and in the ID column; only its
  position-found binding is dropped, counted once in
  `position_found_rsid_dropped`, alone as beside a record of that ALT
  (ADR-0063). Its `export plink` row codes the record's own alleles, never the
  pair gnomAD or the table gives that rsID for the other ALT. Where a written
  rsID names the call of a record of one real ALT and ClinVar's own rsID for
  its ALT is placed at another locus, the finding takes the call's name, as
  2.7.1 labels it, and ClinVar's binding is counted as dropped. In a record of
  several ALTs a finding takes its own ALT's name, never an rsID that belongs
  to another ALT. In a record of several ALTs, a row's own rsID that the
  identity table places at another locus never labels its finding. An rsID the
  identity table places only as indels leaves every call unchecked: an indel's
  identity is unavailable (ADR-0061, ADR-0063).
- Records that change different reference bases (2.8) describe one
  haplotype together, as a variant caller can write a compound haplotype,
  and none contradicts another: an SNV at the padding base beside a
  deletion after it (`A>G` and `AT>A`), or an insertion before a deleted
  base. Each record is read on its own, as 2.7.1 read every indel record,
  and gives its own call to every source. The changed bases are found in
  the frame of the longest REF by trimming the bases each ALT shares with
  it, the leading ones first, then the trailing ones; two insertions at
  one point overlap. Records are decided in groups that change overlapping
  bases: each group by the rules below, and a group that overlaps no other
  is read on its own, so a split `1/2` SNV site beside a deletion of the
  next base reads as its merged form. A record that does not pass, or calls
  no ALT, and overlaps a passing ALT-carrying record keeps that group under
  the rules below: a heterozygote beside a filtered or missing record of
  another ALT stays a half call, whatever a disjoint record beside them
  holds. The exact pair is decided first within its group. The rule holds
  for phased, unphased and homozygous records alike. Such a site is not
  counted in `split_site_calls` or `split_site_half_calls`; a record that
  is a half call on its own (`./1`) is counted in `half_calls`, as it would
  be alone. `report_warnings` (`compound_haplotype_records`, JSON schema
  16) counts the sites: "N sites have records that together describe one haplotype;
  each record was read on its own." `--vcf-out` writes each record with
  its own findings.

  Disjoint changed bases do not mean that each record, read alone, states
  the haplotype correctly. In a repeat the trimming places a change at one
  copy of the repeat, and records that describe one haplotype only together
  can each misstate it alone: an insertion of `TT` beside a deletion of `T`
  in a run of `T` can be one net insertion of `T`. Such records keep
  2.7.1's reading, one call per record. Repeats are not realigned in this
  release.
- Records that contradict each other give no call to any source: more
  than two ALT copies across the records that pass the quality gate (a
  homozygote with a heterozygote, a third ALT), a haploid call beside
  another call, or an ALT on the same haplotype of one phase set twice
  (`0|1` and `0|1`). The report names the site in `high_value_unchecked`
  (`split_site`) under each high-value rsID it stands for: one its records
  name, or one the identity table places at its position with the REF of
  any of its records (a shorter record's own REF counts, not only the
  site's longest), whatever IDs or ALTs the records carry, as for a single
  record; `extract` gives it as that rsID's no-call on both paths. It also
  names the site when ClinVar holds a Pathogenic or Likely pathogenic row
  for an ALT the records carry, whatever rsIDs they name: keyed by that
  ALT against its own record's REF, as written or trimmed (`GA>TA` is
  ClinVar's `G>T`; `GACT>GAT` its `AC>A` one base on). A P/LP row for
  another ALT does not count.
- Any other mix agrees but does not make one genotype: the same
  unphased GT twice (`0/1` and `0/1`), phase sets that differ, a phased
  call with an unphased one, a half call beside a heterozygote, or a
  record beside one the quality gate rejects
  (FILTER or FT unless `--keep-filtered`, low GQ, DP 0) or that is not
  called (`./.`), apart from the exceptions below. Each record that passes
  the gate gives its ALT as a
  half call (`A/.`): it goes only to the sources that read one allele
  (ClinVar and the GWAS Catalog, where they run); ClinPGx and SNPedia,
  which need the genotype, do not get it. A rejected sibling does not
  cancel a passing record's ALT; the site still follows the half-call rule,
  so the passing record's full genotype is not kept. These alleles are counted in
  `input.vcf_quality.split_site_half_calls` (JSON schema 15), apart from
  `half_calls`, which counts half calls written as such elsewhere.
- Two exceptions to the half-call rule (2.8), where one record carries the
  site's ALT and its siblings cannot change its genotype. Its own call then
  goes to every source, as the record alone would, and the site is not
  counted in `split_site_calls`:
  - a record homozygous for its ALT (`1/1`, `1|1`) or a haploid `1`, or a
    record of several ALTs homozygous or haploid for one of them, whatever
    its index (`2/2` on `G A,T` reads as `1/1` on `G T,A`), beside siblings
    the gate rejects or that are not called (`./.`): neither can change
    either copy;
  - a heterozygote (`0/1`, `0|1`) beside siblings whose GT names only REF
    and missing (`0/.`, `./0`, `0|.`, `.|0`), each passing the quality gate
    itself, as `vt decompose` writes a `0/1` on `G A,T`: one copy is REF and
    the other is not their ALT. Where both records are phased in one phase
    set, the sibling's REF must sit on the heterozygote's REF copy (`0|1`
    with `0|.`, `1|0` with `.|0`); `0|1` beside `.|0` there contradicts
    itself and is a half call. Unphased records, or different phase sets,
    say nothing about which copy is which.

  A heterozygote beside a fully missing `./.` sibling, or beside a rejected
  one, is still a half call: nothing there says the other copy is REF, and
  it could hold the other ALT. Rejected siblings are counted as the gate
  counts them.

At a high-value rsID's placement, a site that gives only half calls makes
the rsID a high-value no-call, reason `split_site_half_call` in
`high_value_no_calls` (JSON schema 16), as a standalone `./1` there does:
each allele was assessed alone, so the genotype is not known. A full call
of the rsID elsewhere at its placement still counts, a full call from the
site itself (the exact pair, or the one passing homozygote) is a call, and
a site whose records contradict each other is named in
`high_value_unchecked` only.

The report counts every record of a site that is not the exact pair in
`report_warnings` (`split_site_calls`): the genotype there cannot be
told from the records. The one exception is a site whose one passing
record is a homozygote or haploid call beside rejected ones (above): its
genotype is that record's, and the site is not counted. A site whose
records change different reference bases (above) is not counted there
either.

Only records written in bases (no symbolic ALT such as `<DEL>`, no `*`
or `.` ALT) whose genotype names an ALT are read this way. A symbolic
record at the same position keeps its own call, and a reference `0/0`
record is read as in the section above. A half call at an indel site is
its own record's allele, in that record's REF (`GA/.`). The records must follow
one another in the file: any record at another position between them, a
reference record included, ends the site, so records of one position
apart in an unsorted file are each read on their own. Since 2.7.1
`extract` reads an exact pair this way too, on its indexed path as well:
one full call; at a site whose records only agree it shows all of their
half calls for the rsID in one row, in record order (`A/- + C/-`), with a
note that each allele is assessed alone (2.8), and contradicting records
give no genotype. A split site's half call shows its known allele first
(`A/-`, from `0|1` beside another ALT's `.|0`); a standalone phased half
call keeps its phase's order (`.|1` is `-/T`, `1|.` is `T/-`), as in 2.7.1;
`compare`, `stats` and `export plink` read every record on its own.

### A real ALT beside a spanning deletion

A spanning deletion `*` says a haplotype is deleted by a deletion written
at an earlier position. Under ADR-0076, a record of a real ALT and `*` called
`1/2` (`G` `A,*`, either ALT order, phased or unphased) is represented as a
hemizygous call over a deletion (`<ALT>/del`):

- ClinVar and the GWAS Catalog assess the carried allele, with zygosity
  `"hemizygous_deletion"` in JSON (displayed as `"Hemizygous (over deletion)"`
  in HTML) and `copies = 1` in plausibility assessment;
- ClinPGx and SNPedia, which require both haplotypes, do not evaluate the call
  directly; when a spanning-deletion call overlaps a pharmacogene, a
  `clinpgx_spanning_deletion_unassessed` report warning is emitted;
- Qualifying ClinVar Pathogenic / Likely pathogenic `ALT/*` findings participate
  in `same_gene_het_groups`, preserving VCF phasing (`|` and integer `PS`) when
  present;
- The quality gate decides it as for any call (a quality-rejected `ALT/*` call
  is masked to `-/-` with `hemizygous_deletion` false and `phased` false).

The call is counted in `spanning_deletion_calls` and excluded from `half_calls`,
and is listed in `spanning_deletion_sites`. The star allele itself is not
assessed, and the notice says so. `--vcf-out` stamps only the real ALT's
slot, `extract` displays `A/del`, and `export plink` writes SNV `ALT/*` rows
using `(ref, carried)` alleles with a missing genotype (`0b01`) in `.bed`. A
call naming no real ALT gives no call: `*` on both haplotypes, REF beside `*`
(`0/2`), or an unknown allele beside it (`./2`). Before 2.8 the merged record
gave no call at all.

## Annotated VCF: reference findings and re-annotation

`analyze --vcf-out` writes a ClinVar finding for an allele the reference
itself carries (see above) in its own field, `ALLELIX_CLINVAR_REF`
(`Number=1`, `significance|rsID|gene`, VCF schema 0.6.0). It holds the
highest-ranked such finding for the record, and never sits in an ALT slot.
`ALLELIX_CLINVAR` stays `Number=A` and describes carried ALT alleles only;
a record can have both, as a `0/1` at a site with findings for REF and ALT.

The field goes on every record whose call carries the reference allele:
a het (`0/1`, `1|0`), a half call (`0/.`), a hom-ref (`0/0`, haploid `0`),
and a single-position record with ALT `.` (an all-sites VCF), whose site is
exact. A record whose REF has more than one base gets it when that REF
starts at or covers the site. A hom-ref record, or one whose REF covers the
site, gets the finding only when the analysis rebuilt its reference call
from that record (see Reference calls in VCFs); beside a het or half call at
the same site, which produced the finding itself, it borrows nothing (2.6.1).
gnomAD, AlphaMissense and CADD values for the
reference allele are not written, since they would read as values for an
ALT.

When the input's genotypes are imputed (a Genes for Good imputed VCF, or a
VCF whose header declares imputation fields), the header has one more
line, `##ALLELIX_InputMethod=<ID=array-imputed|vcf-imputed,Description="...">`
(VCF schema 0.7.0), as the JSON report's `input.method` does. A measured
input has no such line. `export plink` says so on the console for an
imputed input, since PLINK files carry no provenance.

A gVCF reference block (`END=`) is never stamped, because one line covers
many positions; its finding is in the JSON and HTML reports only.
ClinPGx, SNPedia and GWAS Catalog findings from an explicit reference call
(see Reference calls in VCFs) are not stamped either; they are in the
JSON, HTML and terminal reports only (ADR-0064).

Every Allelix field, ALT findings, enrichment and recovered rsIDs included,
goes only on the record the analysis read a call from that carries its allele.
The selected sample (`--sample`), the quality rules (`--min-gq`, DP 0, FILTER
and the sample's FT) and the mitochondrial exclusions apply as in the report.
A second record at the same CHROM, POS, REF and ALT that gave no such call (a
low-quality, no-call or hom-ref duplicate) borrows nothing. Carrying the
allele is not enough either: a record gets only the findings its own call
produced, so a `1/1` duplicate of a `0/1` record does not take a finding for
the `0/1` genotype, in any source, enrichment or `ALLELIX_CLINVAR_REF` field,
and a record with another REF at the same position (`GA>A` beside `G>A`) keeps
its own finding. The one exception is a reference call rebuilt from explicit
hom-ref records: identical such records it was rebuilt from all get its
`ALLELIX_CLINVAR_REF`, since each is the call it was read from. A record whose
call was rejected for contradicting its rsID's identity placement (counted in
the `identity_locus_conflict` warning) gets none. The warning also counts the
written names dropped because the identity table places them on another ALT or
allele at the same position, whose calls are still read, without the name:
each input record's dropped name once in a run, and none for a record whose
call was rejected, which counts as that call. Its text gives the two numbers
apart. A name the call found by position and dropped because the identity
table places it elsewhere is counted apart, in `position_found_rsid_dropped`:
those calls are still read, without it.

When the input is itself an Allelix-annotated VCF, the old `ALLELIX_*` INFO
values, their `##INFO` declarations and the `##ALLELIX_` header lines are
removed first, on every row (filtered rows and reference blocks included),
and only the current result is written. `ALLELIX_SOURCE_ID` is the one
exception: an existing value is copied unchanged, last in INFO, and never
refreshed, so it keeps the first input's ID column. Where the input's
header declares the key in another form, that declaration is kept and no
value is written. Other INFO values keep their exact
text and order. Lookups match REF/ALT case-insensitively; the file keeps
its own case. Input header and data lines are decoded as UTF-8
(`errors="replace"`), stripping any leading UTF-8 BOM and replacing invalid
UTF-8 byte sequences with `U+FFFD`, and written out as UTF-8 with LF line
endings.

## Annotated VCF: gene effects (CSQ)

When the transcript caches for the build are installed, `analyze --vcf-out`
adds each ALT's gene effects in VEP's `CSQ` form (stable VCF schema `1.0.0`,
ADR-0036 / ADR-0077; future non-breaking extensions use the reserved
`ALLELIX_EXT_<NAME>` INFO prefix; spanning-deletion `*` and gVCF `END=`
records remain unstamped), which
`bcftools +split-vep` and vcf2maf read from the header's `Format:` list. The
header names the gene map in two lines,
`##ALLELIX_CSQ_Transcripts=<Name=MANE,Version=1.5,Build=GRCh38,...>` (on
GRCh37 `Name=MANE_lift37,...,Source=GENCODE_50lift37`) and
`##ALLELIX_CSQ_Transcripts=<Name=Ensembl_MT,Version=116,Build=rCRS>`.

- **Transcripts.** One entry per ALT and transcript within 5,000 bases:
  each gene's MANE v1.5 Select transcript, its MANE Plus Clinical transcript
  as a second entry, and Ensembl 116's 37 mitochondrial genes. Feature is the
  Ensembl transcript ID with its version; `MANE_SELECT` or
  `MANE_PLUS_CLINICAL` holds the RefSeq accession. The 64 MANE Select
  transcripts that sit only on alt or patch scaffolds are left out: a VCF on
  the primary assembly has no such contig. On GRCh37 a transcript is kept
  only where GENCODE 50's lift37 places the same transcript version whole,
  with the same sequence on hg19; the others are left out. VEP 116's own
  GRCh37 cache has older versions of most of these transcripts, so a VEP run
  on GRCh37 names other versions. On GRCh37, VEP 116 can use a different
  biotype, CDS or protein model for the same transcript version. Allelix
  retains GENCODE 50 lift37's model; reference validation reports confirmed
  model differences as not comparable, with their counts. No `CSQ` entry
  is written for a transcript left out, never a wrong one. Other kept
  transcripts can still describe the same ALT in `CSQ` (another transcript
  of the same gene, or of an overlapping gene), and a finding's
  `consequence` can still come from its gene's other kept transcript (see
  below). About a
  thousand MANE transcripts are left out this way (NCF1's among them, for
  example). RPS17's MANE transcript is left out too: lift37 placed it on the
  paralogous RPS17L locus of GRCh37, not RPS17's own; it is the only one
  found by comparing each lifted transcript with GENCODE v19, GRCh37's own
  annotation. `allelix db status` gives the number for the installed cache,
  in a note under its table; the table's MANE transcripts row names each
  installed build's transcript set and its kept-transcript count
  (`GRCh37:18,387; GRCh38:19,410`).
  To list them, with each one's gene and reason, query the installed cache:
  `sqlite3 "$(allelix db path)/transcripts.GRCh37.sqlite" "SELECT * FROM dropped_transcripts"`.
  The same list is `transcripts.GRCh37.dropped.tsv` in the
  `allelix/allelix-transcripts` dataset.
- **Which records.** Every record with an ALT, whatever its genotype or
  FILTER, as VEP writes it, and unlike the `ALLELIX_*` fields, which follow
  the call (see above). A `*` or symbolic ALT gets no entry, nor does an ALT
  equal to REF, and a record whose REF is not the cached reference gets no
  `CSQ`. Entries are sorted by ALT number, then transcript.
- **Alleles.** Each ALT is read as VEP 116 reads a VCF line: an indel
  record's shared first base is dropped (`AT>A` is the deletion of `T`).
  A record with one ALT whose REF and ALT differ in length is then
  minimised, with or without `--minimal`, as VEP does: the bases they
  share at the start, then at the end, are dropped, and `Allele` names
  what is left (`ACA>CA` is the deletion `A/-`, `Allele` `-`;
  `GAA>ACCCTA` is `GA/ACCCT`). A record with several ALTs is not
  minimised, as in VEP.
- **Terms.** A closed list of 26 Sequence Ontology terms, with VEP 116's
  impacts and its location, splice and coding rules, except the
  mitochondrial codon-1 and incomplete-stop rules below and, on a nuclear
  transcript, a change over the stop that leaves the protein unchanged
  (under HGVS below), which differ from VEP 116 on purpose.
  - **Codon 1.** A change that leaves codon 1 a start codon of that code
    (ATT, ATC, ATA, ATG, GTG), a substitution or an indel, is never
    `start_lost`: it is `start_retained_variant` where codon 1's bases
    changed, and a change that leaves codon 1 as it was gets neither term.
    VEP can call these `start_lost` (`m.4472T>C` in MT-ND2, ATT to ATC).
    VEP 116 calls a change that keeps Met at codon 1 by this code
    `synonymous_variant` and `p.Met1=` (`m.5906G>A` in MT-CO1, ATG to ATA);
    Allelix gives `start_retained_variant`, and the same name. VEP 116
    gives an in-frame insertion that leaves codon 1 a start
    `inframe_insertion` alone (`p.Phe2dup` for MT-CO1 `m.5906G>ATTC`, ATG
    to ATA); Allelix adds `start_retained_variant`, with the same name and
    impact.
    Otherwise codon 1 is read as on the nuclear code, with this code's
    starts. Two classes differ from VEP 116. An insertion that leaves
    the old start whole further along, its new codon 1 no start of the
    code, is `start_lost` and `start_retained_variant` (HIGH), with
    `stop_gained` where the insertion forms a stop, as a nuclear start is
    read (`m.8527A>AAAA` in MT-ATP6); VEP 116 keeps the start where its own
    reading does, giving `start_retained_variant` alone (LOW), or beside
    `stop_gained` (`m.8527A>AGAA`), though not on MT-ND2, whose ATT it reads
    as Ile once moved, so it gives `start_lost` there too. A deletion of the
    whole codon 1 that leaves a codon that is no start first is `start_lost`
    and `inframe_deletion` (HIGH), as the nuclear code reads `c.1_3del`
    (`m.8526AATG>A`); VEP 116 gives `inframe_deletion` alone on that
    spelling, but also `start_lost` on the right-shifted spelling. Where the new
    codon 1 is a start of the code, the answer is VEP's (`m.14670TCAT>T` in
    MT-ND6). Neither class has an HGVSp (below), on every gene and in
    either spelling of the deletion (`m.8526AATG>A` and `m.8527ATGA>A`, both
    `c.2_4del`). VEP 116 also gives both
    `start_lost` and `start_retained_variant` for some insertions within
    codon 1 (`m.10059A>AA`); Allelix keeps that answer, with
    `frameshift_variant` or `stop_gained` where applicable.
    Of the 327 audited indels affected by this correction, 250 change
    codon 1's bases and are
    `start_retained_variant`; 77 leave those bases as they were and get
    neither start term (`m.10060T>TA` in MT-ND3, `frameshift_variant`
    only). On nuclear transcripts a same-length change written with an
    unchanged codon-1 base as padding keeps VEP 116's `start_lost` and
    `start_retained_variant` and its name, the first residue it changes with
    `?` (CFTR `GC>GA`: `p.Gln2?`; HBB `CC>AC`: `p.Val2?`); on the
    mitochondrial code codon 1 is read after trimming, as above. An in-frame
    deletion that loses the start is named likewise (`p.Lys3?` for AQP5
    `TGAA>T`). A `start_lost` frameshift is named `p.Met1?` or not at all: it
    keeps that name only when the reported protein position spans one
    residue. A wider protein span or another first named residue gives no
    HGVSp. This withholds VEP's range forms (`p.Met1_?2`, `p.His3_?2`)
    and clipped frameshift names such as `p.Gly3?`. An in-frame deletion
    or delins that loses the start over more than one residue, which VEP 116 writes
    in a range form too (`p.MetAlaSer1_?3` for TLNRD1 `c.3_8del`), has no
    HGVSp either.
  - **Stops completed by polyadenylation.** In the six genes whose stop
    codon is completed by polyadenylation (MT-ND1, MT-ND2, MT-ND3, MT-ND4,
    MT-CO3, MT-CYB), a change that alters a base of the incomplete last
    codon (substitutes or deletes one, or inserts between two; a delins
    replaces its whole trimmed span, and unchanged padding never counts), or
    whose codons reach the CDS's last three bases, is applied to the CDS; the reference and the edited CDS are each completed
    with As at their own last incomplete codon, as polyadenylation completes
    them. The ordinary rules apply as the nuclear path reads the same shape,
    with table-2 stops. Where a partial-codon base changes, the completed-protein
    reading gives `stop_lost` (HIGH) where the edited protein has lost its stop,
    `stop_retained_variant` where it keeps one, `stop_gained` for a new
    premature stop, each beside `incomplete_terminal_codon_variant` where a
    partial-codon base changed, with the frame, in-frame and residue terms
    read from the same sequences: before a kept stop, a same-length change of
    a residue is `missense_variant`, deleting or inserting whole residues alone
    is `inframe_deletion` or `inframe_insertion`, and a length change that
    replaces residues is `protein_altering_variant` (each MODERATE, never only
    `stop_retained_variant`); a premature stop is `stop_gained`, a frameshift's
    included. Removing a whole
    sense codon moves the kept stop earlier without `stop_gained`
    (`m.5508TTAT>T` in MT-ND2: `inframe_deletion` and
    `stop_retained_variant`, beside the marker). VEP reads only the partial codon,
    and can understate a real stop loss: it calls `m.4262A>G`
    `coding_sequence_variant` (LOW), though `TG` + A makes `TGA`, which is
    Trp in this code, so the stop is lost. `m.4262del` leaves `T` + AA,
    `TAA`, still a stop, so it is `stop_retained_variant`, not `stop_lost`.
    A change that runs past the gene's end into the next gene gets no
    completed-codon terms. An insertion between the last whole codon and
    the partial codon, and an indel within the last whole codon, alter no
    partial base: they take the ordinary terms on the same completed
    sequence, with no `incomplete_terminal_codon_variant`. A pure insertion
    just before the stop that keeps it is `inframe_insertion` +
    `stop_retained_variant` (MODERATE); a frameshift-length delins that
    forms a stop in its new codons is `frameshift_variant` + `stop_gained`
    (HIGH), including where the completed stop stays in place. These differ from
    VEP 116, which reads them on its partial peptide: 1,043 frameshift
    indels of a 2,760-change set within the six genes' last whole codons
    (`m.4260C>AGA` is VEP's `inframe_insertion` + `stop_retained_variant`;
    ours is `frameshift_variant`), and the six recorded one-base insertions
    just before a partial codon (VEP's `inframe_insertion` +
    `incomplete_terminal_codon_variant`; ours `frameshift_variant`). VEP
    116 can also report `stop_gained` or `stop_lost` where a stop forms in
    place on the completed sequence, reading the incomplete one; Allelix
    reports the completed reading. HGVSc is VEP's throughout.
- **Mitochondrial protein names.** A mitochondrial HGVSp is written only
  where VEP 116's own name and the name the mitochondrial code gives are
  identical, and none otherwise; Allelix never writes a name of its own in
  place of VEP's. Two true forms of one change are not identical: VEP's
  insertion name where the mitochondrial code reads a duplication is
  withheld (`m.5503T>TAAT` in MT-ND2). VEP
  names a frameshift by reading the shifted tail with the standard code,
  where AGA and AGG are Arg (stops here), ATA is Ile (Met here) and TGA a
  stop (Trp here), so most mitochondrial frameshift names are withheld. In
  an audit of 261,206 changes over the 13 genes (every one- and two-base
  insertion and deletion in their coding sequences, with delins and
  in-frame controls), 251,758 reached the frameshift-name check: 47,463
  are named, 201,132 are withheld because the two readings differ, and
  3,163 have none by the rules below or under HGVS; VEP 116's own replies
  were compared on samples of these. Withholding a name does not change
  the entry's terms. VEP's
  other changes are named from their codons in the mitochondrial code, so
  those names are kept (`p.Thr318dup`; `p.Ter514=` for `m.7443A>AG` in
  MT-CO1, a stop kept as AGA). Also with no name:
  - a change VEP calls `start_lost` where codon 1 stays a start of this
    code, as its `p.Met1?` or `p.Phe2?` goes with the term Allelix replaces
    (`m.5904A>ATG`);
  - as an explicit exception to the identical-names rule, the two codon-1
    classes above have no HGVSp when the mitochondrial reading gives
    `start_lost`, even where VEP 116 writes `p.Met1?`, so that one variant
    has one answer in every spelling (`m.4470A>AAAA` in MT-ND2;
    `m.8526AATG>A` and `m.8527ATGA>A` in MT-ATP6);
  - a change that alters a partial stop codon, or a name VEP builds from its
    partial peptide X (`p.Ter319=` for `m.4261del`, `p.Ser262SerfsTer?`,
    `p.116=`); a frameshift named from the last whole codon or earlier can
    keep VEP's name (`p.Leu347TyrfsTer?`), where `Ter?` states that the new
    stop's distance is unknown (none is found in the sequence translated);
  - an in-frame indel within the last whole codon, and a name from a
    last-codon indel that is not a frameshift's (`p.Leu347Ter`);
  - an insertion past the last whole residue that does not repeat the
    residues before it (`m.4260C>CTAG`, `m.4260CT>CAAAT`), where VEP writes
    none;
  - an in-frame insertion VEP writes as an insertion, not the duplication the
    mitochondrial code reads: its duplication check reads the residues before
    it by the standard code, so a repeated Met codon ATA (Ile there) is
    `p.Met345_Ile346insMet` in VEP, not `p.Met345dup`, and at the last whole
    residue of a partial-stop gene it stops at its own peptide's end;
  - an insertion VEP's 3' shift moves into a partial stop codon: VEP names
    some (`p.Glu115dup` for `m.10400C>CGAA` in MT-ND3) and not others
    (`m.12136T>TTCA` in MT-ND4), so the reading is not made;
  - a deletion of a stop that VEP names `p.Ter99=` beside its `stop_lost`
    (`m.10763CT>C` in MT-ND4L);
  - a two-base insertion in MT-ND6, on the minus strand, that VEP's 3' shift
    moves an odd number of bases, three or more, where VEP's own inserted
    bases, unrotated, differ from the shifted ones: VEP reads them unrotated
    at the shifted place, so its name is of another sequence
    (`m.14331C>CAC`: VEP's `p.Asn117Ter`; the edited protein has
    `p.Val116TrpfsTer2`). An even shift, or bases the rotation leaves the
    same, does not trigger this rotation rule; the other name checks still
    apply.
- **Translation edits.** As in Ensembl's translations, a transcript whose
  codon 1 is not ATG (MYC's CTG, for example) reads Met there; that applies to
  the reference side only, as in VEP. A TGA that the protein reads as
  selenocysteine (Sec) is read as VEP 116 reads it, in the terms and the name.
  VEP retranslates the codons a change spans (after its 3' shift for an
  insertion) and reads every TGA there as a stop, a Sec codon the edit leaves
  unchanged included; a Sec codon outside those codons moves with the protein
  and stays Sec (`p.Cys427_Sec428insGly`), except after a frameshift, where
  every TGA of the new frame is a stop. So a change beside a Sec can be
  `stop_gained`, or named with `Ter`, where the protein keeps its Sec
  (`p.Sec428delinsPheTer` for SELENON `c.1282_1283insTTT`, one Phe inserted
  before Sec428). Departure from VEP 116: when a same-length allele is padded
  with unchanged flanking bases that span a selenocysteine codon, Allelix
  evaluates its coding terms and HGVSp on the trimmed change so padded and
  minimal spellings agree (SELENON `CTGAG>CTGAA` and `G>A` are both
  `missense_variant`, `p.Gly429Ser`, `c.1285G>A`; VEP 116 does not minimise
  same-length alleles and reports `CTGAG>CTGAA` as `stop_gained`,
  `p.Sec428_Gly429delinsTer`). Genuine edits spanning a Sec codon (including
  indels and unpadded MNVs) continue to follow VEP 116's `TGA`-as-stop reading
  in the 25 selenoprotein genes. MANE
  v1.5's one coding sequence with no stop (TMEM247) is flagged `cds_end_NF` in
  `FLAGS`.
- **HGVS and the windows.** The cache holds each exon's reference with 50
  bases either side. Where an indel's 3′ shift (or the check for a
  duplication) reaches the edge of that sequence, the entry has
  `FLAGS=hgvs_window` and empty HGVSc and HGVSp: an HGVS the windows cannot
  support is never written.
- **HGVS where VEP 116 departs from plain HGVS.** Allelix writes VEP 116's
  text, including where it is not what HGVS alone would give:
  - Departure from VEP 116: an intronic base next to the stop-codon exon gets
    no HGVSc (`c.*3G>A`, `c.*-2A>G`). VEP 116 numbers an intronic base beside
    the stop's last base from the CDS end: after it with a positive offset,
    whose c.* number is also a 3' UTR base's name (`c.*3A>C` in the UTR is
    named as usual), and before an exon starting with it with a negative
    offset (RPAP2's splice acceptor). Neither is an HGVS position; the terms
    are VEP's. The rule reads the positions the name writes: a deletion's or a
    duplication's two ends, an insertion's two flanks. A duplication whose end
    is such a base gets no HGVSc (LPL `A>AGA`, where VEP 116 writes
    `c.*-1_1428dup`); a deletion from the CDS across that intron into the 3'
    UTR exon, or into the intron's far half, keeps VEP's name (`c.876_*3del`
    and `c.876_*1-3del` for DECR2), and so does a duplication of the stop's
    last bases inserted after it, whose two ends are CDS bases (`c.877_879dup`
    for DECR2 `G>GTAG`). Such an insertion after the stop's last base, where
    the stop ends an exon, leaves the protein unchanged: its terms are VEP's
    `3_prime_UTR_variant` and `splice_region_variant`, impact LOW; so does one
    before the CDS's first base where the CDS starts an exon
    (`5_prime_UTR_variant` and `splice_region_variant`, below).
  - VEP 116's terms are computed on the allele as given, not 3'-shifted,
    while HGVSc names the 3'-shifted form. So a term can disagree with the
    HGVSc beside it: an indel in a repeat that reaches an exon's edge can
    have exonic terms and an intronic name, or the other way round. Allelix
    writes both as VEP computes them.
  - An indel's HGVSp comes from its 3'-shifted form: none where that form
    leaves the CDS (an insertion with a UTR flank or two intronic flanks, a
    deletion with a base outside the CDS), and the shifted protein change
    where it stays coding.
  - An in-frame deletion that removes the stop is named from its first
    changed residue to the old stop: `delext` to the next stop where no new
    residue remains (`p.Leu1480_Ter1481delextTer2`), else `delins` of the
    new residues (`p.Leu1480_Ter1481delinsGln`).
  - A same-length change is named without the residues it leaves alone, as
    VEP 116 names it (HBB TCA>ACG changes Pro6 Glu7 to Pro Val:
    `p.Glu7Val`). One that leaves the protein unchanged is named over every
    residue of VEP's own allele, an unchanged base included
    (`p.AlaSer2=` for `GCTA>GCAA` over codons 2 and 3).
  - A same-length change over the last codon and the stop is named as VEP
    116 names it: an extension from the stop where only the stop changes
    (`p.Ter1481LysextTer4`), else a `delins` of the changed residues
    (`p.His147_Ter148delinsGlnGln`, whose `stop_lost` term says the stop is
    lost even though the name does not give the extension).
  - A delins from the CDS into the 3' UTR that removes the stop
    (`c.444_*1delinsT`, `stop_lost` and `3_prime_UTR_variant`) has no HGVSp,
    as VEP 116 writes it: VEP gives no protein name for a change that
    leaves the CDS.
  - New residues are named up to the first new stop and none after it, in an
    insertion and a delins alike (`p.Ile507_Phe508insTer`;
    `p.Tyr194_Ter195delinsTer`, not `p.Tyr194_Ter195delinsTerArg`).
  - A deleted residue just before the protein's last residue is not
    shifted onto it (`p.Ser197del`, where plain HGVS would shift it to
    `p.Ser198del`): VEP shifts a deleted peptide only along the residues
    its translation has after it.
  - A substitution or delins whose first or last base is outside every exon
    has no HGVSp (VEP maps CDS positions from the variant's ends); one over
    a whole intron, coding at both ends, keeps it.
  - An insertion beside an exon's edge, in a UTR or a non-coding exon as on
    the CDS, takes the next transcript position for its intronic flank
    (cDNA `139-140` for `c.-1+1dup`).
  - On nuclear transcripts, Allelix writes no HGVSp where VEP 116's name
    would state something false about the protein, and a name that is true
    but incomplete is kept. A mitochondrial name is kept only where it is
    identical to the mitochondrial-code name (above).
  - Departure from VEP 116: an in-frame deletion that removes the stop,
    where the 3' UTR's frame meets a stop at or before the old one, gets no
    HGVSp. VEP writes `delextTer?`, an extension that does not exist: the
    protein ends at or before the old stop (ATP7B `c.4393_4398del`).
  - Departure from VEP 116: a change over the stop that VEP does not call a
    frameshift, whose new codons end in a partial codon, gets no HGVSp where
    the stop is lost to a change reaching the 3' UTR, whether the protein runs
    on to a new stop or off the end of the transcript. VEP reads that partial
    codon as a stop and writes the stop as kept (`p.Ter612=` for PLEKHN1
    `c.1835_1836delinsT`, TGA to TT, where the protein continues into the 3'
    UTR; `p.Ter597=` for CEACAM20 `c.1790_1791delinsT`, TAA|TG to TTT|G, where
    the old stop becomes Phe597 and the protein runs off the transcript's end).
  - Departure from VEP 116: such a change that keeps a residue and the stop
    gets no HGVSp. VEP writes a `delins` that ends the protein early
    (`p.Cys1210_Ter1211delinsTer` for PER3 `c.3628_3633delinsGC`, TGT TGA to
    GCG TGA: Cys1210Ala, the stop kept at 1211).
  - Departure from VEP 116: such a change that leaves the protein unchanged
    gets the terms `synonymous_variant` and `stop_retained_variant`, impact
    LOW, and no HGVSp where VEP's name deletes a residue. VEP writes a
    `delins` that deletes a residue (`p.Ala333_Ter334delinsTer` for DHDDS
    `c.999_1002del`, GCC TGA to GCA TGA) and calls it `inframe_deletion`,
    MODERATE; the translated edited protein equals the reference one. VEP's
    protein-altering terms go; a non-coding term it gives, such as
    `splice_region_variant`, stays. It is the one departure from VEP 116's
    terms on a nuclear transcript. A stop rebuilt in place gets these terms
    and `p.TerN=`, whether VEP 116 calls the change a frameshift or not:
    `p.Ter219=` for GSTM2 `c.653_656dup`, where VEP writes
    `frameshift_variant` (HIGH), and `p.Ter65=` for TMA7 `c.194_195insGTCA`,
    TAA to TAGTCAA, where VEP writes `inframe_insertion` (MODERATE) and
    `p.Ter65delinsTer`. The rule holds in a merged record too, where VEP's
    allele covers the stop and the ALT, trimmed, is an insertion past a
    transcript end without a 3' UTR (`T>CGGGT` beside `T>C`, codons
    `tgA/tgACCCG`): that ALT has no HGVSc or HGVSp.
  - An insertion inside a stop codon split across an intron changes the stop,
    and the protein runs on: its terms are VEP 116's `stop_lost` and
    `splice_region_variant` (HIGH), with no `frameshift_variant` (ADAM7
    `c.2264+1dup`). Departure from VEP 116: it has no HGVSp where VEP's name
    ends the protein at its old stop (NUDT10 `c.494_494+1insC`, where VEP
    writes `p.Ter165delinsTyrTer` and the protein runs on to a stop at 194).
  - Departure from VEP 116: an in-frame deletion over the stop whose named
    range begins at a residue the edited protein keeps gets no HGVSp
    (`p.Ser249_Ter250delextTer?` for DIO1 `CAGTTAA>C`, where Ser249 stays and
    only the stop is lost). The name says a residue is deleted that is not,
    as DHDDS's does; the terms are VEP's (`stop_lost`, `inframe_deletion`).
    The rule holds only for a range that reaches the stop: an in-frame
    deletion ending before it keeps VEP's name, true though not shifted onto
    the last residue (`p.Asp391_Ser392del` for TP53 `TGAGTCA>T`).
  - VEP 116 names a frameshift whose first changed residue is the stop as an
    extension from the stop (`p.Ter135ProextTer20` for RBP7 `c.402_405del`);
    one that deletes the stop of a transcript with no 3' UTR, running off its
    end, as a deletion through the stop with an extension of unknown length
    (`p.Ser312_Ter313delextTer?`, OR4F29); and on a selenoprotein transcript
    it writes the new stop of an extension, or of a frameshift whose first
    changed residue is after the first Sec, as `Ter?`; a frameshift whose
    first changed residue is the first Sec or before it gets its counted stop,
    the first stop of the new frame with every TGA there read as a stop
    (`p.Phe12SerfsTer56` for MSRB1 `c.35del`, `p.Sec96GlufsTer36` for SELENOF
    `c.285del`, `p.Val67TrpfsTer7` for GPX3 `c.199_205del`, whose new frame
    has a TGA at the codon number of Sec73). On a transcript whose codon 1 is
    read as Met though it is not ATG (`initial_met`), deleting codon 1 deletes
    that Met (`p.Met1del` for POLGARF `c.1_3del`). On a nuclear CDS with no
    stop (`cds_end_NF`, TMEM247), a change reaching its partial last codon is
    named from its whole codons (`p.Ser219Ala`; `p.Ser219delextTer?` for a
    deletion through the open end). Allelix writes the same.
  - Departure from VEP 116's GRCh37 service: a frameshift whose first changed
    residue is the stop is named as an extension from the stop on both builds
    (`p.Ter199AlaextTer18` for SDC4 `c.594_597del`), the form HGVS puts
    first. VEP 116's GRCh37 service writes the frameshift form there, its new
    stop counted one further (`p.Ter199AlafsTer19`); its GRCh38 service writes
    the extension. The terms and impact are VEP's.
  - Departure from VEP 116: an insertion at the CDS start that VEP writes
    against a residue 0 (`p.Thr0_Thr1insArg`) gets no HGVSp. There is no
    residue 0, so that name would misstate the protein.
  - Departure from VEP 116: an insertion between `c.-1` and `c.1` that VEP
    names as a frameshift or duplication of Met1 (`p.Met1AsnfsTer…`,
    `p.Met1dup`) gets no HGVSp. The inserted bases are before the ATG, which
    stays intact, so the protein is unchanged; the entry's term is VEP's
    `5_prime_UTR_variant`, which is why its HGVSp is empty. Where the CDS
    starts an exon, the insertion's other flank is intronic and VEP 116 adds
    `splice_region_variant` (LOW): `c.1dup` for SGCG `G>GA`, where VEP writes
    `p.Met1AsnfsTer?`. It is the mirror of an insertion after the stop's last
    base where the stop ends an exon.
  - Departure from VEP 116: a deletion or delins whose changed bases cross a
    transcript's 5' or 3' end gets no HGVSc and no HGVSp; its terms and impact
    are VEP's. VEP names such a change by its part inside the transcript
    (`c.-49C>A` for HBB `TGTAAG>TTT`, `c.-42_253+5128delinsG` for HEXA,
    `c.820+50_*586delinsGAATAGACCCCA` for GALT), a truncated name that does
    not describe the change. A pure deletion crosses where VEP's own allele
    does; a substitution or delins where its changed bases do, once the bases
    REF and ALT share are trimmed. A substitution or delins whose changed
    bases lie inside the transcript, though its unchanged padding crosses an
    end, is named by its trimmed change, the name VEP 116 gives the minimal
    record: `c.*1557A>C` for CFTR `AC>CC`, where VEP writes `c.*1557delinsCC`;
    `c.1A>T` for OR4F29 `TT>AT` on a transcript with no 5' UTR, beside VEP's
    terms for the padded allele (`5_prime_UTR_variant` and
    `coding_sequence_variant`, MODIFIER). A trimmed change that is an
    inversion is written `inv`, as its minimal record is (`c.-299_-298inv` for
    MYOCD `CAAT>CTTT`, where VEP writes `c.-299_-298delinsCTT`). Away from an
    end, a padded inversion keeps VEP's `delins` (`c.19_21delinsCTC` for HBB
    `CCTCA>CGAGA`; its minimal `CTC>GAG` is `c.19_21inv`). One whose changed
    bases lie outside the transcript gets no HGVSc or HGVSp (VEP writes
    `c.-26-1_-26insC` for FNDC7 `TGC>CGC`). Any other record whose changed
    bases lie inside the transcript is named as usual; one that trimming
    leaves an insertion at an end is named between its flanks, a flank below
    the transcript's lowest exon numbered from that exon (`c.-124-1_-124insG`,
    `c.*508+1_*508insT`), none above its highest. Equal-length alleles that
    are each other's reverse complement are `inv`.
  - VEP shifts an indel 3' on the genome, not only within the transcript:
    one whose shift would carry it past the transcript's 3' end has no
    HGVSc or HGVSp. Within 1,000 bases of the end of the mitochondrial
    sequence VEP 116 reads that shift against the sequence's last 1,000
    bases instead of those after the indel. Allelix writes no HGVS wherever
    that gives another shift than the true one; VEP writes none where its
    shift leaves the transcript (MT-CYB `m.15887del`), and otherwise names
    bases the change does not touch.
- **HGVS of a record with several ALTs.** Each ALT's HGVS is the one it has
  written alone, the same in every encoding (merged, bcftools-style or
  vt-style), as a split site is one decision. VEP 116 can shift an indel ALT
  of a merged multi-allelic record differently from the same ALT written
  alone; Allelix keeps the single-ALT form, which is VEP's own answer once
  the record is split.
- **Existing_variation and CLIN_SIG** describe the ALT, not the call: a
  `0/0` record names and classifies its ALTs as a called one does.
  `Existing_variation` is the ALT's one name (above), on every record and
  at every genotype. Only the ClinVar finding, in the report and
  `ALLELIX_CLINVAR`, keeps its row label (2.7.1's row rule), so the two can
  differ: `rs334` written on `T>C`, where ClinVar's `T>C` row carries
  another rsID, has `rs334` in CSQ and its finding under the row's rsID.
  CLIN_SIG is
  ClinVar's aggregate classification of the ALT in VEP's lower-case terms
  (`pathogenic&likely_pathogenic`), else each row's own. ClinVar's rows are
  matched as the analysis matches them, the ALT as written or trimmed
  (ADR-0047), so a record with a ClinVar finding in the report carries the
  same CLIN_SIG in its `CSQ`.
- **gnomAD, CADD and AlphaMissense** are looked up by the GRCh38 key the
  analysis uses (ADR-0040): a GRCh38 record's own position, a GRCh37 record's
  through the cross-build identity table. On GRCh37 only the records that
  table translates (the rsIDs the annotators hold) get values; the others
  have these fields empty. A source switched off (CADD, by default) leaves
  its fields empty. `gnomADe_AF` and the seven group frequencies are gnomAD
  v4.1 exomes'; `MAX_AF` and `MAX_AF_POPS` are its highest group. gnomAD's
  MID, AMI and REMAINING groups are not in the cache, so they are not
  declared. The AlphaMissense fields are written only on the entry whose
  transcript is the score's (versions aside).
- **Mitochondria.** MT entries need the rCRS: a file whose chrM is hg19's
  16,571 bases gets no MT entry, and its MT records are counted in the
  `MtNotRcrs` field of `##ALLELIX_CSQ_STATS` and on the console.
- **Counts.** One header line,
  `##ALLELIX_CSQ_STATS=<RecordsWithCSQ=...,RefMismatches=...,HgvsWindow=...,MtNotRcrs=...>`,
  counts the records with a `CSQ`, those whose REF is not the cached
  reference, those with an `hgvs_window` entry, and the MT records left out;
  each count is written with 12 digits, zero-padded, as the line is filled
  in once every record is read. The console prints the same counts.
- **Re-annotation.** An earlier Allelix `CSQ` (declared as "Consequence
  annotations from Allelix") is replaced; only a `CSQ` the header declares
  so is Allelix's. Any other `CSQ` in the input is another tool's, whether
  the header declares it or a data line only carries it: it is kept
  exactly, and Allelix's is then written as `ALLELIX_CSQ`, with the same
  Format.

The JSON report gives each finding the gene effect of its own ALT in
`consequence`: the entry on its gene's main transcript (MANE Select, or the
MT transcript), with the gene's other entries in `other_entries`. It comes
from the finding's own gene only (each gene its `gene` field names, split on
`,`, `;` or `|`, trimmed, in order, each once; the GWAS Catalog lists mapped
genes with commas, such as `APOE, TOMM40`, and an intergenic label such as
`A - B`, with spaces around the dash, names no gene, while a symbol with a
dash of its own, such as `HLA-DRB1`, is kept), so it is `null` when that
gene has no kept transcript holding the ALT, even where another gene's
transcript does; that transcript is in `CSQ`, under its own gene. Up- and
downstream entries are in `CSQ` only.
`input.consequence` names the gene map and counts the findings' ALTs:
those looked up, those with at least one finding that got an effect from
its own gene (`with_consequence`), those inside a gene the cache spans with
at least one finding that got none, though another gene's kept transcript
may hold the ALT (`no_mane_transcript`; one ALT can be in both; an ALT
outside every gene span is intergenic and not counted, even where the
finding names a gene), those with an
`hgvs_window` entry, those whose REF is not the reference, and the MT ones
not on the rCRS (`mt_not_rcrs`). These are counts of unique finding ALTs, not
records: the JSON report is written before the annotated VCF, whose record
counts are in its `##ALLELIX_CSQ_STATS` line. A file whose chrM is not the
rCRS gives no MT findings, since its MT records are not analyzed, so
`mt_not_rcrs` stays 0 for it; those records are counted in the annotated
VCF's `MtNotRcrs` and on the console. `input.consequence` is `null` when the
caches for the build are not installed, and the sources list says so.

`--diff` compares a finding's gene effect (its terms and HGVSp) only where
both reports have one, and a difference makes it a changed finding. Where
one report has none (an earlier report, or one run without the transcript
caches), the effect is not compared, and the diff says so once: "Gene
effects not compared for N findings: one report has none."

## Imputed VCFs

A VCF written by an imputation tool holds mostly genotypes filled in from
a reference panel, not measured. Allelix labels such a file imputed in
every report (JSON `input.method` is `vcf-imputed`), with the caution that
rare variants are the least reliable imputed calls. It decides from the
header alone, never from the values. A file is imputed when its header
declares one of these fields:

- `##INFO` `IMPUTED`, `TYPED` or `R2` (Minimac);
- `##INFO` `DR2` or `IMP` (Beagle);
- `##FORMAT` `DS`, the dosage (Minimac, Beagle, GLIMPSE), or `HS`
  (GLIMPSE).

A `##FORMAT` `GP` alone does not count, because a variant caller can add
it. Neither does GATK's `##INFO` `DS`, which means "downsampled". Genes for
Good's imputed VCF declares none of these fields; it is recognised as
described under [Genes for Good](#genes-for-good).

## Sequencing.com (30x whole genome)

A 30x whole-genome order delivers three VCF files. Use the first one:

| File | Contents | Use with Allelix |
|---|---|---|
| `…snp-indel.genome.vcf.gz` | The genotypes: SNVs and small indels, as a gVCF with reference blocks. Typically 150–300 MB compressed. | **Yes.** |
| `…sv.vcf.gz` | Structural variants, written as symbolic alleles (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`) and breakends. | No |
| `…cnv.vcf.gz` | Copy-number calls, written as symbolic alleles. | No |

The genotype file is DRAGEN germline output with a header that
Sequencing.com rewrites. The start of the header looks like this:

```
##fileformat=VCFv4.2
##fileDate=January-01-2000 at 00:00 UTC
##source=Sequencing.com (30x WGS)
##dataSourceType=WGS
##dataAnalysisProvider=Sequencing.com
```

What Allelix does:

- **The `snp-indel.genome.vcf.gz` file** is read as a gVCF. The variant
  caller's FILTER, the sample's FT and genotype quality are honoured. Reference blocks with
  low quality or no reads count as no-calls at high-value positions. See
  the VCF row of the README format table.
- **The SV and CNV files** contain only records Allelix does not annotate.
  `allelix analyze` stops with an error that names the
  `snp-indel.genome.vcf.gz` file, instead of producing an empty report.
- **File size.** The genotype file is too large for most upload forms. Run
  Allelix locally (`pip install allelix`, then `allelix analyze
  file.snp-indel.genome.vcf.gz`); it handles the full file in minutes on a
  laptop.

## MyHeritage

MyHeritage offers two kinds of raw data export. Both are the same CSV
with a header line (`RSID,CHROMOSOME,POSITION,RESULT`) and one genotype
per row. They differ in how the genotypes were produced and in their
preamble.

### Array export (kits processed before 2026)

Genotypes from a genotyping array. The preamble is a few comment lines
that name MyHeritage, for example:

```
# MyHeritage DNA raw data.
# For each SNP, we provide the identifier, chromosome number, base pair position and genotype.
# The genotype is reported on the forward (+) strand with respect to the human reference build 37.
RSID,CHROMOSOME,POSITION,RESULT
```

Allelix reads the "human reference build 37" sentence as the file's build
label (also when a spreadsheet stripped its `#`), and checks it against the
positions of well-known SNPs across the whole file (ADR-0044).

If the file was opened in a spreadsheet and saved again, it still works.
Allelix recognises all of these re-save changes:

- every row padded with trailing commas (`"rs4477212","1","82154","AA",,,`);
- an emptied first row (`,,,`) pushing the MyHeritage line down;
- comment lines that lost their `#`;
- a tab-delimited "save as text" copy.

### Low-pass whole genome sequencing (kits processed from January 2026)

MyHeritage now sequences kits at about 2x coverage and fills in the rest
by imputation. **The genotypes in this export are imputed**, not read
directly at each position. The file starts with a `##` preamble:

```
##fileformat=MyHeritage
##format=MHv1.0
##method=Low-pass Whole Genome Sequencing
##timestamp=2000-01-01 00:00:00 UTC
##reference=build37
RSID,CHROMOSOME,POSITION,RESULT
```

What Allelix does with it:

- **`##method`**: reports the input as "low-pass whole genome sequencing
  (about 2x coverage); genotypes are imputed" in the HTML report, the
  terminal output and the JSON `input.method` field (`low-pass-wgs-imputed`).
  The HTML report's array caveat is replaced by an imputation caveat.
  Imputation is accurate for common variants and least reliable for rare
  ones, so confirm any finding by direct genotyping before acting on it.
- **`##reference=build37`**: an explicit header build (GRCh37). It is the
  file's label in the build decision; confident position evidence can still
  override it, and contradicting tentative evidence stops the run (ADR-0044).
- **Not in the file:** Y-chromosome and mitochondrial genotypes. The X
  chromosome is included.

Only the CSV can be downloaded at present; a sequencing data file (CRAM)
has been announced but is not available.

### Keep the preamble

Keep the comment lines at the top of a MyHeritage file. Without them,
nothing in the file says MyHeritage: the header line and rows are laid out
exactly as in a Family Tree DNA file, so Allelix reads the file as Family
Tree DNA (the CSV layout, or the tab-delimited "Illumina raw" layout for a
tab-delimited copy). The genotypes are read the same way, but a low-pass export
loses its `##method` line, so the report no longer says the genotypes are
imputed, and the build the preamble states is lost with it.

## 23andMe

A tab-delimited text file: a comment block, then one genotype per row
(`rsid`, `chromosome`, `position`, `genotype`). Allelix recognises the file
by its banner line, `# This data file generated by 23andMe` or, in v5
exports from June 2026, `# This data file is generated by 23andMe.`

A file re-saved by a spreadsheet is read too: rows separated by spaces or
by commas instead of tabs, fields in quotes, comment lines padded with
commas or quoted. Keep the original download if you can; a spreadsheet
can change values it thinks are numbers or dates.

Current v5 exports start with three identification lines before the banner
(values replaced with placeholders here):

```
# file_id: 00000000-0000-0000-0000-000000000000
# signature: <64 hex characters>
# timestamp: 2026-01-01 00:00:00
#
# This data file is generated by 23andMe.
```

The banner does not have to be the first line; Allelix looks for it in the
first 50 comment lines. A file with the banner removed is not recognised
as 23andMe.

A row with no tab is split on commas as CSV; a row with neither tabs nor
commas is split on spaces, so a file that a text editor or spreadsheet
re-saved with spaces between the columns still reads.

### `D` and `I` calls

23andMe writes an indel call as letters, not bases: `D` for a deletion
and `I` for an insertion (`DD`, `DI`, `II`; AncestryDNA writes the two
alleles in separate columns). Allelix does not interpret these calls,
including those at known disease variants such as BRCA1 5382insC, BRCA2
6174delT and CFTR F508del. Allelix has found no published specification
of which allele `D` and `I` stand for at each probe, and has no sample
with a confirmed genotype to check one against. One exception: in a file
the 23andMe parser read, a `D`/`I` call at a 23andMe `i` probe is matched
to SNPedia's page for that probe, which is written for 23andMe's own probe
and says which indel the call names (ADR-0070, 2.6.1). A `D`/`I` call at a
high-value rsID, or at one ClinVar classifies Pathogenic or Likely
pathogenic, is named in the report as not checked: gene, variant name,
rsID and call, in JSON `high_value_unchecked` (reason `di_call`), and
counted under the `report_warnings` code `di_calls_not_checked`, whose
count is the number of `D`/`I` calls listed in JSON `high_value_unchecked`
(reason `di_call`), those named at vendor probes and by position below
included (since 2.6.1); `input.probe_classes`
`di_calls_at_plp_rsids` counts only the calls at Pathogenic or Likely
pathogenic rsIDs. So is a
call at a vendor probe without an rsID (23andMe `i…`), `D`/`I` or bases,
where ClinVar classifies the variant at the probe's position as Pathogenic
or Likely pathogenic, named by its probe ID and ClinVar's gene (reason
`di_call` or `vendor_probe`): ClinVar does not match a probe to that
variant. So is a `D`/`I` call under an rsID with no Pathogenic or Likely
pathogenic ClinVar row (absent, merged or outdated, or held only as Benign
or VUS). Such a call is named by a Pathogenic or
Likely pathogenic row at its own position, or by such an indel row whose
reference span (its first to last REF base) covers the position or ends
up to five bases before it, however long a deletion: ClinVar writes an indel
left-aligned and a chip may give a later position in a short repeat. An
insertion reaches only its anchor and those five bases. Its line says
which row named it, with that row's gene: a Pathogenic or Likely
pathogenic variant at its position, an indel whose REF span covers the
position, or an indel whose span ends a stated number of bases (one to
five) before it. A call under an rsID ClinVar holds keeps that rsID's own
ClinVar gene, and its line says ClinVar does not classify the rsID itself
as Pathogenic or Likely pathogenic. A vendor probe's call, or one under an
rsID ClinVar does not hold, is named under the naming row's gene. Other `D`/`I` calls are only
counted. Allelix neither confirms nor rules out carrier status for
these variants; that needs clinical testing.

Since 2.6.2 the console and the HTML report name only part of this list,
which on a 23andMe v5 file runs to thousands of sites: a site whose rsID
is on the high-value list (or a vendor probe without an rsID whose exact
`(chromosome, position)` on the active build matches a curated high-value
entry), for any reason, and a call that is not `D`/`I`
where ClinVar classifies the call's own rsID as Pathogenic or Likely
pathogenic. Each other kind of site is one line with its count and why:
`D`/`I` calls at Pathogenic or Likely pathogenic rsIDs, `D`/`I` calls
named by a row at or near their position, `D`/`I` and base calls at vendor
probes, and calls whose alleles no source knows or that name a base their
rsID does not have. `--show-unchecked` lists every site on the console; the HTML report
consolidates routine coverage and data-quality notices (named unchecked sites
grouped once per reason with compact `GENE (rsID)` tags and multi-reason rsIDs
deduplicated, counted roll-up lines, placement/rsID notes, and ClinVar rows
scored down) into a single collapsible drawer below the summary cards while
keeping the full per-site list in a nested collapsed section and reserving
top-of-page warning banners for run/file hazards; the JSON report lists every
site in `high_value_unchecked` (ADR-0051).

## Genes for Good

Genes for Good, a University of Michigan study now closed, gave each
participant a zip of their genotypes. It holds a measured and an imputed
set, each as a VCF and as a "23andMe-style" text file.

The text file has 23andMe's four tab-separated columns (`rsid`,
`chromosome`, `position`, `genotype`) under a comment block written by
PLINK. Allelix recognises it by its first line, which starts
`# Genes for Good v`. Insertions and deletions are written `D` and `I`, and
haploid calls (X and Y in males, and MT) as one letter. Uncalled sites are left
out of the file rather than written as `--`. The header names the
reference build, which the known-SNP positions check like any other label.

The imputed file says "imputed genotype calls" on its first line and has
about 7.7 million rows, against about 550,000 in the measured one. Its
genotypes are mostly not measured, so every report says so and the HTML
replaces the array caveat with a note on imputation.

The download's VCFs are read as VCF, and the imputed one is marked
imputed: its header has a `##Genes_for_Good_version` line and its calls
are phased. A confident `0/0` record is read like the chip's
homozygous-reference call by ClinPGx, SNPedia and the GWAS Catalog, and by
ClinVar where the reference itself carries a ClinVar variant allele (see
Reference calls in VCFs). The
VCFs' header states no build that Allelix reads, so they may need
`--build grch37`. The text file carries every call and states its build,
so it is the one to pass.

## deCODEme

deCODEme, deCODE genetics' consumer service (closed in 2013), delivered
`deCODEme_scan.csv`: no comment block, a column line
`Name,Variation,Chromosome,Position,Strand,YourCode`, then one SNP per
row. Allelix recognises the file by that column line.

`YourCode` is the genotype (`--` for a no-call) and `Strand` says which
strand it is written on. Allelix compares calls on the plus strand, as
every other format writes them, so a `-` row's call is complemented (`TG`
becomes `AC`). Sources keep their own orientation: SNPedia pages say plus,
minus or unknown, and a minus page is complemented before matching. This
was checked on real deCODEme files against real 23andMe exports: minus-strand
calls match only after complementing, plus-strand calls only as given.
`Variation` is written on the same strand as the call, so it is not used.
Chromosome `M` is read as MT.

The file states no build. Its coordinates are Build 36 (GRCh36), which the
known-SNP positions detect, so the run takes the GRCh36 path. ClinPGx
matches by rsID. GWAS Catalog risk alleles and single-base SNPedia
genotypes are not assessed: their alleles cannot be checked against the
strand without GRCh37 or GRCh38 positions, and the report says how many. ClinVar, gnomAD, AlphaMissense and
CADD give nothing (see [grch36-liftover.md](grch36-liftover.md) to lift
the file over first).

## Chip calls at another rsID's ClinVar row

A chip call is matched to its own rsID's ClinVar rows. It is matched to
another rsID's row at the same position only when every called base is
one of its rsID's alleles there. Those alleles come from the rsID
identity table's SNV rows, ClinVar's own rows of the rsID and, for GRCh38
input only, gnomAD's (gnomAD's positions are GRCh38). A call naming a
base outside them (`foreign_alleles`), or whose rsID's alleles no source
knows (`unknown_alleles`), matches no other rsID's row. At a Pathogenic
or Likely pathogenic position it is counted and named in
`high_value_unchecked`. So a call whose rsID only gnomAD knows can get
another rsID's finding on GRCh38 and is named `unknown_alleles` on
GRCh37. When gnomAD was asked only for these alleles, or when GWAS
rare-third-allele pruning queried `gwas_genome_af.sqlite` or `gnomad.sqlite`
(even when `gnomad.sqlite` is not installed), gnomAD is still listed among
the sources used so its ODbL v1.0 attribution appears in JSON, HTML, and
VCF outputs (ADR-0051, ADR-0074).

A call, chip or VCF, whose rsID ClinVar holds only at another position
on the build is not matched to the rows at its own position either (an
explicit reference call, `0/0` or haploid `0`, keeps the rsID its record
names for this; a reference block, or a record whose REF is longer than
one base, names none):
they belong to another variant. Where the call carries the exact allele
of such a row (the reference base included, for a row whose allele the
reference carries), the report counts it in `report_warnings`
(`clinvar_rsid_placed_elsewhere`), as ClinVar's decision whatever the
identity table says, and names it in `high_value_unchecked`
(`placed_elsewhere`) at a high-value rsID or one ClinVar classifies
Pathogenic or Likely pathogenic itself. The decision is ClinVar's only:
it does not change how ClinPGx, SNPedia or the GWAS Catalog match the
call, and says nothing about whether they ran.

## Comparing and extracting VCF calls

`allelix compare first.vcf second.vcf` matches each record by its allele
identity:
- **A named record** (one with an rsID) by its rsID, input REF and the
  complete input ALT field. The two records of a split multi-allelic site
  (`G>A` and `G>T` under one rsID) each meet their own partner, whatever
  the order of the records.
- **An unnamed record** by its chromosome, position, REF and ALT field,
  and only when both files have the same known build.

Each file's build is decided first, as for every command (ADR-0044), and
its records are read through that decision. Mitochondrial records the
decision leaves out (every MT record under an hg19-length chrM; in a
GRCh37 VCF, records named `chrM` or `M` unless that name is declared with
the 16,569 bp length) enter no match, count, concordance or chromosome
breakdown, and the file's notice counts them. A file whose calls were all
left out is not empty: it gets the notice and no eligible calls.

The alleles are trimmed first: REF and every ALT lose the bases they all
share at the end, then at the start, so `CG>CA` and `G>A` are one record.
A gVCF's reference-block ALT (`<NON_REF>`, `<*>`) names no allele and is
left out first, so `A G,<NON_REF>` in a gVCF and `A G` in a plain VCF are
one record. There is no left-alignment. The ALT list is otherwise literal:
reordered lists,
different uncalled alternatives, and a split record against a merged one
(`A` and `T` against `A,T`) are distinct records. Quality-masked and
explicit no-calls keep their original allele identity. No liftover,
allele decomposition or genotype-based ALT inference is performed.

A chip file has no REF or ALT. Its call is compared with the call under
the same rsID in another chip file. Against a VCF, it is compared with the
one record under that rsID whose REF and ALTs hold the call, directly or
on the other strand. When the VCF holds records under that rsID but none
or several of them hold the call, the call is not compared, and `compare`
says how many and why. A chip call whose rsID the VCF does not hold is
counted as only in its own file.

The coverage table separates parsed named/unnamed observations from
eligible unique named/unnamed keys. It labels shared unnamed variants
compared by position and counts omitted unnamed observations per file.
Unknown/different builds or missing input allele identity omit unnamed
calls. Nonempty vendor identifiers remain on the named path; named and
unnamed records do not match one another. Repeated records with the same
identity keep the last observation, so conflicting duplicates of the very
same record can depend on their order. Concordance percentages use shared
eligible keys; no shared keys is displayed without a percentage.

`allelix extract` shows confident reference calls too. An explicit `0/0`
(or `0|0`, ALT `.`) record is shown as `REF/REF`, while a file-declared haploid
call (`0`, `1`, or a 1-letter array call) is shown as its single allele (`REF`
or `ALT`). A gVCF reference block covering the rsID's position is shown as that
site's `REF/REF` (or `REF` when the block's GT is haploid `0`). A
filtered, low-quality or zero-depth record is a no-call. In a VCF without
rsIDs, a no-call (`./.`, haploid `.`) or a half call carrying only REF
(`0/.`) at the rsID's position is shown too, as is a padded record whose
ALT trims to that position (ADR-0061).

A record answers a requested rsID where its ID column holds it (a listed
rsID counts as much as the first), or where it stands at one of the rsID's
placements and carries no other rsID (ADR-0054). A call carrying an ALT
answers only under the name the analysis gives that ALT: a written rsID
the identity table places elsewhere names nothing, so the call shows
nothing under it. A no-call or filtered record answers its own IDs with
`-/-`, even a name the identity table places elsewhere; a reference or
called record answers only names that survive the rejection rules. At a
site written over several records, a record that gives no call of its own
answers the IDs it carries, and a placement only where no call of the site
answers the rsID.

When a file holds several records for one requested rsID, extract shows one,
by the same order with or without an index (ADR-0054):
1. a record at one of the rsID's placements beats one elsewhere, even as a
   no-call; a padded record is at a placement its ALT trims to, and ties
   there with the same call written trimmed. Where the rsID identity table
   places an rsID as a single-base change on the build, the table decides:
   each locus it places the rsID at answers (an indel placement included),
   and a gnomAD placement it does not hold answers nothing. An rsID the
   table places only as indels keeps gnomAD's placements. gnomAD's are read
   on GRCh38 only, so on GRCh37 the identity table's are the placements;
2. among those, or among records at one position where the rsID has no
   placement, a full call beats a half call, and a half call, which keeps
   its known allele, beats a no-call or a rejected record;
3. then the header's contig order, POS and line order.

Indexed `allelix extract` preserves its normal build, sample, quality and
resolution rules. Any requested identifiers not actually found in the
index share one sequential pass, even if a coordinate mapping existed.
Already-found calls, including no-calls, are retained. Unavailable or
ineligible indexes use the normal sequential path. Actual index contigs
are matched through chromosome normalization, including M/MT/chrM/chrMT
and bare/prefixed autosomes; aliases are traversed in index order.

## MyHappyGenes (Tempus)

Tab-delimited, five columns. The header states the build as "37.1", but
real exports have shipped GRCh38 coordinates under that label. Allelix
therefore checks the label against the positions of well-known SNPs across
the whole file: confident positions win, with a warning when they disagree
with the header; weaker evidence against the header stops the run and asks
for `--build` (ADR-0021, ADR-0044).

## rsID and genotype lists

Some services export only each marker's ID and its call, two tab-separated
columns (IYG files, for one):

```
# Comment lines are allowed
rs4477212	AG
rs3094315	C
rs3131972	--
```

The file has no chromosome, position or build. Allelix reads it as this
format only when every one of its first 50 data lines is an ID and a call
(one or two of A, C, G, T, D, I, or a no-call `--`, `-`, `00`, `0`; double
quotes around a field are removed), and at least three of those IDs, and
at least 80% of them, are rsIDs.
Two letters are a diploid call and one letter a haploid call. A column line,
a third column, or rows separated by spaces or commas make it another format.

Each row is placed on **GRCh38** from the rsID identity table (ADR-0069), so
the table must be installed (`allelix db update`); without it the run stops.
`--build grch38` is accepted and any other `--build` stops. A row is placed
at its rsID's locus when exactly one strand reading of its call fits the
site's alleles (REF plus every ALT): as written, or complemented to the
forward strand when only the complement fits. Each row is read on its own.
The report counts the rows placed, those complemented, and those not placed,
by reason:

| Reason | Meaning |
|---|---|
| `not_an_rsid` | the ID is not an rsID |
| `not_in_table` | the identity table holds no single GRCh38 locus for the rsID |
| `palindromic` | an A/T or C/G site: the strand cannot be told |
| `both_fit` | the call and its complement both fit a site with more alleles |
| `no_fit` | neither reading fits |
| `di_call` | a D/I call |

A row that is not placed has no chromosome or position (null in JSON). ClinVar,
gnomAD, AlphaMissense and CADD, which need a position, skip it. ClinPGx,
SNPedia and the GWAS Catalog still look it up by rsID. ClinPGx matches
the call by one reading: as written where all the rsID's ClinPGx
genotypes fit the identity table's alleles at the rsID's one site only as
written, by its complement where they fit only as their complement
(ADR-0035). Where that site evidence is missing or uncertain and one
ClinPGx row meets the call as written and another as its complement,
ClinPGx cannot tell which reading is the person's and reports neither: the
report counts such calls (ClinPGx's `ambiguous_strand_calls`) in
`report_warnings` under the code `clinpgx_ambiguous_strand` (JSON schema
14). That reads the source's alleles, not
the call that placement checked: an AA call at a G/A/T site is not placed
(`both_fit`), yet ClinPGx genotypes CC, CT and TT fit there only as their
complement, so the call matches the TT row as AA and keeps no chromosome
or position. SNPedia's indel and i-ID rows read the call as written. SNPedia's
single-base genotypes and the GWAS Catalog's risk alleles keep their own
strand checks against the identity table's alleles (ADR-0066), and these
check the page or the risk allele, not the whole call that placement
checked. A SNPedia page with a stated orientation is used where that
orientation fits the table's alleles. A page without one, and a risk
allele, are read on the one strand that fits; where both readings fit or
neither does, or the table holds no single locus for the rsID, that source
abstains and counts it in `strand_abstentions`. A GWAS row without a risk
allele takes no strand check. So the reason a row was not placed does not
tell whether these sources report something for it, and an unplaced row is
not counted as an abstention by itself. Without a locus, a call that is
homozygous for the reference is not suppressed either, so findings for
that genotype can appear. A `di_call` row reaches no source: a D/I call is
counted and never interpreted (ADR-0070).

An unplaced row at a high-value rsID, or at an rsID ClinVar classifies as
Pathogenic or Likely pathogenic on GRCh38, is also named in the report as
not checked by ClinVar, with the reason it was not placed: in JSON
`high_value_unchecked` (reason `unplaced`), on the console and in HTML (since
2.6.2 the console and HTML name only some sites; see D and I calls). The
name says only that ClinVar could not check the row; it does not claim the
rsID-keyed sources read it, since they may be switched off. The counts
above are unchanged.

Only `analyze` reads these files.
`stats`, `extract`, `export` and `compare` stop with a message.

Two other layouts without positions (`SNP,Chr,Allele1,Allele2`, and
`SNP_ID`, `Allele1`, `Allele2` columns) are not read.

## GWAS rows that disagree on the odds-raising allele

The GWAS Catalog can hold, for one rsID and trait, odds-raising rows (an
odds ratio above 1) that name different risk alleles. When the cache is
built (`cv:8`), Allelix retains the single most significant row per
`(rsid, risk_allele, trait)` (preserving `risk_allele IS NULL` rows) and
persists per-`(rsid, group_kind, group_value, risk_allele)` odds-raising
(`OR > 1`) source row counts in an auxiliary `gwas_direction_votes` table
(independent of display-row deduplication, where the vote group is the
exact mapped-trait URI or the exact trait text when none is mapped).
`gwas_source_skips` records build-time `other_snp` and `unattributed`
skips only; directional `OR > 1` conflicts are resolved at runtime after
strand and rare third-allele pruning (ADR-0074):

- On resolved biallelic `{REF, ALT}` sites: for each vote group,
  `gwas_direction_votes` counts are summed by resolved forward allele
  (combining plus-strand and complement-strand studies). When two forward
  alleles carry odds-raising votes, only the strict majority forward allele
  is kept; minority rows and tied groups abstain and are counted under
  `strand_abstentions.gwas.forward_conflict`. Rows that do not raise the
  odds (protective `OR < 1`, betas, or rows without a single-base risk
  allele) never vote and are not left out this way.
- On resolved multi-allelic sites (`>= 3` common forward alleles):
  distinct non-REF ALTs carrying `OR > 1` are not suppressed as a
  biallelic `forward_conflict`.
- Post-carrier deduplication: carrier matching runs first. On resolved
  biallelic `{REF, ALT}` sites, carried opposite-allele rows for the
  same trait (e.g. on a `0/1` heterozygote) collapse to the single most
  significant row while keeping `alt` forward-oriented for carrier
  matching and enrichment and preserving the winning study's original
  author-reported effect/CI text (and original reported allele when
  resolved from the complement strand) in `description` (never fabricating
  `1/OR` or `-BETA`), while `0/0` and `1/1` homozygotes keep their carried
  allele's row. Opposite-allele MTAG twins and PheCode parent rollups on
  biallelic heterozygotes align on the unordered `{REF, ALT}` pair in
  `rollup_gwas_duplicates`. On resolved multi-allelic sites (and rows with
  an unspecified risk allele), carried rows and PheCode rollups stay keyed
  by `(rsid, resolved_forward_allele, trait)` (or `""` when unspecified).

A/T and C/G sites still abstain as `palindromic` rather than guessing
strand from allele frequencies.

## GWAS risk alleles at a site with a rare third allele

A GWAS Catalog risk allele is read on the forward strand against the site's
REF and every ALT in the rsID identity table (ADR-0066). At a site with three
or more alleles, an ALT almost nobody carries can be all that makes both
readings fit: at a G/T/A site a T risk allele fits as written and, through the
complement of A, reversed, so the row abstains as `both_fit`. For this reading
only, GWAS sets such an ALT aside when gnomAD measures it below 1 in 1,000
(0.001 itself is not rare), or when gnomAD v4.1 whole genomes cover the site
with sufficient allele number (`site_an`) and do not observe the ALT
(ADR-0074):

- `RareThirdAlleles` consults the `gwas_genome_af.sqlite` companion cache
  (gnomAD v4.1 whole genomes, owned by `GWASCatalogAnnotator`, downloaded
  automatically when gnomAD is enabled and skipped whenever gnomAD is
  disabled per ADR-0067) and falls back to exome-only `gnomad.sqlite` when
  the companion cache is absent or lacks an ALT.
- An ALT is pruned when its `max_group_af` (maximum across `AF_grpmax` and
  all gnomAD ancestry groups, falling back to global `AF` only when all
  group AFs are absent) is strictly below `0.001`, **or** when it is absent
  from both gnomAD genomes and exomes and `site_an` at GRCh38
  `(chrom, pos38, ref38)` meets the chromosome-aware floor:
  - Autosomes and PAR: `AN >= 50,000`
  - Non-PAR `X`: `AN >= 37,500`
  - Non-PAR `Y`: `AN >= 15,000`
  - `MT` and sites with no `site_an` row: abstain (`NO_FREQUENCY` is never
    treated as `AF = 0`).
- Invalid or missing frequencies and disabled gnomAD never set an allele
  aside.
- Only an ALT the call does not carry is set aside, never the identity
  table's REF or the call's own REF (a `1/1` call does not carry its REF,
  and its REF can differ from the table's), and never when that would leave
  fewer than two alleles or an A/T or C/G pair: an A/T or C/G reading
  abstains as before.
- gnomAD is keyed on GRCh38. A GRCh37 site is looked up at the identity
  table's GRCh38 placement of the same rsID, only when there is exactly one
  and every row there has the same REF and ALT on both builds; otherwise
  the site's frequencies are unknown.
- ClinPGx and SNPedia do not read these frequencies; their strand rules are
  unchanged.

## GWAS risk alleles on padded VCF calls

When a VCF record or joined split site carries an SNV beside an insertion,
deletion, or multi-base allele, its REF and carried alleles are written padded
(for example `CGT` with ALTs `TGT,C`, or `CAG` with ALTs `CGG,CA` where the
SNP sits at `POS+1`). For GWAS Catalog matching, each carried allele of a
padded VCF call is projected to the single base it carries at the rsID's SNP
position within the REF span:

- Equal-length alleles (the REF, a padded SNV, or an MNV) give their base at
  that offset.
- Indels are aligned suffix-first, then prefix (matching VCF left-alignment and
  allele trimming): bases in the unchanged prefix or suffix keep their
  reference base (such as an insertion's anchor or right-padding after a
  left-aligned deletion), while bases inside the deleted or replaced span give
  no base and never match a risk allele.
- Spanning deletions (`*`) and missing haplotypes give no base while the other
  carried haplotype is still assessed.
- Strand orientation, palindromic and `both_fit` abstentions, and rare
  third-allele pruning all evaluate against the projected SNP-position bases.
  The resulting finding reports the SNP's own single-base locus and reference
  base for enrichment and dosage counting, and links back to the padded input
  record for `--vcf-out` stamping.
- Array calls (`ref_from_input` false) are never projected against a multi-base
  REF.

## GWAS Catalog p-values (`PVALUE_MLOG`) and per-allele retention (ADR-0074)

The GWAS Catalog loader (`cv:8`) stores each association's `-log10(p)` from
EBI's `PVALUE_MLOG` column (or computed in arbitrary-precision decimal
arithmetic from `P-VALUE` when `PVALUE_MLOG` is absent) alongside `p_value`:

- Extreme associations below IEEE-754 normal range (`p < 1e-308`) keep their
  full significance in `pvalue_mlog` and store `p_value` as `null` rather than
  underflowing to `0.0`. Deduplication, magnitude scoring, PheCode roll-up,
  human-readable descriptions (`p=5.0e-500`), JSON (`pvalue_mlog`, schema
  version `19`), and annotated-VCF `ALLELIX_GWAS` fields all read `pvalue_mlog`
  without underflow.
- Within the GWAS Catalog cache (`cv:8`), rows are retained per
  `(rsID, risk_allele, trait)` rather than collapsing distinct risk alleles on
  one rsID. Runtime direction voting (`OR > 1` majority voting across studies
  sharing an allele and trait) and multi-ALT per-ALT keying ensure that
  multi-allelic sites (for example, `1/2` calls) match each carried ALT to its
  own GWAS risk allele independently.

## gnomAD frequency metrics by clinical direction (ADR-0073)

The gnomAD v4.1 exome cache (`sv:2`) stores global `af`, outbred continental
group maximum `af_popmax` (`INFO/AF_grpmax`), individual ancestry frequencies,
and the 95% lower-bound outbred continental filtering allele frequency
`faf95_max` (`INFO/fafmax_faf95_max`). Missing `fafmax_faf95_max` values
(including all singletons, `AC <= 1`) are stored as `NULL`, never `0.0`.

- **Zero-star ClinVar P/LP common-allele (BA1) demotion (ADR-0052):** uses
  `faf95_max >= 0.05` on ClinVar's allele. A `NULL` `faf95_max` means "not
  common" and never demotes a finding, preventing low-`AN` singletons from
  being suppressed while catching alleles common in a single continental
  ancestry group. One-star-or-better variants (such as *HFE* C282Y and *HBB*
  HbS) remain untouched. `Annotation.clinvar_allele_af` records the
  `faf95_max` value when present.
- **Rarity and plausibility checks (ADR-0041, ADR-0050):** use the point
  outbred frequency `max(af, af_popmax)` (never `faf95_max`), so
  ancestry-enriched variants are not over-flagged and singletons stay assessed
  on their point frequency. Missing gnomAD coverage (`no_frequency`) is never
  treated as `AF = 0.0` in per-variant plausibility classification.
- **Display enrichment:** `allele_frequency` in JSON/HTML and `ALLELIX_GNOMAD_AF`
  in `--vcf-out` continue to report gnomAD's global `af`.

## PLINK export

`allelix export plink` writes `<prefix>.bed`, `<prefix>.bim` and
`<prefix>.fam`, adding the endings to the whole prefix: `-o release.v1`
gives `release.v1.bed`. Without `-o`, the prefix is the input name minus one
genotype-file ending (`.vcf.gz`, `.vcf.bgz`, `.txt`, `.csv`, `.tsv`, `.vcf`,
`.zip` or `.gz`), so `my.genome.txt` gives `my.genome`. Chromosomes are
written as PLINK codes: 23, 24 and 26 for X, Y and MT, and 25 for a call
the input names `25` or `XY` (see [Chromosome names](#chromosome-names)).
A default destination never replaces a file: when `my.genome.bed`, `.bim`
or `.fam` already exists (a link included), the export stops before any
work, names the file and writes nothing; pass `-o` to choose the prefix.
With `-o`, the three files are replaced.

A1/A2 come from the export's own build where it has a pair (on GRCh37, the
gnomAD fallback below can supply one), chosen for each record on its own:
on GRCh37, the rsID identity table's GRCh37 REF/ALT for the record's rsID at
the record's position; on GRCh38, gnomAD's REF/ALT for the record's rsID at
the record's position, preferring a pair that is not A/T or C/G. Two records
with one rsID (split multi-allelic rows, or one rsID at two positions) never
share a pair. A call that carries two ALTs (`1/2`) fits no single pair; when
both its alleles are alleles of the site, it keeps its observed pair through
the fallback coding below. On GRCh37, a
site the identity table has no pair for uses gnomAD's pair when it is not
A/T or C/G and the call fits it as written: gnomAD holds GRCh38 alleles, and
a site GRCh38 writes on the other strand cannot fit, so it is never written
missing for that. Choosing the pair reads the call as written. Every other
site keeps the fallback coding (a homozygous call is written with A2 `0`);
the console counts the sites coded from the identity table, from gnomAD and
with the fallback. Other builds always use the fallback.

Against the chosen pair, a call is coded by the one strand reading that
fits it (ADR-0066):

- At a pair that is not A/T or C/G, the call is coded as written when its
  alleles are the pair's. A chip call is coded by its complement when only
  the complement's are (an array probe reported on the minus strand: `CC`
  at a G/A site is coded `GG`), and the console counts the calls coded by
  their complement. A VCF call is already on the forward strand, so it is
  never read by its complement: `T/T` at an A/G site is exported as
  missing, not as `A/A`. A call that fits no reading is exported as missing
  and counted.
- At an A/T or C/G pair the strand cannot be told: a call that fits as
  written keeps the fallback coding, and any other call is exported as
  missing and counted.

A third allele the pair does not list (for example G>C at a G/A site, called
on the minus strand) would be coded as its complement in a chip file; that
is the accepted risk of reading minus-strand probes.

SNV spanning-deletion calls (`ALT/*`, `star_half`) are exported with their
`(ref, carried)` allele pair (matching a cached pair when it fits, otherwise
falling back to the record's `(ref, carried)` pair) and written as a missing
genotype (`0b01`) in `.bed` so downstream PLINK tools do not misread a deleted
haplotype as homozygous.

A variant without an rsID gets the ID `chr:pos:ref:alt` from the input (the
chromosome named as 2.6.2 named it for that format; see
[Chromosome names](#chromosome-names)), with `.` for an unknown part and
`:2`, `:3` and so on when that ID is already taken by an ID the input
supplies or an earlier generated one; the console says how many. An ID the
input supplies is kept, except a written rsID the identity table places
elsewhere: that record's row takes its ALT's name, or the generated ID where
it has none. A merged `1/2` row whose two called ALTs have different names
also gets the generated ID, even when the input supplies an rsID.

## Output file safety

JSON/HTML reports, annotated VCF and PLINK exports reject destinations that
alias a file the run reads: the input, and for `analyze` the `--diff`
baseline and the `--filter-file`. Writers allocate unique owned temporary
files; unrelated old temp files survive both successful and failed writes.

Two outputs of one run never name the same file. `analyze` refuses an
`--output` and a `--vcf-out` that resolve to one file, and `export plink`
refuses a prefix whose `.bed`, `.bim` and `.fam` are not three files. That
covers the same path spelled two ways, a symlink (even a dangling one), a
linked parent folder and a hardlink. The check runs before any work starts,
and nothing is written.

A new report, annotated VCF or PLINK file is created `0600`, whatever the
umask (2.7.0); an existing report or PLINK file keeps its mode. When
`--output` names a symlink to an existing file, atomic replacement replaces
the symlink itself with a regular file (leaving the target's bytes
untouched) and inherits the target's ordinary permission bits. `--vcf-out`
never replaces an existing file or link, a dangling one included: the run
stops instead, and since 2.7.0 that holds for a name created at any time
during the run too (the annotated VCF is committed with a hard link, which
fails if the name is taken). On a file system without hard links (FAT,
exFAT, some network shares) `--vcf-out` stops with an error instead of
risking another program's file; write to a local disk and move the file.
Since 2.7.1 that is found at start-up, by a test link in the destination's
folder, before any database update or analysis.

Output content and format are unchanged. VCF remains streamed with UTF-8/LF;
PLINK retains its existing bytes and order. Publication is atomic per file,
with all PLINK content staged and closed before its first replacement. A
later PLINK replacement failure can leave a mix of complete new files and
unchanged prior files. See [ADR-0056](adr/0056-input-output-file-safety.md).

## Built-in Reference Gene Lists (`--panel`) & Source Selection (`--only`)

`analyze --panel <name>` filters findings to a packaged informational reference
gene list using the same gene-filter path as `--filter-file`:

- `acmg-sf`: ACMG SF v3.3 informational reference gene list (84 HGNC genes, tracked by NCBI ClinVar).
- `methylation`: one-carbon, folate, and methylation pathway reference gene list (34 HGNC genes).

`--panel` and `--filter-file` are mutually exclusive. When `--panel` is active,
JSON reports record the panel metadata under `filters.panel` (JSON schema 19;
`null` otherwise), and unchecked/no-call notices remain transparently visible.
Full HTML reports also provide an interactive `ACMG SF gene list` filter toggle
chip. This is an informational reference gene-list filter only — absence of
findings does not indicate a normal result or full gene coverage.

`analyze --only <source>` restricts emitted findings to one or more primary
sources (`clinvar`, `clinpgx`, `gwas`, `snpedia`; repeatable or comma-separated;
`pharmgkb` is accepted as an alias and normalized to `clinpgx`), recorded under
`filters.only` (sorted deduplicated canonical list, or `null` when `--only` is
not passed). Non-dependency omitted sources are skipped during cache prep,
auto-refresh, and startup readiness, and the run stops before parsing or writing
output if none of the requested `--only` source(s) are ready. Supporting
dependencies (ClinVar reference-allele resolution, rsID-less VCF recovery, gVCF
interior reference-block assessment, and `--vcf-out` `CSQ` `CLIN_SIG`) remain
active when installed, while omitted primary sources are disclosed as
`state: "skipped"`, `reason: "excluded"` in `sources[]` and
`##ALLELIX_SkippedSources` (triggering `clinvar_skipped` when ClinVar is
omitted, without triggering `source_dependency_unavailable`). When an omitted
source is also disabled in `config.toml` or excluded under
`license.commercial = true`, the stronger `disabled` / `license` reason takes
precedence over `excluded`. When `--diff` compares two runs with differing or
disjoint `--only` scopes (including unrestricted v1–v18 baselines), only their
common primary sources are compared and an explicit scope note is recorded.

## Same-Gene Multiple Heterozygous Findings (`same_gene_het_groups`)

JSON reports (schema 19), HTML reports, and terminal output surface a
`same_gene_het_groups` summary whenever two or more distinct qualifying
heterozygous ClinVar Pathogenic or Likely pathogenic findings fall in the same
gene (evaluated strictly after ClinVar aggregate-conflict and zero-star BA1
common-allele score-down rules; haploid and ordinary unknown half-call records
are excluded, while hemizygous-over-deletion `ALT/*` records participate and
preserve VCF phasing when present):

- `in_trans`: phased VCF diploid genotypes (`|`) sharing an explicit identical
  integer `PS` (phase set) that place carried variants on opposite haplotypes.
- `in_cis`: phased VCF diploid genotypes (`|`) sharing one explicit identical
  integer `PS` that place all carried variants in the group on the same
  haplotype.
- `unknown`: all unphased genotypes (`/`), array inputs, or phased VCF calls
  with missing (`.`), non-integer, or distinct `PS` values. Missing `PS` values
  are never conflated across loci.

## JSON Report Schema (`v19`) & Stability Policy

JSON reports emit `schema_version` `"19"` (validated against
`allelix/data/report_schema_v19.json` with strict `additionalProperties: false`
on top-level and structured objects). Key v19 contract fields include:

- `sources[].origin` (`"builtin"` or `"plugin"`)
- `filters.only` (`string[] | null`) and `filters.panel`
- `annotations[].single_submitter_common_allele` and `imputed_rare_call` booleans
- `annotations[].zygosity` including `"hemizygous_deletion"` for `ALT/*` spanning deletions
- `input.unplaced_contig_calls`, `input.vcf_quality.gvcf_block_target_calls`, and
  `input.vcf_quality.gvcf_block_low_quality_targets`

Throughout Allelix `3.x`, JSON report schema changes are strictly additive with
monotonic integer `schema_version` bumps; no existing field is removed or
retyped, and `analyze --diff` reads `v1` through `v19` baselines seamlessly.

## Machine-Readable Progress & Packaged JSON Schema (`--progress-json`, `allelix schema`)

- `allelix schema` prints the packaged JSON Schema for JSON reports
  (`schema_version` 19) to stdout; `allelix schema --progress-events` prints
  the JSON Schema for `--progress-json` NDJSON stderr events. Both are strictly
  read-only and require no databases or network access.
- Passing `--progress-json` to `analyze`, `stats`, or `db update` emits
  throttled single-line JSON stage
  events (`event`, `stage`, `status`, `percent`, `current`, `total`, `message`,
  `ts`) strictly to `stderr` while keeping `stdout` clean and suppressing
  plain-text stderr parser warnings. Fatal CLI errors emit a structured
  `status: "error"` event to `stderr` before exiting non-zero. Under
  `db update --cadd --progress-json`, interactive prompts are disabled: pass
  `--accept-cadd-license` (or set `license.cadd = true` for a commercial
  license) to confirm UW CoMotion CADD terms non-interactively.

## Branded Zero-Truncation Printable HTML Summary

HTML reports include a collapsible **Printable Summary** block and dedicated
`@media print` styling that hides interactive chrome, renders an offline inline
SVG Allelix header and repeating non-diagnostic header/footer disclaimers via a
semantic `<table class="print-page-frame">` (`<thead>`/`<tfoot>`, never
`position: fixed`), and formats in ink-friendly black-on-white. When printed or
saved to PDF, it expands automatically to summarize all un-capped ClinVar
Pathogenic / Likely pathogenic entries with at least 2 review stars (gene, MANE
transcript & HGVS, build & coordinates, rsID, genotype, ClinVar ID
(`VariationID`) with review stars, and gnomAD AF/FAF95), same-gene multiple
heterozygous groups with explicit phase status, ClinPGx Level 1A/1B reference
entries, and high-value unchecked/no-call coverage qualifications — never
truncating or hiding safety disclosures on multi-page printouts.
