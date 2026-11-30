# ADR-0063: A call whose locus contradicts its rsID's identity placement reaches no source

**Status:** Accepted
**Date:** 2026-10-29

## Context

A named call (one whose ID is an rsID) can sit at a position other than
the one its rsID has on the analysis build. A stale rsID, coordinates
converted from another build, or a faulty merge can cause this. Through
2.5.2, the sources treated it differently:
- ClinPGx matched by rsID and genotype alone (ADR-0009). ADR-0023 says a
  call outside ClinVar's placement is not suppressed.
- ClinVar, SNPedia and the GWAS Catalog rejected the call or abstained,
  each by its own rule.

So one call could get a pharmacogenomic finding and nothing else, with no
word in the report. The rsID identity table (ADR-0040) knows where each
rsID sits on GRCh37 and GRCh38.

## Decision

- **Contradiction is not absence.** When the identity table places the
  rsID on the analysis build and none of those placements is the call's
  locus, the call contradicts its identity.
  - Absence is never a contradiction: no identity cache, a build the table
    does not cover (GRCh36), an rsID the table does not hold, or an rsID
    with no placement on this build.
  - Any one of several placements is enough.
- **Only base calls against base placements** (decided
  2026-10-29). The check compares a single-base call (one base per allele,
  as written or trimmed) only with the rsID's single-base placements on the
  build (as stored or trimmed). An indel call, a chip D/I call and an
  identity indel row are identity unavailable, never a contradiction:
  their positions legitimately differ by representation and in repeats,
  and ADR-0061 forbids left-alignment. An rsID with only indel rows
  therefore leaves every call unchecked; an indel row beside a base row
  does not excuse a base call that stands at no base placement.
- **The call's locus** is its position as written or its trimmed position
  (a padded record, ADR-0047). A padded call is judged by its single-base
  form (`CG>CA` is `G>A`) whatever its genotype, heterozygous or
  homozygous, phased or not. A padded call that names no ALT (a
  reference-only `0/0` with a multi-base REF) has no single-base form and is
  not checked.
- **One check, before every source.** The pipeline checks each batch's
  named calls before annotation. A contradicting call is given to no
  source: ClinVar, ClinPGx, SNPedia and the GWAS Catalog alike, even when
  a source's own cache agrees with the call's position. Enrichment
  (gnomAD, AlphaMissense, CADD) works on findings, so the call gets none.
  No-calls are not checked, since no source reads them.
- **Counted once per call.** The report warning `identity_locus_conflict`
  counts each such call once, not once per source. It appears in JSON
  `report_warnings`, the terminal and the HTML warnings.

## Real-data counts

On the 2.6 development tree, with and without this change:

| Input | Conflicts, any call | Conflicts, base only | Findings lost |
|---|---|---|---|
| 23andMe v5 (960,613 calls) | 504 (463 D/I, 458 of them within 10 bp) | 40 | 0 |
| 23andMe (960,614 calls) | 514 | 40 | 0 |
| AncestryDNA (701,478 calls) | 2 | 2 | 1 (GWAS) |
| HG002 GRCh37 benchmark | 17 (15 indels in repeats) | 2 | 0 |
| HG002 GRCh38 benchmark | 0 | 0 | 0 |
| 14 more array files from six vendor formats | — | 1 to 103 per file | 1 GWAS finding in each of 7 files, 0 in the others |
| HG002 child gVCF, HG002 GRCh38 chr22 | — | 0 among calls the file names (scan) | not run |

Every row except the last comes from a full analysis, so it counts calls named
by position resolution too. The last row is a scan of the calls as the file names
them, before resolution; calls it would name are not covered. HG00187 has no
detected build and is not checked.

The 8 findings lost across all files come from one rsID: a single-base
array call at a position that none of the rsID's single-base placements
gives. GRCh36 files and files without a detected build are not checked.

A first version that also checked indels rejected 6 findings from two
23andMe D/I calls at rsIDs with only indel identity rows. It also hid most
D/I calls at P/LP rsIDs from the "D/I calls not checked" disclosure (376 to
23 on one file). With base-only checking, the disclosure stays at 376.

## Consequences

ADR-0009's matching and ADR-0023's "not suppressed outside ClinVar's
placement" now apply only to calls their rsID does not contradict. The
call still counts in the file's totals; only its annotations are
withheld. A call without an rsID that position resolution names
(ADR-0061) passes through the same check after resolution, and can
contradict too: ClinVar and gnomAD are resolution providers separate from
the identity table, so a ClinVar row outside the rsID's identity placement
names a call that the identity table then contradicts.

## Amendment 2.6.0 (2026-11-02): a record takes only its own call's findings

A rejected call produced no finding, and its record gets no Allelix finding
field in the annotated VCF either. Before, the writer could stamp it with a
finding of another record at the same CHROM, POS, REF and ALT, because it
was still listed among the records carrying that allele (ADR-0059,
amendment 2026-11-02). Its recovered rsID, if any, is handled as before.

## Amendment 2.8 (2026-11-19): each name of a two-rsID split-site call is checked

A split site's full call whose two ALTs two rsIDs name (ADR-0062, 2.8) is
checked per binding. Each bound name is checked as a call of
its own would be. A name the identity table places on this build, at none
of the call's loci, is rejected, and the rejection is kept on the site:
- nothing looks the rejected name up: it gets no per-rsID view for the
  GWAS Catalog;
- it is counted in `identity_locus_conflict`;
- it is never written: in the annotated VCF its record keeps its own ID, as
  written or as it was without one, and the surviving rsID is never stamped
  on both records, so reading the annotated file finds the same conflict;
- the site still has two names, so ClinPGx and SNPedia, which need one rsID
  to explain the genotype, do not read the call; ClinVar's positional
  findings stay.

The call goes on under its other name. Where both names are placed
elsewhere, the whole call is the conflict, counted once, and no source
reads it, as for any named call. The outcome does not depend on which ALT
is written first: a call with two good names takes the lower-numbered one.

## Amendment 2.8 (2026-11-21): a name found by position is dropped on any split-site call

A split-site call can carry a name the file never wrote: the rsID found for
one of its ALTs alone by position (`bind_alleles`). Such a name, placed by
the identity table on this build at none of the call's loci, is rejected on
any split-site call, whatever its other names: counted in
`position_found_rsid_dropped`, never looked up, never written. The call then goes
on under its other name, or under none, so ClinVar's positional findings for
it stay; each rejected ALT's ClinVar rows are named by ClinVar's own rsID,
never by the call's other name. A merged `G A,C 1/2` with no ID whose only
name is such a name was withheld whole before. A name the file wrote is
still the call's own: where it is placed elsewhere and the call has no other
name, the whole call is the conflict, as for any named call.

## Amendment 2.8 (2026-11-23): a rejected written name cannot name a positional finding

A written rsID that the identity check rejects does not name any finding,
including a ClinVar positional row that carries the same rsID. The finding
stays, with its locus and gene, without that name. A different, valid rsID
from the row may still name its own finding. The rejected written name is
not recovered or stamped. Where the written rsID is rejected only because the table places it
on another ALT of the site, and another name is recovered for the record's ALT, that name
replaces the rejected one in the ID column, and the record's input ID is kept in
`ALLELIX_SOURCE_ID`, so rereading preserves the rejection. A written rsID placed at another
locus makes the record's call the whole-call conflict (the 2026-11-21 and 2026-11-29
amendments): its ID column stays as written.

A name found only by position is different: when the file never wrote the dropped name and the
table places it only on another ALT of the site, ClinVar's own row rsID still names the ALT
(placed at another locus, it is the conflict, the 2026-11-29 amendment). That drop is
counted as `position_found_rsid_dropped`; rejection of a written name stays
`identity_locus_conflict`. Neither name is used for a lookup after rejection.

## Amendment 2.8 (2026-11-28): one identity decision at the end of naming

The 2026-11-23 amendment let ClinVar's own row rsID name its ALT where the identity
table places it elsewhere and the file never wrote it. That stays only for a placement on
another ALT of the same site. A ClinVar own rsID the table places at another locus names
nothing for its ALT, at any site and for a record of one real ALT or several, judged by
the placement itself (step 0), never by which source carried the rsID first. Where nothing
else names the call, the whole call is the identity conflict, as in 2.7.1, counted in
`identity_locus_conflict` (the 2026-11-29 amendment below states when another name saves the call: the first
written or listed rsID the identity check does not reject). `extract` answers no genotype under a name placed at
another locus: where the table places an rsID as a single-base change, those loci decide
over gnomAD's. A no-call or filtered record still answers its own written ID with `-/-`.
`export plink` writes the generated ID for such a name, a site that gives no call
included. An rsID with only indel placements leaves every call unchecked, as ADR-0061 and
this record say.

## Amendment 2.8 (2026-11-29): the conflict belongs to its record

A call is the whole-call conflict, as in 2.7.1, where its record's single written rsID is placed
only at other loci; where every rsID of its ID column, written or listed, is rejected for its
ALT and one of them is placed only at other loci, even where the identity table places another
rsID on the ALT; and where ClinVar's own rsID for the ALT is placed at another locus, unless the
first written or listed rsID the identity check does not reject names the call: ClinVar's own
rsID that is one of the record's rejected written or listed rsIDs makes it the conflict all the
same, and the identity table's placement of another rsID on the ALT does not save it. A name
recovered by position (gnomAD's exact row) placed at another locus makes the call the conflict
only where no other name names it: a written or listed rsID the check does not reject, the
table's placement on the ALT, or ClinVar's own rsID it does not reject. A recovered row that
joins several rsIDs is read by the same list rule: its first rsID not rejected names the call,
and only where none survives is the call the conflict. This holds at any site: a half call, a
call kept whole beside a no-call, and a record of several ALTs. A merged record of several ALTs
is decided per ALT, as its split form: an ALT whose name fails is the conflict on its own,
counted once in `identity_locus_conflict`, and the record's other ALT keeps its name and
findings; the call is still a two-name call, so ClinPGx and SNPedia do not read it. A written or
listed rsID that names another ALT the call carries names that ALT only: it is no rejection of
the call, and it never saves a different ALT whose own name fails, which is then the conflict,
as in the bcftools and vt split forms, which copy the ID column to each record. The record's
identity decision is its split form's: each ALT judged as its own one-ALT record with the same
ID column, by the names that form gives it, its dropped names counted as that form counts them;
the record's ALTs keep the names of a record of several ALTs, which can differ from the split
form's. A call that carries no ALT beside a missing allele (`0/.`, `.|0`) is named, and decided
by the identity guard, as the same record called `0/0`: by the rsID its ID column gives, the
first for a list, never by the chain, so whether it is the conflict, the counters and what
extract answers under an rsID are the 0/0 record's. Its genotype stays a half call (`G/-`) for
every reading of the genotype: the GWAS Catalog, ClinPGx, SNPedia, the reports and `export
plink`. An rsID is foreign to a call only where none of its placements is at the call's locus:
one the table places here on another allele, and at another locus too, is dropped for this ALT
and the call is kept, the drop counted once. The 2026-11-28 amendment's clause that let another
name save such a call, keeping the ClinVar row's own rsID as the finding's label, is withdrawn,
and so is the rule that a call whose every written or listed name is rejected is read unnamed
with no conflict.

Rejection belongs to a source and an ALT: in a split site's exact pair, the record whose ALT
carries such a name is the conflict on its own. Its ALT is named by nothing and read by no
source; its rejected name stays on its binding, marked rejected, so the site is still a
two-name site and ClinPGx and SNPedia do not read the joined call; the other record keeps its
own call and findings. Each such record counts once in `identity_locus_conflict`. A whole-call
conflict names nothing on any surface, CSQ included, and counts no dropped name and no listed
counter.

ClinVar's own rsID that the table places only on another ALT at the same position (with or
without a record of that ALT) still names its ALT on every surface and is written into the ID
column; its position-found binding is dropped and counted once in `position_found_rsid_dropped`,
alone as beside a sibling. Where a written rsID names the call of a record of one real ALT and
ClinVar's own rsID for the ALT is placed at another locus, the finding takes the call's name, as
2.7.1 labels it, and ClinVar's dropped binding is counted the same way. In a record of several
ALTs a finding takes its own ALT's name, never an rsID that belongs to another ALT. In a record
of several ALTs, a row's own rsID that the identity table places at another locus never labels
its finding. Its `export plink` row codes the record's own alleles, never the pair gnomAD or the
table gives that rsID for the other ALT.
