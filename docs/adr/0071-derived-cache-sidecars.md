# ADR-0071: Derived key sidecars beside a cache

**Status:** Accepted
**Date:** 2026-11-19
**Builds on:** ADR-0006 (cache location), ADR-0028 (local version tag), ADR-0040 (rsID identity table), ADR-0048 (the update step)

## Context

Some answers that every run needs are read whole from a cache, at a fixed
cost per run:

- the sites where a build's reference carries a ClinVar row's allele
  (`reference_carried_sites`), a scan of every ClinVar row, once per VCF
  run;
- the identity table's multi-base rows read trimmed (`_scan_multi_base_rows`),
  about 756,000 rows, once per run that looks up a locus or a
  reference-differing site.

Other lookups go to the database for every call of a batch, though a source
holds a row for few of them. Reading a source's whole key set into memory
during the run does not pay: reading ClinVar's distinct GRCh38 loci takes
tens of seconds.

## Decision

**A derived sidecar file may sit beside a cache.** It holds a fixed answer,
or a complete key set, read from that cache. It is never a source of
findings of its own.

- **Name:** `<cache file name>.keys`, beside the cache, in the cache's data
  directory.
- **Written only by `allelix db update`**, after every cache step, for each
  cache whose sidecar is missing or stale. `analyze` and the other
  analysis commands never write one, including when their update step
  refreshes a cache. A refreshed cache then has a stale sidecar until the
  next `db update`.
- **Stamped against the cache:** the cache's own `database_versions` row
  (`source_url`, `version`, `downloaded_at`, `record_count`,
  `remote_signal`, `local_version_tag`), the cache file's size and its
  modification time in nanoseconds. The stamp is taken before the sidecar
  is read from the cache and again after, and nothing is written if the two
  differ. The file is written beside the cache under a staging name, then
  moved into place.
- **Read with checks:** the format version; the kind, which names the
  version of the sections a release writes (a change to any section's
  query is a new kind); the byte order; every section's length and CRC-32;
  and the stamp against the cache as it is now. If any
  check fails, or the file is missing or unreadable, the reader takes the
  SQL path that the sidecar replaces. A run is the same with or without
  its sidecar; only its speed differs.
- **A key set is complete.** A use that skips the database for a key the
  set lacks may rely on the cache holding no row for that key. A key the
  set holds is looked up exactly as without the sidecar.
- **A fixed answer is the query's own rows, in the order the query gave
  them,** reduced by the same code as without the sidecar.
- **Never downloaded.** A sidecar is derived on the user's machine from a
  cache already there, and its stamp binds it to that cache. Allelix
  publishes none and fetches none. If a sidecar is ever shipped
  prebuilt, it is a download like any other cache: an immutable commit
  URL and an expected SHA-256 checked before use (ADR-0029), and it is
  covered by the class-inventory test.

**Sections in this release:**

- ClinVar, per build: the rows of `reference_carried_sites`'s query; and
  every distinct locus of the cache (the chromosomes, with one sorted
  array of positions). The position queries of resolution, annotation and
  the ClinPGx/SNPedia prefetch skip a position the cache does not hold,
  since its query returns no row; a held position is queried as before.
- Identity: per build, the rows padded before their variant (row id,
  chromosome and trimmed position, in scan order); the rsIDs whose
  padded row trims to different REFs on the two builds; and per build
  every position a row is stored at (the chromosomes, with one sorted
  array of positions). The locus lookups skip a locus no row is stored
  at, since its query returns none; the padded rows are still found at
  every asked locus.

A section a sidecar lacks, from an older format, is read as missing:
that use takes its SQL path.

## Consequences

- The fixed scans leave the run once `db update` has written the sidecars.
- `db clean` removes a sidecar with its cache.
- A cache copied in by hand, or changed outside allelix, has a stale
  sidecar. It reads as missing and the run takes the SQL path.
- Every use is tested both ways, with and without a sidecar, for the same
  output.
