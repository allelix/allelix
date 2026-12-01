# ADR-0072: Retire ADR hash-locking and amendment stacking

**Status:** Accepted
**Date:** 2026-11-30
**Supersedes in part:** ADR-0001 (2026-10-30 amendment)

## Context

The 2026-10-30 amendment to ADR-0001 locked released ADR lines behind a SHA-256
manifest (`tests/data/adr_released.json`), enforced by `scripts/adr_lock.py` and
`tests/test_adr_released_lock.py`, and steered clarifications into dated
`## Amendment` sections appended to existing ADRs.

In practice, hash-locking prose adds release-time friction and encourages long
amendment chains on older ADRs while git history already preserves the exact
text of every released tag.

## Decision

Retire the hash-lock manifest, its refresh script, and the amendment-stacking
convention introduced in ADR-0001's 2026-10-30 amendment:

- Remove `scripts/adr_lock.py`, `tests/data/adr_released.json`, and the
  ADR-lock enforcement tests.
- Keep recording genuine architectural, schema, and clinical-scoring decisions
  as short ADRs in `docs/adr/`.
- When a decision evolves, write a concise new ADR and update the earlier ADR's
  `Status:` line to `Superseded by ADR-NNNN` (or `Superseded in part by
  ADR-NNNN`) along with its entry in `docs/adr/README.md`, rather than stacking
  new amendment sections onto old ADRs.
- Enforce behavioral and scientific invariants through automated tests and CI,
  not prose hash-locks or verbatim documentation-string pins.

## Consequences

- Existing ADRs remain in `docs/adr/` as historical record; git tags and commit
  history remain the immutable record of what each release shipped.
- Releases no longer require a lock-refresh step before tagging.
- `docs/adr/README.md` stays short and legible instead of accumulating
  multi-clause amendment chains.
