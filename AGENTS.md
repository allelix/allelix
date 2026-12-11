# AGENTS.md — Allelix

Engineering and scientific rules for humans and AI agents working on Allelix (`allelix/`, `tests/`, `scripts/`, `docs/`).

## What Allelix Is
An offline-first, privacy-preserving genotype and clinical variant analysis toolkit (`AGPL-3.0-or-later`). User DNA stays local; interpretation spans consumer arrays, VCFs, and gVCFs across ClinVar, ClinPGx/CPIC, GWAS Catalog, SNPedia, gnomAD, AlphaMissense, CADD, dbSNP rsID identity, and MANE transcripts.

## Verification Loops & Commands
Scale verification to the blast radius of your change:
- **Targeted inner loop (~1–2 s):** `pytest tests/test_<topic>.py`
  Keep single-file runs instant and 100% offline. Never bake global `--cov-fail-under`, full-suite collection, or network fetches into targeted runs.
- **Scoped local check (< 1–2 min):**
  `pytest <affected_test_files> -n auto && ruff check . && ruff format --check . && mypy allelix`
  Run on every iteration. Prefer real in-memory/temp SQLite databases and synthetic fixtures over brittle mocks, so SQL query plans, SQLite parameter limits (`<= 999`), and schema constraints are exercised honestly.
- **Full fast-tier gate (~2–3 min on 6 cores; mandatory before review handoff, merge, and CI):**
  `pytest -m "not slow and not integration and not bundle" -n auto --cov=allelix --cov-branch --cov-fail-under=92.5 -rs`
  Must exit **0 failed, 0 skipped** on the exact `HEAD` commit **before** declaring a branch or release candidate ready for review or release. Targeted test runs and golden-file checks are inner-loop tools only — never a substitute for the full fast-tier gate. Keep new tests parametrized and lightweight so suite runtime trends down, not up.
- **Heavy / external / real-data suites (explicit opt-in only):**
  `pytest -m slow`, `pytest -m integration` (requires `plink2` / local caches), and `pytest -m bundle` (`test_data/real` via `scripts/fetch_testdata.sh`). Default `pytest` runs must **never** make live network calls (EBI, NCBI, HuggingFace) or read `~/.local/share/allelix/` user caches unless explicitly opted in.

---

## Clinical, Privacy & Security Invariants (Non-Negotiable)

1. **No new real-genome data in git:**
   - Commit real genotype data, real file names, or outputs derived from a real genome only when that data is already public under a license that permits redistribution: GIAB reference samples, or genomes their owners published under CC0, such as openSNP uploads. Never add data that is not already public. All other test fixtures are synthetic.
2. **Clinical surfacing is fail-open (fail-visible):**
   - Suppressing a true pathogenic variant (false negative) is far worse than showing a noisy finding (false positive). Whenever strand orientation, cross-build placement, zygosity, or population coverage is missing or ambiguous, **surface or warn; never silently drop or score down a potential pathogenic finding**.
   - Preserve the conservative [ADR-0052](docs/adr/0052-zero-star-plp-on-a-common-allele.md) BA1 guardrails: only zero-star ClinVar P/LP claims with unambiguous allele identity may be scored down on high allele frequency, so 1-star-or-better founder and exception variants such as *HFE* C282Y and *HBB* HbS stay visible.
   - Base **common-allele** (BA1) thresholds on **gnomAD outbred continental `FAF95`** (`fafmax_faf95_max`, whose 95% lower confidence bound guards against both global-AF ancestry dilution and low-`AN` sampling noise), base **rarity/plausibility** checks on point outbred frequency (`max(af, af_grpmax)`), and **never treat `NO_FREQUENCY` as `AF = 0`** (missing exome or rsID cache coverage says nothing about rarity).
3. **Scientific & format contracts:**
   - **Format contract:** [docs/formats.md](docs/formats.md) is the authoritative behavioral contract: what each input means and what each output says. Keep code and `docs/formats.md` in lockstep in the same PR.
   - **Gene-effect oracle:** gene effects follow the pinned Ensembl VEP release (currently 116). Any departure must be justified and documented with real replies from that release.
   - **Changelog discipline:** every user-visible behavioral change, fix, or flag gets its [CHANGELOG.md](CHANGELOG.md) entry in the same PR.
4. **Untrusted inputs & cache integrity are fail-closed:**
   - Remote checksums, zip-expansion bounds (`check_zip_expansion`), unrecovered SQLite journals, atomic cache staging (`allelix/databases/staging.py`), and read-only SQLite connections (`connect_readonly`) fail closed on corruption or tampering.
   - Resumable downloads (`HTTP 206 Partial Content`) must verify `ETag`/`Last-Modified` validator equality and `Content-Range` bounds (`start <= end < total`), failing closed or restarting cleanly from byte 0 on any mismatch.

---

## Core Engineering Standards

### 1. Fix Root Causes at One Canonical Boundary
- **Unified variant ingress:** normalize chromosome naming, forward-strand orientation, padding/allele trimming, and multi-allelic locus representation once, at a shared boundary (`allelix/utils/allele.py` and parser/pipeline ingress). Never diverge across `analyze`, `compare`, `stats`, and `export plink`, and never bolt per-source workarounds or special-case flags onto individual annotators or commands.
- **Quantitative & multi-allelic fidelity:** use exact locus/allele-aware keys in loaders and lookups, so multi-allelic sites never overwrite or conflate distinct alleles. Preserve extreme p-values in `-log10(p)` space (`< 1e-308` must not underflow to IEEE-754 `0.0`), and guard against sign double-negation on effect sizes.
- **Subtract in the same PR:** when a refactor supersedes an internal helper, fallback path, or table, **delete the obsolete internal code in the same PR**, and bump the schema or interpreter versions in `allelix/databases/_versions.py` so existing user SQLite caches re-verify or rebuild safely. Dead code kept alive only by unit tests is a bug.
- **Fast-path differential parity:** any performance fast path that duplicates or short-circuits a general/slow path (e.g., VCF/gVCF parsing, SNV shortcuts, batch lookups) must include a differential parity test feeding both normal and adversarial inputs (`0/0` explicit reference calls with `want_state=False`, degenerate `FT` values like `"PASS;PASS"` / `";"`, near-match `FORMAT` prefixes like `GTT:GQ`, low GQ, spanning deletions) through both paths and asserting exact equality of emitted variants, record state, and quality stats. Golden-file parity on a handful of real genomes is necessary, never sufficient.
- **Complete boundary sweeps & live-code testing:** when adding a sanitization, normalization, or cache-refresh helper (e.g., `display_filename`, `self.close()` before DB swap), grep the entire repository for the old raw expression and convert every user-visible or comparison site in the same PR. Test the code that actually runs at runtime (e.g., execute or verify emitted JS/HTML directly rather than maintaining a dead Python mirror kept alive only by unit tests).

### 2. Honor the ADR Commitment, Without Lock-and-Amendment Friction
- **Decisions get ADRs:** record genuine architectural, schema, and clinical-scoring decisions as short, focused ADRs in `docs/adr/`.
- **Supersede cleanly; do not hash-lock prose:** do **not** lock markdown files behind SHA-256 manifests or stack amendment logs onto old ADRs; git history preserves what every release promised. When a decision evolves, write a concise new ADR and mark the earlier one `Superseded by ADR-XXXX`.
- **Executable invariants & present-tense comments:** enforce rules in automated tests and CI, not manual prose checklists. Write code comments and docstrings in the present tense, explaining *why* an invariant holds, never as a changelog of past versions, RC gates, or reviewer IDs.

### 3. Clean Test Hygiene, Threat Model & Pushback
- Fold regression cases into the relevant domain test file (`tests/test_<domain>.py`) as concise, parametrized tests that fail before the fix and pass after. Never commit verbatim external-review test dumps (`tests/test_outside_review_*.py`) or add per-file `ruff` exemptions in `pyproject.toml` for them.
- **Local-user threat model:** Allelix trusts the local OS user, kernel, and `--data-dir` owner. Concurrency safety covers cooperative Allelix processes (`staging.py` advisory locks + atomic `owned_staging`/`os.replace`) and untrusted remote network/archive/genomic inputs — never an active local co-tenant racing syscalls inside `--data-dir`. Cap automated external review loops at 3 rounds per milestone; escalate any remaining disagreement directly to architectural pushback.
- **Push back before building complexity:** if a prompt or review comment asks to weaken a clinical safety guardrail, introduce heuristic workarounds where a structural primitive belongs, or turn a 15-line boundary fix into a 500-line multi-file patch, **push back directly with concrete evidence before writing code**.

---

## Pre-Release & Independent Review Gate

Before any release candidate is declared `GO` or tagged for public release:
1. **Dev handoff contract:** `HEAD` must already pass the full fast-tier gate (`0 failed, 0 skipped`, `>= 92.5%` branch coverage), `ruff`, `mypy`, `gitleaks` (0 leaks), and `100%` clean commit authorship — verified on that exact SHA, never deferred until after owner sign-off.
2. **Independent review contract:** A reviewer that did not author the diff must audit **100% of changed source files** (no skipped or truncated files, especially parser/pipeline fast paths) and verify the full fast-tier receipt on `HEAD` before issuing a `GO`. A partial-diff check is never a `GO`.
