# Allelix Test Data Library

> **Note:** The `real/` and `transcoded/` directories are not committed
> to the repository. They are hosted as GitHub release assets. Run
> `scripts/fetch_testdata.sh` to download them.

Curated test data and frozen regression baselines for parser and annotator
verification.

## What's here

- **`real/`** — CC0 public-domain genotype files from openSNP. Real human
  genomes voluntarily released under [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/).
- **`transcoded/`** — Structural transcodes of `real/23andme/user1190_v5.txt`
  into formats that have no natural user1190 representation in the openSNP
  archive. Same biology, different format envelopes. Provenance documented
  in `transcoded/README.md`.
- **`baselines/`** — Frozen `allelix analyze` output keyed per release.
  Diff against the previous release to detect regressions. Generated with
  `--exclude-snpedia`, so the JSON holds no SNPedia content. The other
  sources' licenses and attributions (see [Licensing](#licensing)) still
  apply.
- **`edge_cases/`** — Files that exercise specific parser quirks (23andMe
  canonical-header check, GRCh36 position detection, MHG/Tempus
  build-mismatch warning, unsupported formats, byte order marks, blank
  first lines, CR-only line endings, VCF half calls and haploid calls).
  Documented in `edge_cases/README.md`.
- **`make_synthetic_chip.py`** — Writes a full-size synthetic chip file in
  23andMe's raw-data format (645,000 rows by default, about the median of
  25 real 23andMe exports). Every genotype is invented; ten of the eleven
  build-detection known-SNP sites sit at their GRCh37 positions (one is left
  out, so the pre-scan reads the whole file), and the other rsIDs come from
  a range dbSNP does not use. The same row count writes the same bytes. It
  times the known-SNP pre-scan on a file of a real chip's size.
- **`databases/`** — Pinned annotator databases. **Gitignored** (~19 GB
  without the optional CADD cache; ~25 GB with it).
  Restore via `allelix db update --data-dir test_data/databases`.

## Directory layout

```
test_data/
├── README.md                  # this file
├── real/                      # genotype files from CC0 openSNP donations
│   ├── mhg/                   # 1 file (user1190 transcoded — see transcoded/README.md)
│   ├── 23andme/               # 6 files (user1190 v5, user1 v1 build-36, +4 extras)
│   ├── ancestrydna/           # 7 files
│   ├── ftdna/                 # 7 files
│   ├── livingdna/             # 1 file (user1190 transcoded)
│   ├── myheritage/            # 1 file (user1190 transcoded)
│   └── vcf/                   # GIAB HG002, 1000 Genomes, VCF mocks
├── transcoded/                # user1190 → AncestryDNA / FTDNA format
├── databases/                 # pinned annotator databases — GITIGNORED
├── baselines/                 # frozen analyze outputs per release
│   ├── v1.0.0/
│   └── v1.1.0/
└── edge_cases/                # files that exercise specific parser quirks
```

The user1190 files in `real/mhg/`, `real/livingdna/`, and `real/myheritage/`
are all structurally transcoded from `real/23andme/user1190_v5.txt`. They
share the same rsIDs, positions, and genotypes — only the format envelope
differs. This is what makes the cross-parser identity test work across 6
formats.

## Licensing

| Source | License | Notes |
|---|---|---|
| openSNP genotype files (real/, transcoded/, and the openSNP files in edge_cases/; the baselines are made from the user1190 files in real/ and transcoded/) | [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/) | Public domain. The other edge_cases/ files are synthetic files made for the tests (see `edge_cases/README.md`). |
| VCFs in real/vcf/ (GIAB HG002, 1000 Genomes) | Public domain (NIST / 1000 Genomes Project) | The VCF mocks there are synthetic. |
| ClinVar (in databases/) | NCBI public domain | Restore via `allelix db update`. |
| dbSNP rsID identity table (`rsid_identity.sqlite`, in databases/) | NCBI public domain | Same. |
| GWAS Catalog (in databases/) | EBI/NHGRI public domain | Same. |
| ClinPGx (formerly PharmGKB; in databases/) | [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) | Attribution required if reports are redistributed. |
| gnomAD (in databases/) | [ODbL](https://opendatacommons.org/licenses/odbl/1-0/) | Attribution required. GRCh38-only enrichment. |
| AlphaMissense (in databases/) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Attribution required. GRCh38-only enrichment. |
| CADD (optional; in databases/) | [CADD license](https://cadd.gs.washington.edu/license) | Non-commercial by default; GRCh38-only enrichment. Not part of the default pinned set. |
| SNPedia (in databases/) | [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/) | Non-commercial only. Baselines here are generated with `--exclude-snpedia` so no SNPedia content reaches `baselines/`. |

## Pinned database versions (for regression testing)

Record the `allelix db status` output next to each new `baselines/<version>/`.

Pinned databases are the constant for regression testing. When a new release
is verified, baselines are generated against THESE databases, not whatever
`allelix db update` pulls today. Database freshness is a separate concern
from code regression. Restore the pinned set via `allelix db update
--data-dir test_data/databases` then drop in the archived files.

## Usage

### Regenerate baselines for a new release

```bash
cd <repo-root>
TD=test_data
DB=$TD/databases
B=$TD/baselines/<new-version>
mkdir -p $B

# --exclude-snpedia keeps the baselines license-clean (SNPedia is non-commercial)
allelix analyze $TD/real/23andme/user1190_v5.txt  --data-dir $DB --no-update --exclude-snpedia --output $B/user1190_23andme_analyze.json
allelix analyze $TD/real/livingdna/user1190.csv   --data-dir $DB --no-update --exclude-snpedia --output $B/user1190_livingdna_analyze.json
allelix analyze $TD/real/myheritage/user1190.csv  --data-dir $DB --no-update --exclude-snpedia --output $B/user1190_myheritage_analyze.json
allelix analyze $TD/real/mhg/user1190.txt         --data-dir $DB --no-update --exclude-snpedia --output $B/user1190_mhg_analyze.json
allelix analyze $TD/transcoded/user1190_as_ancestrydna.txt --data-dir $DB --no-update --exclude-snpedia --output $B/user1190_ancestrydna_analyze.json
allelix analyze $TD/transcoded/user1190_as_ftdna.csv       --data-dir $DB --no-update --exclude-snpedia --output $B/user1190_ftdna_analyze.json
allelix stats   $TD/real/mhg/user1190.txt                                                          > $B/user1190_mhg_stats.txt
```

Diff each JSON against the previous release. Any pathogenic ClinVar hit that
disappears or changes is a regression. New hits get spot-checked. **DO NOT
hardcode rsIDs as a regression set** — the baseline JSON files ARE the
regression set. Diff the full output, not a cherry-picked list.

### Cross-parser identity

user1190 exists in 6 representations across `real/` and `transcoded/`. All
six must give identical annotation sets. The count moves with the databases
(172 each at 2.5.0); identity is the check.

### Edge cases

- `edge_cases/mhg_grch38_with_grch37_header.txt` — synthetic MHG (Tempus)
  fixture with GRCh38 positions but a header claiming `build 37.1`. Exercises
  ADR-0021's auto-detect + mismatch warning path.
- `edge_cases/23andme_lookalike_rejected_by_PA.txt` — synthetic non-23andMe
  file that looks 23andMe-shaped. The v1.1.0 23andMe canonical-header check correctly
  rejects it.
- `edge_cases/23andme_format_from_genes_for_good_service.txt` — Genes for
  Good service exports in 23andMe format. Auto-detect correctly identifies
  it as 23andMe.
- `edge_cases/ftdna_grch36_positions.csv` — FTDNA file with GRCh36
  coordinates and no build line. Its 4/4 GRCh36 vote is confident;
  `allelix analyze` and `allelix stats` both use GRCh36, and `analyze` warns
  that modern position-keyed caches are unavailable (ADR-0025, ADR-0044).
- `edge_cases/unsupported_decodeme.txt` and `unsupported_23andme_exome_vcf.txt`
  — a deCODEme-labelled table without positions (not the layout Allelix
  reads); rejected. The historically named exome file (a
  synthetic GATK HaplotypeCaller-shaped VCF) is now recognized as VCF; its filename predates VCF support and is retained
  for fixture continuity.
- `edge_cases/synthetic_23andme_plain.txt`, `synthetic_23andme_bom.txt` and
  `synthetic_23andme_blank_first_line.txt` — one synthetic 23andMe file in
  three copies; the copy that starts with a byte order mark and the copy
  that starts with a blank line are read like the plain one.
- `edge_cases/synthetic_ancestrydna_lf.txt` and
  `synthetic_ancestrydna_cr_only.txt` — one synthetic AncestryDNA file with
  LF and with CR-only line endings; both are read the same.
- `edge_cases/synthetic_half_calls.vcf` — synthetic GRCh38 VCF with three
  half calls (`./1`, `1/.`, `.|1`); they are read and labelled as half calls.
- `edge_cases/synthetic_haploid_calls.vcf` — synthetic GRCh38 VCF with
  one-number calls on chrX, chrY and chrM; they are shown as Hemizygous.

## Adding new files

- **New parser format** → add representative real files under
  `real/<format>/`. Document provenance in this README.
- **New regression edge case** → add to `edge_cases/` with an entry in
  `edge_cases/README.md` describing what it tests and the expected behavior.
- **New annotator** → add or refresh the `databases/` content (still
  gitignored), then regenerate baselines under a new release subdirectory.
