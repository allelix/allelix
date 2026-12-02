# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""GWAS Catalog association download, parse, and load into SQLite.

EBI/NHGRI publishes the full associations TSV at a stable URL. Public
domain -- no licensing restrictions. One row per study x SNP x trait.
"""

from __future__ import annotations

import contextlib
import csv
import hashlib
import math
import re
import sqlite3
from collections import Counter
from datetime import UTC, datetime
from decimal import Decimal, InvalidOperation
from typing import TYPE_CHECKING, cast

from allelix.databases.loader_utils import publish_cache
from allelix.databases.schema import GWAS_SCHEMA
from allelix.databases.staging import owned_staging

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path


GWAS_CATALOG_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
    "gwas-catalog-associations_ontology-annotated-full.zip"
)
GWAS_DB_FILENAME = "gwas.sqlite"

INSERT_BATCH_SIZE = 5_000

# cv:7 stores PVALUE_MLOG (-log10(p)) so extreme p-values (< 1e-308) preserve
# ranking and display precision without underflowing to IEEE-754 0.0.
_CATEGORIZER_VERSION = 7

# Source rows skipped because their risk allele is not the row's own SNP's:
# the risk field names another rsID, or something that is not an rsID.
# Counted per source release, in ``gwas_source_skips``.
RISK_OTHER_SNP = "other_snp"
RISK_UNATTRIBUTED = "unattributed"
RISK_SKIP_REASONS: tuple[str, ...] = (RISK_OTHER_SNP, RISK_UNATTRIBUTED)

_RSID_RE = re.compile(r"^rs\d+$")

# Source rows left out because other rows for the same variant and trait name
# a different allele as the one raising the odds, and more of them do; on a
# tie at the top, every odds-raising row of the group (`_gwas_records`). An
# allele and its complement are one candidate (`_vote_candidate`, cv:6).
DIRECTION_CONFLICT = "direction_conflict"
SOURCE_SKIP_REASONS: tuple[str, ...] = (*RISK_SKIP_REASONS, DIRECTION_CONFLICT)

_POSITIVE_CI_NUMBER = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?"
_ODDS_RATIO_CI_RE = re.compile(
    rf"^\[\s*{_POSITIVE_CI_NUMBER}\s*(?:-|\u2013)\s*{_POSITIVE_CI_NUMBER}\s*\]$"
)


def _ci_identifies_odds_ratio(ci_text: str | None) -> bool:
    """True only for GWAS Catalog's bare positive ratio-interval shape.

    ``OR or BETA`` combines two incompatible measures. The adjacent
    ``95% CI (TEXT)`` column is the only discriminator the Catalog export
    provides: odds ratios use a bare positive interval such as
    ``[0.95-1.05]``; beta rows carry units or direction text such as
    ``[0.01-0.03] unit increase``. Missing, descriptive, negative, and
    otherwise ambiguous intervals abstain so beta values never receive
    odds-ratio thresholds.
    """
    return ci_text is not None and _ODDS_RATIO_CI_RE.fullmatch(ci_text.strip()) is not None


_REQUIRED_GWAS_COLUMNS = frozenset(
    {
        "rsid",
        "risk_allele",
        "trait",
        "p_value",
        "pvalue_mlog",
        "or_beta",
        "ci_text",
        "gene",
        "study_accession",
        "pubmed_id",
        "risk_allele_frequency",
        "context",
        "mapped_trait_uri",
        "trait_category",
    }
)

_BODY_MEASUREMENT_KW = (
    "body height",
    "body mass",
    "body weight",
    "body fat",
    "body surface",
    "body size",
    "waist circumference",
    "hip circumference",
    "waist-hip",
    "waist hip",
    "trunk fat",
    "arm fat",
    "leg fat",
    "birth weight",
    "birth length",
    "lean body mass",
    "lean mass",
    "bone mineral density",
    "heel bone",
    "grip strength",
    "hand grip",
    "standing height",
    "sitting height",
    "whole body water",
    "body water mass",
    "impedance of whole body",
    "impedance of arm",
    "impedance of leg",
    "impedance of trunk",
    "ukb data field 231",
)

_LIPID_KW = (
    "cholesterol",
    "triglyceride",
    "lipoprotein",
    "apolipoprotein",
    "phospholipids",
    "total lipids",
    "cholesteryl",
    "vldl",
    "fatty acid",
)

_HEMATOLOGICAL_KW = (
    "red blood cell",
    "red cell",
    "white blood cell",
    "hemoglobin",
    "platelet",
    "eosinophil",
    "basophil",
    "lymphocyte",
    "monocyte",
    "neutrophil",
    "hematocrit",
    "mean corpuscular",
    "reticulocyte",
    "blood cell count",
    "blood protein",
    "erythrocyte",
    "granulocyte",
)

_OTHER_MEASUREMENT_KW = (
    "blood pressure",
    "pulse pressure",
    "heart rate",
    "pulse rate",
    "lung function",
    "forced vital capacity",
    "forced expiratory volume",
    "peak expiratory",
    "fev/fvc",
    "telomere length",
    "albumin measurement",
    "creatinine",
    "urate",
    "bilirubin",
    "c-reactive protein",
    "vitamin d",
    "calcium measurement",
    "iron measurement",
    "ferritin",
    "testosterone measurement",
    "cortisol measurement",
    "glomerular filtration",
    "intraocular pressure",
    "corneal",
    "intracranial volume",
    "cortical thickness",
    "homocysteine measurement",
    "pain measurement",
    "electrocardiogra",
    "qt interval",
    "jt interval",
    "aminotransferase",
    "hair color",
    "eye color",
)

_BEHAVIORAL_KW = (
    "educational attainment",
    "intelligence",
    "cognitive function",
    "cognitive performance",
    "smoking",
    "alcohol consumption",
    "coffee consumption",
    "risk taking",
    "well-being",
    "neuroticism",
    "loneliness",
    "subjective well",
    "life satisfaction",
    "number of children",
    "age at first birth",
)

_CANCER_KW = (
    "cancer",
    "carcinoma",
    "neoplasm",
    "tumor",
    "tumour",
    "melanoma",
    "lymphoma",
    "leukemia",
    "leukaemia",
    "myeloma",
    "sarcoma",
    "glioma",
    "glioblastoma",
    "meningioma",
    "neuroblastoma",
)

_DRUG_RESPONSE_KW = (
    "response to",
    "drug response",
    "drug metabolism",
    "warfarin",
    "clopidogrel",
    "metformin",
    "drug-induced",
    "adverse drug",
)

_IMMUNE_KW = (
    "rheumatoid arthritis",
    "lupus",
    "crohn",
    "ulcerative colitis",
    "psoriasis",
    "multiple sclerosis",
    "celiac",
    "coeliac",
    "autoimmune",
    "inflammatory bowel",
    "ankylosing spondylitis",
    "asthma",
    "allergy",
    "allergic",
    "atopic",
)

_CARDIOVASCULAR_KW = (
    "coronary artery disease",
    "coronary heart disease",
    "myocardial infarction",
    "heart failure",
    "atrial fibrillation",
    "stroke",
    "cerebrovascular",
    "aortic",
    "venous thromboembolism",
    "pulmonary embolism",
    "peripheral artery",
    "hypertension",
)

_METABOLIC_KW = (
    "type 2 diabetes",
    "type 1 diabetes",
    "diabetes mellitus",
    "metabolic syndrome",
    "obesity",
    "insulin resistance",
    "glycated hemoglobin",
    "fasting glucose",
    "fasting insulin",
)

_NEUROLOGICAL_KW = (
    "alzheimer",
    "parkinson",
    "epilepsy",
    "seizure",
    "schizophrenia",
    "bipolar disorder",
    "autism",
    "attention deficit",
    "dementia",
    "amyotrophic lateral",
    "huntington",
    "migraine",
    "major depressive disorder",
    "anxiety disorder",
)

_DISEASE_CATCHALL_KW = (
    "disease",
    "disorder",
    "syndrome",
    "deficiency",
    "infection",
    "sepsis",
    "pneumonia",
    "hepatitis",
    "cirrhosis",
    "nephropathy",
    "retinopathy",
    "neuropathy",
    "cardiomyopathy",
    "myopathy",
    "anemia",
    "anaemia",
)


def _is_metabolite_ratio(trait_lc: str) -> bool:
    """True for NMR metabolomics ratio traits (e.g. 'cholesterol-to-phospholipid ratio')."""
    return "-to-" in trait_lc and " ratio" in trait_lc


def _is_uncharacterized_analyte(trait_lc: str) -> bool:
    """True for Nightingale/Metabolon uncharacterized analytes (e.g. 'x-12345 level')."""
    return trait_lc.startswith("x-") and " level" in trait_lc


def classify_gwas_trait(
    mapped_trait: str,
    mapped_trait_uri: str,
    disease_trait: str = "",
) -> str:
    """Classify a GWAS Catalog trait for default report filtering (ADR-0024).

    Keywords are matched against MAPPED_TRAIT + DISEASE/TRAIT combined.
    GWAS Catalog's EFO mapping is inconsistent — UKB data-field rows
    often have empty MAPPED_TRAIT but informative DISEASE/TRAIT (e.g.
    'Impedance of whole body (UKB data field 23106)'). Either field
    populates the substring keyword space.
    """
    trait = f"{mapped_trait} {disease_trait}".lower().strip()
    uri = mapped_trait_uri.lower()

    if "mondo_" in uri:
        return "disease"
    if "oba_" in uri:
        return "other_measurement"

    if _is_metabolite_ratio(trait):
        return "other_measurement"
    if _is_uncharacterized_analyte(trait):
        return "other_measurement"

    if any(kw in trait for kw in _CANCER_KW):
        return "cancer"
    if any(kw in trait for kw in _DRUG_RESPONSE_KW):
        return "drug_response"
    if any(kw in trait for kw in _IMMUNE_KW):
        return "immune"
    if any(kw in trait for kw in _CARDIOVASCULAR_KW):
        return "cardiovascular"
    if any(kw in trait for kw in _METABOLIC_KW):
        return "metabolic"
    if any(kw in trait for kw in _NEUROLOGICAL_KW):
        return "neurological"
    if any(kw in trait for kw in _DISEASE_CATCHALL_KW):
        return "disease"

    if any(kw in trait for kw in _BODY_MEASUREMENT_KW):
        return "body_measurement"
    if any(kw in trait for kw in _LIPID_KW):
        return "lipid_measurement"
    if any(kw in trait for kw in _HEMATOLOGICAL_KW):
        return "hematological_measurement"
    if any(kw in trait for kw in _OTHER_MEASUREMENT_KW):
        return "other_measurement"
    if any(kw in trait for kw in _BEHAVIORAL_KW):
        return "behavioral"

    if "measurement" in trait:
        return "other_measurement"

    return "other"


def schema_is_current(db_path: Path) -> bool:
    """True iff the cache has the expected GWAS schema and categorizer version.

    Checks ``local_version_tag`` for the ``cv:N`` stamp.  Legacy caches
    that still carry the tag inside ``remote_signal`` are migrated by
    ``_stamp_existing_gwas_cache`` before this runs.
    """
    if not db_path.exists():
        return False
    try:
        from allelix.databases.manager import get_database_info

        info = get_database_info(db_path, "gwas")
        if info is None:
            return False
        from allelix.databases.cache_state import connect_readonly

        with contextlib.closing(connect_readonly(db_path)) as conn:
            try:
                cols = {row[1] for row in conn.execute("PRAGMA table_info(gwas_associations)")}
            except sqlite3.DatabaseError:
                return False
            if not _REQUIRED_GWAS_COLUMNS.issubset(cols):
                return False
        tag = info.get("local_version_tag") or ""
        return tag == f"cv:{_CATEGORIZER_VERSION}"
    except sqlite3.DatabaseError:
        return False


def _parse_risk_allele(field: str) -> str | None:
    """Extract single-base risk allele from 'rs123-A' format, or None."""
    if not field or "-" not in field:
        return None
    allele = field.rsplit("-", 1)[-1].strip().upper()
    if len(allele) == 1 and allele in "ACGT":
        return allele
    return None


def _risk_allele_for(snp: str, field: str) -> tuple[str | None, str | None]:
    """``(risk allele, skip reason)`` of a row whose SNP is ``snp``.

    A single-base risk allele belongs to the row only when the text before
    the last ``-`` is the row's own rsID (trimmed, any case). Otherwise the
    row is skipped: ``other_snp`` when that text is another rsID (no merge
    history is available to tell an alias), ``unattributed`` when it is not
    an rsID. A field without a single-base allele keeps no risk allele and
    is not skipped, as before.
    """
    allele = _parse_risk_allele(field)
    if allele is None:
        return None, None
    prefix = field.rsplit("-", 1)[0].strip().lower()
    if prefix == snp.lower():
        return allele, None
    return None, RISK_OTHER_SNP if _RSID_RE.match(prefix) else RISK_UNATTRIBUTED


# Values below 1e-308 approach or cross IEEE-754 float64 underflow and are
# preserved in -log10(p) space (`pvalue_mlog`) with `p_value = None` rather
# than underflowing to 0.0.
_MIN_NORMAL_P = 1e-308
_MAX_NORMAL_MLOG = 308.0


def _safe_float(value: str) -> float | None:
    if not value or value.strip().upper() == "NR":
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


def _parse_gwas_pvalues(p_raw: str, mlog_raw: str) -> tuple[float | None, float | None]:
    """Parse ``(P-VALUE, PVALUE_MLOG)`` into ``(p_value, pvalue_mlog)``.

    Preserves extreme p-values (``< 1e-308``) in ``-log10(p)`` space without
    IEEE-754 underflow to ``0.0``:
    - Uses EBI's ``PVALUE_MLOG`` column when valid and non-negative; otherwise
      computes ``-log10(p)`` from ``P-VALUE`` in arbitrary-precision Decimal
      space.
    - Stores ``p_value = None`` (never ``0.0``) whenever the p-value is zero
      or below ``1e-308``, keeping the exact significance in ``pvalue_mlog``.
    """
    mlog = _safe_float(mlog_raw)
    if mlog is not None and mlog < 0.0:
        mlog = None

    p_dec: Decimal | None = None
    stripped_p = p_raw.strip()
    if stripped_p and stripped_p.upper() != "NR":
        try:
            candidate = Decimal(stripped_p)
        except InvalidOperation:
            candidate = None
        if candidate is not None and candidate.is_finite() and candidate > 0:
            p_dec = candidate

    if mlog is None and p_dec is not None:
        exp = p_dec.adjusted()
        mantissa = float(p_dec.scaleb(-exp))
        mlog = max(0.0, -(math.log10(mantissa) + exp))

    p_value: float | None = None
    if p_dec is not None:
        if mlog is None or mlog <= _MAX_NORMAL_MLOG:
            val = float(p_dec)
            if math.isfinite(val) and val >= _MIN_NORMAL_P:
                p_value = val
    elif (not stripped_p or stripped_p.upper() == "NR") and (
        mlog is not None and mlog <= _MAX_NORMAL_MLOG
    ):
        val = 10.0 ** (-mlog)
        if math.isfinite(val) and val >= _MIN_NORMAL_P:
            p_value = val

    return p_value, mlog


def _is_more_significant(
    mlog: float | None,
    p_value: float | None,
    existing_mlog: float | None,
    existing_p: float | None,
) -> bool:
    """True when the candidate row is strictly more significant than existing."""
    if mlog is not None:
        if existing_mlog is None:
            return True
        return mlog > existing_mlog
    if existing_mlog is not None:
        return False
    return p_value is not None and (existing_p is None or p_value < existing_p)


class GwasRecords:
    """The records of a GWAS Catalog TSV (``iter_gwas_records``), with its skips.

    ``skipped`` counts, by reason, the source rows left out because their
    risk allele is not their own SNP's; it is complete once iteration ends.
    """

    def __init__(self, tsv_path: Path) -> None:
        """Read ``tsv_path`` lazily, as the records are taken."""
        self.skipped: Counter[str] = Counter()
        self._records = _gwas_records(tsv_path, self.skipped)

    def __iter__(self) -> Iterator[dict[str, object]]:
        """The records, once."""
        return self._records

    def __next__(self) -> dict[str, object]:
        """The next record."""
        return next(self._records)


def iter_gwas_records(tsv_path: Path) -> GwasRecords:
    """One record per qualifying row from the GWAS Catalog TSV (``_gwas_records``)."""
    return GwasRecords(tsv_path)


def _gwas_records(tsv_path: Path, skipped: Counter[str]) -> Iterator[dict[str, object]]:
    """Yield one record per qualifying row from the GWAS Catalog TSV.

    Skips multi-SNP haplotypes, rows without traits, and rows where the
    p-value is unparseable. Skips, before the selection below, rows whose
    risk allele belongs to another SNP or to no SNP (`_risk_allele_for`),
    counting each source row by reason in ``skipped``. Then leaves out the
    odds-raising rows (`_raises_odds`) that disagree on the allele
    (`_direction_winners`), counted as ``direction_conflict``; rows that
    do not raise the odds are kept. Deduplicates the rest by (rsid, trait),
    keeping the row with the lowest p-value.

    Two passes over the table: the first counts the votes, the second
    selects. Holding every candidate row until the votes settle added
    about 450 MB at peak on the full catalog; two passes keep the peak of
    one, for about 25 s more load time.

    Not strictly streaming: the (rsid, trait) dedup-on-min-p-value pass
    has to see every row before any (rsid, trait) is final, so the
    intermediate ``best`` dict holds the post-filter row set in memory
    until the input is exhausted. That is acceptable: the
    GWAS Catalog has ~600k post-filter rows, and peak memory stays well
    under a normal-machine budget. Worth revisiting only if the catalog
    grows an order of magnitude.
    """
    winners = _direction_winners(tsv_path, skipped)
    best: dict[tuple[str, str], dict[str, object]] = {}

    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            snp_field = (row.get("SNPS") or "").strip()
            if not _RSID_RE.match(snp_field):
                continue
            trait = (row.get("DISEASE/TRAIT") or "").strip()
            if not trait:
                continue

            p_value, pvalue_mlog = _parse_gwas_pvalues(
                row.get("P-VALUE", ""), row.get("PVALUE_MLOG", "")
            )
            risk_allele, skip = _risk_allele_for(
                snp_field, row.get("STRONGEST SNP-RISK ALLELE") or ""
            )
            if skip is not None:
                skipped[skip] += 1
                continue
            or_beta = _safe_float(row.get("OR or BETA", ""))
            ci_text = (row.get("95% CI (TEXT)") or "").strip() or None
            mapped_trait_uri = (row.get("MAPPED_TRAIT_URI") or "").strip()
            if _raises_odds(risk_allele, or_beta, ci_text) and winners[
                _vote_group(snp_field, mapped_trait_uri, trait)
            ] != _vote_candidate(cast("str", risk_allele)):
                continue
            raf = _safe_float(row.get("RISK ALLELE FREQUENCY", ""))
            gene = (row.get("MAPPED_GENE") or "").strip() or None
            study = (row.get("STUDY ACCESSION") or "").strip() or None
            pubmed = (row.get("PUBMEDID") or "").strip() or None
            context = (row.get("CONTEXT") or "").strip() or None
            mapped_trait = (row.get("MAPPED_TRAIT") or "").strip()
            trait_category = classify_gwas_trait(
                mapped_trait,
                mapped_trait_uri,
                disease_trait=trait,
            )

            key = (snp_field, trait)
            record = {
                "rsid": snp_field,
                "risk_allele": risk_allele,
                "trait": trait,
                "p_value": p_value,
                "pvalue_mlog": pvalue_mlog,
                "or_beta": or_beta,
                "ci_text": ci_text,
                "gene": gene,
                "study_accession": study,
                "pubmed_id": pubmed,
                "risk_allele_frequency": raf,
                "context": context,
                "mapped_trait_uri": mapped_trait_uri or None,
                "trait_category": trait_category,
            }

            existing = best.get(key)
            if existing is None or _is_more_significant(
                pvalue_mlog,
                p_value,
                cast("float | None", existing["pvalue_mlog"]),
                cast("float | None", existing["p_value"]),
            ):
                best[key] = record

    yield from best.values()


def _direction_winners(
    tsv_path: Path, skipped: Counter[str]
) -> dict[tuple[str, str, str], tuple[str, str] | None]:
    """The allele that keeps its odds-raising rows in each vote group; None on a tie.

    A vote group is the rsID with the exact mapped-trait URI string, or the
    exact trait text when the row has no URI (`_vote_group`). Each
    odds-raising source row (`_raises_odds`) that survives the skips of
    `_gwas_records` votes once for its risk allele's candidate
    (`_vote_candidate`): an allele and its complement are one. Only the
    candidate with the most votes keeps its rows; on a tie at the top none
    does. The rows left out are counted in ``skipped`` as
    ``direction_conflict``.
    """
    votes: dict[tuple[str, str, str], Counter[tuple[str, str]]] = {}
    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            snp_field = (row.get("SNPS") or "").strip()
            if not _RSID_RE.match(snp_field):
                continue
            trait = (row.get("DISEASE/TRAIT") or "").strip()
            if not trait:
                continue
            risk_allele, skip = _risk_allele_for(
                snp_field, row.get("STRONGEST SNP-RISK ALLELE") or ""
            )
            if skip is not None or not _raises_odds(
                risk_allele,
                _safe_float(row.get("OR or BETA", "")),
                (row.get("95% CI (TEXT)") or "").strip() or None,
            ):
                continue
            group = _vote_group(snp_field, (row.get("MAPPED_TRAIT_URI") or "").strip(), trait)
            votes.setdefault(group, Counter())[_vote_candidate(cast("str", risk_allele))] += 1

    winners: dict[tuple[str, str, str], tuple[str, str] | None] = {}
    for group, counts in votes.items():
        ranked = counts.most_common(2)
        top = ranked[0][1]
        winner = ranked[0][0] if len(ranked) == 1 or ranked[1][1] < top else None
        winners[group] = winner
        skipped[DIRECTION_CONFLICT] += sum(counts.values()) - (top if winner else 0)
    return winners


# A single base and its complement: one allele, written on either strand.
_STRAND_CLASS = {"A": "AT", "T": "AT", "C": "CG", "G": "CG"}


def _vote_candidate(risk_allele: str) -> tuple[str, str]:
    """What a risk allele votes for: its strand class, ``AT`` or ``CG`` (cv:6).

    At a biallelic site that is not A/T or C/G, an allele and its complement
    are the same forward allele written on the two strands, and the site's
    two forward alleles are in different classes: the vote between classes
    is the vote between forward alleles, with no identity table at build
    time. A/T and C/G sites put both alleles in one class, so their rows
    never count against each other; the annotator abstains there
    (ADR-0066). Any other text votes as itself, in its own namespace, so
    ``AT`` written as a risk allele never stands for the class of ``A``.
    """
    strand_class = _STRAND_CLASS.get(risk_allele)
    return ("class", strand_class) if strand_class else ("exact", risk_allele)


def _vote_group(rsid: str, mapped_trait_uri: str, trait: str) -> tuple[str, str, str]:
    """A row's vote group: the rsID with its exact mapped-trait URI, else its exact trait."""
    return (rsid, "uri", mapped_trait_uri) if mapped_trait_uri else (rsid, "trait", trait)


def _raises_odds(risk_allele: str | None, or_beta: float | None, ci_text: str | None) -> bool:
    """True for a row whose named risk allele has an odds ratio above 1.

    An odds ratio is the value the CI shape identifies as one
    (`_ci_identifies_odds_ratio`); betas, odds ratios at or below 1, and
    rows without a single-base risk allele do not vote.
    """
    return (
        risk_allele is not None
        and or_beta is not None
        and or_beta > 1
        and _ci_identifies_odds_ratio(ci_text)
    )


# Truncation sanity floor for production loads. This guards the count
# returned by iter_gwas_records — i.e. rows AFTER haplotype/no-trait
# filtering and (rsid, trait) dedup, not the raw catalog. EBI curates
# ~625K lead associations (GWAS Catalog, 2025); the loaded count is lower
# than that but still far above this floor. 100K only catches gross
# truncation (a mid-stream download committed as "complete") while staying
# permissive against legitimate upstream drift. Set to 0 from tests so
# synthetic fixtures of any size load cleanly.
GWAS_MIN_ROWS = 100_000


def source_skip_counts(conn: sqlite3.Connection) -> dict[str, int] | None:
    """The source rows the cache's release skipped, by reason; None before 2.7.0.

    ``direction_conflict`` is present only for a cache built with cv:5 or later.

    Read from ``gwas_source_skips``, which ``load_gwas_tsv`` writes with
    every load, so the counts are the cached release's, without its table.
    """
    try:
        rows = conn.execute("SELECT reason, source_rows FROM gwas_source_skips").fetchall()
    except sqlite3.DatabaseError:
        return None
    counts = {reason: int(n) for reason, n in rows}
    result = {reason: counts.get(reason, 0) for reason in RISK_SKIP_REASONS}
    # Counted since cv:5; a cache built before has no row for it.
    if DIRECTION_CONFLICT in counts:
        result[DIRECTION_CONFLICT] = counts[DIRECTION_CONFLICT]
    return result


def gwas_source_hash(tsv_path: Path) -> str:
    """SHA-256 of a GWAS Catalog table's bytes, as stored in ``content_hash``."""
    digest = hashlib.sha256()
    with tsv_path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return f"sha256:{digest.hexdigest()}"


def retained_source_stamp(db_path: Path) -> tuple[str | None, str | None]:
    """The cache's freshness signal and the hash of the table it was built from (read-only).

    Both come from one read, so they describe the same build. Caches built
    before 2.6.0 have no ``content_hash`` column; it reads as None and the
    cache stays valid.
    """
    from allelix.databases.cache_state import connect_readonly

    try:
        with contextlib.closing(connect_readonly(db_path)) as conn:
            try:
                row = conn.execute(
                    "SELECT remote_signal, content_hash FROM database_versions WHERE name = 'gwas'"
                ).fetchone()
            except sqlite3.OperationalError:
                row = conn.execute(
                    "SELECT remote_signal, NULL FROM database_versions WHERE name = 'gwas'"
                ).fetchone()
    except sqlite3.Error:
        return None, None
    if row is None:
        return None, None
    return row[0] or None, row[1] or None


def load_gwas_tsv(
    tsv_path: Path,
    db_path: Path,
    source_url: str = "",
    remote_signal: str | None = None,
    min_rows: int = 0,
    content_hash: str | None = None,
) -> int:
    """Parse a GWAS Catalog TSV into a fresh SQLite cache atomically.

    Writes to a staging file of its own beside `db_path` (`owned_staging`)
    and `os.replace`s it onto `db_path` only after a successful commit; the
    staging file is removed on any failure or interruption. Returns the number of records loaded.

    ``min_rows`` is a sanity floor checked before the final ``os.replace``.
    Set by production callers (see ``GwasAnnotator.setup``) to
    ``GWAS_MIN_ROWS``; defaults to 0 so test fixtures of any size load.

    ``content_hash`` (``gwas_source_hash`` of ``tsv_path``) is stored so a
    later re-ingest reads only the table this cache was built from.
    """
    version = datetime.now(UTC).strftime("%Y-%m-%d")

    with owned_staging(db_path) as tmp_path:
        with contextlib.closing(sqlite3.connect(tmp_path)) as conn:
            conn.executescript(GWAS_SCHEMA)
            # Optional since 2.6.0; caches without it stay valid.
            conn.execute("ALTER TABLE database_versions ADD COLUMN content_hash TEXT")
            insert_sql = (
                "INSERT INTO gwas_associations "
                "(rsid, risk_allele, trait, p_value, pvalue_mlog, or_beta, ci_text, "
                "gene, study_accession, pubmed_id, risk_allele_frequency, "
                "context, mapped_trait_uri, trait_category) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)"
            )
            batch: list[tuple] = []
            count = 0
            records = iter_gwas_records(tsv_path)
            for record in records:
                batch.append(
                    (
                        record["rsid"],
                        record["risk_allele"],
                        record["trait"],
                        record["p_value"],
                        record["pvalue_mlog"],
                        record["or_beta"],
                        record["ci_text"],
                        record["gene"],
                        record["study_accession"],
                        record["pubmed_id"],
                        record["risk_allele_frequency"],
                        record["context"],
                        record["mapped_trait_uri"],
                        record["trait_category"],
                    )
                )
                if len(batch) >= INSERT_BATCH_SIZE:
                    conn.executemany(insert_sql, batch)
                    count += len(batch)
                    batch.clear()
            if batch:
                conn.executemany(insert_sql, batch)
                count += len(batch)
            conn.execute(
                "INSERT INTO database_versions "
                "(name, source_url, version, downloaded_at, record_count, "
                "remote_signal, local_version_tag, content_hash) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    "gwas",
                    source_url,
                    version,
                    datetime.now(UTC).isoformat(),
                    count,
                    remote_signal or "",
                    f"cv:{_CATEGORIZER_VERSION}",
                    content_hash,
                ),
            )
            conn.execute(
                "CREATE TABLE gwas_source_skips "
                "(reason TEXT PRIMARY KEY, source_rows INTEGER NOT NULL)"
            )
            # A stand-in iterator without counts records none.
            skipped: Counter[str] = (
                records.skipped if isinstance(records, GwasRecords) else Counter()
            )
            for reason in SOURCE_SKIP_REASONS:
                conn.execute(
                    "INSERT INTO gwas_source_skips (reason, source_rows) VALUES (?, ?)",
                    (reason, skipped[reason]),
                )
            conn.commit()
        if count < min_rows:
            msg = (
                f"GWAS Catalog load aborted: only {count:,} rows ingested "
                f"(floor {min_rows:,}). The download was likely truncated "
                f"in flight (chunked transfer with no Content-Length, or "
                f"connection drop mid-stream). Retry with "
                f"`allelix db update --force`."
            )
            raise OSError(msg)
        publish_cache(tmp_path, db_path)
        return count
