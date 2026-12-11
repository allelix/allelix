# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Report diff engine for comparing analysis runs.

Compares a current analysis run against a previous JSON report to surface
new, removed, and changed annotations. Primary use cases: regression
detection after code changes, QA after database refreshes, and user
version-to-version comparison.

A finding's identity is ``(source, variant label, condition, allele,
site)`` (2.5.2; the site 2.7.0): the source, the rsID or, without one, the
locus (ADR-0046), the condition, the allele, and the chromosome and
position the report publishes. One rsID at two sites is two findings, so a
finding that moved is removed and new, not paired across sites, except
when both reports name different known builds (GRCh37 and GRCh38; 2.7.1):
the site is then left out of the identity, as positions differ between
builds for the same variant. Its
classification and the prose generated from it (``significance``,
``description``, ``magnitude``) are content, so a
reclassification or a reworded SNPedia, ClinPGx or GWAS text is one changed
finding, not a removal and a new one. Two alleles at one variant, or two
conditions, stay apart. Under one identity, findings pair by identical
content first, then by ``genotype_match``, then in a fixed order; one left
on each side is changed. Row order never matters. A previous entry without
``alt``, or without a position (an older report), is matched on the
identity without it, by a current finding whose exact identity no previous
entry has.

A previous finding is removed only when the current run has no finding with
its identity at all, before any display floor: a finding still there but
now scored below ``--min-magnitude`` is changed, and marked
``below_display_floor``. New findings are the ones the report shows.
"""

from __future__ import annotations

import json
import math
from collections import Counter, defaultdict, deque
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from allelix.databases.manager import clinvar_condition_names
from allelix.models import annotation_label, annotation_to_public_dict, public_dict_label
from allelix.reports import display_filename
from allelix.reports._sources import ONLY_CANONICAL_TO_INTERNAL

if TYPE_CHECKING:
    from pathlib import Path

    from allelix.models import Annotation

_SUPPORTED_SCHEMA_VERSIONS = {str(version) for version in range(1, 20)}

# magnitude comparison tolerance. Magnitudes are scored on a
# 0-10 scale; representation noise from JSON round-tripping (e.g. 7.5
# vs 7.499999999999999) is well below 1e-9. Using exact `!=` previously
# flagged such noise as "changed", filling diffs with non-events.
_MAGNITUDE_TOLERANCE = 1e-9


@dataclass
class ChangedAnnotation:
    """An annotation whose significance or magnitude changed between runs.

    ``previous_magnitude`` is ``None`` when the baseline entry had no
    magnitude recorded (legacy or partial baseline). Treating absence as
    ``0.0`` would flag every such entry as "changed" against any nonzero
    current magnitude.
    """

    current: Annotation
    previous_significance: str
    previous_magnitude: float | None
    # The baseline's genotype; None when the baseline entry has none.
    previous_genotype_match: str | None = None
    # The finding is still there but below the report's display floor, so it
    # is not in the annotation list (2.5.2).
    below_display_floor: bool = False
    # The baseline's gene effect (``consequence``), where it differs (2.8).
    previous_consequence: dict | None = None


@dataclass
class DiffResult:
    """The result of comparing current annotations against a previous report."""

    new: list[Annotation] = field(default_factory=list)
    removed: list[dict] = field(default_factory=list)
    changed: list[ChangedAnnotation] = field(default_factory=list)
    previous_generated_at: str = ""
    # Paired findings whose gene effects were not compared: one report has
    # none for them (2.8).
    consequence_uncompared: int = 0
    # Published sites per rsID across the full compared reports (including
    # unchanged findings), used to disambiguate changed/new/removed rows.
    known_sites: dict[str, set[tuple[str, int]]] = field(default_factory=dict)
    # Operational comparison notes (e.g. cross-build or different-input baseline hazards).
    extra_notes: list[str] = field(default_factory=list)
    # True when the baseline and current run share no assessed primary sources.
    no_common_sources: bool = False

    @property
    def notes(self) -> list[str]:
        """Plain notes on what the diff did not compare and comparison hazards."""
        out: list[str] = []
        if self.consequence_uncompared:
            out.append(
                f"Gene effects not compared for {self.consequence_uncompared} findings: "
                "one report has none."
            )
        out.extend(self.extra_notes)
        return out

    @property
    def has_changes(self) -> bool:
        """True if any annotations were added, removed, or changed."""
        return bool(self.new or self.removed or self.changed)


_CLINVAR_ALLELE_PREFIX = "clinvar:allele/"


def _stable_cross_build_id(refs: object) -> str | None:
    """Build-independent ClinVar allele identity from ``references``, else None.

    NCBI ClinVar assigns one AlleleID across GRCh37 and GRCh38, so an rsID-less
    ClinVar finding can pair across builds without heuristic text matching.
    """
    if not isinstance(refs, list):
        return None
    ids = sorted(
        {
            r
            for r in refs
            if isinstance(r, str)
            and r.startswith(_CLINVAR_ALLELE_PREFIX)
            and len(r) > len(_CLINVAR_ALLELE_PREFIX)
        }
    )
    if not ids:
        return None
    return "ref:" + ",".join(ids)


# The variant is named by its rsID, or by its locus when it has none
# (ADR-0046), so findings without an rsID do not collide. Across known
# different builds (``ignore_sites``), an rsID-less finding with a stable
# ClinVar allele ID in ``references`` uses that build-independent identity.
def _diff_key_from_annotation(
    a: Annotation, *, ignore_sites: bool = False
) -> tuple[str, str, str]:
    if ignore_sites and not a.rsid:
        stable = _stable_cross_build_id(a.references)
        if stable is not None:
            return (a.source, stable, a.condition)
    return (a.source, annotation_label(a), a.condition)


def _diff_key_from_dict(d: dict, *, ignore_sites: bool = False) -> tuple[str, str, str]:
    if ignore_sites and not d.get("rsid"):
        stable = _stable_cross_build_id(d.get("references"))
        if stable is not None:
            return (d["source"], stable, _baseline_condition(d))
    return (d["source"], public_dict_label(d), _baseline_condition(d))


def _baseline_condition(d: dict) -> str:
    """A baseline's condition as this version writes it.

    A report from before 2.5.2 can carry ClinVar MedGen IDs in the
    condition; they are removed the way the loader now removes them, so
    the same finding keeps one identity.
    """
    condition = d.get("condition", "")
    if d["source"] == "clinvar" and isinstance(condition, str):
        return clinvar_condition_names(condition)
    return condition


# The identity, then the allele and the site. None stands for a baseline
# entry that does not record them (an older report), or for a current
# finding whose position is not known.
_Site = tuple[str, int] | None
_DiffKey = tuple[str, str, str, str | None, _Site]


def _site(d: dict) -> _Site:
    """The chromosome and position a report entry publishes, or None."""
    position = d.get("position")
    if position is None:
        return None
    return (d.get("chromosome") or "", position)


def _content(d: dict) -> tuple[str, str, str]:
    """What a finding says, compared between runs rather than used to pair them."""
    return (
        str(d.get("significance", "")),
        str(d.get("description", "")),
        str(d.get("genotype_match", "")),
    )


def _previous_order(d: dict) -> tuple[str, str]:
    """A fixed order for baseline entries under one key: genotype, then content."""
    return (str(d.get("genotype_match", "")), json.dumps(d, sort_keys=True, default=str))


def load_previous_report(path: Path) -> dict:
    """Load and validate a previous JSON report.

    Raises ValueError on invalid JSON or unsupported schema version.
    """
    label = display_filename(path)
    text = path.read_text(encoding="utf-8-sig")
    try:
        data = json.loads(text)
    except (json.JSONDecodeError, RecursionError) as exc:
        msg = f"Cannot parse {label} as JSON: {exc}"
        raise ValueError(msg) from exc

    if not isinstance(data, dict):
        msg = f"{label} is not an Allelix JSON report (a JSON object at the top)."
        raise ValueError(msg)
    version = data.get("schema_version")
    generated_at = data.get("generated_at")
    if generated_at is not None and not isinstance(generated_at, str):
        msg = f"{label}: 'generated_at' must be a string, got {type(generated_at).__name__}."
        raise ValueError(msg)
    if not isinstance(version, str) or version not in _SUPPORTED_SCHEMA_VERSIONS:
        msg = (
            f"Cannot diff against schema version {version!r} "
            f"(expected one of {sorted(_SUPPORTED_SCHEMA_VERSIONS, key=int)}). "
            "Re-generate the baseline report with the current version of Allelix."
        )
        raise ValueError(msg)

    if "annotations" not in data:
        msg = f"{label} has no 'annotations' key."
        raise ValueError(msg)

    input_meta = data.get("input")
    if input_meta is not None:
        if not isinstance(input_meta, dict):
            msg = f"{label}: 'input' must be an object, got {type(input_meta).__name__}."
            raise ValueError(msg)
        input_file = input_meta.get("file")
        if input_file is not None and not isinstance(input_file, str):
            msg = f"{label}: 'input.file' must be a string, got {type(input_file).__name__}."
            raise ValueError(msg)

    # validate per-annotation entries. `compute_diff` indexes
    # `d["source"]` / `d["rsid"]` unguarded; a baseline with the right
    # top-level shape but malformed entries (annotations as a dict,
    # entries missing required keys) would raise KeyError or TypeError
    # rather than the documented ValueError. Catch that here.
    annotations = data["annotations"]
    if not isinstance(annotations, list):
        msg = f"{label}: 'annotations' must be a list, got {type(annotations).__name__}."
        raise ValueError(msg)
    for i, entry in enumerate(annotations):
        if not isinstance(entry, dict):
            msg = f"{label}: annotation #{i} must be an object, got {type(entry).__name__}."
            raise ValueError(msg)
        for required in ("source", "rsid"):
            if required not in entry:
                msg = f"{label}: annotation #{i} is missing required key {required!r}."
                raise ValueError(msg)
        _check_entry_values(label, i, entry)

    # Validate v19+ filters.only and sources provenance strictly during preflight
    # so malformed baseline metadata fails cleanly before analysis runs.
    baseline_assessed_sources(data)
    return data


# The values `compute_diff` and the diff's output (the terminal's removed
# table, `summarize_diff`) read from a baseline, by type (2.6.1). A field may
# be missing (older reports wrote fewer); one that is present must have the
# type they use, so a malformed baseline stops before any work.
_STRING_FIELDS = ("source", "rsid")
# Present, these must be strings; null is never written for them.
_NON_NULL_STRING_FIELDS = ("significance",)
# Present, these are a string or null (a locus a report does not know).
_OPTIONAL_STRING_FIELDS = (
    "condition",
    "chromosome",
    "ref",
    "alt",
    "description",
    "genotype_match",
    "gene",
    "attribution",
)


def _check_entry_values(label: str, i: int, entry: dict) -> None:
    def refuse(name: str, kind: str) -> None:
        value = entry[name]
        msg = f"{label}: annotation #{i} {name!r} must be {kind}, got {type(value).__name__}."
        raise ValueError(msg)

    for name in _STRING_FIELDS:
        if not isinstance(entry[name], str):
            refuse(name, "a string")
    for name in _NON_NULL_STRING_FIELDS:
        if name in entry and not isinstance(entry[name], str):
            refuse(name, "a string")
    for name in _OPTIONAL_STRING_FIELDS:
        if name in entry and entry[name] is not None and not isinstance(entry[name], str):
            refuse(name, "a string or null")
    position = entry.get("position")
    if position is not None and (isinstance(position, bool) or not isinstance(position, int)):
        refuse("position", "an integer or null")
    if "magnitude" in entry and not _is_finite_number(entry["magnitude"]):
        refuse("magnitude", "a finite number")


def _is_finite_number(value: object) -> bool:
    """A JSON number the diff can compare and print: not bool, null, NaN, or too large."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        return math.isfinite(float(value))
    except OverflowError:
        return False


def compute_diff(
    current: list[Annotation],
    previous_annotations: list[dict],
    previous_generated_at: str,
    *,
    unfiltered: list[Annotation] | None = None,
    below_floor: set[int] | None = None,
    ignore_sites: bool = False,
) -> DiffResult:
    """Compare current annotations against a previous report's annotation list.

    ``current`` is what the report shows. ``unfiltered`` is every current
    finding in the report's scope before the display floors; a previous
    finding is removed only when it has no counterpart there. A pair whose
    current finding is not shown is changed; it is ``below_display_floor``
    when its ``id`` is in ``below_floor`` (the display floors exclude it),
    or, without ``below_floor``, whenever it is not shown. A finding the GWAS
    rollup hides is not shown but not below the floor. Without
    ``unfiltered``, ``current`` is both.

    ``ignore_sites`` (2.7.1): the baseline is from the other genome build, so
    a site there is not a site here; findings are paired on their identity
    and allele, as for a baseline without positions, every finding under a
    key still counted.
    """
    shown = {id(a) for a in current}
    pool = current if unfiltered is None else unfiltered
    # A previous entry is keyed with its allele and site; one without either
    # (an older schema) on the identity without it. Every finding under a key
    # is kept: one report can hold the same identity with two genotypes, or
    # (several GWAS studies) two texts.
    prev_groups: dict[_DiffKey, list[dict]] = defaultdict(list)
    for p in previous_annotations:
        site = None if ignore_sites else _site(p)
        prev_groups[
            (*_diff_key_from_dict(p, ignore_sites=ignore_sites), p.get("alt"), site)
        ].append(p)

    # A current finding takes the exact key when the baseline has it, else
    # the key of an older entry without the allele, the site or both. The
    # site is the published (trimmed) locus, as the baseline wrote it.
    curr_pub: dict[int, dict] = {id(c): annotation_to_public_dict(c) for c in pool}
    curr_groups: dict[_DiffKey, list[Annotation]] = defaultdict(list)
    for c in pool:
        identity = _diff_key_from_annotation(c, ignore_sites=ignore_sites)
        site = None if ignore_sites else _site(curr_pub[id(c)])
        candidates: list[_DiffKey] = [
            (*identity, c.alt, site),
            (*identity, None, site),
            (*identity, c.alt, None),
            (*identity, None, None),
        ]
        key = next((k for k in candidates if k in prev_groups), candidates[0])
        curr_groups[key].append(c)

    # Identical content first, then the same genotype, then the rest in a
    # fixed order; one left on each side is one changed finding. Both sides
    # are sorted first, so the pairing never depends on either report's
    # order. A shown finding pairs before one below the display floor.
    # Bucket candidates by key in O(N) so large groups under one pairing key
    # never degrade to quadratic comparisons.
    pairs: list[tuple[Annotation, dict]] = []
    new: list[Annotation] = []
    removed: list[dict] = []
    for key in [*curr_groups, *(k for k in prev_groups if k not in curr_groups)]:
        previous_left = sorted(prev_groups.get(key, []), key=_previous_order)
        current_left = sorted(
            curr_groups.get(key, []),
            key=lambda c: (id(c) not in shown, _previous_order(curr_pub[id(c)])),
        )
        # Pass 1: identical content (significance, description, genotype_match).
        if current_left and previous_left:
            by_content: dict[tuple[str, str, str], deque[int]] = defaultdict(deque)
            for idx, p in enumerate(previous_left):
                by_content[_content(p)].append(idx)
            used_prev = [False] * len(previous_left)
            unmatched: list[Annotation] = []
            for c in current_left:
                bucket = by_content.get(_content(curr_pub[id(c)]))
                if bucket:
                    p_idx = bucket.popleft()
                    used_prev[p_idx] = True
                    pairs.append((c, previous_left[p_idx]))
                else:
                    unmatched.append(c)
            current_left = unmatched
            previous_left = [p for idx, p in enumerate(previous_left) if not used_prev[idx]]
        # Pass 2: same genotype_match.
        if current_left and previous_left:
            by_gt: dict[object, deque[int]] = defaultdict(deque)
            for idx, p in enumerate(previous_left):
                by_gt[p.get("genotype_match")].append(idx)
            used_prev = [False] * len(previous_left)
            unmatched = []
            for c in current_left:
                bucket = by_gt.get(c.genotype_match)
                if bucket:
                    p_idx = bucket.popleft()
                    used_prev[p_idx] = True
                    pairs.append((c, previous_left[p_idx]))
                else:
                    unmatched.append(c)
            current_left = unmatched
            previous_left = [p for idx, p in enumerate(previous_left) if not used_prev[idx]]
        pairs.extend(zip(current_left, previous_left, strict=False))
        new.extend(current_left[len(previous_left) :])
        removed.extend(previous_left[len(current_left) :])

    changed: list[ChangedAnnotation] = []
    uncompared = 0
    for c, p in pairs:
        prev_mag = p.get("magnitude")
        significance_changed = c.significance != p.get("significance")
        description_changed = "description" in p and c.description != p["description"]
        # Only a report that also names the allele is compared on the
        # genotype; earlier reports wrote it in other forms.
        genotype_changed = (
            "alt" in p and "genotype_match" in p and c.genotype_match != p["genotype_match"]
        )
        # tolerance comparison against representation noise;
        # treat a missing previous magnitude as "no value to compare"
        # rather than the implicit 0.0 the old code substituted.
        magnitude_changed = prev_mag is not None and not math.isclose(
            c.magnitude, prev_mag, abs_tol=_MAGNITUDE_TOLERANCE
        )
        # The gene effect (terms and HGVSp) is compared only where both
        # reports have one: a report without (an earlier schema, or no
        # transcript caches) leaves it uncompared, not changed.
        now, before = _effect(c.consequence), _effect(p.get("consequence"))
        consequence_changed = now is not None and before is not None and now != before
        if (now is None) != (before is None):
            uncompared += 1
        if (
            significance_changed
            or magnitude_changed
            or genotype_changed
            or description_changed
            or consequence_changed
        ):
            changed.append(
                ChangedAnnotation(
                    current=c,
                    previous_significance=p.get("significance", ""),
                    previous_magnitude=prev_mag,
                    previous_genotype_match=p.get("genotype_match"),
                    previous_consequence=p.get("consequence") if consequence_changed else None,
                    below_display_floor=(
                        id(c) in below_floor if below_floor is not None else id(c) not in shown
                    ),
                )
            )
    # A current finding without a baseline counterpart is new only when shown.
    new = [c for c in new if id(c) in shown]

    new.sort(key=lambda a: (-a.magnitude, a.rsid))
    removed.sort(key=lambda d: (-d.get("magnitude", 0.0), d.get("rsid", "")))

    current_entries = [
        *(annotation_to_public_dict(a) for a in current),
        *(annotation_to_public_dict(c.current) for c in changed),
    ]
    current_sites = _collect_rsid_sites(current_entries)
    previous_sites = _collect_rsid_sites(previous_annotations)
    known_sites: dict[str, set[tuple[str, int]]] = defaultdict(set)
    if ignore_sites:
        # Cross-build runs compare distinct coordinate systems: only an rsID
        # with multiple sites within one build's report is site-ambiguous.
        for rsid, site_set in current_sites.items():
            if len(site_set) >= 2:
                known_sites[rsid].update(site_set)
        for rsid, site_set in previous_sites.items():
            if len(site_set) >= 2:
                known_sites[rsid].update(site_set)
    else:
        for source_map in (current_sites, previous_sites):
            for rsid, site_set in source_map.items():
                known_sites[rsid].update(site_set)

    return DiffResult(
        new=new,
        removed=removed,
        changed=changed,
        previous_generated_at=previous_generated_at,
        consequence_uncompared=uncompared,
        known_sites=dict(known_sites),
    )


_KNOWN_BUILDS = frozenset({"GRCh37", "GRCh38"})


def baseline_build_differs(previous: dict, build: str) -> str | None:
    """The baseline's build when it is known and not ``build``, else None (2.7.1).

    A missing or unknown build, or a value that is not a build name at all
    (a list, an object), is not taken to differ: such a baseline keeps
    pairing by site, with no notice.
    """
    previous_input = previous.get("input")
    previous_build = previous_input.get("build") if isinstance(previous_input, dict) else None
    if not isinstance(previous_build, str):
        return None
    if previous_build in _KNOWN_BUILDS and build in _KNOWN_BUILDS and previous_build != build:
        return previous_build
    return None


# Strict v19 JSON schema enum for ``filters.only`` (report_schema_v19.json).
_CANONICAL_ONLY_TO_INTERNAL: dict[str, str] = ONLY_CANONICAL_TO_INTERNAL
_LEGACY_ONLY_TO_INTERNAL: dict[str, str] = {
    **ONLY_CANONICAL_TO_INTERNAL,
    "pharmgkb": "pharmgkb",
}


_PRIMARY_INTERNAL_SOURCES: frozenset[str] = frozenset(ONLY_CANONICAL_TO_INTERNAL.values())


def _schema_int(previous: dict) -> int:
    raw = previous.get("schema_version")
    if isinstance(raw, str) and raw.isdigit():
        return int(raw)
    return 0


_VALID_SOURCE_STATES: frozenset[str] = frozenset({"used", "ready_not_used", "skipped"})


def baseline_only_sources(previous: dict) -> frozenset[str] | None:
    """Internal source names in the baseline's ``filters.only`` scope, or None if unrestricted.

    Strictly validates ``filters`` and ``filters.only`` on schema ``v19`` and
    newer (raising ``ValueError`` on missing/non-object ``filters``, missing
    ``only``, non-list/empty lists, duplicates, or non-canonical source names
    instead of silently expanding to unrestricted scope). Retains conservative
    tolerance for ``v1``-``v18`` baselines that predate ``filters.only``.
    """
    strict = _schema_int(previous) >= 19
    filters = previous.get("filters")
    if not isinstance(filters, dict):
        if strict:
            msg = f"Baseline report 'filters' must be an object, got {type(filters).__name__}."
            raise ValueError(msg)
        return None
    if "only" not in filters:
        if strict:
            msg = "Baseline report 'filters' is missing required key 'only'."
            raise ValueError(msg)
        return None
    raw = filters["only"]
    if raw is None:
        return None
    if not isinstance(raw, list):
        if strict:
            msg = (
                "Baseline report 'filters.only' must be a list of source names or null, "
                f"got {type(raw).__name__}."
            )
            raise ValueError(msg)
        return None
    if strict and not raw:
        msg = "Baseline report 'filters.only' cannot be an empty list."
        raise ValueError(msg)
    mapped: set[str] = set()
    for item in raw:
        if not isinstance(item, str):
            if strict:
                msg = (
                    "Baseline report 'filters.only' entries must be strings, "
                    f"got {type(item).__name__}."
                )
                raise ValueError(msg)
            continue
        if strict:
            if item not in _CANONICAL_ONLY_TO_INTERNAL:
                msg = (
                    "Baseline report 'filters.only' contains non-canonical or unknown "
                    f"source {item!r}."
                )
                raise ValueError(msg)
            internal = _CANONICAL_ONLY_TO_INTERNAL[item]
            if internal in mapped:
                msg = f"Baseline report 'filters.only' contains duplicate source {item!r}."
                raise ValueError(msg)
            mapped.add(internal)
        else:
            token = item.strip().lower()
            if token not in _LEGACY_ONLY_TO_INTERNAL:
                continue
            mapped.add(_LEGACY_ONLY_TO_INTERNAL[token])
    return frozenset(mapped)


def baseline_assessed_sources(previous: dict) -> frozenset[str] | None:
    """Primary finding sources actually queried on the baseline report, or None if unknown.

    Prefers ``sources[]`` provenance (present from schema v13 onward), counting
    ONLY primary sources whose ``state == "used"`` (never ``ready_not_used``,
    which denotes a source the run never queried, nor ``skipped``), intersected
    with ``filters.only`` when set. On ``v19+`` baselines, strictly validates
    ``sources[]`` structure and types during preflight. For historical
    ``v1``-``v18`` baselines without ``sources[]``, falls back to primary
    entries in ``annotators[]``. Never promotes ``filters.only`` alone into
    proof that a primary source was actually queried; returns ``None`` whenever
    no provenance field establishes assessed primary sources.
    """
    strict = _schema_int(previous) >= 19
    only_scope = baseline_only_sources(previous)
    sources = previous.get("sources")
    if strict:
        if not isinstance(sources, list):
            msg = f"Baseline report 'sources' must be a list, got {type(sources).__name__}."
            raise ValueError(msg)
        for idx, entry in enumerate(sources):
            if not isinstance(entry, dict):
                msg = (
                    f"Baseline report 'sources[{idx}]' must be an object, "
                    f"got {type(entry).__name__}."
                )
                raise ValueError(msg)
            name = entry.get("name")
            if not isinstance(name, str):
                msg = (
                    f"Baseline report 'sources[{idx}].name' must be a string, "
                    f"got {type(name).__name__}."
                )
                raise ValueError(msg)
            state = entry.get("state")
            if not isinstance(state, str) or state not in _VALID_SOURCE_STATES:
                msg = f"Baseline report 'sources[{idx}].state' has invalid value {state!r}."
                raise ValueError(msg)
    if isinstance(sources, list) and sources:
        assessed: set[str] = set()
        saw_primary = False
        for entry in sources:
            if not isinstance(entry, dict):
                continue
            name = entry.get("name")
            if not isinstance(name, str) or name not in _PRIMARY_INTERNAL_SOURCES:
                continue
            saw_primary = True
            if entry.get("state") == "used":
                assessed.add(name)
        if saw_primary:
            if only_scope is not None:
                assessed &= only_scope
            return frozenset(assessed)
    annotators = previous.get("annotators")
    if isinstance(annotators, list) and annotators:
        ann_assessed: set[str] = set()
        for entry in annotators:
            if not isinstance(entry, dict):
                continue
            name = entry.get("name")
            if isinstance(name, str) and name in _PRIMARY_INTERNAL_SOURCES:
                ann_assessed.add(name)
        if ann_assessed:
            if only_scope is not None:
                ann_assessed &= only_scope
            return frozenset(ann_assessed)
    return None


def _collect_rsid_sites(entries: list[dict]) -> dict[str, set[tuple[str, int]]]:
    """Published ``(chrom, pos)`` sites per rsID across ``entries``."""
    sites: dict[str, set[tuple[str, int]]] = defaultdict(set)
    for d in entries:
        site = _site(d)
        rsid = d.get("rsid")
        if rsid and site is not None and site[0]:
            sites[rsid].add(site)
    return sites


def diff_sites(diff: DiffResult) -> dict[str, set[tuple[str, int]]]:
    """The published sites of each rsID across the compared reports and diff entries.

    Includes unchanged findings from ``diff.known_sites`` (populated by
    ``compute_diff``) as well as new, changed, and removed findings so a
    changed row names its site whenever another site of the same rsID is
    present in either report. A finding without a published site adds nothing.
    """
    sites: dict[str, set[tuple[str, int]]] = defaultdict(
        set, {rsid: set(site_set) for rsid, site_set in diff.known_sites.items()}
    )
    entries = [
        *(annotation_to_public_dict(a) for a in diff.new),
        *(annotation_to_public_dict(c.current) for c in diff.changed),
        *diff.removed,
    ]
    for rsid, site_set in _collect_rsid_sites(entries).items():
        sites[rsid].update(site_set)
    return sites


def diff_site_label(d: dict, sites: dict[str, set[tuple[str, int]]]) -> str | None:
    """``chrom:pos`` of a diff entry whose rsID appears at two or more sites, else None.

    Only then can rows of one rsID be told apart by their site — whether a
    finding moved or another site of the same rsID stayed unchanged in the
    compared reports.
    """
    site = _site(d)
    rsid = d.get("rsid")
    if not rsid or site is None or not site[0] or len(sites.get(rsid, ())) < 2:
        return None
    return f"{site[0]}:{site[1]}"


def summarize_diff(diff: DiffResult) -> str:
    """Human-readable one-line summary of changes."""
    parts: list[str] = []

    if diff.new:
        counts: Counter[str] = Counter()
        for a in diff.new:
            counts[a.attribution] += 1
        breakdown = ", ".join(f"{n} {src}" for src, n in counts.most_common())
        parts.append(f"{len(diff.new)} new ({breakdown})")

    if diff.changed:
        parts.append(f"{len(diff.changed)} changed")

    if diff.removed:
        parts.append(f"{len(diff.removed)} removed")

    if not parts:
        if diff.no_common_sources:
            return "No primary sources in common; nothing compared."
        return "No changes since previous report."

    date_str = ""
    if diff.previous_generated_at:
        date_str = diff.previous_generated_at[:10]

    summary = "; ".join(parts)
    if date_str:
        return f"Changes since {date_str}: {summary}."
    return f"Changes: {summary}."


def _effect(consequence: object) -> tuple[tuple[str, ...], object] | None:
    """A gene effect's compared fields: its terms and its HGVSp; None for none."""
    if not isinstance(consequence, dict):
        return None
    terms = consequence.get("terms")
    return (tuple(terms) if isinstance(terms, list) else (), consequence.get("hgvsp"))


def diff_annotation_to_dict(a: ChangedAnnotation) -> dict:
    """Serialize a ChangedAnnotation for JSON output."""
    d = annotation_to_public_dict(a.current)
    d["previous_significance"] = a.previous_significance
    d["previous_magnitude"] = a.previous_magnitude
    d["previous_genotype_match"] = a.previous_genotype_match
    d["below_display_floor"] = a.below_display_floor
    if a.previous_consequence is not None:
        d["previous_consequence"] = a.previous_consequence
    return d
