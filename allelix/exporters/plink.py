# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""PLINK1 binary format (.bed/.bim/.fam) exporter."""

from __future__ import annotations

import contextlib
from typing import TYPE_CHECKING, NamedTuple

from allelix.annotators.base import variant_locus
from allelix.parsers._helpers import is_par_code, normalize_chromosome
from allelix.utils.allele import (
    STRAND_COMPLEMENT,
    STRAND_DIRECT,
    complement,
    forward_strand_reading,
    is_strand_ambiguous,
)

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator, Mapping
    from pathlib import Path
    from typing import BinaryIO, TextIO

    from allelix.models import Variant

_BED_MAGIC = bytes([0x6C, 0x1B, 0x01])


class PlinkCounts(NamedTuple):
    """What ``export_plink`` wrote and skipped.

    ``allele_mismatches`` counts calls written as missing because neither
    strand reading of their alleles fits the site's pair (ADR-0066).
    ``complemented`` counts calls coded against a non-palindromic pair
    through their complement, the only reading that fits it.
    """

    written: int
    no_calls: int
    indels: int
    monomorphic: int
    allele_mismatches: int
    complemented: int = 0
    hemizygous_deletions: int = 0


class EmptyPlinkSetError(ValueError):
    """No variant could be written, so no PLINK set is produced.

    ``no_calls`` and ``indels`` count the variants that were skipped.
    """

    def __init__(self, no_calls: int, indels: int) -> None:
        """Record what was skipped."""
        super().__init__(f"no variant to write ({no_calls} no-calls, {indels} indels skipped)")
        self.no_calls = no_calls
        self.indels = indels


# PLINK1 .bim alleles: single nucleotides only.
_NUCLEOTIDES = frozenset("ACGT")

PLINK_PAR_CODE = "25"

_AUTOSOMES = frozenset(str(n) for n in range(1, 23))

_CHROM_CODES = {
    "X": "23",
    "Y": "24",
    "MT": "26",
}


def plink_chromosome(v: Variant) -> str:
    """The call's PLINK chromosome code: 23, 24 and 26 for X, Y and MT.

    A call the file names ``25`` or ``XY`` (the pseudo-autosomal region) is
    25, as PLINK names it, although every lookup reads it as X (2.6.3).
    """
    if v.par or is_par_code(v.chromosome):
        return PLINK_PAR_CODE
    chrom = normalize_chromosome(v.chromosome)
    if chrom in _CHROM_CODES:
        return _CHROM_CODES[chrom]
    # An autosome by its number; any other contig as the reader gave it.
    return chrom if chrom in _AUTOSOMES else v.chromosome


# PLINK1 .bed genotype code for a missing call.
_BED_MISSING = 0b01

# Genotype-file endings taken off the input name for the default prefix,
# longest first so ``x.vcf.gz`` loses ``.vcf.gz``, not just ``.gz``.
_INPUT_ENDINGS = (".vcf.gz", ".vcf.bgz", ".txt", ".csv", ".tsv", ".vcf", ".zip", ".gz")


def _fits_site(allele1: str, allele2: str, ref: str, alt: str) -> bool:
    """True when both single-base alleles are the site's REF or ALT as written.

    At a non-palindromic pair the writer also reads a call by its complement
    when only that fits (``_pair_reading``, ADR-0066); at an A/T or C/G pair
    the strand cannot be told, so only the written alleles count.
    """
    if len(allele1) != 1 or len(allele2) != 1:
        return False
    return {allele1, allele2} <= {ref, alt}


def plink_paths(prefix: Path) -> dict[str, Path]:
    """Return the actual PLINK destinations; shared with input-safety preflight.

    The ending is added to the whole prefix: ``release.v1`` gives
    ``release.v1.bed``, never ``release.bed``.
    """
    return {ext: prefix.with_name(prefix.name + ext) for ext in (".fam", ".bim", ".bed")}


def check_plink_destinations(prefix: Path) -> None:
    """Refuse a prefix whose three outputs are not three different files (2.5.2).

    A ``.bim`` linked to the ``.fam``, say, would let one write replace the
    other. Raises ``ValueError`` naming the pair; checked before any work.
    """
    from itertools import combinations

    from allelix.reports import same_destination

    for (_ext_a, first), (_ext_b, second) in combinations(plink_paths(prefix).items(), 2):
        if same_destination(first, second):
            msg = f"PLINK outputs {first} and {second} name the same file; choose another prefix."
            raise ValueError(msg)


def default_plink_prefix(input_path: Path) -> Path:
    """The input path minus one known genotype-file ending (``my.genome.txt`` → ``my.genome``)."""
    name = input_path.name
    for ending in _INPUT_ENDINGS:
        if name.lower().endswith(ending) and len(name) > len(ending):
            return input_path.with_name(name[: -len(ending)])
    return input_path


def coded_against(v: Variant, pair: tuple[str, str]) -> bool:
    """True when the writer codes ``v`` against ``pair``, False when it uses the fallback.

    At a non-palindromic pair a call is always coded against it: by the one
    strand reading that fits, or written missing when none does. At a
    palindromic pair (A/T, C/G) a call that fits as written gets the
    fallback, and one that does not is written missing against it. A
    spanning-deletion half-call (``star_half``) is coded against ``pair``
    only when its record alleles fit ``pair``; otherwise the writer falls
    back to ``(v.ref, carried)``.
    """
    if v.star_half and v.is_half_call:
        return _fits_site(*_plink_site_alleles(v), *pair)
    return not _fits_site(v.allele1, v.allele2, *pair) or not is_strand_ambiguous(*pair)


def plink_writable(v: Variant) -> bool:
    """True for a call the PLINK set holds: SNV alleles in ACGT (including SNV star_half)."""
    if v.star_half and v.is_half_call:
        carried = v.carried_pair[0]
        return carried in _NUCLEOTIDES and v.ref in _NUCLEOTIDES and v.ref != carried
    return not v.is_no_call and v.allele1 in _NUCLEOTIDES and v.allele2 in _NUCLEOTIDES


def _pair_reading(
    v: Variant, ref: str, alt: str, *, forward_strand: bool = False
) -> tuple[str, str] | None:
    """The call's alleles on the strand of a non-palindromic pair, or None.

    The one strand reading that fits the pair (ADR-0066's helper): as
    written, or complemented. None when neither fits; both cannot, since a
    non-palindromic pair shares no base with its complement. A call already
    on the forward strand (``forward_strand``: VCF input) is read only as
    written; the complement reading is for chip probes, whose strand is not
    known.
    """
    reading = forward_strand_reading((v.allele1, v.allele2), frozenset((ref, alt)))
    if reading == STRAND_DIRECT:
        return v.allele1, v.allele2
    if reading == STRAND_COMPLEMENT and not forward_strand:
        return complement(v.allele1), complement(v.allele2)
    return None


RecordKey = tuple[str, str, int, str, str]


def plink_record_key(v: Variant) -> RecordKey:
    """A call's own identity for allele coding: rsID, locus and the two called alleles."""
    return (v.rsid, v.chromosome, v.position, v.allele1, v.allele2)


def _generated_id(v: Variant, emitted: set[str]) -> str:
    """``chr:pos:ref:alt`` for a variant without an ID; ``:2``, ``:3``… if already written.

    ``chr`` is a numeric code as the file wrote it (``23:…``), as in 2.6.2.
    """
    chrom = v.chromosome_as_read or v.chromosome
    base = f"{chrom}:{v.position}:{v.ref or '.'}:{v.input_alt or '.'}"
    candidate, n = base, 1
    while candidate in emitted:
        n += 1
        candidate = f"{base}:{n}"
    return candidate


def export_plink(
    variants: Iterator[Variant],
    prefix: Path,
    build: str,
    ref_alt_map: dict[str, tuple[str, str]] | None = None,
    *,
    record_alleles: Mapping[RecordKey, tuple[str, str]] | None = None,
    supplied_ids: Iterable[str] = (),
    forward_strand_calls: bool = False,
) -> PlinkCounts:
    """Write .bed/.bim/.fam from parsed variants.

    Args:
        variants: Parsed variant iterator (consumed once).
        prefix: Base path for output files.
        build: Genome build label (informational, not used for liftover).
        ref_alt_map: ``{rsid: (ref, alt)}`` from gnomAD (GRCh38 exports).
        record_alleles: ``{plink_record_key(v): (ref, alt)}``, chosen for each
            call (GRCh37 exports, from the rsID identity table). When given,
            it is used instead of ``ref_alt_map``.
        supplied_ids: IDs the input supplies anywhere in the stream; a
            generated ID never takes one of them.
        forward_strand_calls: True when the calls are on the forward strand
            (VCF input): a call is never read by its complement, so one that
            does not fit a non-palindromic pair as written is written as
            missing.
            When provided, uses ref/alt to assign A1/A2 for proper allele coding.
            When None or rsid missing, falls back to ``A2="0"`` for homozygotes.
            At a pair that is not A/T or C/G a call is coded by the one strand
            reading that fits (as written, or complemented and counted in
            ``complemented``; with ``forward_strand_calls``, as written
            only); one that fits neither is written as missing.
            At an A/T or C/G pair a call that fits as written gets the
            fallback, and any other is written as missing.

    Returns:
        A ``PlinkCounts``.

    Note:
        A variant without an rsID is written with the ID ``chr:pos:ref:alt``
        (``.`` for an unknown part), with ``:2``, ``:3``… when an earlier
        line already has that ID. No-call variants and indels are dropped. PLINK1 BIM is SNV-only
        (A1/A2 in ``ACGT``). Multi-character alleles and single-character
        non-nucleotide codes (array ``I``/``D`` indel codes, a VCF ``*``)
        would produce non-standard BIM rows that downstream tools may
        reject; they are counted in ``indels_skipped``.

        All three files are staged in owned unique temps and closed before
        publication. A prepublication failure preserves every prior output.
        Publication is atomic per file: a later replacement failure can leave
        already-published complete files alongside unchanged prior files.
        Cleanup removes only owned temps; an uncatchable process kill may
        leave those temps. A bare iterator carries no input path to validate.

    Raises:
        EmptyPlinkSetError: no variant could be written (every one was a
            no-call or an indel, or there were none); no files are left.
    """
    from allelix.reports import staged_output

    check_plink_destinations(prefix)
    final = plink_paths(prefix)
    with contextlib.ExitStack() as owned:
        stages = {ext: owned.enter_context(staged_output(path)) for ext, path in final.items()}
        with contextlib.ExitStack() as streams:
            fam = streams.enter_context(stages[".fam"].open_text(encoding=None))
            bim = streams.enter_context(stages[".bim"].open_text(encoding=None))
            bed = streams.enter_context(stages[".bed"].open_binary())
            counts = _write_plink(
                variants,
                fam,
                bim,
                bed,
                ref_alt_map,
                record_alleles,
                supplied_ids,
                forward_strand_calls,
            )
        if counts[0] == 0:
            raise EmptyPlinkSetError(counts[1], counts[2])
        for stage in stages.values():
            stage.publish()
    return counts


def _write_plink(
    variants: Iterator[Variant],
    fam_f: TextIO,
    bim_f: TextIO,
    bed_f: BinaryIO,
    ref_alt_map: dict[str, tuple[str, str]] | None,
    record_alleles: Mapping[RecordKey, tuple[str, str]] | None = None,
    supplied_ids: Iterable[str] = (),
    forward_strand_calls: bool = False,
) -> PlinkCounts:
    """The body of ``export_plink``: write through the three owned streams."""
    fam_f.write("0\tSAMPLE\t0\t0\t0\t-9\n")

    written = 0
    skipped = 0
    indels = 0
    monomorphic = 0
    mismatches = 0
    complemented = 0
    hemizygous_deletions = 0
    # IDs a generated one must not take: the supplied ones, plus every ID
    # with a colon written so far (generated IDs always have one).
    emitted: set[str] = set(supplied_ids)

    bed_f.write(_BED_MAGIC)

    for v in variants:
        if v.star_half and v.is_half_call:
            carried = v.carried_pair[0]
            if record_alleles is not None:
                pair = record_alleles.get(plink_record_key(v))
            else:
                pair = ref_alt_map.get(v.rsid) if ref_alt_map else None
            record_pair_ok = v.ref in _NUCLEOTIDES and carried in _NUCLEOTIDES and v.ref != carried
            if record_pair_ok and (
                pair is None or not _fits_site(v.ref or carried, carried, *pair)
            ):
                pair = (v.ref, carried)  # type: ignore[assignment]
            if pair is None or pair[0] not in _NUCLEOTIDES or pair[1] not in _NUCLEOTIDES:
                indels += 1
                continue
            del_a1, del_a2 = pair
            chrom_code = plink_chromosome(v)
            vid = v.rsid if v.rsid and v.rsid != "." else _generated_id(v, emitted)
            emitted.add(vid)
            bim_f.write(f"{chrom_code}\t{vid}\t0\t{v.position}\t{del_a1}\t{del_a2}\n")
            bed_f.write(bytes([_BED_MISSING]))
            written += 1
            hemizygous_deletions += 1
            continue

        if v.is_no_call:
            skipped += 1
            continue

        if v.allele1 not in _NUCLEOTIDES or v.allele2 not in _NUCLEOTIDES:
            indels += 1
            continue

        chrom_code = plink_chromosome(v)
        a1: str
        a2: str
        bed_code: int

        if record_alleles is not None:
            pair = record_alleles.get(plink_record_key(v))
        else:
            pair = ref_alt_map.get(v.rsid) if ref_alt_map else None
        if pair is not None:
            ref, alt = pair
            called = (
                None
                if is_strand_ambiguous(ref, alt)
                else _pair_reading(v, ref, alt, forward_strand=forward_strand_calls)
            )
            if called is not None:
                if called != (v.allele1, v.allele2):
                    complemented += 1
                a1 = ref
                a2 = alt
                a2_count = sum(1 for a in called if a == alt)
                if a2_count == 0:
                    bed_code = 0b00
                elif a2_count == 1:
                    bed_code = 0b10
                else:
                    bed_code = 0b11
            elif is_strand_ambiguous(ref, alt) and _fits_site(v.allele1, v.allele2, ref, alt):
                a1, a2, bed_code, is_mono = _fallback_coding(v)
                if is_mono:
                    monomorphic += 1
            else:
                a1, a2, bed_code = ref, alt, _BED_MISSING
                mismatches += 1
        else:
            a1, a2, bed_code, is_mono = _fallback_coding(v)
            if is_mono:
                monomorphic += 1

        variant_id = v.rsid or _generated_id(v, emitted)
        if ":" in variant_id:
            emitted.add(variant_id)
        bim_f.write(f"{chrom_code}\t{variant_id}\t0\t{v.position}\t{a1}\t{a2}\n")
        bed_f.write(bytes([bed_code]))
        written += 1

    return PlinkCounts(
        written, skipped, indels, monomorphic, mismatches, complemented, hemizygous_deletions
    )


def _plink_site_alleles(v: Variant) -> tuple[str, str]:
    """Alleles to match against cached (ref, alt) pairs; resolves star_half via (ref, carried)."""
    if v.star_half and v.is_half_call:
        carried = v.carried_pair[0]
        if v.ref in _NUCLEOTIDES and carried in _NUCLEOTIDES:
            return v.ref, carried
        return carried, carried
    return v.allele1, v.allele2


def resolve_ref_alt_via_gnomad_records(
    variants: Iterable[Variant], data_dir: Path
) -> dict[RecordKey, tuple[str, str]] | None:
    """GRCh38 (ref, alt) for each call from gnomAD, chosen per record; None without gnomAD.

    Keyed by ``plink_record_key``, as on GRCh37, so two records sharing an
    rsID (split multi-allelic rows, or the rsID at two positions) never share
    one pair (2.5.2). Only gnomAD's rows for the call's rsID at the call's own
    chromosome and position count:

    - the first pair the call fits as written, preferring one that is not
      palindromic;
    - none fits, but every called allele is one of the site's alleles (a
      ``1/2`` call at a site gnomAD lists as two pairs): no pair, so the
      exporter's fallback keeps the observed alleles;
    - none fits and an allele is foreign to the site: the first pair. The
      exporter codes the call by its complement when only that fits a
      non-palindromic pair (counted), and otherwise writes it as missing
      and counts it.

    Selection reads the call as written; only the writer complements.

    A call gnomAD does not place at its position gets no pair (fallback).
    """
    from allelix.annotators import configured_source
    from allelix.annotators.gnomad import GnomadAnnotator

    named = [v for v in variants if v.rsid and plink_writable(v)]
    gnomad = configured_source("gnomad", GnomadAnnotator, data_dir)
    with gnomad:
        if not gnomad.is_ready():
            return None
        coords = gnomad.bulk_resolve_coordinates({v.rsid for v in named}) if named else {}
    result: dict[RecordKey, tuple[str, str]] = {}
    for v in named:
        pairs = [
            (ref, alt)
            for chrom, pos, ref, alt in coords.get(v.rsid, [])
            if (chrom, pos) == variant_locus(v) and ref in _NUCLEOTIDES and alt in _NUCLEOTIDES
        ]
        if not pairs:
            continue
        a1, a2 = _plink_site_alleles(v)
        fitting = [pair for pair in pairs if _fits_site(a1, a2, *pair)]
        plain = [pair for pair in fitting if not is_strand_ambiguous(*pair)]
        if plain or fitting:
            result[plink_record_key(v)] = (plain or fitting)[0]
        elif not (v.star_half and v.is_half_call) and (
            {a1, a2} - {allele for pair in pairs for allele in pair}
        ):
            result[plink_record_key(v)] = pairs[0]
    return result


def resolve_ref_alt_via_identity(
    variants: Iterable[Variant], data_dir: Path
) -> dict[RecordKey, tuple[str, str]] | None:
    """Return GRCh37 (ref, alt) for each call from the rsID identity table, or None without it.

    Keyed by ``plink_record_key``, so two records sharing an rsID (split
    multi-allelic rows, or the same rsID at two positions) each get their own.

    Only the table's rows for the call's own rsID at the call's chromosome and
    position count. One single-base pair is used as written; with several,
    the one the call fits as written, if exactly one does. Anything else is
    left out, so the exporter uses its fallback coding there: a call on the
    other strand at a site with several pairs fits none as written and gets
    no pair. Selection never complements a call. Against the one pair, the
    writer codes the call by the one strand reading that fits (ADR-0066).
    """
    from allelix.annotators import configured_source
    from allelix.annotators.rsid_identity import RsidIdentityAnnotator

    identity = configured_source("rsid_identity", RsidIdentityAnnotator, data_dir)
    with identity:
        if not identity.is_ready():
            return None
        named = [v for v in variants if v.rsid and plink_writable(v)]
        rows = identity.alleles_at_loci("GRCh37", {variant_locus(v) for v in named})
    result: dict[RecordKey, tuple[str, str]] = {}
    for v in named:
        pairs = {
            (ref, alt)
            for ref, alt, rsid in rows.get(variant_locus(v), [])
            if rsid == v.rsid and ref in _NUCLEOTIDES and alt in _NUCLEOTIDES
        }
        if len(pairs) > 1:
            a1, a2 = _plink_site_alleles(v)
            pairs = {pair for pair in pairs if _fits_site(a1, a2, *pair)}
        if len(pairs) == 1:
            result[plink_record_key(v)] = pairs.pop()
    return result


def resolve_ref_alt_via_gnomad_grch37(
    variants: Iterable[Variant],
    data_dir: Path,
    have: Mapping[RecordKey, tuple[str, str]],
) -> dict[RecordKey, tuple[str, str]]:
    """GRCh37 pairs from gnomAD for the calls the identity table did not code.

    gnomAD holds GRCh38 alleles. Its pair for the call's rsID is used only
    when it is not strand-ambiguous (A/T, C/G) and the call fits it as
    written. A non-palindromic pair shares no allele with its complement, so
    a site written on the other strand on GRCh38 cannot fit and keeps the
    fallback coding instead of being written missing; a palindromic pair
    cannot be told apart that way and is not trusted. Calls in ``have`` are
    left alone. Empty when gnomAD is not ready.
    """
    from allelix.annotators import configured_source
    from allelix.annotators.gnomad import GnomadAnnotator

    wanted = [
        v for v in variants if v.rsid and plink_writable(v) and plink_record_key(v) not in have
    ]
    if not wanted:
        return {}
    gnomad = configured_source("gnomad", GnomadAnnotator, data_dir)
    with gnomad:
        if not gnomad.is_ready():
            return {}
        coords = gnomad.bulk_resolve_coordinates({v.rsid for v in wanted})
    result: dict[RecordKey, tuple[str, str]] = {}
    for v in wanted:
        a1, a2 = _plink_site_alleles(v)
        for _, _, ref, alt in coords.get(v.rsid, []):
            if (
                ref in _NUCLEOTIDES
                and alt in _NUCLEOTIDES
                and not is_strand_ambiguous(ref, alt)
                and _fits_site(a1, a2, ref, alt)
            ):
                result[plink_record_key(v)] = (ref, alt)
                break
    return result


def _fallback_coding(v: Variant) -> tuple[str, str, int, bool]:
    """Fallback allele coding when ref/alt is unknown.

    Returns ``(a1, a2, bed_code, is_monomorphic)``.
    """
    if v.is_heterozygous:
        alleles = sorted([v.allele1, v.allele2])
        return alleles[0], alleles[1], 0b10, False

    return v.allele1, "0", 0b00, True
