# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The VCF ``CSQ`` field: VEP's header form and one entry per ALT and transcript.

``bcftools +split-vep`` and vcf2maf read the field list from the header's
text after ``Format:``, split on ``|``. The first 17 fields are VEP's
default order; the rest are the ones VEP's ``--everything``-style runs add
that Allelix can fill (MANE, ClinVar, gnomAD v4.1 exomes, CADD,
AlphaMissense). gnomAD's MID, AMI and REMAINING groups are not in the
cache, so they are not declared. Values are escaped as VEP escapes them.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Protocol

from allelix.consequence.caller import call_record
from allelix.utils import source_id
from allelix.utils.allele import trim_allele_pair
from allelix.utils.build_detect import is_ucsc_mito_name

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping

    from allelix.consequence.cache import TranscriptCache
    from allelix.consequence.caller import Entry

GNOMAD_GROUPS = ("AFR", "AMR", "ASJ", "EAS", "FIN", "NFE", "SAS")

CSQ_FIELDS: tuple[str, ...] = (
    "Allele",
    "Consequence",
    "IMPACT",
    "SYMBOL",
    "Gene",
    "Feature_type",
    "Feature",
    "BIOTYPE",
    "EXON",
    "INTRON",
    "HGVSc",
    "HGVSp",
    "cDNA_position",
    "CDS_position",
    "Protein_position",
    "Amino_acids",
    "Codons",
    "Existing_variation",
    "ALLELE_NUM",
    "DISTANCE",
    "STRAND",
    "FLAGS",
    "SYMBOL_SOURCE",
    "HGNC_ID",
    "CANONICAL",
    "MANE_SELECT",
    "MANE_PLUS_CLINICAL",
    "CLIN_SIG",
    "gnomADe_AF",
    *(f"gnomADe_{group}_AF" for group in GNOMAD_GROUPS),
    "MAX_AF",
    "MAX_AF_POPS",
    "CADD_PHRED",
    "am_class",
    "am_pathogenicity",
    "am_transcript_id",
    "am_uniprot_id",
    "am_protein_variant",
)

# The values written in FLAGS: the transcript's, and an entry's ``hgvs_window``.
_VEP_FLAGS = ("cds_start_NF", "cds_end_NF", "hgvs_window")

# VEP's escaping of a CSQ value (``OutputFactory``): the VCF and CSQ delimiters.
_ESCAPES = str.maketrans({",": "%2C", ";": "%3B", "=": "%3D", "|": "%7C", " ": "_"})


def escape(value: str) -> str:
    """A value as VEP writes it in CSQ: ``,`` ``;`` ``=`` ``|`` encoded, space as ``_``."""
    return value.translate(_ESCAPES).replace("\t", "_").replace("\n", "_").replace("\r", "_")


def header_lines(key: str, build: str, version: str) -> list[str]:
    """The ``##INFO`` declaration of ``key`` and the gene-map lines, without newlines."""
    if build == "GRCh37":
        mane = (
            "##ALLELIX_CSQ_Transcripts=<Name=MANE_lift37,Version=1.5,"
            "Source=GENCODE_50lift37,Build=GRCh37>"
        )
    else:
        mane = (
            "##ALLELIX_CSQ_Transcripts=<Name=MANE,Version=1.5,Build=GRCh38,"
            "Sets=MANE_Select;MANE_Plus_Clinical>"
        )
    return [
        f'##INFO=<ID={key},Number=.,Type=String,Description="Consequence annotations from '
        f'Allelix {version}. Format: {"|".join(CSQ_FIELDS)}">',
        mane,
        "##ALLELIX_CSQ_Transcripts=<Name=Ensembl_MT,Version=116,Build=rCRS>",
    ]


_OUR_CSQ_FORMAT = "|".join(CSQ_FIELDS)
_OUR_DESCRIPTION_RE = re.compile(
    rf"^Consequence annotations from Allelix \S+\. Format: {re.escape(_OUR_CSQ_FORMAT)}$"
)


def is_ours(declaration: str, key: str) -> bool:
    """Whether a ``##INFO`` line declares ``key`` as an earlier Allelix run's CSQ."""
    attrs = source_id.info_header_attrs(declaration)
    if (
        attrs is None
        or attrs.get("ID") != key
        or attrs.get("Number") != "."
        or attrs.get("Type") != "String"
    ):
        return False
    return bool(_OUR_DESCRIPTION_RE.match(attrs.get("Description", "")))


def _number(value: float | None) -> str:
    return "" if value is None else f"{value:g}"


@dataclass(frozen=True)
class AltValues:
    """What one ALT carries beside its gene effects: its name and its sources' values.

    ``gnomad`` maps ``AF``, each group in ``GNOMAD_GROUPS``, ``MAX_AF`` and
    ``MAX_AF_POPS`` to their values (absent: not an exome site). ``alphamissense``
    maps ``transcript_id``, ``uniprot_id``, ``protein_variant``,
    ``pathogenicity`` and ``class``: it is written only on the entry whose
    Feature is that transcript, versions aside.
    """

    existing_variation: str = ""
    clin_sig: tuple[str, ...] = ()
    gnomad: Mapping[str, float | str | None] | None = None
    cadd_phred: float | None = None
    alphamissense: Mapping[str, float | str | None] | None = None


def _stable(transcript: str) -> str:
    return transcript.split(".", 1)[0]


def entry_value(entry: Entry, allele_num: int, values: AltValues) -> str:
    """One CSQ entry: the fields of ``CSQ_FIELDS`` joined with ``|``, each escaped."""
    t = entry.transcript
    gnomad = values.gnomad or {}
    am = values.alphamissense
    if am is not None and _stable(str(am.get("transcript_id") or "")) != _stable(t.transcript):
        am = None
    am = am or {}
    fields = {
        "Allele": entry.allele,
        "Consequence": entry.consequence,
        "IMPACT": entry.impact,
        "SYMBOL": t.symbol,
        "Gene": t.gene_id,
        "Feature_type": "Transcript",
        "Feature": t.transcript,
        "BIOTYPE": t.biotype,
        "EXON": entry.exon,
        "INTRON": entry.intron,
        "HGVSc": entry.hgvsc,
        "HGVSp": entry.hgvsp,
        "cDNA_position": entry.cdna_position,
        "CDS_position": entry.cds_position,
        "Protein_position": entry.protein_position,
        "Amino_acids": entry.amino_acids,
        "Codons": entry.codons,
        "Existing_variation": values.existing_variation,
        "ALLELE_NUM": str(allele_num),
        "DISTANCE": "" if entry.distance is None else str(entry.distance),
        "STRAND": str(t.strand),
        "FLAGS": "&".join(flag for flag in _VEP_FLAGS if flag in t.flags or flag in entry.flags),
        "SYMBOL_SOURCE": "HGNC" if t.hgnc_id else "",
        "HGNC_ID": t.hgnc_id,
        "CANONICAL": "YES" if t.mane_status in ("MANE_Select", "none") else "",
        "MANE_SELECT": t.refseq if t.mane_status == "MANE_Select" else "",
        "MANE_PLUS_CLINICAL": t.refseq if t.mane_status == "MANE_Plus_Clinical" else "",
        "CLIN_SIG": "&".join(values.clin_sig),
        "gnomADe_AF": _number(_float(gnomad.get("AF"))),
        **{f"gnomADe_{group}_AF": _number(_float(gnomad.get(group))) for group in GNOMAD_GROUPS},
        "MAX_AF": _number(_float(gnomad.get("MAX_AF"))),
        "MAX_AF_POPS": str(gnomad.get("MAX_AF_POPS") or ""),
        "CADD_PHRED": _number(values.cadd_phred),
        "am_class": str(am.get("class") or ""),
        "am_pathogenicity": _number(_float(am.get("pathogenicity"))),
        "am_transcript_id": str(am.get("transcript_id") or ""),
        "am_uniprot_id": str(am.get("uniprot_id") or ""),
        "am_protein_variant": str(am.get("protein_variant") or ""),
    }
    return "|".join(escape(fields[name]) for name in CSQ_FIELDS)


def _float(value: float | str | None) -> float | None:
    return value if isinstance(value, float | int) and not isinstance(value, bool) else None


def csq_value(per_alt: Iterable[tuple[int, list[Entry], AltValues]]) -> str:
    """A record's CSQ value: every ALT's entries, by ALLELE_NUM then Feature, comma-joined.

    ``per_alt`` gives each ALT's 1-based number, its entries and its values.
    Empty when no ALT has an entry.
    """
    items = [
        (allele_num, entry.transcript.transcript, entry_value(entry, allele_num, values))
        for allele_num, entries, values in per_alt
        for entry in entries
    ]
    return ",".join(value for _, _, value in sorted(items))


# The enrichment key: ``(chrom, pos, REF, ALT)``, as the analysis keys an
# annotation's enrichment (ADR-0040).
Key = tuple[str, int, str, str]


class _Gnomad(Protocol):
    def is_ready(self) -> bool: ...
    def close(self) -> None: ...
    def bulk_rows_by_position(
        self, keys: set[Key]
    ) -> dict[Key, dict[str, float | str | None]]: ...


class _GnomadNames(_Gnomad, Protocol):
    def bulk_resolve_rsids_from_positions(
        self, positions: set[tuple[str, int]]
    ) -> dict[tuple[str, int], list[tuple[str, str, str]]]: ...


class _Cadd(Protocol):
    def is_ready(self) -> bool: ...
    def close(self) -> None: ...
    def bulk_lookup(self, keys: set[Key]) -> dict[Key, float]: ...


class _ClinVar(Protocol):
    def build_ready(self, build: str) -> bool: ...
    def close(self) -> None: ...
    def alleles_at(
        self, keys: set[Key], build: str
    ) -> dict[Key, tuple[tuple[str, ...], tuple[str, ...]]]: ...


class _Identity(Protocol):
    def is_ready(self) -> bool: ...
    def close(self) -> None: ...
    def translate_to_grch38(self, keys: set[Key]) -> dict[Key, Key]: ...
    def alleles_at_loci(
        self, build: str, loci: set[tuple[str, int]]
    ) -> dict[tuple[str, int], list[tuple[str, str, str]]]: ...
    def placements(
        self, rsids: set[str]
    ) -> dict[str, list[tuple[str, int, str, str, int, str, str]]]: ...


@dataclass
class Enricher:
    """gnomAD, CADD and AlphaMissense values for CSQ, by the analysis's GRCh38 key.

    A GRCh38 record's key is its own locus; a GRCh37 record's goes through
    the identity table, so only the records it translates get values (its
    rows are the annotators' rsIDs). Any other build gets none. A source
    that is not ready gives nothing.
    """

    build: str
    gnomad: _GnomadNames | None = None
    cadd: _Cadd | None = None
    alphamissense: _Gnomad | None = None
    identity: _Identity | None = None
    clinvar: _ClinVar | None = None

    def placed_at(self, keys: set[Key]) -> dict[Key, tuple[str, ...]]:
        """The rsIDs the identity table places on each key's ALT, read trimmed."""
        if self.identity is None or not keys or not self.identity.is_ready():
            return {}
        trimmed = {k: trim_allele_pair(k[1], k[2], k[3]) for k in keys}
        loci = {(k[0], at) for k, (at, _ref, _alt) in trimmed.items()}
        rows = self.identity.alleles_at_loci(self.build, loci)
        out: dict[Key, tuple[str, ...]] = {}
        for k, allele in trimmed.items():
            names = tuple(
                rsid
                for r_ref, r_alt, rsid in rows.get((k[0], allele[0]), ())
                if trim_allele_pair(allele[0], r_ref.upper(), r_alt.upper()) == allele
            )
            if names:
                out[k] = names
        return out

    def clinvar_at(self, keys: set[Key]) -> dict[Key, tuple[tuple[str, ...], tuple[str, ...]]]:
        """Each input-build key's ClinVar rsIDs and CLIN_SIG terms; absent: no row."""
        if self.clinvar is None or not keys:
            return {}
        return {
            key: (rsids, clin_sig_terms(terms))
            for key, (rsids, terms) in self.clinvar.alleles_at(keys, self.build).items()
        }

    def lookup(self, keys: set[Key]) -> dict[Key, AltValues]:
        """Each input-build key's values (without a name or CLIN_SIG); absent: none."""
        if self.build == "GRCh38":
            to38 = {k: k for k in keys}
        elif self.build == "GRCh37" and self.identity is not None and self.identity.is_ready():
            to38 = self.identity.translate_to_grch38(keys)
        else:
            return {}
        wanted = set(to38.values())
        if not wanted:
            return {}
        freqs = (
            self.gnomad.bulk_rows_by_position(wanted)
            if self.gnomad is not None and self.gnomad.is_ready()
            else {}
        )
        phreds = (
            self.cadd.bulk_lookup(wanted) if self.cadd is not None and self.cadd.is_ready() else {}
        )
        scores = (
            self.alphamissense.bulk_rows_by_position(wanted)
            if self.alphamissense is not None and self.alphamissense.is_ready()
            else {}
        )
        out = {}
        for key, k38 in to38.items():
            if k38 in freqs or k38 in phreds or k38 in scores:
                out[key] = AltValues(
                    gnomad=freqs.get(k38),
                    cadd_phred=phreds.get(k38),
                    alphamissense=scores.get(k38),
                )
        return out

    def close(self) -> None:
        """Close the sources' connections (each source's ``close`` is idempotent)."""
        for source in (self.gnomad, self.cadd, self.alphamissense, self.identity, self.clinvar):
            if source is not None:
                source.close()


@dataclass
class CsqStats:
    """The annotated VCF's record counts: its ``##ALLELIX_CSQ_STATS`` line and the console's.

    These count records, unlike the JSON's ``input.consequence``, which
    counts the findings' unique ALTs.
    """

    records_with_csq: int = 0
    ref_mismatches: int = 0
    mt_not_rcrs: int = 0
    # Records with an entry whose HGVS the windows cannot support.
    hgvs_window: int = 0

    def header_line(self, width: int = 0) -> str:
        """The ``##ALLELIX_CSQ_STATS=`` line; ``width`` zero-pads each count to that width."""
        counts = (
            ("RecordsWithCSQ", self.records_with_csq),
            ("RefMismatches", self.ref_mismatches),
            ("HgvsWindow", self.hgvs_window),
            ("MtNotRcrs", self.mt_not_rcrs),
        )
        return "##ALLELIX_CSQ_STATS=<" + ",".join(f"{k}={v:0{width}d}" for k, v in counts) + ">"


@dataclass(frozen=True)
class CsqRecord:
    """One VCF record as the CSQ writer reads it.

    ``chrom`` is the normalized name. ``names`` holds, per ALT in column
    order, the rsID the record or the analysis names it by ("" for none), or
    None where only ClinVar's row for the ALT can name it.
    """

    chrom: str
    pos: int
    ref: str
    alts: tuple[str, ...]
    names: tuple[str | None, ...] = ()
    # The chromosome name as written (``chrM``), for the hg19 chrM rule.
    raw_chrom: str = ""
    # The ID column as written, for a multi-ALT record's names (``alt_naming``).
    id_column: str = "."
    # Per ALT, the rsID the identity table rejected for its call ("" for none):
    # it names the ALT nowhere, ClinVar's row included.
    rejected: tuple[str, ...] = ()
    # The record's index in the input, for the naming chain (None: unknown).
    index: int | None = None


def _ref_matches(ref: str, reference: str) -> bool:
    """Whether REF agrees with the cached reference wherever the cache holds a base."""
    return len(ref) == len(reference) and all(
        r == c or c == "N" for r, c in zip(ref.upper(), reference.upper(), strict=True)
    )


class RecordCsq:
    """Each record's CSQ value, a batch of records at a time (one lookup per source)."""

    def __init__(
        self,
        cache: TranscriptCache,
        enricher: Enricher | None = None,
        *,
        mt_rcrs: bool = True,
        stats: CsqStats | None = None,
        drop_ucsc_mito: bool = False,
        rcrs_mito_names: frozenset[str] = frozenset(),
    ) -> None:
        """Read ``cache``'s transcripts; ``mt_rcrs`` False leaves MT records without CSQ.

        ``drop_ucsc_mito`` is the parser's GRCh37 decision: a record named as
        hg19 names the mitochondrion (``chrM``, ``M``), unless declared with
        the rCRS length (``rcrs_mito_names``), is left out, as the analysis
        leaves it out, and counted in ``MtNotRcrs``.
        """
        self.cache = cache
        self.enricher = enricher
        self.mt_rcrs = mt_rcrs
        self.drop_ucsc_mito = drop_ucsc_mito
        self.rcrs_mito_names = rcrs_mito_names
        self.stats = stats if stats is not None else CsqStats()

    def close(self) -> None:
        """Close what the lookups opened."""
        if self.enricher is not None:
            self.enricher.close()

    def _entries(self, record: CsqRecord, *, count_stats: bool = True) -> list[list[Entry]]:
        if not record.alts:
            return []
        if record.chrom == "MT" and (
            not self.mt_rcrs
            or (
                self.drop_ucsc_mito
                and is_ucsc_mito_name(record.raw_chrom)
                and record.raw_chrom not in self.rcrs_mito_names
            )
        ):
            if count_stats:
                self.stats.mt_not_rcrs += 1
            return []
        end = record.pos + max(len(record.ref), 1) - 1
        near = self.cache.near(record.chrom, record.pos, end)
        if not near:
            return []
        reference = self.cache.reference(near)
        if not _ref_matches(record.ref, reference.sequence(record.chrom, record.pos, end)):
            if count_stats:
                self.stats.ref_mismatches += 1
            return []
        return call_record(record.pos, record.ref, list(record.alts), near, reference)

    def _chain_names(self, records: list[CsqRecord]) -> dict[int, dict[int, str]]:
        """The naming chain's ALT names for each record the analysis did not name."""
        from allelix.annotators.naming_chain import RecordIn, _real, name_records
        from allelix.parsers.vcf import _listed_rsids, _rs_id

        need = [
            r
            for r in records
            if r.index is not None
            and (any(n is None for n in r.names) or len(r.names) < len(r.alts))
        ]
        if not need or self.enricher is None:
            return {}
        e = self.enricher
        # A record is named with every record at its position, called or not, as
        # one site, as the analysis reads them (a padded record beside the
        # single-base ones too): its ALTs' names do not depend on any genotype.
        # A record that changes other reference bases (a compound haplotype) is
        # named on its own, as the analysis names it.
        from allelix.parsers.split_site import disjoint_records

        wanted = {id(r) for r in need}
        groups: dict[tuple[str, int], list[CsqRecord]] = {}
        for r in records:
            if r.index is not None:
                groups.setdefault((r.chrom, r.pos), []).append(r)

        def single(r: CsqRecord) -> tuple[str, str] | None:
            real = _real(",".join(r.alts))
            return (r.ref, ",".join(real)) if real else None

        members: list[tuple[CsqRecord, list[CsqRecord]]] = []
        for g in groups.values():
            for w in g:
                if id(w) not in wanted:
                    continue
                own = single(w)
                members.append(
                    (
                        w,
                        [
                            r
                            for r in g
                            if r is w
                            or own is None
                            or (other := single(r)) is None
                            or not disjoint_records(own, other)
                        ],
                    )
                )
        sites = []
        for _w, group in members:
            site = []
            for r in group:
                listed = tuple(_listed_rsids(r.id_column, ",".join(r.alts)))
                written = "" if listed else _rs_id(r.id_column)  # as the parser reads it
                assert r.index is not None
                site.append(
                    RecordIn(
                        r.index, r.chrom, r.pos, r.ref, _real(",".join(r.alts)), written, listed
                    )
                )
            sites.append(site)
        results = name_records(
            sites, e.build, clinvar=e.clinvar, identity=e.identity, gnomad=e.gnomad
        )
        out = {}
        for (r, _group), (_facts, named) in zip(members, results, strict=True):
            assert r.index is not None
            out[id(r)] = {
                i: named[(r.index, alt.upper())].rsid
                for i, alt in enumerate(r.alts)
                if (r.index, alt.upper()) in named
            }
        return out

    def values(self, records: list[CsqRecord]) -> list[str]:
        """Each record's CSQ value ("" for none), in order."""
        per_record = [self._entries(r) for r in records]
        keys = {
            (r.chrom, r.pos, r.ref.upper(), alt.upper())
            for r, entries in zip(records, per_record, strict=True)
            for alt, alt_entries in zip(r.alts, entries, strict=False)
            if alt_entries
        }
        enrichment = self.enricher.lookup(keys) if self.enricher is not None and keys else {}
        # Every ALT of a multi-ALT record, called or not, for its names.
        multi = [r for r in records if _real_alts(r.alts) > 1]
        site_keys = keys | {
            (r.chrom, r.pos, r.ref.upper(), alt.upper())
            for r in multi
            for alt in r.alts
            if not _symbolic(alt)
        }
        clinvar = self.enricher.clinvar_at(site_keys) if self.enricher is not None else {}
        del multi
        with_entries = [r for r, entries in zip(records, per_record, strict=True) if any(entries)]
        chain_names = self._chain_names(with_entries) if with_entries else {}
        out = []
        for r, entries in zip(records, per_record, strict=True):
            per_alt = []
            chain = chain_names.get(id(r), {})
            for i, alt_entries in enumerate(entries):
                if not alt_entries:
                    continue
                key = (r.chrom, r.pos, r.ref.upper(), r.alts[i].upper())
                rsids, clin_sig = clinvar.get(key, ((), ()))
                name = r.names[i] if i < len(r.names) else None
                rejected = set(
                    filter(None, (r.rejected[i] if i < len(r.rejected) else "").split("&"))
                )
                if rejected:
                    rsids = tuple(x for x in rsids if x not in rejected)
                    if name in rejected:
                        name = ""
                if name is None:
                    # An ALT the analysis did not name (an uncalled or filtered
                    # record): the single naming chain, from the same sources.
                    name = chain.get(i, "")
                    name = "" if name in rejected else name
                    values = replace(
                        enrichment.get(key) or AltValues(),
                        existing_variation=name,
                        clin_sig=clin_sig,
                    )
                    per_alt.append((i + 1, alt_entries, values))
                    continue
                if rsids and not name:
                    # The ALT's name stands, whatever ClinVar's rows are called; a
                    # binding the identity table rejected ("") yields to ClinVar's
                    # rsID for this ALT. With no ClinVar row it stays empty.
                    name = None
                values = replace(
                    enrichment.get(key) or AltValues(),
                    # The record's name for the ALT, else ClinVar's for it.
                    existing_variation=name if name is not None else "&".join(rsids),
                    clin_sig=clin_sig,
                )
                per_alt.append((i + 1, alt_entries, values))
            value = csq_value(per_alt)
            if value:
                self.stats.records_with_csq += 1
            if any("hgvs_window" in e.flags for _, alt_entries, _ in per_alt for e in alt_entries):
                self.stats.hgvs_window += 1
            out.append(value)
        return out


def _symbolic(alt: str) -> bool:
    return alt.startswith("<") or alt == "*" or "[" in alt or "]" in alt


def _real_alts(alts: tuple[str, ...]) -> int:
    return sum(1 for a in alts if not _symbolic(a))


def _record_alt_names(
    r: CsqRecord,
    clinvar: dict[Key, tuple[tuple[str, ...], tuple[str, ...]]],
    placed: dict[Key, tuple[str, ...]],
) -> dict[int, str]:
    """Each real ALT's name on one multi-ALT record, by ``alt_naming``'s rule."""
    from allelix.annotators.alt_naming import SiteAlt, name_alts, one_written_rsid

    written = one_written_rsid(r.id_column)
    site = []
    for i, alt in enumerate(r.alts):
        if _symbolic(alt):
            continue
        key = (r.chrom, r.pos, r.ref.upper(), alt.upper())
        site.append(
            SiteAlt(
                key=(i, alt.upper()),
                allele=trim_allele_pair(r.pos, r.ref.upper(), alt.upper()),
                written=written,
                rows=tuple(x for x in clinvar.get(key, ((), ()))[0] if x.startswith("rs")),
                placed=placed.get(key, ()),
            )
        )
    return {i: name for (i, _alt), name in name_alts(site).items()}


def clin_sig_terms(significances: Iterable[str]) -> tuple[str, ...]:
    """ClinVar classifications as VEP's CLIN_SIG terms, in order, without repeats.

    ``clinvar_pathogenic/likely_pathogenic`` gives ``pathogenic`` and
    ``likely_pathogenic``; ``clinvar_pathogenic,_low_penetrance`` gives
    ``pathogenic`` and ``low_penetrance``.
    """
    out: list[str] = []
    for significance in significances:
        text = significance.lower().removeprefix("clinvar_")
        for part in text.replace(",", "/").replace("|", "/").split("/"):
            term = part.strip(" _").replace(" ", "_")
            if term and term not in out:
                out.append(term)
    return tuple(out)
