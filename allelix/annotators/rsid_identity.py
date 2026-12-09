# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Cross-build rsID identity table (ADR-0040).

Not a clinical source: it never produces Annotations. The pipeline uses it
for three things, all keyed by locus on the input's own build:

1. ``Variant.ref`` for array data on GRCh37 and GRCh38, from the rows of
   the call's own rsID at its locus (``alleles_at_loci``).
2. rsID recovery for rsID-less VCF records on both builds
   (``alleles_at_loci`` feeding ``resolve_rsid_at_locus``).
3. Translating a GRCh37 ``(chrom, pos, ref, alt)`` to its GRCh38 key so the
   GRCh38-only enrichment sources (gnomAD, AlphaMissense, CADD) can be
   queried for GRCh37 input (``translate_to_grch38``). A row flagged
   palindromic whose GRCh37 and GRCh38 reference bases differ abstains, and
   so does an allele that is the GRCh38 reference.

dbSNP is a US government work in the public domain.
"""

from __future__ import annotations

from array import array
from bisect import bisect_left, bisect_right
from typing import TYPE_CHECKING, ClassVar

from allelix.annotators.base import Annotator, LicenseDescriptor
from allelix.databases import sidecar as _sidecar
from allelix.databases._versions import RSID_IDENTITY_SCHEMA_VERSION
from allelix.databases.cache_state import (
    CacheStatus,
    cache_state,
    connect_readonly,
)
from allelix.databases.manager import download, get_database_info, verify_file_hash
from allelix.databases.rsid_identity_loader import (
    RSID_IDENTITY_CACHE_URL,
    RSID_IDENTITY_DB_FILENAME,
    RSID_IDENTITY_EXPECTED_SHA256,
    RSID_IDENTITY_RECORD_NAME,
    install_prebuilt_cache,
)
from allelix.databases.staging import owned_directory
from allelix.utils.allele import complement, trim_allele_pair

if TYPE_CHECKING:
    import sqlite3
    from collections.abc import Iterable, Iterator
    from pathlib import Path

    from allelix.models import Annotation, Variant


_CHUNK = 450  # two parameters per locus; stays under SQLite's 999 limit
_BASES = frozenset("ACGT")
# Every column of a row, with its rowid, for the lookups that trim it.
_ROW = "rowid, rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38, palindromic"
_BUILD_FIELDS = {"GRCh37": (3, 4, 5), "GRCh38": (6, 7, 8)}
# Every row longer than one base on either build: the rows ``snv_form`` may move.
_MULTI_BASE_SQL = (
    f"SELECT {_ROW} FROM rsid_identity WHERE length(ref37) > 1 "
    "OR length(alt37) > 1 OR length(ref38) > 1 OR length(alt38) > 1"
)
# ADR-0071: the sections this version writes to and reads from the identity
# sidecar; a change to any of them is a new kind.
_SIDECAR_KIND = "rsid_identity:2"
# A moved row's sidecar key is its chromosome's index times this, plus its
# trimmed position; a position outside [0, _POSITION_SPAN) gets no sidecar.
_POSITION_SPAN = 1 << 40


def snv_form(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """A row as its single-base variant where padding is all that makes it longer.

    ``CG>CA`` at POS-1 and ``GT>AT`` at POS both read as ``G>A`` at POS
    (trimmed as the input is, ADR-0047). A genuine indel or MNV, and a row
    that is already single-base, is returned as stored.
    """
    if len(ref) == 1 and len(alt) == 1:
        return pos, ref, alt
    if not ref or not alt:
        return pos, ref, alt
    at, trimmed_ref, trimmed_alt = trim_allele_pair(pos, ref, alt)
    if trimmed_ref in _BASES and trimmed_alt in _BASES:
        return at, trimmed_ref, trimmed_alt
    return pos, ref, alt


def _scan_multi_base(
    rows: Iterable[tuple],
) -> tuple[dict[str, dict[Locus, list[tuple]]], set[str]]:
    """The moved rows per build by trimmed locus, in row order, and the trimmed-REF changes.

    A row is moved on a build when its single-base form (``snv_form``) stands
    at another position. Its rsID is a trimmed-REF change when the two
    builds' trimmed REFs are different single bases.
    """
    moved: dict[str, dict[Locus, list[tuple]]] = {b: {} for b in _BUILD_FIELDS}
    ref_differs: set[str] = set()
    for row in rows:
        trimmed = {}
        for b, (pos_i, ref_i, alt_i) in _BUILD_FIELDS.items():
            at, ref, alt = snv_form(row[pos_i], row[ref_i], row[alt_i])
            trimmed[b] = ref
            if at != row[pos_i] and len(ref) == 1 and len(alt) == 1:
                moved[b].setdefault((row[2], at), []).append(row)
        r37, r38 = trimmed["GRCh37"], trimmed["GRCh38"]
        if len(r37) == 1 and len(r38) == 1 and r37 != r38:
            ref_differs.add(row[1])
    return moved, ref_differs


# Build -> (position, ref, alt) column names. Fixed mapping, never user input.
_COLUMNS: dict[str, tuple[str, str, str]] = {
    "GRCh37": ("pos37", "ref37", "alt37"),
    "GRCh38": ("pos38", "ref38", "alt38"),
}

Locus = tuple[str, int]
Key = tuple[str, int, str, str]
ForwardSite = tuple[str, int, frozenset[str]]
# rsid -> (chrom, pos37, ref37, pos38, ref38, same_strand); same_strand is
# None where the strand relation between the builds cannot be told.
ReferenceSite = tuple[str, int, str, int, str, bool | None]


def strand_relation(alleles37: set[str], alleles38: set[str], palindromic: bool) -> bool | None:
    """True for the same strand on both builds, False for inverted, None when it cannot be told.

    ``alleles37`` and ``alleles38`` are an rsID's REF and ALTs on each
    build, as ``pair_alleles`` pairs them. A site flagged palindromic, or
    whose allele sets fit both readings or neither, decides nothing.
    """
    if palindromic:
        return None
    same = alleles37 == alleles38
    inverted = all(len(a) == 1 for a in alleles37 | alleles38) and alleles37 == {
        complement(a) for a in alleles38
    }
    if same == inverted:
        return None
    return same


def on_other_strand(allele: str, same_strand: bool) -> str:
    """``allele`` as the other build writes it, given the strand relation."""
    return allele if same_strand else complement(allele)


class RsidIdentityAnnotator(Annotator):
    """Per-build placements and allele pairing for annotator rsIDs."""

    name: ClassVar[str] = "rsid_identity"
    display_name: ClassVar[str] = "dbSNP rsID identity"
    attribution: ClassVar[str] = "dbSNP"
    requires_download: ClassVar[bool] = True
    server_driven_freshness: ClassVar[bool] = False
    license: ClassVar[LicenseDescriptor] = LicenseDescriptor(
        spdx="public-domain",
        license_url="https://www.ncbi.nlm.nih.gov/home/about/policies/",
        attribution_text="Cross-build rsID placements derived from NCBI dbSNP.",
        source_url="https://www.ncbi.nlm.nih.gov/snp/",
        commercial_ok=True,
    )

    def __init__(self, data_dir: Path) -> None:
        """Bind to the data directory."""
        super().__init__(data_dir)
        self._db_path = data_dir / RSID_IDENTITY_DB_FILENAME
        self._conn: sqlite3.Connection | None = None
        # Per build, the rows padded before their variant (``_moved_rows``).
        self._moved: dict[str, dict[Locus, list[tuple]]] = {}
        self._ref_differs: set[str] = set()
        # The sidecar (ADR-0071) once looked for, False before that; and,
        # per build, its moved-row index (chromosome indexes, sorted keys,
        # row ids) once read.
        self._sidecar: _sidecar.Sidecar | bool | None = False
        self._moved_index: dict[str, tuple[dict[str, int], array, array] | None] = {}
        # Per build, the sidecar's stored positions (L4), once read: the
        # chromosomes' spans over one sorted array; None without a sidecar.
        self._stored_index: dict[str, tuple[dict[str, tuple[int, int]], array] | None] = {}
        self._sidecar_differs: set[str] | None = None

    def _connection(self) -> sqlite3.Connection:
        if self._conn is None:
            if not self._db_path.exists():
                raise FileNotFoundError(
                    f"rsID identity cache not found at {self._db_path}. "
                    "Run `allelix db update` first."
                )
            self._conn = connect_readonly(self._db_path)
        return self._conn

    def setup(self) -> None:
        """Download the pre-built identity cache and verify its SHA-256."""
        if not RSID_IDENTITY_EXPECTED_SHA256:
            raise RuntimeError("no published cache is pinned in this build of allelix")
        # This setup's own download directory: another setup of the same
        # cache can neither replace nor remove the file it verifies.
        with owned_directory(self.data_dir, "rsid_identity") as staging:
            gz_path = staging / f"{RSID_IDENTITY_DB_FILENAME}.gz"
            download(RSID_IDENTITY_CACHE_URL, gz_path)
            verify_file_hash(gz_path, "sha256", RSID_IDENTITY_EXPECTED_SHA256)
            install_prebuilt_cache(
                gz_path,
                self._db_path,
                source_url=RSID_IDENTITY_CACHE_URL,
                remote_signal=f"sha256:{RSID_IDENTITY_EXPECTED_SHA256}",
            )

    def is_ready(self) -> bool:
        """True when the cache exists with the current schema version."""
        return self.cache_status().ready

    def cache_status(self) -> CacheStatus:
        """State of the identity cache (ADR-0048)."""
        return cache_state(
            self._db_path,
            RSID_IDENTITY_RECORD_NAME,
            tag=f"sv:{RSID_IDENTITY_SCHEMA_VERSION}",
            tables=("rsid_identity",),
            expected_source_sha256=RSID_IDENTITY_EXPECTED_SHA256,
        )

    def version(self) -> str | None:
        """Return the dbSNP build the cache was made from, or None."""
        info = get_database_info(self._db_path, RSID_IDENTITY_RECORD_NAME)
        return info["version"] if info else None

    def record_count(self) -> int | None:
        """Return the number of identity rows, or None."""
        info = get_database_info(self._db_path, RSID_IDENTITY_RECORD_NAME)
        return info["record_count"] if info else None

    def close(self) -> None:
        """Release the SQLite connection. Safe to call repeatedly."""
        if self._conn is not None:
            self._conn.close()
            self._conn = None
        self._moved = {}
        self._ref_differs = set()
        self._sidecar = False
        self._moved_index = {}
        self._sidecar_differs = None
        self._stored_index = {}

    def _loaded_sidecar(self) -> _sidecar.Sidecar | None:
        if self._sidecar is False:
            self._sidecar = _sidecar.load(self._db_path, RSID_IDENTITY_RECORD_NAME, _SIDECAR_KIND)
        return self._sidecar if isinstance(self._sidecar, _sidecar.Sidecar) else None

    def write_sidecars(self) -> list[str]:
        """Write the identity sidecar when it is missing or stale (``db update`` only).

        It holds the multi-base rows' scan (ADR-0071): per build, the moved
        rows' row ids by chromosome and trimmed position, in row order; and
        the trimmed-REF changes. Returns the file names written.
        """
        if not self.is_ready():
            return []
        if _sidecar.load(self._db_path, RSID_IDENTITY_RECORD_NAME, _SIDECAR_KIND) is not None:
            return []
        stamp = _sidecar.stamp_of(self._db_path, RSID_IDENTITY_RECORD_NAME)
        if stamp is None:
            return []
        moved, ref_differs = _scan_multi_base(self._connection().execute(_MULTI_BASE_SQL))
        chroms = sorted({chrom for by_locus in moved.values() for chrom, _pos in by_locus})
        index = {chrom: i for i, chrom in enumerate(chroms)}
        sections: dict[str, _sidecar.Section] = {
            "chroms": chroms,
            "ref_differs": sorted(ref_differs),
        }
        for build, (pos_col, _, _) in _COLUMNS.items():
            # Every position a row is stored at (L4), per chromosome over one
            # sorted array: a locus missing from it has no stored row.
            chromosomes: list[list] = []
            positions = array("i")
            for chrom, pos in self._connection().execute(
                f"SELECT DISTINCT chrom, {pos_col} FROM rsid_identity ORDER BY 1, 2"
            ):
                if not -(1 << 31) <= pos < 1 << 31:
                    return []
                if not chromosomes or chromosomes[-1][0] != chrom:
                    chromosomes.append([chrom, len(positions)])
                positions.append(pos)
            sections[f"stored_chromosomes_{build}"] = chromosomes
            sections[f"stored_positions_{build}"] = positions
        for build, by_locus in moved.items():
            keys, rowids = array("q"), array("q")
            for (chrom, pos), rows in sorted(
                by_locus.items(), key=lambda i: (index[i[0][0]], i[0][1])
            ):
                if not 0 <= pos < _POSITION_SPAN:
                    return []
                for row in rows:
                    keys.append(index[chrom] * _POSITION_SPAN + pos)
                    rowids.append(row[0])
            sections[f"moved_keys_{build}"] = keys
            sections[f"moved_rowids_{build}"] = rowids
        written = _sidecar.write(
            self._db_path, RSID_IDENTITY_RECORD_NAME, _SIDECAR_KIND, stamp, sections
        )
        self._sidecar = False
        self._stored_index = {}
        return [_sidecar.sidecar_path(self._db_path).name] if written else []

    def fetch_remote_signal(self) -> str | None:
        """Pinned prebuilt cache: no remote freshness signal."""
        return None

    def cached_remote_signal(self) -> str | None:
        """Pinned prebuilt cache: no remote freshness signal."""
        return None

    def annotate(self, variant: Variant) -> list[Annotation]:
        """Not used — the identity table never annotates. Always returns []."""
        return []

    def _moved_rows(self, build: str) -> dict[Locus, list[tuple]]:
        """The rows whose trimmed single-base variant stands at another position on ``build``.

        A row padded before its variant (``CG>CA`` at POS-1 for ``G>A`` at
        POS) is stored where a lookup by the variant's position does not
        find it. Found once, from the multi-base rows, by trimmed locus.
        """
        self._scan_multi_base_rows()
        return self._moved[build]

    def _trimmed_ref_differs(self) -> set[str]:
        """The rsIDs with a padded row whose two builds' REFs, trimmed, are different bases."""
        if self._sidecar_differs is None:
            found = self._loaded_sidecar()
            section = found.section("ref_differs") if found is not None else None
            if isinstance(section, list):
                self._sidecar_differs = set(section)
        if self._sidecar_differs is not None:
            return self._sidecar_differs
        self._scan_multi_base_rows()
        return self._ref_differs

    def _scan_multi_base_rows(self) -> None:
        """One pass over the multi-base rows: the moved rows and the trimmed-REF changes."""
        if self._moved:
            return
        self._moved, self._ref_differs = _scan_multi_base(
            self._connection().execute(_MULTI_BASE_SQL)
        )

    def _sidecar_moved_index(self, build: str) -> tuple[dict[str, int], array, array] | None:
        """The sidecar's moved rows on ``build``: chromosome indexes, sorted keys, row ids."""
        if build not in self._moved_index:
            found = self._loaded_sidecar()
            index = None
            if found is not None:
                chroms = found.section("chroms")
                keys = found.section(f"moved_keys_{build}")
                rowids = found.section(f"moved_rowids_{build}")
                if (
                    isinstance(chroms, list)
                    and isinstance(keys, array)
                    and isinstance(rowids, array)
                    and len(keys) == len(rowids)
                ):
                    index = ({chrom: i for i, chrom in enumerate(chroms)}, keys, rowids)
            self._moved_index[build] = index
        return self._moved_index[build]

    def _moved_at(self, build: str, loci: list[Locus]) -> list[tuple]:
        """The moved rows (``_moved_rows``) at each of ``loci`` in turn, each locus's in row order.

        From the sidecar's index, reading only those rows by row id; without
        a usable sidecar, from the scan of every multi-base row.
        """
        index = self._sidecar_moved_index(build)
        if index is not None:
            chroms, keys, rowids = index
            wanted: list[int] = []
            for chrom, pos in loci:
                i = chroms.get(chrom)
                if i is None or not 0 <= pos < _POSITION_SPAN:
                    continue
                key = i * _POSITION_SPAN + pos
                start = bisect_left(keys, key)
                wanted.extend(rowids[start : bisect_right(keys, key, start)])
            if not wanted:
                return []
            conn = self._connection()
            by_id: dict[int, tuple] = {}
            ids = sorted(set(wanted))
            for start in range(0, len(ids), _CHUNK):
                chunk = ids[start : start + _CHUNK]
                marks = ",".join("?" * len(chunk))
                for row in conn.execute(
                    f"SELECT {_ROW} FROM rsid_identity WHERE rowid IN ({marks})", chunk
                ):
                    by_id[row[0]] = row
            if all(rowid in by_id for rowid in wanted):
                return [by_id[rowid] for rowid in wanted]
        moved = self._moved_rows(build)
        return [row for locus in loci for row in moved.get(locus, ())]

    def _stored_loci(self, build: str, loci: list[Locus]) -> list[Locus]:
        """The sorted ``loci`` a row is stored at on ``build`` (L4): all without a sidecar.

        A locus the sidecar lacks has no stored row, so its query would
        return nothing. Rows padded before a locus are found by
        ``_moved_at`` at every asked locus.
        """
        if build not in self._stored_index:
            self._stored_index[build] = None
            found = self._loaded_sidecar()
            chromosomes = found.section(f"stored_chromosomes_{build}") if found else None
            values = found.section(f"stored_positions_{build}") if found else None
            if isinstance(chromosomes, list) and isinstance(values, array):
                bounds = [start for _, start in chromosomes] + [len(values)]
                spans = {
                    chrom: (start, bounds[i + 1]) for i, (chrom, start) in enumerate(chromosomes)
                }
                self._stored_index[build] = (spans, values)
        stored = self._stored_index[build]
        if stored is None:
            return loci
        index, positions = stored
        out: list[Locus] = []
        for chrom, pos in loci:
            span = index.get(chrom)
            if span is None:
                continue
            at = bisect_left(positions, pos, *span)
            if at < span[1] and positions[at] == pos:
                out.append((chrom, pos))
        return out

    def _rows_at_loci(self, build: str, loci: set[Locus]) -> list[tuple]:
        """Every row (``_ROW``) whose variant, read trimmed (``snv_form``), stands at a locus.

        The rows stored at each locus whose trimmed form stays there, and
        the rows padded before it (``_moved_rows``), whatever the padding.
        """
        if build not in _COLUMNS or not loci:
            return []
        pos_col = _COLUMNS[build][0]
        pos_i, ref_i, alt_i = _BUILD_FIELDS[build]
        conn = self._connection()
        locus_list = sorted(loci)
        by_chrom: dict[str, list[int]] = {}
        for chrom, pos in self._stored_loci(build, locus_list):
            by_chrom.setdefault(chrom, []).append(pos)
        out: dict[int, tuple] = {}
        # Per chromosome, sorted: the rows come back by locus, then row id.
        for chrom in sorted(by_chrom):
            positions = by_chrom[chrom]
            for start in range(0, len(positions), _CHUNK):
                chunk = positions[start : start + _CHUNK]
                marks = ",".join("?" * len(chunk))
                for row in conn.execute(
                    f"SELECT {_ROW} FROM rsid_identity "
                    f"WHERE chrom = ? AND {pos_col} IN ({marks}) ORDER BY {pos_col}, rowid",
                    (chrom, *chunk),
                ):
                    if snv_form(row[pos_i], row[ref_i], row[alt_i])[0] == row[pos_i]:
                        out[row[0]] = row
        for row in self._moved_at(build, locus_list):
            out[row[0]] = row
        return list(out.values())

    def alleles_at_loci(
        self, build: str, loci: set[Locus]
    ) -> dict[Locus, list[tuple[str, str, str]]]:
        """``(ref, alt, rsid)`` rows at each locus on ``build`` (resolver input)."""
        if build not in _COLUMNS:
            return {}
        pos_i, ref_i, alt_i = _BUILD_FIELDS[build]
        out: dict[Locus, list[tuple[str, str, str]]] = {}
        for row in self._rows_at_loci(build, loci):
            # A padded single-base row stands at its trimmed position.
            at, ref, alt = snv_form(row[pos_i], row[ref_i], row[alt_i])
            out.setdefault((row[2], at), []).append((ref, alt, row[1]))
        return out

    def palindromic_rsids(self, rsids: set[str]) -> set[str]:
        """Return the subset of rsids flagged palindromic in the identity table."""
        if not rsids or not self.is_ready():
            return set()
        conn = self._connection()
        wanted = sorted(rsids)
        out: set[str] = set()
        for start in range(0, len(wanted), _CHUNK):
            chunk = wanted[start : start + _CHUNK]
            marks = ",".join("?" * len(chunk))
            for (rsid,) in conn.execute(
                f"SELECT DISTINCT rsid FROM rsid_identity "
                f"WHERE rsid IN ({marks}) AND palindromic = 1",
                chunk,
            ):
                out.add(rsid)
        return out

    def reference_differing_sites(self) -> dict[str, ReferenceSite]:
        """The rsIDs whose GRCh37 and GRCh38 REFs are different single bases.

        ``rsid -> (chrom, pos37, ref37, pos38, ref38, same_strand)``. Either
        one build's reference carries the other's variant there (F5 rs6025),
        or the reference strand was inverted between the assemblies and the
        two REFs are one allele written on opposite strands. ``same_strand``
        (``strand_relation`` over all the rsID's rows) tells which spelling
        an allele from one build has on the other; None where it cannot be
        told, and nothing may then be carried across. An rsID whose rows
        disagree on the placement or the REFs is left out. Read once, for
        ``ReferenceCarriedFallback``.
        """
        if not self.is_ready():
            return {}
        found: dict[str, set[tuple[str, int, str, int, str]]] = {}
        alleles: dict[str, tuple[set[str], set[str]]] = {}
        palindromic: set[str] = set()
        # Candidates: an rsID with a row whose stored REFs differ, and one
        # whose padded row trims to different REFs though the stored ones are
        # equal (``_trimmed_ref_differs``). Every row of a candidate is read,
        # trimmed (``snv_form``), so the checks below see them all.
        conn = self._connection()
        rows = list(
            conn.execute(
                "SELECT rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38, palindromic "
                "FROM rsid_identity WHERE rsid IN (SELECT rsid FROM rsid_identity "
                "WHERE ref37 <> ref38)"
            )
        )
        stored = {row[0] for row in rows}
        extra = sorted(self._trimmed_ref_differs() - stored)
        for start in range(0, len(extra), _CHUNK):
            chunk = extra[start : start + _CHUNK]
            marks = ",".join("?" * len(chunk))
            rows.extend(
                conn.execute(
                    "SELECT rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38, "
                    f"palindromic FROM rsid_identity WHERE rsid IN ({marks})",
                    chunk,
                )
            )
        for rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38, flag in rows:
            pos37, ref37, alt37 = snv_form(pos37, ref37, alt37)
            pos38, ref38, alt38 = snv_form(pos38, ref38, alt38)
            found.setdefault(rsid, set()).add((chrom, pos37, ref37, pos38, ref38))
            sets = alleles.setdefault(rsid, (set(), set()))
            sets[0].update((ref37, alt37))
            sets[1].update((ref38, alt38))
            if flag:
                palindromic.add(rsid)
        out: dict[str, ReferenceSite] = {}
        for rsid, sites in found.items():
            if len(sites) != 1:
                continue
            chrom, pos37, ref37, pos38, ref38 = next(iter(sites))
            if len(ref37) != 1 or len(ref38) != 1 or ref37 == ref38:
                continue
            same = strand_relation(*alleles[rsid], rsid in palindromic)
            out[rsid] = (chrom, pos37, ref37, pos38, ref38, same)
        return out

    def normal_alleles_on_other_build(self, carried: dict[str, str], build: str) -> dict[str, str]:
        """The normal allele at rsIDs whose ``build`` reference carries a variant allele.

        ``carried`` maps each rsID to the allele ``build``'s reference
        carries (ClinVar's REF == ALT row; T at F5 rs6025 on GRCh37). The
        normal allele is the other build's REF, written on ``build``'s
        strand: every identity row of the rsID must agree on both REFs,
        ``build``'s REF must be the carried allele, the other REF one base,
        and the strand relation between the builds decided
        (``strand_relation``). A row flagged palindromic decides no strand,
        so such an rsID abstains, rs6025 included (dbSNP lists every base
        there). So does an rsID whose other REF, on ``build``'s strand, is
        the carried allele itself: the reference did not change. Used by
        ClinVar when only one ClinVar build is installed.
        """
        if not carried or build not in _COLUMNS or not self.is_ready():
            return {}
        conn = self._connection()
        wanted = sorted(carried)
        refs: dict[str, set[tuple[str, str]]] = {}
        alleles: dict[str, tuple[set[str], set[str]]] = {}
        palindromic: set[str] = set()
        for start in range(0, len(wanted), _CHUNK):
            chunk = wanted[start : start + _CHUNK]
            marks = ",".join("?" * len(chunk))
            for rsid, pos37, ref37, alt37, pos38, ref38, alt38, flag in conn.execute(
                f"SELECT rsid, pos37, ref37, alt37, pos38, ref38, alt38, palindromic "
                f"FROM rsid_identity WHERE rsid IN ({marks})",
                chunk,
            ):
                _, ref37, alt37 = snv_form(pos37, ref37, alt37)
                _, ref38, alt38 = snv_form(pos38, ref38, alt38)
                refs.setdefault(rsid, set()).add((ref37, ref38))
                sets = alleles.setdefault(rsid, (set(), set()))
                sets[0].update((ref37, alt37))
                sets[1].update((ref38, alt38))
                if flag:
                    palindromic.add(rsid)
        out: dict[str, str] = {}
        for rsid, pairs in refs.items():
            if len(pairs) != 1:
                continue
            ref37, ref38 = next(iter(pairs))
            ref, other_ref = (ref37, ref38) if build == "GRCh37" else (ref38, ref37)
            if ref != carried[rsid] or len(other_ref) != 1:
                continue
            same = strand_relation(*alleles[rsid], rsid in palindromic)
            if same is None:
                continue
            normal = on_other_strand(other_ref, same)
            if normal != ref:
                out[rsid] = normal
        return out

    def forward_sites(self, rsids: set[str], build: str) -> dict[str, ForwardSite]:
        """Each rsID's ``(chrom, pos, alleles)`` on ``build``: REF plus every ALT.

        The strand reference for GWAS and SNPedia alleles. An rsID
        whose rows disagree on the locus is left out, as are rsIDs the
        table does not hold. Nothing is returned when the cache is not ready.
        """
        if not rsids or build not in _COLUMNS or not self.is_ready():
            return {}
        pos_col, ref_col, alt_col = _COLUMNS[build]
        conn = self._connection()
        wanted = sorted(rsids)
        loci: dict[str, set[Locus]] = {}
        alleles: dict[str, set[str]] = {}
        for start in range(0, len(wanted), _CHUNK):
            chunk = wanted[start : start + _CHUNK]
            marks = ",".join("?" * len(chunk))
            for rsid, chrom, pos, ref, alt in conn.execute(
                f"SELECT rsid, chrom, {pos_col}, {ref_col}, {alt_col} "
                f"FROM rsid_identity WHERE rsid IN ({marks})",
                chunk,
            ):
                # A padded single-base row reads as its trimmed site.
                pos, ref, alt = snv_form(pos, ref, alt)
                loci.setdefault(rsid, set()).add((chrom, pos))
                alleles.setdefault(rsid, set()).update((ref, alt))
        return {
            rsid: (*next(iter(places)), frozenset(alleles[rsid]))
            for rsid, places in loci.items()
            if len(places) == 1
        }

    def loci_of_rsids(self, rsids: set[str]) -> dict[str, dict[str, Locus]]:
        """Each rsID's ``{build: (chrom, pos)}`` placement on GRCh37 and GRCh38.

        Used to watch high-value positions in gVCF reference blocks, which
        carry no rsIDs. rsIDs the table does not hold are absent.
        """
        if not rsids:
            return {}
        conn = self._connection()
        wanted = sorted(rsids)
        out: dict[str, dict[str, Locus]] = {}
        for start in range(0, len(wanted), _CHUNK):
            chunk = wanted[start : start + _CHUNK]
            marks = ",".join("?" * len(chunk))
            for rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 in conn.execute(
                f"SELECT DISTINCT rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 "
                f"FROM rsid_identity WHERE rsid IN ({marks})",
                chunk,
            ):
                out[rsid] = {
                    "GRCh37": (chrom, snv_form(pos37, ref37, alt37)[0]),
                    "GRCh38": (chrom, snv_form(pos38, ref38, alt38)[0]),
                }
        return out

    def placements(
        self, rsids: set[str]
    ) -> dict[str, list[tuple[str, int, str, str, int, str, str]]]:
        """Every identity row of each rsID: ``(chrom, pos37, ref37, alt37, pos38, ref38, alt38)``.

        rsIDs the table does not hold are absent; nothing is returned when
        the cache is not ready.
        """
        if not rsids or not self.is_ready():
            return {}
        conn = self._connection()
        wanted = sorted(rsids)
        out: dict[str, list[tuple[str, int, str, str, int, str, str]]] = {}
        for start in range(0, len(wanted), _CHUNK):
            chunk = wanted[start : start + _CHUNK]
            marks = ",".join("?" * len(chunk))
            for rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 in conn.execute(
                f"SELECT rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 "
                f"FROM rsid_identity WHERE rsid IN ({marks})",
                chunk,
            ):
                out.setdefault(rsid, []).append(
                    (chrom, *snv_form(pos37, ref37, alt37), *snv_form(pos38, ref38, alt38))
                )
        return out

    def iter_placements(
        self, rsids: Iterable[str]
    ) -> Iterator[tuple[str, str, int, str, str, int, str, str]]:
        """``placements`` as a stream: ``(rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38)``.

        The rsIDs are read and queried in chunks, so neither they nor the
        rows are held at once. Nothing when the cache is not ready.
        """
        if not self.is_ready():
            return
        conn = self._connection()
        chunk: list[str] = []
        for rsid in rsids:
            chunk.append(rsid)
            if len(chunk) == _CHUNK:
                yield from self._placement_rows(conn, chunk)
                chunk = []
        if chunk:
            yield from self._placement_rows(conn, chunk)

    def iter_build_placements_with_rsid(
        self, rsids: Iterable[str], build: str
    ) -> Iterator[tuple[str, str, int, str, str]]:
        """Single-build stream of ``(rsid, chrom, pos, ref, alt)`` for ``rsids``."""
        if not self.is_ready():
            return
        pos_col, ref_col, alt_col = _COLUMNS[build]
        conn = self._connection()
        chunk_size = 900  # 1 parameter per rsID; stays under SQLite's 999 limit
        sql_full = (
            f"SELECT rsid, chrom, {pos_col}, {ref_col}, {alt_col} "
            f"FROM rsid_identity WHERE rsid IN ({','.join('?' * chunk_size)})"
        )
        it = iter(rsids)
        while True:
            chunk = [r for _, r in zip(range(chunk_size), it, strict=False)]
            if not chunk:
                break
            sql = (
                sql_full
                if len(chunk) == chunk_size
                else (
                    f"SELECT rsid, chrom, {pos_col}, {ref_col}, {alt_col} "
                    f"FROM rsid_identity WHERE rsid IN ({','.join('?' * len(chunk))})"
                )
            )
            for row_rsid, chrom, pos, ref, alt in conn.execute(sql, chunk):
                if len(ref) == 1 and len(alt) == 1:
                    yield (row_rsid, chrom, pos, ref, alt)
                else:
                    yield (row_rsid, chrom, *snv_form(pos, ref, alt))

    def iter_build_placements(
        self, rsids: Iterable[str], build: str
    ) -> Iterator[tuple[str, int, str, str]]:
        """Single-build stream of ``(chrom, pos, ref, alt)`` for ``rsids``.

        Selects only the requested build's columns and skips ``snv_form`` on
        already single-base rows, avoiding double-build reads when building
        reference-target site indexes.
        """
        for _rsid, chrom, pos, ref, alt in self.iter_build_placements_with_rsid(rsids, build):
            yield (chrom, pos, ref, alt)

    @staticmethod
    def _placement_rows(
        conn: sqlite3.Connection, chunk: list[str]
    ) -> Iterator[tuple[str, str, int, str, str, int, str, str]]:
        marks = ",".join("?" * len(chunk))
        for rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 in conn.execute(
            f"SELECT rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38 "
            f"FROM rsid_identity WHERE rsid IN ({marks})",
            chunk,
        ):
            yield (rsid, chrom, *snv_form(pos37, ref37, alt37), *snv_form(pos38, ref38, alt38))

    def translate_to_grch38(self, keys37: set[Key]) -> dict[Key, Key]:
        """Map GRCh37 ``(chrom, pos, ref, alt)`` keys to their GRCh38 keys.

        A key translates only when exactly one GRCh38 key matches it, the
        allele is not the GRCh38 reference (there is no GRCh38 variant to
        look up), and the row's strand relation is not a guess. A row the
        table flags palindromic is a guess only where its GRCh37 and GRCh38
        reference bases differ; with equal references it translates as
        written. The flag marks a whole site, and the cache sets it on many
        three-allele sites whose pairs are not in doubt. Everything else
        abstains.
        """
        loci = {(chrom, pos) for chrom, pos, _ref, _alt in keys37}
        candidates: dict[Key, set[Key]] = {}
        for (
            _rowid,
            _rsid,
            chrom,
            pos37,
            ref37,
            alt37,
            pos38,
            ref38,
            alt38,
            palindromic,
        ) in self._rows_at_loci("GRCh37", loci):
            pos37, ref37, alt37 = snv_form(pos37, ref37, alt37)
            pos38, ref38, alt38 = snv_form(pos38, ref38, alt38)
            key37 = (chrom, pos37, ref37, alt37)
            if key37 not in keys37 or alt38 == ref38 or (palindromic and ref37 != ref38):
                continue
            candidates.setdefault(key37, set()).add((chrom, pos38, ref38, alt38))
        return {k: next(iter(v)) for k, v in candidates.items() if len(v) == 1}
