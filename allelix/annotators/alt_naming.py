"""Each ALT's one name at a site with more than one ALT.

A site with more than one ALT is a multi-ALT record, or records at one
position that one call joins (a split site). There each ALT is named, the
same whether or not it is called and in the report, ``ALLELIX_CLINVAR`` and
CSQ alike:

1. by ClinVar's own rsID for the ALT, where a row for it has one;
2. else by the rsID the identity table, or gnomAD's row for its exact REF
   and ALT, places on the ALT; of several, its own record's written rsID
   where it is one of them, else the first of the record's listed rsIDs that
   is, else the lowest-numbered;
3. else by the rsID its own record writes (one rsID, not a list), unless a
   ClinVar row's own rsID, the identity table or gnomAD binds that name to
   a different ALT of the site;
4. else by none.

A ClinVar row with its own rsID is named by it whatever this gives the ALT.
A plain single-ALT record is not named here: it keeps its own rule.
"""

from collections.abc import Iterable, Sequence
from dataclasses import dataclass

from allelix.parsers.split_site import _rsid_number


@dataclass(frozen=True)
class SiteAlt:
    """One ALT of a site, with the evidence that can name it."""

    key: tuple[int, str]  # its record's index and the ALT as that record writes it
    allele: tuple[int, str, str]  # the change, trimmed: two keys with one allele are one ALT
    written: str = ""  # its own record's one written rsID, or ""
    rows: tuple[str, ...] = ()  # ClinVar rows' own rsIDs for it, in row order
    placed: tuple[str, ...] = ()  # the rsIDs the identity table or gnomAD places on it
    listed: tuple[str, ...] = ()  # its own record's listed rsIDs, in the record's order


def name_alts(alts: Sequence[SiteAlt]) -> dict[tuple[int, str], str]:
    """Each ALT's name by the rule above, keyed by (record index, written ALT)."""
    out: dict[tuple[int, str], str] = {}
    for a in alts:
        if a.rows:
            out[a.key] = a.rows[0]
        elif a.placed:
            if a.written in a.placed:
                out[a.key] = a.written
            else:
                listed = [x for x in a.listed if x in a.placed]
                out[a.key] = listed[0] if listed else min(a.placed, key=_rsid_number)
        elif a.written and not _bound_elsewhere(a, alts):
            out[a.key] = a.written
        else:
            out[a.key] = ""
    return out


def _bound_elsewhere(alt: SiteAlt, alts: Iterable[SiteAlt]) -> bool:
    return any(
        alt.written in other.rows or alt.written in other.placed
        for other in alts
        if other.allele != alt.allele
    )


def one_written_rsid(id_column: str) -> str:
    """A record's one written rsID, or "" for none or a list of several."""
    ids = list(dict.fromkeys(i for i in id_column.split(";") if i.startswith("rs")))
    return ids[0] if len(ids) == 1 and ";" not in id_column.strip(";") else ""
