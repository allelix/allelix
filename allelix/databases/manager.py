# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""ClinVar VCF download, parse, and load into SQLite."""

from __future__ import annotations

import contextlib
import gzip
import hashlib
import http.client
import logging
import os
import re
import sqlite3
import time
import urllib.error
import urllib.parse
import urllib.request
import urllib.response
from dataclasses import dataclass
from pathlib import Path
from typing import IO, TYPE_CHECKING, NamedTuple, TypedDict

from allelix import __version__
from allelix.databases.cache_state import connect_readonly, is_wal
from allelix.databases.loader_utils import publish_cache, remove_side_files
from allelix.databases.schema import CLINVAR_SCHEMA
from allelix.databases.staging import owned_staging

if TYPE_CHECKING:
    from collections.abc import Iterator

logger = logging.getLogger(__name__)

# ADR-0021 per-build dispatch is preserved at the SQLite cache
# layer (clinvar.GRCh37.sqlite + clinvar.GRCh38.sqlite), but the source
# is a single TSV pair that carries rows for every supported Assembly.
# variant_summary.txt.gz holds per-(VariationID, Assembly) rows with
# position / ref / alt / rsID / gene; submission_summary.txt.gz holds
# per-SCV (VariationID, ClinicalSignificance, ReportedPhenotypeInfo,
# ReviewStatus, SCV ID) rows that join on VariationID. The loader
# emits one cache record per (variant, SCV) — the per-SCV pairing
# that the prior VCF loader's CLNSIG|CLNDN parse could not.
CLINVAR_VARIANT_SUMMARY_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
)
CLINVAR_SUBMISSION_SUMMARY_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/submission_summary.txt.gz"
)
CLINVAR_MIN_ROWS = {"GRCh37": 5_000_000, "GRCh38": 5_000_000}
INSERT_BATCH_SIZE = 5_000
DOWNLOAD_TIMEOUT_SECONDS = 60
SIGNAL_TIMEOUT_SECONDS = 15
DOWNLOAD_CHUNK_SIZE = 1024 * 1024
USER_AGENT = f"allelix/{__version__} (+https://github.com/allelix/allelix)"


class DatabaseInfo(TypedDict):
    """Cached database version metadata."""

    source_url: str
    version: str
    downloaded_at: str
    record_count: int
    remote_signal: str | None
    local_version_tag: str | None


# Everything a network reply can raise: transport errors (OSError, URLError
# among them), a cut or malformed reply (http.client.HTTPException: an
# IncompleteRead, a BadStatusLine), and a bad URL or body (ValueError). The
# freshness helpers catch all of them and never raise (ADR-0012, 2.6.1).
PROBE_ERRORS: tuple[type[Exception], ...] = (OSError, ValueError, http.client.HTTPException)


class HttpsOnlyRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Follow a redirect only to an HTTPS URL; refuse any other target before contacting it.

    Every hop is checked: an HTTPS redirect that leads on to plain HTTP (or
    FTP, ``file:``, ``data:``) is refused at that hop. The refusal is a
    ``URLError``, an OSError, so each caller's existing failure path applies:
    a freshness probe returns None and a download or CPIC fetch raises.
    The followed request keeps the original method: a HEAD freshness probe
    stays HEAD at every hop and a GET stays GET, whatever the Python version's
    urllib would choose (3.12 turns a redirected HEAD into GET).
    """

    def redirect_request(
        self,
        req: urllib.request.Request,
        fp: IO[bytes],
        code: int,
        msg: str,
        headers: http.client.HTTPMessage,
        newurl: str,
    ) -> urllib.request.Request | None:
        """The next request, only when ``newurl`` (resolved against the request) is HTTPS."""
        target = urllib.parse.urljoin(req.full_url, newurl)
        if urllib.parse.urlsplit(target).scheme.lower() != "https":
            # The refused reply is closed here: raising skips urllib's own
            # close of it, and a URLError carries no response to close.
            fp.close()
            raise urllib.error.URLError(
                f"refused a redirect from {req.full_url} to a non-HTTPS URL ({target})"
            )
        new = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new is not None and req.get_method() in ("HEAD", "GET"):
            new.method = req.get_method()
        return new


_HTTPS_OPENER = urllib.request.build_opener(HttpsOnlyRedirectHandler)


def open_url(
    request: urllib.request.Request, timeout: float
) -> http.client.HTTPResponse | urllib.response.addinfourl:
    """Open ``request`` under the HTTPS-only redirect policy: every download and probe uses this.

    Through Allelix's own opener, never urllib's process-wide one, which is
    left as it is: a redirect to any scheme but HTTPS is refused before contact.
    """
    return _HTTPS_OPENER.open(request, timeout=timeout)


def _probe_failed(url: str, exc: Exception) -> None:
    """Close an HTTP error's response and log why the probe failed, keeping its type."""
    if hasattr(exc, "close"):
        exc.close()
    logger.debug("Freshness probe of %s failed: %s: %s", url, type(exc).__name__, exc)


def fetch_remote_text(
    url: str, timeout: float = SIGNAL_TIMEOUT_SECONDS, *, max_bytes: int | None = None
) -> str | None:
    """Fetch a small text resource (e.g., a `.md5` file) and return its body.

    Returns None on any failure — `db update`'s freshness check treats
    `None` as "can't verify" and falls through to a "skip with notice".
    Never raises.
    """
    try:
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with open_url(request, timeout=timeout) as response:
            body = response.read() if max_bytes is None else response.read(max_bytes + 1)
            if max_bytes is not None and len(body) > max_bytes:
                return None
            return body.decode("utf-8", errors="replace")
    except PROBE_ERRORS as exc:
        _probe_failed(url, exc)
        return None


def head_request_headers(
    url: str, timeout: float = SIGNAL_TIMEOUT_SECONDS
) -> dict[str, str] | None:
    """Issue an HTTP HEAD and return the response headers as a plain dict.

    Header names are lowercased: HTTP names are case-insensitive (RFC 9110),
    and servers and CDNs spell them differently (``ETag``, ``etag``;
    ADR-0012). Returns None on any failure. Never raises.
    """
    try:
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT}, method="HEAD")
        with open_url(request, timeout=timeout) as response:
            return {name.lower(): value for name, value in response.headers.items()}
    except PROBE_ERRORS as exc:
        _probe_failed(url, exc)
        return None


# The HTTP fields of a freshness signal, in the order they decide (ADR-0012).
_HTTP_SIGNAL_FIELDS = ("etag", "lm")
_SIGNAL_FIELD_SPLIT = re.compile(r"\|(?=(?:etag|lm|cpic):)")
# A quoted ETag (RFC 9110 8.8.3), weak or strong: it may hold "|" and ":",
# never a double quote, so it ends at its closing quote.
_QUOTED_ETAG = re.compile(r'etag:((?:W/)?"[^"]*")(?:\||$)')


def http_signal(headers: dict[str, str]) -> str | None:
    """The freshness signal in a HEAD response: ``etag:…|lm:…``, either alone, or None.

    Both fields are kept when present, so a later check can compare
    whichever one the next response shares (ADR-0012). Header names are
    matched in any case.
    """
    named = {name.lower(): value for name, value in headers.items()}
    etag = (named.get("etag") or "").strip()
    last_modified = (named.get("last-modified") or "").strip()
    parts = [f"etag:{etag}"] * bool(etag) + [f"lm:{last_modified}"] * bool(last_modified)
    return "|".join(parts) or None


def _signal_fields(signal: str) -> tuple[str, dict[str, str]]:
    """A signal's prefix (``pgkb:`` for ClinPGx) and its ``field: value`` parts."""
    prefix = "pgkb:" if signal.startswith("pgkb:") else ""
    rest = signal[len(prefix) :]
    fields: dict[str, str] = {}
    # The ETag comes first. A quoted one is read whole, whatever it holds;
    # the other fields (an HTTP date, a CPIC date) hold no "|".
    quoted = _QUOTED_ETAG.match(rest)
    if quoted:
        fields["etag"] = quoted.group(1)
        rest = rest[quoted.end() :]
    for part in _SIGNAL_FIELD_SPLIT.split(rest) if rest else ():
        name, _, value = part.partition(":")
        fields[name] = value
    return prefix, fields


def compare_signals(cached: str, remote: str) -> str:
    """``"same"``, ``"changed"`` or ``"unknown"``: has the source changed (ADR-0012)?

    HTTP signals are compared field by field: on the ETag when both have
    one, else on Last-Modified. Any other field (ClinPGx's CPIC date) must
    also be equal. Signals sharing no HTTP field cannot be compared:
    ``"unknown"``, never a change by itself. Other signals (checksums) are
    compared whole.
    """
    if cached == remote:
        return "same"
    _, old = _signal_fields(cached)
    _, new = _signal_fields(remote)
    if not any(f in old for f in _HTTP_SIGNAL_FIELDS) or not any(
        f in new for f in _HTTP_SIGNAL_FIELDS
    ):
        return "changed"
    others = (old.keys() | new.keys()) - set(_HTTP_SIGNAL_FIELDS)
    # A transient CPIC outage must not look like a content change against a
    # cache that already holds good CPIC data: report "unknown" so `db update`
    # keeps the healthy cache until CPIC recovers (or the user passes --force).
    if old.get("cpic") not in (None, "unavailable") and new.get("cpic") == "unavailable":
        return "unknown"
    if any(old.get(f) != new.get(f) for f in others):
        return "changed"
    for field in _HTTP_SIGNAL_FIELDS:
        if field in old and field in new:
            return "same" if old[field] == new[field] else "changed"
    return "unknown"


def update_remote_signal(
    db_path: Path, name: str, remote_signal: str | None, *, content_hash: str | None = None
) -> bool:
    """Store a new freshness signal on a cache whose content is unchanged.

    With ``content_hash``, the signal is stored only while the cache at
    ``db_path`` still holds that content, checked in the same statement: a
    cache another refresh installed since keeps its own signal. Returns
    whether the signal was stored.
    """
    with contextlib.closing(sqlite3.connect(db_path)) as conn:
        if content_hash is None:
            cursor = conn.execute(
                "UPDATE database_versions SET remote_signal = ? WHERE name = ?",
                (remote_signal or "", name),
            )
        else:
            cursor = conn.execute(
                "UPDATE database_versions SET remote_signal = ? "
                "WHERE name = ? AND content_hash = ?",
                (remote_signal or "", name, content_hash),
            )
        conn.commit()
        return cursor.rowcount > 0


DOWNLOAD_MAX_RESUMES = 5
DOWNLOAD_RETRY_DELAYS: tuple[float, ...] = (0.2, 0.5, 1.0, 2.0, 4.0)
_CONTENT_RANGE_RE = re.compile(r"^bytes\s+(\d+)-(\d+)/(\d+|\*)$", re.IGNORECASE)
_RESUMABLE_HTTP_STATUSES = frozenset({408, 429, 500, 502, 503, 504})


def _extract_validators(headers: object) -> tuple[str | None, str | None]:
    """Return ``(strong_etag, last_modified)`` from HTTP response headers (RFC 9110)."""
    getter = getattr(headers, "get", None)
    if getter is None:
        return None, None
    etag = (getter("ETag") or getter("etag") or "").strip()
    strong_etag = etag if etag and not etag.startswith("W/") else None
    last_modified = (getter("Last-Modified") or getter("last-modified") or "").strip() or None
    return strong_etag, last_modified


def _select_if_range_validator(headers: object) -> tuple[str | None, str | None]:
    """Return ``(kind, value)`` for HTTP ``If-Range`` (``'etag'`` or ``'last_modified'``)."""
    strong_etag, last_modified = _extract_validators(headers)
    if strong_etag is not None:
        return "etag", strong_etag
    if last_modified is not None:
        return "last_modified", last_modified
    return None, None


def _parse_content_range(header: str, expected_start: int, url: str) -> tuple[int, int | None]:
    """Validate a 206 ``Content-Range`` header; return ``(range_len, total_or_none)``."""
    match = _CONTENT_RANGE_RE.match(header.strip())
    if not match:
        raise OSError(f"Invalid Content-Range header {header!r} from {url}")
    start = int(match.group(1))
    end = int(match.group(2))
    total_str = match.group(3)
    total = None if total_str == "*" else int(total_str)
    if start != expected_start or end < start or (total is not None and end >= total):
        raise OSError(
            f"Unexpected Content-Range {header!r} (expected start {expected_start}) from {url}"
        )
    return end - start + 1, total


def _is_resumable_error(exc: Exception) -> bool:
    """True for transient transport/server failures safe to resume via HTTP Range."""
    if isinstance(exc, urllib.error.HTTPError):
        return exc.code in _RESUMABLE_HTTP_STATUSES
    if isinstance(exc, urllib.error.URLError) and "refused a redirect" in str(exc):
        return False
    return isinstance(
        exc,
        (http.client.HTTPException, urllib.error.URLError, ConnectionError, TimeoutError, OSError),
    )


def download(
    url: str,
    dest: Path,
    *,
    max_resumes: int = DOWNLOAD_MAX_RESUMES,
    retry_delays: tuple[float, ...] = DOWNLOAD_RETRY_DELAYS,
) -> None:
    """Download `url` to `dest`. Streaming, resumable (HTTP Range), atomic, timeout-bounded.

    - Streams chunks directly to a `.part` file of this download's own beside
      `dest` (`owned_staging`; no in-memory copy).
    - On a mid-transfer drop or premature EOF after writing bytes, resumes with
      HTTP ``Range: bytes=<offset>-`` and ``If-Range`` (strong ETag or
      Last-Modified), verifying ``206 Partial Content`` ``Content-Range``
      offsets and total length fail-closed.
    - Sets a real User-Agent so CDNs don't reject the default python-urllib UA.
    - `os.replace`s the .part onto `dest` only after a full successful write,
      so a killed mid-download never leaves a half-file at the target name.
    """
    logger.info("Downloading %s -> %s", url, dest)
    # A partial file of this download's own (``owned_staging``): another
    # download to the same ``dest`` can neither publish nor remove it, and
    # it is removed on any failure or interruption.
    with owned_staging(dest, ".part") as part_path:
        offset = 0
        expected_total: int | None = None
        validator_kind: str | None = None
        validator: str | None = None
        resumes = 0
        range_ignored = False
        restarted_transfer = False
        from allelix.cli._progress import get_active_progress

        progress_emitter = get_active_progress()
        prev_stage = progress_emitter.current_stage if progress_emitter is not None else None
        if progress_emitter is not None:
            progress_emitter.current_stage = "db_download"
        progress_started = False
        try:
            while True:
                req_headers: dict[str, str] = {"User-Agent": USER_AGENT}
                if offset > 0:
                    if validator is not None:
                        req_headers["Range"] = f"bytes={offset}-"
                        req_headers["If-Range"] = validator
                    else:
                        # RFC 9110: without a validator (strong ETag or Last-Modified),
                        # a 206 resume cannot verify object identity; restart from byte 0.
                        offset = 0
                        expected_total = None
                        restarted_transfer = True
                request = urllib.request.Request(url, headers=req_headers)
                try:
                    response = open_url(request, timeout=DOWNLOAD_TIMEOUT_SECONDS)
                except urllib.error.HTTPError as exc:
                    if hasattr(exc, "close"):
                        exc.close()
                    if exc.code == 416 and offset > 0:
                        if expected_total is not None and offset == expected_total:
                            break
                        if resumes < max_resumes:
                            offset = 0
                            expected_total = None
                            validator_kind = None
                            validator = None
                            restarted_transfer = True
                            resumes += 1
                            continue
                    if offset > 0 and resumes < max_resumes and _is_resumable_error(exc):
                        if retry_delays:
                            time.sleep(retry_delays[min(resumes, len(retry_delays) - 1)])
                        resumes += 1
                        continue
                    raise
                except Exception as exc:
                    if hasattr(exc, "close"):
                        exc.close()
                    if (
                        offset > 0
                        and resumes < max_resumes
                        and not range_ignored
                        and _is_resumable_error(exc)
                    ):
                        logger.warning(
                            "Download resume request failed at %s bytes (%s); retrying",
                            f"{offset:,}",
                            exc,
                        )
                        if retry_delays:
                            time.sleep(retry_delays[min(resumes, len(retry_delays) - 1)])
                        resumes += 1
                        continue
                    raise

                bytes_read = 0
                expected_range_len: int | None = None
                stream_error: Exception | None = None
                with response:
                    status = getattr(response, "status", 200)
                    resp_etag, resp_lm = _extract_validators(response.headers)
                    resp_kind, resp_validator = _select_if_range_validator(response.headers)
                    if offset > 0 and status == 206:
                        if validator_kind == "etag":
                            if resp_etag is None or resp_etag != validator:
                                raise OSError(
                                    f"Remote validator missing or changed during HTTP 206 resume "
                                    f"(etag {validator!r} -> {resp_etag!r}) from {url}"
                                )
                        elif validator_kind == "last_modified":
                            if resp_lm is None or resp_lm != validator:
                                raise OSError(
                                    f"Remote validator missing or changed during HTTP 206 resume "
                                    f"(last-modified {validator!r} -> {resp_lm!r}) from {url}"
                                )
                        else:
                            raise OSError(
                                f"Remote validator missing during HTTP 206 resume from {url}"
                            )
                        cr_header = response.headers.get("Content-Range") or ""
                        expected_range_len, cr_total = _parse_content_range(cr_header, offset, url)
                        if cr_total is not None:
                            if expected_total is not None and cr_total != expected_total:
                                raise OSError(
                                    f"Remote file size changed during resume "
                                    f"({expected_total:,} -> {cr_total:,}) from {url}"
                                )
                            expected_total = cr_total
                        mode = "ab"
                    elif status in (200, None):
                        if offset > 0:
                            if (
                                resp_validator is not None
                                and validator is not None
                                and (resp_kind, resp_validator) != (validator_kind, validator)
                            ):
                                range_ignored = False
                            else:
                                range_ignored = True
                            validator_kind = resp_kind
                            validator = resp_validator
                            offset = 0
                            expected_total = None
                            restarted_transfer = True
                        else:
                            validator_kind = resp_kind
                            validator = resp_validator
                        cl = response.headers.get("Content-Length")
                        expected_total = int(cl) if cl is not None else None
                        mode = "wb"
                    else:
                        raise OSError(f"Unexpected HTTP status {status} from {url}")

                    if progress_emitter is not None and (
                        not progress_started or restarted_transfer
                    ):
                        progress_emitter.start(
                            "db_download",
                            f"Downloading {dest.name}",
                            total=expected_total,
                        )
                        progress_started = True
                        restarted_transfer = False
                    with part_path.open(mode) as out:
                        while True:
                            try:
                                chunk = response.read(DOWNLOAD_CHUNK_SIZE)
                            except (http.client.HTTPException, OSError) as exc:
                                stream_error = exc
                                break
                            if not chunk:
                                break
                            out.write(chunk)
                            bytes_read += len(chunk)
                            if progress_emitter is not None:
                                progress_emitter.progress(
                                    "db_download",
                                    current=offset + bytes_read,
                                    total=expected_total,
                                    message=f"Downloading {dest.name}",
                                )
                        out.flush()
                        try:
                            os.fsync(out.fileno())
                        except OSError:
                            logger.debug("fsync unsupported on this filesystem; continuing")

                actual_size = part_path.stat().st_size
                if stream_error is not None:
                    if (
                        actual_size > 0
                        and resumes < max_resumes
                        and not range_ignored
                        and _is_resumable_error(stream_error)
                    ):
                        offset = actual_size
                        logger.warning(
                            "Download interrupted at %s bytes (%s); resuming",
                            f"{offset:,}",
                            stream_error,
                        )
                        if retry_delays:
                            time.sleep(retry_delays[min(resumes, len(retry_delays) - 1)])
                        resumes += 1
                        continue
                    raise stream_error

                if expected_total is not None:
                    if expected_range_len is not None and bytes_read > expected_range_len:
                        raise OSError(
                            f"Download size mismatch: expected {expected_range_len:,} bytes "
                            f"for range, got {bytes_read:,} bytes from {url}"
                        )
                    if actual_size == expected_total:
                        break
                    if actual_size > expected_total:
                        raise OSError(
                            f"Download size mismatch: expected {expected_total:,} bytes, "
                            f"got {actual_size:,} bytes from {url}"
                        )
                    if (
                        actual_size > 0
                        and bytes_read > 0
                        and resumes < max_resumes
                        and not range_ignored
                    ):
                        offset = actual_size
                        logger.warning(
                            "Download stopped early at %s of %s bytes; resuming",
                            f"{offset:,}",
                            f"{expected_total:,}",
                        )
                        if retry_delays:
                            time.sleep(retry_delays[min(resumes, len(retry_delays) - 1)])
                        resumes += 1
                        continue
                    raise OSError(
                        f"Download truncated: expected {expected_total:,} bytes, "
                        f"got {actual_size:,} bytes from {url}"
                    )
                if expected_range_len is not None and bytes_read != expected_range_len:
                    if bytes_read > expected_range_len:
                        raise OSError(
                            f"Download size mismatch: expected {expected_range_len:,} bytes "
                            f"for range, got {bytes_read:,} bytes from {url}"
                        )
                    if (
                        actual_size > 0
                        and bytes_read > 0
                        and resumes < max_resumes
                        and not range_ignored
                    ):
                        offset = actual_size
                        logger.warning(
                            "Download range stopped early at %s of %s bytes; resuming",
                            f"{bytes_read:,}",
                            f"{expected_range_len:,}",
                        )
                        if retry_delays:
                            time.sleep(retry_delays[min(resumes, len(retry_delays) - 1)])
                        resumes += 1
                        continue
                    raise OSError(
                        f"Download truncated: expected {expected_range_len:,} bytes "
                        f"for range, got {bytes_read:,} bytes from {url}"
                    )
                break
            final_size = part_path.stat().st_size
            os.replace(part_path, dest)
            if progress_emitter is not None:
                progress_emitter.done(
                    "db_download",
                    f"Downloaded {dest.name}",
                    current=final_size,
                    total=expected_total or final_size,
                )
                if prev_stage is not None:
                    progress_emitter.current_stage = prev_stage
        except Exception as exc:
            if hasattr(exc, "close"):
                exc.close()
            raise


def verify_file_hash(path: Path, algorithm: str, expected_hex: str) -> None:
    """Verify a file's cryptographic hash and delete it on mismatch.

    Reads the file in streaming chunks to avoid loading multi-GB files
    into memory. On mismatch, deletes the file and raises ``OSError``.
    """
    h = hashlib.new(algorithm)
    with path.open("rb") as f:
        while chunk := f.read(DOWNLOAD_CHUNK_SIZE):
            h.update(chunk)
    actual = h.hexdigest()
    if actual != expected_hex:
        path.unlink(missing_ok=True)
        raise OSError(
            f"Integrity check failed for {path.name}: "
            f"expected {algorithm}:{expected_hex}, "
            f"got {algorithm}:{actual}"
        )


# --- per-SCV TSV loader ------------------------------------
#
# Column indices (zero-based) inside the TSV files, taken from the
# verified column-header rows fetched 2026-06-17 from
#   https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/
# Both files use `\t` as field separator and `#` as comment-line prefix.

# variant_summary.txt.gz — 43 columns. We only need a handful.
_VS_TYPE = 1  # "Type": "single nucleotide variant", "Deletion", ...
_VS_AGGREGATE = 6  # "ClinicalSignificance": ClinVar's aggregate classification
_VS_NAME = 2  # "Name": HGVS, e.g. "NM_000130.5(F5):c.1601G>A (p.Arg534Gln)"
_VS_RS = 9  # "RS# (dbSNP)"     — number only, no `rs` prefix
_VS_GENE_SYMBOL = 4  # "GeneSymbol"
_VS_REVIEW_STATUS = 24  # "ReviewStatus" — aggregate
_VS_ASSEMBLY = 16  # "Assembly"        — "GRCh37" / "GRCh38" / "NCBI36"
_VS_CHROMOSOME = 18  # "Chromosome"
_VS_VARIATION_ID = 30  # "VariationID"   — join key against submission_summary
_VS_POSITION_VCF = 31  # "PositionVCF"
_VS_REF_ALLELE_VCF = 32  # "ReferenceAlleleVCF"
_VS_ALT_ALLELE_VCF = 33  # "AlternateAlleleVCF"

# submission_summary.txt.gz — 16 columns.
_SS_VARIATION_ID = 0  # "VariationID"   — join key
_SS_CLIN_SIG = 1  # "ClinicalSignificance"  — per-SCV (single token)
_SS_REPORTED_PHENO = 5  # "ReportedPhenotypeInfo" — "MedGenID:Name" tuples
_SS_REVIEW_STATUS = 6  # "ReviewStatus" — per-SCV
_SS_SCV = 10  # "SCV"                   — submission accession
_SS_CONTRIBUTES = 15  # "ContributesToAggregateClassification"

# The header name each column index above must carry. The loader checks
# both files' header rows against these before reading a record, so an
# upstream column change fails the update instead of building a cache
# from shifted columns.
_VS_REQUIRED_COLUMNS: dict[int, str] = {
    _VS_TYPE: "Type",
    _VS_NAME: "Name",
    _VS_AGGREGATE: "ClinicalSignificance",
    _VS_GENE_SYMBOL: "GeneSymbol",
    _VS_RS: "RS# (dbSNP)",
    _VS_ASSEMBLY: "Assembly",
    _VS_CHROMOSOME: "Chromosome",
    _VS_REVIEW_STATUS: "ReviewStatus",
    _VS_VARIATION_ID: "VariationID",
    _VS_POSITION_VCF: "PositionVCF",
    _VS_REF_ALLELE_VCF: "ReferenceAlleleVCF",
    _VS_ALT_ALLELE_VCF: "AlternateAlleleVCF",
}
_SS_REQUIRED_COLUMNS: dict[int, str] = {
    _SS_VARIATION_ID: "VariationID",
    _SS_CLIN_SIG: "ClinicalSignificance",
    _SS_REPORTED_PHENO: "ReportedPhenotypeInfo",
    _SS_REVIEW_STATUS: "ReviewStatus",
    _SS_SCV: "SCV",
    _SS_CONTRIBUTES: "ContributesToAggregateClassification",
}

# Per-SCV review status ClinVar gives a submission it has flagged (for
# example as outdated or in error). Such submissions are not loaded.
_FLAGGED_REVIEW_STATUS = "flagged submission"

# Per-SCV review tiers, strongest first, as ClinVar ranks submissions when
# it computes an aggregate. A status not listed ranks below all of them.
_SUBMISSION_TIERS: dict[str, int] = {
    "practice guideline": 0,
    "reviewed by expert panel": 1,
    "criteria provided, single submitter": 2,
    "no assertion criteria provided": 3,
}
_UNRANKED_TIER = 4

_PATHOGENIC_CLNSIGS: frozenset[str] = frozenset(
    {
        "pathogenic",
        "likely pathogenic",
        "pathogenic/likely pathogenic",
        "pathogenic, low penetrance",
        "likely pathogenic, low penetrance",
    }
)

# Classifications of disease causation: the terms ClinVar's conflict rule
# compares. Drug response, risk factor, protective and the like are a
# different kind of classification.
_DISEASE_CLNSIGS: frozenset[str] = _PATHOGENIC_CLNSIGS | frozenset(
    {
        "uncertain significance",
        "likely benign",
        "benign",
        "benign/likely benign",
        "vus-high",
        "vus-mid",
        "vus-low",
        "conflicting classifications of pathogenicity",
        "no classifications from unflagged records",
    }
)

# ``outside_aggregate`` values in the cache.
CONTRIBUTES_TO_AGGREGATE = 0
OUTSIDE_AGGREGATE_AGREED = 1
OUTSIDE_AGGREGATE_CONFLICTING = 2


def aggregate_germline_term(aggregate: str) -> str:
    """The germline part of a ClinVar aggregate, lower-cased.

    ClinVar appends other kinds of classification after a semicolon:
    ``Conflicting classifications of pathogenicity; risk factor`` gives
    ``conflicting classifications of pathogenicity``.
    """
    return aggregate.split(";")[0].strip().lower()


_PATHOGENIC_AGGREGATE_PARTS = frozenset(
    {
        "pathogenic",
        "likely pathogenic",
        "pathogenic, low penetrance",
        "likely pathogenic, low penetrance",
    }
)


def is_pathogenic_aggregate(aggregate: str) -> bool:
    """True when ClinVar's aggregate is Pathogenic or Likely pathogenic (ADR-0050).

    Every ``/``-separated part of the germline term is Pathogenic or Likely
    pathogenic (low penetrance included): ``Pathogenic/Likely pathogenic;
    risk factor`` counts, ``Pathogenic/Likely risk allele`` and
    ``Conflicting classifications of pathogenicity`` do not.
    """
    # ClinVar's aggregate uses spaces; the per-submission form uses "_".
    term = aggregate_germline_term(aggregate).replace("_", " ")
    return bool(term) and all(
        part.strip() in _PATHOGENIC_AGGREGATE_PARTS for part in term.split("/")
    )


def is_disease_classification(aggregate: str) -> bool:
    """True when ClinVar's aggregate classifies disease causation.

    False when the top review tier gave another kind of classification
    (``drug response``, ``risk factor``, ``not provided``, ...), so the
    aggregate says nothing about pathogenicity. A combined term such as
    ``Uncertain significance/Uncertain risk allele`` counts as disease.
    """
    term = aggregate_germline_term(aggregate)
    return any(part.strip() in _DISEASE_CLNSIGS for part in term.split("/")) or (
        term in _DISEASE_CLNSIGS
    )


# Exact set of ClinicalSignificance values the TSV loader filters at ingest.
# These are values that ClinVar uses to mark SCVs with no actionable
# classification — placeholders ("-", "", "not specified") AND
# non-classification curatorial categories ("other", "association",
# "association not found") — AND that aren't in
# `allelix.annotators.clinvar._CLNSIG_MAGNITUDE` (so without this
# filter they'd land at the 5.0 default — equal to the analyze
# display floor — and surface to users as bogus annotations).
#
# Values intentionally NOT in this set:
#   - "not provided" / "not_provided" — already maps to 2.0 in
#     _CLNSIG_MAGNITUDE (safe below the floor); dropping at ingest
#     would lose real submitter records.
#   - "no classification for the single variant" — same.
#
# v2.2.1 added the three non-classification terms ("other",
# "association", "association not found"). The per-SCV TSV
# switch surfaced these from the underlying submission_summary
# rows where the old summarized data hid them; they're meaningfully
# distinct from placeholders (a curator chose them) but equally
# unactionable as report content.
#
# The protocol's §7b significance-sentinel ship-gate scans the
# same set to verify the loader's commitment against the live cache.
# Keep both in sync.
_CLINVAR_PLACEHOLDER_CLNSIGS: frozenset[str] = frozenset(
    {
        "",
        "-",
        "not specified",
        "no classification provided",
        # non-classification curatorial terms — kept out of
        # _CLNSIG_MAGNITUDE deliberately (they aren't classifications)
        # and out of _BENIGN_CLNSIGS (they aren't benign; the repute
        # work must not see them as "good").
        "other",
        "association",
        "association not found",
    }
)


# Per-SCV classifications dropped from normal-allele records whose VCF
# alleles differ on the build (see ``describes_reference_allele``).
_NORMAL_ALLELE_DROPPED_CLNSIGS: frozenset[str] = frozenset(
    {
        "pathogenic",
        "likely pathogenic",
        "pathogenic/likely pathogenic",
        "pathogenic, low penetrance",
        "likely pathogenic, low penetrance",
    }
)

_HGVS_ALLELE = re.compile(r"\b[cgmn]\.([^\s(]+)")


def describes_reference_allele(name: str) -> bool:
    """Return True when a ClinVar record's HGVS name describes the reference sequence.

    ClinVar writes the normal (reference-sequence) allele as ``c.N=``, for
    example ``NM_000130.5(F5):c.1601=``. Only the nucleotide description
    counts: a synonymous protein change such as ``c.123A>G (p.Leu41=)``
    describes a real variant.
    """
    match = _HGVS_ALLELE.search(name)
    return match is not None and match.group(1).endswith("=")


def _open_tsv(path: Path) -> Iterator[list[str]]:
    """Stream a (possibly-gzipped) tab-delimited TSV, skipping comment lines."""
    opener: object = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as fh:  # type: ignore[operator]
        for raw in fh:
            line = raw.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            yield line.split("\t")


class ClinVarFormatError(RuntimeError):
    """A ClinVar TSV does not have the columns the loader reads."""


def _read_header(path: Path) -> list[str] | None:
    """Return the column names of a ClinVar TSV, or None when it has no header row.

    The header is the last ``#`` comment line holding a tab before the
    first record. submission_summary precedes it with ``#`` lines that
    explain each column and hold no tab.
    """
    opener: object = gzip.open if path.suffix == ".gz" else open
    header: list[str] | None = None
    with opener(path, "rt", encoding="utf-8") as fh:  # type: ignore[operator]
        for raw in fh:
            line = raw.rstrip("\n")
            if not line:
                continue
            if not line.startswith("#"):
                break
            if "\t" in line:
                header = line.lstrip("#").split("\t")
    return header


def check_tsv_header(path: Path, required: dict[int, str]) -> None:
    """Raise ``ClinVarFormatError`` unless each required column has its expected name.

    The loader reads columns by position. A renamed, inserted or removed
    column upstream would otherwise shift every value it reads, skip every
    record, and leave an empty cache that reports ready.
    """
    header = _read_header(path)
    if header is None:
        msg = f"{path.name}: no header row; cannot confirm the ClinVar column layout"
        raise ClinVarFormatError(msg)
    for index, name in sorted(required.items()):
        found = header[index].strip() if index < len(header) else None
        if found != name:
            msg = (
                f"{path.name}: column {index + 1} is {found!r}, expected {name!r}; "
                "the ClinVar file layout has changed"
            )
            raise ClinVarFormatError(msg)


def _is_medgen_id(text: str) -> bool:
    """A MedGen concept ID (``C0856761``, ``CN169374``) or ``na``; not a name."""
    if text == "na":
        return True
    digits = text[2:] if text.startswith("CN") else text[1:] if text.startswith("C") else ""
    return digits.isdigit()


def clinvar_condition_names(field: str) -> str:
    """The condition names of a ClinVar cell, ``; ``-joined, without MedGen IDs.

    submission_summary's ``ReportedPhenotypeInfo`` lists ``MedGenID:Name``
    tuples. Most cells separate them with ``|``, some with ``;``, and some
    mix the two, so both separate conditions. ``MedGenID`` is ``na`` when
    there is none. Only the ID is removed: a prefix before the first colon
    is dropped when it is an ID, and a token that is only an ID is dropped.
    A name's own colon or ID-like word stays (``"C3 deficiency: severe"``,
    ``"C1234567-like syndrome"``).

    The output is a fixed point, so it also cleans a condition an older
    loader wrote to a cache (which removed only the first ID) and a
    condition in an older report.

    Examples:
        ``"C3150901:Hereditary spastic paraplegia 48"``
            → ``"Hereditary spastic paraplegia 48"``
        ``"na:not provided"`` → ``"not provided"``
        ``"C1|C2:Cond A;C3:Cond B"`` → ``"Cond A; Cond B"``
    """
    if not field or field == "-":
        return ""
    parts = []
    for group in field.split("|"):
        for token in group.split(";"):
            token = token.strip()
            prefix, colon, rest = token.partition(":")
            if colon and _is_medgen_id(prefix.strip()):
                token = rest.strip()
            elif _is_medgen_id(token):
                continue
            if token and token != "-":
                parts.append(token)
    return "; ".join(parts)


def _decode_reported_phenotype(field: str) -> str:
    """Strip MedGen IDs from a ``ReportedPhenotypeInfo`` cell (``clinvar_condition_names``)."""
    return clinvar_condition_names(field)


@dataclass(frozen=True)
class _OutrankedDecision:
    """ClinVar's conflict rule applied to a variant's outranked submissions.

    ``tier`` is the strongest review tier among the outranked, non-flagged
    disease classifications; only that tier is judged, as ClinVar judges
    the aggregate. ``counts`` holds each classification's count within it,
    ``total`` their sum, and ``agreed`` is True when every one is P/LP.
    """

    tier: int
    counts: dict[str, int]
    total: int
    agreed: bool


class _Submission(NamedTuple):
    """One submission_summary row the loader keeps (not flagged, not a placeholder)."""

    significance: str
    review_status: str
    contributes: bool
    reported_phenotype: str

    @property
    def sig(self) -> str:
        return self.significance.lower()

    @property
    def tier(self) -> int:
        return _SUBMISSION_TIERS.get(self.review_status.lower(), _UNRANKED_TIER)


@dataclass
class _IngestCounts:
    """What each stage of one ClinVar build kept, for the build log (2.5.2).

    ``variant_rows``: variant_summary rows accepted for the build;
    ``submission_rows``: submission_summary rows kept (not flagged, not a
    placeholder classification); ``join_hits`` / ``join_misses``: the
    VariationID groups looked up in variant_summary, found or not;
    ``yielded``: cache records produced; ``inserted``: rows SQLite stored;
    ``final``: the candidate's row count. None is a stage not reached.
    """

    variant_rows: int = 0
    submission_rows: int = 0
    join_hits: int = 0
    join_misses: int = 0
    yielded: int = 0
    inserted: int | None = None
    final: int | None = None

    def text(self) -> str:
        """The counts as one log line's ``label: value`` pairs."""

        def shown(value: int | None) -> str:
            return "not reached" if value is None else f"{value:,}"

        return (
            f"variant rows accepted: {self.variant_rows:,}; "
            f"submission rows accepted: {self.submission_rows:,}; "
            f"join hits: {self.join_hits:,}; join misses: {self.join_misses:,}; "
            f"records yielded: {self.yielded:,}; rows inserted: {shown(self.inserted)}; "
            f"final count: {shown(self.final)}"
        )


# The ClinVar build log in the data directory: every build's source hashes
# and stage counts, appended whatever the outcome (2.5.2). It needs no
# logging setup, so ``db update`` and the automatic refresh both keep it.
CLINVAR_BUILD_LOG = "clinvar-build.log"


def _append_build_log(path: Path | None, line: str) -> None:
    """Append one timestamped line to the build log; a log that cannot be written is skipped."""
    if path is None:
        return
    from datetime import UTC, datetime

    try:
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(f"{datetime.now(UTC).isoformat(timespec='seconds')} {line}\n")
    except OSError as exc:
        logger.warning("could not write the ClinVar build log %s: %s", path, exc)


def _source_evidence(path: Path) -> str:
    """``name: md5 <hex>, N bytes`` of a source file as it is on disk (compressed bytes)."""
    digest = hashlib.md5(usedforsecurity=False)
    size = 0
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
            size += len(chunk)
    return f"{path.name}: md5 {digest.hexdigest()}, {size:,} bytes"


def _variation_groups(
    path: Path, counts: _IngestCounts | None = None
) -> Iterator[tuple[int, list[_Submission]]]:
    """Yield each VariationID's kept submissions, one group at a time.

    submission_summary is sorted by VariationID, which lets the split and
    ADR-0045's tier rule be worked out per variant in one pass. A file that
    is not sorted raises ``ClinVarFormatError`` (the old cache is kept)
    rather than giving a variant two partial groups.
    """
    current: int | None = None
    group: list[_Submission] = []
    for cols in _open_tsv(path):
        if len(cols) <= _SS_CONTRIBUTES:
            continue
        try:
            variation_id = int(cols[_SS_VARIATION_ID].strip())
        except ValueError:
            continue
        if variation_id != current:
            if current is not None and variation_id < current:
                msg = (
                    f"{path.name}: VariationID {variation_id} follows {current}; "
                    "the file is no longer sorted by VariationID"
                )
                raise ClinVarFormatError(msg)
            if current is not None and group:
                yield current, group
            current, group = variation_id, []
        review = cols[_SS_REVIEW_STATUS].strip()
        significance = cols[_SS_CLIN_SIG].strip()
        # ClinVar has flagged the submission; it may still count toward the
        # aggregate when every submission on the variant is flagged ("no
        # classifications from unflagged records"). ClinVar's placeholder
        # values ("-", "not specified", ...) record no classification; a
        # case-insensitive match keeps "Not Specified" out too.
        if review.lower() == _FLAGGED_REVIEW_STATUS:
            continue
        if significance.lower() in _CLINVAR_PLACEHOLDER_CLNSIGS:
            continue
        if counts is not None:
            counts.submission_rows += 1
        group.append(
            _Submission(
                significance,
                review,
                cols[_SS_CONTRIBUTES].strip().lower() == "yes",
                cols[_SS_REPORTED_PHENO],
            )
        )
    if current is not None and group:
        yield current, group


def _decide_outranked(submissions: list[_Submission]) -> _OutrankedDecision | None:
    """ClinVar's tiered conflict rule over a variant's outranked submissions (ADR-0045).

    Only disease classifications count. Returns None when the strongest
    tier among them holds no P/LP submission.
    """
    disease = [s for s in submissions if not s.contributes and s.sig in _DISEASE_CLNSIGS]
    if not disease:
        return None
    top = min(s.tier for s in disease)
    counts: dict[str, int] = {}
    for s in disease:
        if s.tier == top:
            counts[s.sig] = counts.get(s.sig, 0) + 1
    pathogenic = sum(n for sig, n in counts.items() if sig in _PATHOGENIC_CLNSIGS)
    if pathogenic == 0:
        return None
    total = sum(counts.values())
    return _OutrankedDecision(top, counts, total, pathogenic == total)


def _group_records(
    variation_id: int,
    group: list[_Submission],
    variant: tuple,
    *,
    outranked: _OutrankedDecision | None,
    aggregate_only: bool,
) -> Iterator[dict[str, object]]:
    """The cache records for one variant's kept submissions.

    Each carries ClinVar's aggregate and the submitter split: how many of
    the contributing submissions gave its classification, of how many. An
    outranked submission (ADR-0045) is kept only when ``outranked`` holds a
    decision for the variant, and only from the decided tier; its split
    counts that tier.
    """
    rsid, chromosome, position, ref, alt, gene, review_status_agg, normal, aggregate = variant
    counts: dict[str, int] = {}
    for s in group:
        if s.contributes:
            counts[s.sig] = counts.get(s.sig, 0) + 1
    contributing = sum(counts.values())
    for s in group:
        if normal and s.sig in _NORMAL_ALLELE_DROPPED_CLNSIGS:
            # A normal-allele record names the reference sequence; carrying
            # it is not a pathogenic finding (F5 c.1601=, written T>C on
            # GRCh37). Its other classifications stay as they are.
            continue
        same: int | None
        total: int | None
        if s.contributes:
            same, total, outside = counts[s.sig], contributing, CONTRIBUTES_TO_AGGREGATE
        elif outranked is not None and s.sig in _PATHOGENIC_CLNSIGS and s.tier == outranked.tier:
            same, total = outranked.counts.get(s.sig, 0), outranked.total
            outside = (
                OUTSIDE_AGGREGATE_AGREED if outranked.agreed else OUTSIDE_AGGREGATE_CONFLICTING
            )
        elif aggregate_only:
            continue
        else:
            same, total, outside = None, None, OUTSIDE_AGGREGATE_CONFLICTING
        yield {
            "rsid": rsid,
            "chromosome": chromosome,
            "position": position,
            "ref": ref,
            "alt": alt,
            "clinical_significance": s.significance,
            "condition": _decode_reported_phenotype(s.reported_phenotype),
            "gene": gene,
            # The per-SCV review status is more specific than the aggregate's.
            "review_status": s.review_status or review_status_agg,
            # ClinVar's review status of the variant as a whole: its stars.
            "aggregate_review_status": review_status_agg,
            "allele_id": variation_id,
            "aggregate": aggregate,
            "submitters_same": same,
            "submitters_total": total,
            "outside_aggregate": outside,
            "normal_allele": int(normal),
        }


def iter_clinvar_tsv_records(
    variant_summary_path: Path,
    submission_summary_path: Path,
    build: str,
    *,
    aggregate_only: bool = True,
    counts: _IngestCounts | None = None,
    temp_dir: Path | None = None,
) -> Iterator[dict[str, object]]:
    """Yield one cache record per (variant, SCV submission).

    Joins ``submission_summary.txt.gz`` (per-SCV rows) against
    ``variant_summary.txt.gz`` (per-(VariationID, Assembly) rows) for
    the requested ``build`` and emits one dict per matched submission
    keyed for the downstream cache writer.

    Why two files: ``submission_summary`` carries the true
    (ClinicalSignificance, ReportedPhenotypeInfo) pair for each SCV
    submission. ``variant_summary`` carries the position / ref / alt /
    rsID / gene per (variant, build). The legacy VCF loader's
    CLNSIG|CLNDN Frankenstein pairing (the VCF loader was removed in v2.2.0) is
    structurally absent here because each row is one submission.

    Memory: the variant_summary index uses a temp on-disk SQLite, NOT
    a Python dict. The full dataset is ~50M variants x ~150 bytes per
    dict entry = ~7.5 GB resident, which would OOM small CI runners
    and is wasteful on any host. SQLite's b-tree pages and OS-level
    caching keep peak memory in the low hundreds of MB regardless of
    input size.

    Args:
        variant_summary_path: Path to ``variant_summary.txt.gz`` (or .txt).
        submission_summary_path: Path to ``submission_summary.txt.gz``.
        build: Target genome build — ``"GRCh37"`` or ``"GRCh38"``. Rows
            from other Assembly values are skipped during the
            variant_summary pass.
        aggregate_only: When True (default), skip SCV submissions whose
            ``ContributesToAggregateClassification`` is not ``"yes"``,
            except the outranked P/LP submissions ADR-0045 keeps.
            submission_summary holds current submissions only; ``"no"``
            marks a submission outranked by a higher review tier, which
            ClinVar's aggregate uses alone. Set False to materialize every
            submission (forensic use, not production ingest); outranked
            rows not kept by ADR-0045 then carry
            ``OUTSIDE_AGGREGATE_CONFLICTING`` and no split.
        counts: When given, filled with each stage's count as the stream
            goes, for the build log (``_IngestCounts``).
        temp_dir: Directory for the temporary ``vs`` join index. Production
            builds pass the cache staging directory so the index stays on the
            cache filesystem instead of system ``TMPDIR`` and is removed by
            ``db clean`` after SIGKILL. When ``None``, falls back to the
            system temporary directory.

    Yields:
        Dicts shaped for the cache INSERT in ``load_clinvar_tsv``. The
        ``allele_id`` field is repurposed to carry the VariationID
        (per-variant integer, no per-SCV granularity).
    """
    import tempfile

    if build not in ("GRCh37", "GRCh38"):
        msg = f"unsupported build {build!r} — expected 'GRCh37' or 'GRCh38'"
        raise ValueError(msg)
    check_tsv_header(variant_summary_path, _VS_REQUIRED_COLUMNS)
    check_tsv_header(submission_summary_path, _SS_REQUIRED_COLUMNS)

    # Stream variant_summary into a temp SQLite indexed by VariationID
    # for the requested build only. Roughly halves the row count vs.
    # keeping both builds. A VariationID can have more than one placement
    # on a build (a pseudo-autosomal variant on X and on Y): each distinct
    # (chromosome, position) is kept, and an identical repeat once.
    #
    # When ``temp_dir`` is supplied (all production builds pass the cache's
    # staging directory), the index lives under an ``owned_staging`` name
    # on the cache filesystem instead of the system temp directory, so it
    # never fills a small tmpfs and ``db clean`` removes it after SIGKILL.
    with contextlib.ExitStack() as stack:
        if temp_dir is not None:
            tmp_path = stack.enter_context(
                owned_staging(temp_dir / f"clinvar.{build}.sqlite", ".tmp")
            )
        else:
            with tempfile.NamedTemporaryFile(suffix=".sqlite", delete=False) as tmp:
                tmp_path = Path(tmp.name)
            stack.callback(tmp_path.unlink, missing_ok=True)
        stack.callback(remove_side_files, tmp_path)
        with contextlib.closing(sqlite3.connect(tmp_path)) as tmp_conn:
            tmp_conn.executescript(
                "CREATE TABLE vs ("
                "  variation_id INTEGER NOT NULL, "
                "  rsid TEXT, "
                "  chromosome TEXT, "
                "  position INTEGER, "
                "  ref TEXT, "
                "  alt TEXT, "
                "  gene TEXT, "
                "  review_status TEXT, "
                "  normal_allele INTEGER, "
                "  aggregate TEXT, "
                "  PRIMARY KEY (variation_id, chromosome, position)"
                ") WITHOUT ROWID;"
            )
            # Variants whose aggregate is not a disease classification: their
            # outranked P/LP submissions may still be reported (ADR-0045).
            non_disease: set[int] = set()
            batch: list[tuple[object, ...]] = []
            for cols in _open_tsv(variant_summary_path):
                if len(cols) <= _VS_ALT_ALLELE_VCF:
                    continue
                if cols[_VS_ASSEMBLY] != build:
                    continue
                # A variant without an rsID (RS# -1) is kept with rsid "":
                # VCF input matches it by locus (ADR-0046).
                rs = cols[_VS_RS].strip()
                rsid = "" if not rs or rs == "-1" else f"rs{rs}"
                pos_str = cols[_VS_POSITION_VCF].strip()
                if not pos_str or pos_str == "-1":
                    continue
                try:
                    position = int(pos_str)
                except ValueError:
                    continue
                ref = cols[_VS_REF_ALLELE_VCF].strip()
                alt = cols[_VS_ALT_ALLELE_VCF].strip()
                if not ref or ref in ("-", "na") or not alt or alt in ("-", "na"):
                    # Skip rows without VCF-style ref/alt — these are
                    # complex or copy-number variants the SNV-shaped
                    # cache can't represent. Logged at debug, not warn,
                    # because they're expected (typical clinvar load
                    # drops ~5% of rows here).
                    continue
                try:
                    variation_id = int(cols[_VS_VARIATION_ID].strip())
                except (ValueError, IndexError):
                    continue
                normal_allele = describes_reference_allele(cols[_VS_NAME])
                if ref == alt and cols[_VS_TYPE].strip() != "single nucleotide variant":
                    # A non-SNV with REF == ALT has no alleles on this build.
                    # An SNV with REF == ALT names the allele this build's
                    # reference carries: a variant allele (F5 c.1601G>A on
                    # GRCh37) or, for a normal-allele record, the normal one
                    # (CASP12 rs497116 on GRCh37). Both are kept, so a record
                    # reads the same on both builds; ``normal_allele`` tells
                    # them apart.
                    continue
                gene = cols[_VS_GENE_SYMBOL].strip()
                if " " in gene:
                    # Not a symbol: ClinVar's placeholder for a region,
                    # "covers 10 genes, none of which curated to show
                    # dosage sensitivity". Symbol lists are ";"-joined.
                    gene = ""
                aggregate = cols[_VS_AGGREGATE].strip()
                if not is_disease_classification(aggregate):
                    non_disease.add(variation_id)
                if counts is not None:
                    counts.variant_rows += 1
                batch.append(
                    (
                        variation_id,
                        rsid,
                        cols[_VS_CHROMOSOME].strip(),
                        position,
                        ref,
                        alt,
                        gene,
                        cols[_VS_REVIEW_STATUS].strip(),
                        int(normal_allele),
                        aggregate,
                    )
                )
                if len(batch) >= INSERT_BATCH_SIZE:
                    tmp_conn.executemany(
                        "INSERT OR IGNORE INTO vs VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                        batch,
                    )
                    batch.clear()
            if batch:
                tmp_conn.executemany(
                    "INSERT OR IGNORE INTO vs VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    batch,
                )
            tmp_conn.commit()

            # Second pass: stream submission_summary one VariationID at a
            # time, look the variant up once, emit its kept submissions.
            cursor = tmp_conn.cursor()
            for variation_id, group in _variation_groups(submission_summary_path, counts):
                if (
                    aggregate_only
                    and not any(s.contributes for s in group)
                    and (variation_id not in non_disease)
                ):
                    continue
                placements = cursor.execute(
                    "SELECT rsid, chromosome, position, ref, alt, gene, review_status, "
                    "normal_allele, aggregate FROM vs WHERE variation_id = ? "
                    "ORDER BY chromosome, position",
                    (variation_id,),
                ).fetchall()
                if counts is not None:
                    if not placements:
                        counts.join_misses += 1
                    else:
                        counts.join_hits += 1
                outranked = _decide_outranked(group) if variation_id in non_disease else None
                # Each placement gets its own copy of the variant's
                # submissions; the submitter split stays per submission.
                for row in placements:
                    for record in _group_records(
                        variation_id,
                        group,
                        row,
                        outranked=outranked,
                        aggregate_only=aggregate_only,
                    ):
                        if counts is not None:
                            counts.yielded += 1
                        yield record


def load_clinvar_tsv(
    variant_summary_path: Path,
    submission_summary_path: Path,
    db_path: Path,
    build: str,
    *,
    source_url: str = "",
    remote_signal: str | None = None,
    aggregate_only: bool = True,
    min_rows: int = 0,
    previous_count: int | None = None,
    record_name: str = "clinvar",
    build_log: Path | None = None,
    allow_shrink: bool = False,
) -> str | None:
    """Build a ClinVar SQLite cache from the per-SCV TSV sources.

    Production ingest path for ClinVar. The annotator returns
    MULTIPLE Annotation objects per variant when multiple SCVs target
    the same (chrom, pos, ref, alt); the annotator-side reconciliation
    landed in v2.2.0.

    The cache is built beside ``db_path`` and replaces it only once it is
    complete, meets ``min_rows`` and at least 90% of ``previous_count``,
    and carries final metadata under ``record_name``. Production setup
    supplies the per-build policy and validates all selected candidates
    before publishing any. Direct synthetic builds can use smaller floors.
    ``build_log``, when given, gets the build's sources and stage counts
    appended (``CLINVAR_BUILD_LOG``), on every outcome.

    ``allow_shrink`` (``db update --allow-clinvar-shrink``) lifts the 90%
    floor for this build only; the fixed floor and the zero check stay.
    Returns the note recording an accepted shrink, or None.
    """
    with owned_staging(db_path, ".partial") as partial:
        note = _build_clinvar_cache(
            variant_summary_path,
            submission_summary_path,
            partial,
            build,
            source_url=source_url,
            remote_signal=remote_signal,
            aggregate_only=aggregate_only,
            min_rows=min_rows,
            previous_count=previous_count,
            record_name=record_name,
            build_log=build_log,
            allow_shrink=allow_shrink,
        )
        publish_cache(partial, db_path)
    return note


_CLINVAR_INSERT = (
    "INSERT INTO clinvar_variants "
    "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
    "review_status, aggregate_review_status, allele_id, aggregate, submitters_same, "
    "submitters_total, outside_aggregate, normal_allele) "
    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)"
)


def _build_clinvar_cache(
    variant_summary_path: Path,
    submission_summary_path: Path,
    db_path: Path,
    build: str,
    *,
    source_url: str,
    remote_signal: str | None,
    aggregate_only: bool,
    min_rows: int,
    previous_count: int | None,
    record_name: str,
    build_log: Path | None = None,
    allow_shrink: bool = False,
) -> str | None:
    """Write a new ClinVar cache at ``db_path``; raise when it holds no records.

    The build log gets each source's MD5 and size and every stage's count
    (``_IngestCounts``) on every exit: success, a floor refusal, or a
    failure after insertion, before the candidate is rolled back.
    """
    counts = _IngestCounts()
    sources = (
        f"ClinVar {build} build sources: {_source_evidence(variant_summary_path)}; "
        f"{_source_evidence(submission_summary_path)}"
    )
    logger.info("%s", sources)
    _append_build_log(build_log, sources)
    try:
        note = _write_clinvar_cache(
            variant_summary_path,
            submission_summary_path,
            db_path,
            build,
            counts,
            source_url=source_url,
            remote_signal=remote_signal,
            aggregate_only=aggregate_only,
            min_rows=min_rows,
            previous_count=previous_count,
            record_name=record_name,
            allow_shrink=allow_shrink,
        )
    except ClinVarFormatError as exc:
        # A refusal (floors, metadata) is part of the build's record.
        _append_build_log(build_log, str(exc))
        raise
    finally:
        line = f"ClinVar {build} build counts: {counts.text()}"
        logger.info("%s", line)
        _append_build_log(build_log, line)
    if note is not None:
        logger.warning("%s", note)
        _append_build_log(build_log, note)
    return note


def _write_clinvar_cache(
    variant_summary_path: Path,
    submission_summary_path: Path,
    db_path: Path,
    build: str,
    counts: _IngestCounts,
    *,
    source_url: str,
    remote_signal: str | None,
    aggregate_only: bool,
    min_rows: int,
    previous_count: int | None,
    record_name: str,
    allow_shrink: bool = False,
) -> str | None:
    """``_build_clinvar_cache``'s work, filling ``counts`` as it goes."""
    with contextlib.closing(sqlite3.connect(db_path)) as conn:
        conn.executescript(CLINVAR_SCHEMA)
        changes_before = conn.total_changes

        def insert(rows: list[tuple[object, ...]]) -> None:
            # The rows stored so far are kept whatever happens next: a later
            # source failure, or an SQL error inside this batch.
            try:
                conn.executemany(_CLINVAR_INSERT, rows)
            finally:
                counts.inserted = conn.total_changes - changes_before

        batch: list[tuple[object, ...]] = []
        for record in iter_clinvar_tsv_records(
            variant_summary_path,
            submission_summary_path,
            build,
            aggregate_only=aggregate_only,
            counts=counts,
            temp_dir=db_path.parent,
        ):
            batch.append(
                (
                    record["rsid"],
                    record["chromosome"],
                    record["position"],
                    record["ref"],
                    record["alt"],
                    record["clinical_significance"],
                    record["condition"],
                    record["gene"],
                    record["review_status"],
                    record["aggregate_review_status"],
                    record["allele_id"],
                    record["aggregate"],
                    record["submitters_same"],
                    record["submitters_total"],
                    record["outside_aggregate"],
                    record["normal_allele"],
                )
            )
            if len(batch) >= INSERT_BATCH_SIZE:
                insert(batch)
                batch.clear()
        if batch:
            insert(batch)
        counts.inserted = conn.total_changes - changes_before
        record_count = conn.execute("SELECT COUNT(*) FROM clinvar_variants").fetchone()[0]
        counts.final = record_count
        relative_floor = (9 * previous_count + 9) // 10 if previous_count is not None else 0
        hard_refusal = record_count == 0 or record_count < min_rows
        shrunk = record_count < relative_floor
        if hard_refusal or (shrunk and not allow_shrink):
            problem = (
                "the source files gave no records (0 rows)"
                if record_count == 0
                else f"candidate has {record_count:,} rows"
            )
            # Only the 90% floor can be lifted, and only for one run.
            override = (
                "; to accept a smaller release once, run `allelix db update "
                "--allow-clinvar-shrink`"
                if not hard_refusal
                else ""
            )
            raise ClinVarFormatError(
                f"ClinVar {build}: {problem}; "
                f"old count {previous_count if previous_count is not None else 'absent'}; "
                f"requires fixed floor {min_rows:,} and 90% floor {relative_floor:,}; "
                f"existing caches kept{override}"
            )
        from datetime import UTC, datetime

        from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION

        # Build identity/count metadata is required even when freshness is unknown.
        build_date = datetime.now(UTC).strftime("%Y-%m-%d")
        tag = f"iv:{CLINVAR_INTERPRETER_VERSION}"
        stamp_remote_signal(conn, record_name, remote_signal, source_url)
        conn.execute(
            "UPDATE database_versions SET version = ?, local_version_tag = ?, "
            "record_count = ? WHERE name = ?",
            (build_date, tag, record_count, record_name),
        )
        metadata = conn.execute(
            "SELECT source_url, version, local_version_tag, record_count, remote_signal, "
            "downloaded_at FROM database_versions WHERE name = ?",
            (record_name,),
        ).fetchone()
        if (
            metadata is None
            or metadata[:5] != (source_url, build_date, tag, record_count, remote_signal)
            or not metadata[5]
        ):
            raise ClinVarFormatError(
                f"ClinVar {build}: candidate metadata is invalid; existing caches kept"
            )
        conn.commit()
    if not shrunk:
        return None
    return (
        f"ClinVar {build}: smaller release accepted with --allow-clinvar-shrink: "
        f"old count {previous_count:,}, new count {record_count:,} "
        f"(below the 90% floor of {relative_floor:,})"
    )


def get_database_info(db_path: Path, name: str) -> DatabaseInfo | None:
    """Return version metadata for a cached database, or None if not present.

    Tolerates older caches that lack ``remote_signal`` or
    ``local_version_tag`` columns by falling back to progressively
    simpler SELECTs.  Missing columns report as None; the next
    ``db update`` self-heals via the annotator's migration path. The
    file is opened read-only and never changed (ADR-0048). A cache in
    WAL mode is not opened at all, and reads as not present until the
    update step converts it.
    """
    if not db_path.exists() or is_wal(db_path):
        return None
    try:
        with contextlib.closing(connect_readonly(db_path)) as conn:
            remote_signal: str | None = None
            local_version_tag: str | None = None
            try:
                row = conn.execute(
                    "SELECT source_url, version, downloaded_at, record_count, "
                    "remote_signal, local_version_tag "
                    "FROM database_versions WHERE name = ?",
                    (name,),
                ).fetchone()
                if row is None:
                    return None
                (
                    source_url,
                    version,
                    downloaded_at,
                    record_count,
                    remote_signal,
                    local_version_tag,
                ) = row
            except sqlite3.OperationalError:
                try:
                    row = conn.execute(
                        "SELECT source_url, version, downloaded_at, record_count, "
                        "remote_signal FROM database_versions WHERE name = ?",
                        (name,),
                    ).fetchone()
                except sqlite3.OperationalError:
                    try:
                        row = conn.execute(
                            "SELECT source_url, version, downloaded_at, record_count "
                            "FROM database_versions WHERE name = ?",
                            (name,),
                        ).fetchone()
                    except sqlite3.DatabaseError:
                        return None
                    if row is None:
                        return None
                    source_url, version, downloaded_at, record_count = row
                except sqlite3.DatabaseError:
                    return None
                else:
                    if row is None:
                        return None
                    source_url, version, downloaded_at, record_count, remote_signal = row
            except sqlite3.DatabaseError:
                return None
            return DatabaseInfo(
                source_url=source_url,
                version=version,
                downloaded_at=downloaded_at,
                record_count=record_count,
                remote_signal=remote_signal,
                local_version_tag=local_version_tag,
            )
    except sqlite3.DatabaseError:
        return None


def _ensure_local_version_tag_column(conn: sqlite3.Connection) -> None:
    """Add ``local_version_tag`` column if absent (idempotent soft migration)."""
    with contextlib.suppress(sqlite3.OperationalError):
        conn.execute("ALTER TABLE database_versions ADD COLUMN local_version_tag TEXT")


def stamp_remote_signal(
    conn: sqlite3.Connection,
    name: str,
    remote_signal: str | None,
    source_url: str = "",
) -> None:
    """Ensure ``database_versions`` exists and upsert the remote signal.

    Existing rows keep their version / downloaded_at / record_count
    metadata; only ``remote_signal`` is overwritten.  If the table or row
    is missing (pre-built caches shipped without version metadata), both
    are created with placeholder values that ``db status`` degrades
    gracefully on.
    """
    conn.execute(
        "CREATE TABLE IF NOT EXISTS database_versions ("
        "name TEXT PRIMARY KEY, source_url TEXT NOT NULL, version TEXT, "
        "downloaded_at TEXT NOT NULL, record_count INTEGER NOT NULL, "
        "remote_signal TEXT, local_version_tag TEXT)"
    )
    _ensure_local_version_tag_column(conn)
    conn.execute(
        "INSERT INTO database_versions"
        " (name, source_url, version, downloaded_at, record_count, remote_signal)"
        " VALUES (?, ?, NULL, datetime('now'), 0, ?)"
        " ON CONFLICT(name) DO UPDATE SET remote_signal = excluded.remote_signal",
        (name, source_url, remote_signal),
    )


def stamp_existing_clinvar_cache(db_path: Path) -> bool:
    """One-shot migration: self-heal a ClinVar cache up to the current iv tag.

    Self-heal is allowed ONLY when there is positive evidence the cache
    was built by the current interpreter version. Absent that evidence
    the function returns False and ``ClinVarAnnotator.is_ready()`` lets
    ``db update`` reingest from upstream. Silent promotion of an
    unknown-version cache is the failure mode this exists to prevent —
    serving pre-format-change data labeled as fresh would be worse than
    paying the redownload cost.

    Decision matrix (for each ``database_versions`` row matching
    ``clinvar%``):

    +-----------------------+---------------------------+-------------------+
    | local_version_tag     | remote_signal `|iv:N`     | Action            |
    +=======================+===========================+===================+
    | == CURRENT            | (any)                     | noop, return True |
    +-----------------------+---------------------------+-------------------+
    | != CURRENT (some N)   | (any)                     | return False      |
    +-----------------------+---------------------------+-------------------+
    | NULL                  | baked N == CURRENT        | self-heal: move   |
    |                       |                           | tag to column,    |
    |                       |                           | strip `|iv:`      |
    +-----------------------+---------------------------+-------------------+
    | NULL                  | baked N != CURRENT        | return False      |
    +-----------------------+---------------------------+-------------------+
    | NULL                  | no `|iv:` marker          | return False      |
    +-----------------------+---------------------------+-------------------+

    The bottom-right case is the v2.2 safety hole: a
    pre-v2.0.1 cache (iv:1-era, NULL tag, no baked marker) skipping
    straight to v2.2 used to get stamped as iv:CURRENT unconditionally —
    serving old single-row VCF data labeled as fresh per-SCV TSV data.
    Bumping to iv:3 made that promotion newly catastrophic because the
    interpreter changed the data shape, not just the emit rules. NULL
    tag with no marker is now treated as unknown legacy and reingests.

    Returns True only when every clinvar row in the cache now carries
    the current tag.
    """
    if not db_path.exists():
        return False
    import contextlib

    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION

    tag = f"iv:{CLINVAR_INTERPRETER_VERSION}"
    with contextlib.closing(sqlite3.connect(db_path)) as conn:
        _ensure_local_version_tag_column(conn)
        try:
            rows = conn.execute(
                "SELECT name, remote_signal, local_version_tag "
                "FROM database_versions WHERE name LIKE 'clinvar%'"
            ).fetchall()
        except sqlite3.OperationalError:
            return False
        if not rows:
            return False
        stamped = False
        for name, sig, existing_tag in rows:
            if existing_tag == tag:
                continue
            if existing_tag is not None:
                # iv:N != iv:CURRENT — interpreter changed, reingest.
                return False
            # NULL tag: self-heal only if remote_signal carries a baked
            # `|iv:N` marker matching CURRENT. No marker or mismatched
            # N → unknown / wrong-version legacy → reingest.
            baked = _parse_baked_iv(sig)
            if baked != CLINVAR_INTERPRETER_VERSION:
                return False
            clean_signal = (sig or "").split("|iv:")[0]
            conn.execute(
                "UPDATE database_versions "
                "SET remote_signal = ?, local_version_tag = ? WHERE name = ?",
                (clean_signal, tag, name),
            )
            stamped = True
        if stamped:
            conn.commit()
        return True


def _parse_baked_iv(remote_signal: str | None) -> int | None:
    """Extract the ``|iv:N`` suffix from a legacy ``remote_signal``, or None.

    Pre-v2.0.1 caches baked the interpreter version into the
    ``remote_signal`` column as ``"<sig>|iv:N"`` before
    ``local_version_tag`` existed. This helper recovers ``N`` so the
    caller can decide between self-heal and reingest. Returns None for
    missing or malformed markers (caller treats as unknown).
    """
    return parse_baked_version(remote_signal, "iv")


def parse_baked_version(remote_signal: str | None, kind: str) -> int | None:
    """Extract ``N`` from a legacy ``|<kind>:N`` suffix in ``remote_signal``, or None.

    Caches written before ``local_version_tag`` existed baked their
    version into ``remote_signal`` (``|iv:N`` for ClinVar and ClinPGx,
    ``|cv:N`` for the GWAS Catalog). None means no marker or a malformed
    one: the cache's version is unknown.
    """
    marker = f"|{kind}:"
    if not remote_signal or marker not in remote_signal:
        return None
    _, _, after = remote_signal.partition(marker)
    head = after.split("|", 1)[0].strip()
    if not head.isdigit():
        return None
    return int(head)
