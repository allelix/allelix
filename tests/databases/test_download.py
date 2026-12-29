# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for atomic, timeout-bounded downloads."""

from __future__ import annotations

import http.server
import socket
import threading
import time
from typing import TYPE_CHECKING, ClassVar

import pytest

from allelix.databases import manager
from allelix.databases.manager import USER_AGENT, download, verify_file_hash

if TYPE_CHECKING:
    from pathlib import Path


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class _CapturingHandler(http.server.BaseHTTPRequestHandler):
    """Records request headers; serves a small fixed payload."""

    captured_headers: ClassVar[dict[str, str]] = {}
    payload: ClassVar[bytes] = b"hello-allelix-download-test"

    def do_GET(self) -> None:
        type(self).captured_headers = dict(self.headers.items())
        self.send_response(200)
        self.send_header("Content-Length", str(len(self.payload)))
        self.end_headers()
        self.wfile.write(self.payload)

    def log_message(self, *args, **kwargs) -> None:  # silence test output
        pass


@pytest.fixture
def http_server():
    port = _free_port()
    server = http.server.HTTPServer(("127.0.0.1", port), _CapturingHandler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{port}/data"
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=2)


class TestDownload:
    def test_writes_payload_to_dest(self, http_server: str, tmp_path: Path):
        dest = tmp_path / "out.bin"
        download(http_server, dest)
        assert dest.read_bytes() == _CapturingHandler.payload

    def test_sends_allelix_user_agent(self, http_server: str, tmp_path: Path):
        dest = tmp_path / "out.bin"
        download(http_server, dest)
        ua = _CapturingHandler.captured_headers.get("User-Agent", "")
        assert ua == USER_AGENT
        assert "allelix" in ua

    def test_no_part_file_left_after_success(self, http_server: str, tmp_path: Path):
        dest = tmp_path / "out.bin"
        download(http_server, dest)
        assert not list(tmp_path.glob(".out.bin.*"))

    def test_part_file_cleaned_up_on_failure(self, tmp_path: Path):
        dest = tmp_path / "out.bin"
        # Bad URL — connection refused. Should clean up the .part file.
        with pytest.raises(OSError):
            download(f"http://127.0.0.1:{_free_port()}/", dest, max_resumes=0)
        assert not list(tmp_path.glob(".out.bin.*"))
        assert not dest.exists()


class _TruncatingHandler(http.server.BaseHTTPRequestHandler):
    """Lies about Content-Length to simulate a truncated upstream.

    missing-branch coverage: the canonical _CapturingHandler always
    matches header bytes to delivered bytes, so the size-mismatch check
    at databases/manager.py:117-124 never fires under tests. This handler
    advertises a longer payload than it actually delivers — exercising
    the OSError("Download truncated") branch.
    """

    advertised: ClassVar[int] = 1000  # claim 1000 bytes
    actual_payload: ClassVar[bytes] = b"partial-allelix-payload"  # 23 bytes

    def do_GET(self) -> None:
        self.send_response(200)
        self.send_header("Content-Length", str(self.advertised))
        self.end_headers()
        # Deliver fewer bytes than advertised, then close — simulates a
        # mid-transfer connection drop after a CDN sent the header.
        self.wfile.write(self.actual_payload)

    def log_message(self, *args, **kwargs) -> None:
        pass


@pytest.fixture
def truncating_server():
    port = _free_port()
    server = http.server.HTTPServer(("127.0.0.1", port), _TruncatingHandler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{port}/data"
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=2)


class TestDownloadTruncation:
    """Missing-branch coverage: server lies about Content-Length, the
    download function must detect the size mismatch and refuse the cache."""

    def test_truncated_response_raises_download_truncated(
        self, truncating_server: str, tmp_path: Path
    ) -> None:
        dest = tmp_path / "truncated.bin"
        with pytest.raises(OSError, match="Download truncated"):
            download(truncating_server, dest)

    def test_truncated_response_reports_both_sizes(
        self, truncating_server: str, tmp_path: Path
    ) -> None:
        """The error message should carry the expected and actual byte counts
        so the operator can tell what was advertised vs delivered."""
        dest = tmp_path / "truncated.bin"
        with pytest.raises(OSError) as exc:
            download(truncating_server, dest)
        msg = str(exc.value)
        assert "1,000" in msg or "1000" in msg  # advertised
        assert "23" in msg  # actual delivered

    def test_truncated_response_leaves_no_part_file(
        self, truncating_server: str, tmp_path: Path
    ) -> None:
        """Truncation must NOT leave a partial .part file or a half-written dest."""
        dest = tmp_path / "truncated.bin"
        with pytest.raises(OSError):
            download(truncating_server, dest)
        assert not (tmp_path / "truncated.bin.part").exists()
        assert not dest.exists()


class TestVerifyFileHash:
    """Integrity verification for downloaded database files."""

    def test_correct_hash_passes(self, tmp_path: Path):
        payload = b"allelix-integrity-test-payload"
        f = tmp_path / "good.bin"
        f.write_bytes(payload)
        import hashlib

        expected = hashlib.sha256(payload).hexdigest()
        verify_file_hash(f, "sha256", expected)
        assert f.exists()

    def test_flipped_byte_fails(self, tmp_path: Path):
        payload = bytearray(b"allelix-integrity-test-payload")
        f = tmp_path / "corrupt.bin"
        f.write_bytes(bytes(payload))
        import hashlib

        expected = hashlib.sha256(bytes(payload)).hexdigest()
        payload[0] ^= 0xFF
        f.write_bytes(bytes(payload))
        with pytest.raises(OSError, match="Integrity check failed"):
            verify_file_hash(f, "sha256", expected)
        assert not f.exists()

    def test_md5_verification(self, tmp_path: Path):
        payload = b"clinvar-vcf-test-data"
        f = tmp_path / "clinvar.vcf.gz"
        f.write_bytes(payload)
        import hashlib

        expected = hashlib.md5(payload).hexdigest()
        verify_file_hash(f, "md5", expected)
        assert f.exists()

    def test_md5_mismatch_deletes_file(self, tmp_path: Path):
        f = tmp_path / "clinvar.vcf.gz"
        f.write_bytes(b"real data")
        with pytest.raises(OSError, match="Integrity check failed"):
            verify_file_hash(f, "md5", "0" * 32)
        assert not f.exists()


class _SlowHandler(http.server.BaseHTTPRequestHandler):
    """Server that sleeps before responding, to trigger a download timeout."""

    sleep_seconds: ClassVar[float] = 3.0

    def do_GET(self) -> None:
        time.sleep(self.sleep_seconds)
        self.send_response(200)
        self.end_headers()

    def log_message(self, *args, **kwargs) -> None:
        pass


class TestDownloadTimeout:
    """A hung server must trip the configured timeout, not block forever."""

    def test_slow_response_triggers_timeout(self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
        monkeypatch.setattr(manager, "DOWNLOAD_TIMEOUT_SECONDS", 0.5)
        port = _free_port()
        server = http.server.HTTPServer(("127.0.0.1", port), _SlowHandler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            with pytest.raises((TimeoutError, OSError)):
                download(f"http://127.0.0.1:{port}/", tmp_path / "out.bin", max_resumes=0)
        finally:
            server.shutdown()
            server.server_close()
            thread.join(timeout=2)
        # The cleanup invariant still holds under timeout.
        assert not list(tmp_path.glob(".out.bin.*"))


class TestDownloadRangeResume:
    """HTTP Range resume on mid-transfer drops, If-Range changes, 416, and fail-closed guards."""

    @staticmethod
    def _serve(handler_cls):
        port = _free_port()
        server = http.server.HTTPServer(("127.0.0.1", port), handler_cls)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        return server, thread, f"http://127.0.0.1:{port}/file.gz"

    @staticmethod
    def _stop(server, thread) -> None:
        server.shutdown()
        server.server_close()
        thread.join(timeout=2)

    @pytest.mark.parametrize("cut_points", [[40], [25, 70]], ids=["one-drop", "two-drops"])
    def test_resumes_with_range_and_if_range_until_complete(
        self, tmp_path: Path, cut_points: list[int]
    ) -> None:
        payload = bytes(range(120))
        seen_ranges: list[str | None] = []
        seen_if_ranges: list[str | None] = []
        cuts = list(cut_points)

        class _RangeHandler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                rng = self.headers.get("Range")
                seen_ranges.append(rng)
                seen_if_ranges.append(self.headers.get("If-Range"))
                start = 0
                if rng and rng.startswith("bytes="):
                    start = int(rng.removeprefix("bytes=").split("-", 1)[0])
                    self.send_response(206)
                    self.send_header(
                        "Content-Range", f"bytes {start}-{len(payload) - 1}/{len(payload)}"
                    )
                    self.send_header("Content-Length", str(len(payload) - start))
                else:
                    self.send_response(200)
                    self.send_header("Content-Length", str(len(payload)))
                self.send_header("ETag", '"strong-v1"')
                self.end_headers()
                end = cuts.pop(0) if cuts else len(payload)
                self.wfile.write(payload[start:end])

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_RangeHandler)
        dest = tmp_path / "resumed.bin"
        try:
            download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert dest.read_bytes() == payload
        assert seen_ranges[0] is None
        assert seen_ranges[1:] == [f"bytes={c}-" for c in cut_points]
        assert seen_if_ranges[1:] == ['"strong-v1"'] * len(cut_points)
        assert not list(tmp_path.glob(".resumed.bin.*"))

    def test_restarts_cleanly_when_remote_etag_changes_mid_download(self, tmp_path: Path) -> None:
        v1 = b"A" * 100
        v2 = b"B" * 140
        calls = 0

        class _ChangingHandler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("ETag", '"v1"')
                    self.send_header("Content-Length", str(len(v1)))
                    self.end_headers()
                    self.wfile.write(v1[:40])
                else:
                    # If-Range mismatch -> server returns 200 with full new version.
                    assert self.headers.get("If-Range") == '"v1"'
                    self.send_response(200)
                    self.send_header("ETag", '"v2"')
                    self.send_header("Content-Length", str(len(v2)))
                    self.end_headers()
                    self.wfile.write(v2)

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_ChangingHandler)
        dest = tmp_path / "changed.bin"
        try:
            download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert dest.read_bytes() == v2
        assert calls == 2

    def test_rejects_mismatched_content_range_fail_closed(self, tmp_path: Path) -> None:
        payload = b"X" * 100
        calls = 0

        class _BadRangeHandler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("ETag", '"bad-range-v1"')
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload[:30])
                else:
                    self.send_response(206)
                    self.send_header("ETag", '"bad-range-v1"')
                    # Wrong start offset (0 instead of 30) — must fail closed.
                    self.send_header("Content-Range", f"bytes 0-{len(payload) - 1}/{len(payload)}")
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload)

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_BadRangeHandler)
        dest = tmp_path / "bad.bin"
        try:
            with pytest.raises(OSError, match="Unexpected Content-Range"):
                download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert not dest.exists()
        assert not list(tmp_path.glob(".bad.bin.*"))

    def test_416_restarts_cleanly_from_zero(self, tmp_path: Path) -> None:
        payload = b"Z" * 80
        calls = 0

        class _Range416Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("ETag", '"r416-v1"')
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload[:20])
                elif calls == 2:
                    self.send_response(416)
                    self.end_headers()
                else:
                    assert self.headers.get("Range") is None
                    self.send_response(200)
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload)

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_Range416Handler)
        dest = tmp_path / "restarted.bin"
        try:
            download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert dest.read_bytes() == payload
        assert calls == 3

    def test_resumes_after_mid_stream_incomplete_read_exception(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import http.client
        import io

        payload = b"0123456789" * 10
        seen_ranges: list[str | None] = []

        class _FlakyResponse:
            def __init__(self, data: bytes, *, fail_after: bool, status: int, headers: dict):
                self._buf = io.BytesIO(data)
                self._fail_after = fail_after
                self.status = status
                self.headers = headers

            def read(self, size: int = -1) -> bytes:
                chunk = self._buf.read(size)
                if not chunk and self._fail_after:
                    self._fail_after = False
                    raise http.client.IncompleteRead(b"", 60)
                return chunk

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

        def fake_open(req, timeout=None):
            rng = req.get_header("Range")
            seen_ranges.append(rng)
            if rng is None:
                return _FlakyResponse(
                    payload[:40],
                    fail_after=True,
                    status=200,
                    headers={"Content-Length": str(len(payload)), "ETag": '"e1"'},
                )
            start = int(rng.removeprefix("bytes=").split("-", 1)[0])
            return _FlakyResponse(
                payload[start:],
                fail_after=False,
                status=206,
                headers={
                    "Content-Range": f"bytes {start}-{len(payload) - 1}/{len(payload)}",
                    "Content-Length": str(len(payload) - start),
                    "ETag": '"e1"',
                },
            )

        monkeypatch.setattr(manager, "open_url", fake_open)
        dest = tmp_path / "flaky.bin"
        download("https://example.invalid/flaky.bin", dest, retry_delays=())
        assert dest.read_bytes() == payload
        assert seen_ranges == [None, "bytes=40-"]

    def test_rejects_validator_change_on_http_206_fail_closed(self, tmp_path: Path) -> None:
        """If a server ignores If-Range and returns 206 with a new ETag, fail closed."""
        payload = b"V" * 100
        calls = 0

        class _Changed206Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("ETag", '"v1"')
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload[:30])
                else:
                    self.send_response(206)
                    self.send_header("ETag", '"v2"')
                    self.send_header(
                        "Content-Range", f"bytes 30-{len(payload) - 1}/{len(payload)}"
                    )
                    self.send_header("Content-Length", str(len(payload) - 30))
                    self.end_headers()
                    self.wfile.write(payload[30:])

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_Changed206Handler)
        dest = tmp_path / "changed206.bin"
        try:
            with pytest.raises(OSError, match=r"Remote validator.*during HTTP 206 resume"):
                download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert not dest.exists()
        assert not list(tmp_path.glob(".changed206.bin.*"))

    @pytest.mark.parametrize(
        "bad_range",
        ["bytes 30-100/100", "bytes 30-150/100", "bytes 30-29/100"],
        ids=["end-eq-total", "end-gt-total", "end-lt-start"],
    )
    def test_rejects_out_of_bounds_content_range_end(self, tmp_path: Path, bad_range: str) -> None:
        payload = b"R" * 100
        calls = 0

        class _BadEndHandler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("ETag", '"badend-v1"')
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload[:30])
                else:
                    self.send_response(206)
                    self.send_header("ETag", '"badend-v1"')
                    self.send_header("Content-Range", bad_range)
                    self.send_header("Content-Length", str(len(payload) - 30))
                    self.end_headers()
                    self.wfile.write(payload[30:])

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_BadEndHandler)
        dest = tmp_path / "badend.bin"
        try:
            with pytest.raises(OSError, match="Unexpected Content-Range"):
                download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert not dest.exists()
        assert not list(tmp_path.glob(".badend.bin.*"))

    @pytest.mark.parametrize(
        "etag_206",
        [None, 'W/"v1"'],
        ids=["omitted-etag", "downgraded-weak-etag"],
    )
    def test_rejects_omitted_or_downgraded_etag_on_http_206_fail_closed(
        self, tmp_path: Path, etag_206: str | None
    ) -> None:
        """If 200 sent a strong ETag, a 206 omitting or weakening it must fail closed."""
        payload = b"E" * 100
        calls = 0

        class _Downgrade206Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("ETag", '"v1"')
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload[:30])
                else:
                    self.send_response(206)
                    if etag_206 is not None:
                        self.send_header("ETag", etag_206)
                    self.send_header(
                        "Content-Range", f"bytes 30-{len(payload) - 1}/{len(payload)}"
                    )
                    self.send_header("Content-Length", str(len(payload) - 30))
                    self.end_headers()
                    self.wfile.write(payload[30:])

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_Downgrade206Handler)
        dest = tmp_path / "downgrade.bin"
        try:
            with pytest.raises(OSError, match="Remote validator missing or changed"):
                download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert not dest.exists()
        assert not list(tmp_path.glob(".downgrade.bin.*"))

    def test_rejects_content_range_total_drift_fail_closed(self, tmp_path: Path) -> None:
        """Fail closed if 206 Content-Range total disagrees with initial Content-Length."""
        payload = b"T" * 100
        calls = 0

        class _TotalDriftHandler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("ETag", '"drift-v1"')
                    self.send_header("Content-Length", "100")
                    self.end_headers()
                    self.wfile.write(payload[:30])
                else:
                    self.send_response(206)
                    self.send_header("ETag", '"drift-v1"')
                    self.send_header("Content-Range", "bytes 30-119/120")
                    self.send_header("Content-Length", "90")
                    self.end_headers()
                    self.wfile.write(b"T" * 90)

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_TotalDriftHandler)
        dest = tmp_path / "drift.bin"
        try:
            with pytest.raises(OSError, match="Remote file size changed during resume"):
                download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert not dest.exists()
        assert not list(tmp_path.glob(".drift.bin.*"))

    def test_unknown_total_206_verifies_range_byte_count(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Unknown-total 206 (bytes S-E/*) passes on exact length and fails closed on mismatch."""
        import http.client
        import io

        class _Resp:
            def __init__(
                self, data: bytes, status: int, headers: dict[str, str], fail: bool = False
            ):
                self._buf = io.BytesIO(data)
                self.status = status
                self.headers = headers
                self._fail = fail

            def read(self, size: int = -1) -> bytes:
                chunk = self._buf.read(size)
                if not chunk and self._fail:
                    self._fail = False
                    raise http.client.IncompleteRead(b"", 50)
                return chunk

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

        # Exact match on bytes 20-49/* (30 bytes) succeeds.
        def open_exact(req, timeout=None):
            if req.get_header("Range") is None:
                return _Resp(b"A" * 20, 200, {"ETag": '"star-v1"'}, fail=True)
            return _Resp(b"B" * 30, 206, {"ETag": '"star-v1"', "Content-Range": "bytes 20-49/*"})

        monkeypatch.setattr(manager, "open_url", open_exact)
        dest_ok = tmp_path / "exact_star.bin"
        download("https://example.invalid/exact_star.bin", dest_ok, retry_delays=())
        assert dest_ok.read_bytes() == b"A" * 20 + b"B" * 30

        # Short body on bytes 20-49/* (only 10 bytes delivered, max_resumes=1) fails closed.
        def open_short(req, timeout=None):
            if req.get_header("Range") is None:
                return _Resp(b"A" * 20, 200, {"ETag": '"star-v1"'}, fail=True)
            return _Resp(b"B" * 10, 206, {"ETag": '"star-v1"', "Content-Range": "bytes 20-49/*"})

        monkeypatch.setattr(manager, "open_url", open_short)
        dest_short = tmp_path / "short_star.bin"
        with pytest.raises(OSError, match="Download truncated"):
            download(
                "https://example.invalid/short_star.bin",
                dest_short,
                max_resumes=1,
                retry_delays=(),
            )
        assert not dest_short.exists()

        # Oversized body on bytes 20-49/* (40 bytes delivered) fails closed.
        def open_over(req, timeout=None):
            if req.get_header("Range") is None:
                return _Resp(b"A" * 20, 200, {"ETag": '"star-v1"'}, fail=True)
            return _Resp(b"B" * 40, 206, {"ETag": '"star-v1"', "Content-Range": "bytes 20-49/*"})

        monkeypatch.setattr(manager, "open_url", open_over)
        dest_over = tmp_path / "over_star.bin"
        with pytest.raises(OSError, match="Download size mismatch"):
            download("https://example.invalid/over_star.bin", dest_over, retry_delays=())
        assert not dest_over.exists()

    def test_mid_resume_non_https_redirect_refusal_fails_immediately(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A non-HTTPS redirect refusal during resume must fail closed without retrying."""
        import io
        import urllib.error

        calls = 0

        class _TruncResp(io.BytesIO):
            status = 200

            @property
            def headers(self):
                return {"Content-Length": "100"}

        def fake_open(req, timeout=None):
            nonlocal calls
            calls += 1
            if calls == 1:
                return _TruncResp(b"X" * 30)
            raise urllib.error.URLError(
                "refused a redirect from https://example.invalid/f to a non-HTTPS URL (http://evil/f)"
            )

        monkeypatch.setattr(manager, "open_url", fake_open)
        dest = tmp_path / "redir.bin"
        with pytest.raises(urllib.error.URLError, match="refused a redirect"):
            download("https://example.invalid/f", dest, retry_delays=())
        assert calls == 2
        assert not dest.exists()

    def test_416_at_exact_expected_total_completes_cleanly(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """If a drop happens after the final byte and resume gets 416 at offset==total, finish."""
        import http.client
        import io
        import urllib.error

        payload = b"C" * 50

        class _DropAfterLastByte:
            status = 200

            def __init__(self) -> None:
                self.headers = {"Content-Length": str(len(payload)), "ETag": '"eof-v1"'}
                self._buf = io.BytesIO(payload)
                self._raised = False

            def read(self, size: int = -1) -> bytes:
                chunk = self._buf.read(size)
                if not chunk and not self._raised:
                    self._raised = True
                    raise http.client.IncompleteRead(b"", 0)
                return chunk

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

        def fake_open(req, timeout=None):
            if req.get_header("Range") is None:
                return _DropAfterLastByte()
            assert req.get_header("Range") == f"bytes={len(payload)}-"
            raise urllib.error.HTTPError(req.full_url, 416, "Range Not Satisfiable", {}, None)

        monkeypatch.setattr(manager, "open_url", fake_open)
        dest = tmp_path / "at_eof.bin"
        download("https://example.invalid/at_eof.bin", dest, retry_delays=())
        assert dest.read_bytes() == payload

    def test_resumed_download_emits_single_start_and_done_progress_events(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A resumed HTTP 206 download emits db_download start once and done once after rename."""
        import http.client
        import io
        import json

        from allelix.cli._progress import progress_json_context

        payload = b"0123456789" * 10

        class _ResumableResponse:
            def __init__(self, data: bytes, *, drop: bool, status: int, headers: dict[str, str]):
                self._buf = io.BytesIO(data)
                self._drop = drop
                self.status = status
                self.headers = headers

            def read(self, size: int = -1) -> bytes:
                chunk = self._buf.read(size)
                if not chunk and self._drop:
                    self._drop = False
                    raise http.client.IncompleteRead(b"", 60)
                return chunk

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

        def fake_open(req, timeout=None):
            rng = req.get_header("Range")
            if rng is None:
                return _ResumableResponse(
                    payload[:40],
                    drop=True,
                    status=200,
                    headers={"Content-Length": str(len(payload)), "ETag": '"etag1"'},
                )
            start = int(rng.removeprefix("bytes=").split("-", 1)[0])
            return _ResumableResponse(
                payload[start:],
                drop=False,
                status=206,
                headers={
                    "Content-Range": f"bytes {start}-{len(payload) - 1}/{len(payload)}",
                    "Content-Length": str(len(payload) - start),
                    "ETag": '"etag1"',
                },
            )

        monkeypatch.setattr(manager, "open_url", fake_open)
        dest = tmp_path / "resumed_progress.bin"
        buf = io.StringIO()
        with progress_json_context(True, initial_stage="db_download", stream=buf):
            download("https://example.invalid/resumed_progress.bin", dest, retry_delays=())
        assert dest.read_bytes() == payload
        events = [json.loads(line) for line in buf.getvalue().splitlines() if line.strip()]
        assert [ev["status"] for ev in events if ev["status"] in ("start", "done")] == [
            "start",
            "done",
        ]
        assert all(ev["stage"] == "db_download" for ev in events)
        assert events[-1]["status"] == "done"
        assert events[-1]["current"] == len(payload)

    @pytest.mark.parametrize(
        "headers_206",
        [
            {},  # omitted Last-Modified
            {"Last-Modified": "Tue, 02 Jan 2026 00:00:00 GMT"},  # changed Last-Modified
            {
                "ETag": '"Mon, 01 Jan 2026 00:00:00 GMT"'
            },  # wrong validator type (ETag instead of Last-Modified)
        ],
        ids=["omitted-last-modified", "changed-last-modified", "swapped-validator-type"],
    )
    def test_rejects_last_modified_missing_changed_or_swapped_type_on_http_206(
        self, tmp_path: Path, headers_206: dict[str, str]
    ) -> None:
        """HTTP 206 must verify exact originally selected validator type and value."""
        payload = b"L" * 100
        calls = 0

        class _Lm206Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("Last-Modified", "Mon, 01 Jan 2026 00:00:00 GMT")
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload[:30])
                else:
                    self.send_response(206)
                    for k, v in headers_206.items():
                        self.send_header(k, v)
                    self.send_header(
                        "Content-Range", f"bytes 30-{len(payload) - 1}/{len(payload)}"
                    )
                    self.send_header("Content-Length", str(len(payload) - 30))
                    self.end_headers()
                    self.wfile.write(payload[30:])

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_Lm206Handler)
        dest = tmp_path / "lm206.bin"
        try:
            with pytest.raises(OSError, match="Remote validator missing or changed"):
                download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)
        assert not dest.exists()

    def test_retry_without_original_validator_restarts_from_zero_without_range(
        self, tmp_path: Path
    ) -> None:
        """When 200 has no validator, retry discards partial and restarts via plain GET."""
        payload = b"N" * 80
        seen_ranges: list[str | None] = []

        class _NoValidatorHandler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                seen_ranges.append(self.headers.get("Range"))
                self.send_response(200)
                self.send_header("Content-Length", str(len(payload)))
                self.end_headers()
                if len(seen_ranges) == 1:
                    self.wfile.write(payload[:25])
                else:
                    self.wfile.write(payload)

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_NoValidatorHandler)
        dest = tmp_path / "noval.bin"
        try:
            download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)
        assert dest.read_bytes() == payload
        assert seen_ranges == [None, None]

    def test_replacement_200_resets_download_progress_attempt(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Replacement 200 OK emits a fresh db_download start and reports progress from 0."""
        import io
        import json

        from allelix.cli._progress import progress_json_context

        v1 = b"A" * 100
        v2 = b"B" * 200
        calls = 0

        class _ReplacementHandler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                nonlocal calls
                calls += 1
                if calls == 1:
                    self.send_response(200)
                    self.send_header("ETag", '"old"')
                    self.send_header("Content-Length", str(len(v1)))
                    self.end_headers()
                    self.wfile.write(v1[:80])
                else:
                    self.send_response(200)
                    self.send_header("ETag", '"new"')
                    self.send_header("Content-Length", str(len(v2)))
                    self.end_headers()
                    self.wfile.write(v2)

            def log_message(self, *args, **kwargs) -> None:
                pass

        server, thread, url = self._serve(_ReplacementHandler)
        dest = tmp_path / "replaced.bin"
        buf = io.StringIO()
        try:
            with progress_json_context(True, initial_stage="db_download", stream=buf):
                download(url, dest, retry_delays=())
        finally:
            self._stop(server, thread)

        assert dest.read_bytes() == v2
        events = [json.loads(line) for line in buf.getvalue().splitlines() if line.strip()]
        starts = [ev for ev in events if ev["status"] == "start"]
        assert len(starts) == 2
        assert starts[0]["total"] == len(v1)
        assert starts[1]["total"] == len(v2)
        assert events[-1]["status"] == "done"
        assert events[-1]["current"] == len(v2)


class TestDownloadInitialConnectRetry:
    """Initial-connect (offset == 0) retries recover from transient failures and fail closed."""

    @pytest.mark.parametrize(
        "exc_factory",
        [
            lambda url: __import__("urllib.error", fromlist=["URLError"]).URLError(
                ConnectionRefusedError(111, "Connection refused")
            ),
            lambda url: __import__("urllib.error", fromlist=["URLError"]).URLError(
                ConnectionResetError(104, "Connection reset by peer")
            ),
            lambda url: __import__("urllib.error", fromlist=["HTTPError"]).HTTPError(
                url, 502, "Bad Gateway", {}, None
            ),
            lambda url: __import__("urllib.error", fromlist=["HTTPError"]).HTTPError(
                url, 503, "Service Unavailable", {}, None
            ),
        ],
        ids=["conn-refused", "conn-reset", "http-502", "http-503"],
    )
    def test_retries_transient_error_at_offset_zero_and_succeeds(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, exc_factory
    ) -> None:
        import io

        payload = b"initial-connect-recovery-payload"
        url = "https://example.invalid/catalog.zip"
        seen_ranges: list[str | None] = []
        sleeps: list[float] = []

        class _OkResp(io.BytesIO):
            status = 200

            @property
            def headers(self):
                return {"Content-Length": str(len(payload)), "ETag": '"v1"'}

        def fake_open(req, timeout=None):
            seen_ranges.append(req.get_header("Range"))
            if len(seen_ranges) <= 2:
                raise exc_factory(req.full_url)
            return _OkResp(payload)

        monkeypatch.setattr(manager, "open_url", fake_open)
        monkeypatch.setattr(manager.time, "sleep", sleeps.append)
        dest = tmp_path / "recovered.zip"
        download(url, dest, max_resumes=3, retry_delays=(0.1, 0.2))
        assert dest.read_bytes() == payload
        assert seen_ranges == [None, None, None]
        assert sleeps == [0.1, 0.2]

    def test_retries_exhausted_at_offset_zero_raises_and_cleans_up(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import urllib.error

        calls = 0
        sleeps: list[float] = []

        def always_refused(req, timeout=None):
            nonlocal calls
            calls += 1
            raise urllib.error.URLError(ConnectionRefusedError(111, "Connection refused"))

        monkeypatch.setattr(manager, "open_url", always_refused)
        monkeypatch.setattr(manager.time, "sleep", sleeps.append)
        dest = tmp_path / "exhausted.zip"
        with pytest.raises(urllib.error.URLError, match="Connection refused"):
            download(
                "https://example.invalid/exhausted.zip",
                dest,
                max_resumes=3,
                retry_delays=(0.1, 0.2, 0.4),
            )
        assert calls == 4
        assert sleeps == [0.1, 0.2, 0.4]
        assert not dest.exists()
        assert not list(tmp_path.glob(".exhausted.zip.*"))

    @pytest.mark.parametrize(
        "exc_factory",
        [
            lambda url: __import__("urllib.error", fromlist=["HTTPError"]).HTTPError(
                url, 404, "Not Found", {}, None
            ),
            lambda url: __import__("urllib.error", fromlist=["HTTPError"]).HTTPError(
                url, 403, "Forbidden", {}, None
            ),
            lambda url: __import__("urllib.error", fromlist=["URLError"]).URLError(
                "refused a redirect from https://example.invalid/x to a non-HTTPS URL (http://evil/x)"
            ),
            lambda url: __import__("urllib.error", fromlist=["URLError"]).URLError(
                __import__("ssl").SSLCertVerificationError(1, "certificate verify failed")
            ),
            lambda url: __import__("ssl").SSLCertVerificationError(1, "certificate verify failed"),
        ],
        ids=["http-404", "http-403", "non-https-redirect", "wrapped-tls-error", "raw-tls-error"],
    )
    def test_non_retryable_errors_at_offset_zero_fail_immediately(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, exc_factory
    ) -> None:
        calls = 0

        def fail_once(req, timeout=None):
            nonlocal calls
            calls += 1
            raise exc_factory(req.full_url)

        monkeypatch.setattr(manager, "open_url", fail_once)
        dest = tmp_path / "fail_closed.zip"
        with pytest.raises(OSError):
            download("https://example.invalid/x", dest, max_resumes=5, retry_delays=())
        assert calls == 1
        assert not dest.exists()
