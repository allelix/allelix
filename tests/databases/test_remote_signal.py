# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for fetch_remote_text + head_request_headers freshness primitives."""

from __future__ import annotations

import http.server
import socket
import threading
from typing import ClassVar

import pytest

from allelix.databases.manager import (
    USER_AGENT,
    fetch_remote_text,
    head_request_headers,
)


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class _MD5Handler(http.server.BaseHTTPRequestHandler):
    """Serves an NCBI-style .md5 body to GET; records UA."""

    captured_ua: ClassVar[str] = ""
    body: ClassVar[bytes] = b"abcdef0123456789  clinvar.vcf.gz\n"

    def do_GET(self) -> None:
        type(self).captured_ua = self.headers.get("User-Agent", "")
        self.send_response(200)
        self.send_header("Content-Length", str(len(self.body)))
        self.end_headers()
        self.wfile.write(self.body)

    def log_message(self, *args, **kwargs) -> None:
        pass


class _HeadHandler(http.server.BaseHTTPRequestHandler):
    """Responds to HEAD with configurable Last-Modified / ETag."""

    last_modified: ClassVar[str] = "Wed, 21 Oct 2025 07:28:00 GMT"
    etag: ClassVar[str | None] = None

    def do_HEAD(self) -> None:
        self.send_response(200)
        if self.last_modified:
            self.send_header("Last-Modified", self.last_modified)
        if self.etag:
            self.send_header("ETag", self.etag)
        self.send_header("Content-Length", "0")
        self.end_headers()

    def do_GET(self) -> None:
        self.do_HEAD()

    def log_message(self, *args, **kwargs) -> None:
        pass


def _serve(handler):
    port = _free_port()
    server = http.server.HTTPServer(("127.0.0.1", port), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    return server, thread, f"http://127.0.0.1:{port}/x"


@pytest.fixture
def md5_server():
    server, thread, url = _serve(_MD5Handler)
    try:
        yield url
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=2)


@pytest.fixture
def head_server():
    server, thread, url = _serve(_HeadHandler)
    try:
        yield url
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=2)


class TestFetchRemoteText:
    def test_returns_body(self, md5_server: str):
        body = fetch_remote_text(md5_server)
        assert body is not None
        assert "clinvar.vcf.gz" in body

    def test_uses_allelix_user_agent(self, md5_server: str):
        fetch_remote_text(md5_server)
        assert _MD5Handler.captured_ua == USER_AGENT

    def test_returns_none_on_connection_refused(self):
        assert fetch_remote_text(f"http://127.0.0.1:{_free_port()}/missing", max_retries=0) is None

    def test_returns_none_on_invalid_url(self):
        assert fetch_remote_text("not-a-valid-url") is None


class TestHeadRequestHeaders:
    def test_returns_last_modified(self, head_server: str):
        _HeadHandler.last_modified = "Mon, 01 Jan 2026 00:00:00 GMT"
        _HeadHandler.etag = None
        headers = head_request_headers(head_server)
        assert headers is not None
        # Names are lowercased: HTTP header names are case-insensitive (ADR-0012).
        assert headers.get("last-modified") == "Mon, 01 Jan 2026 00:00:00 GMT"

    def test_returns_etag_when_present(self, head_server: str):
        _HeadHandler.last_modified = ""
        _HeadHandler.etag = '"abc123"'
        headers = head_request_headers(head_server)
        assert headers is not None
        assert headers.get("etag") == '"abc123"'

    def test_returns_none_on_connection_refused(self):
        assert head_request_headers(f"http://127.0.0.1:{_free_port()}/x", max_retries=0) is None


class TestProbeTransientRetries:
    """Freshness probes retry transient connect/reset failures and fail closed on 4xx/TLS/HTTP."""

    @pytest.mark.parametrize("probe", ["head", "text"])
    @pytest.mark.parametrize(
        "exc_factory",
        [
            lambda: __import__("urllib.error", fromlist=["URLError"]).URLError(
                ConnectionRefusedError(111, "Connection refused")
            ),
            lambda: __import__("urllib.error", fromlist=["URLError"]).URLError(
                ConnectionResetError(104, "Connection reset by peer")
            ),
            lambda: __import__("http.client", fromlist=["RemoteDisconnected"]).RemoteDisconnected(
                "Remote end closed connection without response"
            ),
        ],
        ids=["conn-refused", "conn-reset", "remote-disconnected"],
    )
    def test_recovers_after_transient_connect_errors(
        self, monkeypatch: pytest.MonkeyPatch, probe: str, exc_factory
    ) -> None:
        import io

        from allelix.databases import manager

        calls = 0
        sleeps: list[float] = []

        class _OkResp(io.BytesIO):
            @property
            def headers(self) -> dict[str, str]:
                return {"ETag": '"ok-etag"', "Last-Modified": "Mon, 21 Dec 2026 00:00:00 GMT"}

        def fake_open(req, timeout=None):
            nonlocal calls
            calls += 1
            if calls <= 2:
                raise exc_factory()
            return _OkResp(b"deadbeef  file.gz\n")

        monkeypatch.setattr(manager, "open_url", fake_open)
        monkeypatch.setattr(manager.time, "sleep", sleeps.append)
        if probe == "head":
            res = head_request_headers(
                "https://example.invalid/catalog.zip",
                max_retries=3,
                retry_delays=(0.1, 0.2),
            )
            assert res == {"etag": '"ok-etag"', "last-modified": "Mon, 21 Dec 2026 00:00:00 GMT"}
        else:
            res_text = fetch_remote_text(
                "https://example.invalid/file.md5",
                max_retries=3,
                retry_delays=(0.1, 0.2),
            )
            assert res_text == "deadbeef  file.gz\n"
        assert calls == 3
        assert sleeps == [0.1, 0.2]
        assert manager.last_probe_failure_reason() is None

    @pytest.mark.parametrize("probe", ["head", "text"])
    def test_exhausted_retries_returns_none_and_records_reason(
        self, monkeypatch: pytest.MonkeyPatch, probe: str
    ) -> None:
        import urllib.error

        from allelix.databases import manager

        calls = 0
        sleeps: list[float] = []

        def always_refused(req, timeout=None):
            nonlocal calls
            calls += 1
            raise urllib.error.URLError(ConnectionRefusedError(111, "Connection refused"))

        monkeypatch.setattr(manager, "open_url", always_refused)
        monkeypatch.setattr(manager.time, "sleep", sleeps.append)
        fn = head_request_headers if probe == "head" else fetch_remote_text
        assert (
            fn(
                "https://example.invalid/x",
                max_retries=3,
                retry_delays=(0.1, 0.2, 0.4),
            )
            is None
        )
        assert calls == 4
        assert sleeps == [0.1, 0.2, 0.4]
        assert manager.last_probe_failure_reason() == "connection refused"

    @pytest.mark.parametrize("probe", ["head", "text"])
    @pytest.mark.parametrize(
        ("exc_factory", "expected_reason"),
        [
            (
                lambda url: __import__("urllib.error", fromlist=["HTTPError"]).HTTPError(
                    url, 404, "Not Found", {}, None
                ),
                "HTTP 404",
            ),
            (
                lambda url: __import__("urllib.error", fromlist=["HTTPError"]).HTTPError(
                    url, 403, "Forbidden", {}, None
                ),
                "HTTP 403",
            ),
            (
                lambda url: __import__("urllib.error", fromlist=["URLError"]).URLError(
                    "refused a redirect from https://example.invalid/x to a non-HTTPS URL (http://evil/x)"
                ),
                "refused redirect to non-HTTPS",
            ),
            (
                lambda url: __import__("urllib.error", fromlist=["URLError"]).URLError(
                    __import__("ssl").SSLCertVerificationError(1, "certificate verify failed")
                ),
                "TLS certificate not verified",
            ),
        ],
        ids=["http-404", "http-403", "non-https-redirect", "tls-cert-error"],
    )
    def test_non_retryable_errors_fail_closed_without_retrying(
        self,
        monkeypatch: pytest.MonkeyPatch,
        probe: str,
        exc_factory,
        expected_reason: str,
    ) -> None:
        from allelix.databases import manager

        calls = 0

        def fail_once(req, timeout=None):
            nonlocal calls
            calls += 1
            raise exc_factory(req.full_url)

        monkeypatch.setattr(manager, "open_url", fail_once)
        fn = head_request_headers if probe == "head" else fetch_remote_text
        assert fn("https://example.invalid/x", max_retries=4, retry_delays=()) is None
        assert calls == 1
        assert manager.last_probe_failure_reason() == expected_reason
