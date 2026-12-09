#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Render the core-dependency Homebrew formula ``Formula/allelix.rb`` (ADR-0077).

Installs Allelix with pure core runtime dependencies and their PEP 517 build
backends only (never ``pysam``, ``htslib``, or ``cython``). Can either resolve
compatible sdist URLs + SHA-256 digests from the PyPI JSON API starting from
``pyproject.toml`` (``--resolve-pypi``) or read a pre-resolved JSON manifest
(``--resources-json``) for offline rendering and testing. Also provides
``--check-existing-formula`` for fail-closed tap version/downgrade checks.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
import tomllib
import urllib.parse
import urllib.request
from collections import deque
from pathlib import Path
from typing import TYPE_CHECKING, Any

from packaging.markers import InvalidMarker, Marker
from packaging.requirements import InvalidRequirement, Requirement
from packaging.specifiers import InvalidSpecifier, SpecifierSet
from packaging.version import InvalidVersion, Version

if TYPE_CHECKING:
    from collections.abc import Iterable, Sequence

# Allow direct invocation (`python scripts/render_homebrew_formula.py`) on clean
# runners where `allelix` is not pre-installed in site-packages.
_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

# Core runtime packages (direct + transitive) for ``brew install allelix/tap/allelix``.
# Optional extras (``pysam`` / ``htslib`` for CADD full mode and tabix indexing) are
# intentionally excluded to keep Homebrew builds lightweight and free of native bio libs.
CORE_RESOURCES: tuple[str, ...] = (
    "click",
    "markdown-it-py",
    "mdurl",
    "mwparserfromhell",
    "pygments",
    "pyyaml",
    "rich",
)

# PEP 517 build backends installed first in valid topological order so Homebrew's
# offline ``--no-binary :all: --no-build-isolation`` sdist builds succeed without
# network access:
#   - flit-core, poetry-core, setuptools are self-hosted (zero build deps)
#   - wheel, packaging, pathspec build with flit-core
#   - setuptools-scm builds with setuptools + packaging
#   - calver builds with setuptools
#   - pluggy builds with setuptools + setuptools-scm
#   - trove-classifiers builds with setuptools + calver
#   - hatchling builds with itself and imports packaging, pathspec, pluggy, trove-classifiers
BUILD_BACKEND_ORDER: tuple[str, ...] = (
    "flit-core",
    "poetry-core",
    "setuptools",
    "wheel",
    "packaging",
    "vcs-versioning",
    "setuptools-scm",
    "calver",
    "pathspec",
    "pluggy",
    "trove-classifiers",
    "hatchling",
)

_KNOWN_BUILD_EDGES: dict[str, tuple[str, ...]] = {
    "wheel": ("flit-core",),
    "packaging": ("flit-core",),
    "pathspec": ("flit-core",),
    "vcs-versioning": ("flit-core", "setuptools", "packaging"),
    "setuptools-scm": ("setuptools", "packaging", "vcs-versioning"),
    "calver": ("setuptools",),
    "pluggy": ("setuptools", "setuptools-scm"),
    "trove-classifiers": ("setuptools", "calver"),
    "hatchling": ("packaging", "pathspec", "pluggy", "trove-classifiers"),
}
_BOOTSTRAP_ROOT_BACKENDS: frozenset[str] = frozenset({"flit-core", "poetry-core", "setuptools"})

_TARGET_PYTHON_VERSION = "3.12"
_TARGET_PYTHON_FULL_VERSION = "3.12.0"

# Homebrew target platforms evaluated for PEP 508 environment markers (extra="").
_HOMEBREW_MARKER_ENVS: tuple[dict[str, str], ...] = (
    {
        "python_version": _TARGET_PYTHON_VERSION,
        "python_full_version": _TARGET_PYTHON_FULL_VERSION,
        "os_name": "posix",
        "sys_platform": "darwin",
        "platform_system": "Darwin",
        "platform_machine": "arm64",
        "implementation_name": "cpython",
        "platform_python_implementation": "CPython",
        "extra": "",
    },
    {
        "python_version": _TARGET_PYTHON_VERSION,
        "python_full_version": _TARGET_PYTHON_FULL_VERSION,
        "os_name": "posix",
        "sys_platform": "darwin",
        "platform_system": "Darwin",
        "platform_machine": "x86_64",
        "implementation_name": "cpython",
        "platform_python_implementation": "CPython",
        "extra": "",
    },
    {
        "python_version": _TARGET_PYTHON_VERSION,
        "python_full_version": _TARGET_PYTHON_FULL_VERSION,
        "os_name": "posix",
        "sys_platform": "linux",
        "platform_system": "Linux",
        "platform_machine": "x86_64",
        "implementation_name": "cpython",
        "platform_python_implementation": "CPython",
        "extra": "",
    },
    {
        "python_version": _TARGET_PYTHON_VERSION,
        "python_full_version": _TARGET_PYTHON_FULL_VERSION,
        "os_name": "posix",
        "sys_platform": "linux",
        "platform_system": "Linux",
        "platform_machine": "aarch64",
        "implementation_name": "cpython",
        "platform_python_implementation": "CPython",
        "extra": "",
    },
)

_FORBIDDEN_PACKAGES = frozenset({"pysam", "htslib", "cython"})
_VERSION_RE = re.compile(r"^[0-9]+\.[0-9]+\.[0-9]+(?:[a-zA-Z0-9.-]*)?$")
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_PKG_NAME_RE = re.compile(r"^[A-Za-z0-9._-]+$")
_HOST_RE = re.compile(r"^(?:[A-Za-z0-9](?:[A-Za-z0-9-]{0,61}[A-Za-z0-9])?\.)+[A-Za-z]{2,}$")
_URL_SDIST_VERSION_RE = re.compile(r"/allelix-([^/]+?)\.tar\.gz$")
_URL_GITHUB_TAG_VERSION_RE = re.compile(r"/v([0-9][^/]*?)\.tar\.gz$")

# Strict canonical Homebrew formula line grammar for fail-closed version checks.
_CANONICAL_ASCII_RE = re.compile(r"[\t\n\x20-\x7e]*")
_CANONICAL_CLASS_RE = re.compile(r"^class [A-Z][A-Za-z0-9_]* < Formula(?:[ \t]+#.*)?$")
_CANONICAL_END_COL0_RE = re.compile(r"^end(?:[ \t]+#.*)?$")
_CANONICAL_END_IND2_RE = re.compile(r"^  end(?:[ \t]+#.*)?$")
_CANONICAL_INCLUDE_RE = re.compile(r"^  include Language::Python::Virtualenv(?:[ \t]+#.*)?$")
_CANONICAL_DEF_INSTALL_RE = re.compile(r"^  def install(?:[ \t]+#.*)?$")
_CANONICAL_TEST_DO_RE = re.compile(r"^  test do(?:[ \t]+#.*)?$")
_CANONICAL_INSTALL_PREFIX: tuple[str, ...] = (
    '    venv = virtualenv_create(libexec, "python3.12")',
    '    ENV["PYYAML_FORCE_CYTHON"] = "0"',
    '    ENV["PYYAML_FORCE_LIBYAML"] = "0"',
)
_CANONICAL_BUILD_BACKENDS_LINE_RE = re.compile(r"^    build_backends = %w\[[a-z0-9 -]*\]$")
_CANONICAL_INSTALL_SUFFIX: tuple[str, ...] = (
    "    build_backends.each do |name|",
    "      if resources.any? { |r| r.name == name }",
    "        venv.pip_install resource(name), build_isolation: false",
    "      end",
    "    end",
    "    runtime_resources = resources.reject { |r| build_backends.include?(r.name) }",
    "    unless runtime_resources.empty?",
    "      venv.pip_install runtime_resources, build_isolation: false",
    "    end",
    "    venv.pip_install_and_link buildpath, build_isolation: false",
)
_CANONICAL_TEST_LINES: tuple[str, ...] = (
    '    assert_match version.to_s, shell_output("#{bin}/allelix --version")',
)
_CANONICAL_TRAILING_COMMENT_RE = re.compile(r"^[ \t]*(?:#.*)?$")
_CANONICAL_SIMPLE_DSL_RE = re.compile(r"^  (desc|homepage|license|sha256)[ \t]+")
_CANONICAL_DEPENDS_ON_RE = re.compile(r"^  depends_on[ \t]+")
_CANONICAL_DEPENDS_TAIL_RE = re.compile(r"^(?:[ \t]*=>[ \t]*:[a-z_][a-z0-9_]*)?[ \t]*(?:#.*)?$")
_CANONICAL_RESOURCE_OPEN_RE = re.compile(r"^  resource[ \t]+")
_CANONICAL_RESOURCE_DO_TAIL_RE = re.compile(r"^[ \t]+do(?:[ \t]+#.*)?$")
_CANONICAL_RESOURCE_ITEM_RE = re.compile(r"^    (url|sha256|version)[ \t]+")
_CANONICAL_VERSION_RE = re.compile(r"^  version(?P<sep>\(|[ \t]+)")
_CANONICAL_URL_RE = re.compile(r"^  url(?P<sep>\(|[ \t]+)")
_CANONICAL_URL_USING_RE = re.compile(r"^[ \t]*,[ \t]*using:[ \t]*:[a-z_][a-z0-9_]*")


def normalize_pkg_name(name: str) -> str:
    """Normalize a Python distribution name per PEP 503."""
    return re.sub(r"[-_.]+", "-", name.strip()).lower()


def _ruby_escape(value: str) -> str:
    """Escape a value safely for a Ruby double-quoted string literal (blocks interpolation)."""
    return value.replace("\\", "\\\\").replace('"', '\\"').replace("#", "\\#")


def _validate_version(version: str) -> str:
    if not _VERSION_RE.match(version):
        msg = f"Invalid release version: {version!r}"
        raise ValueError(msg)
    try:
        Version(version)
    except InvalidVersion as exc:
        msg = f"Invalid PEP 440 release version: {version!r}"
        raise ValueError(msg) from exc
    return version


def _validate_sha256(digest: str) -> str:
    norm = digest.strip().lower()
    if not _SHA256_RE.match(norm):
        msg = f"Invalid SHA-256 digest: {digest!r}"
        raise ValueError(msg)
    return norm


def _validate_https_url(url: str) -> str:
    if not url or any(
        ch.isspace() or ord(ch) < 0x20 or ord(ch) == 0x7F or ch in '"\\#' for ch in url
    ):
        msg = f"Invalid HTTPS URL: {url!r}"
        raise ValueError(msg)
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme != "https" or not parsed.netloc or not parsed.hostname:
        msg = f"Invalid HTTPS URL: {url!r}"
        raise ValueError(msg)
    try:
        port = parsed.port
    except ValueError as exc:
        msg = f"Invalid HTTPS URL port: {url!r}"
        raise ValueError(msg) from exc
    if port is not None and not (1 <= port <= 65535):
        msg = f"Invalid HTTPS URL port: {url!r}"
        raise ValueError(msg)
    if parsed.username or parsed.password or not _HOST_RE.match(parsed.hostname):
        msg = f"Invalid HTTPS URL host: {url!r}"
        raise ValueError(msg)
    if not parsed.path or parsed.path == "/":
        msg = f"Invalid HTTPS URL path: {url!r}"
        raise ValueError(msg)
    return url


def _validate_resource(entry: dict[str, Any]) -> tuple[str, str, str]:
    name = str(entry.get("name", "")).strip()
    if not name or not _PKG_NAME_RE.match(name):
        msg = f"Invalid resource name: {name!r}"
        raise ValueError(msg)
    norm_name = normalize_pkg_name(name)
    if norm_name in _FORBIDDEN_PACKAGES:
        msg = f"Forbidden optional native dependency in Homebrew formula: {name!r}"
        raise ValueError(msg)
    raw_url = entry.get("url", "")
    if not isinstance(raw_url, str):
        msg = f"Invalid HTTPS URL: {raw_url!r}"
        raise ValueError(msg)
    url = _validate_https_url(raw_url)
    sha256 = _validate_sha256(str(entry.get("sha256", "")))
    return norm_name, url, sha256


def parse_pep440(raw: str) -> tuple[Version, bool] | None:
    """Parse a PEP 440 version into ``(Version, is_prerelease)``, or None if invalid."""
    try:
        ver = Version(raw.strip())
    except InvalidVersion:
        return None
    return ver, (ver.is_prerelease or ver.is_devrelease)


def version_satisfies(version: str, specifiers: str) -> bool:
    """Return True if ``version`` satisfies a PEP 440 specifier set."""
    spec = specifiers.strip().lstrip("(").rstrip(")").strip()
    if not spec:
        return True
    try:
        ver = Version(version.strip())
        spec_set = SpecifierSet(spec)
    except (InvalidVersion, InvalidSpecifier):
        return False
    return spec_set.contains(ver, prereleases=False)


def marker_applies_to_homebrew(
    marker_text: str | None,
    *,
    extras: Iterable[str] = (),
) -> bool:
    """Return True if a PEP 508 marker applies to any Homebrew Python 3.12 target.

    Evaluates the empty extra (unconditional runtime deps) plus any explicitly
    requested extras (e.g. ``parent[feature]`` evaluates ``extra == "feature"``).
    Raises ``ValueError`` (fails closed) on malformed marker syntax.
    """
    if not marker_text or not marker_text.strip():
        return True
    try:
        marker = Marker(marker_text)
    except InvalidMarker as exc:
        msg = f"Invalid PEP 508 environment marker: {marker_text!r}"
        raise ValueError(msg) from exc
    extra_values: tuple[str, ...] = ("", *sorted({normalize_pkg_name(e) for e in extras if e}))
    for env in _HOMEBREW_MARKER_ENVS:
        for extra_val in extra_values:
            eval_env = env if not extra_val else {**env, "extra": extra_val}
            if marker.evaluate(eval_env):
                return True
    return False


def parse_requirement(
    raw: str,
    *,
    active_extras: frozenset[str] = frozenset(),
) -> tuple[str, str, frozenset[str]] | None:
    """Parse a PEP 508 requirement into ``(name, specifiers, extras)`` if applicable.

    Explicitly rejects PEP 508 direct URL references (``pkg @ https://...``) and
    fails closed with ``ValueError`` on malformed requirement or marker syntax.
    """
    try:
        req = Requirement(raw)
    except InvalidRequirement as exc:
        msg = f"Invalid PEP 508 requirement: {raw!r}"
        raise ValueError(msg) from exc
    if req.url is not None:
        msg = f"Direct URL PEP 508 requirements are not allowed in Homebrew formula: {raw!r}"
        raise ValueError(msg)
    if req.marker is not None and not marker_applies_to_homebrew(
        str(req.marker), extras=active_extras
    ):
        return None
    req_extras = frozenset(normalize_pkg_name(e) for e in req.extras)
    return normalize_pkg_name(req.name), str(req.specifier), req_extras


def load_core_dependencies(pyproject_path: Path | None = None) -> list[str]:
    """Read ``[project].dependencies`` from ``pyproject.toml``."""
    path = pyproject_path or (_REPO_ROOT / "pyproject.toml")
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    deps = data.get("project", {}).get("dependencies", [])
    if not isinstance(deps, list) or not all(isinstance(d, str) for d in deps):
        msg = f"Invalid [project].dependencies in {path}"
        raise ValueError(msg)
    return list(deps)


def _version_from_formula_url(url: str) -> str | None:
    """Extract an Allelix version strictly from the path of a PyPI sdist or GitHub tag URL."""
    if any(ch.isspace() or ch in ";?#%" for ch in url):
        msg = f"Invalid formula URL containing disallowed delimiter or whitespace: {url!r}"
        raise ValueError(msg)
    parsed = urllib.parse.urlsplit(url)
    if parsed.query or parsed.fragment:
        msg = f"Formula URL must not contain a query or fragment: {url!r}"
        raise ValueError(msg)
    path = parsed.path
    m = _URL_SDIST_VERSION_RE.search(path)
    if m is not None:
        return m.group(1).strip()
    m_gh = _URL_GITHUB_TAG_VERSION_RE.search(path)
    if m_gh is not None:
        return m_gh.group(1).strip()
    return None


def _consume_plain_ruby_str(
    line: str,
    pos: int,
    *,
    allow_escapes: bool = True,
) -> tuple[str, int]:
    r"""Read one plain single- or double-quoted Ruby string literal starting at ``pos``.

    Rejects unescaped interpolation (``#{``, ``#@``, ``#$``) inside double-quoted
    strings, forbids all backslash escapes when ``allow_escapes=False`` (used for
    ``url`` and ``version``), restricts escapes in other header strings to
    ``\\``, ``\"``, ``\#`` (double-quoted) or ``\\``, ``\'`` (single-quoted),
    and fails closed on unterminated strings.
    """
    n = len(line)
    if pos >= n or line[pos] not in ("'", '"'):
        msg = f"Expected plain quoted string literal in canonical formula line: {line!r}"
        raise ValueError(msg)
    quote = line[pos]
    allowed_escapes = ("\\", '"', "#") if quote == '"' else ("\\", "'")
    i = pos + 1
    out: list[str] = []
    while i < n:
        ch = line[i]
        if quote == '"' and ch == "#" and i + 1 < n and line[i + 1] in ("{", "@", "$"):
            msg = f"Interpolated string is not allowed in canonical formula header: {line!r}"
            raise ValueError(msg)
        if ch == "\\":
            if not allow_escapes:
                msg = (
                    f"Backslash escapes are not allowed in canonical url/version literal: {line!r}"
                )
                raise ValueError(msg)
            if i + 1 >= n:
                msg = f"Unterminated string escape in canonical formula header: {line!r}"
                raise ValueError(msg)
            nxt = line[i + 1]
            if nxt not in allowed_escapes:
                msg = f"Unsupported string escape \\{nxt} in canonical formula header: {line!r}"
                raise ValueError(msg)
            out.append(nxt)
            i += 2
            continue
        if ch == quote:
            return "".join(out), i + 1
        out.append(ch)
        i += 1
    msg = f"Unterminated string literal in canonical formula header: {line!r}"
    raise ValueError(msg)


def _validate_canonical_body(block_kind: str, body_lines: list[str]) -> None:
    """Verify that a ``def install`` or ``test do`` block matches the canonical template."""
    if block_kind == "install":
        expected_len = len(_CANONICAL_INSTALL_PREFIX) + 1 + len(_CANONICAL_INSTALL_SUFFIX)
        if (
            len(body_lines) != expected_len
            or tuple(body_lines[: len(_CANONICAL_INSTALL_PREFIX)]) != _CANONICAL_INSTALL_PREFIX
            or not _CANONICAL_BUILD_BACKENDS_LINE_RE.match(
                body_lines[len(_CANONICAL_INSTALL_PREFIX)]
            )
            or tuple(body_lines[len(_CANONICAL_INSTALL_PREFIX) + 1 :]) != _CANONICAL_INSTALL_SUFFIX
        ):
            msg = "Non-canonical def install body in existing formula"
            raise ValueError(msg)
        return
    if tuple(body_lines) != _CANONICAL_TEST_LINES:
        msg = "Non-canonical test do body in existing formula"
        raise ValueError(msg)


def _parse_canonical_header_line(line: str) -> tuple[str, str | None]:
    """Validate one allowlisted 2-space-indented Homebrew header DSL statement."""
    if _CANONICAL_INCLUDE_RE.match(line):
        return "include", None

    m_simple = _CANONICAL_SIMPLE_DSL_RE.match(line)
    if m_simple is not None:
        _, end_pos = _consume_plain_ruby_str(line, m_simple.end())
        if _CANONICAL_TRAILING_COMMENT_RE.match(line[end_pos:]):
            return m_simple.group(1), None
        msg = f"Trailing tokens on canonical {m_simple.group(1)} line: {line!r}"
        raise ValueError(msg)

    m_dep = _CANONICAL_DEPENDS_ON_RE.match(line)
    if m_dep is not None:
        _, end_pos = _consume_plain_ruby_str(line, m_dep.end())
        if _CANONICAL_DEPENDS_TAIL_RE.match(line[end_pos:]):
            return "depends_on", None
        msg = f"Non-canonical depends_on line in existing formula: {line!r}"
        raise ValueError(msg)

    m_res = _CANONICAL_RESOURCE_OPEN_RE.match(line)
    if m_res is not None:
        _, end_pos = _consume_plain_ruby_str(line, m_res.end())
        if _CANONICAL_RESOURCE_DO_TAIL_RE.match(line[end_pos:]):
            return "resource", None
        msg = f"Non-canonical resource header line in existing formula: {line!r}"
        raise ValueError(msg)

    m_ver = _CANONICAL_VERSION_RE.match(line)
    if m_ver is not None:
        val, end_pos = _consume_plain_ruby_str(line, m_ver.end(), allow_escapes=False)
        rest = line[end_pos:]
        if m_ver.group("sep") == "(":
            if not rest.startswith(")"):
                msg = f"Non-canonical parenthesized version line in existing formula: {line!r}"
                raise ValueError(msg)
            rest = rest[1:]
        if not _CANONICAL_TRAILING_COMMENT_RE.match(rest):
            msg = f"Trailing tokens on canonical version line in existing formula: {line!r}"
            raise ValueError(msg)
        return "version", val.strip()

    m_url = _CANONICAL_URL_RE.match(line)
    if m_url is not None:
        val, end_pos = _consume_plain_ruby_str(line, m_url.end(), allow_escapes=False)
        rest = line[end_pos:]
        m_using = _CANONICAL_URL_USING_RE.match(rest)
        if m_using is not None:
            rest = rest[m_using.end() :]
        if m_url.group("sep") == "(":
            if not rest.startswith(")"):
                msg = f"Non-canonical parenthesized url line in existing formula: {line!r}"
                raise ValueError(msg)
            rest = rest[1:]
        if not _CANONICAL_TRAILING_COMMENT_RE.match(rest):
            msg = f"Trailing tokens on canonical url line in existing formula: {line!r}"
            raise ValueError(msg)
        return "url", val.strip()

    msg = f"Non-canonical Homebrew formula header line in existing formula: {line!r}"
    raise ValueError(msg)


def extract_formula_version(formula_text: str) -> str | None:
    """Extract the top-level Allelix version from a canonical ``Formula/allelix.rb``.

    Uses a strict, fail-closed canonical Homebrew formula allowlist rather than
    attempting to parse arbitrary Ruby. Accepts formulas produced by
    ``render_formula()`` and clean single-line canonical Homebrew DSL headers
    (``include Language::Python::Virtualenv``, ``desc``, ``homepage``,
    ``license``, ``sha256``, ``depends_on``, plain single/double-quoted ``url``
    without query/fragment/percent delimiters and with optional
    ``using: :symbol``, plain ``version``, canonical
    ``resource "..." do ... end`` blocks, and exact canonical ``def install`` /
    ``test do`` templates). Rejects non-ASCII or control characters (including
    NUL, standalone CR, EOF bytes, and Unicode line separators), unsupported
    string escapes, ``=begin``/``=end`` block comments,
    interpolated/compound/conditional Ruby, unexpected lines outside the class,
    duplicate blocks or top-level ``url``/``version`` declarations, and
    conflicting ``url`` vs ``version`` values with ``ValueError``.
    """
    normalized = formula_text.replace("\r\n", "\n")
    if _CANONICAL_ASCII_RE.fullmatch(normalized) is None:
        msg = "Non-ASCII or control character is not allowed in existing formula"
        raise ValueError(msg)

    state = "BEFORE_CLASS"
    top_urls: list[str] = []
    top_versions: list[str] = []
    body_kind: str | None = None
    body_lines: list[str] = []
    seen_body_blocks: set[str] = set()

    for lineno, line in enumerate(normalized.split("\n"), start=1):
        if state == "IN_BODY_BLOCK":
            if _CANONICAL_END_IND2_RE.match(line):
                assert body_kind is not None
                _validate_canonical_body(body_kind, body_lines)
                body_kind = None
                body_lines = []
                state = "BODY"
                continue
            body_lines.append(line)
            continue

        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue

        if state == "BEFORE_CLASS":
            if _CANONICAL_CLASS_RE.match(line):
                state = "HEADER"
                continue
            msg = f"Non-canonical line {lineno} outside Formula class: {line!r}"
            raise ValueError(msg)

        if state == "HEADER":
            if _CANONICAL_END_COL0_RE.match(line):
                state = "AFTER_CLASS"
                continue
            if _CANONICAL_DEF_INSTALL_RE.match(line):
                seen_body_blocks.add("install")
                body_kind = "install"
                body_lines = []
                state = "IN_BODY_BLOCK"
                continue
            if _CANONICAL_TEST_DO_RE.match(line):
                seen_body_blocks.add("test")
                body_kind = "test"
                body_lines = []
                state = "IN_BODY_BLOCK"
                continue
            kind, value = _parse_canonical_header_line(line)
            if kind == "resource":
                state = "IN_RESOURCE"
            elif kind == "url" and value is not None:
                top_urls.append(value)
            elif kind == "version" and value is not None:
                top_versions.append(value)
            continue

        if state == "IN_RESOURCE":
            if _CANONICAL_END_IND2_RE.match(line):
                state = "HEADER"
                continue
            m_item = _CANONICAL_RESOURCE_ITEM_RE.match(line)
            if m_item is None:
                msg = f"Non-canonical line {lineno} inside resource block: {line!r}"
                raise ValueError(msg)
            item_kind = m_item.group(1)
            _, end_pos = _consume_plain_ruby_str(
                line,
                m_item.end(),
                allow_escapes=(item_kind == "sha256"),
            )
            if not _CANONICAL_TRAILING_COMMENT_RE.match(line[end_pos:]):
                msg = f"Trailing tokens on resource line {lineno}: {line!r}"
                raise ValueError(msg)
            continue

        if state == "BODY":
            if _CANONICAL_DEF_INSTALL_RE.match(line):
                if "install" in seen_body_blocks:
                    msg = f"Duplicate def install block on line {lineno} in existing formula"
                    raise ValueError(msg)
                seen_body_blocks.add("install")
                body_kind = "install"
                body_lines = []
                state = "IN_BODY_BLOCK"
                continue
            if _CANONICAL_TEST_DO_RE.match(line):
                if "test" in seen_body_blocks:
                    msg = f"Duplicate test do block on line {lineno} in existing formula"
                    raise ValueError(msg)
                seen_body_blocks.add("test")
                body_kind = "test"
                body_lines = []
                state = "IN_BODY_BLOCK"
                continue
            if _CANONICAL_END_COL0_RE.match(line):
                state = "AFTER_CLASS"
                continue
            msg = f"Non-canonical line {lineno} in formula body section: {line!r}"
            raise ValueError(msg)

        msg = f"Unexpected trailing line {lineno} after Formula class: {line!r}"
        raise ValueError(msg)

    if state != "AFTER_CLASS":
        msg = "Unterminated Formula class or block in existing formula"
        raise ValueError(msg)

    if len(top_urls) > 1 or len(top_versions) > 1:
        msg = "Ambiguous multiple top-level url or version declarations in existing formula"
        raise ValueError(msg)

    explicit_ver = top_versions[0] if top_versions else None
    url_ver = _version_from_formula_url(top_urls[0]) if top_urls else None
    if explicit_ver is not None and url_ver is not None:
        try:
            ver_explicit = Version(explicit_ver)
            ver_url = Version(url_ver)
        except InvalidVersion as exc:
            msg = (
                f"Unparseable top-level version {explicit_ver!r} or url version "
                f"{url_ver!r} in existing formula"
            )
            raise ValueError(msg) from exc
        if ver_explicit != ver_url:
            msg = (
                f"Conflicting top-level version {explicit_ver!r} and "
                f"url version {url_ver!r} in existing formula"
            )
            raise ValueError(msg)
    if explicit_ver is not None:
        return explicit_ver
    return url_ver


def check_existing_formula(formula_path: Path, target_version: str) -> tuple[str, str | None]:
    """Compare an existing tap formula against ``target_version`` (fail-closed).

    Returns one of:
      - ``("missing", None)`` when ``formula_path`` does not exist yet
      - ``("upgrade", existing_ver)`` when ``existing_ver < target_version``
      - ``("same", existing_ver)`` when ``existing_ver == target_version``
      - ``("downgrade", existing_ver)`` when ``existing_ver > target_version``

    Raises ``ValueError`` if ``formula_path`` exists but its version cannot be
    extracted or parsed as a valid PEP 440 version.
    """
    _validate_version(target_version)
    target = Version(target_version)
    if not formula_path.exists():
        return "missing", None
    text = formula_path.read_text(encoding="utf-8")
    existing_raw = extract_formula_version(text)
    if existing_raw is None:
        msg = f"Cannot determine installed version from existing formula {formula_path}"
        raise ValueError(msg)
    try:
        existing = Version(existing_raw)
    except InvalidVersion as exc:
        msg = f"Existing formula {formula_path} has unparseable version {existing_raw!r}"
        raise ValueError(msg) from exc
    if existing == target:
        return "same", existing_raw
    if existing > target:
        return "downgrade", existing_raw
    return "upgrade", existing_raw


def _fetch_pypi_json(url: str, *, timeout: float = 30.0) -> dict[str, Any]:
    from allelix.databases.manager import open_url

    req = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "allelix-homebrew-formula-builder",
        },
    )
    with open_url(req, timeout=timeout) as resp:
        payload = json.loads(resp.read().decode("utf-8"))
    if not isinstance(payload, dict):
        msg = f"Unexpected PyPI response payload from {url}"
        raise RuntimeError(msg)
    return payload


def _candidate_sdists(
    data: dict[str, Any],
    specs: tuple[str, ...],
) -> list[tuple[Version, str, dict[str, Any]]]:
    """Return compatible, non-yanked, stable Python 3.12 sdists sorted newest-first."""
    releases = data.get("releases")
    candidates: list[tuple[Version, str, dict[str, Any]]] = []

    if isinstance(releases, dict) and releases:
        for ver_str, files in releases.items():
            parsed = parse_pep440(ver_str)
            if parsed is None:
                continue
            ver_obj, is_pre = parsed
            if is_pre:
                continue
            if not all(version_satisfies(ver_str, s) for s in specs):
                continue
            if not isinstance(files, list):
                continue
            sdist = next(
                (
                    f
                    for f in files
                    if isinstance(f, dict)
                    and f.get("packagetype") == "sdist"
                    and not f.get("yanked", False)
                    and version_satisfies(
                        _TARGET_PYTHON_VERSION, str(f.get("requires_python") or "")
                    )
                ),
                None,
            )
            if sdist is not None:
                candidates.append((ver_obj, ver_str, sdist))
    else:
        info = data.get("info", {})
        ver_str = str(info.get("version") or "0.0.0")
        parsed = parse_pep440(ver_str)
        if (
            parsed is not None
            and not parsed[1]
            and all(version_satisfies(ver_str, s) for s in specs)
        ):
            sdist = next(
                (
                    u
                    for u in data.get("urls", [])
                    if isinstance(u, dict)
                    and u.get("packagetype") == "sdist"
                    and not u.get("yanked", False)
                    and version_satisfies(
                        _TARGET_PYTHON_VERSION,
                        str(u.get("requires_python") or info.get("requires_python") or ""),
                    )
                ),
                None,
            )
            if sdist is not None:
                candidates.append((parsed[0], ver_str, sdist))

    candidates.sort(key=lambda item: item[0], reverse=True)
    return candidates


def _expand_backend_closure(
    seeds: Iterable[str],
    available_pkgs: set[str],
    deps: dict[str, set[str]],
) -> set[str]:
    """Expand the full transitive prerequisite closure of ``seeds`` within ``available_pkgs``."""
    closure: set[str] = {pkg for pkg in seeds if pkg in available_pkgs}
    queue: deque[str] = deque(sorted(closure))
    while queue:
        pkg = queue.popleft()
        for dep in sorted(deps.get(pkg, ())):
            if dep in available_pkgs and dep not in closure:
                closure.add(dep)
                queue.append(dep)
    return closure


def _build_prereq_graph(
    closure: set[str],
    deps: dict[str, set[str]],
) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """Build and validate the directed prerequisite graph over ``closure``.

    Combines declared ``requires`` edges, known PEP 517 build-system edges, and
    bootstrap-root edges (every non-root package without explicit known build
    edges depends on any present root bootstrap backends). Fails closed with
    ``ValueError`` on self-loops or missing known build prerequisites.
    """
    prereqs: dict[str, set[str]] = {pkg: set() for pkg in closure}
    dependents: dict[str, set[str]] = {pkg: set() for pkg in closure}
    present_roots = _BOOTSTRAP_ROOT_BACKENDS & closure

    def _add_edge(prereq: str, pkg: str) -> None:
        if prereq == pkg:
            msg = f"Cyclic build-backend self-dependency detected for {pkg!r}"
            raise ValueError(msg)
        if prereq in closure and pkg in closure:
            prereqs[pkg].add(prereq)
            dependents[prereq].add(pkg)

    for pkg in sorted(closure):
        for dep in sorted(deps.get(pkg, ())):
            _add_edge(dep, pkg)
        if pkg in _KNOWN_BUILD_EDGES:
            for dep in _KNOWN_BUILD_EDGES[pkg]:
                if dep not in closure:
                    msg = f"Missing required build prerequisite {dep!r} for {pkg!r}"
                    raise ValueError(msg)
                _add_edge(dep, pkg)
        elif pkg not in _BOOTSTRAP_ROOT_BACKENDS:
            # Transitive build prerequisites (not themselves root bootstrap backends)
            # build after the root PEP 517 backends are installed.
            for root_backend in sorted(present_roots):
                _add_edge(root_backend, pkg)
    return prereqs, dependents


def _toposort_closure(
    closure: set[str],
    deps: dict[str, set[str]],
) -> tuple[list[str], dict[str, set[str]]]:
    """Topologically sort ``closure`` using ``_build_prereq_graph``, rejecting cycles."""
    prereqs, dependents = _build_prereq_graph(closure, deps)
    rank = {name: idx for idx, name in enumerate(BUILD_BACKEND_ORDER)}
    in_degree = {pkg: len(p_deps) for pkg, p_deps in prereqs.items()}
    ready = sorted(
        (pkg for pkg, deg in in_degree.items() if deg == 0),
        key=lambda p: (rank.get(p, len(BUILD_BACKEND_ORDER)), p),
    )
    order: list[str] = []
    while ready:
        current = ready.pop(0)
        order.append(current)
        for dep_of in sorted(dependents[current]):
            in_degree[dep_of] -= 1
            if in_degree[dep_of] == 0:
                ready.append(dep_of)
                ready.sort(key=lambda p: (rank.get(p, len(BUILD_BACKEND_ORDER)), p))

    if len(order) != len(closure):
        remaining = sorted(closure - set(order))
        msg = f"Cyclic build-backend dependency detected among {remaining!r}"
        raise ValueError(msg)
    return order, prereqs


def _toposort_build_backends(
    solved_pkgs: set[str],
    resolved_deps: dict[str, set[str]],
) -> list[str]:
    """Compute a valid topological install order for the build-backend closure.

    Starts from all resolved seed backends in ``BUILD_BACKEND_ORDER``, expands
    their full transitive dependency closure from ``resolved_deps`` (so build
    prerequisites such as ``vcs-versioning`` required by ``setuptools-scm`` are
    included automatically), and topologically sorts using the unified
    prerequisite graph.
    """
    seeds = [pkg for pkg in BUILD_BACKEND_ORDER if pkg in solved_pkgs]
    if not seeds:
        return []
    closure = _expand_backend_closure(seeds, solved_pkgs, resolved_deps)
    order, _ = _toposort_closure(closure, resolved_deps)
    return order


def resolve_pypi_resources(
    packages: tuple[str, ...] | None = None,
    *,
    pyproject_path: Path | None = None,
    include_build_backends: bool = True,
    timeout: float = 30.0,
) -> list[dict[str, Any]]:
    """Resolve the core runtime (and PEP 517 build-backend) sdist closure via backtracking.

    Reads ``[project].dependencies`` from ``pyproject.toml`` by default, follows
    transitive runtime ``requires_dist`` (preserving requested extras), filters
    out yanked releases and Python-incompatible sdists, evaluates PEP 508 markers
    across Homebrew target platforms using ``packaging``, backtracks cleanly when
    version constraints conflict, rejects direct URL requirements and forbidden
    optional native dependencies (``pysam``, ``htslib``, ``cython``), and stamps
    the derived topological ``build_order`` on every package in the build-backend
    closure.
    """
    initial_specs: list[str] = (
        list(packages) if packages is not None else load_core_dependencies(pyproject_path)
    )
    if include_build_backends:
        initial_specs.extend(BUILD_BACKEND_ORDER)

    root_constraints: dict[str, tuple[str, ...]] = {}
    root_extras: dict[str, frozenset[str]] = {}
    for raw_req in initial_specs:
        parsed = parse_requirement(raw_req)
        if parsed is None:
            continue
        name, spec, req_extras = parsed
        if name in _FORBIDDEN_PACKAGES:
            msg = f"Forbidden optional native dependency in Homebrew formula: {name!r}"
            raise ValueError(msg)
        existing = root_constraints.get(name, ())
        root_constraints[name] = (*existing, spec) if spec and spec not in existing else existing
        root_extras[name] = root_extras.get(name, frozenset()) | req_extras

    pkg_cache: dict[str, dict[str, Any]] = {}
    ver_raw_reqs_cache: dict[tuple[str, str], list[str]] = {}

    def _get_pkg_data(pkg: str) -> dict[str, Any]:
        if pkg not in pkg_cache:
            pkg_cache[pkg] = _fetch_pypi_json(f"https://pypi.org/pypi/{pkg}/json", timeout=timeout)
        return pkg_cache[pkg]

    def _get_raw_reqs(pkg: str, ver_str: str) -> list[str]:
        key = (pkg, ver_str)
        if key not in ver_raw_reqs_cache:
            data = _get_pkg_data(pkg)
            info_ver = str(data.get("info", {}).get("version") or "")
            if ver_str == info_ver:
                raw_reqs = list(data.get("info", {}).get("requires_dist") or [])
            else:
                ver_data = _fetch_pypi_json(
                    f"https://pypi.org/pypi/{pkg}/{ver_str}/json", timeout=timeout
                )
                raw_reqs = list(ver_data.get("info", {}).get("requires_dist") or [])
            ver_raw_reqs_cache[key] = [r for r in raw_reqs if isinstance(r, str)]
        return ver_raw_reqs_cache[key]

    def _get_deps(
        pkg: str,
        ver_str: str,
        active_extras: frozenset[str],
    ) -> list[tuple[str, str, frozenset[str]]]:
        parsed_deps: list[tuple[str, str, frozenset[str]]] = []
        for raw_dep in _get_raw_reqs(pkg, ver_str):
            dep = parse_requirement(raw_dep, active_extras=active_extras)
            if dep is None:
                continue
            dep_name, dep_spec, dep_extras = dep
            if dep_name in _FORBIDDEN_PACKAGES:
                msg = f"Forbidden optional native dependency pulled by {pkg!r}: {dep_name!r}"
                raise ValueError(msg)
            parsed_deps.append((dep_name, dep_spec, dep_extras))
        return parsed_deps

    def _backtrack(
        constraints: dict[str, tuple[str, ...]],
        req_extras: dict[str, frozenset[str]],
        chosen: dict[str, tuple[str, dict[str, Any]]],
        expanded_extras: dict[str, frozenset[str]],
    ) -> tuple[dict[str, tuple[str, dict[str, Any]]], dict[str, frozenset[str]]] | None:
        unresolved = [pkg for pkg in sorted(constraints) if pkg not in chosen]
        if not unresolved:
            return chosen, expanded_extras

        # Choose the unresolved package with fewest valid candidates (MRV heuristic).
        best_pkg = ""
        best_cands: list[tuple[Version, str, dict[str, Any]]] | None = None
        for pkg in unresolved:
            cands = _candidate_sdists(_get_pkg_data(pkg), constraints[pkg])
            if not cands:
                return None
            if best_cands is None or len(cands) < len(best_cands):
                best_pkg = pkg
                best_cands = cands

        assert best_cands is not None
        for _, ver_str, sdist in best_cands:
            next_constraints = dict(constraints)
            next_extras = dict(req_extras)
            next_chosen = dict(chosen)
            next_chosen[best_pkg] = (ver_str, sdist)
            next_expanded = dict(expanded_extras)

            # Expand best_pkg plus any already-chosen package that gains a new extra.
            work: deque[str] = deque([best_pkg])
            conflict = False
            while work and not conflict:
                cur_pkg = work.popleft()
                cur_ver = next_chosen[cur_pkg][0]
                cur_ex = next_extras.get(cur_pkg, frozenset())
                prev_ex = next_expanded.get(cur_pkg)
                if prev_ex is not None and cur_ex <= prev_ex:
                    continue
                next_expanded[cur_pkg] = cur_ex
                for dep_name, dep_spec, dep_extras in _get_deps(cur_pkg, cur_ver, cur_ex):
                    if (
                        dep_name in next_chosen
                        and dep_spec
                        and not version_satisfies(next_chosen[dep_name][0], dep_spec)
                    ):
                        conflict = True
                        break
                    cur_specs = next_constraints.get(dep_name, ())
                    next_constraints[dep_name] = (
                        (*cur_specs, dep_spec)
                        if dep_spec and dep_spec not in cur_specs
                        else cur_specs
                    )
                    merged_ex = next_extras.get(dep_name, frozenset()) | dep_extras
                    next_extras[dep_name] = merged_ex
                    if dep_name in next_chosen and not (
                        merged_ex <= next_expanded.get(dep_name, frozenset())
                    ):
                        work.append(dep_name)
            if conflict:
                continue
            solution = _backtrack(next_constraints, next_extras, next_chosen, next_expanded)
            if solution is not None:
                return solution
        return None

    result = _backtrack(root_constraints, root_extras, {}, {})
    if result is None:
        msg = (
            "Could not resolve a compatible set of non-yanked Python "
            f"{_TARGET_PYTHON_VERSION} sdists for {sorted(root_constraints)!r}"
        )
        raise RuntimeError(msg)

    solved, final_extras = result
    resolved_deps: dict[str, set[str]] = {
        pkg: {
            dep_name
            for dep_name, _, _ in _get_deps(pkg, ver_str, final_extras.get(pkg, frozenset()))
        }
        for pkg, (ver_str, _sdist) in solved.items()
    }
    build_order_list = (
        _toposort_build_backends(set(solved), resolved_deps) if include_build_backends else []
    )
    build_order_map = {pkg: idx for idx, pkg in enumerate(build_order_list)}

    resolved: list[dict[str, Any]] = []
    for pkg in sorted(solved):
        _, sdist = solved[pkg]
        entry: dict[str, Any] = {
            "name": pkg,
            "url": _validate_https_url(str(sdist["url"])),
            "sha256": _validate_sha256(str(sdist["digests"]["sha256"])),
        }
        deps_sorted = sorted(resolved_deps.get(pkg, ()))
        if deps_sorted:
            entry["requires"] = deps_sorted
        if pkg in build_order_map:
            entry["build_order"] = build_order_map[pkg]
        resolved.append(entry)
    return resolved


def render_formula(
    *,
    version: str,
    sdist_url: str,
    sdist_sha256: str,
    resources: list[dict[str, Any]],
    build_backends: Sequence[str] | None = None,
) -> str:
    """Render the complete Homebrew Ruby formula text."""
    _validate_version(version)
    url = _ruby_escape(_validate_https_url(sdist_url))
    sha256 = _validate_sha256(sdist_sha256)
    validated = [_validate_resource(item) for item in resources]
    validated.sort(key=lambda item: item[0])
    manifest_pkgs = {name for name, _, _ in validated}
    if len(manifest_pkgs) != len(validated):
        msg = "Duplicate normalized resource names in Homebrew manifest"
        raise ValueError(msg)

    resource_blocks: list[str] = []
    for name, res_url, res_sha in validated:
        esc_name = _ruby_escape(name)
        esc_url = _ruby_escape(res_url)
        resource_blocks.append(
            f'  resource "{esc_name}" do\n    url "{esc_url}"\n    sha256 "{res_sha}"\n  end'
        )
    resources_section = "\n\n".join(resource_blocks)
    if resources_section:
        resources_section = "\n" + resources_section + "\n"

    manifest_deps: dict[str, set[str]] = {}
    stamp_map: dict[str, int] = {}
    for item in resources:
        if not isinstance(item, dict):
            continue
        pkg_norm = normalize_pkg_name(str(item.get("name", "")))
        if "build_order" in item and item["build_order"] is not None:
            raw_order = item["build_order"]
            if not isinstance(raw_order, int) or isinstance(raw_order, bool):
                msg = f"Invalid 'build_order' for resource {pkg_norm!r}: {raw_order!r}"
                raise ValueError(msg)
            stamp_map[pkg_norm] = raw_order
        raw_reqs = item.get("requires")
        if raw_reqs is None:
            continue
        if not isinstance(raw_reqs, list) or not all(isinstance(r, str) for r in raw_reqs):
            msg = f"Invalid 'requires' metadata for resource {pkg_norm!r}"
            raise ValueError(msg)
        dep_set: set[str] = set()
        for raw_req in raw_reqs:
            parsed_req = parse_requirement(raw_req)
            if parsed_req is None:
                continue
            dep_name, _, _ = parsed_req
            if dep_name == pkg_norm:
                msg = f"Cyclic build-backend self-dependency detected for {pkg_norm!r}"
                raise ValueError(msg)
            if dep_name not in manifest_pkgs:
                msg = (
                    f"Missing declared prerequisite {dep_name!r} required by "
                    f"resource {pkg_norm!r} in manifest"
                )
                raise ValueError(msg)
            dep_set.add(dep_name)
        manifest_deps[pkg_norm] = dep_set

    explicit_order_map: dict[str, int] | None = None
    if build_backends is not None:
        explicit_list = [normalize_pkg_name(b) for b in build_backends]
        if len(set(explicit_list)) != len(explicit_list):
            msg = "Duplicate package names in explicit 'build_backends'"
            raise ValueError(msg)
        forbidden_explicit = sorted(set(explicit_list) & _FORBIDDEN_PACKAGES)
        if forbidden_explicit:
            msg = (
                "Forbidden optional native dependency in explicit build_backends: "
                f"{forbidden_explicit!r}"
            )
            raise ValueError(msg)
        missing_from_manifest = sorted(set(explicit_list) - manifest_pkgs)
        if missing_from_manifest:
            msg = (
                "Explicit build_backends references package(s) missing from manifest: "
                f"{missing_from_manifest!r}"
            )
            raise ValueError(msg)
        explicit_order_map = {pkg: idx for idx, pkg in enumerate(explicit_list)}

    active_order_map = explicit_order_map if explicit_order_map is not None else stamp_map
    backend_seeds = (
        (manifest_pkgs & set(BUILD_BACKEND_ORDER)) | set(active_order_map) | set(stamp_map)
    )
    if backend_seeds:
        if explicit_order_map is not None and not explicit_order_map:
            msg = (
                "Explicit build_backends cannot be empty when build backend resources are present"
            )
            raise ValueError(msg)
        # Derive and validate the full build-backend closure through the single
        # unified prerequisite graph (bootstrap roots + known PEP 517 edges +
        # declared requires), rejecting self-loops, cycles, missing prerequisites,
        # incomplete/duplicate order stamps, explicit empty build_backends when
        # backends are present, and any prerequisite ordering violation.
        closure = _expand_backend_closure(backend_seeds, manifest_pkgs, manifest_deps)
        derived, closure_prereqs = _toposort_closure(closure, manifest_deps)

        if explicit_order_map is not None or stamp_map:
            missing_orders = sorted(closure - set(active_order_map))
            if missing_orders:
                msg = f"Incomplete build_order stamps: missing prerequisites {missing_orders!r}"
                raise ValueError(msg)
            if len(set(active_order_map.values())) != len(active_order_map):
                msg = "Duplicate 'build_order' values in Homebrew manifest"
                raise ValueError(msg)
            for pkg, prereqs_set in closure_prereqs.items():
                for prereq in prereqs_set:
                    if active_order_map[prereq] >= active_order_map[pkg]:
                        msg = (
                            f"Invalid build_order: prerequisite {prereq!r} "
                            f"(order {active_order_map[prereq]}) must precede {pkg!r} "
                            f"(order {active_order_map[pkg]})"
                        )
                        raise ValueError(msg)
            ordered_backends = sorted(active_order_map, key=lambda p: (active_order_map[p], p))
        else:
            ordered_backends = derived
    elif explicit_order_map is not None:
        ordered_backends = []
    else:
        ordered_backends = list(BUILD_BACKEND_ORDER)

    build_order_ruby = " ".join(ordered_backends)

    return (
        "class Allelix < Formula\n"
        "  include Language::Python::Virtualenv\n"
        "\n"
        '  desc "Offline-first, privacy-preserving genotype analysis toolkit"\n'
        '  homepage "https://allelix.io"\n'
        f'  url "{url}"\n'
        f'  sha256 "{sha256}"\n'
        '  license "AGPL-3.0-or-later"\n'
        "\n"
        '  depends_on "libyaml"\n'
        '  depends_on "python@3.12"\n'
        f"{resources_section}"
        "\n"
        "  def install\n"
        '    venv = virtualenv_create(libexec, "python3.12")\n'
        '    ENV["PYYAML_FORCE_CYTHON"] = "0"\n'
        '    ENV["PYYAML_FORCE_LIBYAML"] = "0"\n'
        f"    build_backends = %w[{build_order_ruby}]\n"
        "    build_backends.each do |name|\n"
        "      if resources.any? { |r| r.name == name }\n"
        "        venv.pip_install resource(name), build_isolation: false\n"
        "      end\n"
        "    end\n"
        "    runtime_resources = resources.reject { |r| build_backends.include?(r.name) }\n"
        "    unless runtime_resources.empty?\n"
        "      venv.pip_install runtime_resources, build_isolation: false\n"
        "    end\n"
        "    venv.pip_install_and_link buildpath, build_isolation: false\n"
        "  end\n"
        "\n"
        "  test do\n"
        '    assert_match version.to_s, shell_output("#{bin}/allelix --version")\n'
        "  end\n"
        "end\n"
    )


def sha256_file(path: Path) -> str:
    """Return the lowercase hex SHA-256 digest of ``path``."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for rendering ``Formula/allelix.rb`` or checking existing tap formulas."""
    parser = argparse.ArgumentParser(description="Render Allelix Homebrew formula.")
    parser.add_argument("--version", required=True, help="Release version (e.g. 3.0.0).")
    parser.add_argument(
        "--check-existing-formula",
        type=Path,
        default=None,
        help="Compare an existing Formula/allelix.rb against --version (fail-closed).",
    )
    parser.add_argument("--url", default=None, help="Exact PyPI sdist URL.")
    parser.add_argument("--sha256", default=None, help="Verified SHA-256 of the sdist.")
    group = parser.add_mutually_exclusive_group(required=False)
    group.add_argument(
        "--resources-json",
        type=Path,
        help="Path to JSON list of {name, url, sha256} core resource entries.",
    )
    group.add_argument(
        "--resolve-pypi",
        action="store_true",
        help="Resolve core resource sdist URLs and SHA-256 digests live from PyPI.",
    )
    parser.add_argument("--output", type=Path, default=None, help="Output formula path.")
    args = parser.parse_args(argv)

    if args.check_existing_formula is not None:
        status, existing_ver = check_existing_formula(args.check_existing_formula, args.version)
        if status == "missing":
            sys.stdout.write("MISSING\n")
        else:
            sys.stdout.write(f"{status.upper()}:{existing_ver}\n")
        return 0

    if not args.url or not args.sha256 or (not args.resolve_pypi and args.resources_json is None):
        parser.error("--url, --sha256, and one of --resolve-pypi or --resources-json are required")

    if args.resolve_pypi:
        resources: list[dict[str, Any]] = resolve_pypi_resources()
    else:
        raw = json.loads(args.resources_json.read_text(encoding="utf-8"))
        if not isinstance(raw, list):
            msg = "--resources-json must contain a JSON array"
            raise ValueError(msg)
        resources = raw

    rendered = render_formula(
        version=args.version,
        sdist_url=args.url,
        sdist_sha256=args.sha256,
        resources=resources,
    )
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    else:
        sys.stdout.write(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
