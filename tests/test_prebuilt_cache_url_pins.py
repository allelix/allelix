# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""ADR-0029: prebuilt HF caches use immutable revisions, with no network or git.

Upstream source data and live API releases are not prebuilt HF caches. Their
URLs are inventoried separately; this contract does not freeze those releases.
"""

from __future__ import annotations

import ast
import re
import tomllib
from pathlib import Path
from urllib.parse import urlsplit

import pytest

import allelix
from allelix.databases import (
    alphamissense_loader,
    cadd_loader,
    gnomad_loader,
    gwas_genome_af_loader,
    rsid_identity_loader,
    snpedia_loader,
    transcript_loader,
)

pytestmark = pytest.mark.use_real_gwas_companion_pin

_HF_COMMIT_URL_RE = re.compile(
    r"https://huggingface\.co/datasets/[^/?#]+/[^/?#]+/resolve/[0-9a-fA-F]{40}/[^/?#]+"
)

HF_CACHE_URLS = {
    "alphamissense": alphamissense_loader.ALPHAMISSENSE_CACHE_URL,
    "cadd": cadd_loader.CADD_CACHE_URL,
    "gnomad": gnomad_loader.GNOMAD_CACHE_URL,
    "rsid_identity": rsid_identity_loader.RSID_IDENTITY_CACHE_URL,
    "snpedia": snpedia_loader.SNPEDIA_CACHE_URL,
    "transcripts_GRCh38": transcript_loader.TRANSCRIPT_CACHE_URLS["GRCh38"],
    "transcripts_GRCh37": transcript_loader.TRANSCRIPT_CACHE_URLS["GRCh37"],
    "transcript_windows_GRCh38": transcript_loader.WINDOW_CACHE_URLS["GRCh38"],
    "transcript_windows_GRCh37": transcript_loader.WINDOW_CACHE_URLS["GRCh37"],
}
if gwas_genome_af_loader.is_published():
    HF_CACHE_URLS["gwas_genome_af"] = gwas_genome_af_loader.GWAS_GENOME_AF_CACHE_URL

# The transcript caches as published at allelix/allelix-transcripts (2.8):
# each asset's SHA-256, read from the published files.
TRANSCRIPT_ASSETS = {
    "transcripts.GRCh38.sqlite.gz": (
        "6fbd85b4f35c0f76cec29c74476cdf523848f284c5de61f871b94b95798f4bfe"
    ),
    "transcript_windows.GRCh38.sqlite.gz": (
        "12d5f2bf0a549a992f45b7d2730625051f933dbce879940e915af850b8334c40"
    ),
    "transcripts.GRCh37.sqlite.gz": (
        "9b599b329add1814c819ba4c74f679a8a58d18a7bc85aa5c05f9b14f20c08c19"
    ),
    "transcript_windows.GRCh37.sqlite.gz": (
        "53664849c9ce8f7c43fddb70d17be69f392af568f077b401c61b417e20d4dbe7"
    ),
}


@pytest.mark.parametrize("source", sorted(HF_CACHE_URLS))
def test_prebuilt_hf_cache_url_has_a_full_commit_pin(source: str) -> None:
    """Reject moving branches, tags and abbreviated commit names."""
    url = HF_CACHE_URLS[source]
    assert _HF_COMMIT_URL_RE.fullmatch(url), (
        f"{source}: expected resolve/<40-hex commit>/<asset>, got {url}"
    )


def test_all_hf_url_literals_are_in_the_prebuilt_cache_inventory() -> None:
    """A new HF endpoint cannot silently escape the per-source contract.

    Python's AST joins adjacent literals, including the loaders' split URLs.
    This scans package code, not tests or documentation; it needs no git tags
    and works in a shallow CI checkout. Runtime constants are tested above.
    """
    package = Path(allelix.__file__).resolve().parent
    found: set[str] = set()
    unexpected: list[str] = []
    for path in sorted(package.rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if not isinstance(node, ast.Constant) or not isinstance(node.value, str):
                continue
            url = node.value
            if not url.startswith(("https://", "http://")):
                continue
            if urlsplit(url).hostname != "huggingface.co":
                continue
            found.add(url)
            if url not in HF_CACHE_URLS.values():
                unexpected.append(f"{path.relative_to(package)}:{node.lineno}: {url}")
    assert not unexpected, "HF URL missing from the pin inventory: " + "; ".join(unexpected)
    assert found == set(HF_CACHE_URLS.values()), "Recheck the download-URL class inventory"


def test_identity_url_pin_keeps_the_released_asset_digest() -> None:
    """R1 pins the existing identity bytes; it does not publish a new cache."""
    assert rsid_identity_loader.RSID_IDENTITY_EXPECTED_SHA256 == (
        "2a00787cd0be4e7572efd21686013c49f3d0180137cd4403730524d50a5db285"
    )
    assert urlsplit(rsid_identity_loader.RSID_IDENTITY_CACHE_URL).path.endswith(
        "/rsid_identity.sqlite.gz"
    )


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_transcript_pins_pair_each_asset_with_its_published_digest(build: str) -> None:
    """Each URL names its build's asset at the one dataset commit, beside that file's SHA-256."""
    commit = transcript_loader.TRANSCRIPTS_HF_COMMIT
    assert re.fullmatch(r"[0-9a-f]{40}", commit)
    for urls, digests, asset in (
        (
            transcript_loader.TRANSCRIPT_CACHE_URLS,
            transcript_loader.TRANSCRIPT_CACHE_SHA256,
            f"transcripts.{build}.sqlite.gz",
        ),
        (
            transcript_loader.WINDOW_CACHE_URLS,
            transcript_loader.WINDOW_CACHE_SHA256,
            f"transcript_windows.{build}.sqlite.gz",
        ),
    ):
        assert urls[build] == (
            f"https://huggingface.co/datasets/allelix/allelix-transcripts/resolve/{commit}/{asset}"
        )
        assert re.fullmatch(r"[0-9a-f]{64}", digests[build])
        assert digests[build] == TRANSCRIPT_ASSETS[asset]


def _validate_gwas_genome_af_pin_pair(url: str, sha256: str) -> None:
    """Assert that a populated gwas_genome_af URL/SHA-256 pair satisfies ADR-0029."""
    assert bool(url) == bool(sha256), (
        "GWAS_GENOME_AF_CACHE_URL and GWAS_GENOME_AF_EXPECTED_SHA256 must either "
        "both be empty or both be populated"
    )
    if not url:
        return
    assert _HF_COMMIT_URL_RE.fullmatch(url), f"Expected 40-hex HF commit URL, got {url!r}"
    assert urlsplit(url).path.endswith("/gwas_genome_af.v4.1.sv1.sqlite.gz"), (
        f"Expected gwas_genome_af.v4.1.sv1.sqlite.gz asset URL, got {url!r}"
    )
    assert re.fullmatch(r"[0-9a-f]{64}", sha256), f"Expected 64-hex SHA-256, got {sha256!r}"


def test_gwas_genome_af_pin_pairing_and_populated_validation() -> None:
    """Real gwas_genome_af constants are paired cleanly and validate under ADR-0029 when set."""
    _validate_gwas_genome_af_pin_pair(
        gwas_genome_af_loader.GWAS_GENOME_AF_CACHE_URL,
        gwas_genome_af_loader.GWAS_GENOME_AF_EXPECTED_SHA256,
    )
    if gwas_genome_af_loader.is_published():
        assert (
            HF_CACHE_URLS.get("gwas_genome_af") == gwas_genome_af_loader.GWAS_GENOME_AF_CACHE_URL
        )

    sample_url = (
        "https://huggingface.co/datasets/allelix/allelix-gwas-genome-af/resolve/"
        f"{'a' * 40}/gwas_genome_af.v4.1.sv1.sqlite.gz"
    )
    sample_sha = "dcc58d1476b62468c3d14d3d05ad2592f9890d540fb20d49e1babde5ca343d09"
    _validate_gwas_genome_af_pin_pair(sample_url, sample_sha)


def _semver_tuple(version: str) -> tuple[int, int, int]:
    """Parse leading ``major.minor.patch`` integers from a PEP 440 version string."""
    match = re.match(r"^(\d+)\.(\d+)\.(\d+)", version.strip())
    assert match is not None, f"Unparseable package version: {version!r}"
    return int(match.group(1)), int(match.group(2)), int(match.group(3))


def _assert_release_version_gates(
    version: str,
    *,
    gwas_url: str,
    gwas_sha: str,
    hf_urls: dict[str, str],
    changelog_text: str,
) -> None:
    """Enforce v3.0.0+ companion pin publication and dated CHANGELOG release heading."""
    _validate_gwas_genome_af_pin_pair(gwas_url, gwas_sha)
    if _semver_tuple(version) >= (3, 0, 0):
        assert bool(gwas_url) and bool(gwas_sha), (
            f"Release {version} requires populated GWAS_GENOME_AF_CACHE_URL and "
            "GWAS_GENOME_AF_EXPECTED_SHA256 pins before launch"
        )
        assert hf_urls.get("gwas_genome_af") == gwas_url, (
            f"Release {version} must include gwas_genome_af in HF_CACHE_URLS"
        )
        heading_re = re.compile(
            rf"^## \[{re.escape(version)}\] - \d{{4}}-\d{{2}}-\d{{2}}\b",
            re.MULTILINE,
        )
        assert heading_re.search(changelog_text), (
            f"Release {version} requires a dated '## [{version}] - YYYY-MM-DD' "
            "section in CHANGELOG.md"
        )
    elif gwas_url:
        assert hf_urls.get("gwas_genome_af") == gwas_url


def test_v3_release_version_gate_enforces_gwas_companion_pins_and_dated_changelog() -> None:
    """Releasing >=3.0.0 fails closed unless companion pins and dated changelog are set."""
    repo_root = Path(__file__).resolve().parents[1]
    pyproject = tomllib.loads((repo_root / "pyproject.toml").read_text(encoding="utf-8"))
    version = str(pyproject["project"]["version"])
    changelog_text = (repo_root / "CHANGELOG.md").read_text(encoding="utf-8")

    # 1. Verify the live repository state (passes pre-launch <3.0.0 and enforces >=3.0.0).
    _assert_release_version_gates(
        version,
        gwas_url=gwas_genome_af_loader.GWAS_GENOME_AF_CACHE_URL,
        gwas_sha=gwas_genome_af_loader.GWAS_GENOME_AF_EXPECTED_SHA256,
        hf_urls=HF_CACHE_URLS,
        changelog_text=changelog_text,
    )
    if _semver_tuple(version) >= (3, 0, 0):
        assert gwas_genome_af_loader.is_published() is True

    # 2. Prove the gate itself fails closed for 3.0.0 with empty pins, missing inventory,
    #    or undated CHANGELOG, and passes once all three are populated.
    sample_url = (
        "https://huggingface.co/datasets/allelix/allelix-gwas-genome-af/resolve/"
        f"{'b' * 40}/gwas_genome_af.v4.1.sv1.sqlite.gz"
    )
    sample_sha = "dcc58d1476b62468c3d14d3d05ad2592f9890d540fb20d49e1babde5ca343d09"
    dated_changelog = "## [Unreleased]\n\n## [3.0.0] - 2026-12-10\n- Launch\n"
    unreleased_only = "## [Unreleased]\n- Draft\n"

    with pytest.raises(AssertionError, match="requires populated GWAS_GENOME_AF_CACHE_URL"):
        _assert_release_version_gates(
            "3.0.0",
            gwas_url="",
            gwas_sha="",
            hf_urls=dict(HF_CACHE_URLS),
            changelog_text=dated_changelog,
        )
    with pytest.raises(AssertionError, match="must include gwas_genome_af"):
        _assert_release_version_gates(
            "3.0.0",
            gwas_url=sample_url,
            gwas_sha=sample_sha,
            hf_urls={k: v for k, v in HF_CACHE_URLS.items() if k != "gwas_genome_af"},
            changelog_text=dated_changelog,
        )
    with pytest.raises(AssertionError, match="requires a dated"):
        _assert_release_version_gates(
            "3.0.0",
            gwas_url=sample_url,
            gwas_sha=sample_sha,
            hf_urls={**HF_CACHE_URLS, "gwas_genome_af": sample_url},
            changelog_text=unreleased_only,
        )
    _assert_release_version_gates(
        "3.0.0",
        gwas_url=sample_url,
        gwas_sha=sample_sha,
        hf_urls={**HF_CACHE_URLS, "gwas_genome_af": sample_url},
        changelog_text=dated_changelog,
    )
