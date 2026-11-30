# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""The transcript caches' pinned downloads (2.8; ADR-0029).

Each build has two files on ``allelix/allelix-transcripts``: the transcript
cache (MANE v1.5 and Ensembl 116's MT genes) and the reference-sequence
cache (each exon's window of the reference). Each URL names a Hugging Face
commit and each file's SHA-256 is held here; ``TranscriptAnnotator.setup()``
verifies a download against it before anything is installed, and the
installed file carries the verified digest as its freshness signal, which
``cache_status`` compares with these pins before every use.

The URLs are literal strings with the commit written in them, so the
class-inventory test reads them from the source. An empty pin means no
published cache is pinned in this build of allelix: ``setup()`` refuses.
"""

from __future__ import annotations

from allelix.databases._versions import TRANSCRIPT_SCHEMA_VERSION

BUILDS = ("GRCh38", "GRCh37")

# The record names in each file's ``database_versions``.
TRANSCRIPT_RECORD_NAME = "transcripts"
WINDOW_RECORD_NAME = "transcript_windows"
SCHEMA_TAG = f"sv:{TRANSCRIPT_SCHEMA_VERSION}"

# The Hugging Face commit both builds' files are pinned to (docs and review only:
# each URL below writes it out).
TRANSCRIPTS_HF_COMMIT = "13285ded94356b7ce485a6640538285e1bf741d9"

TRANSCRIPT_CACHE_URLS: dict[str, str] = {
    "GRCh38": (
        "https://huggingface.co/datasets/allelix/allelix-transcripts"
        "/resolve/13285ded94356b7ce485a6640538285e1bf741d9/transcripts.GRCh38.sqlite.gz"
    ),
    "GRCh37": (
        "https://huggingface.co/datasets/allelix/allelix-transcripts"
        "/resolve/13285ded94356b7ce485a6640538285e1bf741d9/transcripts.GRCh37.sqlite.gz"
    ),
}
TRANSCRIPT_CACHE_SHA256: dict[str, str] = {
    "GRCh38": "6fbd85b4f35c0f76cec29c74476cdf523848f284c5de61f871b94b95798f4bfe",
    "GRCh37": "9b599b329add1814c819ba4c74f679a8a58d18a7bc85aa5c05f9b14f20c08c19",
}
WINDOW_CACHE_URLS: dict[str, str] = {
    "GRCh38": (
        "https://huggingface.co/datasets/allelix/allelix-transcripts"
        "/resolve/13285ded94356b7ce485a6640538285e1bf741d9/transcript_windows.GRCh38.sqlite.gz"
    ),
    "GRCh37": (
        "https://huggingface.co/datasets/allelix/allelix-transcripts"
        "/resolve/13285ded94356b7ce485a6640538285e1bf741d9/transcript_windows.GRCh37.sqlite.gz"
    ),
}
WINDOW_CACHE_SHA256: dict[str, str] = {
    "GRCh38": "12d5f2bf0a549a992f45b7d2730625051f933dbce879940e915af850b8334c40",
    "GRCh37": "53664849c9ce8f7c43fddb70d17be69f392af568f077b401c61b417e20d4dbe7",
}


def transcript_filename(build: str) -> str:
    """The installed transcript cache's file name for ``build``."""
    return f"transcripts.{build}.sqlite"


def window_filename(build: str) -> str:
    """The installed reference-sequence cache's file name for ``build``."""
    return f"transcript_windows.{build}.sqlite"


def signal(sha256: str) -> str:
    """The freshness signal an install stamps: the verified download's digest."""
    return f"sha256:{sha256}"
