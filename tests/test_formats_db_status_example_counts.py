"""formats.md's db status example gives the kept-transcript counts of the pinned caches.

Each count is the number of transcripts in the published file whose digest the
loader pins. A new pin fails here until its count, and the docs, follow it.
"""

from pathlib import Path

from allelix.databases import transcript_loader

# kept transcripts in each pinned transcripts.<build>.sqlite.gz, by its sha256
# (GRCh37: RPS17 left out)
PINNED_COUNTS = {
    "6fbd85b4f35c0f76cec29c74476cdf523848f284c5de61f871b94b95798f4bfe": 19410,  # GRCh38
    "9b599b329add1814c819ba4c74f679a8a58d18a7bc85aa5c05f9b14f20c08c19": 18387,  # GRCh37
}


def _count(build):
    return PINNED_COUNTS[transcript_loader.TRANSCRIPT_CACHE_SHA256[build]]


def test_every_pinned_transcript_file_has_a_known_count():
    assert set(transcript_loader.TRANSCRIPT_CACHE_SHA256.values()) == set(PINNED_COUNTS)


def test_formats_md_db_status_example_is_the_pinned_counts():
    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    example = f"(`GRCh37:{_count('GRCh37'):,}; GRCh38:{_count('GRCh38'):,}`)"
    assert example in text
    assert "18,388" not in text
