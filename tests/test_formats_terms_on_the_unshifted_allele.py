"""formats.md: the terms are computed on the unshifted allele, HGVSc on the 3'-shifted one."""

from pathlib import Path


def test_formats_md_says_a_term_can_disagree_with_the_shifted_name_beside_it():
    text = " ".join((Path(__file__).resolve().parents[1] / "docs/formats.md").read_text().split())
    assert "terms are computed on the allele as given, not 3'-shifted" in text
    assert "a term can disagree with the HGVSc beside it" in text
