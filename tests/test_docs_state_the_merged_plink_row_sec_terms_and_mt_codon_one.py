"""The 2.8.0 texts state three rules as the code applies them.

- PLINK: a merged ``1/2`` row whose two ALTs carry different names keeps the
  generated ID. 2.7.1 kept the record's written rsID there, so the CHANGELOG
  does not say "as in 2.7.1", and formats.md lists the case among the
  exceptions to "An ID the input supplies is kept".
- Terms: the kept-Sec rule differs from VEP 116's terms as well as its names
  (MSRB1 ``CAGA>C`` is ``inframe_deletion`` where VEP 116 adds
  ``stop_gained``), so formats.md lists it among the term departures, and its
  Translation edits passage covers same-length changes.
- MT codon 1: on the recorded deletion witnesses VEP 116 keeps the start of a
  whole-codon-1 deletion on the left-aligned spelling, MT-ND2 included
  (``m.4469AATT>A``, ``inframe_deletion``), and gives ``start_lost`` on the
  right-shifted one (``m.8527ATGA>A``); the CHANGELOG says so by spelling.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _flat(path):
    return " ".join((ROOT / path).read_text(encoding="utf-8").split())


def _changelog_28():
    return _flat("CHANGELOG.md").split("## [2.8.0]", 1)[1].split(" ## [", 1)[0]


def _plink_section():
    return _flat("docs/formats.md").split("## PLINK export", 1)[1].split(" ## ", 1)[0]


def test_the_changelog_does_not_say_2_7_1_kept_the_generated_id_for_a_merged_row():
    text = _changelog_28()
    assert "two rsIDs name keeps the generated ID, as in 2.7.1" not in text
    sentence = text.split("A merged `1/2`", 1)[1].split(". ", 1)[0]
    assert "2.7.1" in sentence and "written rsID" in sentence, sentence


def test_formats_md_lists_the_merged_row_among_the_plink_id_exceptions():
    section = _plink_section()
    assert "An ID the input supplies is kept" in section
    exceptions = section.split("An ID the input supplies is kept", 1)[1][:1200]
    assert "`1/2`" in exceptions and "generated ID" in exceptions, exceptions


def test_formats_md_reads_sec_as_vep_116_and_lists_no_sec_term_departure():
    text = _flat("docs/formats.md")
    terms = text.split("- **Terms.**", 1)[1].split("- **Codon 1.**", 1)[0]
    assert (
        "Two rules on the vertebrate mitochondrial code differ from VEP's on purpose" not in terms
    )
    assert "selenocysteine" not in terms, terms
    edits = text.split("- **Translation edits.**", 1)[1].split("- **", 1)[0]
    assert "is read as VEP 116 reads it, in the terms and the name" in edits, edits
    assert "known limitation in the 25 selenoprotein genes, to be revisited in 2.9" in edits
    assert "departure" not in edits, edits


def test_the_changelog_states_vep_116s_codon_one_deletion_answer_by_spelling():
    text = _changelog_28()
    assert "`inframe_deletion` alone, on every gene but MT-ND2)" not in text
    assert "left spellings, including MT-ND2" in text, text
    assert "`start_lost` on their right-shifted spellings" in text, text


def test_formats_md_keeps_lift37s_model_where_vep_116_has_another_for_one_version():
    text = _flat("docs/formats.md")
    assert (
        "On GRCh37, VEP 116 can use a different biotype, CDS or protein model for the same "
        "transcript version. Allelix retains GENCODE 50 lift37's model; reference validation "
        "reports confirmed model differences as not comparable, with their counts."
    ) in text
