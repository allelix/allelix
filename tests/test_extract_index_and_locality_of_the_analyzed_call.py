"""extract's preference for the analyzed call over a reference sibling: indexed, and local.

bcftools norm -m- writes a ``0/2`` call on ``G A,T`` as ``G A 0/0`` then
``G T 0/1``, copying the ID to both records:

- with the rsID placed at the site, the index answers it (no sequential
  fallback is reachable here) with the ``G/T`` call, as the sequential path
  does;
- the preference stays at the one position: a ``0/0`` record of the rsID at
  another position read first still answers it by file order, as before, and
  duplicate records of one allele keep line order.

All rsIDs and loci are synthetic.
"""

from __future__ import annotations

from types import SimpleNamespace

from revision_contract_helpers import P38, R1, caches, vcf
from test_indexed_extract_owns_each_answer import _Index

from allelix.cli import utility
from allelix.parsers.vcf import VcfParser


def _shown(found):
    return {k: (v.chromosome, v.position, v.allele1, v.allele2) for k, v in found.items()}


def test_the_index_answers_with_the_call_beside_a_reference_sibling(tmp_path):
    data = caches(tmp_path / "data", gnomad=[(R1, "G", "T")])
    path = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A", "0/0"), (P38, R1, "G", "T", "0/1")])
    found = utility._execute_tabix_extract(
        path, {R1}, None, data, SimpleNamespace(TabixFile=_Index), "GRCh38"
    )
    assert found is not None and R1 in found, found
    assert (found[R1].allele1, found[R1].allele2) == ("G", "T"), _shown(found)
    seq = utility._sequential_extract(VcfParser(), path, {R1}, data, "GRCh38")
    assert _shown(found) == _shown(seq)


def test_a_reference_record_at_another_position_read_first_keeps_file_order(tmp_path):
    data = caches(tmp_path / "data")
    path = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A", "0/0"), (P38 + 50, R1, "G", "T", "0/1")])
    seq = utility._sequential_extract(VcfParser(), path, {R1}, data, "GRCh38")
    assert (seq[R1].position, seq[R1].allele1, seq[R1].allele2) == (P38, "G", "G"), _shown(seq)


def test_duplicate_records_of_one_allele_keep_line_order(tmp_path):
    data = caches(tmp_path / "data")
    path = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "T", "0/0"), (P38, R1, "G", "T", "0/1")])
    seq = utility._sequential_extract(VcfParser(), path, {R1}, data, "GRCh38")
    assert (seq[R1].allele1, seq[R1].allele2) == ("G", "G"), _shown(seq)
