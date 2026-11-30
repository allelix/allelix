"""export plink writes no dropped name, and a merged 1/2 row of two names keeps its generated ID.

- HBB pair ``C>T`` R1 ``1/0`` and ``C>G .`` ``0/1``: ClinVar's own ``C>G``
  row carries rs880271209, which the identity table places at 11:5226000.
  That position-found name is dropped (``position_found_rsid_dropped``):
  ``--vcf-out`` keeps ``.`` and extract says "not in file", so the ``C>G``
  row gets the generated ID too, never rs880271209.
- ``C A,T 1/2`` writing R1, where the identity table places R1 on ``C>A`` and
  rs880271203 on ``C>T``: the two ALTs carry different names, so the merged
  row keeps the generated ID (``11:5227003:C:A,T``).
"""

from __future__ import annotations

from sibling_naming_caches import HBB, R1, caches, extract_genotypes, plink_rows, vcf

DROPPED = "rs880271209"


def test_a_dropped_position_found_name_is_not_the_row_id(tmp_path):
    data = caches(
        tmp_path / "data",
        identity=[(R1, "11", HBB, "C", "T"), (DROPPED, "11", 5226000, "C", "G")],
        clinvar=[("", "11", HBB, "C", "T"), (DROPPED, "11", HBB, "C", "G")],
    )
    src = vcf(
        tmp_path / "in.vcf", [("11", HBB, R1, "C", "T", "1/0"), ("11", HBB, ".", "C", "G", "0/1")]
    )
    bim = plink_rows(data, src, tmp_path / "pl")
    (g_row,) = [b for b in bim if b[3] == str(HBB) and "G" in (b[4], b[5])]
    assert extract_genotypes(data, src, [DROPPED])[DROPPED] == "not in file"
    assert g_row[1] == f"11:{HBB}:C:G", g_row


def test_a_merged_row_whose_alts_carry_two_names_keeps_its_generated_id(tmp_path):
    data = caches(
        tmp_path / "data",
        identity=[(R1, "11", HBB, "C", "A"), ("rs880271203", "11", HBB, "C", "T")],
        clinvar=[("", "11", HBB, "C", "A"), ("", "11", HBB, "C", "T")],
    )
    src = vcf(tmp_path / "in.vcf", [("11", HBB, R1, "C", "A,T", "1/2")])
    ids = [b[1] for b in plink_rows(data, src, tmp_path / "pl") if b[3] == str(HBB)]
    assert ids == [f"11:{HBB}:C:A,T"], ids
