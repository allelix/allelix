"""Three passes through the Python API keep a recovered rsID in the ID column.

``2:1000 G>A`` with ID ``.``, named rs900227001 by ClinVar, goes through
``run_analysis`` then ``render_vcf`` three times, each pass reading the last
one's output, without passing CSQ names (as an API caller may). Every pass
writes rs900227001: a record with no names passed in is unknown, so its
display ID is kept, never overwritten by the decoded ``ALLELIX_SOURCE_ID``.
The first pass's ``recovered_rsids`` holds the name, as the general path
fills it.
"""

from __future__ import annotations

from datetime import UTC, datetime

from sibling_naming_caches import caches

from allelix.annotators.clinvar import ClinVarAnnotator
from allelix.parsers.vcf import VcfParser
from allelix.reports._pipeline import run_analysis
from allelix.reports.vcf import render_vcf

NAME = "rs900227001"


def test_three_api_passes_keep_the_recovered_id(tmp_path):
    data = caches(tmp_path / "data", clinvar=[(NAME, "2", 1100, "G", "A")])
    src = tmp_path / "input.vcf"
    src.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=2,length=243199373>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "2\t1000\t.\tG\tA\t50\tPASS\tDP=30\tGT:GQ:DP\t0/1:99:20\n"
    )
    ids, recovered = [], []
    cur = src
    for n in range(3):
        result = run_analysis(
            cur,
            VcfParser(min_gq=20),
            [ClinVarAnnotator(data)],
            build_override="GRCh37",
            collect_vcf_write_inputs=True,
        )
        wi = result.vcf_write_inputs
        recovered.append(dict(wi.recovered_rsids))
        out = tmp_path / f"pass{n + 1}.vcf"
        render_vcf(
            input_path=cur,
            output_path=out,
            build=result.build,
            annotators_used=result.annotators_used,
            annotations_by_key=wi.annotations_by_key,
            recovered_rsids=wi.recovered_rsids,
            reference_rows=wi.reference_rows,
            record_rows=wi.record_rows,
            record_recovered=wi.record_recovered,
            run_date=datetime(2001, 1, 1, tzinfo=UTC),
        )
        ids.append(
            next(ln.split("\t")[2] for ln in out.read_text().splitlines() if ln and ln[0] != "#")
        )
        cur = out
    assert ids == [NAME] * 3, ids
    assert recovered[0] == {("2", 1000, "G", "A"): NAME}, recovered
