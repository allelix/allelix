"""Half calls sharing a merged input record retain distinct ALT bindings."""

from collections import Counter

import pytest
from allele_naming_contract_helpers import at, findings, names, reject, stamp_names
from consequence_output_helpers import transcripts
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, extract, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse_alts", [False, True])
@pytest.mark.parametrize("reverse_records", [False, True])
@pytest.mark.parametrize("sibling", ["filtered", "missing", "alone"])
def test_each_merged_half_uses_its_record_and_its_alt(
    tmp_path, monkeypatch, build, pos, reverse_alts, reverse_records, sibling
):
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
        clinvar=[("", "G", "A"), ("", "G", "T")],
        gwas=[(R1, "A"), (R2, "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, build, pos, "GC")
    alts = ["T", "A"] if reverse_alts else ["A", "T"]
    ids = f"{R2};{R1}" if reverse_alts else f"{R1};{R2}"
    rows = [(pos, ids, "G", ",".join(alts), "1/2")]
    if sibling != "alone":
        rows.append(
            (
                pos,
                ".",
                "G",
                "C" if sibling == "filtered" else "GT",
                "0/1" if sibling == "filtered" else "./.",
            )
        )
    if reverse_records:
        rows.reverse()
    source = vcf(tmp_path / "input.vcf", rows)
    if sibling == "filtered":
        reject(source, pos, "C")
    expected = Counter({(R1, "A"): 1, (R2, "T"): 1})
    for attempt in range(2):
        output = tmp_path / f"output-{attempt}.vcf"
        report = analyze(
            data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output, build=build
        )
        assert findings(report, "gwas") == expected
        assert findings(report, "clinvar") == expected
        row = next(r for r in at(output, pos) if "," in r[4])
        assert row[2] == ids
        assert names(output, row) == {i + 1: R1 if a == "A" else R2 for i, a in enumerate(alts)}
        assert stamp_names(row) == {"A": R1, "T": R2}
        if sibling == "filtered":
            text = extract(data, source, build, [R1, R2])
            for rid, alt in ((R1, "A"), (R2, "T")):
                line = next(s for s in text.splitlines() if rid in s)
                assert f"{alt}/-" in line, line
                assert ("T/-" if alt == "A" else "A/-") not in line, line
        if sibling == "missing":
            # an uncalled insertion after base 0 changes no base the merged record changes:
            # it makes no split site, so extract shows the merged record's whole call
            text = extract(data, source, build, [R1, R2])
            for rid in (R1, R2):
                line = next(s for s in text.splitlines() if rid in s)
                assert "/".join(alts) in line, line
        source = output
