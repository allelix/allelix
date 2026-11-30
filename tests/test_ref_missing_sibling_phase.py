"""Phased REF evidence agrees with the heterozygote's REF haplotype."""

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, found, vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize(
    "carrier,sibling", [("0|1", "0|."), ("0|1", ".|0"), ("1|0", "0|."), ("1|0", ".|0")]
)
@pytest.mark.parametrize("phase", ["implicit", "same", "different", "unphased"])
@pytest.mark.parametrize("reverse", [False, True])
def test_ref_evidence_respects_the_shared_phase_set(
    tmp_path, build, pos, carrier, sibling, phase, reverse
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A")],
        identity=[(R1, P38, "G", "A")],
        pharmgkb=[(R1, "AG")],
        snpedia=[(R1, "A", "G")],
    )
    aligned = carrier.index("0") == sibling.index("0")
    whole = phase in ("different", "unphased") or aligned
    if phase == "unphased":
        carrier, sibling = carrier.replace("|", "/"), sibling.replace("|", "/")
    rows = [(pos, ".", "G", "A", carrier), (pos, ".", "G", "T", sibling)]
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    if phase in ("same", "different"):
        lines = source.read_text().splitlines()
        for i, line in enumerate(lines):
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if cols[1] == str(pos):
                ps = "100" if phase == "same" or cols[4] == "A" else "200"
                cols[8] += ":PS"
                cols[9] += ":" + ps
                lines[i] = "\t".join(cols)
        source.write_text("\n".join(lines) + "\n")
    report = analyze(data, source, tmp_path / "out.json", build=build)
    assert found(report, "clinvar") == {(R1, "A", "heterozygous" if whole else "half_call")}
    for name in ("pharmgkb", "snpedia"):
        assert found(report, name) == ({(R1, "A", "heterozygous")} if whole else set())
