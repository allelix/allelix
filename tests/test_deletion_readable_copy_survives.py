"""An unreadable index cannot erase a readable deletion copy."""

import pytest
from revision_contract_helpers import P37, P38, R1, analyze, caches, found, vcf

from allelix.parsers.vcf import VcfQualityStats, _deletion_span_for


@pytest.mark.parametrize("info", ["END=150", "SVLEN=-50"])
@pytest.mark.parametrize("bad", ["²", "9" * 5000], ids=["superscript", "overlong"])
@pytest.mark.parametrize(
    "template,span",
    [
        ("1/{bad}", True),
        ("{bad}/1", True),
        ("1|{bad}", True),
        ("{bad}|1", True),
        ("0/{bad}", False),
        ("{bad}", False),
        ("./{bad}", True),
        ("{bad}|.", True),
    ],
)
def test_readable_deletion_copy_matches_an_unreadable_letter(info, bad, template, span):
    def inspect(index):
        cols = ["1", "100", ".", "G", "<DEL>", ".", "PASS", info, "GT", template.format(bad=index)]
        return _deletion_span_for(cols, 100, 0, VcfQualityStats())

    assert inspect("x") == ((101, 150) if span else None)
    assert inspect(bad) == inspect("x")


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("kind", ["END", "SVLEN"])
@pytest.mark.parametrize("gt", ["1/²", "²/1", "1|²", "1/x", "0/²"])
def test_deletion_copy_protects_reference_findings(tmp_path, build, pos, kind, gt):
    data = caches(tmp_path / "data", identity=[(R1, P38, "G", "A")], gwas=[(R1, "G")])
    info = f"END={pos + 99}" if kind == "END" else "SVLEN=-100"
    rows = [(pos - 6, ".", "C", "<DEL>", gt, info), (pos, R1, "G", "A", "0/0")]
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json", build=build)
    assert bool(found(report, "gwas")) == (gt == "0/²")
