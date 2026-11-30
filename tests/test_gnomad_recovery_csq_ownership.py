"""Position recovery must not lend a record's name to another ALT on reread."""

import pytest
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, R1, R2, analyze, caches, found, vcf
from test_csq_names_survive_stamped_id import _names


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("binding", ["gnomad", "identity", "clinvar"])
def test_recovered_position_name_stays_on_its_own_alt_on_reread(
    tmp_path, monkeypatch, reverse, binding
):
    data = caches(
        tmp_path / "data",
        clinvar=[(R2, P38 + 10, "G", "T")] + ([(R1, "G", "A")] if binding == "clinvar" else []),
        gnomad=[(R1, "G", "A")] if binding == "gnomad" else [],
        identity=[(R1, P38, "G", "A")] if binding == "identity" else [],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    alts = ["T", "A"] if reverse else ["A", "T"]
    gt = "0/2" if reverse else "0/1"
    source = vcf(tmp_path / "input.vcf", [(P38, ".", "G", ",".join(alts), gt)])
    observed = []
    for attempt in range(3):
        output = tmp_path / f"written-{attempt}.vcf"
        report = analyze(data, source, tmp_path / f"report-{attempt}.json", "--vcf-out", output)
        row, names = _names(output, P38)
        observed.append((row, names, found(report, "clinvar")))
        source = output
    expected = {alts.index("A") + 1: R1, alts.index("T") + 1: ""}
    # Run every pass before asserting, so failures retain both sides of the leak.
    assert [r[2] for r, _, _ in observed] == [R1] * 3, observed
    assert [names for _, names, _ in observed] == [expected] * 3, observed
    assert all(findings == observed[0][2] for _, _, findings in observed)
    for attempt, (row, _, _) in enumerate(observed):
        assert ("ALLELIX_ORIGINAL_ID=." in row[7]) == (attempt == 0)
