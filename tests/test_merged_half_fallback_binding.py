"""A newly resolved half name belongs to both its record and its ALT."""

import pytest
from allele_naming_contract_helpers import reject
from consequence_output_helpers import transcripts
from revision_contract_helpers import P38, R1, R2, caches, vcf
from test_alt_name_identity_precedence import R3, _finding_names, _names, _run, _slot


@pytest.mark.parametrize("reverse", [False, True])
def test_tied_merged_halves_keep_their_own_alt_after_name_propagation(
    tmp_path, monkeypatch, reverse
):
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A"), ("", "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T"), (R3, P38, "G", "T")],
        gwas=[(R1, "A"), (R2, "T"), (R3, "T")],
    )
    transcripts(data, tmp_path / "tx", monkeypatch, "GRCh38", P38, "GC")
    alts = "T,A" if reverse else "A,T"
    source = vcf(tmp_path / "in.vcf", [(P38, ".", "G", alts, "1/2"), (P38, ".", "G", "C", "0/1")])
    reject(source, P38, "C")
    observed = []
    for attempt in range(2):
        out, report, rows = _run(data, source, tmp_path, f"out-{attempt}")
        row = next(r for r in rows if "," in r[4])
        observed.append((report, row, _names(out, row)))
        source = out
    for report, row, names in observed:
        assert _finding_names(report, "clinvar", "A") == {R1}
        assert _finding_names(report, "clinvar", "T") == {R2}
        assert _finding_names(report, "gwas", "A") == {R1}
        assert _finding_names(report, "gwas", "T") == {R2}
        assert names == {"A": R1, "T": R2}
        assert _slot(row, "A") == R1 and _slot(row, "T") == R2
        assert row[2] == "."
