"""A full split call counts each listed record by the name of its own ALT.

Each record of one real ALT is named by its list's first rsID, R1, as a record read on its own
is; the list's choice binds nothing, while each occurrence that ClinVar's own row or the identity
table places on its record's ALT is bound, whichever listed rsID names the record.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, found, vcf, warning


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("identity_on", [False, True])
@pytest.mark.parametrize("bound", [0, 1, 2])
@pytest.mark.parametrize("listed", [f"{R1};{R2}", f"{R2};{R1}"])
def test_full_calls_count_records_by_their_final_name(
    tmp_path, build, pos, reverse, identity_on, bound, listed
):
    bindings = [(R1, "G", "A"), (R2, "G", "T")][:bound]
    data = caches(
        tmp_path / "data",
        clinvar=[("rs880271299", P38 + 5000, "C", "T"), *bindings],
        identity=(
            [("rs880271299", P38 + 5000, "C", "T")]
            + [(rid, P38, ref, alt) for rid, ref, alt in bindings]
            if identity_on
            else ()
        ),
    )
    rows = [(pos, listed, "G", "A", "1/0"), (pos, listed, "G", "T", "0/1")]
    if reverse:
        rows.reverse()
    report = analyze(data, vcf(tmp_path / "input.vcf", rows), tmp_path / "out.json", build=build)
    # each record is named by its first listed rsID that the identity table does not place on
    # the other ALT; its ClinVar row is labelled by 2.7.1's rule: under the row's own rsID where
    # the name is among ClinVar's rsIDs at the locus, else under the name
    placed = {alt: rid for rid, _ref, alt in bindings} if identity_on else {}
    order = listed.split(";")

    def name(alt):
        return next(r for r in order if r not in {v for k, v in placed.items() if k != alt})

    locus = {rid for rid, _ref, _alt in bindings}
    assert {(rid, alt) for rid, alt, _gt in found(report, "clinvar")} == {
        (rid if name(alt) in locus else name(alt), alt) for rid, _ref, alt in bindings
    }
    # each exact row binds its occurrence on its own record, with or without the identity
    # table and whichever listed rsID names the record; the other occurrences are unbound
    assert warning(report, "listed_rsid_unbound") == 4 - bound
    assert warning(report, "identity_locus_conflict") == 0
    assert warning(report, "position_found_rsid_dropped") == 0
    # every record's list names its own ALT
    assert warning(report, "listed_rsid_unnamed") == 0
