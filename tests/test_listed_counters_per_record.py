"""listed_rsid_unbound counts every listing record by one rule, plain or split, joined or not.

A listed rsID is bound when the identity table places it on one of its record's
ALTs, or a source other than the list ties it to one: ClinVar's own exact row
for the ALT, or the chain's name for the ALT from any source but the list.
Counters are per record: two listing records at one site count as each would
alone, whether their calls are joined or two halves.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, vcf, warning

GTS = {"halves": ("0/1", "0/1"), "joined": ("1/0", "0/1"), "vt": ("1/.", "./1")}


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("named_rows", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("shape", sorted(GTS))
def test_a_listed_deletion_pair_counts_per_record_joined_or_not(
    tmp_path, build, pos, named_rows, reverse, shape
):
    # GAC>G and GA>G each list R1;R2; the identity table places R1 on GAC>G and R2 on GA>G
    data = caches(
        tmp_path / "data",
        clinvar=[(R1 if named_rows else "", "GAC", "G"), (R2 if named_rows else "", "GA", "G")],
        identity=[(R1, P38, "GAC", "G"), (R2, P38, "GA", "G")],
    )
    rows = [
        (pos, f"{R1};{R2}", "GAC", "G", GTS[shape][0]),
        (pos, f"{R1};{R2}", "GA", "G", GTS[shape][1]),
    ]
    if reverse:
        rows.reverse()
    report = analyze(data, vcf(tmp_path / "in.vcf", rows), tmp_path / "out.json", build=build)
    # each record binds its own placed rsID and leaves the other unbound, as alone (below)
    assert warning(report, "listed_rsid_unbound") == 2
    assert warning(report, "listed_rsid_unnamed") == 0


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("named_rows", [False, True])
@pytest.mark.parametrize("ref", ["GAC", "GA"])
def test_each_deletion_alone_counts_its_other_rsid(tmp_path, build, pos, named_rows, ref):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1 if named_rows else "", "GAC", "G"), (R2 if named_rows else "", "GA", "G")],
        identity=[(R1, P38, "GAC", "G"), (R2, P38, "GA", "G")],
    )
    source = vcf(tmp_path / "in.vcf", [(pos, f"{R1};{R2}", ref, "G", "0/1")])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    assert warning(report, "listed_rsid_unbound") == 1


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("listed", [f"{R1};{R2}", f"{R2};{R1}"])
@pytest.mark.parametrize(
    "sources,unbound",
    [
        ({}, 2),
        ({"identity": [(R2, P38, "G", "A")]}, 1),
        ({"identity": [(R1, P38, "G", "A"), (R2, P38, "G", "A")]}, 0),
        ({"clinvar": [(R2, "G", "A")]}, 1),
        ({"clinvar": [(R1, "G", "A"), (R2, "G", "A")]}, 0),
    ],
    ids=["unplaced", "one_placed", "both_placed", "one_clinvar_row", "two_clinvar_rows"],
)
def test_a_plain_listed_record_counts_by_the_same_rule(
    tmp_path, build, pos, listed, sources, unbound
):
    # an unrelated row elsewhere keeps the caches ready when the case has no row of its own
    far = ("rs880271299", P38 + 5000, "C", "T")
    data = caches(
        tmp_path / "data",
        clinvar=[far, *sources.get("clinvar", ())],
        identity=sources.get("identity", ()),
    )
    source = vcf(tmp_path / "in.vcf", [(pos, listed, "G", "A", "0/1")])
    report = analyze(data, source, tmp_path / "out.json", build=build)
    # neither the list's order nor which rsID it chose changes what a source binds
    assert warning(report, "listed_rsid_unbound") == unbound
    assert warning(report, "listed_rsid_unnamed") == 0
