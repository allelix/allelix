"""PLINK must retain (record, ALT) ownership when a locus has several REF spellings.

All identifiers, positions and genotypes here are synthetic. Two deletions
at one position have different REFs but the same ALT, G. The chain names
each record separately; an uncalled sibling's G must neither replace nor
erase the called record's G name. The same-name cases are positive controls.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, invoke, records, vcf

from allelix.annotators.naming_chain import Named
from allelix.cli.utility import _PlinkNames
from allelix.models import Variant

OWN_REF = "GCCAC"
SIBLING_REF = "GCCA"
ALT = "G"
NAME_CASES = [
    pytest.param(R1, R2, id="different-names"),
    pytest.param(R1, "", id="unnamed-sibling-does-not-erase"),
    pytest.param("", R2, id="named-sibling-does-not-lend"),
    pytest.param(R1, R1, id="same-name-control"),
]


@pytest.mark.parametrize("own_name,sibling_name", NAME_CASES)
@pytest.mark.parametrize("reverse", [False, True])
def test_plink_projection_keeps_the_record_key(own_name, sibling_name, reverse):
    own_index, sibling_index = (1, 0) if reverse else (0, 1)
    entries = [
        ((own_index, ALT), Named(own_name, "identity" if own_name else "")),
        ((sibling_index, ALT), Named(sibling_name, "identity" if sibling_name else "")),
    ]
    call = Variant(
        rsid=own_name,
        chromosome="1",
        position=P38,
        allele1=ALT,
        allele2=ALT,
        ref=OWN_REF,
        ref_from_input=True,
        input_alt=ALT,
        record_index=own_index,
    )
    call.naming = dict(sorted(entries))
    row = _PlinkNames([]).row(call)
    assert row is call
    assert row.rsid == own_name
    assert (row.ref, row.allele1, row.allele2) == (OWN_REF, ALT, ALT)


@pytest.mark.parametrize("own_name,sibling_name", NAME_CASES)
@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("sibling_state", ["reference", "no-call", "filtered"])
def test_plink_and_analysis_name_the_same_called_record(
    tmp_path, own_name, sibling_name, build, reverse, sibling_state
):
    identity = []
    if own_name:
        identity.append((own_name, P38, OWN_REF, ALT))
    if sibling_name:
        identity.append((sibling_name, P38, SIBLING_REF, ALT))
    data = caches(tmp_path / "data", identity=identity)
    position = P37 if build == "GRCh37" else P38
    sibling_gt = {"reference": "0/0", "no-call": "./.", "filtered": "1/1"}[sibling_state]
    input_rows = [
        (position, ".", OWN_REF, ALT, "1/1"),
        (position, ".", SIBLING_REF, ALT, sibling_gt),
    ]
    if reverse:
        input_rows.reverse()
    source = vcf(tmp_path / "input.vcf", input_rows)
    if sibling_state == "filtered":
        lines = source.read_text().splitlines()
        amended = []
        for line in lines:
            if line.startswith("#CHROM"):
                amended.append('##FILTER=<ID=q10,Description="Synthetic filtered sibling">')
            if not line.startswith("#"):
                columns = line.split("\t")
                if columns[1] == str(position) and columns[3] == SIBLING_REF:
                    columns[6] = "q10"
                    line = "\t".join(columns)
            amended.append(line)
        source.write_text("\n".join(amended) + "\n")

    annotated = tmp_path / "annotated.vcf"
    analyze(data, source, tmp_path / "report.json", "--vcf-out", annotated, build=build)
    own_records = [
        r for r in records(annotated) if r[1] == str(position) and r[3:5] == [OWN_REF, ALT]
    ]
    assert len(own_records) == 1
    assert own_records[0][2] == (own_name or ".")

    prefix = tmp_path / "export"
    result = invoke(
        ["export", "plink", source, "-o", prefix, "--data-dir", data, "--build", build]
    )
    assert result.exit_code == 0, (result.output[-2000:], repr(result.exception))
    exported = [
        row.split()
        for row in prefix.with_suffix(".bim").read_text().splitlines()
        if row.split()[0] == "1" and row.split()[3] == str(position)
    ]
    assert len(exported) == 1, exported
    expected_name = own_name or f"1:{position}:{OWN_REF}:{ALT}"
    assert exported[0][1] == expected_name, exported
    assert set(exported[0][4:6]) == {ALT, "0"}, exported
