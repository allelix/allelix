"""Stop-codon indels retain the recorded VEP protein notation on both output paths."""

import json
from pathlib import Path

import pytest

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.model import Exon, Transcript
from allelix.consequence.report import entry_dict

CASES = json.loads((Path(__file__).parent / "fixtures/stop_codon_vep116.json").read_text())


class Genome:
    def __init__(self, chrom, windows):
        self.chrom, self.windows = chrom, windows

    def covers(self, chrom, position):
        return chrom == self.chrom and any(
            start <= position <= end for start, end, _ in self.windows
        )

    def sequence(self, chrom, start, end):
        assert chrom == self.chrom
        return "".join(
            next((seq[p - lo] for lo, hi, seq in self.windows if lo <= p <= hi), "N")
            for p in range(start, end + 1)
        )


@pytest.mark.parametrize(
    "case", CASES, ids=["forward-stop-deletion", "reverse-stop-deletion", "stop-retained"]
)
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_stop_indel_matches_recorded_vep(case, output):
    model = dict(case["model"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    transcript = Transcript(**model)
    reference = Genome(case["chrom"], case["windows"])
    assert (
        reference.sequence(case["chrom"], case["pos"], case["pos"] + len(case["ref"]) - 1)
        == case["ref"]
    )
    (entry,) = call(case["pos"], case["ref"], case["alt"], [transcript], reference)
    expected = case["expected"]
    assert set(entry.terms) == set(expected["consequence_terms"])
    assert entry.hgvsc == expected["hgvsc"]
    escaped = expected["hgvsp"].replace("=", "%3D")
    if output == "caller":
        assert entry.hgvsp == escaped
    elif output == "json":
        key = (case["chrom"], case["pos"], case["ref"], case["alt"])
        assert entry_dict(entry, key)["hgvsp"] == expected["hgvsp"]
    else:
        values = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        assert values["HGVSp"] == escaped
        assert values["HGVSc"] == expected["hgvsc"]
