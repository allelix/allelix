"""Public reference models and recorded consequence answers, without network access."""

import json
from pathlib import Path

from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.model import Exon, Transcript
from allelix.consequence.report import entry_dict


def cases(family):
    path = Path(__file__).parent / "fixtures" / f"{family}_vep116.json"
    data = json.loads(path.read_text())
    return [{**case, **data["models"][case["transcript"]]} for case in data["cases"]]


def assert_recorded(case, output, reflected=False):
    case = dict(case)
    model = dict(case["model"])
    if reflected:
        # Reflect the complete synthetic reference/model, preserving its RNA.
        mirror = 2 * (max(end for _, end, _ in case["windows"]) + 1000)

        def reverse_complement(text):
            return text.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

        model["strand"] *= -1
        model["exons"] = [
            {**e, "start": mirror - e["end"], "end": mirror - e["start"]} for e in model["exons"]
        ]
        if model["cds_start"] is not None:
            model["cds_start"], model["cds_end"] = (
                mirror - model["cds_end"],
                mirror - model["cds_start"],
            )
        case["windows"] = [
            (mirror - hi, mirror - lo, reverse_complement(seq)) for lo, hi, seq in case["windows"]
        ]
        case["pos"] = mirror - (case["pos"] + len(case["ref"]) - 1)
        case["ref"] = reverse_complement(case["ref"])
        case["alt"] = reverse_complement(case["alt"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    tx = Transcript(**model)
    reference = Genome(case["chrom"], case["windows"])
    if (
        reflected
        and len(case["ref"]) != len(case["alt"])
        and min(len(case["ref"]), len(case["alt"])) == 1
        and case["ref"][-1] == case["alt"][-1]
    ):
        # Reflection moves a pure indel's VCF padding to the right. Restore
        # left padding so VEP's first-base removal reads the same change.
        case["pos"] -= 1
        anchor = reference.sequence(case["chrom"], case["pos"], case["pos"])
        case["ref"] = anchor + case["ref"][:-1]
        case["alt"] = anchor + case["alt"][:-1]
        assert case["ref"][0] == case["alt"][0]
    assert (
        reference.sequence(case["chrom"], case["pos"], case["pos"] + len(case["ref"]) - 1)
        == case["ref"]
    )
    (entry,) = call(case["pos"], case["ref"], case["alt"], [tx], reference)
    expected = case["expected"]
    assert set(entry.terms) == set(expected["consequence_terms"])
    assert entry.hgvsc == expected["hgvsc"]
    if output == "caller":
        hgvsp = entry.hgvsp.replace("%3D", "=")
    elif output == "json":
        key = case["chrom"], case["pos"], case["ref"], case["alt"]
        result = entry_dict(entry, key)
        assert result["hgvsc"] == (expected["hgvsc"] or None)
        assert result["hgvsp"] == (expected["hgvsp"] or None)
        hgvsp = result["hgvsp"] or ""
    else:
        result = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        assert result["HGVSc"] == expected["hgvsc"]
        assert result["HGVSp"] == expected["hgvsp"].replace("=", "%3D")
        hgvsp = result["HGVSp"].replace("%3D", "=")
    assert hgvsp == expected["hgvsp"]
    return entry
