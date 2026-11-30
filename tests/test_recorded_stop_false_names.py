"""A change over the stop codon whose VEP 116 name would misstate the protein has no HGVSp.

VEP 116 reads a partial alternate codon (``X``) as a stop and clips no shared
residue after the change, and it names a stop loss an extension. Where that
name states something false about the protein, Allelix writes no HGVSp, as
docs/formats.md says; the terms, impact and HGVSc are VEP's:

- F1: PLEKHN1 ``c.1835_1836delinsT`` turns TGA into TT; the protein runs on
  into the 3' UTR. VEP 116: ``p.Ter612=``, the stop kept.
- F2: PER3 ``c.3628_3633delinsGC`` turns TGT TGA into GCG TGA: Cys1210Ala, the
  stop kept at 1211. VEP 116: ``p.Cys1210_Ter1211delinsTer``, the protein
  ending at 1210.
- F3: DHDDS ``c.999_1002del`` turns GCC TGA into GCA TGA: the protein is
  unchanged. VEP 116: ``p.Ala333_Ter334delinsTer``, Ala333 deleted, and
  ``inframe_deletion`` (MODERATE); Allelix's terms are ``synonymous_variant``
  and ``stop_retained_variant``, LOW, its one departure from VEP's terms (VEP's
  are kept beside the case).
- R1: TLNRD1 ``c.3_8del`` loses the start in frame (ATG GCT AGC to ATC GGC
  AGC). VEP 116: ``p.MetAlaSer1_?3``, a range form that is no valid name; the
  name is withheld, as for a start_lost frameshift's range form.

Each case is VEP's recorded answer on its public transcript model, with VEP's
own HGVSp kept beside the withheld one; the terms, impact and HGVSc are VEP's
except F3's terms.
"""

import pytest
from recorded_consequence_helpers import assert_recorded, cases
from test_stop_codon_indel_hgvs import Genome

from allelix.consequence.caller import call
from allelix.consequence.model import Exon, Transcript

CASES = cases("stop_false_names")


def _model(case):
    model = dict(case["model"])
    model["exons"] = tuple(Exon(**x) for x in model["exons"])
    model["flags"] = frozenset(model["flags"])
    model["selenocysteine"] = frozenset(model["selenocysteine"])
    return Transcript(**model), Genome(case["chrom"], case["windows"])


@pytest.mark.parametrize("case", CASES, ids=[c["label"] for c in CASES])
@pytest.mark.parametrize("output", ["caller", "json", "csq"])
def test_a_false_vep_stop_name_is_withheld_and_the_rest_is_veps(case, output):
    assert case["vep_hgvsp"]  # VEP 116 wrote a name, the one withheld
    assert_recorded(case, output)
    t, genome = _model(case)
    (entry,) = call(case["pos"], case["ref"], case["alt"], [t], genome)
    assert entry.impact == case["expected"]["impact"]


def test_the_recorded_set_holds_each_shape_on_both_builds():
    rules = {}
    for c in CASES:
        rules.setdefault(c["rule"], set()).add(c["build"])
    assert rules == {
        "F1": {"GRCh38", "GRCh37"},
        "F2": {"GRCh38", "GRCh37"},
        "F3": {"GRCh38"},
        "R1": {"GRCh38"},
    }
    assert all(c["expected"]["hgvsp"] == "" for c in CASES)


def _flat(path):
    from pathlib import Path

    return " ".join((Path(__file__).resolve().parents[1] / path).read_text().split())


def test_formats_md_lists_each_withheld_stop_shape_as_a_departure():
    text = _flat("docs/formats.md")
    for example in (
        "PLEKHN1 `c.1835_1836delinsT`",
        "PER3 `c.3628_3633delinsGC`",
        "DHDDS `c.999_1002del`",
    ):
        assert example in text, example
        line = text.split(example, 1)[0].rsplit("Departure from VEP 116:", 1)[-1]
        assert "no HGVSp" in line, (example, line[-300:])


def test_formats_md_withholds_an_in_frame_start_loss_range_form():
    text = _flat("docs/formats.md")
    assert "TLNRD1 `c.3_8del`" in text
    assert "p.MetAlaSer1_?3" in text


def test_formats_md_withholds_a_lost_stop_whether_the_protein_runs_on_or_off_the_end():
    text = _flat("docs/formats.md")
    line = text.split("CEACAM20 `c.1790_1791delinsT`", 1)[0].rsplit("Departure from VEP 116:", 1)[
        -1
    ]
    assert "whether the protein runs on to a new stop or off the end of the transcript" in line
