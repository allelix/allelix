"""A half call that is the whole-call conflict leaves its sibling's binding alone.

Two ``0/1`` records at one position are half calls of one site, and the site's
ALT bindings are shared. T's record writes RX, which the identity table places
elsewhere, so T's half call is the conflict; A's record has no ID and its ALT
is named R1 by its placement. Naming T's half call must not clear A's binding:
after the whole site is resolved, A's binding is still R1, and T's keeps RX,
marked rejected.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, caches, vcf

from allelix.cli import _helpers
from allelix.parsers.vcf import VcfParser

R3 = "rs880271203"
RX = "rs880271209"
POS = {"GRCh38": P38, "GRCh37": P37}


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("reverse", [False, True])
def test_the_conflicted_half_call_keeps_its_siblings_name(tmp_path, build, reverse):
    data = caches(
        tmp_path / "data",
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, 555555, "C", "G")],
    )
    rows = [(POS[build], ".", "G", "A", "0/1"), (POS[build], RX, "G", "T", "0/1")]
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    parser = VcfParser()
    parser.combine_split_sites = True
    with _helpers._resolved_variants(
        parser, source, data_dir=data, build_override=build
    ) as resolved:
        calls = [v for v in resolved.variants if v.position == POS[build]]
    assert len(calls) == 2, calls
    (site,) = {id(v.split_site): v.split_site for v in calls}.values()
    bindings = {b.alt.upper(): (b.rsid, b.rejected) for b in site.alleles}
    assert bindings == {"A": (R1, False), "T": (RX, True)}, bindings
