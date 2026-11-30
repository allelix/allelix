"""Each finding of a split indel site is written on its own ALT's record.

A ClinVar row names an indel ALT in its trimmed form (ADR-0047): the split
deletion ``GAC>GC`` is the row ``GA>G``. ``--vcf-out`` must still stamp
that finding on the record that carries ``GC``, not on the site's first
record. Both builds, both record orders, every indel family.
"""

import pytest
from indel_split_helpers import FAMILIES, OTHER, POS, RS, analyze, data, source


def _clinvar_by_alt(out, build):
    rows = [line.split("\t") for line in out.read_text().splitlines() if not line.startswith("#")]
    owned = {}
    for r in rows:
        if r[1] != str(POS[build]):
            continue
        info = dict(f.split("=", 1) for f in r[7].split(";") if "=" in f)
        entries = [e for e in info.get("ALLELIX_CLINVAR", "").split(",") if e]
        owned[r[4]] = sorted({e.split("|")[1] for e in entries})
    return owned


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("family", FAMILIES)
@pytest.mark.parametrize("reverse", [False, True])
def test_each_record_carries_its_own_alts_clinvar_finding(tmp_path, build, family, reverse):
    ref, alts = FAMILIES[family]
    root = data(tmp_path / "data", ref, alts)
    path = source(tmp_path / "in.vcf", build, ref, alts, reverse=reverse)
    out = tmp_path / "annotated.vcf"
    analyze(root, path, tmp_path / "report.json", build, extra=("--vcf-out", out))
    assert _clinvar_by_alt(out, build) == {alts[0]: [RS], alts[1]: [OTHER]}
