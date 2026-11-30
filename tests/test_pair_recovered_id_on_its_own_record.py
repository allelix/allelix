"""A joined pair's recovered rsID is written only into the record whose ALT it names.

A bcftools pair (``1/0`` + ``0/1``, both IDs ``.``) where the identity table places one rsID on
one ALT only: that record takes the rsID, with ``ALLELIX_ORIGINAL_ID=.`` and
``ALLELIX_SOURCE_ID=.``; the other record's ALT has no name (the rsID is placed on another ALT of
the site, so it is rejected for it) and keeps ``.``, with neither field. Read back twice, the
records, the names and the findings stay as they are.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, R2, analyze, caches, records, vcf

POS = {"GRCh38": P38, "GRCh37": P37}


def _info(row):
    return dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)


def _findings(report):
    return sorted(
        (a["source"], a["alt"], a["rsid"], a["genotype_match"])
        for a in report["annotations"]
        if a["source"] in ("clinvar", "gwas")
    )


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("named", [("T", R2), ("A", R1)])
@pytest.mark.parametrize("reverse", [False, True])
def test_only_the_named_alts_record_takes_the_recovered_rsid_on_every_pass(
    tmp_path, build, named, reverse
):
    alt, rsid = named
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A"), ("", "G", "T")],
        identity=[(rsid, P38, "G", alt)],
        gwas=[(rsid, alt)],
    )
    pos = POS[build]
    rows = [(pos, ".", "G", "A", "1/0"), (pos, ".", "G", "T", "0/1")]
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    first = None
    for n in range(3):
        out = tmp_path / f"pass{n}.vcf"
        report = analyze(data, source, tmp_path / f"pass{n}.json", "--vcf-out", out, build=build)
        site = {r[4]: r for r in records(out) if r[1] == str(pos)}
        assert set(site) == {"A", "T"}
        mine, other = site[alt], site["T" if alt == "A" else "A"]
        assert mine[2] == rsid, (n, mine)
        assert other[2] == ".", (n, other, "the rsID names the other ALT")
        assert "ALLELIX_ORIGINAL_ID" not in _info(other)
        assert "ALLELIX_SOURCE_ID" not in _info(other)
        assert _info(mine).get("ALLELIX_SOURCE_ID") == "."
        # ALLELIX_ORIGINAL_ID is written on the pass that rewrites the ID column only
        assert _info(mine).get("ALLELIX_ORIGINAL_ID") == ("." if n == 0 else None)
        got = _findings(report)
        assert ("clinvar", alt, rsid, "AT") in got and ("gwas", alt, rsid, "AT") in got
        if first is None:
            first = got
        assert got == first, n
        source = out


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_record_whose_id_is_not_rewritten_gets_no_original_id_on_any_pass(
    tmp_path, build, reverse
):
    # A's record writes R1, which the identity table places on A; T's is "." and R2 is placed on
    # T: T's record takes R2, A's keeps R1 unchanged and gets neither provenance field
    data = caches(
        tmp_path / "data",
        clinvar=[("", "G", "A"), ("", "G", "T")],
        identity=[(R1, P38, "G", "A"), (R2, P38, "G", "T")],
        gwas=[(R1, "A"), (R2, "T")],
    )
    pos = POS[build]
    rows = [(pos, R1, "G", "A", "1/0"), (pos, ".", "G", "T", "0/1")]
    if reverse:
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    for n in range(3):
        out = tmp_path / f"pass{n}.vcf"
        analyze(data, source, tmp_path / f"pass{n}.json", "--vcf-out", out, build=build)
        site = {r[4]: r for r in records(out) if r[1] == str(pos)}
        assert (site["A"][2], site["T"][2]) == (R1, R2), n
        assert "ALLELIX_ORIGINAL_ID" not in _info(site["A"]), (n, site["A"])
        assert "ALLELIX_SOURCE_ID" not in _info(site["A"]), (n, site["A"])
        assert _info(site["T"]).get("ALLELIX_ORIGINAL_ID") == ("." if n == 0 else None)
        assert _info(site["T"]).get("ALLELIX_SOURCE_ID") == "."
        source = out
