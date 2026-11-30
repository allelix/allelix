"""export plink names each record of a split site as the analysis names its ALT.

Each input record is still its own .bim row, and a split site's joined or half
calls add no row of their own. A record's row takes the name the naming chain
gives its called ALT, read with every record at the position: a half call's
own name, never a written rsID the identity table places elsewhere. A merged
``1/2`` record whose two ALTs two rsIDs name is one row that cannot carry both,
and gets the generated ID, as 2.7.1 gave it.
"""

import pytest
from revision_contract_helpers import P37, P38, R1, caches, invoke, vcf

R3 = "rs880271203"
RX = "rs880271209"  # placed elsewhere only
POS = {"GRCh38": P38, "GRCh37": P37}


def _data(path):
    return caches(
        path,
        identity=[(R1, P38, "G", "A"), (R3, P38, "G", "T"), (RX, 555555, "C", "G")],
    )


def _bim(tmp_path, build, rows):
    source = vcf(tmp_path / "in.vcf", rows)
    prefix = tmp_path / "out"
    data = _data(tmp_path / "data")
    args = ["export", "plink", source, "-o", prefix, "--data-dir", data, "--build", build]
    result = invoke(args)
    assert result.exit_code == 0, result.output[-800:]
    pos = str(POS[build])
    return sorted(
        (f[1], "".join(sorted(f[4:6])))
        for f in (line.split("\t") for line in prefix.with_suffix(".bim").read_text().splitlines())
        if f[3] == pos
    )


def _row(rsid, alt):
    # the row's ID and its two alleles, in either order
    return (rsid, "".join(sorted(("G", alt))))


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_pair_gives_one_row_per_record_each_with_its_alts_name(tmp_path, build, reverse):
    rows = [(POS[build], ".", "G", "A", "1/0"), (POS[build], ".", "G", "T", "0/1")]
    if reverse:
        rows.reverse()
    assert _bim(tmp_path, build, rows) == sorted([_row(R1, "A"), _row(R3, "T")])


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_pair_records_written_rsid_placed_elsewhere_makes_its_record_the_conflict(
    tmp_path, build
):
    # T's record's single written RX is placed elsewhere: that record is the conflict (the
    # conflict belongs to its record at a split site), its row gets the generated ID, and A's
    # record keeps its own name
    rows = [(POS[build], ".", "G", "A", "1/0"), (POS[build], RX, "G", "T", "0/1")]
    generated = f"1:{POS[build]}:G:T"
    assert _bim(tmp_path, build, rows) == sorted([_row(R1, "A"), _row(generated, "T")])


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_half_calls_take_their_own_names_and_never_a_rejected_rsid(tmp_path, build):
    # two 0/1 records at one position: half calls; T's written RX is placed elsewhere, so
    # T's half call is the whole-call conflict and its row gets the generated ID
    rows = [(POS[build], ".", "G", "A", "0/1"), (POS[build], RX, "G", "T", "0/1")]
    generated = f"1:{POS[build]}:G:T"
    assert _bim(tmp_path, build, rows) == sorted([_row(R1, "A"), _row(generated, "T")])


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_a_merged_call_of_two_alts_two_rsids_name_gets_the_generated_id(tmp_path, build):
    rows = [(POS[build], ".", "G", "A,T", "1/2")]
    got = _bim(tmp_path, build, rows)
    assert [r[0] for r in got] == [f"1:{POS[build]}:G:A,T"], got
