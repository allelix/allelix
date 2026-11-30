"""analyze and extract attribute a withheld split site by one rule, with REF (2.8 design 2.3).

Review's design checkpoint: ``extract`` attributed a withheld site to an
rsID by locus alone, ``analyze`` by the identity placement with its REF.
Both now take the whole naming decision from ``attribution.site_names``:
the rsIDs the records write, then the rsIDs placed there with its REF.
For each case, analyze names the site under the high-value rsID exactly
when extract, sequential and indexed, gives that rsID the withheld site's
no-call with its note.
"""

import contextlib
import sqlite3

import pytest
from split_site_28_helpers import extract
from split_site_contract_helpers import POS, record, run, write_vcf
from synthetic_call_fixtures import stamp
from test_split_site_high_value_placement import HV
from test_split_site_high_value_placement import _data as _placement_data

from allelix.databases._versions import GNOMAD_SCHEMA_VERSION
from allelix.databases.schema import GNOMAD_SCHEMA

NOTE = "contradict each other"
CASES = {
    "placed_unnamed": dict(ref="G", shift=0, ids=(".", "."), named=True),
    "wrong_ref": dict(ref="T", shift=0, ids=(".", "."), named=False),
    "other_position": dict(ref="G", shift=1, ids=(".", "."), named=False),
    "written": dict(ref="G", shift=0, ids=(HV, HV), named=True),
    # A written high-value ID names the site whatever its placement says: the
    # written-ID rule, the same in both readers.
    "written_wrong_ref": dict(ref="T", shift=0, ids=(HV, HV), named=True),
    "written_other_position": dict(ref="G", shift=1, ids=(HV, HV), named=True),
}


def _data(path, *, ref, shift):
    """The placement data, with an empty, ready gnomAD cache.

    extract's indexed path runs only with gnomAD ready; its one row is on
    another chromosome under another rsID, so it cannot name the site and
    both readers decide on the same data.
    """
    data = _placement_data(path, ref=ref, shift=shift)
    with contextlib.closing(sqlite3.connect(data / "gnomad.sqlite")) as c, c:
        c.executescript(GNOMAD_SCHEMA)
        c.execute(
            "INSERT INTO gnomad_frequencies(chrom,pos,ref,alt,rsid,af)"
            " VALUES ('2',1000,'G','A','rs880271999',0.01)"
        )
        stamp(c, "gnomad", 1, f"sv:{GNOMAD_SCHEMA_VERSION}")
    config = data / "config.toml"
    config.write_text(config.read_text().replace("gnomad=false", "gnomad=true"))
    assert "gnomad=true" in config.read_text()
    return data


def _file(tmp_path, build, ids):
    rows = [record("A", "1/1", rsid=ids[0]), record("C", "0/1", rsid=ids[1])]
    return write_vcf(tmp_path / "in.vcf", build, rows)


@pytest.mark.parametrize("build,indexed", [("GRCh37", False), ("GRCh38", False), ("GRCh38", True)])
@pytest.mark.parametrize("case", sorted(CASES))
def test_analyze_and_extract_name_the_same_withheld_site(
    tmp_path, monkeypatch, build, indexed, case
):
    c = CASES[case]
    data = _data(tmp_path / "data", ref=c["ref"], shift=c["shift"])
    source = _file(tmp_path, build, c["ids"])
    report, _ = run(data, source, tmp_path / "out.json", build)
    named = HV in {r["rsid"] for r in report.get("high_value_unchecked", [])}
    assert named is c["named"], report.get("high_value_unchecked")
    cells, text = extract(data, source, build, [HV], monkeypatch, indexed=indexed)
    withheld = (
        cells[HV][3] == "-/-" and NOTE in text and cells[HV][2].replace(",", "") == str(POS[build])
    )
    assert withheld is named, (cells[HV], text)
