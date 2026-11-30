"""A passing haploid ``1`` is kept whole only where every other record is rejected.

Review's Q3 addendum covers the kept call. This control: beside another
passing call, a haploid ``1`` still contradicts it, so the site is withheld
and both records are counted in ``split_site_calls``.
"""

import pytest
from split_site_contract_helpers import (
    BUILDS,
    data_dir,
    record,
    run,
    write_vcf,
)


def _warnings(report):
    return [w for w in report["report_warnings"] if w["code"] == "split_site_calls"]


@pytest.mark.parametrize("build", BUILDS)
def test_a_passing_haploid_beside_a_passing_call_is_still_withheld(tmp_path, build):
    data = data_dir(tmp_path / "data")
    rows = [record("A", "1"), record("C", "0/1")]
    report, _ = run(
        data, write_vcf(tmp_path / "split.vcf", build, rows), tmp_path / "s.json", build
    )
    assert not report["annotations"]
    assert [w["count"] for w in _warnings(report)] == [2]
