"""CSQ Existing_variation names an ALT by its one name, whatever the record's genotype.

A record of one real ALT written as one rsID whose ALT ClinVar holds under
another (``rs334`` written on ``T>C``, ClinVar's ``T>C`` row ``rs880000020``)
shows its written rsID, for a called, ``0/0`` or ``./.`` record alike; only its
ClinVar finding takes the row's label. A merged record's ALT is named by
ClinVar's own rsID for it.
"""

import pytest
from test_csq_writer_contract import RS_A, RS_C, _data, _entries, _line, _run


@pytest.mark.parametrize("gt", ["0/1", "0/0", "./."])
@pytest.mark.parametrize("alt", ["C", "A,C"])
def test_csq_names_the_alt_by_its_one_name_whatever_the_genotype(tmp_path, monkeypatch, alt, gt):
    data = _data(tmp_path, monkeypatch, "GRCh38")
    gt = gt if alt == "C" else gt.replace("1", "2")
    text, rows, _, _ = _run(tmp_path / "run", data, "GRCh38", [_line(alt=alt, gt=gt, rsid=RS_A)])
    names = {e["Allele"]: e["Existing_variation"] for e in _entries(text, rows[0])}
    assert names["C"] == (RS_A if alt == "C" else RS_C), names
    if "A" in names:
        assert names["A"] == RS_A, names
