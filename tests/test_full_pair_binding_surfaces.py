"""HTML and terminal expose complete bound calls, not the discarded per-record halves."""

import json

import pytest
from click.testing import CliRunner
from split_site_28_helpers import data, source
from synthetic_call_fixtures import OTHER, RS
from test_html_site_identity import Rows
from test_html_variant_data_script import OPEN_TAG

from allelix.cli import main


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("shape", ["split", "merged"])
def test_full_bound_calls_are_visible_in_terminal_and_html(tmp_path, build, shape):
    root = data(tmp_path / "data", [(RS, "A"), (OTHER, "T")])
    path = source(tmp_path / "in.vcf", build, shape, (".", "."))
    args = [
        "analyze",
        str(path),
        "--data-dir",
        str(root),
        "--build",
        build,
        "--no-update",
        "--min-magnitude",
        "0",
        "--gwas-min-magnitude",
        "0",
        "--gwas-all",
    ]
    terminal = CliRunner(env={"COLUMNS": "500", "TERM": "dumb"}).invoke(main, args)
    assert terminal.exit_code == 0, (terminal.output, repr(terminal.exception))
    page = tmp_path / "out.html"
    rendered = CliRunner().invoke(main, [*args, "--output", str(page)])
    assert rendered.exit_code == 0, (rendered.output, repr(rendered.exception))
    text = page.read_text()
    start = text.index(OPEN_TAG) + len(OPEN_TAG)
    embedded = text[start : text.lower().index("</script", start)]
    assert "<" not in embedded
    entries = json.loads(embedded)
    html_rows = Rows()
    html_rows.feed(text)
    assert len(entries) == len(html_rows.rows) == 2, "One full-call row for each bound rsID"
    assert {e["genotype"] for e in entries} == {"AT"}
    assert {e["rsid"] for e in entries} == {RS, OTHER}
    assert all({a["source"] for a in e["annotations"]} == {"clinvar", "gwas"} for e in entries)
    for rid in (RS, OTHER):
        lines = [line for line in terminal.output.splitlines() if rid in line and "│" in line]
        assert lines and any("AT" in line for line in lines)
    for surface in (terminal.output, text):
        assert "not one exact pair" not in surface
        assert "split-site half call(s)" not in surface
        assert "alleles are assessed apart as half calls" not in surface
