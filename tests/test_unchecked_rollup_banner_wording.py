"""The HTML coverage drawer's unchecked-sites section agrees in number with its
counts, groups named sites once per reason with compact tags, and stays neutral."""

from __future__ import annotations

from allelix.reports.html import _unchecked_coverage_section

SITE = "SYNTH (i4000001): called A/G at a vendor probe without an rsID."
COUNT = "1 site(s) at vendor probes without an rsID with a base call."


def test_one_counted_site_is_singular_and_none_is_named():
    section, distinct = _unchecked_coverage_section([SITE], [], [COUNT])
    assert distinct == 1
    assert "notice-warn" not in section
    assert "<summary>The 1 site not checked</summary>" in section
    assert COUNT in section
    assert 'class="site-tag"' not in section


def test_several_sites_none_named_are_all_counted():
    section, distinct = _unchecked_coverage_section(
        [SITE, SITE.replace("1)", "2)")], [], ["2 site(s) ..."]
    )
    assert distinct == 2
    assert "<summary>All 2 sites not checked</summary>" in section
    assert "2 site(s) ..." in section
    assert 'class="site-tag"' not in section


def test_one_named_and_the_rest_counted():
    sites = [SITE, SITE.replace("1)", "2)"), SITE.replace("1)", "3)")]
    section, distinct = _unchecked_coverage_section(sites, [sites[0]], ["2 site(s) ..."])
    assert distinct == 3
    assert "SYNTH (i4000001)" in section
    assert "2 site(s) ..." in section
    assert "<summary>All 3 sites not checked</summary>" in section


def test_several_named_group_once_per_reason_with_compact_tags():
    sites = [SITE.replace("1)", f"{i})") for i in range(1, 5)]
    section, distinct = _unchecked_coverage_section(sites, sites[:2], ["2 site(s) ..."])
    assert distinct == 4
    assert "<strong>2 site(s):</strong>" in section
    assert section.count('class="coverage-reason"') == 1
    assert ">SYNTH (i4000001)</span>" in section
    assert ">SYNTH (i4000002)</span>" in section
    assert "<summary>All 4 sites not checked</summary>" in section
