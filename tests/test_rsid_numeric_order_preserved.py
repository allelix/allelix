"""Refusing unreadable identifier digits preserves the order of readable numbers."""

import pytest

from allelix.parsers.split_site import _rsid_number


@pytest.mark.parametrize(
    "names",
    [
        ("rs10", "rs0000000000000000005"),
        ("rs10000000000000000000", "rs9999999999999999999"),
        ("rs11", "rs2"),
    ],
)
def test_readable_names_keep_numeric_order(names):
    assert sorted(names, key=_rsid_number) == sorted(names, key=lambda n: (int(n[2:]), n))
