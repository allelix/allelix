# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Tests for CPIC API → per-allele function lookup.

ADR-0020: CPIC's structured per-allele clinicalfunctionalstatus is the
canonical source for the ClinPGx non-finding filter. These tests
exercise the loader without touching the real CPIC API — `urllib`'s
urlopen is monkey-patched to return canned JSON.
"""

from __future__ import annotations

import contextlib
import io
import json
from contextlib import contextmanager

import pytest

from allelix.databases import cpic_loader
from allelix.databases.cpic_loader import (
    FUNCTION_CLASS_DECREASED,
    FUNCTION_CLASS_INCREASED,
    FUNCTION_CLASS_NO_FUNCTION,
    FUNCTION_CLASS_NORMAL,
    FUNCTION_CLASS_UNCERTAIN,
    _classify_cpic_status,
    fetch_cpic_allele_functions,
    fetch_cpic_remote_signal,
)


class _Response(io.BytesIO):
    """A response body with headers, as urlopen returns.

    A list body carries the exact total CPIC's API gives for a whole table
    (status 200, ``Content-Range: 0-<n-1>/<n>``, or ``*/0`` when empty).
    """

    def __init__(self, body: bytes) -> None:
        super().__init__(body)
        self.headers: dict[str, str] = {}
        with contextlib.suppress(ValueError):
            rows = json.loads(body)
            if isinstance(rows, list):
                self.headers["Content-Range"] = f"0-{len(rows) - 1}/{len(rows)}" if rows else "*/0"


def _stub_responses(
    seq_locs: list[dict],
    loc_values: list[dict],
    alleles: list[dict],
    allele_defs: list[dict] | None = None,
):
    """Build a urlopen replacement that returns canned JSON per CPIC endpoint."""
    if allele_defs is None:
        seen_ids: list[int] = []
        for row in alleles:
            did = row.get("definitionid")
            if isinstance(did, int) and did not in seen_ids:
                seen_ids.append(did)
        allele_defs = [
            {
                "id": did,
                "genesymbol": "TEST",
                "name": f"*{did}",
                "matchesreferencesequence": False,
                "structuralvariation": False,
            }
            for did in seen_ids
        ]
        alleles = [
            {
                "id": idx,
                "genesymbol": "TEST",
                "name": f"*{row.get('definitionid')}",
                **row,
            }
            for idx, row in enumerate(alleles, 1)
        ]

    payloads = {
        "sequence_location": seq_locs,
        "allele_location_value": loc_values,
        "allele_definition": allele_defs,
        "allele": alleles,
    }

    @contextmanager
    def fake_urlopen(request, timeout=None):
        url = request.full_url if hasattr(request, "full_url") else str(request)
        for key, payload in payloads.items():
            if f"/{key}?" in url or url.endswith(f"/{key}"):
                yield _Response(json.dumps(payload).encode("utf-8"))
                return
        raise AssertionError(f"unexpected URL: {url}")

    return fake_urlopen


class TestClassifyCpicStatus:
    """Mutation-gap pin. Unknown statuses must NEVER coerce to Normal."""

    def test_known_statuses_map(self):
        assert _classify_cpic_status("Normal function") == FUNCTION_CLASS_NORMAL
        assert _classify_cpic_status("Decreased function") == FUNCTION_CLASS_DECREASED
        assert _classify_cpic_status("No function") == FUNCTION_CLASS_NO_FUNCTION
        assert _classify_cpic_status("Increased function") == FUNCTION_CLASS_INCREASED
        assert _classify_cpic_status("Possibly Increased function") == FUNCTION_CLASS_INCREASED
        assert _classify_cpic_status("Uncertain function") == FUNCTION_CLASS_UNCERTAIN

    def test_status_lookup_is_case_insensitive(self):
        assert _classify_cpic_status("normal function") == FUNCTION_CLASS_NORMAL
        assert _classify_cpic_status("NO FUNCTION") == FUNCTION_CLASS_NO_FUNCTION

    def test_unknown_status_returns_none(self):
        """Critical contract: unknown statuses MUST NOT map to Normal. The
        failure mode v0.5-v0.8 kept producing was silent suppression via
        unknown-treated-as-default. Pin it here.
        """
        assert _classify_cpic_status("Malignant Hyperthermia associated") is None
        assert _classify_cpic_status("Some Future Status") is None
        assert _classify_cpic_status("typo function") is None

    def test_empty_status_returns_none(self):
        assert _classify_cpic_status(None) is None
        assert _classify_cpic_status("") is None
        assert _classify_cpic_status("   ") is None


class TestFetchCpicAlleleFunctions:
    """ADR-0020 end-to-end with mocked urlopen."""

    def test_three_way_join(self, monkeypatch):
        seq_locs = [
            {"id": 1, "dbsnpid": "rs116855232"},
            {"id": 2, "dbsnpid": "rs1800559"},
        ]
        loc_values = [
            {"alleledefinitionid": 100, "locationid": 1, "variantallele": "C"},
            {"alleledefinitionid": 101, "locationid": 1, "variantallele": "T"},
            {"alleledefinitionid": 200, "locationid": 2, "variantallele": "C"},
        ]
        alleles = [
            {"definitionid": 100, "clinicalfunctionalstatus": "Normal function"},
            {"definitionid": 101, "clinicalfunctionalstatus": "No function"},
            {"definitionid": 200, "clinicalfunctionalstatus": "Normal function"},
        ]
        monkeypatch.setattr(
            cpic_loader.manager, "open_url", _stub_responses(seq_locs, loc_values, alleles)
        )

        result = fetch_cpic_allele_functions()
        assert result == {
            ("rs116855232", "C"): FUNCTION_CLASS_NORMAL,
            ("rs116855232", "T"): FUNCTION_CLASS_NO_FUNCTION,
            ("rs1800559", "C"): FUNCTION_CLASS_NORMAL,
        }

    def test_multi_base_alleles_skipped(self, monkeypatch):
        """Mutation-gap pin. CPIC's tables also contain haplotype
        components like 'CT' or 'CGTACG' that aren't valid SNV genotype
        bases. The loader must skip them — otherwise the lookup would
        contain garbage keys that mis-classify real user genotypes.
        """
        seq_locs = [{"id": 1, "dbsnpid": "rs1"}]
        loc_values = [
            {"alleledefinitionid": 100, "locationid": 1, "variantallele": "C"},
            {"alleledefinitionid": 101, "locationid": 1, "variantallele": "CT"},
            {"alleledefinitionid": 102, "locationid": 1, "variantallele": ""},
            {"alleledefinitionid": 103, "locationid": 1, "variantallele": "ACGT"},
            {"alleledefinitionid": 104, "locationid": 1, "variantallele": "N"},
        ]
        alleles = [
            {"definitionid": d, "clinicalfunctionalstatus": "Normal function"}
            for d in (100, 101, 102, 103, 104)
        ]
        monkeypatch.setattr(
            cpic_loader.manager, "open_url", _stub_responses(seq_locs, loc_values, alleles)
        )

        result = fetch_cpic_allele_functions()
        assert result == {("rs1", "C"): FUNCTION_CLASS_NORMAL}

    def test_unknown_status_alleles_skipped(self, monkeypatch):
        """An allele whose clinicalfunctionalstatus is not in the enum
        (e.g., gene-specific labels like 'Malignant Hyperthermia
        associated') doesn't get a function_class — so it doesn't end up
        in the lookup either. Downstream filter then emits the row.
        """
        seq_locs = [{"id": 1, "dbsnpid": "rs1800559"}]
        loc_values = [
            {"alleledefinitionid": 100, "locationid": 1, "variantallele": "C"},
            {"alleledefinitionid": 101, "locationid": 1, "variantallele": "T"},
        ]
        alleles = [
            {"definitionid": 100, "clinicalfunctionalstatus": "Normal function"},
            {"definitionid": 101, "clinicalfunctionalstatus": "Malignant Hyperthermia associated"},
        ]
        monkeypatch.setattr(
            cpic_loader.manager, "open_url", _stub_responses(seq_locs, loc_values, alleles)
        )

        result = fetch_cpic_allele_functions()
        # C is Normal; T is not in the lookup (unknown status). User CC →
        # both Normal → non-finding. User CT or TT → T missing → finding.
        assert result == {("rs1800559", "C"): FUNCTION_CLASS_NORMAL}

    def test_dbsnp_null_locations_filtered(self, monkeypatch):
        """sequence_location rows with null dbsnpid don't carry an rsid;
        the resulting allele entries would have no key. Skip them.
        """
        seq_locs = [
            {"id": 1, "dbsnpid": None},
            {"id": 2, "dbsnpid": "rs1"},
        ]
        loc_values = [
            {"alleledefinitionid": 100, "locationid": 1, "variantallele": "C"},
            {"alleledefinitionid": 101, "locationid": 2, "variantallele": "G"},
        ]
        alleles = [
            {"definitionid": 100, "clinicalfunctionalstatus": "Normal function"},
            {"definitionid": 101, "clinicalfunctionalstatus": "Normal function"},
        ]
        monkeypatch.setattr(
            cpic_loader.manager, "open_url", _stub_responses(seq_locs, loc_values, alleles)
        )

        result = fetch_cpic_allele_functions()
        assert result == {("rs1", "G"): FUNCTION_CLASS_NORMAL}

    def test_conflict_prefers_non_normal(self, monkeypatch):
        """When CPIC's data has a Normal-vs-non-Normal conflict for
        the same (rsid, base), prefer the non-Normal classification. The
        filter only suppresses when EVERY base is Normal — biasing
        conflicts toward non-Normal ensures we never silently suppress a
        real variant just because one CPIC row happened to flag it Normal.
        """
        seq_locs = [{"id": 1, "dbsnpid": "rs_conflict"}]
        loc_values = [
            {"alleledefinitionid": 100, "locationid": 1, "variantallele": "G"},
            {"alleledefinitionid": 101, "locationid": 1, "variantallele": "G"},
        ]
        alleles = [
            {"definitionid": 100, "clinicalfunctionalstatus": "Normal function"},
            {"definitionid": 101, "clinicalfunctionalstatus": "Decreased function"},
        ]
        monkeypatch.setattr(
            cpic_loader.manager, "open_url", _stub_responses(seq_locs, loc_values, alleles)
        )

        result = fetch_cpic_allele_functions()
        assert result == {("rs_conflict", "G"): FUNCTION_CLASS_DECREASED}

    @pytest.mark.parametrize(
        ("status_a", "status_b", "expected"),
        [
            ("No function", "Decreased function", FUNCTION_CLASS_NO_FUNCTION),
            ("Decreased function", "Increased function", FUNCTION_CLASS_DECREASED),
            ("Increased function", "Uncertain function", FUNCTION_CLASS_INCREASED),
            ("Uncertain function", "Normal function", FUNCTION_CLASS_UNCERTAIN),
            ("No function", "Uncertain function", FUNCTION_CLASS_NO_FUNCTION),
            ("No function", "Increased function", FUNCTION_CLASS_NO_FUNCTION),
            ("Decreased function", "Uncertain function", FUNCTION_CLASS_DECREASED),
            ("Increased function", "Normal function", FUNCTION_CLASS_INCREASED),
        ],
    )
    def test_conflict_non_normal_precedence_is_deterministic_across_row_orders(
        self, monkeypatch, status_a, status_b, expected
    ):
        """Conflicting CPIC function classes resolve deterministically in either API row order."""
        seq_locs = [{"id": 1, "dbsnpid": "rs16947"}]
        for order in ((status_a, status_b), (status_b, status_a)):
            # Across distinct allele definitions sharing (rsid, base).
            loc_values = [
                {"alleledefinitionid": 100, "locationid": 1, "variantallele": "A"},
                {"alleledefinitionid": 101, "locationid": 1, "variantallele": "A"},
            ]
            alleles = [
                {"definitionid": 100, "clinicalfunctionalstatus": order[0]},
                {"definitionid": 101, "clinicalfunctionalstatus": order[1]},
            ]
            monkeypatch.setattr(
                cpic_loader.manager, "open_url", _stub_responses(seq_locs, loc_values, alleles)
            )
            assert fetch_cpic_allele_functions() == {("rs16947", "A"): expected}

            # Within duplicate allele rows for the same definitionid.
            loc_values_same = [{"alleledefinitionid": 100, "locationid": 1, "variantallele": "A"}]
            alleles_same = [
                {"definitionid": 100, "clinicalfunctionalstatus": order[0]},
                {"definitionid": 100, "clinicalfunctionalstatus": order[1]},
            ]
            monkeypatch.setattr(
                cpic_loader.manager,
                "open_url",
                _stub_responses(seq_locs, loc_values_same, alleles_same),
            )
            assert fetch_cpic_allele_functions() == {("rs16947", "A"): expected}

    def test_network_error_propagates_after_retries(self, monkeypatch):
        """Persistent network failure must raise after exhausting
        retries — never silently return an empty lookup (which would
        treat every row as a finding and flood the user with noise).
        """
        import urllib.error

        attempts = []

        @contextmanager
        def boom(*args, **kwargs):
            attempts.append(1)
            raise urllib.error.URLError("simulated transport failure")
            yield  # pragma: no cover - generator contract

        monkeypatch.setattr(cpic_loader.manager, "open_url", boom)
        # Speed up the test — no real sleeping.
        monkeypatch.setattr(cpic_loader.time, "sleep", lambda _s: None)

        with pytest.raises(urllib.error.URLError, match="simulated"):
            fetch_cpic_allele_functions()
        assert len(attempts) == cpic_loader.CPIC_RETRY_ATTEMPTS


class TestFetchCpicRemoteSignal:
    """Lightweight CPIC freshness probe via change_log table."""

    def test_returns_lastchange_date(self, monkeypatch):
        @contextmanager
        def fake(request, timeout=None):
            yield io.BytesIO(b'[{"date": "2026-05-11"}]')

        monkeypatch.setattr(cpic_loader.manager, "open_url", fake)
        assert fetch_cpic_remote_signal() == "lastchange:2026-05-11"

    def test_network_failure_returns_none(self, monkeypatch):
        import urllib.error

        @contextmanager
        def boom(*args, **kwargs):
            raise urllib.error.URLError("simulated")
            yield  # pragma: no cover

        monkeypatch.setattr(cpic_loader.manager, "open_url", boom)
        assert fetch_cpic_remote_signal() is None

    def test_timeout_returns_none(self, monkeypatch):
        @contextmanager
        def slow(*args, **kwargs):
            raise TimeoutError("timed out")
            yield  # pragma: no cover

        monkeypatch.setattr(cpic_loader.manager, "open_url", slow)
        assert fetch_cpic_remote_signal() is None

    def test_malformed_json_returns_none(self, monkeypatch):
        @contextmanager
        def garbage(request, timeout=None):
            yield io.BytesIO(b"not json {")

        monkeypatch.setattr(cpic_loader.manager, "open_url", garbage)
        assert fetch_cpic_remote_signal() is None

    def test_empty_result_returns_none(self, monkeypatch):
        @contextmanager
        def empty(request, timeout=None):
            yield io.BytesIO(b"[]")

        monkeypatch.setattr(cpic_loader.manager, "open_url", empty)
        assert fetch_cpic_remote_signal() is None

    def test_missing_date_field_returns_none(self, monkeypatch):
        @contextmanager
        def no_date(request, timeout=None):
            yield io.BytesIO(b'[{"version": 1}]')

        monkeypatch.setattr(cpic_loader.manager, "open_url", no_date)
        assert fetch_cpic_remote_signal() is None


class TestHttpRetryBehavior:
    """Transient failures recover via retry; persistent ones surface."""

    def test_retries_then_succeeds(self, monkeypatch):
        import urllib.error

        attempts = {"n": 0}

        @contextmanager
        def flaky(request, timeout=None):
            attempts["n"] += 1
            if attempts["n"] < 3:
                raise urllib.error.URLError(f"transient error #{attempts['n']}")
            yield _Response(b'[{"id": 1, "dbsnpid": "rs1"}]')

        monkeypatch.setattr(cpic_loader.manager, "open_url", flaky)
        monkeypatch.setattr(cpic_loader.time, "sleep", lambda _s: None)

        result = cpic_loader._http_get_json("https://example/test")
        assert result == [{"id": 1, "dbsnpid": "rs1"}]
        assert attempts["n"] == 3

    def test_timeout_retried(self, monkeypatch):
        attempts = {"n": 0}

        @contextmanager
        def slow(request, timeout=None):
            attempts["n"] += 1
            if attempts["n"] == 1:
                raise TimeoutError("first call timed out")
            yield _Response(b"[]")

        monkeypatch.setattr(cpic_loader.manager, "open_url", slow)
        monkeypatch.setattr(cpic_loader.time, "sleep", lambda _s: None)

        result = cpic_loader._http_get_json("https://example/test")
        assert result == []
        assert attempts["n"] == 2

    def test_malformed_json_retried(self, monkeypatch):
        attempts = {"n": 0}

        @contextmanager
        def garbage_then_good(request, timeout=None):
            attempts["n"] += 1
            if attempts["n"] == 1:
                yield _Response(b"not json {")
            else:
                yield _Response(b'[{"ok": true}]')

        monkeypatch.setattr(cpic_loader.manager, "open_url", garbage_then_good)
        monkeypatch.setattr(cpic_loader.time, "sleep", lambda _s: None)

        result = cpic_loader._http_get_json("https://example/test")
        assert result == [{"ok": True}]
        assert attempts["n"] == 2
