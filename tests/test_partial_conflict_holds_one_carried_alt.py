"""A call's partial conflict is at most one (record, ALT) pair it carries, never all of them.

``_apply_names`` checks each of a site's bindings against the call's partial conflict pairs.
Those pairs are never the whole call (that is the whole-call conflict), and a diploid call
carries at most two, so at most one is ever partial. On every fast case of the naming sweep,
read for real, each call's answer keeps that shape, and the merged per-ALT cases give one.
"""

from test_naming_chain_sweep import FAST, run_case

from allelix.annotators import _resolution
from allelix.models import NO_CALL_MARKER


def test_a_partial_conflict_is_one_carried_alt_on_every_fast_case(tmp_path, monkeypatch):
    seen = []
    real = _resolution._whole_call_conflict

    def recording(v, recs, named, *rest):
        whole, partial = real(v, recs, named, *rest)
        carried = {a.upper() for a in (v.allele1, v.allele2) if a and a != NO_CALL_MARKER}
        calls = {(r.index, a.upper()) for r in recs for a in r.alts if a.upper() in carried}
        seen.append((v.position, whole, set(partial), calls))
        return whole, partial

    monkeypatch.setattr(_resolution, "_whole_call_conflict", recording)
    for k, case in enumerate(FAST):
        (tmp_path / f"c{k}").mkdir()
        run_case(tmp_path / f"c{k}", monkeypatch, case)
    partials = [s for s in seen if s[2]]
    for pos, whole, partial, calls in seen:
        if not partial:
            continue
        assert not whole, (pos, partial)
        assert len(partial) == 1, (pos, partial, calls)
        assert {(r, a.upper()) for r, a in partial} < calls, (pos, partial, calls)
    # not vacuous: the merged cases decided per ALT give a partial conflict
    assert partials, "no fast case gave a partial conflict"
