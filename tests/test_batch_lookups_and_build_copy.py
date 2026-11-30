"""A batch reads each source key once, with the source's own answers; the build is set on a copy.

``BatchLookups`` memoizes four lookups per key (a locus, a position, an rsID,
a variant key). Its answer for a set is the source's answer for that set,
whatever the batch asked before: resolution and the naming chain ask
different sets in one batch. ``with_effective_build`` yields copies equal to
``replace(variant, build=...)`` and leaves the parser's own calls as read.
"""

from dataclasses import fields, replace

import pytest
from revision_contract_helpers import P38, R1, R2, caches, vcf

from allelix.annotators._resolution import BatchLookups
from allelix.annotators.clinvar import ClinVarAnnotator
from allelix.annotators.gnomad import GnomadAnnotator
from allelix.annotators.rsid_identity import RsidIdentityAnnotator
from allelix.parsers.vcf import VcfParser
from allelix.reports._pipeline import with_effective_build
from allelix.utils.build_detect import NO_SEEDS, BuildDecision

R3, R4 = "rs880271203", "rs880271204"


class _Counting:
    """A source double that answers each item alone and records what it was asked."""

    def __init__(self):
        self.asked = []

    def is_ready(self):
        self.asked.append("ready")
        return True

    def build_ready(self, build):
        self.asked.append(("build_ready", build))
        return True

    def alleles_at_loci(self, build, loci):
        self.asked.append(("loci", build, frozenset(loci)))
        return {x: [("G", "A", f"rs{x[1]}")] for x in loci if x[1] % 2 == 0}

    def placements(self, rsids):
        self.asked.append(("placements", frozenset(rsids)))
        return {r: [("1", 1, "G", "A", 2, "G", "A")] for r in rsids if r != "rs0"}

    def bulk_resolve_rsids_from_positions(self, positions):
        self.asked.append(("positions", frozenset(positions)))
        return {p: [("G", "T", "rs9")] for p in positions if p[1] > 10}

    def alleles_at(self, keys, build):
        self.asked.append(("alleles_at", frozenset(keys), build))
        return {k: (("rs5",), ("pathogenic",)) for k in keys if k[3] == "A"}


def test_each_key_is_asked_once_and_every_answer_is_the_sources_own():
    source = _Counting()
    memo = BatchLookups(source)
    first = {("1", 2), ("1", 3)}
    second = {("1", 3), ("1", 4), ("1", 6)}
    assert memo.alleles_at_loci("GRCh38", first) == source.alleles_at_loci("GRCh38", first)
    assert memo.alleles_at_loci("GRCh38", second) == source.alleles_at_loci("GRCh38", second)
    asked = [a for a in source.asked if a[0] == "loci"]
    # the memo asked the source for (1,3) once, then only (1,4) and (1,6); a locus with no
    # row stays absent
    assert ("loci", "GRCh38", frozenset({("1", 4), ("1", 6)})) in asked
    assert memo.alleles_at_loci("GRCh37", first) == source.alleles_at_loci("GRCh37", first)
    assert memo.placements({"rs1", "rs0"}) == {"rs1": [("1", 1, "G", "A", 2, "G", "A")]}
    assert memo.bulk_resolve_rsids_from_positions({("1", 5), ("1", 50)}) == {
        ("1", 50): [("G", "T", "rs9")]
    }
    keys = {("1", 5, "G", "A"), ("1", 5, "G", "T")}
    assert memo.alleles_at(keys, "GRCh38") == source.alleles_at(keys, "GRCh38")
    for _ in range(3):
        assert memo.is_ready() and memo.build_ready("GRCh38")
    assert source.asked.count("ready") == 1
    assert BatchLookups.of(memo) is memo and BatchLookups.of(None) is None


@pytest.fixture
def sources(tmp_path):
    data = caches(
        tmp_path / "data",
        clinvar=[(R1, "G", "A"), (R2, P38 + 20, "C", "T"), ("", "G", "T")],
        # GA>GT ten bases on stands at P38 + 11 once trimmed (a padded identity row)
        identity=[(R1, P38, "G", "A"), (R3, P38 + 10, "GA", "GT"), (R4, P38 + 30, "C", "G")],
        gnomad=[(R2, "G", "T"), (R4, "G", "C")],
    )
    with (
        ClinVarAnnotator(data, builds=("GRCh38",)) as clinvar,
        GnomadAnnotator(data) as gnomad,
        RsidIdentityAnnotator(data) as identity,
    ):
        yield clinvar, gnomad, identity


def test_the_batch_answers_what_the_source_answers_where_two_readers_ask_different_sets(sources):
    clinvar, gnomad, identity = sources
    # resolution asks one set, the naming chain another, overlapping it
    resolution = {("1", P38), ("1", P38 + 10), ("1", P38 + 30)}
    chain = {("1", P38), ("1", P38 + 11), ("1", P38 + 20)}
    memo = BatchLookups(identity)
    memo.alleles_at_loci("GRCh38", resolution)
    assert memo.alleles_at_loci("GRCh38", chain) == identity.alleles_at_loci("GRCh38", chain)
    assert ("1", P38 + 11) in identity.alleles_at_loci("GRCh38", chain)  # the moved row
    memo.placements({R1, R3})
    assert memo.placements({R1, R4, "rs880271299"}) == identity.placements({R1, R4, "rs880271299"})
    gmemo = BatchLookups(gnomad)
    gmemo.bulk_resolve_rsids_from_positions({("1", P38 + 1)})
    assert gmemo.bulk_resolve_rsids_from_positions(chain | {("1", P38 + 1)}) == (
        gnomad.bulk_resolve_rsids_from_positions(chain | {("1", P38 + 1)})
    )
    cmemo = BatchLookups(clinvar)
    keys_a = {("1", P38, "G", "A"), ("1", P38 + 20, "C", "T")}
    keys_b = {("1", P38, "G", "A"), ("1", P38, "G", "T"), ("1", P38, "G", "C")}
    cmemo.alleles_at(keys_a, "GRCh38")
    assert cmemo.alleles_at(keys_b, "GRCh38") == clinvar.alleles_at(keys_b, "GRCh38")


def test_the_build_is_set_on_copies_equal_to_replace_and_the_parsers_calls_are_left(tmp_path):
    rows = [
        (P38, R1, "G", "A", "1/0"),
        (P38, R2, "G", "T", "0/1"),
        (P38 + 5, ".", "C", "T", "./."),
        (P38 + 9, "rs880271205;rs880271206", "C", "CA", "0/1"),
    ]
    source = vcf(tmp_path / "in.vcf", rows)
    parser = VcfParser()
    parser.combine_split_sites = True  # as analyze, extract and export plink read a VCF
    parser.decided_sites = []
    read = list(parser.parse(source))
    snapshot = [{f.name: getattr(v, f.name) for f in fields(v)} for v in read]
    ledger = [(call, call.build) for site in parser.decided_sites for call in site.calls]
    assert ledger, "the split pair is decided and kept in the parser's ledger"
    decision = BuildDecision("GRCh38", "override", None, NO_SEEDS, None)
    out = list(with_effective_build(iter(read), decision=decision, file_name="in.vcf"))
    assert len(out) == len(read)
    for v, w, before in zip(read, out, snapshot, strict=True):
        assert w is not v
        expected = replace(v, build="GRCh38")
        assert {f.name: getattr(w, f.name) for f in fields(w)} == {
            f.name: getattr(expected, f.name) for f in fields(expected)
        }
        assert {f.name: getattr(v, f.name) for f in fields(v)} == before
    # the calls the parser's ledger keeps are the ones it read, left as read
    assert all(call.build == build for call, build in ledger)


class _Recording:
    """A real source behind a recorder of what each lookup was asked."""

    def __init__(self, source):
        self.source, self.asked = source, []

    def __getattr__(self, name):
        attr = getattr(self.source, name)
        if not callable(attr) or name in ("is_ready", "build_ready"):
            return attr

        def call(*args):
            self.asked.append((name, args))
            return attr(*args)

        return call


def _sites():
    from allelix.annotators.naming_chain import RecordIn

    # P: a plain record; Q: a split site with a no-call sibling, and a padded record whose
    # trimmed position differs from its POS
    return [
        [RecordIn(0, "1", P38, "G", ("A",))],
        [RecordIn(1, "1", P38 + 10, "GA", ("GT",)), RecordIn(2, "1", P38 + 10, "G", ("C",))],
        [RecordIn(3, "1", P38 + 30, "C", ("G",))],
    ]


@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_the_chain_reads_the_same_rows_with_the_batch_cache_as_without(sources, build):
    from allelix.annotators.naming_chain import name_records

    clinvar, gnomad, identity = sources
    plain = name_records(_sites(), build, clinvar=clinvar, identity=identity, gnomad=gnomad)
    rec_i, rec_g = _Recording(identity), _Recording(gnomad)
    memo_i, memo_g = BatchLookups(rec_i), BatchLookups(rec_g)
    memo_c = BatchLookups(clinvar)
    # what resolution asked first: P alone
    memo_i.alleles_at_loci(build, {("1", P38)})
    memo_g.bulk_resolve_rsids_from_positions({("1", P38)})
    memo_c.alleles_at({("1", P38, "G", "A")}, build)
    cached = name_records(_sites(), build, clinvar=memo_c, identity=memo_i, gnomad=memo_g)
    assert cached == plain
    asked = [args[1] for name, args in rec_i.asked if name == "alleles_at_loci"]
    # P was asked once, by resolution; the chain's other loci were asked once more, not P
    assert asked[0] == {("1", P38)} and all(("1", P38) not in a for a in asked[1:])
    assert any(("1", P38 + 11) in a for a in asked[1:]), "the padded record's trimmed locus"


def test_a_new_batch_starts_with_no_answers():
    source = _Counting()
    first = BatchLookups(source)
    first.alleles_at_loci("GRCh38", {("1", 2)})
    second = BatchLookups(source)
    second.alleles_at_loci("GRCh38", {("1", 2)})
    assert [a for a in source.asked if a[0] == "loci"] == [
        ("loci", "GRCh38", frozenset({("1", 2)})),
        ("loci", "GRCh38", frozenset({("1", 2)})),
    ]


def test_the_copy_shares_each_field_as_replace_does(tmp_path):
    source = vcf(tmp_path / "in.vcf", [(P38, R1, "G", "A", "1/0"), (P38, R2, "G", "T", "0/1")])
    parser = VcfParser()
    parser.combine_split_sites = True
    read = list(parser.parse(source))
    decision = BuildDecision("GRCh38", "override", None, NO_SEEDS, None)
    out = list(with_effective_build(iter(read), decision=decision, file_name="in.vcf"))
    immutable = (str, int, float, bool, type(None), tuple, frozenset)
    for v, w in zip(read, out, strict=True):
        expected = replace(v, build="GRCh38")
        for f in fields(v):
            if f.name == "build":
                continue
            mine, theirs = getattr(w, f.name), getattr(expected, f.name)
            if isinstance(theirs, immutable):
                # replace's __post_init__ may rebuild an equal string; a value is a value
                assert mine == theirs
            else:
                # every mutable field (a split site, a list, a mapping) is the very object
                # replace shares: ownership downstream is unchanged
                assert mine is theirs is getattr(v, f.name)


def test_the_late_build_check_reads_the_calls_as_parsed_whatever_a_consumer_changes(
    tmp_path, monkeypatch
):
    from allelix.reports import _pipeline

    source = vcf(
        tmp_path / "in.vcf", [(P38, ".", "G", "A", "0/1"), (P38 + 5, R2, "C", "T", "0/1")]
    )
    read = list(VcfParser().parse(source))
    seen_at_check = []
    monkeypatch.setattr(_pipeline, "needs_late_seeds", lambda decision: True)
    monkeypatch.setattr(_pipeline, "known_snp_seed", lambda v: v.position)
    monkeypatch.setattr(
        _pipeline,
        "detect_build",
        lambda seen: seen_at_check.extend((v.rsid, v.build) for v in seen),
    )
    monkeypatch.setattr(_pipeline, "check_late_seeds", lambda *a: None)
    decision = BuildDecision("GRCh38", "contig_lengths", None, NO_SEEDS, None)
    for w in with_effective_build(iter(read), decision=decision, file_name="in.vcf"):
        w.rsid = "rs880271299"  # as resolution renames a call downstream
    assert seen_at_check == [(v.rsid, v.build) for v in read]
    assert all(rsid != "rs880271299" for rsid, _build in seen_at_check)
