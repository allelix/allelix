"""The naming sweep's cell for deletions of different REFs that share their ALT at one position.

The main sweep's model holds one REF per site, so its shapes cannot set two
records' REFs apart. This cell does: two or three deletions at one position
(``GA>G``, ``GAA>G``, ``GAAA>G``), all ending in ALT ``G``. One record is
called (``1/1``); each other record is ``0/0``, ``./.`` or a filtered
``0/1``. The identity table names any subset of the records, each by its own
row written as the record writes it. The expected name of a record is its own
row's rsID, or none: no sibling's row ever names it. Checked on the called
record's ``--vcf-out`` ID and its PLINK row (the only row at the position), in
both the listed and the reversed order, on both builds. The fast set is a few cases; the full
cell is slow.
"""

import itertools

import pytest
from revision_contract_helpers import P37, P38, analyze, caches, invoke, records, vcf

POS = {"GRCh38": P38, "GRCh37": P37}
NAMES = {"GA": "rs880291001", "GAA": "rs880291002", "GAAA": "rs880291003"}
HEADER_FILTER = '##FILTER=<ID=LowQual,Description="Low quality">\n'


def cases():
    out = []
    for refs in (("GA", "GAA"), ("GAA", "GAAA"), ("GA", "GAA", "GAAA")):
        for called in refs:
            others = [r for r in refs if r != called]
            for sib_state in ("0/0", "./.", "filtered"):
                for named in itertools.chain.from_iterable(
                    itertools.combinations(refs, k) for k in range(len(refs) + 1)
                ):
                    for order in ("as_listed", "reversed"):
                        for build in ("GRCh38", "GRCh37"):
                            out.append(
                                (refs, called, tuple(others), sib_state, named, order, build)
                            )
    return out


CASES = cases()
FAST = [c for i, c in enumerate(CASES) if i % 97 == 0]


def _id(c):
    refs, called, _o, sib, named, order, build = c
    return (
        f"{'+'.join(refs)}|call={called}|sib={sib}|named={'+'.join(named) or '-'}|{order}|{build}"
    )


def run_case(tmp_path, case):
    refs, called, _others, sib_state, named, order, build = case
    pos = POS[build]
    rows = []
    for ref in refs:
        if ref == called:
            rows.append((pos, ".", ref, "G", "1/1"))
        elif sib_state == "filtered":
            rows.append((pos, ".", ref, "G", "0/1", "."))
        else:
            rows.append((pos, ".", ref, "G", sib_state))
    if order == "reversed":
        rows.reverse()
    source = vcf(tmp_path / "in.vcf", rows)
    if sib_state == "filtered":
        # the siblings' FILTER is LowQual (the helper writes PASS)
        text = source.read_text().replace(
            "##fileformat=VCFv4.2\n", "##fileformat=VCFv4.2\n" + HEADER_FILTER, 1
        )
        lines = []
        for line in text.splitlines(keepends=True):
            f = line.split("\t")
            if not line.startswith("#") and f[1] == str(pos) and f[3] != called:
                f[6] = "LowQual"
                line = "\t".join(f)
            lines.append(line)
        source.write_text("".join(lines))
    # one ClinVar row elsewhere keeps a source ready where the identity table names nothing
    data = caches(
        tmp_path / "data",
        identity=[(NAMES[r], P38, r, "G") for r in named],
        clinvar=[("", 555000, "C", "T")],
    )
    prefix = tmp_path / "out"
    result = invoke(
        ["export", "plink", source, "-o", prefix, "--data-dir", data, "--build", build]
    )
    assert result.exit_code == 0, result.output[-800:]
    bim = [f.split("\t") for f in prefix.with_suffix(".bim").read_text().splitlines()]
    out = tmp_path / "out.vcf"
    analyze(data, source, tmp_path / "out.json", "--vcf-out", out, build=build)
    written = {r[3]: r[2] for r in records(out) if r[1] == str(pos)}
    here = [r[1] for r in bim if r[3] == str(pos)]
    want = NAMES[called] if called in named else None
    problems = []
    if want:
        if written[called] != want:
            problems.append(f"--vcf-out ID {written[called]} != {want}")
        if here != [want]:
            problems.append(f"PLINK rows {here} != [{want}]")
    else:
        if written[called].startswith("rs"):
            problems.append(f"--vcf-out ID {written[called]}: the called record has no name")
        if len(here) != 1 or here[0].startswith("rs"):
            problems.append(f"PLINK rows {here}: the called record has no name")
    return problems


@pytest.mark.parametrize("case", FAST, ids=[_id(c) for c in FAST])
def test_each_deletion_is_named_by_its_own_record(tmp_path, case):
    assert run_case(tmp_path, case) == []


@pytest.mark.slow
@pytest.mark.parametrize("case", CASES, ids=[_id(c) for c in CASES])
def test_each_deletion_is_named_by_its_own_record_full_cell(tmp_path, case):
    assert run_case(tmp_path, case) == []


def test_the_cell_covers_every_shape():
    assert len(CASES) == 3 * 2 * 2 * 4 * 2 + 3 * 2 * 2 * 4 * 2 + 3 * 3 * 2 * 8 * 2
    assert {c[3] for c in CASES} == {"0/0", "./.", "filtered"}
    assert len(FAST) >= 4
