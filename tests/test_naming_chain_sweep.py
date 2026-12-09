"""One name per (record, ALT) on every surface: the naming-chain sweep.

Each case (``naming_chain_model.Case``: B's 512 scenarios in their own cell, then the genotype,
FILTER, sample and source controls; the split-site grid's cases in ``test_naming_chain_grid``) is
built from synthetic caches at chr1 ``SITE[build]`` and run through ``analyze --vcf-out``; the
annotated file is analysed again (the reread), and ``extract`` and ``export plink`` are run on the
original input and on the annotated file read bare. Every observation is keyed by record index and
the record's own ALT and kept with its multiplicity. ``check`` compares them with the expectations
``expect`` derives from the model and from each pass's own input:

- call: the calls the ClinVar annotator receives, per record: each carried ALT's split-site binding
  and, separately, its ``alt_names`` entry, each equal to the (record, ALT) name; a plain call's
  rsID equal to its ALT's name. A FULL call's single rsID is internal: it must be one of its ALT
  names, never checked as a per-ALT name;
- clinvar: per called, passing, non-conflict (record, ALT), one finding per distinct rsID of
  ``naming_chain_model.clinvar_findings``; nothing else, nothing twice;
- slot: ALLELIX_CLINVAR on that record carries exactly that ALT's finding rsIDs, absent where it
  has none;
- csq: per record and real ALT, one entry per feature, Existing_variation equal to the name; no
  other ALT number;
- gwas: ``naming_chain_model.gwas_findings``; nothing else;
- record: each output record keeps the input's REF, ALT, FILTER, FORMAT and sample columns, in
  order;
- id: a record with exactly one called real ALT, an ID with no rsID, no conflict and a named ALT
  takes the name (never a ClinVar own rsID the identity table places elsewhere, and only into
  the record whose ALT it names), as does a single written rsID the identity table rejects for
  that ALT, with ALLELIX_ORIGINAL_ID and ALLELIX_SOURCE_ID holding the ID it replaced on that
  pass; any other keeps its input ID and gets no ALLELIX_ORIGINAL_ID; an ALLELIX_SOURCE_ID
  already in the input is copied unchanged (each pass from its own input);
- counters: ``listed_rsid_unnamed`` and ``listed_rsid_unbound`` equal
  ``naming_chain_model.counters`` on every pass;
- extract (ADR-0054's eligibility): a called ALT's name is found at chr1 with the call's genotype;
  a record that calls no ALT is found, as G/G (0/0) or -/- (./., FILTER), for an rsID its ID
  column holds or for one placed at the site when it holds no other rsID; a usable call ranks
  first; any other queried rsID is "not in file". The same on the annotated file read bare;
- plink: one .bim row per called record (a merged record with two called ALTs: one row, ID
  their one name, or the generated ID where two rsIDs name them, since one row cannot carry two);
  a single-ALT row's ID is its name, or the generated ID where it has none, 1:POS:G: and the
  record's ALT field as written (2.7.1's, symbolic ALTs and order kept); alleles {ALT, G}; a record
  with no called ALT, or a GT slot missing or symbolic (a half call), has no row. The same on
  the annotated file read bare.

A missing surface fails, an extra one fails, and every surface agreeing on a wrong name fails.
``check`` is a pure function of the observations, so each mutation is applied to a correct
observation and must be caught (``test_every_mutation_is_applied_and_caught``); hand-stated
observations are its positive controls.
"""

from __future__ import annotations

import contextlib
import copy
import re
from collections import Counter

import pytest
from consequence_output_helpers import transcripts
from naming_chain_model import (
    GWAS,
    P38,
    R1,
    R2,
    R3,
    RX,
    A,
    Case,
    Rec,
    Scenario,
    Site,
    T,
    as_case,
    calls,
    clinvar_findings,
    conflict_alts,
    conflict_records,
    counters,
    gwas_findings,
    joined,
    names,
    scenarios,
    stamp_exempt,
    symbolic,
    written_and_listed,
)
from revision_contract_helpers import analyze, caches, invoke, records

ALL_RSIDS = sorted({r for r, *_ in GWAS} | {"rs880271204", R1, R2, R3, RX})
GENOTYPE = {"0/0": "G/G", "./.": "-/-"}
FEATURE = "ENST00000888001.1"
LENGTH = {"GRCh37": 249250621, "GRCh38": 248956422}
COUNTERS = ("listed_rsid_unnamed", "listed_rsid_unbound")


def _sample(case: Case, rec, gt: str) -> tuple[str, str]:
    """(FORMAT, sample) of one record in one sample, as the case writes it."""
    if case.fmt == "GT":
        return "GT", gt
    gq = "5" if rec.quality == "GQ" else "99"
    if rec.quality == "FT":
        return "GT:GQ:DP:FT", f"{gt}:{gq}:30:LowQual"
    return "GT:GQ:DP", f"{gt}:{gq}:30"


def _vcf_text(case: Case) -> str:
    samples = "S1\tS2" if case.other_gt else "S1"
    text = (
        f"##fileformat=VCFv4.2\n##contig=<ID=1,length={LENGTH[case.build]}>\n"
        '##ALT=<ID=NON_REF,Description="Any other allele">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
    )
    flank_fmt, flank = _sample(case, Rec(".", "T", "0/1"), "0/1")
    flank += f"\t{flank}" if case.other_gt else ""
    text += f"1\t100001\t.\tG\tT\t99\tPASS\t.\t{flank_fmt}\t{flank}\n"
    for rec in case.records:
        fmt, sample = _sample(case, rec, rec.gt)
        if case.other_gt:
            sample += "\t" + _sample(case, rec, case.other_gt)[1]
        text += f"1\t{case.pos}\t{rec.id}\tG\t{rec.alts}\t99\t{rec.filt}\t.\t{fmt}\t{sample}\n"
    return text + f"1\t999991\t.\tG\tT\t99\tPASS\t.\t{flank_fmt}\t{flank}\n"


def build(tmp_path, monkeypatch, case):
    case = as_case(case)
    rows = list(case.identity) if case.identity_wired else []
    data = caches(
        tmp_path / "data",
        clinvar=[(r, "G", alt) for r, alt in case.clinvar],
        identity=rows or [("rs880271299", 555555, "C", "T")],
        gnomad=list(case.gnomad),
        gwas=list(case.gwas),
    )
    if not rows:
        config = data / "config.toml"
        config.write_text(config.read_text().replace("rsid_identity=true", "rsid_identity=false"))
    transcripts(data, tmp_path / "tx", monkeypatch, case.build, case.pos, "GC")
    source = tmp_path / "in.vcf"
    source.write_text(_vcf_text(case))
    return data, source


def _info(row):
    return dict(c.split("=", 1) for c in row[7].split(";") if "=" in c)


@contextlib.contextmanager
def _spy_calls(seen: list, pos: int):
    """Record each call at ``pos`` the ClinVar annotator receives; restored when the block ends."""
    from allelix.annotators.clinvar import ClinVarAnnotator

    real = ClinVarAnnotator.batch_annotate

    def spy(self, variants):
        variants = list(variants)
        for v in variants:
            if v.position != pos:
                continue
            site = v.split_site
            seen.append(
                {
                    # the case's own record order: the file's first record is the flank
                    "record": None if v.record_index is None else v.record_index - 1,
                    "rsid": v.rsid,
                    "carried": sorted(
                        {x.upper() for x in (v.allele1, v.allele2)} - {"G", "-", "."}
                    ),
                    "alt_names": dict(v.alt_names) if v.alt_names is not None else None,
                    "bindings": sorted(
                        (b.record, b.alt.upper(), b.rsid, b.rejected) for b in site.alleles
                    )
                    if site is not None
                    else None,
                }
            )
        return real(self, variants)

    ClinVarAnnotator.batch_annotate = spy
    try:
        yield
    finally:
        ClinVarAnnotator.batch_annotate = real


def _extract_rows(text: str) -> dict[str, tuple]:
    out = {}
    for line in text.splitlines():
        cells = [c.strip() for c in line.strip("│ ").split("│")]
        if cells and cells[0].startswith("rs"):
            out[cells[0]] = tuple(cells[1:])
    return out


def _bare(case: Case, data, source, prefix, extra) -> dict:
    """extract and export plink on one file, read bare."""
    query = ["--data-dir", data, "--build", case.build, "--snps", ",".join(ALL_RSIDS), *extra]
    result = invoke(["extract", source, *query])
    assert result.exit_code == 0, result.output[-800:]
    out = {"extract": _extract_rows(result.output)}
    result = invoke(
        [
            "export",
            "plink",
            source,
            "-o",
            prefix,
            "--data-dir",
            data,
            "--build",
            case.build,
            *extra,
        ]
    )
    assert result.exit_code == 0, result.output[-800:]
    out["plink"] = sorted(
        (f[1], frozenset(f[4:6]))
        for f in (line.split("\t") for line in prefix.with_suffix(".bim").read_text().splitlines())
        if f[3] == str(case.pos)
    )
    return out


def observe(tmp_path, case, data, source, label, *, sample=None):
    """Every surface, keyed by record index and the record's own ALT, with multiplicity."""
    out = tmp_path / f"{label}.vcf"
    seen: list = []
    extra = ("--sample", sample) if sample else ()
    with _spy_calls(seen, case.pos):
        report = analyze(
            data, source, tmp_path / f"{label}.json", "--vcf-out", out, *extra, build=case.build
        )
    obs = {
        "call": copy.deepcopy(seen),
        "clinvar": Counter(),
        "gwas": Counter(),
        "slot": Counter(),
        "csq": Counter(),
        "rows": [],
        "counters": {},
    }
    for a in report["annotations"]:
        if a["source"] in ("clinvar", "gwas"):
            obs[a["source"]][(None, a["alt"], a["rsid"])] += 1
    warnings = {w["code"]: w["count"] for w in report["report_warnings"]}
    obs["counters"] = {c: warnings.get(c, 0) for c in COUNTERS}
    header = next(s for s in out.read_text().splitlines() if s.startswith("##INFO=<ID=CSQ,"))
    fields = header.split("Format: ", 1)[1].removesuffix('">').split("|")
    for i, row in enumerate(r for r in records(out) if r[1] == str(case.pos)):
        info = _info(row)
        alts = row[4].split(",")
        obs["rows"].append(
            {
                "ref": row[3],
                "alts": row[4],
                "id": row[2],
                "filter": row[6],
                "format": row[8],
                "samples": tuple(row[9:]),
                "original_id": info.get("ALLELIX_ORIGINAL_ID"),
                "source_id": info.get("ALLELIX_SOURCE_ID"),
            }
        )
        raw = info.get("ALLELIX_CLINVAR")
        if raw is not None:
            for alt, cell in zip(alts, raw.split(","), strict=True):
                if cell not in ("", "."):
                    for entry in cell.split("&"):
                        rsid = entry.split("|")[1]
                        obs["slot"][(i, alt, "" if rsid == "." else rsid)] += 1
        for entry in info.get("CSQ", "").split(","):
            if entry:
                e = dict(zip(fields, entry.split("|"), strict=True))
                obs["csq"][(i, e["ALLELE_NUM"], e["Feature"], e["Existing_variation"])] += 1
    obs.update(_bare(case, data, source, tmp_path / f"{label}-plink", extra))
    return obs, out


def _genotype(case: Case, i: int, alt: str) -> str:
    """The genotype extract shows for record ``i``'s called ``alt``."""
    rec = case.records[i]
    if joined(case):
        slots = [r.slots() for r in case.records]
        return "/".join(
            next(r.real()[0] for r, s in zip(case.records, slots, strict=True) if s[k] == "1")
            for k in range(len(slots[0]))
        )

    # beside another record whose GT names anything but REF (an ALT or `.`, passing or not),
    # each called ALT is a half call (ADR-0062), except a `0/1` whose every such sibling passes
    # and is REF and missing (`0/.`): that sibling says the other copy is REF, and the one
    # passing homozygote of one real ALT beside siblings that are rejected or call nothing. A
    # call alone shows its GT, a `*` or a missing slot as `-`. A record with a symbolic ALT is
    # never grouped with another (ADR-0062): its call is its own GT, and it splits no other
    # call.
    def grouped(r: Rec) -> bool:
        return not any(symbolic(a) for a in r.alts.split(","))

    others = [
        r
        for j, r in enumerate(case.records)
        if j != i and grouped(rec) and grouped(r) and any(x != "0" for x in r.slots())
    ]
    ref_and_missing = all(r.passing() and sorted(r.slots()) == [".", "0"] for r in others)
    # the one passing homozygote, or haploid call, of one real ALT (any index), beside
    # siblings the gate rejects or that call nothing (`./.`), is kept whole (ADR-0062)
    slots = rec.slots()
    homozygote = (
        rec.passing()
        and len(set(slots)) == 1
        and slots[0].isdigit()
        and slots[0] != "0"
        and not symbolic(rec.alts.split(",")[int(slots[0]) - 1])
        and all(not r.passing() or set(r.slots()) == {"."} for r in others)
    )
    if others and not homozygote and not (ref_and_missing and sorted(slots) == ["0", "1"]):
        return f"{alt}/-"
    alt_list = rec.alts.split(",")
    shown = [
        "G" if x == "0" else "-" if not x.isdigit() else alt_list[int(x) - 1] for x in rec.slots()
    ]
    if len(shown) == 1 and shown[0] == "-":
        shown = shown * 2
    if "*" in shown and any(x not in ("*", "-") for x in shown):
        return "/".join("del" if x == "*" else x for x in shown)
    return "/".join("-" if x == "*" else x for x in shown)


def expect(case, input_rows: list[dict], *, model=names) -> dict:
    """A correct product's observations for one pass, from the model and the pass's own input."""
    case = as_case(case)
    named = model(case)
    recs = case.records
    site = Site.of(case)
    conflict = conflict_records(case)
    lost = conflict_alts(case)
    unnamed, unbound = counters(case)
    exp = {
        "call": None,
        "clinvar": Counter(),
        "gwas": Counter(),
        "slot": Counter(),
        "csq": Counter(),
        "rows": [],
        "counters": {"listed_rsid_unnamed": unnamed, "listed_rsid_unbound": unbound},
        "extract": {},
        "plink": [],
    }
    called_names: dict[str, list[tuple[int, str]]] = {}
    for i, (rec, row) in enumerate(zip(recs, input_rows, strict=True)):
        called = rec.called()
        site = Site.of(case)
        for k, alt in enumerate(rec.alts.split(","), 1):
            if alt in rec.real():
                # a conflict ALT is named by nothing, CSQ included
                name = "" if (i, alt) in lost else named[(i, alt)]
                exp["csq"][(i, str(k), FEATURE, name)] += 1
        for alt in called:
            if (i, alt) not in lost:
                for rsid in clinvar_findings(case, i, alt, named[(i, alt)]):
                    exp["clinvar"][(None, alt, rsid)] += 1
                    exp["slot"][(i, alt, rsid)] += 1
                if named[(i, alt)]:
                    called_names.setdefault(named[(i, alt)], []).append((i, alt))
        # an ID with no rsID, a single written rsID the identity table rejects for the called
        # ALT, or a list none of whose rsIDs names the call, takes the ALT's name; a valid
        # written rsID, and a list one of whose rsIDs names the call, stay as written
        written, listed = written_and_listed(rec.id, len(rec.real()) > 1)
        rejected = bool(written) and len(called) == 1 and site.rejected_for(written, called[0])
        unlisted = bool(listed) and len(called) == 1 and named[(i, called[0])] not in listed
        recovered = (
            len(called) == 1
            and (not _rs_tokens(row["id"]) or ((rejected or unlisted) and row["id"] == rec.id))
            and i not in conflict
            and named[(i, called[0])]
            and named[(i, called[0])] != row["id"]
            and not stamp_exempt(case, i, called[0])
        )
        exp["rows"].append(
            {
                **row,
                "id": named[(i, called[0])] if recovered else row["id"],
                # INFO's reserved characters are written as "_"
                "original_id": re.sub(r"[;,= \t\n\r]", "_", row["id"]) if recovered else None,
                "source_id": _encoded(row["id"])
                if recovered and row["source_id"] is None
                else row["source_id"],
            }
        )
        # a PLINK row needs both alleles in bases, or a hemizygous spanning deletion
        # (ALT/* written as missing genotype 0b01 with SNV REF/ALT alleles, ADR-0076)
        alts = rec.alts.split(",")
        coded = all(
            x == "0" or (x.isdigit() and not symbolic(alts[int(x) - 1])) for x in rec.slots()
        )
        star_half = (
            len(called) == 1
            and len(rec.slots()) == 2
            and any(x.isdigit() and int(x) > 0 and alts[int(x) - 1] == "*" for x in rec.slots())
        )
        if called and (coded or star_half):
            if len(called) == 2:
                # one row for two ALTs: their one name, else the generated ID (as 2.7.1); a
                # conflict ALT has no name
                both = {"" if (i, a) in lost else named[(i, a)] for a in called}
                name = both.pop() if len(both) == 1 else ""
                exp["plink"].append((name or f"1:{case.pos}:G:{rec.alts}", frozenset({A, T})))
            else:
                alt = called[0]
                name = named[(i, alt)] if i not in conflict else ""
                generated = f"1:{case.pos}:G:{rec.alts}"
                exp["plink"].append((name or generated, frozenset({alt, "G"})))
    exp["plink"].sort()
    for read, n in gwas_findings(case) if model is names else _gwas_under(case, named):
        exp["gwas"][(None, read, n)] += 1
    # extract (ADR-0054): a usable call counts for the rsID that names one of its called ALTs;
    # a record that calls no ALT (0/0, ./., 0/., filtered or low quality) counts for an rsID its
    # ID column holds, or for one placed at the site when it holds no other rsID. A usable call
    # ranks before such a record; then file order. A reference record never answers a written
    # rsID the identity table places only elsewhere, unless it stands at one of its placements;
    # a no-call or filtered one shows it as -/-.
    elsewhere = Site.of(case).elsewhere
    for rsid in ALL_RSIDS:
        if rsid in called_names:
            # half calls of two records that one rsID names are shown together, in record order
            shown = list(dict.fromkeys(_genotype(case, i, alt) for i, alt in called_names[rsid]))
            genotype = shown[0] if joined(case) else " + ".join(shown)
            exp["extract"][rsid] = ("1", f"{case.pos:,}", genotype)
            continue
        here = case.pos in _placements(case, rsid)
        shown = next(
            (
                _reference_genotype(case, r)
                for r in recs
                if not r.called()
                and (rsid in _rs_tokens(r.id) or (here and not set(_rs_tokens(r.id)) - {rsid}))
                and (here or rsid not in elsewhere or _reference_genotype(case, r) == "-/-")
            ),
            None,
        )
        exp["extract"][rsid] = (
            ("1", f"{case.pos:,}", shown) if shown else ("—", "—", "not in file")
        )
    return exp


def _encoded(text: str) -> str:
    """ALLELIX_SOURCE_ID's percent-encoding of an ID column (the characters these cases use)."""
    escapes = {"%": "%25", ";": "%3B", "=": "%3D", ",": "%2C", " ": "%20"}
    return "".join(escapes.get(c, c) for c in text)


def _rs_tokens(rid: str) -> list[str]:
    return [x for x in rid.split(";") if x.startswith("rs")]


def _placements(case: Case, rsid: str) -> set[int]:
    """extract's placements of an rsID: the identity table's loci where it places the rsID (they
    decide over gnomAD's), else gnomAD's on GRCh38 where it holds the rsID, on the case's build."""
    shift = case.pos - P38
    table = (
        {pos + shift for r, pos, *_ in case.identity if r == rsid}
        if case.identity_wired
        else set()
    )
    if table:
        return table
    if case.build == "GRCh38" and any(r == rsid for r, *_ in case.gnomad):
        return {case.pos}
    return set()


def _reference_genotype(case: Case, rec: Rec) -> str:
    """What extract shows for a record that calls no ALT."""
    gt = rec.gt
    if not rec.passing() or gt in ("./.", ".|."):
        return "-/-"
    return "/".join("G" if x == "0" else "-" for x in rec.slots())


def _gwas_under(case: Case, named: dict) -> list[tuple[str, str]]:
    """GWAS findings were every ALT named as ``named`` says (for a lying or changed model)."""
    lost = conflict_alts(case)
    out = []
    for recs, alts in calls(case):
        owners = {alt: i for i in recs for alt in case.records[i].called()}
        alts = [a for a in alts if (owners[a], a) not in lost]
        for n in dict.fromkeys(named[(owners[a], a)] for a in alts):
            out += [(risk, n) for g, risk in case.gwas if g == n and risk in alts]
    return out


def check(case, obs: dict, exp: dict, named: dict) -> list[str]:
    """Every disagreement, as text (empty: all agree)."""
    case = as_case(case)
    bad = []
    for surface in ("clinvar", "gwas", "slot", "csq"):
        got = obs[surface]
        if +got != +exp[surface]:
            bad.append(
                f"{surface}: extra {dict(got - exp[surface])}, missing {dict(exp[surface] - got)}"
            )
    if obs["rows"] != exp["rows"]:
        bad.append(f"records: {obs['rows']} != {exp['rows']}")
    if obs["counters"] != exp["counters"]:
        bad.append(f"counters: {obs['counters']} != {exp['counters']}")
    for rsid, want in exp["extract"].items():
        got = obs["extract"].get(rsid)
        if got is None or got[:3] != want:
            bad.append(f"extract {rsid}: {got} != {want}")
    # the rows and their IDs; each row's allele coding (gnomAD's or the identity table's pair
    # at the site, ADR-0067) is not naming, and its own tests pin it
    if sorted(r[0] for r in obs["plink"]) != sorted(r[0] for r in exp["plink"]):
        bad.append(f"plink: {obs['plink']} != {exp['plink']}")
    recs = case.records
    conflict = conflict_records(case)
    lost = conflict_alts(case)
    reached = Counter()
    for c in obs["call"]:
        i = c["record"]
        if i is None or i >= len(recs) or i in conflict:
            continue
        for alt in c["carried"]:
            owners = [j for j, r in enumerate(recs) if alt in r.real()]
            if not owners:
                continue
            j = i if i in owners else owners[0]
            if (j, alt) in lost:
                # a conflict ALT, of a joined call's record or a merged one, names nothing
                continue
            want = named[(j, alt)]
            reached[(j, alt)] += 1
            if c["bindings"] is not None:
                mine = [b for b in c["bindings"] if b[1] == alt and not b[3]]
                if (mine or want) and {b[2] for b in mine} != {want}:
                    bad.append(f"call binding {j}/{alt}: {mine} != {want!r}")
            if c["alt_names"] is not None and c["alt_names"].get(alt) != want:
                bad.append(f"call alt_names {j}/{alt}: {c['alt_names'].get(alt)!r} != {want!r}")
            if c["bindings"] is None and c["alt_names"] is None and c["rsid"] != want:
                bad.append(f"call rsid {j}/{alt}: {c['rsid']!r} != {want!r}")
        carried_names = {
            named[(j, a)] for a in c["carried"] for j, r in enumerate(recs) if a in r.real()
        }
        # a no-call carries no ALT and keeps the rsID it was read with
        if c["rsid"] and c["carried"] and c["rsid"] not in carried_names:
            bad.append(f"call {i} primary {c['rsid']!r} is none of its ALT names {carried_names}")
    for i, r in enumerate(recs):
        if i in conflict:
            continue
        for alt in r.called():
            if (i, alt) in lost:
                continue
            if not reached[(i, alt)] and not any(
                alt in c["carried"] and c["record"] not in conflict for c in obs["call"]
            ):
                bad.append(f"call {i}/{alt}: no call reached the annotators")
    return bad


def input_rows(case) -> list[dict]:
    case = as_case(case)
    out = []
    for rec in case.records:
        fmt, sample = _sample(case, rec, rec.gt)
        samples = (sample, _sample(case, rec, case.other_gt)[1]) if case.other_gt else (sample,)
        out.append(
            {
                "ref": "G",
                "alts": rec.alts,
                "id": rec.id,
                "filter": rec.filt,
                "format": fmt,
                "samples": samples,
                "original_id": None,
                "source_id": None,
            }
        )
    return out


def run_case(tmp_path, monkeypatch, case) -> list[str]:
    case = as_case(case)
    data, source = build(tmp_path, monkeypatch, case)
    named = names(case)
    sample = "S1" if case.other_gt else None
    first, out = observe(tmp_path, case, data, source, "first", sample=sample)
    exp = expect(case, input_rows(case))
    bad = check(case, first, exp, named)
    second, _ = observe(tmp_path, case, data, out, "reread", sample=sample)
    # the reread's input is the first pass's output: its ALLELIX_ORIGINAL_ID is gone on reading,
    # its ALLELIX_SOURCE_ID is kept; extract and plink read it bare, as they read the input
    exp2 = expect(case, [{**r, "original_id": None} for r in first["rows"]])
    bad += [f"reread: {b}" for b in check(case, second, exp2, named)]
    return bad


FAST = [
    Scenario("i_A1_T23", "g_T2", f"{R3};{R2}", "single"),  # first listed placed name beats gnomAD
    Scenario("i_A1_T3_Xel", "g_T2", ".", "m02"),  # identity before gnomAD, merged
    Scenario("i_A1_T3_Xel", "g_T2", ".", "pairdot"),  # identity before gnomAD, pair
    Scenario("i_A1", "g_T0", ".", "m00"),  # uncalled record, gnomAD name
    Scenario("i_A1_T3_Xel", "g_TX", ".", "m00"),  # uncalled record, gnomAD name placed elsewhere
    Scenario("i_A1_T23", "g_none", f"{R3};{R2}", "m00"),  # uncalled record, listed names
    Scenario(
        "i_A1", "g_T0", ".", "single", "0/0", cell="variant 0/0"
    ),  # uncalled single record, gnomAD name
    Scenario("i_A1_T3_Xel", "g_none", RX, "pair"),  # rejected written name falls through
    Scenario("i_A1_T23", "g_none", ".", "single"),  # plain record, two placements, no ID: unnamed
    Scenario(
        "i_A1", "g_T0", ".", "m02", "filter", cell="variant filter"
    ),  # filtered multi-ALT record
    Scenario("i_A1_T23", "g_none", R3, "m02"),  # a merged written R3 placed on its called T
    Scenario("i_A1_T23", "g_T0", ".", "halves"),
    Scenario("i_A1_T23", "g_T0", ".", "m12"),
    Scenario("i_A1_Tf", "g_none", R3, "m02", cell="same-locus foreign allele"),  # R3 on C: kept
    Scenario("i_A1_Tf", "g_none", R3, "single", cell="same-locus foreign allele"),
    # R3 written on a gVCF's T, placed on the C record read third: rejected for T
    Scenario("i_A1_Tf", "g_none", R3, "gvcf3", cell="three records"),
    Scenario("i_A1_Tf", "g_T0", R3, "gvcf3nc", cell="three records"),
    Scenario("i_A1_Tf", "g_none", R3, "gvcf3flt", cell="three records"),
    Scenario("i_A1_Tf", "g_none", R3, "gvcf3c2", cell="three records"),  # C read second
    # a homozygous merged call beside a record that calls nothing: named by its called ALT
    Scenario(
        "i_A1_T23", "g_none", ".", "m11nc", cell="homozygous merged beside an uncalled record"
    ),
    Scenario("i_A1", "g_T2", R3, "m2hnc", cell="homozygous merged beside an uncalled record"),
    Scenario(
        "i_A1_T23", "g_none", ".", "flt_m22p", cell="homozygous merged beside an uncalled record"
    ),
    # ClinVar's own T row names RX, placed elsewhere: the call is the conflict beside a 0/0 too
    Scenario(
        "i_A1_T3_Xel",
        "g_none",
        ".",
        "t_beside_00",
        "as_shape",
        ((RX, T),),
        cell="guard beside an uncalled record",
    ),
    Scenario(
        "i_A1_T3_Xel",
        "g_none",
        ".",
        "t_beside_nc",
        "as_shape",
        ((RX, T),),
        cell="guard beside an uncalled record",
    ),
    # a half call that is the conflict names nothing, CSQ included, beside the other half
    Scenario("i_A1_T3_Xel", "g_none", RX, "halves"),
    # a plain record whose only gnomAD rsID is placed elsewhere is named by the table's
    # placement on its ALT, with no conflict (2.7.1)
    Scenario("i_A1_T3_Xel", "g_TX", ".", "single"),
    # a valid first-listed rsID names the call beside a foreign recovered row, as a written one
    Scenario("i_A1_T3_Xel", "g_TX", f"{R3};{R2}", "pair"),
    # case 3: ClinVar's own rsID equal to the rejected first-listed one is the conflict, which
    # counts no listed name
    Scenario(
        "i_A1_T3_Xel",
        "g_none",
        f"{RX};{R3}",
        "pairdot",
        "as_shape",
        ((RX, T),),
        cell="rejected listed vs own row",
    ),
    # a no-call is no call: no conflict reaches it, so CSQ carries the chain's name
    Scenario("i_A1_T3_Xel", "g_TX", f"{R3};{R2}", "single", "./.", cell="variant ./."),
    # a merged record is decided per ALT, as its split form: T's only name RX (gnomAD's row, or
    # ClinVar's own row) is placed at another locus, so T alone is the conflict, and A keeps R1
    Scenario("i_A1_Xel", "g_TX", ".", "m12", cell="merged decided per ALT"),
    Scenario("i_A1_Xel", "g_TX", ".", "pairdot", cell="merged decided per ALT"),
    Scenario("i_A1_Xel", "g_TX", ".", "halves", cell="merged decided per ALT"),
    Scenario(
        "i_A1_Xel", "g_none", ".", "m12", clinvar_own=((RX, T),), cell="merged decided per ALT"
    ),
    Scenario(
        "i_A1_Xel", "g_none", ".", "pairdot", clinvar_own=((RX, T),), cell="merged decided per ALT"
    ),
    # the ID column copied to the split form's records: R1 names A only and never saves T
    Scenario("i_A1_Xel", "g_TX", R1, "m12", cell="merged reads as its copied-ID split"),
    Scenario("i_A1_Xel", "g_TX", R1, "pair", cell="merged reads as its copied-ID split"),
    Scenario(
        "i_A1_Xel",
        "g_none",
        R1,
        "m12",
        clinvar_own=((RX, T),),
        cell="merged reads as its copied-ID split",
    ),
    # the one locus rule: an rsID placed at the call's locus is never foreign there
    Scenario("i_A1_T1el", "g_none", R1, "m12", cell="one locus rule"),
    Scenario("i_A1_T1el", "g_none", R1, "pair", cell="one locus rule"),
    Scenario("i_A1_T1el", "g_none", R1, "single", cell="one locus rule"),
    Scenario("i_A1_T2el", "g_none", f"{R1};{R2}", "m12", cell="one locus rule"),
]


@pytest.mark.parametrize("sc", FAST, ids=[s.key for s in FAST])
def test_one_name_per_alt_on_every_surface(tmp_path, monkeypatch, sc):
    assert run_case(tmp_path, monkeypatch, sc) == []


@pytest.mark.slow
@pytest.mark.parametrize("sc", scenarios(), ids=[s.key for s in scenarios()])
def test_one_name_per_alt_on_every_surface_full_sweep(tmp_path, monkeypatch, sc):
    assert run_case(tmp_path, monkeypatch, sc) == []


# a merged record listing RX (placed elsewhere) then R3 (placed on its T): R3 names T only. Decided
# by its copied-ID split form, A's record has every listed rsID rejected for A (RX foreign, R3 on
# its sibling's T), so A is the conflict: the whole call where it calls A alone, A alone at 1/2
OTHER_ALT_LISTED = [
    Scenario("i_A1_T3_Xel", "g_none", f"{RX};{R3}", shape) for shape in ("m12", "m01")
]


@pytest.mark.parametrize("sc", OTHER_ALT_LISTED, ids=[s.key for s in OTHER_ALT_LISTED])
def test_a_listed_rsid_on_another_alt_of_the_record_names_that_alt_only(tmp_path, monkeypatch, sc):
    assert conflict_alts(sc) == {(0, A)}
    assert conflict_records(sc) == ({0} if sc.shape == "m01" else set())
    assert run_case(tmp_path, monkeypatch, sc) == []


def test_the_scenario_inventory():
    every = scenarios()
    assert len({s.key for s in every}) == len(every)
    cells = Counter(s.cell for s in every)
    assert cells["b512"] == 512
    for cell in (
        "variant 0/0",
        "variant ./.",
        "variant filter",
        "clinvar own row",
        "gnomad rejected elsewhere",
        "gnomad tie",
        "gnomad sibling rejected",
        "listed order",
        "listed first unplaced",
        "rejected listed vs own row",
        "position-found own row exception",
        "merged written placed on its called ALT",
        "selected sample",
        "same-locus foreign allele",
        "three records",
        "homozygous merged beside an uncalled record",
        "guard beside an uncalled record",
        "merged decided per ALT",
        "merged reads as its copied-ID split",
        "one locus rule",
    ):
        assert cells[cell] > 0, cell
    assert all(s in every for s in FAST)


# ----- the checker: hand-stated observations, and every mutation applied and caught -----


def _hand_m02(t_name: str) -> dict:
    """A correct product's observations, written by hand: a merged G A,T 0/2 record, an rsID-less
    ClinVar row per ALT, A placed as R1 and T named ``t_name``; the identity table places
    ``t_name`` on T where it is R3."""
    p = 777201
    gwas = Counter({(None, T, t_name): 1}) if t_name == R3 else Counter()
    bare = {
        "extract": {
            r: (("1", f"{p:,}", "G/T") if r == t_name else ("—", "—", "not in file"))
            for r in ALL_RSIDS
        },
        "plink": [(t_name, frozenset({T, "G"}))],
    }
    return {
        "call": [
            {
                "record": 0,
                "rsid": t_name,
                "carried": [T],
                "alt_names": {A: R1, T: t_name},
                "bindings": None,
            }
        ],
        "clinvar": Counter({(None, T, t_name): 1}),
        "gwas": gwas,
        "slot": Counter({(0, T, t_name): 1}),
        "csq": Counter({(0, "1", FEATURE, R1): 1, (0, "2", FEATURE, t_name): 1}),
        "rows": [
            {
                "ref": "G",
                "alts": "A,T",
                "id": t_name,
                "filter": "PASS",
                "format": "GT",
                "samples": ("0/2",),
                "original_id": ".",
                "source_id": ".",
            }
        ],
        "counters": {"listed_rsid_unnamed": 0, "listed_rsid_unbound": 0},
        **bare,
    }


HAND = [
    (Scenario("i_A1_T3_Xel", "g_T2", ".", "m02"), _hand_m02(R3)),  # identity before gnomAD
    (Scenario("i_A1", "g_T2", ".", "m02"), _hand_m02(R2)),  # nothing placed on T: gnomAD names it
]


@pytest.mark.parametrize("sc,obs", HAND, ids=[s.key for s, _ in HAND])
def test_hand_stated_observations_pass(sc, obs):
    assert check(sc, obs, expect(sc, input_rows(sc)), names(sc)) == []


def _alt_model(kind):
    """A model with one rule changed: a product that implements it must fail the check."""
    import naming_chain_model as m

    def model(sc):
        case = as_case(sc)
        site = m.Site.of(case)
        out = dict(m.names(case))
        for (i, alt), name in list(out.items()):
            f = m._facts(case, site, alt, case.records[i])
            if (
                kind == "gnomad before identity"
                and f["gnomad"]
                and m.several(case)
                and not f["own"]
            ):
                out[(i, alt)] = m._ordered(f["gnomad"], f["written"], f["listed"])
            elif kind == "first listed reversed" and len(f["listed"]) > 1:
                out[(i, alt)] = f["listed"][-1]
            elif kind == "sibling gnomAD kept" and not f["placed"] and not f["own"]:
                raw = site.gnomad.get(alt, [])
                if raw and raw != f["gnomad"]:
                    out[(i, alt)] = min(raw, key=m.number)
            elif (
                kind == "single lowest fallback restored"
                and not m.several(case)
                and not name
                and len(f["placed"]) > 1
            ):
                out[(i, alt)] = min(f["placed"], key=m.number)
            elif kind == "foreign allele rejects" and alt == T and f["written"] == R3:
                out[(i, alt)] = ""
        return out

    return model


ALT_MODELS = {
    "gnomad before identity": Scenario("i_A1_T3_Xel", "g_T2", ".", "m02"),
    "first listed reversed": Scenario("i_A1_T23", "g_none", f"{R3};{R2}", "single"),
    "sibling gnomAD kept": Scenario("i_A1", "g_T1", ".", "m02", cell="gnomad sibling rejected"),
    "single lowest fallback restored": Scenario("i_A1_T23", "g_none", ".", "single"),
    "foreign allele rejects": Scenario(
        "i_A1_Tf", "g_none", R3, "m02", cell="same-locus foreign allele"
    ),
}


def _rename(counter, wrong):
    key = next(iter(counter))
    n = counter.pop(key)
    counter[(*key[:-1], wrong)] = n


def _mutations():
    wrong = "rs880271299"

    def first_key(o, surface):
        return next(iter(o[surface]))

    yield "clinvar finding duplicated", lambda o: o["clinvar"].update([first_key(o, "clinvar")])
    yield "clinvar finding missing", lambda o: o["clinvar"].clear()
    yield "clinvar finding renamed", lambda o: _rename(o["clinvar"], wrong)
    yield "slot duplicated", lambda o: o["slot"].update([first_key(o, "slot")])
    yield "slot renamed", lambda o: _rename(o["slot"], wrong)
    yield "csq unexpected ALT", lambda o: o["csq"].update([(0, "3", FEATURE, "")])
    yield "csq renamed", lambda o: _rename(o["csq"], wrong)
    yield "csq missing", lambda o: o["csq"].clear()
    yield "gwas extra", lambda o: o["gwas"].update([(None, T, wrong)])
    yield "record ALT relabelled", lambda o: o["rows"][0].update(alts="A,C")
    yield "ORIGINAL_ID wrong value", lambda o: o["rows"][0].update(original_id=wrong)
    yield "ORIGINAL_ID missing", lambda o: o["rows"][0].update(original_id=None)
    yield "SOURCE_ID wrong value", lambda o: o["rows"][0].update(source_id=wrong)
    yield "SOURCE_ID missing", lambda o: o["rows"][0].update(source_id=None)
    yield "ID recovery missing", lambda o: o["rows"][0].update(id=".")
    yield "unnamed counter wrong", lambda o: o["counters"].update(listed_rsid_unnamed=1)
    yield "unbound counter wrong", lambda o: o["counters"].update(listed_rsid_unbound=1)
    yield (
        "extract wrong genotype",
        lambda o: o["extract"].update({first_key(o, "extract"): ("1", "777,201", "A/A")}),
    )
    yield (
        "extract wrong position",
        lambda o: o["extract"].update({first_key(o, "extract"): ("1", "1", "G/T")}),
    )
    yield "plink missing", lambda o: o["plink"].clear()
    yield "plink renamed", lambda o: o["plink"].__setitem__(0, (wrong, o["plink"][0][1]))
    yield "call alt_names wrong", lambda o: o["call"][0]["alt_names"].__setitem__(T, wrong)
    yield "call primary not an ALT name", lambda o: o["call"][0].__setitem__("rsid", wrong)
    yield "call missing", lambda o: o["call"].clear()


def test_every_mutation_is_applied_and_caught():
    labels = [label for label, _ in _mutations()]
    assert len(labels) == len(set(labels))
    applied, caught = Counter(), Counter()
    for sc, good in HAND:
        exp = expect(sc, input_rows(sc))
        assert check(sc, good, exp, names(sc)) == []
        for label, mutate in _mutations():
            m = copy.deepcopy(good)
            mutate(m)
            if m == good:
                continue
            applied[label] += 1
            caught[label] += bool(check(sc, m, exp, names(sc)))
    assert set(applied) == set(labels), set(labels) - set(applied)
    assert caught == applied, {
        k: (applied[k], caught[k]) for k in applied if caught[k] != applied[k]
    }


def test_every_surface_consistently_wrong_is_caught():
    for sc, good in HAND:
        lying = expect(sc, input_rows(sc), model=lambda s: {k: "rs880271299" for k in names(s)})
        obs = {
            **good,
            **{
                k: lying[k] for k in ("clinvar", "slot", "csq", "gwas", "rows", "plink", "extract")
            },
        }
        assert check(sc, obs, expect(sc, input_rows(sc)), names(sc))


@pytest.mark.parametrize("kind", ALT_MODELS)
def test_a_product_with_one_rule_changed_is_caught(kind):
    sc = ALT_MODELS[kind]
    assert _alt_model(kind)(sc) != names(sc), "the changed rule must differ on its scenario"
    lying = expect(sc, input_rows(sc), model=_alt_model(kind))
    lying["call"] = []
    assert check(sc, lying, expect(sc, input_rows(sc)), names(sc))


def test_a_reread_leak_is_caught():
    sc, good = HAND[0]
    exp2 = expect(sc, [{**r, "original_id": None} for r in good["rows"]])
    assert check(
        sc, copy.deepcopy(good), exp2, names(sc)
    )  # the first pass's ORIGINAL_ID kept on reread


def test_a_refreshed_source_id_is_caught():
    sc, good = HAND[0]
    rows = [{**r, "original_id": None, "source_id": "rs880271299"} for r in good["rows"]]
    exp2 = expect(sc, rows)
    reread = copy.deepcopy(good)
    reread["rows"][0].update(original_id=None)
    # the input's ALLELIX_SOURCE_ID must be copied unchanged, not written afresh
    assert check(sc, reread, exp2, names(sc))
