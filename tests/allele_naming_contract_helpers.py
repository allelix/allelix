"""Per-record INFO and transcript-name assertions for synthetic naming contracts."""

import re
from collections import Counter

from revision_contract_helpers import records


def info(row):
    return dict(item.split("=", 1) for item in row[7].split(";") if "=" in item)


def at(path, pos):
    return [r for r in records(path) if r[1] == str(pos)]


def names(path, row):
    header = next(x for x in path.read_text().splitlines() if x.startswith("##INFO=<ID=CSQ,"))
    fields = re.search(r'Format: ([^"\n]+)', header).group(1).split("|")
    entries = [dict(zip(fields, s.split("|"), strict=True)) for s in info(row)["CSQ"].split(",")]
    result = {}
    for e in entries:
        assert e["Feature"] == "ENST00000888001.1"
        index = int(e["ALLELE_NUM"])
        assert 1 <= index <= len(row[4].split(","))
        assert index not in result
        result[index] = e["Existing_variation"]
    return result


def findings(report, source):
    return Counter((a["rsid"], a["alt"]) for a in report["annotations"] if a["source"] == source)


def stamp_names(row):
    values = info(row).get("ALLELIX_CLINVAR")
    if values is None:
        return {}
    parts = values.split(",")
    assert len(parts) == len(row[4].split(","))
    return {
        a: (s.split("|")[1] if s != "." else "")
        for a, s in zip(row[4].split(","), parts, strict=True)
    }


def reject(path, pos, alt):
    lines = path.read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if cols[1] == str(pos) and cols[4] == alt:
            cols[6] = "LowQual"
            lines[i] = "\t".join(cols)
    path.write_text("\n".join(lines) + "\n")
