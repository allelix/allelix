# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""No development-tracker reference (a ``#`` and three or four digits) in tracked text.

The repository's code, tests and documentation are published; an issue or pull
request number of the development tracker means nothing there. A CSS colour
value of a colour property or custom property, closed by ``;`` or ``}``
(``--border: #333;``), and an HTML character reference are not references.

Nor, in the comments and docstrings under ``allelix/`` and ``tests/`` and the
text under ``docs/``, a bare tracker number: three or four digits alone in
parentheses or leading a parenthetical's list, or after a word that introduces
one (``TRACKER_WORD``: issue, pull request, ticket, ruling, review, fix,
regression, see, closes, resolves, refs, bug, item, follow-up). A number after
any other word is not read. A year, a count with a thousands separator and a
number with a unit are not tracker numbers. Nor an internal review or ruling
label, in any capitalization: who decided a rule (the owner or the
supervisor, or a lettered decision number), which review round found it (a review
from outside, a lettered reviewer, a release-candidate number, an addendum), a
finding code (a reviewer letter or round and two digits) or a development route
name. A gene symbol such as ``F5`` is not a label. The ``LABEL`` pattern and
its matcher cases below give each form. Released ADR lines
(``tests/data/adr_released.json``) are not read for tracker numbers; they are
read for these labels, which a lock refresh rewords. No tracked test file and no
test function is named after such a label either.
"""

from __future__ import annotations

import ast
import io
import json
import re
import subprocess
import tokenize
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = re.compile(r"(?<![&\w])#\d{3,4}\b")
CSS_PROPERTY = re.compile(
    r"(?:--[\w-]+|[\w-]*(?:color|background|border|fill|stroke|outline))\s*:\s*$"
)
CSS_END = re.compile(r"\s*[;}]")
_NUMBER = r"(?<![\d.,])(?!(?:19|20)\d\d\b)[1-9]\d{2,3}"
# The words that introduce a tracker number. The rule is vocabulary-limited:
# a number after any other word (``MT 9316``, ``June 2026``) is not read.
TRACKER_WORD = (
    r"(?:issues?|prs?|pull requests?|tickets?|rulings?|reviews?|fix(?:es|ed)?|regressions?"
    r"|see|closes?|closed|resolves?|resolved|refs?|bugs?|items?|follow-?ups?)"
)
# A number followed by one of these is a count, not a tracker number.
UNIT = (
    r"(?:bp|kb|mb|calls?|rows?|records?|lines?|rsids?|alleles?|bytes?|files?"
    r"|sites?|variants?|samples?|alts?|genomes?|entries|findings?|ms|seconds?)"
)
BARE_NUMBER = re.compile(
    r"\((?:[^()]*?[,;]\s+)?" + _NUMBER + r"(?=\s*\)|[,;]\s|\s+(?:R\d|review|indels?|SUP|Q\d)\b)"
    r"|(?i:\b"
    + TRACKER_WORD
    + r"\b)[,:]?\s+#?"
    + _NUMBER
    + r"\b(?![-\d])(?!(?i:\s+"
    + UNIT
    + r")\b)"
)
LABEL = re.compile(
    r"\bSUP\b|(?i:\bowner ruling\b|\breview R\d+\b|\bruling Q\d+\b)|\(Q\d+\)|,\s*Q\d+\)"
    r"|(?i:\bowner(?:'s)? (?:decision|decided|order|ruled|rules?|ruling)s?\b)"
    r"|(?i:\bthe owner's\b(?! (?:decision|decided|order|ruled|rules?|ruling)s?\b))"
    r"|(?i:\bowner[- ]run\b)"
    r"|(?i:\bsupervisor rulings?\b|\bdecision D\d+\b|\boutside review(?:er|s)?\b)"
    r"|(?i:(?:\b|(?<=\d))rc\d+[a-z]?\b|\broute[- ]s\b|\baddendum \d+\b)"
    r"|(?i:\breview(?:er)?s?'?s?) [A-C]\b(?!-)"
    r"|\b[A-Z]-\d\d[a-z]?\b|\bR\d+b?-\d\d\b|\bD\d\b"
)
# A tracked test file, or a test function, named after a review round, a finding code or a
# route label.
LABEL_FILE = re.compile(r"(?:^|_)(?:rc\d+[a-z]?|route_s|outside_review|addendum)(?:_|\.py$)")
LABEL_TEST = re.compile(r"^test_(?:r\d+b?(?:_\d+[a-z]?)?|[a-c]\d\d[a-z]?)_")
SKIP_DIRS = {".git", ".venv", "venv", "build", "dist", "node_modules", "__pycache__"}


def references(line: str) -> list[str]:
    """The tracker references on ``line``, leaving out CSS colour values."""
    return [
        m.group()
        for m in REFERENCE.finditer(line)
        if not (CSS_PROPERTY.search(line[: m.start()]) and CSS_END.match(line, m.end()))
    ]


def _tracked_files() -> list[Path]:
    try:
        out = subprocess.run(
            ["git", "-C", str(ROOT), "ls-files", "-z"], capture_output=True, check=True
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        return [
            p
            for p in ROOT.rglob("*")
            if p.is_file() and not SKIP_DIRS.intersection(p.relative_to(ROOT).parts)
        ]
    return [ROOT / name for name in out.decode().split("\0") if name]


def bare_references(line: str) -> list[str]:
    """The bare tracker numbers and internal labels on ``line``."""
    return [m.group() for m in BARE_NUMBER.finditer(line)] + [
        m.group() for m in LABEL.finditer(line)
    ]


def _python_text(text: str) -> list[tuple[int, str]]:
    """The comment and docstring lines of Python source ``text``, numbered."""
    lines = [
        (token.start[0], token.string)
        for token in tokenize.generate_tokens(io.StringIO(text).readline)
        if token.type == tokenize.COMMENT
    ]
    for node in ast.walk(ast.parse(text)):
        if (
            isinstance(node, ast.Expr)
            and isinstance(node.value, ast.Constant)
            and isinstance(node.value.value, str)
        ):
            lines += [
                (node.lineno + i, line) for i, line in enumerate(node.value.value.splitlines())
            ]
    return lines


def _released_adr_lines() -> dict[str, int]:
    lock = json.loads((ROOT / "tests/data/adr_released.json").read_text(encoding="utf-8"))
    return {f"docs/adr/{name}": entry["lines"] for name, entry in lock["files"].items()}


def _published_prose(
    root: Path = ROOT,
    files: list[Path] | None = None,
    released: dict[str, int] | None = None,
) -> list[tuple[str, int, str]]:
    """Comments and docstrings under allelix/ and tests/, docs/ text and TOML comments, numbered.

    ``files`` and ``released`` default to the repository's tracked files and
    its ADR lock; a test passes its own. A TOML file gives only its comments:
    its keys and string values (dependency pins among them) are not prose.
    """
    if released is None:
        released = _released_adr_lines()
    out = []
    for path in _tracked_files() if files is None else files:
        name = path.relative_to(root).as_posix()
        if name.startswith(("allelix/", "tests/")) and path.suffix == ".py":
            text = path.read_text(encoding="utf-8")
            out += [(name, number, line) for number, line in _python_text(text)]
        elif name.startswith("docs/") and path.suffix in {".md", ".rst", ".txt"}:
            lines = path.read_text(encoding="utf-8").splitlines()
            start = released.get(name, 0)
            out += [(name, number, line) for number, line in enumerate(lines, 1) if number > start]
        elif path.suffix == ".toml":
            text = path.read_text(encoding="utf-8")
            out += [(name, number, line) for number, line in _toml_comments(text)]
    return out


def _toml_comments(text: str) -> list[tuple[int, str]]:
    """The comments of TOML ``text``, numbered: each ``#`` outside a string, to the line's end.

    Strings are read as TOML writes them. A basic string (one double quote) and a
    multi-line basic string (three) honour backslash escapes; a literal string
    (one single quote) and a multi-line literal string (three) have none. A
    multi-line string runs across lines and closes on a run of three to five of
    its quotes, the one or two beyond three belonging to the value, so the whole
    run is consumed.
    """
    out = []
    multi = None  # the open multi-line delimiter, kept across lines
    for number, line in enumerate(text.splitlines(), 1):
        i, quote = 0, None
        while i < len(line):
            ch = line[i]
            if multi:
                if ch == "\\" and multi == '"""':
                    i += 2
                elif line.startswith(multi, i):
                    while i < len(line) and line[i] == multi[0]:
                        i += 1
                    multi = None
                else:
                    i += 1
                continue
            if quote:
                if ch == "\\" and quote == '"':
                    i += 2
                    continue
                if ch == quote:
                    quote = None
            elif line.startswith(('"""', "'''"), i):
                multi = line[i : i + 3]
                i += 3
                continue
            elif ch in "\"'":
                quote = ch
            elif ch == "#":
                out.append((number, line[i + 1 :]))
                break
            i += 1
    return out


def _wrapped_hits(prose: list[tuple[str, int, str]]) -> list[tuple[str, int, str]]:
    """Bare numbers in a parenthesis that a line break splits, as ``(name, line, match)``.

    A comment or docstring line that leaves a ``(`` open is read with the next
    line of the same file, without its ``#``: ``(``rsid_views``,`` then
    ``643).``. Only a match that spans the break is reported, at the second
    line; a match within one line is already read there.
    """
    by_file: dict[str, dict[int, str]] = {}
    for name, number, line in prose:
        by_file.setdefault(name, {})[number] = line
    out = []
    for name, lines in by_file.items():
        for number, line in sorted(lines.items()):
            following = lines.get(number + 1)
            if following is None or line.count("(") <= line.count(")"):
                continue
            first = line.rstrip()
            joined = first + " " + following.strip().lstrip("#").strip()
            out += [
                (name, number + 1, m.group())
                for m in BARE_NUMBER.finditer(joined)
                if m.start() < len(first) < m.end()
            ]
    return out


def _prose_hits(
    root: Path = ROOT,
    files: list[Path] | None = None,
    released: dict[str, int] | None = None,
) -> list[str]:
    """Every bare tracker number and label in the published prose, as ``name:line: match``.

    Bare numbers are not read in released ADR lines; labels are read there too.
    """
    prose = _published_prose(root, files, released)
    hits = [
        f"{name}:{number}: {m.group()}"
        for name, number, line in prose
        for m in BARE_NUMBER.finditer(line)
    ]
    hits += [f"{name}:{number}: {match}" for name, number, match in _wrapped_hits(prose)]
    hits += [
        f"{name}:{number}: {m.group()}"
        for name, number, line in _published_prose(root, files, {})
        for m in LABEL.finditer(line)
    ]
    return hits


@pytest.mark.parametrize(
    ("line", "found"),
    [
        ("each ALT named on its own (" + "643).", ["(" + "643"]),
        ("split sites (" + "643, indels).", ["(" + "643"]),
        ("kept (" + "643 review R1).", ["(" + "643", "review R1"]),
        ("as read (owner ruling, " + "649).", ["(owner ruling, " + "649", "owner ruling"]),
        ("console (" + "650, Q4).", ["(" + "650", ", Q4)"]),
        ("per binding (" + "643 R1, ADR-0063).", ["(" + "643"]),
        ("see issue " + "645 for the", ["issue " + "645"]),
        ("named by position (Q2).", ["(Q2)"]),
        ("the bump (2.8; " + "SUP" + " ruling).", ["SUP"]),
        ("a count (16,569) and (960,613 calls)", []),
        ("released (2026-11-03) and (GWAS Catalog, 2025)", []),
        ("Supervisor ruling, 2026-10-30.", ["Supervisor ruling"]),
        ("(358 of 990) and (1000 Genomes)", []),
        ("ADR-0063, rs1234 and 2.8", []),
        ("Minimac (IMPUTED, TYPED, R2) fields", []),
        ("permission bits (0777)", []),
        ("fix " + "643 for the pair", ["fix " + "643"]),
        ("a regression " + "645 test", ["regression " + "645"]),
        ("see " + "649.", ["see " + "649"]),
        ("Closes " + "650; refs " + "651", ["Closes " + "650", "refs " + "651"]),
        ("as in Review R1 and Owner Ruling", ["Review R1", "Owner Ruling"]),
        ("RULING Q4 applies", ["RULING Q4"]),
        ("see 100 bp either side; fix 500 rsIDs", []),
        ("see 2026-10-30 and see 1000 Genomes", []),
        ("one call (owner decision D1, 2.7.1).", ["owner decision", "D1"]),
        ("as amended (decision D5)", ["decision D5"]),
        ("as the Owner Decision said", ["Owner Decision"]),
        ("The owner's rule is no extra downloads", ["owner's rule"]),
        ("the owner ruled (D4)", ["owner ruled", "D4"]),
        ("files (supervisor rulings): and N-02", ["supervisor rulings", "N-02"]),
        ("the file owner process, AncestryDNA V2 chips", []),
        ("below 1 names no base (2.7.1, the owner's int64 limit).", ["the owner's"]),
        ("follow The Owner's exact-pair rule", ["The Owner's"]),
        ("with the owner-run FULL Mac battery, an owner run", ["owner-run", "owner run"]),
        ("readable by their owner alone; each owner removes its entries", []),
        ("found by the outside review of RC3.", ["outside review", "RC3"]),
        ("Outside reviewer A's case", ["Outside reviewer"]),
        ("as Reviewer B's case shows", ["Reviewer B"]),
        ("a review a call needs, reviewers can", []),
        ("fails on rc1 and RC3b", ["rc1", "RC3b"]),
        ("as 2.6.3rc1 wrote it", ["rc1"]),
        ("the discarded Route-S halves (Route S)", ["Route-S", "Route S"]),
        ("Addendum 1: rsID compatibility", ["Addendum 1"]),
        ("B-01, A-01b and R4-05", ["B-01", "A-01b", "R4-05"]),
        ("review B and reviewers' shapes", ["review B"]),
        ("F5 rs6025, MTHFR/F2/F5 and the D/I call", []),
        ("RCV000012345, rCRS, ARC1 and HLA-B*57:01", []),
        ("chr1:A-1 and a B-cell line", []),
    ],
)
def test_bare_reference_matcher(line: str, found: list[str]) -> None:
    assert bare_references(line) == found


def test_only_comments_and_docstrings_are_python_prose() -> None:
    source = (
        '"""Module docstring (' + '643)."""\n'
        "ROWS = range(1000)\n"
        'SQL = "INSERT INTO t VALUES (' + "643, 'A')\"\n"
        "def f(limit=(" + "900)):  # a comment (" + "645)\n"
        '    """Function docstring, issue ' + '650."""\n'
        "    return limit\n"
    )
    found = [(n, ref) for n, line in _python_text(source) for ref in bare_references(line)]
    assert sorted(found) == [(1, "(" + "643"), (4, "(" + "645"), (5, "issue " + "650")]


def test_released_adr_lines_are_not_read(tmp_path: Path) -> None:
    adr = tmp_path / "docs" / "adr"
    adr.mkdir(parents=True)
    amended = adr / "0001-amended.md"
    amended.write_text(
        "released one\nreleased two\nreleased three\nappended four\nappended five\n"
    )
    locked = adr / "0002-locked.md"
    locked.write_text("released one\nreleased two\n")
    released = {"docs/adr/0001-amended.md": 3, "docs/adr/0002-locked.md": 2}
    read = _published_prose(tmp_path, [amended, locked], released)
    assert read == [
        ("docs/adr/0001-amended.md", 4, "appended four"),
        ("docs/adr/0001-amended.md", 5, "appended five"),
    ], "exactly the appended lines are read; a fully locked ADR gives no prose"


def test_the_repository_lock_is_honoured() -> None:
    released = _released_adr_lines()
    safety = "docs/adr/0056-input-output-file-safety.md"
    assert released[safety] >= 29, "the released permission-bits line is locked"
    assert not [n for name, n, _ in _published_prose() if name == safety and n <= released[safety]]


def test_a_label_in_a_locked_adr_prefix_is_reported_and_a_bare_number_is_not(
    tmp_path: Path,
) -> None:
    adr = tmp_path / "docs" / "adr"
    adr.mkdir(parents=True)
    path = adr / "0001-locked.md"
    path.write_text(
        "## Amendment 2.7.0 RC2 (2026-11-10): released\n"
        "kept as read (" + "643).\n"
        "appended (" + "645).\n"
    )
    hits = _prose_hits(tmp_path, [path], {"docs/adr/0001-locked.md": 2})
    assert hits == [
        "docs/adr/0001-locked.md:3: (" + "645",
        "docs/adr/0001-locked.md:1: RC2",
    ], "the locked bare number is exempt; the locked label and the appended number are not"


def test_toml_comments_are_prose_and_its_strings_are_not(tmp_path: Path) -> None:
    path = tmp_path / "pyproject.toml"
    path.write_text(
        "# The outside review, committed unchanged.\n"
        'dependencies = ["rc1-tools>=1.0", "pkg # RC3"]  # kept as reviewer B wrote it\n'
        'notes = """\n# RC2 inside a multi-line string\n"""\n'
        "name = 'a#b'\n"
    )
    assert _toml_comments(path.read_text()) == [
        (1, " The outside review, committed unchanged."),
        (2, " kept as reviewer B wrote it"),
    ]
    assert _prose_hits(tmp_path, [path], {}) == [
        "pyproject.toml:1: outside review",
        "pyproject.toml:2: reviewer B",
    ]


@pytest.mark.parametrize(
    ("text", "comments"),
    [
        ('a = """text"""" # four\n', [(1, " four")]),
        ('a = """text""""" # five\n', [(1, " five")]),
        ("a = '''text'''' # four\n", [(1, " four")]),
        ("a = '''text''''' # five\n", [(1, " five")]),
        (
            'a = """text \\""" # still the value\nrest of it""" # after\n',
            [(2, " after")],
        ),
        ("a = '''text \\''' # after\n", [(1, " after")]),
        ('a = """\n# a value line\n"""\n# a comment\n', [(4, " a comment")]),
        ('a = "x \\" # still" # after\n', [(1, " after")]),
        ('a = """""" # empty\n', [(1, " empty")]),
    ],
)
def test_toml_multi_line_strings_close_on_their_whole_quote_run(
    text: str, comments: list[tuple[int, str]]
) -> None:
    assert _toml_comments(text) == comments


def test_a_label_after_a_closing_quote_run_is_read_and_one_inside_is_not(tmp_path: Path) -> None:
    path = tmp_path / "pyproject.toml"
    path.write_text(
        'notes = """text"""" # RC2\nmore = """text \\""" # RC3 still inside\nrest"""\n'
    )
    assert _prose_hits(tmp_path, [path], {}) == ["pyproject.toml:1: RC2"]


def test_no_bare_tracker_number_or_label_in_published_prose() -> None:
    hits = _prose_hits()
    assert not hits, "\n".join(hits)


@pytest.mark.parametrize(
    ("name", "label"),
    [
        ("tests/test_outside_review_rc1_b.py", True),
        ("tests/test_rc3_array_zero_position.py", True),
        ("tests/rc3_verification_helpers.py", True),
        ("tests/test_route_s_call_counts.py", True),
        ("tests/test_split_site_addendum_ids_and_counts.py", True),
        ("tests/test_numeric_chromosome_rc1_review.py", True),
        ("tests/test_split_site_28_helpers.py", False),
        ("tests/reports/test_review_stars.py", False),
        ("tests/test_arc1_source.py", False),
    ],
)
def test_label_file_matcher(name: str, label: bool) -> None:
    assert bool(LABEL_FILE.search(name.rsplit("/", 1)[-1])) is label


@pytest.mark.parametrize(
    ("name", "label"),
    [
        ("test_r1_01b_gnomad_ref_lets_another_rsids_row_match", True),
        ("test_r04_freshness_helpers_never_raise", True),
        ("test_r3b_01_slack_call_is_said_to_be_covered", True),
        ("test_b01_rollup_count_lines_count_sites", True),
        ("test_a02_par_contig_length_does_not_refuse", True),
        ("test_r1_lone_hom_ref_record_keeps_its_reference_finding", True),
        ("test_rsid_rows_are_read", False),
        ("test_a_call_is_kept", False),
        ("test_b_allele_frequency", False),
    ],
)
def test_label_test_name_matcher(name: str, label: bool) -> None:
    assert bool(LABEL_TEST.match(name)) is label


def test_no_test_file_or_test_named_after_a_label() -> None:
    hits = []
    for path in _tracked_files():
        name = path.relative_to(ROOT).as_posix()
        if not name.startswith("tests/") or path.suffix != ".py":
            continue
        if LABEL_FILE.search(path.name):
            hits.append(name)
        tree = ast.parse(path.read_text(encoding="utf-8"))
        hits += [
            f"{name}:{node.lineno}: {node.name}"
            for node in ast.walk(tree)
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
            and LABEL_TEST.match(node.name)
        ]
    assert not hits, "\n".join(hits)


@pytest.mark.parametrize(
    ("line", "found"),
    [
        (f"named in the report (ADR-0051, #{1234}).", [f"#{1234}"]),
        (f"# #{567}: a comment", [f"#{567}"]),
        (f"Issue: #{476}", [f"#{476}"]),
        (f"Naming: see #{477}; then", [f"#{477}"]),
        (f"--border: #{476} in prose", [f"#{476}"]),
        ("  --border: #333;", []),
        ("a { color: #333 }", []),
        ("color: #0066cc;", []),
        ("&#8217; is an apostrophe", []),
        ("rs1234 and chr1:#", []),
    ],
)
def test_reference_matcher(line: str, found: list[str]) -> None:
    assert references(line) == found


def test_no_tracker_reference_in_tracked_text() -> None:
    hits = []
    for path in _tracked_files():
        try:
            text = path.read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue
        for number, line in enumerate(text.splitlines(), 1):
            hits += [f"{path.relative_to(ROOT)}:{number}: {ref}" for ref in references(line)]
    assert not hits, "\n".join(hits)


@pytest.mark.parametrize(
    ("lines", "found"),
    [
        (
            ["    # ALTs, for the sources (``split_site.rsid_views``,", "    # " + "643). Never"],
            [("f.py", 2, "(``split_site.rsid_views``, " + "643")],
        ),
        (["    # a cap (at most", "    # 200). Never"], []),
        (["    # a count (two lines,", "    # 300 calls). Never"], []),
        (["    # one line (``x``, " + "643) done", "    # next"], []),
    ],
)
def test_a_parenthesis_split_by_a_line_break_is_read_whole(lines, found):
    prose = [("f.py", i, line) for i, line in enumerate(lines, 1)]
    assert _wrapped_hits(prose) == found
