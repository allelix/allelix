# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Contract tests for ``allelix schema`` and ``--progress-json`` NDJSON streams."""

from __future__ import annotations

import json
import sqlite3
from datetime import datetime
from io import StringIO
from typing import TYPE_CHECKING, Any

import pytest
from click.testing import CliRunner

from allelix.annotators.clinvar import clinvar_record_name
from allelix.cli import main
from allelix.cli._progress import ProgressEmitter, progress_json_context
from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
from allelix.databases.schema import CLINVAR_SCHEMA
from allelix.reports.json_report import SCHEMA_VERSION

if TYPE_CHECKING:
    from pathlib import Path


def _matches_type(value: Any, expected: str) -> bool:
    if expected == "null":
        return value is None
    if expected == "boolean":
        return isinstance(value, bool)
    if expected == "integer":
        return isinstance(value, int) and not isinstance(value, bool)
    if expected == "number":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if expected == "string":
        return isinstance(value, str)
    if expected == "array":
        return isinstance(value, list)
    if expected == "object":
        return isinstance(value, dict)
    msg = f"Unsupported JSON Schema type {expected!r}"
    raise AssertionError(msg)


def _validate_schema(instance: Any, schema: dict[str, Any], path: str = "$") -> None:
    """Zero-dependency Draft 2020-12 validator for packaged Allelix schemas."""
    if "const" in schema:
        assert instance == schema["const"], (
            f"{path}: expected {schema['const']!r}, got {instance!r}"
        )
    if "enum" in schema:
        assert instance in schema["enum"], f"{path}: {instance!r} not in {schema['enum']!r}"
    if "type" in schema:
        types = schema["type"] if isinstance(schema["type"], list) else [schema["type"]]
        assert any(_matches_type(instance, t) for t in types), (
            f"{path}: {instance!r} does not match type {types!r}"
        )
    if instance is None:
        return
    if isinstance(instance, (int, float)) and not isinstance(instance, bool):
        if "minimum" in schema:
            assert instance >= schema["minimum"], f"{path}: {instance} < {schema['minimum']}"
        if "maximum" in schema:
            assert instance <= schema["maximum"], f"{path}: {instance} > {schema['maximum']}"
    if isinstance(instance, str) and schema.get("format") == "date-time":
        datetime.fromisoformat(instance.replace("Z", "+00:00"))
    if isinstance(instance, list):
        if "minItems" in schema:
            assert len(instance) >= schema["minItems"], (
                f"{path}: len({len(instance)}) < minItems {schema['minItems']}"
            )
        if "items" in schema:
            for i, item in enumerate(instance):
                _validate_schema(item, schema["items"], f"{path}[{i}]")
    if isinstance(instance, dict):
        props = schema.get("properties", {})
        for req in schema.get("required", ()):
            assert req in instance, f"{path}: missing required key {req!r}"
        addl = schema.get("additionalProperties", True)
        for key, val in instance.items():
            if key in props:
                _validate_schema(val, props[key], f"{path}.{key}")
            elif addl is False:
                raise AssertionError(f"{path}: unexpected additional property {key!r}")
            elif isinstance(addl, dict):
                _validate_schema(val, addl, f"{path}.{key}")


def _seed_clinvar_dbs(data_dir: Path) -> None:
    for build, pos1, pos2 in (("GRCh37", 41209079, 41244000), ("GRCh38", 43057062, 43091434)):
        db = data_dir / f"clinvar.{build}.sqlite"
        conn = sqlite3.connect(db)
        conn.executescript(CLINVAR_SCHEMA)
        conn.execute(
            "INSERT INTO database_versions "
            "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (
                clinvar_record_name(build),
                "https://example.org/clinvar",
                "2026-01-01",
                "2026-01-01T00:00:00Z",
                2,
                f"iv:{CLINVAR_INTERPRETER_VERSION}",
            ),
        )
        conn.executemany(
            "INSERT INTO clinvar_variants "
            "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
            "review_status, aggregate_review_status, allele_id, aggregate) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                (
                    "rs1001",
                    "17",
                    pos1,
                    "A",
                    "G",
                    "Pathogenic",
                    "Hereditary breast cancer",
                    "BRCA1",
                    "criteria provided, multiple submitters, no conflicts",
                    "criteria provided, multiple submitters, no conflicts",
                    "1001",
                    "Pathogenic",
                ),
                (
                    "rs1002",
                    "17",
                    pos2,
                    "C",
                    "T",
                    "Likely pathogenic",
                    "Hereditary breast cancer",
                    "BRCA1",
                    "criteria provided, multiple submitters, no conflicts",
                    "criteria provided, multiple submitters, no conflicts",
                    "1002",
                    "Likely pathogenic",
                ),
            ],
        )
        conn.commit()
        conn.close()


def test_schema_command_outputs_valid_report_and_progress_schemas() -> None:
    runner = CliRunner()
    res_report = runner.invoke(main, ["schema"])
    assert res_report.exit_code == 0, res_report.output
    report_schema = json.loads(res_report.output)
    assert report_schema["properties"]["schema_version"]["const"] == SCHEMA_VERSION == "18"
    assert "same_gene_het_groups" in report_schema["properties"]

    res_prog = runner.invoke(main, ["schema", "--progress-events"])
    assert res_prog.exit_code == 0, res_prog.output
    prog_schema = json.loads(res_prog.output)
    assert prog_schema["properties"]["event"]["const"] == "stage"
    assert set(prog_schema["properties"]["stage"]["enum"]) == {
        "parse",
        "annotate",
        "report",
        "db_download",
        "db_build",
    }


def test_real_generated_json_reports_validate_against_packaged_schema(tmp_path: Path) -> None:
    runner = CliRunner()
    report_schema = json.loads(runner.invoke(main, ["schema"]).output)
    progress_schema = json.loads(runner.invoke(main, ["schema", "--progress-events"]).output)

    data_dir = tmp_path / "cache"
    data_dir.mkdir()
    _seed_clinvar_dbs(data_dir)

    # 1. Phased VCF + --panel acmg-sf + --progress-json
    vcf = tmp_path / "sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "17\t43057062\trs1001\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:43057062\n"
        "17\t43091434\trs1002\tC\tT\t50\tPASS\t.\tGT:PS\t1|0:43057062\n",
        encoding="utf-8",
    )
    vcf_json = tmp_path / "vcf_report.json"
    res = runner.invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--build",
            "GRCh38",
            "--panel",
            "acmg-sf",
            "--progress-json",
            "--no-update",
            "--no-gnomad",
            "--no-alphamissense",
            "--no-cadd",
            "--data-dir",
            str(data_dir),
            "--output",
            str(vcf_json),
        ],
    )
    assert res.exit_code == 0, res.output
    vcf_payload = json.loads(vcf_json.read_text(encoding="utf-8"))
    _validate_schema(vcf_payload, report_schema)
    assert vcf_payload["same_gene_het_groups"][0]["phase_status"] == "in_trans"

    # Verify every stderr line is valid NDJSON conforming to progress_events_schema_v1.json
    stderr_lines = [line for line in res.stderr.splitlines() if line.strip()]
    assert stderr_lines, "Expected NDJSON progress lines on stderr"
    events = [json.loads(line) for line in stderr_lines]
    for ev in events:
        _validate_schema(ev, progress_schema)
    stages_seen = {ev["stage"] for ev in events}
    assert {"parse", "annotate", "report"} <= stages_seen
    # File-output analyze under --progress-json keeps stdout empty.
    assert res.stdout == ""

    # 2. Array input + --diff against baseline report
    arr = tmp_path / "genome_23andme.txt"
    arr.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "rs1001\t17\t41209079\tAG\n"
        "rs1002\t17\t41244000\tCT\n",
        encoding="utf-8",
    )
    arr_json = tmp_path / "arr_report.json"
    res2 = runner.invoke(
        main,
        [
            "analyze",
            str(arr),
            "--build",
            "GRCh37",
            "--diff",
            str(vcf_json),
            "--no-update",
            "--no-gnomad",
            "--no-alphamissense",
            "--no-cadd",
            "--data-dir",
            str(data_dir),
            "--output",
            str(arr_json),
        ],
    )
    assert res2.exit_code == 0, res2.output
    arr_payload = json.loads(arr_json.read_text(encoding="utf-8"))
    _validate_schema(arr_payload, report_schema)
    assert "diff" in arr_payload


def test_progress_json_on_stats_and_error_emits_pure_ndjson(tmp_path: Path) -> None:
    runner = CliRunner()
    progress_schema = json.loads(runner.invoke(main, ["schema", "--progress-events"]).output)

    # Valid stats run with --progress-json
    arr = tmp_path / "genome.txt"
    arr.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "rs1801133\t1\t11856378\tAG\n",
        encoding="utf-8",
    )
    res_ok = runner.invoke(
        main,
        ["stats", str(arr), "--progress-json", "--data-dir", str(tmp_path)],
    )
    assert res_ok.exit_code == 0, res_ok.output
    ok_events = [json.loads(line) for line in res_ok.stderr.splitlines() if line.strip()]
    assert ok_events
    for ev in ok_events:
        _validate_schema(ev, progress_schema)
    assert any(ev["stage"] == "parse" and ev["status"] == "done" for ev in ok_events)

    # Error path: unrecognized input under analyze --progress-json emits status:"error" JSON only
    bad = tmp_path / "bad.csv"
    bad.write_text("col1,col2\n1,2\n", encoding="utf-8")
    res_err = runner.invoke(
        main,
        [
            "analyze",
            str(bad),
            "--progress-json",
            "--no-update",
            "--data-dir",
            str(tmp_path),
        ],
    )
    assert res_err.exit_code != 0
    err_lines = [line for line in res_err.stderr.splitlines() if line.strip()]
    assert err_lines
    err_events = [json.loads(line) for line in err_lines]
    for ev in err_events:
        _validate_schema(ev, progress_schema)
    assert err_events[-1]["status"] == "error"
    assert "doesn't recognise" in err_events[-1]["message"]


def test_progress_emitter_throttles_monotonic_updates() -> None:
    buf = StringIO()
    emitter = ProgressEmitter(stream=buf, min_interval=60.0, record_step=50_000)
    emitter.start("annotate", "starting", total=100)
    for i in range(1, 100):
        emitter.progress("annotate", current=i, total=100)
    emitter.done("annotate", "finished", current=100, total=100)
    lines = [json.loads(line) for line in buf.getvalue().splitlines() if line.strip()]
    # Throttled to just start + done within the 60s interval
    assert [ev["status"] for ev in lines] == ["start", "done"]
    assert lines[0]["percent"] == 0
    assert lines[-1]["percent"] == 100

    with pytest.raises(ValueError, match="Unsupported progress stage"):
        emitter.emit("bogus", "start")
    with pytest.raises(ValueError, match="Unsupported progress status"):
        emitter.emit("parse", "bogus")

    with progress_json_context(False) as inactive:
        assert inactive is None


def test_progress_json_silences_non_parser_allelix_loggers_and_restores(
    capsys: pytest.CaptureFixture[str],
) -> None:
    import logging

    root_pkg = logging.getLogger("allelix")
    prev_propagate = root_pkg.propagate
    buf = StringIO()
    with progress_json_context(True, stream=buf):
        logging.getLogger("allelix.config").warning("noisy config warning")
        logging.getLogger("allelix.databases.manager").warning("noisy db warning")
    captured = capsys.readouterr()
    assert captured.err == ""
    assert buf.getvalue() == ""
    assert root_pkg.propagate is prev_propagate


def test_progress_json_click_usage_error_and_invalid_filter_file_emit_pure_ndjson(
    tmp_path: Path,
) -> None:
    runner = CliRunner()
    progress_schema = json.loads(runner.invoke(main, ["schema", "--progress-events"]).output)

    # 1. Unknown Click option with --progress-json -> pure NDJSON error, exit code 2
    res_opt = runner.invoke(main, ["analyze", "--bogus-flag", "--progress-json"])
    assert res_opt.exit_code == 2
    opt_lines = [line for line in res_opt.stderr.splitlines() if line.strip()]
    assert len(opt_lines) == 1
    opt_ev = json.loads(opt_lines[0])
    _validate_schema(opt_ev, progress_schema)
    assert opt_ev["stage"] == "parse"
    assert opt_ev["status"] == "error"
    assert "Usage:" not in res_opt.stderr

    # 2. Mutually exclusive --panel + --filter-file under --progress-json -> pure NDJSON error
    vcf = tmp_path / "in.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "17\t43057062\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    ff = tmp_path / "genes.txt"
    ff.write_text("BRCA1\n", encoding="utf-8")
    res_excl = runner.invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--panel",
            "acmg-sf",
            "--filter-file",
            str(ff),
            "--progress-json",
            "--no-update",
            "--data-dir",
            str(tmp_path),
        ],
    )
    assert res_excl.exit_code != 0
    excl_lines = [line for line in res_excl.stderr.splitlines() if line.strip()]
    assert excl_lines
    excl_evs = [json.loads(line) for line in excl_lines]
    for ev in excl_evs:
        _validate_schema(ev, progress_schema)
    assert excl_evs[-1]["status"] == "error"
    assert "cannot be used together" in excl_evs[-1]["message"]

    # 3. Unreadable / invalid UTF-8 --filter-file under --progress-json -> pure NDJSON error
    bad_ff = tmp_path / "bad_filter.txt"
    bad_ff.write_bytes(b"\xff\xfe\x00\x01")
    res_ff = runner.invoke(
        main,
        [
            "analyze",
            str(vcf),
            "--filter-file",
            str(bad_ff),
            "--progress-json",
            "--no-update",
            "--data-dir",
            str(tmp_path),
        ],
    )
    assert res_ff.exit_code != 0
    ff_lines = [line for line in res_ff.stderr.splitlines() if line.strip()]
    assert ff_lines
    ff_evs = [json.loads(line) for line in ff_lines]
    for ev in ff_evs:
        _validate_schema(ev, progress_schema)
    assert ff_evs[-1]["status"] == "error"
    assert "Traceback" not in res_ff.stderr


def test_db_update_progress_json_emits_error_on_wal_and_cadd_full_failures(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from allelix.cli import db as db_mod
    from allelix.databases.cache_state import CacheState, CacheStatus

    class _FakeWalAnnotator:
        name = "clinvar"
        requires_download = True
        server_driven_freshness = False

        def __enter__(self) -> _FakeWalAnnotator:
            return self

        def __exit__(self, *_args: object) -> None:
            return None

        def update_supplies_backend(self) -> bool:
            return True

        def cache_status(self) -> CacheStatus:
            return CacheStatus(state=CacheState.WAL, path=tmp_path / "clinvar.GRCh38.sqlite")

    class _FakeCaddFullAnnotator:
        name = "cadd"
        requires_download = True
        server_driven_freshness = False

        def __enter__(self) -> _FakeCaddFullAnnotator:
            return self

        def __exit__(self, *_args: object) -> None:
            return None

        def update_supplies_backend(self) -> bool:
            return False

        def cache_status(self) -> CacheStatus:
            return CacheStatus(state=CacheState.MISSING, path=tmp_path / "cadd_missing.tsv.gz")

    monkeypatch.setattr(
        db_mod,
        "get_annotators",
        lambda *_args, **_kwargs: [_FakeWalAnnotator(), _FakeCaddFullAnnotator()],
    )
    monkeypatch.setattr(db_mod._helpers, "_prepare_caches", lambda *_args, **_kwargs: None)
    runner = CliRunner()
    progress_schema = json.loads(runner.invoke(main, ["schema", "--progress-events"]).output)
    res = runner.invoke(
        main,
        ["db", "update", "--progress-json", "--cadd", "--data-dir", str(tmp_path)],
    )
    assert res.exit_code == 1
    lines = [line for line in res.stderr.splitlines() if line.strip()]
    assert len(lines) == 2
    events = [json.loads(line) for line in lines]
    for ev in events:
        _validate_schema(ev, progress_schema)
        assert ev["stage"] == "db_build"
        assert ev["status"] == "error"
    assert "WAL" in events[0]["message"]
    assert "cadd" in events[1]["message"].lower()
    # db update --progress-json keeps stdout empty.
    assert res.stdout == ""


def test_progress_json_abort_positional_dashdash_stats_warning_and_download_error_stage(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Abort NDJSON, positional --, stats warning accuracy, and db_download error stage."""
    import click

    from allelix.cli import _helpers
    from allelix.databases.manager import download

    runner = CliRunner()
    progress_schema = json.loads(runner.invoke(main, ["schema", "--progress-events"]).output)

    # 1. click.Abort during --progress-json emits single valid NDJSON error on stderr and exits 1
    arr = tmp_path / "sample.txt"
    arr.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "rs1801133\t1\t11856378\tAG\n",
        encoding="utf-8",
    )

    def _raise_abort(*_args: object, **_kwargs: object) -> None:
        raise click.Abort

    monkeypatch.setattr(_helpers, "_run_analysis_command_inner", _raise_abort)
    res_abort = runner.invoke(
        main,
        ["analyze", str(arr), "--progress-json", "--no-update", "--data-dir", str(tmp_path)],
    )
    assert res_abort.exit_code == 1
    abort_lines = [line for line in res_abort.stderr.splitlines() if line.strip()]
    assert len(abort_lines) == 1
    abort_ev = json.loads(abort_lines[0])
    _validate_schema(abort_ev, progress_schema)
    assert abort_ev["status"] == "error"
    assert "Aborted" in abort_ev["message"]

    # 2. Positional `-- --progress-json` must not activate machine mode.
    res_pos = runner.invoke(main, ["stats", "--", "--progress-json"])
    assert res_pos.exit_code != 0
    assert '"event":"stage"' not in res_pos.stderr

    # 3. stats --progress-json with a malformed line omits "see warnings on stderr".
    malformed = tmp_path / "malformed.txt"
    malformed.write_text(
        "# This data file generated by 23andMe at: Mon Jan 01 00:00:00 2026\n"
        "# rsid\tchromosome\tposition\tgenotype\n"
        "rs1801133\t1\tnot_a_pos\tAG\n"
        "rs1801131\t1\t11854476\tTG\n",
        encoding="utf-8",
    )
    res_stats = runner.invoke(
        main, ["stats", str(malformed), "--progress-json", "--data-dir", str(tmp_path)]
    )
    assert res_stats.exit_code == 0, res_stats.output
    assert "see warnings on stderr" not in res_stats.stdout
    for line in res_stats.stderr.splitlines():
        if line.strip():
            _validate_schema(json.loads(line), progress_schema)

    # 4. _run_setup emits stage="db_download" for download failures vs "db_build" for builds.
    class _DownloadFailAnnotator:
        name = "clinvar"

        def setup(self) -> None:
            monkeypatch.setattr(
                "allelix.databases.manager.open_url",
                lambda *_a, **_kw: (_ for _ in ()).throw(OSError("network down")),
            )
            download(
                "https://example.invalid/clinvar.sqlite", tmp_path / "cv.sqlite", retry_delays=()
            )

    class _BuildFailAnnotator:
        name = "gwas"

        def setup(self) -> None:
            raise RuntimeError("corrupt tsv during build")

    dl_buf = StringIO()
    with progress_json_context(True, initial_stage="db_build", stream=dl_buf):
        assert _helpers._run_setup(_DownloadFailAnnotator()) is False  # type: ignore[arg-type]
    dl_events = [json.loads(line) for line in dl_buf.getvalue().splitlines() if line.strip()]
    assert dl_events[-1]["status"] == "error"
    assert dl_events[-1]["stage"] == "db_download"

    build_buf = StringIO()
    with progress_json_context(True, initial_stage="db_build", stream=build_buf):
        assert _helpers._run_setup(_BuildFailAnnotator()) is False  # type: ignore[arg-type]
    build_events = [json.loads(line) for line in build_buf.getvalue().splitlines() if line.strip()]
    assert build_events[-1]["status"] == "error"
    assert build_events[-1]["stage"] == "db_build"


def test_report_schema_v18_rejects_invalid_same_gene_het_and_panel_coverage_structures() -> None:
    """Schema rejects invalid same-gene het groups and incomplete panel_coverage objects."""
    runner = CliRunner()
    schema = json.loads(runner.invoke(main, ["schema"]).output)

    valid_group_variant = {
        "rsid": "rs1",
        "chromosome": "17",
        "position": 100,
        "ref": "A",
        "alt": "G",
        "genotype": "AG",
        "significance": "clinvar_pathogenic",
        "condition": "Cond",
        "review_status": "reviewed by expert panel",
        "magnitude": 9.0,
        "phased": True,
        "phase_set": 7,
        "haplotype": 0,
    }
    valid_group = {
        "gene": "BRCA1",
        "variant_count": 2,
        "phase_status": "in_trans",
        "phase_set": 7,
        "message": "in trans",
        "variants": [valid_group_variant, {**valid_group_variant, "rsid": "rs2", "haplotype": 1}],
    }
    _validate_schema([valid_group], schema["properties"]["same_gene_het_groups"])

    # Invalid: 0-member and 1-member variants list
    for bad_variants in ([], [valid_group_variant]):
        with pytest.raises(AssertionError):
            _validate_schema(
                [{**valid_group, "variants": bad_variants}],
                schema["properties"]["same_gene_het_groups"],
            )

    # Invalid: haplotype = 2
    with pytest.raises(AssertionError):
        _validate_schema(
            [
                {
                    **valid_group,
                    "variants": [valid_group_variant, {**valid_group_variant, "haplotype": 2}],
                }
            ],
            schema["properties"]["same_gene_het_groups"],
        )

    # Valid panel_coverage
    valid_pc = {
        "requested": 1,
        "counts": {"annotated": 1, "typed_no_annotation": 0, "no_call": 0, "not_on_chip": 0},
        "variants": [
            {
                "rsid": "rs1",
                "gene": "BRCA1",
                "state": "annotated",
                "genotype": "AG",
                "annotation_count": 1,
                "reason": None,
            }
        ],
    }
    _validate_schema(valid_pc, schema["properties"]["panel_coverage"])

    # Invalid: panel_coverage missing requested
    with pytest.raises(AssertionError):
        _validate_schema(
            {"counts": valid_pc["counts"], "variants": valid_pc["variants"]},
            schema["properties"]["panel_coverage"],
        )

    # Invalid: panel_coverage with empty variant object
    with pytest.raises(AssertionError):
        _validate_schema(
            {**valid_pc, "variants": [{}]},
            schema["properties"]["panel_coverage"],
        )

    # Invalid: phase_set outside 32-bit VCF range (0..2147483647)
    for bad_ps in (-1, 2147483648):
        with pytest.raises(AssertionError):
            _validate_schema(
                [{**valid_group, "phase_set": bad_ps}],
                schema["properties"]["same_gene_het_groups"],
            )
        with pytest.raises(AssertionError):
            _validate_schema(
                [
                    {
                        **valid_group,
                        "variants": [
                            {**valid_group_variant, "phase_set": bad_ps},
                            {**valid_group_variant, "rsid": "rs2", "haplotype": 1},
                        ],
                    }
                ],
                schema["properties"]["same_gene_het_groups"],
            )


def test_machine_mode_warnings_cadd_license_clinvar_checksum_stage_and_option_arity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Diff/stray warnings, non-interactive CADD refusal, ClinVar checksum stage, option arity."""
    from allelix.annotators.clinvar import ClinVarAnnotator
    from allelix.cli import _helpers
    from allelix.cli import db as db_mod
    from allelix.databases.cache_state import CacheState, CacheStatus

    runner = CliRunner()
    progress_schema = json.loads(runner.invoke(main, ["schema", "--progress-events"]).output)

    # 1. Option arity & group-level `--`:
    # `stats --data-dir --progress-json` treats `--progress-json` as --data-dir value (NOT NDJSON)
    res_val = runner.invoke(main, ["stats", "--data-dir", "--progress-json"])
    assert res_val.exit_code == 2
    assert '"event":"stage"' not in res_val.stderr

    # `-- stats --progress-json --bogus` treats `--` as group-level terminator -> NDJSON error
    res_grp = runner.invoke(main, ["--", "stats", "--progress-json", "--bogus"])
    assert res_grp.exit_code == 2
    grp_lines = [line for line in res_grp.stderr.splitlines() if line.strip()]
    assert len(grp_lines) == 1
    grp_ev = json.loads(grp_lines[0])
    _validate_schema(grp_ev, progress_schema)
    assert grp_ev["status"] == "error"

    # 2. Stray-prefix VCF warning captured despite preflight validate_sample, and diff warning kept
    cache = tmp_path / "cache"
    cache.mkdir()
    _seed_clinvar_dbs(cache)

    vcf_a = tmp_path / "person_a.vcf"
    vcf_a.write_text(
        "XX##fileformat=VCFv4.2\n"
        "##contig=<ID=chr17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "17\t43057062\trs1001\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_a = tmp_path / "a.json"
    res_a = runner.invoke(
        main,
        [
            "analyze",
            str(vcf_a),
            "--build",
            "GRCh38",
            "--progress-json",
            "--no-update",
            "--no-gnomad",
            "--no-alphamissense",
            "--no-cadd",
            "--data-dir",
            str(cache),
            "--output",
            str(out_a),
        ],
    )
    assert res_a.exit_code == 0, res_a.output
    assert res_a.stdout == ""
    a_payload = json.loads(out_a.read_text(encoding="utf-8"))
    assert any(w["code"] == "input_stray_characters" for w in a_payload["report_warnings"])
    a_events = [json.loads(line) for line in res_a.stderr.splitlines() if line.strip()]
    assert any("before the first '#'" in ev["message"] for ev in a_events)

    vcf_b = tmp_path / "person_b.vcf"
    vcf_b.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "17\t43057062\trs1001\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_b = tmp_path / "b.json"
    res_b = runner.invoke(
        main,
        [
            "analyze",
            str(vcf_b),
            "--build",
            "GRCh38",
            "--diff",
            str(out_a),
            "--progress-json",
            "--no-update",
            "--no-gnomad",
            "--no-alphamissense",
            "--no-cadd",
            "--data-dir",
            str(cache),
            "--output",
            str(out_b),
        ],
    )
    assert res_b.exit_code == 0, res_b.output
    assert res_b.stdout == ""
    b_payload = json.loads(out_b.read_text(encoding="utf-8"))
    assert any("two different people or files" in n for n in b_payload["diff"].get("notes", []))
    b_events = [json.loads(line) for line in res_b.stderr.splitlines() if line.strip()]
    for ev in b_events:
        _validate_schema(ev, progress_schema)
    assert any("two different people or files" in ev["message"] for ev in b_events)

    # 3. CADD license under --progress-json fails closed with NDJSON error and zero stdout prompt
    class _FakeCaddAnnotator:
        name = "cadd"
        requires_download = True
        server_driven_freshness = False

        def __enter__(self) -> _FakeCaddAnnotator:
            return self

        def __exit__(self, *_args: object) -> None:
            return None

        def update_supplies_backend(self) -> bool:
            return True

        def is_ready(self) -> bool:
            return False

        def cache_status(self) -> CacheStatus:
            return CacheStatus(state=CacheState.MISSING, path=tmp_path / "cadd.sqlite")

        def setup_destinations(self) -> tuple[Path, ...]:
            return ()

        def setup(self) -> None:
            return None

        def version(self) -> str:
            return "1.7"

    monkeypatch.setattr(db_mod, "get_annotators", lambda *_a, **_kw: [_FakeCaddAnnotator()])
    monkeypatch.setattr(db_mod._helpers, "_prepare_caches", lambda *_a, **_kw: None)
    res_cadd = runner.invoke(
        main, ["db", "update", "--cadd", "--progress-json", "--data-dir", str(tmp_path)]
    )
    assert res_cadd.exit_code == 1
    assert res_cadd.stdout == ""
    cadd_events = [json.loads(line) for line in res_cadd.stderr.splitlines() if line.strip()]
    assert len(cadd_events) == 1
    _validate_schema(cadd_events[0], progress_schema)
    assert cadd_events[0]["stage"] == "db_download"
    assert cadd_events[0]["status"] == "error"
    assert "--accept-cadd-license" in cadd_events[0]["message"]
    assert "comotion.uw.edu" in cadd_events[0]["message"]

    # With --accept-cadd-license, proceeds cleanly without prompting
    res_cadd_ok = runner.invoke(
        main,
        [
            "db",
            "update",
            "--cadd",
            "--accept-cadd-license",
            "--progress-json",
            "--data-dir",
            str(tmp_path),
        ],
    )
    assert res_cadd_ok.exit_code == 0, res_cadd_ok.output
    assert res_cadd_ok.stdout == ""

    # 4. ClinVar remote checksum fetch failure reports stage="db_download" (not "db_build")
    cv = ClinVarAnnotator(tmp_path / "cv_stage", builds=("GRCh38",))
    monkeypatch.setattr(cv, "_fetch_remote_signal_for_tsv", lambda: None)
    cv_buf = StringIO()
    with progress_json_context(True, initial_stage="db_build", stream=cv_buf):
        assert _helpers._run_setup(cv) is False
    cv_events = [json.loads(line) for line in cv_buf.getvalue().splitlines() if line.strip()]
    assert cv_events[-1]["status"] == "error"
    assert cv_events[-1]["stage"] == "db_download"


def test_preflight_stray_notice_survives_sample_error_and_stage_lifecycles_stay_nested(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Preflight stray-prefix notices emit before terminal error, and stages stay nested."""
    import sqlite3

    from allelix.annotators.clinvar import ClinVarAnnotator, clinvar_record_name
    from allelix.databases._versions import CLINVAR_INTERPRETER_VERSION
    from allelix.databases.schema import CLINVAR_SCHEMA
    from allelix.parsers import _helpers as parser_helpers

    monkeypatch.setattr(parser_helpers, "_warned", set())
    two_sample = tmp_path / "stray_two_sample.vcf"
    two_sample.write_text(
        "X##fileformat=VCFv4.2\n"
        "##contig=<ID=17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "17\t43057062\trs80357336\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )
    runner = CliRunner()
    res = runner.invoke(
        main,
        [
            "analyze",
            str(two_sample),
            "--data-dir",
            str(tmp_path),
            "--no-update",
            "--progress-json",
        ],
    )
    assert res.exit_code != 0
    assert res.stdout == ""
    events = [json.loads(line) for line in res.stderr.splitlines() if line.strip()]
    assert events[0]["stage"] == "parse" and events[0]["status"] == "start"
    assert any(
        e["stage"] == "parse"
        and e["status"] == "progress"
        and "character(s) before the first '#'" in e.get("message", "")
        for e in events
    )
    assert events[-1]["stage"] == "parse" and events[-1]["status"] == "error"

    # Build a ready ClinVar cache to test diff sample mismatch, legacy surrogate baseline,
    # and strict start..done stage lifecycles on a successful run.
    data_dir = tmp_path / "cache"
    data_dir.mkdir()
    db = data_dir / "clinvar.GRCh38.sqlite"
    conn = sqlite3.connect(db)
    conn.executescript(CLINVAR_SCHEMA)
    conn.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh38"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            1,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn.execute(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (
            "rs80357336",
            "17",
            43057062,
            "A",
            "G",
            "Pathogenic",
            "Hereditary breast cancer",
            "BRCA1",
            "reviewed by expert panel",
            "reviewed by expert panel",
            "17677",
            "Pathogenic",
        ),
    )
    conn.commit()
    conn.close()

    # Baseline for S1
    base_json = tmp_path / "base_s1.json"
    monkeypatch.setattr(parser_helpers, "_warned", set())
    r_base = runner.invoke(
        main,
        [
            "analyze",
            str(two_sample),
            "--sample",
            "S1",
            "--data-dir",
            str(data_dir),
            "--no-update",
            "--output",
            str(base_json),
        ],
    )
    assert r_base.exit_code == 0, r_base.output

    # Diff same file with S2 -> sample mismatch warning + strict stage lifecycle ordering
    s2_json = tmp_path / "s2_diff.json"
    monkeypatch.setattr(parser_helpers, "_warned", set())
    r_diff = runner.invoke(
        main,
        [
            "analyze",
            str(two_sample),
            "--sample",
            "S2",
            "--data-dir",
            str(data_dir),
            "--no-update",
            "--diff",
            str(base_json),
            "--output",
            str(s2_json),
            "--progress-json",
        ],
    )
    assert r_diff.exit_code == 0, r_diff.output
    assert r_diff.stdout == ""
    diff_payload = json.loads(s2_json.read_text(encoding="utf-8"))
    notes = diff_payload["diff"].get("notes", [])
    assert any("sample S1, not S2" in n for n in notes)

    diff_events = [json.loads(line) for line in r_diff.stderr.splitlines() if line.strip()]
    # Every progress event must fall strictly inside an open start..done lifecycle for its stage
    open_stages: set[str] = set()
    for ev in diff_events:
        st, status = ev["stage"], ev["status"]
        if status == "start":
            open_stages.add(st)
        elif status == "progress":
            assert st in open_stages, f"progress for {st!r} outside start..done: {diff_events}"
        elif status in ("done", "error"):
            assert st in open_stages, f"{status} for {st!r} without open start: {diff_events}"
            open_stages.remove(st)
    assert not open_stages
    assert any(
        e["stage"] == "report"
        and e["status"] == "progress"
        and "sample S1, not S2" in e.get("message", "")
        for e in diff_events
    )

    # Legacy baseline with escaped surrogate \udcff in input.file renders valid UTF-8 HTML diff
    legacy_base = tmp_path / "legacy_surrogate.json"
    legacy_obj = json.loads(base_json.read_text(encoding="utf-8"))
    legacy_obj["input"]["file"] = "legacy_\udcff_name.vcf"
    legacy_base.write_text(json.dumps(legacy_obj, ensure_ascii=True), encoding="utf-8")
    diff_html = tmp_path / "legacy_diff.html"
    r_html = runner.invoke(
        main,
        [
            "analyze",
            str(two_sample),
            "--sample",
            "S1",
            "--data-dir",
            str(data_dir),
            "--no-update",
            "--diff",
            str(legacy_base),
            "--output",
            str(diff_html),
        ],
    )
    assert r_html.exit_code == 0, r_html.output
    html_text = diff_html.read_text(encoding="utf-8")
    assert "legacy_\ufffd_name.vcf" in html_text

    # Ready ClinVar cache with unavailable remote freshness check emits db_download NDJSON
    # Seed GRCh37 too so ClinVarAnnotator(data_dir).is_ready() is True for both builds.
    db37 = data_dir / "clinvar.GRCh37.sqlite"
    conn37 = sqlite3.connect(db37)
    conn37.executescript(CLINVAR_SCHEMA)
    conn37.execute(
        "INSERT INTO database_versions "
        "(name, source_url, version, downloaded_at, record_count, local_version_tag) "
        "VALUES (?, ?, ?, ?, ?, ?)",
        (
            clinvar_record_name("GRCh37"),
            "https://example.org/clinvar",
            "2026-01-01",
            "2026-01-01T00:00:00Z",
            1,
            f"iv:{CLINVAR_INTERPRETER_VERSION}",
        ),
    )
    conn37.execute(
        "INSERT INTO clinvar_variants "
        "(rsid, chromosome, position, ref, alt, clinical_significance, condition, gene, "
        "review_status, aggregate_review_status, allele_id, aggregate) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (
            "rs80357336",
            "17",
            41209079,
            "A",
            "G",
            "Pathogenic",
            "Hereditary breast cancer",
            "BRCA1",
            "reviewed by expert panel",
            "reviewed by expert panel",
            "17677",
            "Pathogenic",
        ),
    )
    conn37.commit()
    conn37.close()

    monkeypatch.setattr(ClinVarAnnotator, "fetch_remote_signal", lambda self: None)
    monkeypatch.setattr(
        ClinVarAnnotator,
        "setup",
        lambda self, **kwargs: pytest.fail("setup() must not run when freshness check fails"),
    )
    r_upd = runner.invoke(
        main,
        [
            "db",
            "update",
            "--only",
            "clinvar",
            "--data-dir",
            str(data_dir),
            "--progress-json",
        ],
    )
    assert r_upd.exit_code == 0, r_upd.output
    assert r_upd.stdout == ""
    upd_events = [json.loads(line) for line in r_upd.stderr.splitlines() if line.strip()]
    assert any(
        e["stage"] == "db_download"
        and e["status"] == "done"
        and "freshness can't be verified" in e.get("message", "")
        and "cache kept" in e.get("message", "")
        for e in upd_events
    )


def test_unsupported_command_does_not_activate_progress_json_error_wrapper() -> None:
    """Commands that do not declare --progress-json (e.g. schema) keep Click human errors."""
    runner = CliRunner()
    res = runner.invoke(main, ["schema", "--progress-json"])
    assert res.exit_code == 2
    assert "No such option" in (res.output + res.stderr)
    assert "--progress-json" in (res.output + res.stderr)
    for line in res.stderr.splitlines():
        if line.strip():
            with pytest.raises(json.JSONDecodeError):
                json.loads(line)


def test_stats_progress_json_single_parse_start_and_preflight_notices(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """stats owns one parse/start stage and delivers stray-prefix notices on fail and pass."""
    from allelix.parsers import _helpers as parser_helpers

    two_sample = tmp_path / "stats_stray_two_sample.vcf"
    two_sample.write_text(
        "X##fileformat=VCFv4.2\n"
        "##contig=<ID=17,length=83257441>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "17\t43057062\trs80357336\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )
    runner = CliRunner()

    # 1. Failing preflight (missing --sample): exactly ONE parse/start -> progress -> error
    monkeypatch.setattr(parser_helpers, "_warned", set())
    res_fail = runner.invoke(main, ["stats", str(two_sample), "--progress-json"])
    assert res_fail.exit_code != 0
    assert res_fail.stdout == ""
    fail_events = [json.loads(line) for line in res_fail.stderr.splitlines() if line.strip()]
    assert [(e["stage"], e["status"]) for e in fail_events] == [
        ("parse", "start"),
        ("parse", "progress"),
        ("parse", "error"),
    ]
    assert "character(s) before the first '#'" in fail_events[1]["message"]

    # 2. Passing preflight (--sample S1): single parse/start, stray-prefix notice emitted once
    monkeypatch.setattr(parser_helpers, "_warned", set())
    res_ok = runner.invoke(main, ["stats", str(two_sample), "--sample", "S1", "--progress-json"])
    assert res_ok.exit_code == 0, res_ok.output
    ok_events = [json.loads(line) for line in res_ok.stderr.splitlines() if line.strip()]
    parse_starts = [e for e in ok_events if e["stage"] == "parse" and e["status"] == "start"]
    assert len(parse_starts) == 1
    stray_events = [
        e
        for e in ok_events
        if e["stage"] == "parse"
        and e["status"] == "progress"
        and "character(s) before the first '#'" in e.get("message", "")
    ]
    assert len(stray_events) == 1
