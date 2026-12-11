"""The upload workflow itself gates the release, without running tests twice.

Static contract: follow required jobs and local scripts before the upload.
This is not a proof of a live GitHub response; the exact implementation and
failure handling must also be reviewed. No API calls or publishing occur here.
"""

import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / ".github/workflows/publish.yml"


def _workflow():
    return yaml.safe_load(WORKFLOW.read_text())


def _gate_steps():
    jobs = _workflow()["jobs"]
    uploads = [
        (name, i)
        for name, job in jobs.items()
        for i, step in enumerate(job.get("steps", []))
        if "pypi-publish@" in step.get("uses", "")
    ]
    assert len(uploads) == 1, "One identifiable PyPI upload must be guarded"
    job_name, index = uploads[0]
    seen = set()
    steps = []

    def ancestors(name):
        if name in seen:
            return
        seen.add(name)
        job = jobs[name]
        assert not job.get("continue-on-error"), "A failed gate must block publishing"
        assert "always()" not in str(job.get("if", "")), "Do not bypass failed required jobs"
        needs = job.get("needs", [])
        for dependency in [needs] if isinstance(needs, str) else needs:
            ancestors(dependency)
        steps.extend(job.get("steps", []) if name != job_name else job["steps"][:index])

    ancestors(job_name)
    upload = jobs[job_name]["steps"][index]
    assert "always()" not in str(upload.get("if", ""))
    return steps


def _gate_text():
    steps = _gate_steps()
    text = yaml.safe_dump(steps)
    # Permit an inline check or a checked-in helper actually called by a step.
    # Resolve references transitively, never scanning unrelated repo scripts.
    seen = set()
    while True:
        paths = set(re.findall(r"(?:\./)?(?:scripts|\.github)/[\w./-]+\.(?:py|sh|js)", text))
        paths -= seen
        if not paths:
            break
        for name in paths:
            seen.add(name)
            path = ROOT / name
            assert path.is_file(), f"Missing release-gate helper: {name}"
            text += "\n" + path.read_text()
    return text


def test_publish_checks_out_the_release_tag_not_the_default_branch():
    checkouts = [s for s in _gate_steps() if s.get("uses", "").startswith("actions/checkout@")]
    assert checkouts, "The checked sources must be the release's tagged sources"
    assert any(
        "github.event.release.tag_name" in str(s.get("with", {}).get("ref", "")) for s in checkouts
    ), "Explicitly check out the release tag being published"


def test_publish_compares_tag_with_pyproject_package_version():
    text = _gate_text()
    assert "pyproject.toml" in text, "Read the version of the package being built"
    assert re.search(r"(?:tag_name|GITHUB_REF|release.tag|RELEASE_TAG)", text)
    assert "version" in text and re.search(r"(?:tomllib|toml|project)", text)
    assert re.search(r"(?:!=|==| -ne | -eq | -n?z |assert )", text)
    assert re.search(r"(?:exit [1-9]|raise |setFailed|sys.exit)", text), (
        "Mismatch must stop upload"
    )


def test_publish_requires_the_ci_workflow_not_any_successful_workflow():
    assert "ci.yml" in _gate_text(), "Require the actual CI workflow, not an unrelated green run"


def test_publish_selects_ci_for_the_tagged_commit():
    text = _gate_text()
    assert re.search(r"(?:head_sha|--commit\b)", text), "CI must belong to the tagged commit"
    assert re.search(r"(?:git rev-parse|GITHUB_SHA|github.sha|target_commitish)", text)


def test_publish_requires_completed_success_and_fails_closed():
    text = _gate_text()
    assert "success" in text and "conclusion" in text, "A queued or failed CI run is not green"
    assert re.search(r"(?:completed|gh run watch|wait_for|waitFor)", text)
    assert re.search(r"(?:exit [1-9]|raise |setFailed|sys.exit)", text)
    assert "|| true" not in text, "A missing/error CI response must not authorize upload"


def test_publish_smokes_the_built_wheel_in_a_clean_venv():
    text = _gate_text()
    assert re.search(r"(?:-m venv|virtualenv)", text), "Install the wheel in a clean environment"
    assert "--system-site-packages" not in text
    assert re.search(r"(?:pip install|pip.*-m| -m pip)", text)
    assert re.search(r"(?:dist/.*whl|\.whl|wheel_path|wheel_file)", text), (
        "Install the built artifact"
    )
    assert not re.search(r"pip install[^\n]*(?: -e | --editable )", text)


def test_publish_checks_installed_wheel_version_before_upload():
    text = _gate_text()
    assert "--version" in text, "The installed wheel must report the release version"
    assert re.search(
        r"(?:bin/allelix|Scripts/allelix|activate|venv_python|venv.*-m allelix)", text
    )
    assert "version" in text and re.search(r"(?:!=|==|assert | -eq | -ne )", text)


def test_publish_does_not_run_the_test_suite_again():
    text = _gate_text()
    assert not re.search(r"(?:\bpytest\b|\btox\b|unittest discover)", text)
    assert not any("/ci.yml" in str(job.get("uses", "")) for job in _workflow()["jobs"].values())


def test_preupload_steps_cannot_ignore_gate_errors():
    for step in _gate_steps():
        assert not step.get("continue-on-error"), step
        assert "always()" not in str(step.get("if", "")), step


def test_ci_and_tag_guard_are_separate_workflows():
    ci = yaml.safe_load((ROOT / ".github/workflows/ci.yml").read_text())
    ci_on = ci.get("on") or ci.get(True) or {}
    ci_push = ci_on.get("push") or {}
    assert "tags" not in ci_push, "ci.yml must not run on version tags (avoids skipped jobs)"
    assert ci_on.get("pull_request", {}).get("branches") == ["main", "dev"]
    assert "lint-and-test" in ci["jobs"]
    assert "version-tag-guard" not in ci["jobs"]

    dep = yaml.safe_load((ROOT / ".github/dependabot.yml").read_text())
    for entry in dep.get("updates", []):
        assert "target-branch" not in entry, "Dependabot should target the repo default branch"

    tag_guard = yaml.safe_load((ROOT / ".github/workflows/tag-guard.yml").read_text())
    tg_on = tag_guard.get("on") or tag_guard.get(True) or {}
    assert tg_on.get("push", {}).get("tags") == ["v*"]
    assert list(tag_guard["jobs"].keys()) == ["version-tag-guard"]


def test_publish_verifies_main_test_legs_and_tag_guard():
    runs = "\n".join(str(step.get("run", "")) for step in _gate_steps())
    assert (
        'check_ci_run "ci.yml" "main" "lint-and-test (3.12)" '
        '"lint-and-test (3.13)" "lint-and-test (3.14)"' in runs
    )
    assert 'check_ci_run "tag-guard.yml" "$TAG" "version-tag-guard"' in runs


def test_homebrew_job_runs_after_pypi_with_least_privilege_and_sha_check():
    wf = _workflow()
    hb = wf["jobs"]["homebrew"]
    needs = hb["needs"]
    assert "publish" in ([needs] if isinstance(needs, str) else needs)
    assert hb.get("permissions") == {}, "Homebrew job must not request repo write permissions"

    sha_pin_re = re.compile(r"^[^@]+@[0-9a-f]{40}$")
    for step in hb["steps"]:
        uses = step.get("uses")
        if uses:
            assert sha_pin_re.match(uses), f"Action not pinned to 40-char SHA: {uses}"
        run_cmd = step.get("run", "")
        assert "${{" not in run_cmd, "Pass GitHub expressions through env:, never inline in run:"

    full_run = "\n".join(str(step.get("run", "")) for step in hb["steps"])
    assert "sha256sum" in full_run
    assert "200" in full_run and "sleep" in full_run
    assert "scripts/render_homebrew_formula.py" in full_run
    assert any(
        "secrets.HOMEBREW_TAP_TOKEN" in str((step.get("env") or {}).get("HOMEBREW_TAP_TOKEN", ""))
        for step in hb["steps"]
    )
    # Hardened workflow security & reliability invariants:
    # 1. Immutable commit SHA checkout (not mutable tag ref).
    hb_checkouts = [s for s in hb["steps"] if s.get("uses", "").startswith("actions/checkout@")]
    assert len(hb_checkouts) == 1
    assert "github.sha" in str(hb_checkouts[0].get("with", {}).get("ref", ""))
    # 2. Canonical PyPI JSON API URL + hardened curl flags on BOTH calls + retryable sdist curl.
    assert "https://pypi.org/pypi/allelix/${VERSION}/json" in full_run
    curl_lines = [ln.strip() for ln in full_run.splitlines() if "curl " in ln]
    assert len(curl_lines) == 2
    for ln in curl_lines:
        assert "--proto '=https'" in ln
        assert "--proto-redir '=https'" in ln
        assert "--location" in ln
        assert "--tlsv1.2" in ln
        assert "--max-time" in ln
    assert (
        "if curl --proto '=https' --proto-redir '=https' --location --tlsv1.2 --fail" in full_run
    )
    assert 'if [ "$ACTUAL_SHA" != "$EXPECTED_SHA" ]; then' in full_run
    # 3. Optional tap token skips push cleanly after rendering formula (never fails PyPI release).
    assert "::notice::HOMEBREW_TAP_TOKEN" in full_run
    # 4. Never embed token in git clone URL; pass auth ephemerally via GIT_CONFIG_COUNT env.
    assert "x-access-token:${HOMEBREW_TAP_TOKEN}@github.com" not in full_run
    assert "GIT_CONFIG_COUNT=1" in full_run
    assert "http.https://github.com/.extraheader" in full_run
    # 5. Stage Formula/allelix.rb BEFORE diffing cached state (fixes first-publish untracked file).
    assert full_run.index("git add Formula/allelix.rb") < full_run.index(
        "git diff --cached --quiet -- Formula/allelix.rb"
    )
    # 6. Hash-pinned packaging install, fail-closed --check-existing-formula BEFORE PyPI
    #    resolution, ruby -c syntax check, and strict token isolation from Python steps.
    assert "pip install --quiet --require-hashes --only-binary=:all:" in full_run
    assert "--hash=sha256:" in full_run
    assert "--check-existing-formula" in full_run
    assert full_run.index("--check-existing-formula") < full_run.index("--resolve-pypi")
    assert "ruby -c " in full_run
    assert "SAME:*" in full_run
    assert "DOWNGRADE:*" in full_run
    for step in hb["steps"]:
        step_run = str(step.get("run", ""))
        step_env = step.get("env") or {}
        if "HOMEBREW_TAP_TOKEN" in step_env:
            assert "python" not in step_run
            assert "render_homebrew_formula.py" not in step_run
        if "render_homebrew_formula.py" in step_run:
            assert "HOMEBREW_TAP_TOKEN" not in step_env


def _load_homebrew_module():
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "render_homebrew_formula", ROOT / "scripts/render_homebrew_formula.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_render_homebrew_formula_core_deps_only_and_rejects_pysam(tmp_path):
    import json

    import pytest

    mod = _load_homebrew_module()

    resources = [
        {
            "name": pkg,
            "url": f"https://files.pythonhosted.org/{pkg}-1.0.tar.gz",
            "sha256": "a" * 64,
        }
        for pkg in (*mod.CORE_RESOURCES, *mod.BUILD_BACKEND_ORDER)
    ]
    res_json = tmp_path / "resources.json"
    res_json.write_text(json.dumps(resources), encoding="utf-8")
    out_rb = tmp_path / "allelix.rb"
    rc = mod.main(
        [
            "--version",
            "3.0.0",
            "--url",
            "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
            "--sha256",
            "b" * 64,
            "--resources-json",
            str(res_json),
            "--output",
            str(out_rb),
        ]
    )
    assert rc == 0
    rb = out_rb.read_text(encoding="utf-8")
    assert "class Allelix < Formula" in rb
    assert "include Language::Python::Virtualenv" in rb
    assert 'depends_on "libyaml"' not in rb
    assert 'depends_on "python@3.12"' in rb
    assert 'license "AGPL-3.0-or-later"' in rb
    assert f'sha256 "{"b" * 64}"' in rb
    assert "build_backends = %w[" in rb
    assert "venv.pip_install resource(name), build_isolation: false" in rb
    assert "venv.pip_install runtime_resources, build_isolation: false" in rb
    assert "venv.pip_install_and_link buildpath, build_isolation: false" in rb
    assert 'ENV["PYYAML_FORCE_CYTHON"] = "0"' in rb
    assert 'ENV["PYYAML_FORCE_LIBYAML"] = "0"' in rb
    assert 'shell_output("#{bin}/allelix --version")' in rb
    assert "pysam" not in rb.lower()
    assert "htslib" not in rb.lower()
    assert 'resource "cython"' not in rb.lower()

    # Verify topological PEP 517 build-backend order:
    order = list(mod.BUILD_BACKEND_ORDER)
    for dep, pkg in (
        ("flit-core", "wheel"),
        ("flit-core", "packaging"),
        ("flit-core", "pathspec"),
        ("setuptools", "setuptools-scm"),
        ("packaging", "setuptools-scm"),
        ("setuptools", "calver"),
        ("setuptools", "pluggy"),
        ("setuptools-scm", "pluggy"),
        ("setuptools", "trove-classifiers"),
        ("calver", "trove-classifiers"),
        ("packaging", "hatchling"),
        ("pathspec", "hatchling"),
        ("pluggy", "hatchling"),
        ("trove-classifiers", "hatchling"),
    ):
        assert order.index(dep) < order.index(pkg), f"{dep} must precede {pkg} in {order}"

    for forbidden in ("pysam", "htslib", "cython"):
        with pytest.raises(ValueError, match="Forbidden"):
            mod.render_formula(
                version="3.0.0",
                sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
                sdist_sha256="b" * 64,
                resources=[
                    {
                        "name": forbidden,
                        "url": f"https://files.pythonhosted.org/{forbidden}-0.22.tar.gz",
                        "sha256": "c" * 64,
                    }
                ],
            )


def test_render_homebrew_formula_runs_cleanly_without_pythonpath(tmp_path):
    """Direct subprocess execution with PYTHONPATH='' imports allelix.databases.manager cleanly."""
    import json
    import os
    import subprocess
    import sys

    mod = _load_homebrew_module()
    res_json = tmp_path / "resources.json"
    res_json.write_text(
        json.dumps(
            [
                {
                    "name": "click",
                    "url": "https://files.pythonhosted.org/click-8.2.0.tar.gz",
                    "sha256": "a" * 64,
                }
            ]
        ),
        encoding="utf-8",
    )
    out_rb = tmp_path / "allelix.rb"
    clean_env = {"PATH": os.environ.get("PATH", ""), "PYTHONPATH": ""}
    proc = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/render_homebrew_formula.py"),
            "--version",
            "3.0.0",
            "--url",
            "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
            "--sha256",
            "b" * 64,
            "--resources-json",
            str(res_json),
            "--output",
            str(out_rb),
        ],
        cwd=str(tmp_path),
        env=clean_env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert out_rb.is_file()
    # Also verify importing allelix.databases.manager via the script's sys.path bootstrap works
    # even when cwd is tmp_path and PYTHONPATH is empty.
    script_path = str(ROOT / "scripts/render_homebrew_formula.py")
    probe = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import importlib.util; "
                f"spec = importlib.util.spec_from_file_location('rhf', {script_path!r}); "
                "m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); "
                "from allelix.databases.manager import open_url; "
                "assert callable(open_url)"
            ),
        ],
        cwd=str(tmp_path),
        env=clean_env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert probe.returncode == 0, probe.stderr
    assert mod.CORE_RESOURCES


def test_render_homebrew_formula_url_validation_and_ruby_escaping():
    import pytest

    mod = _load_homebrew_module()

    bad_urls = [
        "https:///",
        "https://",
        "http://files.pythonhosted.org/pkg-1.0.tar.gz",
        "https://user:pass@files.pythonhosted.org/pkg-1.0.tar.gz",
        "https://files.pythonhosted.org/pkg-1.0.tar.gz#frag",
        'https://files.pythonhosted.org/pkg-"1.0".tar.gz',
        "https://files.pythonhosted.org/pkg-#{system('id')}.tar.gz",
        "https://files.pythonhosted.org/pkg-1.0.tar.gz\n",
        "https://example.org:bad/a.tgz",
        "https://example.org:99999/a.tgz",
        "https://example.org:0/a.tgz",
        "https://example.org/a\x7f.tgz",
    ]
    for bad in bad_urls:
        with pytest.raises(ValueError, match="Invalid HTTPS URL"):
            mod._validate_https_url(bad)

    assert mod._ruby_escape('#{system("id")}\\#@x') == '\\#{system(\\"id\\")}\\\\\\#@x'


def test_homebrew_pep508_marker_evaluation_and_backtracking_resolver(tmp_path, monkeypatch):
    """Standards-compliant packaging markers and backtracking dependency resolution."""
    import io
    import json

    import pytest

    mod = _load_homebrew_module()

    # Parenthesized compound markers, extra !=, python_version in/RHS, platform_machine.
    assert (
        mod.marker_applies_to_homebrew(
            "(sys_platform == 'win32' or os_name == 'nt') and extra == 'test'"
        )
        is False
    )
    assert (
        mod.marker_applies_to_homebrew(
            "(python_version >= '3.10' or sys_platform == 'linux') and extra == 'cadd'"
        )
        is False
    )
    assert mod.marker_applies_to_homebrew('extra != "docs"') is True
    assert mod.marker_applies_to_homebrew('python_version in "3.11, 3.12"') is True
    assert mod.marker_applies_to_homebrew('platform_machine == "arm64"') is True
    assert mod.marker_applies_to_homebrew("'3.10' <= python_version") is True
    assert mod.marker_applies_to_homebrew("sys_platform == 'win32'") is False
    with pytest.raises(ValueError, match="Invalid PEP 508 environment marker"):
        mod.marker_applies_to_homebrew("invalid === marker")

    # Backtracking graph:
    # alpha 2.0 pulls gamma>=2.0 AND conflict-only>=1.0 (which demands beta<1.0, impossible).
    # alpha 1.0 pulls gamma<2.0 (no conflict-only). Resolver MUST backtrack from alpha 2.0,
    # retracting both gamma>=2.0 and conflict-only, and pick alpha 1.0 + beta 1.0 + gamma 1.0.
    def _sdist(pkg: str, ver: str) -> dict:
        return {
            "packagetype": "sdist",
            "url": f"https://files.pythonhosted.org/packages/{pkg}-{ver}.tar.gz",
            "digests": {"sha256": f"{abs(hash((pkg, ver))) % (16**64):064x}"},
            "yanked": False,
            "requires_python": ">=3.10",
        }

    fake_pypi = {
        "https://pypi.org/pypi/alpha/json": {
            "info": {"version": "2.0.0", "requires_dist": ["gamma>=2.0", "conflict-only>=1.0"]},
            "releases": {"2.0.0": [_sdist("alpha", "2.0.0")], "1.0.0": [_sdist("alpha", "1.0.0")]},
        },
        "https://pypi.org/pypi/alpha/1.0.0/json": {
            "info": {"version": "1.0.0", "requires_dist": ["gamma<2.0"]},
        },
        "https://pypi.org/pypi/beta/json": {
            "info": {"version": "1.0.0", "requires_dist": []},
            "releases": {"1.0.0": [_sdist("beta", "1.0.0")]},
        },
        "https://pypi.org/pypi/gamma/json": {
            "info": {"version": "2.0.0", "requires_dist": []},
            "releases": {"2.0.0": [_sdist("gamma", "2.0.0")], "1.0.0": [_sdist("gamma", "1.0.0")]},
        },
        "https://pypi.org/pypi/gamma/1.0.0/json": {
            "info": {"version": "1.0.0", "requires_dist": []},
        },
        "https://pypi.org/pypi/conflict-only/json": {
            "info": {"version": "1.0.0", "requires_dist": ["beta<1.0"]},
            "releases": {"1.0.0": [_sdist("conflict-only", "1.0.0")]},
        },
    }

    def fake_open_url(req, *, timeout=30.0):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        assert url in fake_pypi, f"Unexpected PyPI URL: {url}"
        return io.BytesIO(json.dumps(fake_pypi[url]).encode("utf-8"))

    import allelix.databases.manager as mgr

    monkeypatch.setattr(mgr, "open_url", fake_open_url)
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text(
        '[project]\nname = "allelix"\nversion = "3.0.0"\n'
        'dependencies = ["alpha>=1.0", "beta>=1.0"]\n',
        encoding="utf-8",
    )
    resolved = mod.resolve_pypi_resources(pyproject_path=pyproject, include_build_backends=False)
    by_name = {item["name"]: item["url"] for item in resolved}
    assert set(by_name) == {"alpha", "beta", "gamma"}
    assert by_name["alpha"].endswith("alpha-1.0.0.tar.gz")
    assert by_name["beta"].endswith("beta-1.0.0.tar.gz")
    assert by_name["gamma"].endswith("gamma-1.0.0.tar.gz")
    assert "conflict-only" not in by_name


def test_resolve_pypi_resources_honors_yanked_requires_python_constraints_and_markers(
    tmp_path, monkeypatch
):
    """PyPI resolver filters yanked/incompatible releases, honors version caps & markers."""
    import io
    import json

    mod = _load_homebrew_module()
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text(
        '[project]\nname = "allelix"\nversion = "3.0.0"\ndependencies = ["rich>=13.7"]\n',
        encoding="utf-8",
    )

    def _sdist(pkg: str, ver: str, *, yanked: bool = False, req_py: str = ">=3.8") -> dict:
        return {
            "packagetype": "sdist",
            "url": f"https://files.pythonhosted.org/packages/{pkg}-{ver}.tar.gz",
            "digests": {"sha256": f"{abs(hash((pkg, ver))) % (16**64):064x}"},
            "yanked": yanked,
            "requires_python": req_py,
        }

    fake_pypi = {
        "https://pypi.org/pypi/rich/json": {
            "info": {
                "version": "15.0.0",
                "requires_dist": [
                    "markdown-it-py (>=2.2.0)",
                    "pygments (>=2.13.0,<3.0.0)",
                    'colorama (>=0.4) ; sys_platform == "win32"',
                    'pysam (>=0.22) ; extra == "cadd"',
                ],
            },
            "releases": {
                "15.1.0": [_sdist("rich", "15.1.0", yanked=True)],
                "15.0.0": [_sdist("rich", "15.0.0", req_py=">=3.9")],
            },
        },
        "https://pypi.org/pypi/markdown-it-py/json": {
            "info": {"version": "4.0.0", "requires_dist": ["mdurl~=0.1"]},
            "releases": {
                "4.0.0": [_sdist("markdown-it-py", "4.0.0", req_py=">=3.10")],
                "5.0.0": [_sdist("markdown-it-py", "5.0.0", req_py=">=3.13")],
            },
        },
        "https://pypi.org/pypi/mdurl/json": {
            "info": {"version": "1.0.0", "requires_dist": []},
            "releases": {
                "1.0.0": [_sdist("mdurl", "1.0.0")],
                "0.1.2": [_sdist("mdurl", "0.1.2")],
            },
        },
        "https://pypi.org/pypi/mdurl/0.1.2/json": {
            "info": {"version": "0.1.2", "requires_dist": []},
        },
        "https://pypi.org/pypi/pygments/json": {
            "info": {"version": "3.0.0", "requires_dist": []},
            "releases": {
                "3.0.0": [_sdist("pygments", "3.0.0")],
                "2.19.1": [_sdist("pygments", "2.19.1")],
            },
        },
        "https://pypi.org/pypi/pygments/2.19.1/json": {
            "info": {"version": "2.19.1", "requires_dist": []},
        },
    }

    def fake_open_url(req, *, timeout=30.0):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        assert url in fake_pypi, f"Unexpected PyPI URL: {url}"
        return io.BytesIO(json.dumps(fake_pypi[url]).encode("utf-8"))

    import allelix.databases.manager as mgr

    monkeypatch.setattr(mgr, "open_url", fake_open_url)
    resolved = mod.resolve_pypi_resources(
        pyproject_path=pyproject,
        include_build_backends=False,
    )
    by_name = {item["name"]: item["url"] for item in resolved}
    assert set(by_name) == {"rich", "markdown-it-py", "mdurl", "pygments"}
    assert by_name["rich"].endswith("rich-15.0.0.tar.gz")  # skipped yanked 15.1.0
    assert by_name["markdown-it-py"].endswith("markdown-it-py-4.0.0.tar.gz")  # skipped >=3.13
    assert by_name["pygments"].endswith("pygments-2.19.1.tar.gz")  # respected <3.0.0 cap
    assert by_name["mdurl"].endswith("mdurl-0.1.2.tar.gz")  # respected ~=0.1
    assert "colorama" not in by_name
    assert "pysam" not in by_name

    # Also verify include_build_backends=True resolves every package in BUILD_BACKEND_ORDER.
    for backend in mod.BUILD_BACKEND_ORDER:
        fake_pypi[f"https://pypi.org/pypi/{backend}/json"] = {
            "info": {"version": "1.0.0", "requires_dist": []},
            "releases": {"1.0.0": [_sdist(backend, "1.0.0")]},
        }
    resolved_with_backends = mod.resolve_pypi_resources(
        pyproject_path=pyproject,
        include_build_backends=True,
    )
    backend_names = {item["name"] for item in resolved_with_backends}
    assert set(mod.BUILD_BACKEND_ORDER).issubset(backend_names)
    assert "pysam" not in backend_names and "cython" not in backend_names


def test_homebrew_tap_git_first_publish_noop_and_downgrade_guard(tmp_path):
    """Verify staged first-publish detection, unchanged no-op, and downgrade guard."""
    import subprocess

    mod = _load_homebrew_module()
    tap = tmp_path / "tap"
    tap.mkdir()
    subprocess.run(["git", "init", "-b", "main"], cwd=tap, check=True, capture_output=True)
    subprocess.run(["git", "config", "user.name", "test"], cwd=tap, check=True)
    subprocess.run(["git", "config", "user.email", "test@example.com"], cwd=tap, check=True)
    (tap / "README.md").write_text("# tap\n", encoding="utf-8")
    subprocess.run(["git", "add", "README.md"], cwd=tap, check=True)
    subprocess.run(["git", "commit", "-m", "init"], cwd=tap, check=True, capture_output=True)

    # 1. First publish: untracked Formula/allelix.rb MUST show as staged diff after `git add`.
    formula_path = tap / "Formula" / "allelix.rb"
    formula_path.parent.mkdir()
    rb_v300 = mod.render_formula(
        version="3.0.0",
        sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
        sdist_sha256="a" * 64,
        resources=[],
    )
    formula_path.write_text(rb_v300, encoding="utf-8")
    subprocess.run(["git", "add", "Formula/allelix.rb"], cwd=tap, check=True)
    diff_first = subprocess.run(
        ["git", "diff", "--cached", "--quiet", "--", "Formula/allelix.rb"], cwd=tap
    )
    assert diff_first.returncode == 1, "First publish must detect staged new Formula/allelix.rb"
    subprocess.run(
        ["git", "commit", "-m", "allelix 3.0.0"], cwd=tap, check=True, capture_output=True
    )

    # 2. Identical re-run: `git diff --cached --quiet` returns 0 (clean no-op).
    formula_path.write_text(rb_v300, encoding="utf-8")
    subprocess.run(["git", "add", "Formula/allelix.rb"], cwd=tap, check=True)
    diff_noop = subprocess.run(
        ["git", "diff", "--cached", "--quiet", "--", "Formula/allelix.rb"], cwd=tap
    )
    assert diff_noop.returncode == 0

    # 3. Execute production --check-existing-formula path for missing, upgrade, same,
    # downgrade, single/double quotes, explicit Ruby `version`, and fail-closed unparseable.
    import pytest

    missing_path = tmp_path / "missing_formula.rb"
    assert mod.check_existing_formula(missing_path, "3.0.0") == ("missing", None)
    assert mod.check_existing_formula(formula_path, "3.0.0") == ("same", "3.0.0")
    assert mod.check_existing_formula(formula_path, "3.1.0") == ("upgrade", "3.0.0")
    assert mod.check_existing_formula(formula_path, "2.11.1") == ("downgrade", "3.0.0")

    single_quoted = tmp_path / "single.rb"
    single_quoted.write_text(
        "class Allelix < Formula\n"
        "  url 'https://files.pythonhosted.org/packages/ab/cd/allelix-3.1.0.tar.gz'\n"
        "end\n",
        encoding="utf-8",
    )
    assert mod.check_existing_formula(single_quoted, "3.0.1") == ("downgrade", "3.1.0")

    explicit_ver = tmp_path / "explicit.rb"
    explicit_ver.write_text(
        "class Allelix < Formula\n  version '3.2.0'\n  url 'https://example.org/custom.tgz'\nend\n",
        encoding="utf-8",
    )
    assert mod.check_existing_formula(explicit_ver, "3.2.0") == ("same", "3.2.0")
    assert mod.check_existing_formula(explicit_ver, "3.1.0") == ("downgrade", "3.2.0")

    unparseable = tmp_path / "unparseable.rb"
    unparseable.write_text(
        "class Allelix < Formula\n  desc 'no url or version'\nend\n", encoding="utf-8"
    )
    with pytest.raises(ValueError, match="Cannot determine installed version"):
        mod.check_existing_formula(unparseable, "3.0.0")

    bad_ver = tmp_path / "bad_ver.rb"
    bad_ver.write_text(
        'class Allelix < Formula\n  version "not-a-pep440"\nend\n', encoding="utf-8"
    )
    with pytest.raises(ValueError, match="unparseable version"):
        mod.check_existing_formula(bad_ver, "3.0.0")

    # Verify CLI --check-existing-formula output directly.
    import sys

    proc = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/render_homebrew_formula.py"),
            "--check-existing-formula",
            str(explicit_ver),
            "--version",
            "3.1.0",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0
    assert proc.stdout.strip() == "DOWNGRADE:3.2.0"

    proc_fail = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/render_homebrew_formula.py"),
            "--check-existing-formula",
            str(unparseable),
            "--version",
            "3.0.0",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_fail.returncode != 0


def test_homebrew_topological_build_deps_nested_version_extras_and_raw_url(tmp_path, monkeypatch):
    """Build-backend topological ordering, nested version extraction, extras, and URL hygiene:
    1. Resolved build-backend prerequisites (e.g. vcs-versioning required by setuptools-scm)
       are topologically sorted BEFORE their dependent backend in `build_backends = %w[...]`.
    2. Top-level-only version extraction ignores nested `resource ... do version "1.0" end`
       blocks and fails closed on conflicting top-level declarations.
    3. Dependency extras (`parent[feature]`) expand `extra == "feature"` deps, and PEP 508
       direct URLs (`pkg @ https://...`) are explicitly rejected.
    4. Raw manifest URLs with leading/trailing control whitespace are rejected before strip."""
    import io
    import json
    import re

    import pytest

    mod = _load_homebrew_module()

    def _sdist(name: str, ver: str) -> dict:
        return {
            "packagetype": "sdist",
            "yanked": False,
            "requires_python": ">=3.10",
            "url": f"https://files.pythonhosted.org/packages/xx/{name}-{ver}.tar.gz",
            "digests": {"sha256": "a" * 64},
        }

    # 1. Build-backend topological closure: setuptools-scm declares vcs-versioning.
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text('[project]\ndependencies = ["parent[feature]>=1.0"]\n', encoding="utf-8")
    fake_pypi: dict[str, dict] = {
        "https://pypi.org/pypi/parent/json": {
            "info": {
                "version": "1.0.0",
                "requires_dist": [
                    'leaf>=2.0 ; extra == "feature"',
                    'ignored-extra>=1.0 ; extra == "dev"',
                ],
            },
            "releases": {"1.0.0": [_sdist("parent", "1.0.0")]},
        },
        "https://pypi.org/pypi/leaf/json": {
            "info": {"version": "2.0.0", "requires_dist": []},
            "releases": {"2.0.0": [_sdist("leaf", "2.0.0")]},
        },
        "https://pypi.org/pypi/vcs-versioning/json": {
            "info": {"version": "1.1.1", "requires_dist": ["packaging>=20"]},
            "releases": {"1.1.1": [_sdist("vcs-versioning", "1.1.1")]},
        },
    }
    for backend in mod.BUILD_BACKEND_ORDER:
        key = f"https://pypi.org/pypi/{backend}/json"
        if key in fake_pypi:
            continue
        ver = "24.2" if backend == "packaging" else "1.0.0"
        reqs = ["vcs-versioning>=1.0", "packaging>=20"] if backend == "setuptools-scm" else []
        fake_pypi[key] = {
            "info": {"version": ver, "requires_dist": reqs},
            "releases": {ver: [_sdist(backend, ver)]},
        }

    import allelix.databases.manager as mgr

    monkeypatch.setattr(
        mgr,
        "open_url",
        lambda req, *, timeout=30.0: io.BytesIO(
            json.dumps(fake_pypi[req.full_url if hasattr(req, "full_url") else str(req)]).encode(
                "utf-8"
            )
        ),
    )
    resolved = mod.resolve_pypi_resources(pyproject_path=pyproject, include_build_backends=True)
    by_name = {item["name"]: item for item in resolved}
    # Extras preserved: parent[feature] pulled leaf, NOT ignored-extra.
    assert "leaf" in by_name
    assert "ignored-extra" not in by_name
    assert "vcs-versioning" in by_name

    rendered = mod.render_formula(
        version="3.0.0",
        sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
        sdist_sha256="a" * 64,
        resources=resolved,
    )
    m = re.search(r"build_backends = %w\[([^\]]+)\]", rendered)
    assert m is not None
    emitted_backends = m.group(1).split()
    assert "vcs-versioning" in emitted_backends
    assert emitted_backends.index("packaging") < emitted_backends.index("vcs-versioning")
    assert emitted_backends.index("vcs-versioning") < emitted_backends.index("setuptools-scm")
    assert emitted_backends.index("setuptools-scm") < emitted_backends.index("pluggy")

    # 2. Direct URL PEP 508 requirements fail closed.
    with pytest.raises(ValueError, match="Direct URL"):
        mod.parse_requirement("pkg @ https://example.org/pkg.tar.gz")

    # 3. Top-level version extraction ignores nested resource blocks & rejects conflicts.
    nested_formula = tmp_path / "nested.rb"
    nested_formula.write_text(
        "class Allelix < Formula\n"
        '  url "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.2.0.tar.gz"\n'
        f'  sha256 "{"a" * 64}"\n'
        '  resource "dep" do\n'
        '    url "https://files.pythonhosted.org/packages/source/d/dep/dep-1.0.tar.gz"\n'
        '    version "1.0"\n'
        f'    sha256 "{"b" * 64}"\n'
        "  end\n"
        "  test do\n"
        '    assert_match version.to_s, shell_output("#{bin}/allelix --version")\n'
        "  end\n"
        "end\n",
        encoding="utf-8",
    )
    assert mod.check_existing_formula(nested_formula, "3.1.0") == ("downgrade", "3.2.0")
    assert mod.check_existing_formula(nested_formula, "3.2.0") == ("same", "3.2.0")
    assert mod.check_existing_formula(nested_formula, "3.3.0") == ("upgrade", "3.2.0")

    conflicting_formula = tmp_path / "conflict.rb"
    conflicting_formula.write_text(
        "class Allelix < Formula\n"
        '  version "3.2.0"\n'
        '  url "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.1.0.tar.gz"\n'
        "end\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Conflicting top-level version"):
        mod.check_existing_formula(conflicting_formula, "3.2.0")

    # 4. Raw manifest URL with leading/trailing whitespace/control chars fails closed.
    with pytest.raises(ValueError, match="Invalid HTTPS URL"):
        mod.render_formula(
            version="3.0.0",
            sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
            sdist_sha256="a" * 64,
            resources=[
                {
                    "name": "click",
                    "url": "\nhttps://example.org/a.tar.gz\t",
                    "sha256": "b" * 64,
                }
            ],
        )

    # 5. Plain offline {name, url, sha256} manifest containing setuptools-scm,
    # vcs-versioning, and their required PEP 517 prerequisites STILL emits
    # vcs-versioning BEFORE setuptools-scm in bootstrap order, and missing
    # declared prerequisites fail closed.
    offline_manifest = [
        {
            "name": "flit-core",
            "url": "https://files.pythonhosted.org/packages/xx/flit_core-3.9.0.tar.gz",
            "sha256": "d" * 64,
        },
        {
            "name": "setuptools",
            "url": "https://files.pythonhosted.org/packages/xx/setuptools-70.0.tar.gz",
            "sha256": "e" * 64,
        },
        {
            "name": "packaging",
            "url": "https://files.pythonhosted.org/packages/xx/packaging-24.2.tar.gz",
            "sha256": "f" * 64,
        },
        {
            "name": "setuptools-scm",
            "url": "https://files.pythonhosted.org/packages/xx/setuptools_scm-10.3.4.tar.gz",
            "sha256": "a" * 64,
        },
        {
            "name": "vcs-versioning",
            "url": "https://files.pythonhosted.org/packages/xx/vcs_versioning-1.1.1.tar.gz",
            "sha256": "b" * 64,
        },
        {
            "name": "click",
            "url": "https://files.pythonhosted.org/packages/xx/click-8.1.7.tar.gz",
            "sha256": "c" * 64,
        },
    ]
    rendered_offline = mod.render_formula(
        version="3.0.0",
        sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
        sdist_sha256="a" * 64,
        resources=offline_manifest,
    )
    m_off = re.search(r"build_backends = %w\[([^\]]+)\]", rendered_offline)
    assert m_off is not None
    off_backends = m_off.group(1).split()
    assert "vcs-versioning" in off_backends
    assert "setuptools-scm" in off_backends
    assert off_backends.index("vcs-versioning") < off_backends.index("setuptools-scm")
    assert "click" not in off_backends

    with pytest.raises(ValueError, match="Missing declared prerequisite"):
        mod.render_formula(
            version="3.0.0",
            sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
            sdist_sha256="a" * 64,
            resources=[
                {
                    "name": "setuptools-scm",
                    "url": "https://files.pythonhosted.org/packages/xx/setuptools_scm-10.3.4.tar.gz",
                    "sha256": "a" * 64,
                    "requires": ["missing-prereq>=1.0"],
                }
            ],
        )

    # 6. Canonical GitHub tag v3.2.0.tar.gz URLs, canonical `resource "..." do ... end`
    # blocks, parenthesized `version("3.2.0")` conflict checks, and fail-closed rejection
    # of non-canonical brace-delimited `resource("dep") { ... }` syntax.
    canonical_github = tmp_path / "canonical_github.rb"
    canonical_github.write_text(
        "class Allelix < Formula\n"
        '  url "https://github.com/allelix/allelix/archive/refs/tags/v3.2.0.tar.gz"\n'
        f'  sha256 "{"a" * 64}"\n'
        '  resource "dep" do\n'
        '    url "https://files.pythonhosted.org/packages/source/d/dep/dep-1.0.tar.gz"\n'
        '    version "1.0"\n'
        f'    sha256 "{"b" * 64}"\n'
        "  end\n"
        "end\n",
        encoding="utf-8",
    )
    assert mod.check_existing_formula(canonical_github, "3.1.0") == ("downgrade", "3.2.0")
    assert mod.check_existing_formula(canonical_github, "3.2.0") == ("same", "3.2.0")
    assert mod.check_existing_formula(canonical_github, "3.3.0") == ("upgrade", "3.2.0")

    brace_noncanonical = tmp_path / "brace_noncanonical.rb"
    brace_noncanonical.write_text(
        "class Allelix < Formula\n"
        '  url "https://github.com/allelix/allelix/archive/refs/tags/v3.2.0.tar.gz"\n'
        '  resource("inline") { version "0.9" }\n'
        "end\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Non-canonical"):
        mod.check_existing_formula(brace_noncanonical, "3.1.0")

    paren_conflict = tmp_path / "paren_conflict.rb"
    paren_conflict.write_text(
        "class Allelix < Formula\n"
        '  version("3.2.0")\n'
        '  url("https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.1.0.tar.gz")\n'
        "end\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Conflicting top-level version"):
        mod.check_existing_formula(paren_conflict, "3.1.0")

    # 7. Inverted build_order stamps, partially stamped cycles, and underscore
    # spelling normalization (vcs_versioning -> vcs-versioning in BOTH resource & bootstrap loop).
    with pytest.raises(ValueError, match="Invalid build_order"):
        mod.render_formula(
            version="3.0.0",
            sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
            sdist_sha256="a" * 64,
            resources=[
                {
                    "name": "flit-core",
                    "url": "https://files.pythonhosted.org/packages/xx/flit_core-3.9.0.tar.gz",
                    "sha256": "d" * 64,
                    "build_order": 0,
                },
                {
                    "name": "setuptools",
                    "url": "https://files.pythonhosted.org/packages/xx/setuptools-70.0.tar.gz",
                    "sha256": "e" * 64,
                    "build_order": 1,
                },
                {
                    "name": "packaging",
                    "url": "https://files.pythonhosted.org/packages/xx/packaging-24.2.tar.gz",
                    "sha256": "f" * 64,
                    "build_order": 2,
                },
                {
                    "name": "setuptools-scm",
                    "url": "https://files.pythonhosted.org/packages/xx/setuptools_scm-10.3.4.tar.gz",
                    "sha256": "a" * 64,
                    "build_order": 3,
                },
                {
                    "name": "vcs-versioning",
                    "url": "https://files.pythonhosted.org/packages/xx/vcs_versioning-1.1.1.tar.gz",
                    "sha256": "b" * 64,
                    "build_order": 4,
                },
            ],
        )

    with pytest.raises(ValueError, match="Cyclic build-backend dependency"):
        mod.render_formula(
            version="3.0.0",
            sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
            sdist_sha256="a" * 64,
            resources=[
                {
                    "name": "pkg-a",
                    "url": "https://files.pythonhosted.org/packages/xx/pkg_a-1.0.tar.gz",
                    "sha256": "a" * 64,
                    "build_order": 0,
                    "requires": ["pkg-b"],
                },
                {
                    "name": "pkg-b",
                    "url": "https://files.pythonhosted.org/packages/xx/pkg_b-1.0.tar.gz",
                    "sha256": "b" * 64,
                    "requires": ["pkg-a"],
                },
            ],
        )

    rendered_underscore = mod.render_formula(
        version="3.0.0",
        sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz",
        sdist_sha256="a" * 64,
        resources=[
            {
                "name": "flit_core",
                "url": "https://files.pythonhosted.org/packages/xx/flit_core-3.9.0.tar.gz",
                "sha256": "d" * 64,
            },
            {
                "name": "setuptools",
                "url": "https://files.pythonhosted.org/packages/xx/setuptools-70.0.tar.gz",
                "sha256": "e" * 64,
            },
            {
                "name": "packaging",
                "url": "https://files.pythonhosted.org/packages/xx/packaging-24.2.tar.gz",
                "sha256": "f" * 64,
            },
            {
                "name": "vcs_versioning",
                "url": "https://files.pythonhosted.org/packages/xx/vcs_versioning-1.1.1.tar.gz",
                "sha256": "b" * 64,
            },
            {
                "name": "setuptools_scm",
                "url": "https://files.pythonhosted.org/packages/xx/setuptools_scm-10.3.4.tar.gz",
                "sha256": "a" * 64,
            },
        ],
    )
    assert 'resource "vcs-versioning" do' in rendered_underscore
    assert 'resource "setuptools-scm" do' in rendered_underscore
    m_us = re.search(r"build_backends = %w\[([^\]]+)\]", rendered_underscore)
    assert m_us is not None
    assert m_us.group(1).split() == [
        "flit-core",
        "setuptools",
        "packaging",
        "vcs-versioning",
        "setuptools-scm",
    ]

    # 8. Non-canonical `%q[...]` header literals, multiline `version(...)`, and
    # unterminated `resource` blocks all fail closed under the strict canonical allowlist.
    pct_noncanonical = tmp_path / "pct_noncanonical.rb"
    pct_noncanonical.write_text(
        "class Allelix < Formula\n"
        '  url "https://example.org/custom.tgz"\n'
        "  desc %q[Reader for literal { characters]\n"
        '  version "3.2.0"\n'
        "end\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Expected plain quoted string"):
        mod.check_existing_formula(pct_noncanonical, "3.1.0")

    multiline_ver = tmp_path / "multiline_ver.rb"
    multiline_ver.write_text(
        "class Allelix < Formula\n"
        '  url "https://example.org/custom.tgz"\n'
        "  version(\n"
        '    "3.2.0"\n'
        "  )\n"
        "end\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Expected plain quoted string"):
        mod.check_existing_formula(multiline_ver, "3.1.0")

    unterminated_res = tmp_path / "unterminated_res.rb"
    unterminated_res.write_text(
        "class Allelix < Formula\n"
        '  url "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz"\n'
        '  resource "dep" do\n'
        '    version "1.0"\n'
        "end\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Non-canonical line"):
        mod.check_existing_formula(unterminated_res, "3.1.0")


def test_homebrew_unified_prereq_graph_enforces_roots_self_loops_duplicates_and_requires(
    tmp_path, monkeypatch
):
    """Unified build-backend prerequisite graph enforces root bootstrap edges, self-loop
    rejection, duplicate build_order rejection, and preserved resolved `requires` edges
    across both unstamped and explicitly stamped manifests."""
    import io
    import json

    import pytest

    mod = _load_homebrew_module()
    sdist_url = "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.0.0.tar.gz"
    sha = "a" * 64

    # 1. Stamped transitive backend placed before root bootstrap backend `flit-core` fails closed.
    with pytest.raises(ValueError, match="Invalid build_order"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=[
                {
                    "name": "build-helper",
                    "url": "https://files.pythonhosted.org/packages/xx/build_helper-1.0.tar.gz",
                    "sha256": "b" * 64,
                    "build_order": 0,
                },
                {
                    "name": "flit-core",
                    "url": "https://files.pythonhosted.org/packages/xx/flit_core-3.9.0.tar.gz",
                    "sha256": "c" * 64,
                    "build_order": 1,
                },
            ],
        )

    # 2. Stamped self-loop (`requires: ["pkg-a"]`) fails closed.
    with pytest.raises(ValueError, match="self-dependency"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=[
                {
                    "name": "pkg-a",
                    "url": "https://files.pythonhosted.org/packages/xx/pkg_a-1.0.tar.gz",
                    "sha256": "b" * 64,
                    "build_order": 0,
                    "requires": ["pkg-a"],
                },
            ],
        )

    # 3. Duplicate `build_order` integer values fail closed.
    with pytest.raises(ValueError, match="Duplicate 'build_order'"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=[
                {
                    "name": "flit-core",
                    "url": "https://files.pythonhosted.org/packages/xx/flit_core-3.9.0.tar.gz",
                    "sha256": "b" * 64,
                    "build_order": 0,
                },
                {
                    "name": "setuptools",
                    "url": "https://files.pythonhosted.org/packages/xx/setuptools-70.0.tar.gz",
                    "sha256": "c" * 64,
                    "build_order": 0,
                },
            ],
        )

    # 4. Resolved `hatchling -> build-helper` edge is preserved in serialized manifest entries
    # and enforced if stamps are later swapped.
    def _sdist(name: str, ver: str) -> dict:
        return {
            "packagetype": "sdist",
            "yanked": False,
            "requires_python": ">=3.10",
            "url": f"https://files.pythonhosted.org/packages/xx/{name}-{ver}.tar.gz",
            "digests": {"sha256": "d" * 64},
        }

    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text('[project]\ndependencies = ["click>=8.0"]\n', encoding="utf-8")
    fake_pypi: dict[str, dict] = {
        "https://pypi.org/pypi/click/json": {
            "info": {"version": "8.1.7", "requires_dist": []},
            "releases": {"8.1.7": [_sdist("click", "8.1.7")]},
        },
        "https://pypi.org/pypi/build-helper/json": {
            "info": {"version": "1.0.0", "requires_dist": []},
            "releases": {"1.0.0": [_sdist("build-helper", "1.0.0")]},
        },
    }
    for backend in mod.BUILD_BACKEND_ORDER:
        reqs = ["build-helper>=1.0"] if backend == "hatchling" else []
        fake_pypi[f"https://pypi.org/pypi/{backend}/json"] = {
            "info": {"version": "1.0.0", "requires_dist": reqs},
            "releases": {"1.0.0": [_sdist(backend, "1.0.0")]},
        }

    import allelix.databases.manager as mgr

    monkeypatch.setattr(
        mgr,
        "open_url",
        lambda req, *, timeout=30.0: io.BytesIO(
            json.dumps(fake_pypi[req.full_url if hasattr(req, "full_url") else str(req)]).encode(
                "utf-8"
            )
        ),
    )
    resolved = mod.resolve_pypi_resources(pyproject_path=pyproject, include_build_backends=True)
    by_name = {item["name"]: item for item in resolved}
    assert "build-helper" in by_name["hatchling"].get("requires", [])
    assert by_name["build-helper"]["build_order"] < by_name["hatchling"]["build_order"]

    # Swapping hatchling and build-helper stamps must fail closed using preserved requires.
    swapped = [dict(item) for item in resolved]
    swapped_by_name = {item["name"]: item for item in swapped}
    h_ord = swapped_by_name["hatchling"]["build_order"]
    bh_ord = swapped_by_name["build-helper"]["build_order"]
    swapped_by_name["hatchling"]["build_order"] = bh_ord
    swapped_by_name["build-helper"]["build_order"] = h_ord
    with pytest.raises(ValueError, match="Invalid build_order"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=swapped,
        )

    # 5. Removing a required `_KNOWN_BUILD_EDGES` prerequisite (e.g. `flit-core` required
    # by `wheel`) fails closed on BOTH unstamped and stamped manifests.
    with pytest.raises(ValueError, match="Missing required build prerequisite 'flit-core'"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=[
                {
                    "name": "wheel",
                    "url": "https://files.pythonhosted.org/packages/xx/wheel-0.43.0.tar.gz",
                    "sha256": "b" * 64,
                },
            ],
        )

    without_flit_stamped = [item for item in resolved if item["name"] != "flit-core"]
    with pytest.raises(ValueError, match="Missing required build prerequisite 'flit-core'"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=without_flit_stamped,
        )

    # 6. Explicit build_backends= override routes through the same prerequisite graph validation
    # and cannot bypass missing flit-core or inverted ordering.
    with pytest.raises(ValueError, match="Missing required build prerequisite 'flit-core'"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=[
                {
                    "name": "wheel",
                    "url": "https://files.pythonhosted.org/packages/xx/wheel-0.43.0.tar.gz",
                    "sha256": "b" * 64,
                },
            ],
            build_backends=["wheel"],
        )

    with pytest.raises(ValueError, match="Invalid build_order"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=[
                {
                    "name": "flit-core",
                    "url": "https://files.pythonhosted.org/packages/xx/flit_core-3.9.0.tar.gz",
                    "sha256": "a" * 64,
                },
                {
                    "name": "wheel",
                    "url": "https://files.pythonhosted.org/packages/xx/wheel-0.43.0.tar.gz",
                    "sha256": "b" * 64,
                },
            ],
            build_backends=["wheel", "flit-core"],
        )

    # 7. Empty resources=[] with non-empty build_backends fails closed, and explicit
    # build_backends=[] fails closed whenever build-backend resources exist in resources.
    with pytest.raises(ValueError, match="missing from manifest"):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=[],
            build_backends=["flit-core", "wheel"],
        )

    with pytest.raises(
        ValueError,
        match="Explicit build_backends cannot be empty when build backend resources are present",
    ):
        mod.render_formula(
            version="3.0.0",
            sdist_url=sdist_url,
            sdist_sha256=sha,
            resources=[
                {
                    "name": "flit-core",
                    "url": "https://files.pythonhosted.org/packages/xx/flit_core-3.9.0.tar.gz",
                    "sha256": "a" * 64,
                },
                {
                    "name": "wheel",
                    "url": "https://files.pythonhosted.org/packages/xx/wheel-0.43.0.tar.gz",
                    "sha256": "b" * 64,
                },
            ],
            build_backends=[],
        )

    rendered_empty_explicit = mod.render_formula(
        version="3.0.0",
        sdist_url=sdist_url,
        sdist_sha256=sha,
        resources=[
            {
                "name": "click",
                "url": "https://files.pythonhosted.org/packages/xx/click-8.1.7.tar.gz",
                "sha256": "c" * 64,
            }
        ],
        build_backends=[],
    )
    assert "build_backends = %w[]" in rendered_empty_explicit


def test_homebrew_strict_canonical_formula_allowlist_and_fail_closed_probes(
    tmp_path,
):
    """Strict canonical Homebrew formula allowlist accepts formulas produced by
    render_formula() plus clean canonical DSL headers and fails closed on every
    non-canonical, conditional, interpolated, compound, or exotic Ruby construct."""
    import pytest

    mod = _load_homebrew_module()

    # 1. Round-trip every formula produced by render_formula().
    rendered = mod.render_formula(
        version="3.2.0",
        sdist_url="https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.2.0.tar.gz",
        sdist_sha256="a" * 64,
        resources=[
            {
                "name": "flit-core",
                "url": "https://files.pythonhosted.org/packages/xx/flit_core-3.9.0.tar.gz",
                "sha256": "b" * 64,
            },
            {
                "name": "wheel",
                "url": "https://files.pythonhosted.org/packages/xx/wheel-0.43.0.tar.gz",
                "sha256": "c" * 64,
            },
            {
                "name": "click",
                "url": "https://files.pythonhosted.org/packages/xx/click-8.1.7.tar.gz",
                "sha256": "d" * 64,
            },
        ],
    )
    rt_path = tmp_path / "roundtrip.rb"
    rt_path.write_text(rendered, encoding="utf-8")
    assert mod.check_existing_formula(rt_path, "3.1.0") == ("downgrade", "3.2.0")
    assert mod.check_existing_formula(rt_path, "3.2.0") == ("same", "3.2.0")
    assert mod.check_existing_formula(rt_path, "3.3.0") == ("upgrade", "3.2.0")

    # 2. Clean canonical Homebrew headers (explicit version, parenthesized version/url,
    # using: :symbol, depends_on => :build, comments, resource do...end, def install, test do).
    canonical_full = tmp_path / "canonical_full.rb"
    canonical_full.write_text(
        "# Managed Homebrew formula\n"
        "class Allelix < Formula\n"
        "  include Language::Python::Virtualenv\n"
        '  desc "Offline-first genotype analysis toolkit"\n'
        '  homepage "https://allelix.io"\n'
        '  url "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.2.0.tar.gz", '
        "using: :nounzip # trailing comment\n"
        '  version("3.2.0")\n'
        f'  sha256 "{"a" * 64}"\n'
        '  license "AGPL-3.0-or-later"\n'
        '  depends_on "libyaml" => :build\n'
        '  resource "click" do\n'
        '    url "https://files.pythonhosted.org/packages/xx/click-8.1.7.tar.gz"\n'
        f'    sha256 "{"b" * 64}"\n'
        "  end\n"
        "  def install\n"
        '    venv = virtualenv_create(libexec, "python3.12")\n'
        '    ENV["PYYAML_FORCE_CYTHON"] = "0"\n'
        '    ENV["PYYAML_FORCE_LIBYAML"] = "0"\n'
        "    build_backends = %w[flit-core wheel]\n"
        "    build_backends.each do |name|\n"
        "      if resources.any? { |r| r.name == name }\n"
        "        venv.pip_install resource(name), build_isolation: false\n"
        "      end\n"
        "    end\n"
        "    runtime_resources = resources.reject { |r| build_backends.include?(r.name) }\n"
        "    unless runtime_resources.empty?\n"
        "      venv.pip_install runtime_resources, build_isolation: false\n"
        "    end\n"
        "    venv.pip_install_and_link buildpath, build_isolation: false\n"
        "  end\n"
        "  test do\n"
        '    assert_match version.to_s, shell_output("#{bin}/allelix --version")\n'
        "  end\n"
        "end\n",
        encoding="utf-8",
    )
    assert mod.check_existing_formula(canonical_full, "3.1.0") == ("downgrade", "3.2.0")
    assert mod.check_existing_formula(canonical_full, "3.2.0") == ("same", "3.2.0")
    assert mod.check_existing_formula(canonical_full, "3.3.0") == ("upgrade", "3.2.0")

    # 3. Formula URLs with query, fragment, or percent delimiters fail closed in either ordering.
    for name, bad_url in (
        (
            "frag_url_high_first",
            "https://example.org/allelix-3.12.0.tar.gz#/archive/allelix-3.1.0.tar.gz",
        ),
        ("frag_url_low_first", "https://example.org/allelix-3.1.0.tar.gz#/allelix-3.12.0.tar.gz"),
        (
            "query_url_high_first",
            "https://example.org/allelix-3.12.0.tar.gz?mirror=/allelix-3.1.0.tar.gz",
        ),
        ("query_url_low_first", "https://example.org/allelix-3.1.0.tar.gz?/allelix-3.12.0.tar.gz"),
        ("percent_url", "https://example.org/allelix-3.1.0.tar.gz%23/allelix-3.12.0.tar.gz"),
    ):
        url_path = tmp_path / f"{name}.rb"
        url_path.write_text(
            f'class Allelix < Formula\n  url "{bad_url}"\nend\n',
            encoding="utf-8",
        )
        with pytest.raises(ValueError):
            mod.check_existing_formula(url_path, "3.2.0")

    # 4. Every adversarial / non-canonical Ruby construct MUST fail closed with ValueError.
    bad_formulas = [
        ("nul_byte", 'class Allelix < Formula\n  version "3.2.0"\x00\nend\n'),
        ("short_circuit_and", 'class Allelix < Formula\n  false && version("3.1.0")\nend\n'),
        (
            "top_level_conditional",
            "class Allelix < Formula\n"
            "  if true\n"
            '    version "3.12.0"\n'
            "  end\n"
            '  false && version("3.1.0")\n'
            "end\n",
        ),
        (
            "block_local_puts_header",
            'class Allelix < Formula\n  [1].each { |puts| puts /2 }\n  version "3.12.0"\nend\n',
        ),
        (
            "multiline_regex_header",
            "class Allelix < Formula\n"
            "  PATTERN = Regexp.union /prefix\n"
            '  version "3.1.0"\n'
            "  suffix/\n"
            '  version "3.12.0"\n'
            "end\n",
        ),
        (
            "bare_url_and_version",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.1.0.tar.gz", '
            'using: :curl and version("3.12.0")\n'
            "end\n",
        ),
        ("interp_zero", 'class Allelix < Formula\n  version "3.0.1#{0}"\nend\n'),
        ("interp_const", 'class Allelix < Formula\n  version "3.1#{PATCH}.0"\nend\n'),
        ("interp_ivar", 'class Allelix < Formula\n  version "3.1.#@patch"\nend\n'),
        ("interp_percent", "class Allelix < Formula\n  version %Q(3.1.#{PATCH})\nend\n"),
        (
            "interp_url",
            "class Allelix < Formula\n"
            '  url "https://files.pythonhosted.org/packages/xx/allelix-#{VER}.tar.gz"\n'
            "end\n",
        ),
        ("compound_bare", 'class Allelix < Formula\n  version "3.1" + "2.0"\nend\n'),
        ("compound_paren", 'class Allelix < Formula\n  version("3.1" + "2.0")\nend\n'),
        (
            "multiline_dot_url",
            "class Allelix < Formula\n"
            '  url "https://files.pythonhosted.org/packages/xx/allelix-3.1.0.tar.gz"\n'
            '    .sub("3.1", "3.12")\n'
            "end\n",
        ),
        (
            "multiline_dot_version",
            "class Allelix < Formula\n"
            "  version(\n"
            '    "3.1.0"\n'
            "  )\n"
            '    .sub("3.1", "3.12")\n'
            "end\n",
        ),
        (
            "postfix_if_url",
            "class Allelix < Formula\n"
            '  url("https://files.pythonhosted.org/packages/xx/allelix-3.5.0.tar.gz") if false\n'
            "end\n",
        ),
        (
            "postfix_if_bare_url_kwargs",
            "class Allelix < Formula\n"
            '  url "https://files.pythonhosted.org/packages/xx/allelix-3.5.0.tar.gz", '
            "using: :nounzip if false\n"
            "end\n",
        ),
        (
            "block_comment_begin_end",
            '=begin\ncomment\n=end\nclass Allelix < Formula\n  version "3.2.0"\nend\n',
        ),
        (
            "unbalanced_bracket_url",
            "class Allelix < Formula\n"
            '  url("https://files.pythonhosted.org/packages/xx/allelix-3.1.0.tar.gz", using: [)\n'
            "end\n",
        ),
        (
            "conditional_url_kwarg",
            "class Allelix < Formula\n"
            '  url("https://files.pythonhosted.org/packages/xx/allelix-3.2.0.tar.gz", '
            "using: (if OS.mac? then :curl else :nounzip end))\n"
            "end\n",
        ),
        (
            "modulo_percent_q_header",
            "class Allelix < Formula\n  total = 10; q = 3; r = total %q+1\n"
            '  version "3.2.0"\nend\n',
        ),
        ("extra_end_after_class", 'class Allelix < Formula\n  version "3.2.0"\nend\nend\n'),
        (
            "duplicate_top_version",
            'class Allelix < Formula\n  version "3.2.0"\n  version "3.2.0"\nend\n',
        ),
        (
            "conflicting_url_and_version",
            "class Allelix < Formula\n"
            '  url "https://files.pythonhosted.org/packages/xx/allelix-3.1.0.tar.gz"\n'
            '  version "3.2.0"\n'
            "end\n",
        ),
        (
            "body_breakout_multiline_end",
            "class Allelix < Formula\n"
            '  url "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.1.0.tar.gz"\n'
            "  def install\n"
            "    end\n"
            '    version "3.12.0"\n'
            "    def helper\n"
            "  end\n"
            "end\n",
        ),
        (
            "body_breakout_semicolon",
            "class Allelix < Formula\n"
            '  url "https://files.pythonhosted.org/packages/source/a/allelix/allelix-3.1.0.tar.gz"\n'
            "  def install\n"
            '    end; version "3.12.0"; def helper\n'
            "  end\n"
            "end\n",
        ),
        (
            "non_lf_formfeed_in_comment",
            "class Allelix < Formula\n"
            '  # note\x0c  version "3.1.0"\n'
            "  # note\x0c  test do\n"
            '    version "3.12.0"\n'
            "  # note\x0c  end\n"
            "end\n",
        ),
        (
            "non_lf_vtab_in_comment",
            'class Allelix < Formula\n  # note\x0b  version "3.1.0"\n  version "3.12.0"\nend\n',
        ),
        (
            "non_lf_lone_cr",
            'class Allelix < Formula\n  # note\r  version "3.1.0"\n  version "3.12.0"\nend\n',
        ),
        (
            "non_lf_u2028",
            'class Allelix < Formula\n  # note\u2028  version "3.1.0"\n  version "3.12.0"\nend\n',
        ),
        (
            "non_lf_u2029",
            'class Allelix < Formula\n  # note\u2029  version "3.1.0"\n  version "3.12.0"\nend\n',
        ),
        (
            "escaped_url_hex_hash",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.12.0.tar.gz\\x23/allelix-3.1.0.tar.gz"\n'
            "end\n",
        ),
        (
            "escaped_url_octal_hash",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.12.0.tar.gz\\043/allelix-3.1.0.tar.gz"\n'
            "end\n",
        ),
        (
            "escaped_url_unicode_hash",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.12.0.tar.gz\\u0023/allelix-3.1.0.tar.gz"\n'
            "end\n",
        ),
        (
            "escaped_version_octal",
            'class Allelix < Formula\n  version "3.\\61.0"\nend\n',
        ),
        (
            "semicolon_path_param_url",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.1.0.tar.gz;v=/allelix-3.12.0.tar.gz"\n'
            "end\n",
        ),
        (
            "duplicate_test_do",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.1.0.tar.gz"\n'
            "  test do\n"
            '    assert_match version.to_s, shell_output("#{bin}/allelix --version")\n'
            "  end\n"
            "  test do\n"
            '    assert_match version.to_s, shell_output("#{bin}/allelix --version")\n'
            "  end\n"
            "end\n",
        ),
        (
            "non_canonical_test_do_body",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.1.0.tar.gz"\n'
            "  test do\n"
            "    system bin/'allelix', '--version'\n"
            "  end\n"
            "end\n",
        ),
        (
            "unsupported_escape_in_desc",
            "class Allelix < Formula\n"
            '  desc "Allelix \\x41"\n'
            '  url "https://example.org/allelix-3.1.0.tar.gz"\n'
            "end\n",
        ),
        (
            "shift_jis_magic_comment_non_ascii",
            "# encoding: shift_jis\n"
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.1.0.tar.gz"\n'
            '  desc "あ\\"; version \'3.12.0\' # "\n'
            "end\n",
        ),
        (
            "ctrl_d_eof_byte",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.1.0.tar.gz"\n'
            "  # \x04\n"
            "end\n",
        ),
        (
            "ctrl_z_eof_byte",
            "class Allelix < Formula\n"
            '  url "https://example.org/allelix-3.1.0.tar.gz"\n'
            "  # \x1a\n"
            "end\n",
        ),
        (
            "non_canonical_include_module",
            "class Allelix < Formula\n"
            "  include Custom::Helper\n"
            '  url "https://example.org/allelix-3.1.0.tar.gz"\n'
            "end\n",
        ),
    ]
    for name, text in bad_formulas:
        path = tmp_path / f"{name}.rb"
        path.write_text(text, encoding="utf-8")
        with pytest.raises(ValueError):
            mod.check_existing_formula(path, "3.1.0")
