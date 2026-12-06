# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Guardrail test ensuring GitHub Actions workflows pin SHAs and declare permissions."""

from __future__ import annotations

import re
from pathlib import Path

import yaml

_REPO_ROOT = Path(__file__).resolve().parent.parent
_WORKFLOWS_DIR = _REPO_ROOT / ".github" / "workflows"
_SHA_PIN_RE = re.compile(r"^[^@\s]+@[0-9a-f]{40}$")


def test_all_github_workflows_pin_full_shas_and_declare_permissions() -> None:
    workflows = sorted(_WORKFLOWS_DIR.glob("*.yml"))
    assert workflows, "Expected workflow files in .github/workflows/"

    for wf_path in workflows:
        data = yaml.safe_load(wf_path.read_text(encoding="utf-8"))
        assert isinstance(data, dict), wf_path.name
        assert "permissions" in data, f"{wf_path.name} missing top-level permissions block"

        jobs = data.get("jobs") or {}
        assert jobs, f"{wf_path.name} has no jobs"
        for job_name, job in jobs.items():
            for step in job.get("steps") or []:
                uses = step.get("uses")
                if uses is None or uses.startswith("./"):
                    continue
                assert _SHA_PIN_RE.match(uses), (
                    f"{wf_path.name} job '{job_name}' uses unpinned action {uses!r}; "
                    "pin to a full 40-char commit SHA"
                )


def test_dependabot_tracks_github_actions() -> None:
    dep = _REPO_ROOT / ".github" / "dependabot.yml"
    assert dep.is_file()
    data = yaml.safe_load(dep.read_text(encoding="utf-8"))
    ecosystems = {u.get("package-ecosystem") for u in data.get("updates") or []}
    assert "github-actions" in ecosystems
