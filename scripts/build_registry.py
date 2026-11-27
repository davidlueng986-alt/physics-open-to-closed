#!/usr/bin/env python3
"""Validate registry/problems/*.yaml and regenerate the derived registry files.

    python scripts/build_registry.py           validate, then write the derived files
    python scripts/build_registry.py --check   validate; exit 1 if the derived files are stale

Derived files (never edit them by hand):
    registry/problem_registry.json
    registry/PROBLEM_INDEX.md

Needs PyYAML (pip install pyyaml).
"""
import argparse
import datetime as dt
import json
import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
REGISTRY = ROOT / "registry"
PROBLEMS = REGISTRY / "problems"
PROJECT = REGISTRY / "project.yaml"
OUT_JSON = REGISTRY / "problem_registry.json"
OUT_INDEX = REGISTRY / "PROBLEM_INDEX.md"

RESOLUTIONS = ("unknown", "closed", "closed_external")
WORKFLOWS = (
    "active",
    "active_manual_agent",
    "queued",
    "queued_external_repo",
    "paused",
    "deprioritized_exploratory",
    "verified",
    "done",
)
REQUIRED = ("id", "title", "statement", "resolution", "workflow", "updated")
OPTIONAL = (
    "sources",
    "answer",
    "verification",
    "imports",
    "external",
    "external_problem_references",
    "priority_heuristic",
    "links",
    "next_action",
    "notes",
)
STATE_LINKS = ("current_state", "latest_handoff", "latest_run", "workspace")
DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
PROBLEM_ID = re.compile(r"^[A-Z0-9][A-Z0-9-]*$")


def plain(value):
    """Turn YAML dates into ISO strings so output is plain JSON."""
    if isinstance(value, (dt.date, dt.datetime)):
        return value.isoformat()
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, list):
        return [plain(v) for v in value]
    return value


def load(path):
    with path.open(encoding="utf-8") as handle:
        return plain(yaml.safe_load(handle))


def check_problem(problem, path, errors, warnings):
    name = path.name
    if not isinstance(problem, dict):
        errors.append(f"{name}: the file must hold a mapping")
        return
    for key in REQUIRED:
        if problem.get(key) in (None, ""):
            errors.append(f"{name}: missing required field '{key}'")
    for key in problem:
        if key not in REQUIRED and key not in OPTIONAL:
            warnings.append(f"{name}: field '{key}' is not in registry/SCHEMA.md")
    pid = str(problem.get("id", ""))
    if pid and not PROBLEM_ID.match(pid):
        errors.append(f"{name}: id '{pid}' must use capitals, digits and hyphens")
    if pid and path.stem != pid:
        errors.append(f"{name}: file name must be '{pid}.yaml'")
    resolution = problem.get("resolution")
    if resolution not in RESOLUTIONS:
        errors.append(f"{name}: resolution must be one of {', '.join(RESOLUTIONS)}")
    if problem.get("workflow") not in WORKFLOWS:
        errors.append(f"{name}: workflow must be one of {', '.join(WORKFLOWS)}")
    if not DATE.match(str(problem.get("updated", ""))):
        errors.append(f"{name}: 'updated' must be a YYYY-MM-DD date")
    if resolution in ("closed", "closed_external") and not problem.get("answer"):
        errors.append(f"{name}: a closed problem needs an 'answer'")
    if resolution == "unknown" and problem.get("answer"):
        errors.append(f"{name}: an unresolved problem cannot have an 'answer'")
    if not problem.get("sources"):
        warnings.append(f"{name}: no sources recorded")
    links = problem.get("links") or {}
    if not isinstance(links, dict):
        errors.append(f"{name}: 'links' must map names to URLs")
    else:
        for key, url in links.items():
            if not isinstance(url, str) or not url.startswith(("https://", "http://")):
                errors.append(f"{name}: link '{key}' must be an http(s) URL")
    for key in ("sources", "imports", "notes", "external_problem_references"):
        if key in problem and not isinstance(problem[key], list):
            errors.append(f"{name}: '{key}' must be a list")


def build():
    errors, warnings = [], []
    project = load(PROJECT)
    problems = []
    for path in sorted(PROBLEMS.glob("*.yaml")):
        problem = load(path)
        check_problem(problem, path, errors, warnings)
        problems.append(problem)

    ids = [p.get("id") for p in problems if isinstance(p, dict)]
    duplicates = sorted({i for i in ids if ids.count(i) > 1})
    if duplicates:
        errors.append(f"duplicate ids: {', '.join(duplicates)}")
    if "active_goal" in project or "active_goals" in project:
        errors.append("project.yaml: fixed default goals are no longer supported")
    for pid in project.get("assignments") or {}:
        if pid not in ids:
            errors.append(f"project.yaml: assignment for unknown problem '{pid}'")
    if errors:
        return None, None, errors, warnings

    order = {name: i for i, name in enumerate(WORKFLOWS)}

    def natural(text):
        return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", text)]

    problems.sort(key=lambda p: (order[p["workflow"]], natural(p["id"])))
    counts = {r: sum(p["resolution"] == r for p in problems) for r in RESOLUTIONS}

    registry = {
        "project": project.get("project"),
        "schema_version": project.get("schema_version"),
        "generated_from": "registry/problems/*.yaml and registry/project.yaml; do not edit by hand",
        "assignments": project.get("assignments", {}),
        "assignment_rule": project.get("assignment_rule"),
        "counts": {"problems": len(problems), **counts},
        "problems": problems,
        "pools": project.get("pools", []),
        "pools_note": project.get("pools_note"),
        "candidates": project.get("candidates", []),
        "candidates_note": project.get("candidates_note"),
    }
    json_text = json.dumps(registry, indent=2, ensure_ascii=False) + "\n"
    return json_text, render_index(project, problems, counts), errors, warnings


def cell(text):
    return str(text).replace("|", "\\|").replace("\n", " ")


def render_index(project, problems, counts):
    lines = [
        "# Problem index",
        "",
        "Generated by `scripts/build_registry.py` from `registry/problems/`. Do not edit by hand.",
        "",
        "No global default solver target. "
        f"{len(problems)} problems: {counts['unknown']} unresolved, {counts['closed']} closed in this project, "
        f"{counts['closed_external']} closed externally.",
        "",
        "| ID | Resolution | Workflow | Title | Bank Ref | Updated | State |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for p in problems:
        links = p.get("links") or {}
        state = next((links[k] for k in STATE_LINKS if k in links), None)
        state_cell = f"[{next(k for k in STATE_LINKS if k in links)}]({state})" if state else ""
        refs = ", ".join(r.get("upstream_id", "") for r in p.get("external_problem_references") or [] if r.get("upstream_id"))
        lines.append(
            f"| [{p['id']}](problems/{p['id']}.yaml) | {p['resolution']} | {p['workflow']} | "
            f"{cell(p['title'])} | {refs} | {p['updated']} | {state_cell} |"
        )
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="fail if the derived files are out of date")
    args = parser.parse_args()

    json_text, index_text, errors, warnings = build()
    for warning in warnings:
        print(f"warning: {warning}")
    if errors:
        for error in errors:
            print(f"error: {error}")
        return 1

    targets = ((OUT_JSON, json_text), (OUT_INDEX, index_text))
    if args.check:
        stale = [str(path.relative_to(ROOT)) for path, text in targets
                 if not path.exists() or path.read_text(encoding="utf-8") != text]
        if stale:
            print("stale derived files: " + ", ".join(stale) + " (run scripts/build_registry.py)")
            return 1
        print("registry OK")
        return 0
    for path, text in targets:
        path.write_text(text, encoding="utf-8")
    print(f"wrote {OUT_JSON.relative_to(ROOT)} and {OUT_INDEX.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
