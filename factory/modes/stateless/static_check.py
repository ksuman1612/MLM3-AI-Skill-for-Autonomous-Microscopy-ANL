"""Static gate: reject a skill file before it costs twin time (syntax, contract, forbidden imports and calls).

Suman Kumari wrote `check`. In this repository it is only the first of two gates: `gate` adds the team's strict
factory/checker.py, which decides what may run.
"""
from __future__ import annotations

import ast
import re

from factory import checker

ALLOWED_IMPORT_ROOTS = {
    "numpy", "scipy", "skimage", "math", "time", "json", "collections", "itertools", "functools", "typing",
    "dataclasses", "statistics", "warnings", "logging", "__future__", "autoscript_tem_microscope_client",
}
FORBIDDEN_NAMES = {"open", "exec", "eval", "compile", "__import__", "input"}
FORBIDDEN_ATTRS = {"configuration", "get_value", "set_value"}     # twin-only configuration access
# strings that address twin internals (e.g. getattr paths like "twin.metrics"); a sentence ending in "twin." is fine
FORBIDDEN_STRINGS = (re.compile(r"\btwin\.[A-Za-z_]"), re.compile(r"service\.autoscript"))


def check(code: str, task: str, forbidden_calls=()) -> list[str]:
    """List of problems (empty = passes)."""
    try:
        tree = ast.parse(code)
    except SyntaxError as e:
        return [f"SyntaxError line {e.lineno}: {e.msg}"]
    problems = []
    skill, run = None, None
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "SKILL" for t in node.targets):
            try:
                skill = ast.literal_eval(node.value)
            except ValueError:
                problems.append("SKILL must be a literal dict")
        if isinstance(node, ast.FunctionDef) and node.name == "run":
            run = node
    if not isinstance(skill, dict):
        problems.append("missing SKILL = {...} at module level")
    else:
        for k in ("name", "task", "instrument", "description", "parameters"):
            if k not in skill:
                problems.append(f"SKILL has no '{k}'")
        if skill.get("task") != task:
            problems.append(f"SKILL['task'] must be '{task}'")
    if run is None:
        problems.append("missing def run(microscope, **params)")
    elif not run.args.args:
        problems.append("run() must take the microscope as first argument")

    banned = set(forbidden_calls or ())
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module or ""]
            for n in names:
                if n.split(".")[0] not in ALLOWED_IMPORT_ROOTS:
                    problems.append(f"line {node.lineno}: import of '{n}' is not allowed")
        elif isinstance(node, ast.Name) and node.id in FORBIDDEN_NAMES | banned:
            problems.append(f"line {node.lineno}: '{node.id}' is not allowed")
        elif isinstance(node, ast.Attribute) and node.attr in FORBIDDEN_ATTRS | banned:
            problems.append(f"line {node.lineno}: '.{node.attr}' is not allowed")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            if any(s.search(node.value) for s in FORBIDDEN_STRINGS):
                problems.append(f"line {node.lineno}: twin-only string {node.value[:40]!r}")
    return sorted(set(problems))


def gate(code: str, task: str, forbidden_calls=()) -> list[str]:
    """Both gates. A file runs only when `check` and the strict factory/checker.py both accept it, so this mode can
    never let through what the team's checker rejects."""
    strict = ["factory/checker.py: " + p for p in checker.check(code)]
    return sorted(set(check(code, task, forbidden_calls)) | set(strict))
