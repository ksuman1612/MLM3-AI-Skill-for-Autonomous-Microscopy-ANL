"""Checks that cost no twin time: syntax, the skill format, allowed imports, no twin-only or network calls,
and a parameters schema the tuner can use. Returns a list of problems (empty = passed)."""
from __future__ import annotations

import ast

ALLOWED_IMPORTS = {"numpy", "scipy", "skimage", "math", "time", "json", "typing", "collections", "functools",
                   "itertools", "statistics", "dataclasses", "warnings", "importlib", "pathlib", "__future__",
                   "autoscript_tem_microscope_client"}
BANNED_NAMES = {"eval", "exec", "open", "compile", "__import__", "input"}
BANNED_ATTRS = {"service", "configuration", "get_value", "set_value"}


def check(src: str, task: str) -> list[str]:
    try:
        tree = ast.parse(src)
    except SyntaxError as ex:
        return ["syntax error line %s: %s" % (ex.lineno, ex.msg)]
    probs, skill, has_run = [], None, False
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] not in ALLOWED_IMPORTS:
                    probs.append("import not allowed: %s (line %d)" % (a.name, node.lineno))
        elif isinstance(node, ast.ImportFrom):
            if (node.module or "").split(".")[0] not in ALLOWED_IMPORTS:
                probs.append("import not allowed: %s (line %d)" % (node.module, node.lineno))
        elif isinstance(node, ast.Name) and node.id in BANNED_NAMES:
            probs.append("not allowed: %s (line %d)" % (node.id, node.lineno))
        elif isinstance(node, ast.Attribute) and node.attr in BANNED_ATTRS:
            probs.append("twin-only / forbidden call: .%s (line %d)" % (node.attr, node.lineno))
        elif isinstance(node, ast.Constant) and isinstance(node.value, str) and "twin." in node.value:
            probs.append("twin-only configuration string (line %d)" % node.lineno)
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "SKILL" for t in node.targets):
            try:
                skill = ast.literal_eval(node.value)
            except Exception:
                probs.append("SKILL must be a plain literal dict")
        if isinstance(node, ast.FunctionDef) and node.name == "run":
            has_run = True
            if not node.args.kwarg:
                probs.append("run must accept **params")
    if not has_run:
        probs.append("missing def run(microscope, **params)")
    if not isinstance(skill, dict):
        probs.append("missing SKILL dict")
        return probs
    for k in ("name", "task", "instrument", "description", "parameters"):
        if k not in skill:
            probs.append("SKILL lacks key %r" % k)
    if skill.get("task") != task:
        probs.append("SKILL['task'] must be %r" % task)
    for name, spec in (skill.get("parameters") or {}).items():
        if not isinstance(spec, dict) or "default" not in spec:
            probs.append("parameter %r needs a dict with 'default' (and 'min', 'max', 'faster')" % name)
            continue
        if spec.get("faster") in ("lower", "higher") and not ("min" in spec and "max" in spec):
            probs.append("parameter %r has 'faster' but no 'min'/'max'" % name)
    return probs


def check_probe(src: str) -> list[str]:
    """A probe file: the skill rules (imports, no twin-only or network calls) without the SKILL format."""
    probs = [p for p in check(src, "__probe__")
             if not p.startswith(("missing SKILL", "SKILL ", "parameter "))]
    return probs
