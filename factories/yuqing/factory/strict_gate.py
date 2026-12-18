"""This repository's strict skill rules (factory/checker.py at the repository root) run on a skill the loop has
accepted, and written into the run summary as `strict_checker`.

It reports, it does not block. The two rule sets disagree on purpose: this factory's own static_check allows
importlib, pathlib, json and getattr, and its skills import each other as siblings (find_particles calls
tem_autofocus), all of which the strict rules forbid. Which set the hand-in follows is a team decision, not this
gate's.
"""
from __future__ import annotations

import importlib.util

from . import SF


def repo_checker():
    """factory/checker.py of the repository this factory folder sits in, or None. Loaded from its path under
    another module name, because the repository and this factory both have a package called `factory`."""
    for base in SF.parents:
        path = base / "factory" / "checker.py"
        if path.is_file():
            spec = importlib.util.spec_from_file_location("repo_strict_checker", path)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return mod
    return None


def verdict(source: str):
    """"ok", the list of violations, or one line saying why the check could not run."""
    mod = repo_checker()
    if mod is None:
        return "not run: no factory/checker.py in any folder above %s" % SF
    return mod.check(source) or "ok"
