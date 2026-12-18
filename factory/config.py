"""All settings of the factory in one place (after Suman Kumari's factory, branch skill-factory-c2-aperture).

A value is taken from the command line if given there, else from `settings:` in tasks/<task>.yaml, else from DEFAULTS.
The resolved settings of every run are saved in its ledger.json."""
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
PROMPTS = Path(__file__).parent / "prompts"
KNOWLEDGE = ROOT / "knowledge"

DEFAULTS = {
    # the LLM
    "model": "opus",                  # passed to the Claude Code CLI; the exact model of each call is in ledger.json
    "effort": None,                   # low | medium | high | xhigh | max; None: the default of the CLI
    # budget of one run
    "calls": 10,                      # most LLM calls
    "experiments": 2,                 # how many of them may be experiments of the LLM's own
    "patience": 3,                    # stop after this many versions without a new best
    "max_twin_minutes": 120,          # no new LLM call after this much time on the twin
    # the twin
    "port": 7530,                     # the link to the twin uses port + 1000
    # knowledge base
    "knowledge": True,                # give the LLM knowledge/general.md and knowledge/tasks/<task>.md
    "learn": False,                   # one more LLM call at the end, which proposes new lessons (never applied by itself)
}

SELECTION = [900, 909]   # factory.build_all scores every candidate skill here to pick the winner: scored, never trained on
HELD_OUT = {"organizers' check": [100, 104], "organizers' second check": [110, 114], "selection": SELECTION}   # never train on these


def check_seeds(task, seeds):
    """Stop when a seed the LLM may see (train, validation) is also held out: exam, the task's own `check`, or HELD_OUT
    (after Justin's guard, branch eucentric-height)."""
    seen = {s for k in ("train", "validation") for s in range(seeds[k][0], seeds[k][1] + 1)}
    held = {**HELD_OUT, "exam": seeds["exam"], **({"check": seeds["check"]} if "check" in seeds else {})}
    clash = {k: both for k, (a, b) in held.items() if (both := sorted(seen & set(range(a, b + 1))))}
    if clash:
        raise ValueError("tasks/%s.yaml: train or validation seeds are held out: %s" % (task, clash))


def check_selection(task, selection):
    """Selection seeds may be scored, but never be a task's train, validation, exam or check seed either."""
    spec = yaml.safe_load((ROOT / "tasks" / (task + ".yaml")).read_text(encoding="utf-8"))["seeds"]
    clash = {k: both for k, (a, b) in spec.items() if (both := sorted(set(selection) & set(range(a, b + 1))))}
    if clash:
        raise ValueError("selection seeds of %s are also its %s seeds" % (task, clash))


def load_task(task, overrides=None):
    """(task description, settings)"""
    path = ROOT / "tasks" / (task + ".yaml")
    if not path.is_file():
        raise FileNotFoundError("no task file %s" % path)
    spec = yaml.safe_load(path.read_text(encoding="utf-8"))
    own, given = spec.pop("settings", None) or {}, {k: v for k, v in (overrides or {}).items() if v is not None}
    unknown = (set(own) | set(given)) - set(DEFAULTS)
    if unknown:
        raise ValueError("unknown settings %s; known: %s" % (sorted(unknown), sorted(DEFAULTS)))
    check_seeds(task, spec["seeds"])
    return spec, {**DEFAULTS, **own, **given}
