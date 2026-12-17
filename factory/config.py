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
    return spec, {**DEFAULTS, **own, **given}
