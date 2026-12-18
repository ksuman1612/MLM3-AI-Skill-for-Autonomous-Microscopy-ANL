"""Paths and default settings of the `stateless` mode (Suman Kumari's factory, branch skill-factory-c2-aperture).

Any key in DEFAULTS can be overridden in this mode's tasks/<task>.yaml or on the command line. The task files keep
Suman's schema, so they live here and not in the repository's tasks/ folder.
"""
from __future__ import annotations

import sys
from pathlib import Path

import yaml

from factory.config import DEFAULTS as SHARED_DEFAULTS
from factory.config import ROOT as REPO_ROOT
from factory.config import check_seeds as shared_check_seeds

MODE_DIR = Path(__file__).resolve().parent             # factory/modes/stateless
TASKS_DIR = MODE_DIR / "tasks"
PROMPTS_DIR = MODE_DIR / "prompts"
KNOW_DIR = MODE_DIR / "knowledge"
RUNS_DIR = REPO_ROOT / "runs" / "stateless"
SKILLS_DIR = RUNS_DIR / "delivered"                    # skills/ belongs to the hand-in, so a person copies it there
PYTHON = sys.executable

DEFAULTS = {
    # LLM
    "llm": "auto",                    # api (Anthropic SDK, needs a key) | cli (Claude Code login) | auto: api if a key is set
    "model": "claude-opus-5-5",
    "effort": "high",                 # low | medium | high | xhigh | max
    "max_tokens": 64000,
    "feedback_images": 1,             # camera thumbnails sent with a repair prompt (0 = text only)
    # bench
    "port": SHARED_DEFAULTS["port"],  # the factory starts its own twin there; --port moves both
    "train_seeds": [1, 2, 3],
    "val_seeds": [51, 52, 53],
    "test_seeds": [100, 101, 102, 103, 104],   # final checks only; the factory never runs these
    "fail_fast": True,
    # stress stage (Justin): after the holdout, the `stress:` cases of the shared tasks/<task>.yaml (other specimens,
    # tilt backlash, larger height error); a backlash setting gets its own fresh twin on port + 2
    "stress_stage": True,                # stop a train evaluation at the first failing seed (saves twin time)
    "target_rate": 1.0,
    "seed_timeout_s": 600,
    # score optimisation: once a version passes every train and holdout seed, keep asking for a higher score
    # (score = success / (1 + mean run seconds / 300)) and stop when a version no longer improves it enough
    "optimize_score": True,
    "score_min_gain": 0.005,          # ~1.5 s of run time (about one camera frame) at a score of ~0.97
    "score_patience": 1,              # stop after this many tries in a row without that gain
    # loop budgets
    "max_iterations": 8,
    "max_llm_calls": 12,
    "max_twin_minutes": 120,
    "patience": 4,                    # stop after this many iterations without a new best
    "plateau_window": 2,              # plateau rule: if the last 2 tested versions improved the best final error
    "plateau_min_gain": 0.2,          # by < 20 %, the repair prompt asks for a systematic-bias diagnosis (0 = off)
    "forbidden_calls": [],
}


def load_task(task: str, overrides: dict | None = None) -> dict:
    """Task spec tasks/<task>.yaml on top of DEFAULTS; command-line overrides (None = not given) on top of that."""
    path = TASKS_DIR / f"{task}.yaml"
    if not path.is_file():
        raise FileNotFoundError(f"no task spec {path}")
    spec = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    ov = {k: v for k, v in (overrides or {}).items() if v is not None}
    cfg = {**DEFAULTS, **spec, **ov}
    cfg["task"] = task
    shared = REPO_ROOT / "tasks" / f"{task}.yaml"
    if "stress" not in cfg and shared.is_file():
        cfg["stress"] = (yaml.safe_load(shared.read_text(encoding="utf-8")) or {}).get("stress")
    return cfg


BRIEF_KEYS = ("task", "instrument", "description", "start_state", "params", "success", "returns", "hints",
              "forbidden_calls")


def task_brief(cfg: dict) -> str:
    """The part of the task spec the LLM sees (no seeds or budgets, so the cached prompt stays stable)."""
    brief = {k: cfg[k] for k in BRIEF_KEYS if k in cfg}
    brief["objective"] = ("maximise the challenge score = success rate / (1 + mean run seconds / 300) on seeds the "
                          "skill has never seen. A failed seed costs far more than any speed-up, so reliability "
                          "first; then fewer seconds (run time is almost exactly camera frames x ~1-2.5 s).")
    return yaml.safe_dump(brief, sort_keys=False, allow_unicode=True, width=120)
