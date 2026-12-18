"""Command line of the `stateless` mode (Suman Kumari's options).

    python -m factory.loop center_c2_aperture --mode stateless --port 7561 --max-iterations 6
"""
from __future__ import annotations

import argparse
import sys

from . import config, loop, seeds
from .llm import resolve


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m factory.loop <task> --mode stateless",
                                 description="Suman Kumari's loop: draft, test, repair, then improve the score.")
    ap.add_argument("task", help="a task file in factory/modes/stateless/tasks/")
    ap.add_argument("--llm", choices=["api", "cli", "auto"],
                    help="api: Anthropic SDK (needs a key); cli: Claude Code CLI login; default auto (api if a key is set)")
    ap.add_argument("--model")
    ap.add_argument("--effort", choices=["low", "medium", "high", "xhigh", "max"])
    ap.add_argument("--max-iterations", type=int)
    ap.add_argument("--max-llm-calls", type=int)
    ap.add_argument("--train-seeds", type=int, nargs="+")
    ap.add_argument("--val-seeds", type=int, nargs="+")
    ap.add_argument("--port", type=int, help="the mode starts its own twin here; default: factory/config.py")
    ap.add_argument("--dry-run", action="store_true", help="print the plan and check the seeds; no twin, no LLM call")
    ap.add_argument("--no-lessons", action="store_true",
                    help="neither use nor update factory/modes/stateless/knowledge/ (baseline runs)")
    a = ap.parse_args(argv)
    cfg = config.load_task(a.task, {"llm": a.llm, "model": a.model, "effort": a.effort, "max_iterations": a.max_iterations,
                                    "max_llm_calls": a.max_llm_calls, "train_seeds": a.train_seeds,
                                    "val_seeds": a.val_seeds, "port": a.port,
                                    "no_lessons": a.no_lessons or None})
    if a.dry_run:
        return plan(cfg)
    try:
        state = loop.run_factory(cfg)
    except seeds.SeedLeak as err:
        print(f"SEED LEAK, nothing was run: {err}", file=sys.stderr)
        return 2
    return 0 if state["status"].startswith("success") else 1


def plan(cfg: dict) -> int:
    """One line per task: what a real run would do. The seed guards run; nothing else does."""
    try:
        seeds.check_held_out(cfg)
        seeds.check_spec(cfg)
        guard = "seed guard ok"
    except seeds.SeedLeak as err:
        guard = f"SEED LEAK: {err}"
    print(f"{cfg['task']}: train {cfg['train_seeds']} holdout {cfg['val_seeds']}  llm={resolve(cfg.get('llm'))} "
          f"{cfg['model']} effort {cfg['effort']}  fresh twin on port {cfg['port']}  budget {cfg['max_iterations']} "
          f"versions, {cfg['max_llm_calls']} LLM calls, {cfg['max_twin_minutes']} twin min  {guard}")
    return 0 if guard == "seed guard ok" else 2
