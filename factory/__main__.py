"""One entry point for the factory. Suman Kumari's stateless loop is the frame; the other loops are pass-throughs.

    python -m factory <task|all> [--llm cli|api] [--port 7540] [--dry-run] [stateless options]
    python -m factory <task|all> --mode single [factory.loop options]      Joseph Frimpong's loop (factory/loop.py)
    python -m factory <task|all> --mode agentic [their run options]        Yuqing Huang's loop (factories/yuqing/)

`all` runs the five official tasks one after another; the stateless loop starts one fresh twin per task. The
agentic loop starts no twin itself (see factories/yuqing/README.md), so give it a --port where one runs.
`python -m factory.loop <task>` still starts the single loop directly.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from factory.modes import split_mode

TASKS = ("tem_autofocus", "eucentric_height", "center_c2_aperture", "find_particles", "raster_count")
ROOT = Path(__file__).resolve().parent.parent
YUQING = ROOT / "factories" / "yuqing"


def run_one(mode: str, task: str, rest: list) -> int:
    if mode == "stateless":
        from factory.modes.stateless import cli
        return cli.main([task, *rest])
    if mode == "single":
        return subprocess.run([sys.executable, "-m", "factory.loop", task, *rest], cwd=ROOT).returncode
    return subprocess.run([sys.executable, "-m", "factory", "run", "--task", task, *rest], cwd=YUQING).returncode


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    mode, rest = split_mode(argv)
    if not any(a == "--mode" or a.startswith("--mode=") for a in argv):
        mode = "stateless"
    if mode not in ("stateless", "single", "agentic"):
        raise SystemExit(f"unknown mode {mode!r}; known: stateless (default), single, agentic")
    target, rest = rest[0], rest[1:]
    if target != "all" and target not in TASKS and mode != "agentic":
        from factory.modes.stateless import config
        if not (config.TASKS_DIR / f"{target}.yaml").is_file():
            raise SystemExit(f"unknown task {target!r}; known: all, {', '.join(TASKS)}")
    if mode == "agentic" and target == "all":
        return run_one(mode, "all", rest)        # their CLI runs all five itself and can --resume
    codes = {t: run_one(mode, t, rest) for t in (TASKS if target == "all" else (target,))}
    if len(codes) > 1:
        print("\n".join(f"[all] {t}: exit {c}" for t, c in codes.items()))
    return max(codes.values())


if __name__ == "__main__":
    sys.exit(main())
