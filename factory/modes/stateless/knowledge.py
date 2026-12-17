"""Cross-run lessons of the stateless mode: what one run learned goes into the next run's (cached) system prompt (Suman Kumari).

    factory/modes/stateless/knowledge/general.md          lessons for all tasks (microscope, API, image analysis, procedure design)
    knowledge/tasks/<task>.md     lessons for one task
    knowledge/history/            every previous version, named <time>_<run_id>_<general|task>.md

After a run, one LLM call ("distill") rewrites both files from the run's attempt history, the LLM's own diagnoses
and the best code. Lessons come only from development feedback (train details, holdout counts), never from test seeds,
and the distill prompt forbids seed-specific values. run.json records the hash of the lesson files a run started
with, so runs with and without lessons (`--no-lessons`) can be compared.
"""
from __future__ import annotations

import hashlib
import re
import shutil
import time
from pathlib import Path

from . import config

KNOW_DIR = config.KNOW_DIR
BASE_GENERAL = config.MODE_DIR / "base_knowledge" / "general.md"   # shipped with the mode (curated)
NONE_YET = "(none yet)"


def paths(task: str) -> tuple[Path, Path]:
    return KNOW_DIR / "general.md", KNOW_DIR / "tasks" / f"{task}.md"


def _read(p: Path) -> str:
    return p.read_text(encoding="utf-8").strip() if p.is_file() else ""


def general_source() -> str:
    """Where the general lessons come from: this factory's own knowledge/, else the built-in file, else none."""
    if _read(KNOW_DIR / "general.md"):
        return "knowledge/general.md"
    return "built-in (factory/modes/stateless/base_knowledge/general.md)" if _read(BASE_GENERAL) else "none"


def load(task: str) -> tuple[str, str]:
    """General lessons fall back to the built-in file, so a fresh factory (or a new task) starts with them;
    the first distill then writes knowledge/general.md, which takes over."""
    g, t = paths(task)
    return _read(g) or _read(BASE_GENERAL), _read(t)


def digest(task: str) -> str:
    g, t = load(task)
    return hashlib.sha256((g + "\n--\n" + t).encode()).hexdigest()[:12] if (g or t) else "none"


def prompt_text(task: str) -> str:
    g, t = load(task)
    if not (g or t):
        return "(no lessons yet: this is the first run)"
    return ("Lessons written by earlier factory runs (they may be incomplete; trust measurements over them).\n\n"
            f"## General\n\n{g or NONE_YET}\n\n## This task\n\n{t or NONE_YET}")


_BLOCK = re.compile(r"```(general|task)\s*\n(.*?)```", re.S)


def parse(text: str) -> dict:
    return {m.group(1): m.group(2).strip() for m in _BLOCK.finditer(text)}


def save(task: str, blocks: dict, run_id: str) -> list[str]:
    """Write the new lesson files, keeping the old versions in knowledge/history/."""
    hist = KNOW_DIR / "history"
    hist.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    written = []
    for kind, path in zip(("general", "task"), paths(task)):
        if not blocks.get(kind):
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.is_file():
            shutil.copy(path, hist / f"{stamp}_{run_id}_{kind}_{task if kind == 'task' else 'all'}_before.md")
        path.write_text(blocks[kind] + "\n", encoding="utf-8")
        written.append(str(path))
    return written
