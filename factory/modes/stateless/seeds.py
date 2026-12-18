"""Seed ledger: development seeds and test seeds never cross (Suman Kumari).

Roles:
  train  development seeds; the LLM sees per-seed feedback
  val    holdout seeds used during development (the factory sees them, the LLM gets only pass counts)
  probe  kept for the ledger history: seed 0, used by a scripted probe in older factory versions (since removed)
  test   final check of a delivered skill (`python -m factory eval`); the factory never runs these

Development = train + val + probe. Rules, checked before any twin time is spent:
  1. in the task spec, train, val, probe and test are pairwise disjoint;
  2. a seed that has ever been used in development is never used as a test seed, and vice versa (from the ledger);
  3. within development, a seed keeps its role (a train seed never becomes a val seed, and so on).
Every evaluation appends one line per seed to runs/<task>/seed_ledger.jsonl; runs/<task>/SEEDS.md summarises it.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import yaml

from . import config

DEV_ROLES = ("train", "val", "probe")    # probe: the one seed the scripted probe runs on before the first draft
ROLES = DEV_ROLES + ("test",)


def spec_sets(cfg: dict) -> dict[str, set[int]]:
    sets = {r: set(cfg.get(f"{r}_seeds", [])) for r in ROLES if r != "probe"}
    sets["probe"] = {cfg["probe_seed"]} if cfg.get("probe_seed") is not None else set()
    return sets


class SeedLeak(ValueError):
    pass


def check_held_out(cfg: dict):
    """The repository's own guard (factory.config.check_seeds) on this mode's seed lists.

    That guard takes inclusive [first, last] ranges, so each list is widened to its own span before it is checked:
    a span can only contain more seeds than the list, never fewer, so nothing held out can slip through. The exam
    range comes from the shared tasks/<task>.yaml of the same task, which is where the team keeps it.
    """
    task = cfg["task"]
    shared = config.REPO_ROOT / "tasks" / f"{task}.yaml"
    if not shared.is_file():
        raise SeedLeak(f"{task}: no shared tasks/{task}.yaml, so the exam seeds of this task are unknown")
    exam = yaml.safe_load(shared.read_text(encoding="utf-8"))["seeds"]["exam"]
    spans = {}
    for role, key in (("train", "train_seeds"), ("validation", "val_seeds"), ("check", "test_seeds")):
        got = sorted(cfg.get(key) or [])
        if not got:
            raise SeedLeak(f"{task}: {key} is empty in this mode's tasks/{task}.yaml")
        spans[role] = [got[0], got[-1]]
    try:
        config.shared_check_seeds(task, {**spans, "exam": exam})
        if cfg.get("stress"):                             # stress cases are shown to the LLM when they fail
            s = cfg["stress"]["seeds"]
            config.shared_check_seeds(task, {"train": s, "validation": s, "check": spans["check"], "exam": exam})
    except ValueError as e:
        raise SeedLeak(str(e)) from e


def ledger_path(task: str) -> Path:
    return config.RUNS_DIR / task / "seed_ledger.jsonl"


def read(task: str) -> list[dict]:
    p = ledger_path(task)
    if not p.is_file():
        return []
    return [json.loads(line) for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


def used(task: str) -> dict[str, set[int]]:
    out = {r: set() for r in ROLES}
    for e in read(task):
        out[e["role"]].add(int(e["seed"]))
    return out


def check_spec(cfg: dict):
    """Rule 1: the seed lists in the task spec (train, val, probe, test) are pairwise disjoint."""
    sets = spec_sets(cfg)
    for i, a in enumerate(ROLES):
        for b in ROLES[i + 1:]:
            both = sets[a] & sets[b]
            if both:
                raise SeedLeak(f"{cfg['task']}: {a} and {b} seeds share {sorted(both)} in tasks/{cfg['task']}.yaml")


def check_use(task: str, role: str, seeds) -> None:
    """Rules 2 and 3 against the ledger, before seeds are used in `role`."""
    if role not in ROLES:
        raise ValueError(role)
    seeds, u = set(seeds), used(task)
    if role == "test":
        dev = set().union(*(u[r] for r in DEV_ROLES)) & seeds
        if dev:
            raise SeedLeak(f"{task}: seeds {sorted(dev)} were used in development; they cannot be test seeds")
    else:
        bad = u["test"] & seeds
        if bad:
            raise SeedLeak(f"{task}: seeds {sorted(bad)} were used as test seeds; they cannot be used in development")
        for other in DEV_ROLES:
            moved = u[other] & seeds if other != role else set()
            if moved:
                raise SeedLeak(f"{task}: seeds {sorted(moved)} were {other} seeds; a seed keeps its role")


def record(task: str, role: str, seeds, run_id: str, version: str | None = None, skill: str | None = None):
    p = ledger_path(task)
    p.parent.mkdir(parents=True, exist_ok=True)
    now = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(p, "a", encoding="utf-8") as f:
        for s in seeds:
            f.write(json.dumps({"time": now, "task": task, "role": role, "seed": int(s), "run_id": run_id,
                                "version": version, "skill": skill}) + "\n")
    write_summary(task)


def write_summary(task: str):
    entries = read(task)
    u = used(task)
    dev, test = u["train"] | u["val"] | u["probe"], u["test"]
    lines = [f"# Seeds used for {task}", "",
             f"- train (development, LLM sees details): {sorted(u['train'])}",
             f"- val (development holdout, LLM sees counts): {sorted(u['val'])}",
             f"- probe (development, scripted probe before the first draft): {sorted(u['probe'])}",
             f"- test (final checks only): {sorted(test)}",
             f"- development and test overlap: **{sorted(dev & test) if dev & test else 'none'}**", "",
             "| time | role | seeds | run | version | skill |", "|---|---|---|---|---|---|"]
    groups = {}
    for e in entries:                                     # one row per evaluation
        k = (e["time"], e["role"], e["run_id"], e.get("version"), e.get("skill"))
        groups.setdefault(k, []).append(e["seed"])
    for (t, role, run, ver, skill), ss in groups.items():
        lines.append(f"| {t} | {role} | {ss} | {run} | {ver or '-'} | {skill or '-'} |")
    (config.RUNS_DIR / task / "SEEDS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
