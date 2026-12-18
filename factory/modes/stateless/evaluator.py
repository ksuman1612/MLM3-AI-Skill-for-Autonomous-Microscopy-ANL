"""Run a skill file on a list of seeds (one worker process per seed) and aggregate the bench score (Suman Kumari)."""
from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path

from . import config

PREPARE_ALLOWANCE_S = 300          # prepare + check time on top of the skill's own timeout


def worker_env() -> dict:
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(config.REPO_ROOT), env.get("PYTHONPATH", "")])   # `factory`; mlm3 comes from the environment
    return env


def label(seed) -> str:
    """seed<N> for a seed, stress_<seed>_<change> for a stress case (a dict for factory.evaluate.prepare_stress)."""
    if not isinstance(seed, dict):
        return f"seed{seed}"
    change = "_".join(f"{k}{v}" for k, v in seed.items() if k != "seed")
    return f"stress_{seed['seed']}_" + "".join(c if c.isalnum() or c in "-._" else "-" for c in change)


def run_seed(skill: Path, cfg: dict, seed, out: Path, timeout_s: float, watch_truth: bool = True) -> dict:
    env = worker_env()
    case = seed if isinstance(seed, dict) else None
    name = label(seed)
    seed = case["seed"] if case else seed
    cmd = [config.PYTHON, "-m", "factory.modes.stateless.worker", "--skill", str(skill), "--task", cfg["task"], "--seed", str(seed),
           "--out", str(out), "--port", str(cfg["port"]), "--label", name]
    if case:
        cmd += ["--stress", json.dumps(case)]
    if watch_truth and cfg.get("truth_watch"):
        cmd += ["--watch", json.dumps(cfg["truth_watch"])]
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=str(config.REPO_ROOT), env=env, capture_output=True, text=True, encoding="utf-8",
                           errors="replace",
                           timeout=timeout_s + PREPARE_ALLOWANCE_S)
        stderr = p.stderr[-2000:]
    except subprocess.TimeoutExpired:
        return {"seed": seed, **({"case": case} if case else {}), "ok": False, "seconds": timeout_s,
                "twin_seconds": round(time.time() - t0, 1),
                "error": f"TIMEOUT: the skill ran longer than {timeout_s} s and was killed", "twin_calls": 0}
    f = out / f"{name}.json"
    if not f.is_file():
        return {"seed": seed, "ok": False, "seconds": 0.0, "twin_seconds": round(time.time() - t0, 1),
                "error": "worker crashed:\n" + stderr, "bench_error": True, "twin_calls": 0}
    return json.loads(f.read_text(encoding="utf-8"))


def evaluate(skill: Path, cfg: dict, seeds, out: Path, fail_fast: bool, log=print, watch_truth: bool = True) -> dict:
    """watch_truth: record the ground-truth trajectory (development only; off for test evaluations)."""
    out.mkdir(parents=True, exist_ok=True)
    runs = []
    for seed in seeds:
        r = run_seed(skill, cfg, seed, out, cfg["seed_timeout_s"], watch_truth)
        runs.append(r)
        log(f"    {label(seed):>9}  {'ok  ' if r['ok'] else 'FAIL'}  {r.get('seconds', 0):6.1f} s  "
            f"{json.dumps(r.get('details', {}), default=str)[:120]}"
            + (f"  error: {r['error'].strip().splitlines()[-1][:100]}" if r.get("error") else ""))
        if r.get("bench_error"):
            log("    bench error: the twin is not reachable or the harness failed; stopping this evaluation")
            break
        if fail_fast and not r["ok"]:
            break
    return aggregate(runs, list(seeds))


def aggregate(runs: list, seeds: list) -> dict:
    n_ok = sum(r["ok"] for r in runs)
    secs = [r.get("seconds", 0.0) for r in runs] or [0.0]
    rate_tested = n_ok / len(runs) if runs else 0.0
    mean_t = sum(secs) / len(secs)
    return {
        "seeds": seeds, "tested": [r["seed"] for r in runs], "complete": len(runs) == len(seeds),
        "n_ok": n_ok, "success_rate": n_ok / len(seeds) if seeds else 0.0, "success_rate_tested": rate_tested,
        "mean_seconds": round(mean_t, 1), "score": (n_ok / len(seeds) if seeds else 0.0) / (1 + mean_t / 300.0),
        "twin_calls": sum(r.get("twin_calls", 0) for r in runs),
        "twin_seconds": round(sum(r.get("twin_seconds", 0.0) for r in runs), 1),
        "bench_error": any(r.get("bench_error") for r in runs),
        "runs": runs,
    }
