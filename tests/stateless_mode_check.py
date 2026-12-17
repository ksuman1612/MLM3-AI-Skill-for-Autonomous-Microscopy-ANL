"""Prove the `stateless` mode works without spending an LLM call, on a fresh twin.

    python -m tests.stateless_mode_check --port 7561 --skill <her delivered C2 skill> --out <evidence folder>

Three parts, each printed as `CHECK <name>: PASS/FAIL`:
  gate       the strict factory/checker.py rejects a file that uses getattr, which her own gate lets through
  evaluate   her delivered center_c2_aperture skill through the mode's evaluator on her train seeds, fresh twin
  loop       the whole loop end to end with a stub LLM (no API call): good skill first, broken skill second

This needs a twin port of its own and writes its evidence as JSON and a log into --out.
"""
from __future__ import annotations

import argparse
import json
import socket
import sys
import tempfile
import time
from pathlib import Path

from factory import twin
from factory.modes.stateless import config, evaluator, knowledge, loop, seeds, static_check

from tests.stateless_stub_llm import install

TASK = "center_c2_aperture"
BROKEN = '''SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "a deliberately broken second attempt", "parameters": {}}


def run(microscope, **params):
    return getattr(microscope, "optics")
'''


def port_free(port: int) -> bool:
    with socket.socket() as s:
        return s.connect_ex(("127.0.0.1", port)) != 0


def check_gate(skill_source: str, cfg: dict, ev: dict) -> bool:
    light = static_check.check(BROKEN, TASK, cfg["forbidden_calls"])
    both = static_check.gate(BROKEN, TASK, cfg["forbidden_calls"])
    ev["gate"] = {"her_check_on_getattr_file": light, "gate_on_getattr_file": both,
                  "gate_on_her_delivered_skill": static_check.gate(skill_source, TASK, cfg["forbidden_calls"])}
    return not light and any("getattr" in p for p in both) and not ev["gate"]["gate_on_her_delivered_skill"]


def check_evaluate(skill: Path, cfg: dict, out: Path, ev: dict, log) -> bool:
    log(f"[evaluate] fresh twin on port {cfg['port']}, train seeds {cfg['train_seeds']}")
    with twin.fresh(cfg["port"], out / "twin_evaluate.log"):
        res = evaluator.evaluate(skill, cfg, cfg["train_seeds"], out / "evaluate", fail_fast=False, log=log)
    ev["evaluate"] = {k: res[k] for k in ("seeds", "tested", "n_ok", "success_rate", "mean_seconds", "score",
                                          "twin_calls", "bench_error")}
    ev["evaluate"]["per_seed"] = [{k: r.get(k) for k in ("seed", "ok", "seconds", "details")} for r in res["runs"]]
    return res["complete"] and res["success_rate"] == 1.0 and not res["bench_error"]


def check_seed_guard(cfg: dict, ev: dict) -> bool:
    """The shared guard must refuse a held-out seed as a development seed."""
    fired = {}
    for name, bad in (("organizers' check 100-104", [100, 101]), ("exam", [501, 502]),
                      ("comparison 900-909", [900, 901])):
        try:
            seeds.check_held_out({**cfg, "val_seeds": bad})
        except seeds.SeedLeak as e:
            fired[name] = str(e)
    try:
        seeds.check_held_out(cfg)
        fired["her own seeds are accepted"] = "yes"
    except seeds.SeedLeak as e:                       # a clean spec must not raise
        fired["her own seeds are accepted"] = "no: %s" % e
    ev["seed_guard"] = fired
    return len(fired) == 4 and fired["her own seeds are accepted"] == "yes"


def check_loop(skill_source: str, cfg: dict, out: Path, ev: dict, log) -> bool:
    """The whole loop with a stub LLM: v001 is her skill, v002 is broken, then the score phase gives up."""
    made = install(loop, [f"A good first draft.\n\n```python\n{skill_source}```\n",
                          f"A faster attempt.\n\n```python\n{BROKEN}```\n",
                          "```general\n- stub run, no lesson\n```\n"])
    before = port_free(cfg["port"])
    with tempfile.TemporaryDirectory() as tmp:                 # the stub's distill must not rewrite the mode's lessons
        knowledge.KNOW_DIR = Path(tmp) / "knowledge"
        state = loop.run_factory(cfg, log=log)
    after = port_free(cfg["port"])
    stub = made[0] if made else None
    run_dir = config.RUNS_DIR / TASK / state["run_id"]
    ev["loop"] = {
        "status": state["status"], "iterations": state["iterations"], "best_version": state["best_version"],
        "llm_calls": state["llm_calls"], "llm_route": state["llm"], "stub_tags": stub.tags if stub else [],
        "versions": [{"version": a["version"], "status": a["status"], "problems": a.get("problems"),
                      "train": (a.get("train") or {}).get("n_ok"), "holdout": (a.get("val") or {}).get("n_ok"),
                      "score": a.get("score")} for a in state["attempts"]],
        "delivered": state.get("delivered"), "delivered_score": state.get("delivered_score"),
        "twin_port_free_before": before, "twin_port_free_after": after,
        "run_folder": run_dir.relative_to(config.REPO_ROOT).as_posix(),
        "files_written": sorted(p.name for p in run_dir.iterdir()),
        "seed_ledger_lines": len(seeds.read(TASK)),
    }
    first, second = state["attempts"][0], state["attempts"][1]
    return (before and after and "stub" in state["llm"] and first["status"] == "tested"
            and first["passed_train"] and first["score"] is not None
            and second["status"] == "static_fail" and any("getattr" in p for p in second["problems"])
            and state["status"].startswith("success") and (run_dir / "summary.md").is_file()
            and (run_dir / "run.json").is_file())


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, required=True)
    ap.add_argument("--skill", required=True, help="Suman's delivered center_c2_aperture skill")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    lines = []

    def log(*parts):
        text = " ".join(str(p) for p in parts)
        lines.append(text)
        print(text, flush=True)

    cfg = config.load_task(TASK, {"port": a.port, "max_iterations": 3, "max_llm_calls": 4})
    source = Path(a.skill).read_text(encoding="utf-8")
    ev = {"checked": time.strftime("%Y-%m-%d %H:%M:%S"), "task": TASK, "port": a.port,
          "skill": Path(a.skill).name, "note": "no LLM call was made: the loop ran with a stub client"}
    results = {}
    for name, fn in (("gate", lambda: check_gate(source, cfg, ev)),
                     ("seed_guard", lambda: check_seed_guard(cfg, ev)),
                     ("evaluate", lambda: check_evaluate(Path(a.skill).resolve(), cfg, out, ev, log)),
                     ("loop", lambda: check_loop(source, cfg, out, ev, log))):
        ok = fn()
        results[name] = ok
        log(f"CHECK {name}: {'PASS' if ok else 'FAIL'}")
    ev["results"] = results
    (out / "evidence.json").write_text(json.dumps(ev, indent=1, default=str), encoding="utf-8")
    (out / "console.log").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 0 if all(results.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
