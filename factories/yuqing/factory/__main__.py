"""Command line of the skill factory (run from skill_factory/ with the repository's .venv):

    pixi run python -m factory run --task tem_autofocus [--config configs/v0.json]
    pixi run python -m factory run --task all --config configs/v1.json   # clean run of all 5 tasks (hand-in)
    pixi run python -m factory baseline --task tem_autofocus --skill example_skills/tem_autofocus.py
    pixi run python -m factory optimize --candidates configs/v1.json [--reuse] [--resume factory_runs/<dir>]
    pixi run python -m factory report
    pixi run python -m factory bench <skills_folder> --first-seed 320 --seeds 10 [--fresh-twin]   # organisers' way
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import shutil
import sys
import time

import numpy as np

from . import DEFAULT_PORT, HERE, SF, twin_port
from .loop import Log, develop, perturb, run_seed
from .tasks import TASKS


def code_version():
    """Commit of factory/ the run used, with "+dirty" if factory/ had uncommitted changes."""
    try:
        h = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=str(HERE), capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain", "--", "."], cwd=str(HERE), capture_output=True, text=True).stdout.strip()
        return (h or "unknown") + ("+dirty" if dirty else "")
    except Exception:
        return "unknown"


def machine():
    """What the run ran on, for the log. The CPU brand and the memory size come from sysctl, which only macOS has;
    elsewhere the platform string alone is reported."""
    cpu, mem = platform.processor(), None
    if sys.platform == "darwin" and shutil.which("sysctl"):
        cpu = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"],
                             capture_output=True, text=True).stdout.strip() or cpu
        size = subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True).stdout.strip()
        mem = int(size) / 2 ** 30 if size.isdigit() else None
    return "%s, %s cores%s (%s)" % (cpu or "unknown cpu", os.cpu_count(),
                                    ", %.0f GB" % mem if mem else "", platform.platform())


def new_run(name, cfg):
    d = SF / "factory_runs" / ("%s_%s_%s" % (time.strftime("%Y%m%d-%H%M%S"), cfg["version"], name))
    d.mkdir(parents=True)
    (d / "config.json").write_text(json.dumps(cfg, indent=1), encoding="utf-8")
    log = Log(d / "log.jsonl")
    log("start", name=name, version=cfg["version"], machine=machine(), code=code_version())
    return d, log


def main(argv=None):
    args = list(sys.argv[1:] if argv is None else argv)
    if args[:1] == ["bench"]:
        from . import bench
        return bench.main(args[1:])
    ap = argparse.ArgumentParser(prog="factory")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--task", required=True, choices=list(TASKS) + ["all"])
    r.add_argument("--config", default="configs/v0.json")
    r.add_argument("--tasks", nargs="*", default=None, help="with --task all: these tasks, in this order")
    r.add_argument("--deliver", action="store_true", help="with --task all: copy the accepted skills to skills/")
    r.add_argument("--resume", default=None, help="with --task all: an interrupted factory_runs/<dir>_all; tasks "
                   "with a summary are kept, a task stopped after its draft continues from the draft")
    r.add_argument("--port", type=int, default=twin_port(),
                   help="twin port for every seed run of this factory run, the workbench included (default %d). "
                        "One twin per port: a second run on this machine needs another one." % DEFAULT_PORT)
    b = sub.add_parser("baseline", help="score an existing skill on the factory's seeds, no LLM")
    b.add_argument("--task", required=True, choices=list(TASKS))
    b.add_argument("--skill", required=True)
    b.add_argument("--config", default="configs/v0.json")
    sub.add_parser("report", help="summary table and plots of all runs")
    au = sub.add_parser("audit", help="independent anti-cheating review of a skill file")
    au.add_argument("--task", required=True, choices=list(TASKS))
    au.add_argument("--skill", required=True)
    au.add_argument("--model", default="claude-sonnet-5-5")
    o = sub.add_parser("optimize", help="outer loop: improve the factory version (FACTORY_SPEC section 5)")
    o.add_argument("--base", default="configs/v0.json", help="reference version, factory score 1")
    o.add_argument("--candidates", nargs="*", default=[], help="hand-made versions tried before LLM proposals")
    o.add_argument("--reps", type=int, default=2)
    o.add_argument("--patience", type=int, default=3)
    o.add_argument("--max-rounds", type=int, default=8)
    o.add_argument("--reuse", action="store_true", help="count earlier `run` folders of the base version as its reps")
    o.add_argument("--stop-ratio", type=float, default=1.5,
                   help="stop a candidate early once its cost so far exceeds this many times the best's (0 = never)")
    o.add_argument("--no-confirm", action="store_true")
    o.add_argument("--resume", default=None)
    sub.add_parser("bench", help="the organisers' bench on a skills folder, with true-view rescoring (see bench.py)")
    sc = sub.add_parser("strict-check", help="this repository's strict skill rules (factory/checker.py) on a skill "
                                             "file; the loop runs the same check and reports it in the summary")
    sc.add_argument("--skill", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "strict-check":
        from . import strict_gate
        src = (SF / a.skill).resolve().read_text(encoding="utf-8")
        v = strict_gate.verdict(src)
        print("strict_checker: ok" if v == "ok" else "strict_checker: %d violation(s)" % len(v))
        for line in ([] if v == "ok" else v):
            print("  - " + line)
        return
    if a.cmd == "report":
        from . import report
        report.main()
        return
    if a.cmd == "audit":
        from . import audit
        r = audit.audit(a.task, (SF / a.skill).resolve(), a.model)
        print(r["reply"])
        print("verdict: %s  (%s, %s tokens, $%s)" % (r["verdict"], r["model"], r["tokens_in"] + r["tokens_out"], r["cost_usd"]))
        return
    if a.cmd == "optimize":
        from . import optimize
        optimize.main(a)
        return
    if getattr(a, "port", None):
        # one source of truth for the port: factory.runner reads it, and so does every seed run the workbench tool
        # starts, because both inherit this environment
        os.environ["FACTORY_TWIN_PORT"] = str(a.port)
    cfg = json.loads((HERE / a.config).read_text(encoding="utf-8"))
    if a.cmd == "run" and a.task == "all":     # from scratch: siblings only from this run, then delivered
        if a.resume:
            top = (SF / a.resume).resolve()
            cfg = json.loads((top / (a.tasks or list(TASKS))[0] / "config.json").read_text(encoding="utf-8"))   # same version
        else:
            top = SF / "factory_runs" / ("%s_%s_all" % (time.strftime("%Y%m%d-%H%M%S"), cfg["version"]))
        skills = top / "skills"
        skills.mkdir(parents=True, exist_ok=bool(a.resume))
        for task in (a.tasks or list(TASKS)):
            d = top / task
            draft = None
            if a.resume and (d / "summary.json").exists():
                continue                                   # finished before the interruption
            if a.resume and d.exists():
                lines = (d / "log.jsonl").read_text(encoding="utf-8").splitlines()
                idx = [i for i, l in enumerate(lines) if '"event": "llm_call"' in l and '"kind": "draft"' in l]
                if idx:
                    # keep everything up to the draft and the LLM's own runs that ended after it; drop the
                    # factory's evaluation that was interrupted (kept aside in log.interrupted.jsonl)
                    keep = lines[:idx[0] + 1] + [l for l in lines[idx[0] + 1:] if '"event": "tool_' in l]
                    drop = [l for l in lines[idx[0] + 1:] if '"event": "tool_' not in l]
                    (d / "log.interrupted.jsonl").write_text("\n".join(drop) + "\n", encoding="utf-8")
                    (d / "log.jsonl").write_text("\n".join(keep) + "\n", encoding="utf-8")
                    draft = json.loads(lines[idx[0]])
                else:
                    shutil.rmtree(d)
            if draft is None:
                d.mkdir()
                (d / "config.json").write_text(json.dumps(cfg, indent=1), encoding="utf-8")
            log = Log(d / "log.jsonl")
            log("start", name=task, version=cfg["version"], machine=machine(), code=code_version(),
                resumed=draft is not None)
            develop(task, cfg, d, log, skills_dir=skills, resume=draft)
        fb = cfg.get("final_bench")
        if fb:   # the organisers' way, on the twin as development left it (a fresh twin: `factory bench --fresh-twin`)
            from . import bench
            r, rescored, starts = bench.run(str(skills), range(fb["first_seed"], fb["first_seed"] + fb["seeds"]), None, a.port)
            rep = dict(seeds=[fb["first_seed"], fb["first_seed"] + fb["seeds"] - 1], fresh_twin=False,
                       **bench.report(r, rescored, starts))
            (top / "bench_report.json").write_text(json.dumps(rep, indent=1, default=float), encoding="utf-8")
            print("final bench: organisers %.3f, true view %.3f; flags: %s" % (
                rep["score_organisers"], rep["score_true_view"], rep["flags"]))
        if a.deliver:
            (SF / "skills").mkdir(exist_ok=True)
            for p in skills.glob("*.py"):
                shutil.copy(p, SF / "skills" / p.name)
    elif a.cmd == "run":
        d, log = new_run(a.task, cfg)
        # siblings are read from the delivered skills/, but the accepted skill and its notes are written into the
        # run folder; skills/ is only changed by --deliver
        own = d / "skills"; own.mkdir()
        for p in (SF / "skills").glob("*.py"):
            shutil.copy(p, own / p.name)
        if (SF / "skills" / "knowledge").is_dir():
            shutil.copytree(SF / "skills" / "knowledge", own / "knowledge")
        develop(a.task, cfg, d, log, skills_dir=own)
    elif a.cmd == "baseline":
        d, log = new_run("baseline_" + a.task, cfg)
        skill = (SF / a.skill).resolve()
        rows = []
        for phase, seeds in (("dev", cfg["dev_seeds"]), ("heldout", cfg["heldout_seeds"]), ("final", cfg["final_seeds"])):
            res = [run_seed(a.task, skill, s, cfg, log, phase=phase,
                            perturb_z=perturb(a.task, s) if phase == "heldout" else 0.0) for s in seeds]
            rows.append(dict(phase=phase, success=sum(x["ok"] for x in res), n=len(res),
                             mean_seconds=round(float(np.mean([x["seconds"] for x in res])), 1),
                             mean_frames=round(float(np.mean([x.get("frames") or 0 for x in res])), 1)))
        log("baseline", task=a.task, skill=a.skill, rows=rows)
        (d / "summary.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
