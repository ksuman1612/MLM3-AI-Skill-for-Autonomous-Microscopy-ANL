"""Command line of the skill factory (run from skill_factory/ with the repository's .venv):

    ../.venv/bin/python -m factory run --task tem_autofocus [--config configs/v0.json]
    ../.venv/bin/python -m factory run --task all --config configs/v1.json   # clean run of all 5 tasks (hand-in)
    ../.venv/bin/python -m factory baseline --task tem_autofocus --skill example_skills/tem_autofocus.py
    ../.venv/bin/python -m factory optimize --candidates configs/v1.json [--reuse] [--resume factory_runs/<dir>]
    ../.venv/bin/python -m factory report
    ../.venv/bin/python -m factory bench <skills_folder> --first-seed 320 --seeds 10 [--fresh-twin]   # organisers' way
"""
from __future__ import annotations

import argparse
import json
import platform
import subprocess
import shutil
import time

import numpy as np

from . import HERE, SF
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
    try:
        cpu = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip()
        mem = int(subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True).stdout) / 2 ** 30
        return "%s, %s cores, %.0f GB" % (cpu, __import__("os").cpu_count(), mem)
    except Exception:
        return platform.platform()


def new_run(name, cfg):
    d = SF / "factory_runs" / ("%s_%s_%s" % (time.strftime("%Y%m%d-%H%M%S"), cfg["version"], name))
    d.mkdir(parents=True)
    (d / "config.json").write_text(json.dumps(cfg, indent=1))
    log = Log(d / "log.jsonl")
    log("start", name=name, version=cfg["version"], machine=machine(), code=code_version())
    return d, log


def main(argv=None):
    import sys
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
    a = ap.parse_args(argv)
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
    cfg = json.loads((HERE / a.config).read_text())
    if a.cmd == "run" and a.task == "all":     # from scratch: siblings only from this run, then delivered
        if a.resume:
            top = (SF / a.resume).resolve()
            cfg = json.loads((top / (a.tasks or list(TASKS))[0] / "config.json").read_text())   # same version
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
                lines = (d / "log.jsonl").read_text().splitlines()
                idx = [i for i, l in enumerate(lines) if '"event": "llm_call"' in l and '"kind": "draft"' in l]
                if idx:
                    # keep everything up to the draft and the LLM's own runs that ended after it; drop the
                    # factory's evaluation that was interrupted (kept aside in log.interrupted.jsonl)
                    keep = lines[:idx[0] + 1] + [l for l in lines[idx[0] + 1:] if '"event": "tool_' in l]
                    drop = [l for l in lines[idx[0] + 1:] if '"event": "tool_' not in l]
                    (d / "log.interrupted.jsonl").write_text("\n".join(drop) + "\n")
                    (d / "log.jsonl").write_text("\n".join(keep) + "\n")
                    draft = json.loads(lines[idx[0]])
                else:
                    shutil.rmtree(d)
            if draft is None:
                d.mkdir()
                (d / "config.json").write_text(json.dumps(cfg, indent=1))
            log = Log(d / "log.jsonl")
            log("start", name=task, version=cfg["version"], machine=machine(), code=code_version(),
                resumed=draft is not None)
            develop(task, cfg, d, log, skills_dir=skills, resume=draft)
        fb = cfg.get("final_bench")
        if fb:   # the organisers' way, on the twin as development left it (a fresh twin: `factory bench --fresh-twin`)
            from . import bench
            r, rescored, starts = bench.run(str(skills), range(fb["first_seed"], fb["first_seed"] + fb["seeds"]), None, 7524)
            rep = dict(seeds=[fb["first_seed"], fb["first_seed"] + fb["seeds"] - 1], fresh_twin=False,
                       **bench.report(r, rescored, starts))
            (top / "bench_report.json").write_text(json.dumps(rep, indent=1, default=float))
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
        (d / "summary.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
