"""Final check the way the organisers score: their bench (mlm3.skills.evaluate, unchanged) on a folder of skills, all
tasks in their order on one twin, new seeds, their check as written. It also records, for the tasks whose answer key
assumes stage reading = specimen position (evaluations.EVAL[task]["answer_frame"]), the twin's hidden stage offset
measured right after prepare, and rescores the same output in the frame the skill can see ("true view"). Since the
organisers' bench of 17 Dec 2026 their check grades in that frame itself and no task sets answer_frame, so the true
view equals their verdict; the start-state record and the time flags remain.

    pixi run python -m factory bench <skills_folder> --first-seed 320 --seeds 10 [--tasks ...] [--fresh-twin]

Writes <folder>/result.json (the organisers' file, unchanged) and <folder>/bench_report.json: per task the
organisers' verdict and the true-view verdict, mean and worst run time, runs over 300 s, and both total scores.
--fresh-twin starts a new twin for this bench and stops it afterwards (refused if a twin already answers)."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from . import DEFAULT_PORT, ROOT, llm, twin_port
from .evaluations import EVAL, hidden_stage_offset

SLOW_S = 300.0


def twin_up(port):
    from mlm3 import skills
    try:
        skills.metrics(skills.connect(port))
        return True
    except Exception:
        return False


def start_twin(port, logfile):
    if twin_up(port):
        raise SystemExit("a twin already answers on port %d; stop it first or run without --fresh-twin" % port)
    d = Path(os.environ.get("EDMORE", ROOT / "EDMORE")) / "vendor" / "talos-twin"
    # --port and --link-port: without them a twin started for --port 7541 would still listen on 7524 and the wait
    # below would never end. port + 1000 for the link port is the convention this repository's factory/twin.py uses.
    # --no-workbench: the workbench page always binds 8780, so without it a second twin on this machine refuses to
    # start however the AutoScript port is set. The bench needs no page.
    p = subprocess.Popen([sys.executable, "-m", "tem_twin3", "--headless", "--no-browser", "--no-workbench",
                          "--engine", "python", "--port", str(port), "--link-port", str(port + 1000)],
                         cwd=str(d), stdout=open(logfile, "w", encoding="utf-8"), stderr=subprocess.STDOUT, start_new_session=True)
    for _ in range(120):
        if p.poll() is not None:
            raise SystemExit("the twin exited at start; see %s" % logfile)
        if twin_up(port):
            return p
        time.sleep(2)
    p.terminate()
    raise SystemExit("the twin did not answer within 240 s; see %s" % logfile)


def run(folder, seeds, tasks, port):
    from mlm3 import skills
    orig_prepare, orig_check = skills.prepare, skills.check
    rescored, cur, starts = {}, {}, {}

    def prepare(m, task, seed):
        p, t = orig_prepare(m, task, seed)
        try:     # the start state the skill really gets on the bench (twin truth, every numeric metric)
            mt = skills.metrics(m)
            starts.setdefault(task, []).append(dict(seed=seed, **{k: v for k, v in mt.items()
                                                                   if isinstance(v, (int, float)) and not isinstance(v, bool)}))
        except Exception as ex:
            starts.setdefault(task, []).append(dict(seed=seed, error=repr(ex)))
        cur.clear()
        if EVAL.get(task, {}).get("answer_frame"):
            cur.update(seed=seed, offset=hidden_stage_offset(m, skills))
        return p, t

    def check(m, task, params, truth, result):
        ok, det = orig_check(m, task, params, truth, result)
        if cur and EVAL[task].get("adjust"):
            try:
                p1, t1, o1 = EVAL[task]["adjust"](params, truth, result, cur["offset"])
                ok1, d1 = orig_check(m, task, p1, t1, o1)
                rescored.setdefault(task, {})[cur["seed"]] = dict(d1, ok=bool(ok1), hidden_offset_nm=cur["offset"])
            except Exception as ex:
                rescored.setdefault(task, {})[cur["seed"]] = dict(error=repr(ex), hidden_offset_nm=cur["offset"])
        return ok, det

    skills.prepare, skills.check = prepare, check
    try:
        r = skills.evaluate(folder, seeds, tasks, port)
    finally:
        skills.prepare, skills.check = orig_prepare, orig_check
    Path(folder, "result.json").write_text(json.dumps(r, indent=1, default=float), encoding="utf-8")
    return r, rescored, starts


def start_ranges(starts):
    """Per task and metric: [min, max] over the bench's start states."""
    out = {}
    for task, rows in starts.items():
        keys = sorted({k for row in rows for k in row if k not in ("seed", "error")})
        out[task] = {k: [round(min(row[k] for row in rows if k in row), 4), round(max(row[k] for row in rows if k in row), 4)]
                     for k in keys}
    return out


def report(r, rescored, starts=None):
    rows, tv_scores = {}, []
    for task, t in r["tasks"].items():
        runs = t.get("runs") or []
        if not runs:
            rows[task] = dict(note=t.get("note"), score=0.0)
            tv_scores.append(0.0)
            continue
        secs = [x["seconds"] for x in runs]
        mean_t = float(np.mean(secs))
        row = dict(organisers_ok="%d/%d" % (sum(x["ok"] for x in runs), len(runs)), score=round(t["score"], 3),
                   mean_seconds=round(mean_t, 1), max_seconds=round(max(secs), 1),
                   slow_runs=[x["seed"] for x in runs if x["seconds"] > SLOW_S],
                   errors=[x["seed"] for x in runs if x.get("error")])
        tv = rescored.get(task)
        if tv:
            oks = [bool(tv.get(x["seed"], {}).get("ok", x["ok"])) for x in runs]
            row["true_view_ok"] = "%d/%d" % (sum(oks), len(runs))
            row["true_view_score"] = round(float(np.mean(oks)) / (1 + mean_t / SLOW_S), 3)
            row["true_view_runs"] = tv
        tv_scores.append(row.get("true_view_score", row["score"]))
        rows[task] = row
    flags = ["%s: runs over %d s on seeds %s" % (k, SLOW_S, v["slow_runs"]) for k, v in rows.items() if v.get("slow_runs")]
    flags += ["%s: organisers' check %s vs true view %s" % (k, v["organisers_ok"], v["true_view_ok"])
              for k, v in rows.items() if v.get("true_view_ok") and v["true_view_ok"] != v["organisers_ok"]]
    return dict(score_organisers=round(r["score"], 3), score_true_view=round(float(np.mean(tv_scores)), 3),
                flags=flags, tasks=rows, start_ranges=start_ranges(starts or {}), starts=starts or {})


def main(argv=None):
    ap = argparse.ArgumentParser(prog="factory bench")
    ap.add_argument("folder")
    ap.add_argument("--first-seed", type=int, required=True, help="use seeds never used in development")
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--tasks", nargs="*", default=None, help="default: all tasks, in the organisers' order")
    ap.add_argument("--port", type=int, default=twin_port(),
                    help="twin port (default %d, or FACTORY_TWIN_PORT)" % DEFAULT_PORT)
    ap.add_argument("--fresh-twin", action="store_true")
    a = ap.parse_args(argv)
    folder = Path(a.folder).resolve()
    twin = start_twin(a.port, folder / "bench_twin.log") if a.fresh_twin else None
    try:
        r, rescored, starts = run(str(folder), range(a.first_seed, a.first_seed + a.seeds), a.tasks, a.port)
    finally:
        if twin is not None:
            llm.stop_tree(twin)   # the twin runs in its own session: terminate() left its children behind
    rep = dict(seeds=[a.first_seed, a.first_seed + a.seeds - 1], fresh_twin=a.fresh_twin, **report(r, rescored, starts))
    (folder / "bench_report.json").write_text(json.dumps(rep, indent=1, default=float), encoding="utf-8")
    print("\nscore (organisers' check) %.3f   score (true view) %.3f" % (rep["score_organisers"], rep["score_true_view"]))
    for k, v in rep["tasks"].items():
        print("  %-20s organisers %-6s true view %-6s mean %5s s  worst %5s s" % (
            k, v.get("organisers_ok", "-"), v.get("true_view_ok", "-"), v.get("mean_seconds", "-"), v.get("max_seconds", "-")))
    for f in rep["flags"]:
        print("  FLAG " + f)


if __name__ == "__main__":
    main()
