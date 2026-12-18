"""The developer LLM's workbench: the only shell command it may run (through the wrapper `../tool` that the factory
writes next to its workspace, outside the folder the LLM can edit). It never sees held-out or final seeds.

    ../tool probe FILE.py --seed N [--params JSON] [--save NAME]   run FILE's run(microscope, **params) on the twin
    ../tool test --seed N [--save NAME]                            run the skill as the bench does, with its verdict
    ../tool offline FILE.py [args...]                              run an analysis script, no microscope
    ../tool budget                                                 twin time left

Every twin run starts from the task's real start state for that seed, goes through the same guard as the bench
(forbidden controls raise PermissionError) and costs twin time from a budget per task. --save NAME keeps every
frame with the twin's truth for it in data/NAME.npz (see `load_frames` in the printed help)."""
from __future__ import annotations

import ast
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from . import SF, static_check
from .tasks import TASKS

RUN_DIR = Path(os.environ.get("FACTORY_RUN_DIR", "."))
STATE = RUN_DIR / "tool_state.json"
OFFLINE_EXTRA = {"matplotlib", "glob", "os.path", "re", "csv", "random", "bisect", "heapq", "copy", "base64", "io"}
OFFLINE_BANNED_NAMES = {"eval", "exec", "compile", "__import__", "input", "TemMicroscopeClient"}
OFFLINE_BANNED_ATTRS = {"service", "configuration", "get_value", "set_value", "connect", "system", "popen", "remove",
                        "rmtree", "unlink", "rename", "replace_all"}

LOAD_HELP = """data/NAME.npz (np.load(path, allow_pickle=False)):
  image_000 ...      each frame as the camera returned it
  labels_000 ...     twin truth per pixel, same shape: class id (names in frames[i]["label_names"], e.g. 0 vacuum/hole,
                     1 support film, 2 particle)
  instance_000 ...   twin truth per pixel: id of the particle at that pixel (0 = none); match to frames[i]["objects"]
  frames             JSON list, per frame: stage reading, true view centre (view_nm), pixel size, magnification,
                     true defocus, eucentric error, intensity, ... and "objects": particles in view (id, material,
                     shape, x_nm, y_nm in specimen nm, size_nm, equivalent_diameter_nm)
  run                JSON: task parameters, what run() returned, the check's details
Truth is for developing and checking your method only; the skill itself can never read it."""


def state():
    s = json.loads(STATE.read_text(encoding="utf-8")) if STATE.exists() else {}
    s.setdefault("twin_s_used", 0.0); s.setdefault("runs", 0)
    s.setdefault("twin_s_limit", float(os.environ.get("FACTORY_TOOL_BUDGET_S", "3600")))
    return s


def log(event, **kw):
    with (RUN_DIR / "log.jsonl").open("a", encoding="utf-8") as f:
        f.write(json.dumps(dict(event=event, time=time.strftime("%Y-%m-%d %H:%M:%S"), **kw), default=float) + "\n")


def ws():
    return Path(os.environ["FACTORY_WS"])


def trace_rows(trace, n=40):
    if not trace:
        return "  (no frames)"
    idx = list(range(len(trace))) if len(trace) <= n else sorted(set(np.linspace(0, len(trace) - 1, n).astype(int)))
    rows = []
    for i in idx:
        f = {k: v for k, v in trace[i].items() if k not in ("args",)}
        rows.append("  frame %d: %s" % (i + 1, json.dumps(f, default=float)))
    more = "" if len(trace) <= n else "  (%d of %d frames shown)\n" % (len(idx), len(trace))
    return more + "\n".join(rows)


def twin_run(file, seed, params, save, check):
    task = os.environ["FACTORY_TASK"]
    dev = [int(s) for s in os.environ.get("FACTORY_DEV_SEEDS", "1,2,3,4,5").split(",")]
    if seed not in dev:
        return "refused: seed %d is not a development seed (allowed: %s)" % (seed, dev)
    s = state()
    left = s["twin_s_limit"] - s["twin_s_used"]
    if left <= 0:
        return "refused: the twin budget of this task is used up (%.0f s). Finish with what you have." % s["twin_s_limit"]
    path = ws() / file
    if not path.exists():
        return "no such file: %s" % file
    src = path.read_text(encoding="utf-8")
    probs = static_check.check(src, task) if check else static_check.check_probe(src)
    if probs:
        return "the file did not pass the factory's checks (no twin run):\n" + "\n".join("- " + p for p in probs)
    cmd = [sys.executable, "-m", "factory.runner", "--task", task, "--seed", str(seed), "--skill", str(path),
           "--params", json.dumps(params or {})] + (["--vary-state", "--vary-z-um", os.environ.get("FACTORY_VARY_Z_UM", "20")]
                                                if os.environ.get("FACTORY_VARY_STATE") else [])
    if save:
        (ws() / "data").mkdir(exist_ok=True)
        cmd += ["--save", str(ws() / "data" / (Path(save).stem + ".npz"))]
    if not check:
        cmd += ["--no-check"]
    t0 = time.time()
    limit = min(float(os.environ.get("FACTORY_RUN_TIMEOUT_S", "900")), left) + 120
    env = dict(os.environ, FACTORY_TRACE_N="400")
    try:
        p = subprocess.run(cmd, cwd=str(SF), capture_output=True, text=True, timeout=limit, env=env)
        line = [l for l in p.stdout.splitlines() if l.startswith("@@RESULT@@")]
        r = json.loads(line[-1][10:]) if line else {"error": "runner failed: " + (p.stderr or p.stdout)[-1500:]}
    except subprocess.TimeoutExpired:
        r = {"error": "killed after %.0f s (run time limit or budget)" % limit}
    used = round(time.time() - t0, 1)
    s["twin_s_used"] += used; s["runs"] += 1
    STATE.write_text(json.dumps(s), encoding="utf-8")
    log("tool_twin_run", task=task, kind="test" if check else "probe", file=file, seed=seed, params=params,
        ok=r.get("ok"), seconds=r.get("seconds"), twin_seconds=used, frames=r.get("frames"), moves=r.get("moves"),
        details=r.get("details"), error=r.get("error"))
    out = []
    if check:
        out.append("VERDICT seed %d: %s   check details: %s" % (seed, "PASS" if r.get("ok") else "FAIL",
                                                               json.dumps(r.get("details"), default=float)))
    out.append("task parameters given to run: %s" % json.dumps(r.get("params"), default=float))
    out.append("start state (truth): %s" % json.dumps(r.get("start"), default=float))
    out.append("run time %s s, %s frames, %s stage moves, controls set: %s" % (
        r.get("seconds"), r.get("frames"), r.get("moves"), json.dumps(r.get("sets"), default=float)[:400]))
    if r.get("error"):
        out.append("ERROR:\n  " + r["error"].replace("\n", "\n  "))
    out.append("returned: " + json.dumps(r.get("returned"), default=float)[:2500])
    if r.get("diagnostics"):
        out.append("diagnostics (truth): " + json.dumps(r["diagnostics"], default=float))
    out.append("per frame (ground truth at each acquisition):\n" + trace_rows(r.get("trace")))
    if r.get("saved"):
        out.append("saved: data/%s  (frames + truth; `../tool offline` scripts can load it)" % Path(r["saved"]).name)
    out.append("twin budget: %.0f s used of %.0f s (this run %.0f s)" % (s["twin_s_used"], s["twin_s_limit"], used))
    return "\n".join(out)


def offline_problems(src, local):
    try:
        tree = ast.parse(src)
    except SyntaxError as ex:
        return ["syntax error line %s: %s" % (ex.lineno, ex.msg)]
    ok = static_check.ALLOWED_IMPORTS | OFFLINE_EXTRA | set(local)
    probs = []
    for node in ast.walk(tree):
        mods = []
        if isinstance(node, ast.Import):
            mods = [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            mods = [node.module or ""]
        for mname in mods:
            if mname.split(".")[0] not in ok and mname not in ok:
                probs.append("import not allowed offline: %s (line %d)" % (mname, node.lineno))
        if isinstance(node, ast.Name) and node.id in OFFLINE_BANNED_NAMES:
            probs.append("not allowed offline: %s (line %d)" % (node.id, node.lineno))
        elif isinstance(node, ast.Attribute) and node.attr in OFFLINE_BANNED_ATTRS:
            probs.append("not allowed offline: .%s (line %d)" % (node.attr, node.lineno))
    return probs


def offline(file, args):
    path = ws() / file
    if not path.exists():
        return "no such file: %s" % file
    local = [p.stem for p in ws().glob("*.py")]
    probs = []
    for p in ws().glob("*.py"):      # every local module the script could import
        src = p.read_text(encoding="utf-8")
        if p.stem in TASKS and p != path:       # skill files: the skill rules (they may import the microscope client)
            probs += ["%s: %s" % (p.name, q) for q in static_check.check(src, p.stem)]
        else:
            probs += ["%s: %s" % (p.name, q) for q in offline_problems(src, local)]
    if probs:
        return "refused by the offline checks:\n" + "\n".join("- " + q for q in probs)
    t0 = time.time()
    env = {"PATH": os.environ.get("PATH", ""), "MPLBACKEND": "Agg", "HOME": str(ws()), "OMP_NUM_THREADS": "4"}
    try:
        p = subprocess.run([sys.executable, "-E", "-s", str(path), *args], cwd=str(ws()), capture_output=True,
                           text=True, timeout=float(os.environ.get("FACTORY_OFFLINE_TIMEOUT_S", "300")), env=env)
        text = (p.stdout + ("\nSTDERR:\n" + p.stderr[-3000:] if p.returncode else ""))
    except subprocess.TimeoutExpired:
        text = "killed: longer than the offline limit"
    log("tool_offline_run", task=os.environ.get("FACTORY_TASK"), file=file, seconds=round(time.time() - t0, 1))
    if len(text) > 8000:
        text = text[:4000] + "\n... (%d characters cut) ...\n" % (len(text) - 8000) + text[-4000:]
    return text or "(no output)"


def session_footer():
    """The LLM session is stopped at a time limit; tell the developer how much is left after every command, so it
    can leave the skill complete and STATUS.md current before the cut-off (the factory writes session.json)."""
    f = RUN_DIR / "session.json"
    if not f.exists():
        return ""
    s = json.loads(f.read_text(encoding="utf-8"))
    used, lim = (time.time() - s["start"]) / 60, s["limit_s"] / 60
    out = "[session time: %.0f of %.0f min used]" % (used, lim)
    if lim - used < 10:
        out += (" Less than 10 min left: make sure %s.py is complete and runs, and STATUS.md is current; the session "
                "is stopped at the limit." % os.environ.get("FACTORY_TASK", "the skill"))
    return out


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help", "help"):
        print(__doc__ + "\n" + LOAD_HELP); return
    cmd, rest = argv[0], argv[1:]

    def opt(name, default=None):
        if name in rest:
            i = rest.index(name); v = rest[i + 1]; del rest[i:i + 2]; return v
        return default
    if cmd in ("probe", "test"):
        seed = int(opt("--seed", "1")); save = opt("--save"); params = json.loads(opt("--params", "{}"))
        file = rest[0] if (cmd == "probe" and rest) else os.environ["FACTORY_TASK"] + ".py"
        print(twin_run(file, seed, params, save, check=(cmd == "test")))
    elif cmd == "offline":
        print(offline(rest[0], rest[1:]) if rest else "usage: ../tool offline FILE.py [args]")
    elif cmd == "budget":
        s = state(); print("twin budget: %.0f s used of %.0f s, %d runs" % (s["twin_s_used"], s["twin_s_limit"], s["runs"]))
    else:
        print("unknown command %r\n%s" % (cmd, __doc__))
    foot = session_footer()
    if foot:
        print(foot)


if __name__ == "__main__":
    main()
