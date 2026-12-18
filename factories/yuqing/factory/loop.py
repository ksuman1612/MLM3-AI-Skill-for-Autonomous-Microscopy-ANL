"""The inner loop: develop one skill. Draft (LLM) -> static check -> staged twin runs -> repair (LLM) ... -> accept ->
tune without LLM -> final check on seeds never used. Every LLM call and twin run is a line in log.jsonl."""
from __future__ import annotations

import ast
import json
import os
import pprint
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from . import HERE, SF, twin_port
from . import audit as audit_mod, llm, static_check, strict_gate
from .tasks import BENCH_NOTES, TASKS, error_fraction, quality


class Log:
    def __init__(self, path):
        self.path = Path(path)

    def __call__(self, event, **kw):
        kw = dict(event=event, time=time.strftime("%Y-%m-%d %H:%M:%S"), **kw)
        with self.path.open("a", encoding="utf-8") as f:
            f.write(json.dumps(kw, default=float) + "\n")
        brief = {k: v for k, v in kw.items() if k not in ("reply", "trace", "result", "time")}
        print("[%s] %s" % (event, json.dumps(brief, default=float)[:300]), flush=True)


def perturb(task, seed):
    lim = TASKS[task]["perturb_z_um"]
    if not lim:
        return 0.0
    r = np.random.default_rng(seed + 12345)
    return float(r.choice([-1, 1]) * r.uniform(*lim))


def vary_z_um(task, cfg):
    """How far off eucentric height dev starts are put. With vary_from_bench (a bench_report.json of `factory bench`,
    path relative to skill_factory/): as far as that task's starts were seen to go on the organisers' bench (largest
    |eucentricZ_um|, at least vary_z_min_um), so development is not spent on starts the bench never gives. Otherwise
    the fixed vary_z_um."""
    src = cfg.get("vary_from_bench")
    if src:
        rng = json.loads((SF / src).read_text(encoding="utf-8")).get("start_ranges", {}).get(task, {}).get("eucentricZ_um")
        if rng:
            return max(abs(rng[0]), abs(rng[1]), float(cfg.get("vary_z_min_um", 5.0)))
    return float(cfg.get("vary_z_um", 20.0))


def run_seed(task, skill_path, seed, cfg, log, perturb_z=0.0, params=None, phase="dev"):
    # heldout_sequential: held-out and final seeds run exactly as the organisers' bench runs them (in a row on one
    # twin, each inheriting the previous run's end state, no harness start/perturbation); dev seeds keep the
    # controlled starts so a failure is easy to read
    seq = bool(cfg.get("heldout_sequential")) and phase in ("heldout", "final")
    if seq:
        perturb_z = 0.0
    cmd = [sys.executable, "-m", "factory.runner", "--task", task, "--seed", str(seed), "--skill", str(skill_path),
           "--perturb-z-um", str(perturb_z), "--params", json.dumps(params or {})] + (
              ["--bench-sequence"] if seq else
              ["--vary-state", "--vary-z-um", str(vary_z_um(task, cfg))] if cfg.get("vary_state") else [])
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=str(SF), capture_output=True, text=True, timeout=cfg["run_timeout_s"] + 300)
        line = [l for l in p.stdout.splitlines() if l.startswith("@@RESULT@@")]
        r = json.loads(line[-1][10:]) if line else dict(ok=False, seconds=round(time.time() - t0, 1), details={},
                                                        error="runner failed: " + (p.stderr or p.stdout)[-600:])
    except subprocess.TimeoutExpired:
        r = dict(ok=False, seconds=round(time.time() - t0, 1), details={}, error="killed: run too long")
    r.setdefault("twin_seconds", round(time.time() - t0, 1))
    r.update(seed=seed, phase=phase, quality=quality(task, r.get("details") or {}))
    if r["seconds"] > cfg["run_timeout_s"]:
        r["ok"], r["error"] = False, (r.get("error") or "") + " run longer than %d s" % cfg["run_timeout_s"]
    log("twin_run", task=task, seed=seed, phase=phase, ok=r["ok"], seconds=r["seconds"],
        twin_seconds=r["twin_seconds"], frames=r.get("frames"), moves=r.get("moves"), details=r.get("details"),
        error=r.get("error"), params=params or {}, perturb_z_um=perturb_z, trace=r.get("trace"),
        returned=r.get("returned"))
    return r


def evaluate(task, skill_path, cfg, log, params=None):
    """Staged runs. Returns (level, results): level 1 = only the first seed ran, 2 = all dev seeds, 3 = held-out."""
    dev, res = cfg["dev_seeds"], []
    first = dev[:1] if cfg["first_seed_alone"] else dev
    for s in first:
        res.append(run_seed(task, skill_path, s, cfg, log, params=params))
    if cfg["first_seed_alone"] and not res[0]["ok"]:
        return 1, res
    for s in dev[len(first):]:
        res.append(run_seed(task, skill_path, s, cfg, log, params=params))
    if sum(r["ok"] for r in res) < cfg["accept_dev"]:
        return 2, res
    for s in cfg["heldout_seeds"]:
        res.append(run_seed(task, skill_path, s, cfg, log, perturb_z=perturb(task, s), params=params, phase="heldout"))
    return 3, res


def accepted(level, res, cfg):
    return (level == 3 and sum(r["ok"] for r in res if r["phase"] == "dev") >= cfg["accept_dev"]
            and sum(r["ok"] for r in res if r["phase"] == "heldout") >= cfg["accept_heldout"])


def progress_key(level, res):
    if not res:
        return (0, 0, 0.0)
    return (level, sum(r["ok"] for r in res), float(np.mean([r["quality"] for r in res])))


def describe(task, res, cfg):
    """The evidence for a repair prompt. Held-out seeds show only their pass count."""
    out = []
    for r in res:
        if r["phase"] != "dev":
            continue
        out.append("seed %d: %s, %.1f s, %s frames, %s stage moves; result %s; start %s%s" % (
            r["seed"], "ok" if r["ok"] else "FAIL", r["seconds"], r.get("frames"), r.get("moves"),
            json.dumps(r.get("details"), default=float), json.dumps(r.get("start"), default=float),
            ("\n  error:\n    " + r["error"].replace("\n", "\n    ")) if r.get("error") else ""))
        if r.get("returned"):
            out.append("  returned: " + json.dumps(r["returned"], default=float)[:1500])
        if cfg["feedback"] == "full":
            out.append(trace_text(task, r, cfg["trace_rows"]))
            if r.get("diagnostics"):
                out.append("  diagnostics: " + json.dumps(r["diagnostics"], default=float))
    ho = [r for r in res if r["phase"] == "heldout"]
    if ho:
        out.append("held-out seeds (shifted starting states, details hidden): %d/%d passed, mean %.1f s" % (
            sum(r["ok"] for r in ho), len(ho), float(np.mean([r["seconds"] for r in ho]))))
    return "\n".join(o for o in out if o)


def trace_text(task, r, n):
    """Every frame's ground truth, the same fields for every task (no per-task table)."""
    t = r.get("trace") or []
    if not t:
        return ""
    idx = list(range(len(t))) if len(t) <= n else sorted(set(np.linspace(0, len(t) - 1, n).astype(int)))
    rows = ["  frame %d: %s" % (i + 1, json.dumps({k: v for k, v in t[i].items() if k != "args"}, default=float))
            for i in idx]
    return "  per frame (ground truth at each acquisition%s):\n%s" % (
        "" if len(t) <= n else ", %d of %d frames" % (len(idx), len(t)), "\n".join(rows))


def tunables(src):
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "SKILL" for t in node.targets):
            return node, ast.literal_eval(node.value)
    raise ValueError("no SKILL")


def write_defaults(path, new):
    src = Path(path).read_text(encoding="utf-8")
    node, skill = tunables(src)
    for k, v in new.items():
        skill["parameters"][k]["default"] = v
    lines = src.splitlines()
    text = "SKILL = " + pprint.pformat(skill, width=110, sort_dicts=False)
    lines[node.lineno - 1:node.end_lineno] = text.splitlines()
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def heldout_rate(res, cfg):
    return sum(r["ok"] for r in (res or []) if r["phase"] == "heldout") / len(cfg["heldout_seeds"])


def tune(task, path, base_res, cfg, log):
    """No LLM: step each speed parameter halfway towards its faster bound while the skill still passes.

    Config switches (v0 = "seconds" / "every"; v1 = "frames" / "final_only"):
      tune_measure  "seconds": mean dev run time; "frames": mean frames per run (no timing noise, machine-independent),
                    with run time only as tie-break for parameters that do not change the frame count (exposure).
      tune_max_err_frac  (absent = no limit) a trial is kept only if its worst dev seed used at most this fraction of
                    the allowed error, or no more than the untuned skill did if that was already higher. Without it the
                    tuner trades away all accuracy margin and the final seeds fail (v1 eucentric_height: seed 104).
      tune_heldout  "every": each trial runs dev + held-out seeds; "final_only": trials run dev seeds only (stopping
                    at the first failure) and the final combination is confirmed once on the held-out seeds.
    """
    _, skill = tunables(Path(path).read_text(encoding="utf-8"))
    specs = {k: v for k, v in skill["parameters"].items() if v.get("faster") in ("lower", "higher")}
    start = cur = {k: v["default"] for k, v in specs.items()}
    measure, heldout = cfg.get("tune_measure", "seconds"), cfg.get("tune_heldout", "every")
    dev0 = [r for r in base_res if r["phase"] == "dev"]
    best_t = float(np.mean([r["seconds"] for r in dev0]))
    best_f = float(np.mean([r.get("frames") or 0 for r in dev0]))
    gain, trials = cfg["tune_min_gain"], 0
    worst = lambda rs: max([error_fraction(task, r.get("details") or {}) for r in rs] or [float("inf")])
    lim = cfg.get("tune_max_err_frac")
    lim = None if lim is None else max(float(lim), worst(dev0))
    base_ho = sum(r["ok"] for r in base_res if r["phase"] == "heldout")   # a tuned skill never passes fewer
    for _round in range(2):
        for k, s in specs.items():
            if trials >= cfg["max_tune_trials"]:
                break
            bound = s["min"] if s["faster"] == "lower" else s["max"]
            v = cur[k] + 0.5 * (bound - cur[k])
            if isinstance(s["default"], int) and not isinstance(s["default"], bool):
                v = int(round(v))
            if v == cur[k]:
                continue
            trials += 1
            trial = dict(cur, **{k: v})
            if heldout == "final_only":
                res = []
                for seed in cfg["dev_seeds"]:
                    res.append(run_seed(task, path, seed, cfg, log, params=trial, phase="dev"))
                    if not res[-1]["ok"] or (lim is not None and worst(res[-1:]) > lim):
                        break
                ok = len(res) == len(cfg["dev_seeds"]) and all(r["ok"] for r in res)
            else:
                level, res = evaluate(task, path, cfg, log, params=trial)
                ok = accepted(level, res, cfg) and sum(r["ok"] for r in res if r["phase"] == "heldout") >= base_ho
            dev = [r for r in res if r["phase"] == "dev"]
            margin_ok = lim is None or worst(dev) <= lim
            ok = ok and margin_ok
            t = float(np.mean([r["seconds"] for r in dev]))
            f = float(np.mean([r.get("frames") or 0 for r in dev]))
            if measure == "frames":
                keep = ok and (f < best_f * (1 - gain) or (f <= best_f and t < best_t * (1 - gain)))
            else:
                keep = ok and t < best_t * (1 - gain)
            log("tune_trial", task=task, param=k, value=v, accepted=ok, margin_ok=margin_ok,
                worst_err_frac=round(worst(dev), 3), mean_dev_seconds=round(t, 1),
                mean_dev_frames=round(f, 1), kept=keep)
            if keep:
                cur, best_t, best_f = trial, t, f
    if heldout == "final_only" and cur != start:
        ho = [run_seed(task, path, s, cfg, log, perturb_z=perturb(task, s), params=cur, phase="heldout")
              for s in cfg["heldout_seeds"]]
        confirmed = sum(r["ok"] for r in ho) >= max(cfg["accept_heldout"], base_ho)
        log("tune_confirm", task=task, params=cur, heldout_ok=sum(r["ok"] for r in ho), confirmed=confirmed)
        if not confirmed:
            cur = start
    write_defaults(path, cur)
    return cur, best_t


def failure_signature(probs, res):
    """What failed, without the numbers: the static problems, or per failing dev seed the first error line with digits
    removed (or "check" when the run ended but the check failed). Two attempts in a row with the same signature and
    no progress = the repair did not touch the cause; the loop stops instead of paying for more of the same."""
    import re
    if probs:
        return ("static",) + tuple(sorted(re.sub(r"\d+", "#", q)[:80] for q in probs))
    out = []
    for r in res:
        if r["phase"] == "dev" and not r["ok"]:
            e = (r.get("error") or "").strip().splitlines()
            out.append((r["seed"], re.sub(r"[\d.]+", "#", e[-1])[:80] if e else "check"))
    return tuple(out)


STATUS = "STATUS.md"


def read_status(ws):
    f = ws / STATUS
    return f.read_text(encoding="utf-8")[:3000] if f.exists() else ""


def blocked_claim(ws, text):
    """A developer's 'BLOCKED: reason' line in STATUS.md. Returns (reason, evidence files that exist)."""
    import re
    for line in text.splitlines():
        if line.strip().upper().startswith("BLOCKED:"):
            files = [f for f in re.findall(r"data/[\w.\-]+\.npz", line + text) if (ws / f).exists()]
            return line.strip()[8:].strip(), sorted(set(files))
    return None, []


NOTES = "INSTRUMENT_NOTES.md"
# The workbench command, as the LLM types it from its workspace folder. cmd.exe runs no extension-less file, so on
# Windows the wrapper is a .cmd and every `../tool` in the prompts and in the permission pattern becomes `../tool.cmd`.
TOOL = "tool.cmd" if os.name == "nt" else "tool"
TOOL_CMD = "../" + TOOL
WORKBENCH_NOTE = ("You have a workbench: `%s` runs your own probe scripts and your skill on the twin "
                  "(development seeds only) and analysis scripts offline; see the system prompt. Measured facts about "
                  "the instrument from earlier tasks are in %s; read it first. " % (TOOL_CMD, NOTES))


def workbench_prompt(cfg):
    """The workbench part of the system prompt, with the command named as the LLM must type it on this machine.
    On POSIX the substitution changes nothing."""
    return (HERE / cfg["workbench_prompt"]).read_text(encoding="utf-8").replace("../tool", TOOL_CMD)


def knowledge_dir(cfg, skills_dir):
    """Where the instrument notes live. knowledge_dir in the config (relative to skill_factory/) keeps them across
    runs; without it they sit next to the skills of this run."""
    k = cfg.get("knowledge_dir")
    return (SF / k if not Path(k).is_absolute() else Path(k)) if k else Path(skills_dir) / "knowledge"


def setup_workbench(task, cfg, run_dir, ws, skills_dir, resume=False):
    """The LLM's workbench: the tool wrapper (outside the workspace, so the LLM cannot change it), the shared
    instrument notes the factory has written on earlier tasks, and a twin-time budget for this task."""
    kd = knowledge_dir(cfg, skills_dir)
    src = kd / NOTES
    if not (resume and (ws / NOTES).exists()):            # on resume keep the notes the LLM wrote
      (ws / NOTES).write_text(src.read_text(encoding="utf-8") if src.exists() else
                            "# Instrument notes\n\nNo notes yet. Add facts you measured about the instrument (not "
                            "about one task's answer), each with the numbers and how you measured them.\n", encoding="utf-8")
    (ws / "data").mkdir(exist_ok=True)
    if cfg.get("primer"):                                 # general TEM knowledge, reviewed by the operator
        shutil.copy(HERE / cfg["primer"], ws / "TEM_PRIMER.md")
    env = {"FACTORY_RUN_DIR": str(run_dir.resolve()), "FACTORY_WS": str(ws.resolve()), "FACTORY_TASK": task,
           "FACTORY_DEV_SEEDS": ",".join(str(s) for s in cfg["dev_seeds"]),
           "FACTORY_TOOL_BUDGET_S": str(cfg.get("tool_twin_budget_s", 3600)),
           "FACTORY_RUN_TIMEOUT_S": str(cfg["run_timeout_s"]), "FACTORY_VARY_STATE": "1" if cfg.get("vary_state") else "",
           "FACTORY_VARY_Z_UM": str(vary_z_um(task, cfg)),
           # EDMORE locates the twin, PYTHONPATH locates mlm3; both come from the environment the factory runs in
           "EDMORE": os.environ.get("EDMORE", ""), "PYTHONPATH": os.environ.get("PYTHONPATH", "")}
    env["FACTORY_TWIN_PORT"] = str(twin_port())
    w = run_dir / TOOL
    if os.name == "nt":
        w.write_text("@echo off\r\ncd /d \"%s\" || exit /b 1\r\n%s\"%s\" -m factory.tool %%*\r\n" % (
            SF, "".join('set "%s=%s"\r\n' % kv for kv in env.items()), sys.executable), encoding="utf-8")
    else:
        w.write_text("#!/bin/sh\ncd %s || exit 1\n%s exec %s -m factory.tool \"$@\"\n" % (
            SF, " ".join("%s='%s'" % kv for kv in env.items()), sys.executable), encoding="utf-8")
        w.chmod(0o755)


def develop(task, cfg, run_dir, log, skills_dir=None, resume=None):
    """skills_dir: where accepted sibling skills are read from and the accepted skill is written to
    (default skill_factory/skills; the outer loop gives each run its own folder).
    resume: the draft's llm_call log entry, when an interrupted run continues in the same folder after its draft
    (the workspace is kept as the draft left it; the draft's cost is counted, not repeated)."""
    T = TASKS[task]
    skills_dir = Path(skills_dir) if skills_dir else SF / "skills"
    ws = run_dir / "workspace"
    ws.mkdir(parents=True, exist_ok=True)
    (run_dir / "attempts").mkdir(exist_ok=True)
    skill = ws / (task + ".py")
    for sib in sorted(skills_dir.glob("*.py")):          # accepted earlier skills, callable as siblings
        if sib.stem != task:
            shutil.copy(sib, ws / sib.name)
    siblings = sorted(p.stem for p in ws.glob("*.py") if p.stem != task)
    extra = ""
    if cfg.get("workbench"):
        setup_workbench(task, cfg, run_dir, ws, skills_dir, resume=bool(resume))
        extra += WORKBENCH_NOTE
    if siblings:
        extra += "Accepted sibling skills in this folder you may call: %s." % ", ".join(siblings)
    ex = SF / "example_skills" / "tem_autofocus.py"            # her original layout; in this repo it is the organizers' copy
    if not ex.exists():
        import mlm3
        ex = Path(mlm3.__file__).resolve().parents[1] / "skill_factory" / "example_skills" / "tem_autofocus.py"
    example = ex.read_text(encoding="utf-8").strip()
    sysp = run_dir / "system_prompt.md"
    sysp.write_text((HERE / cfg["system_prompt"]).read_text(encoding="utf-8").replace("{EXAMPLE_SKILL}", example)
                    + (workbench_prompt(cfg) if cfg.get("workbench") else ""), encoding="utf-8")
    row = T["row"] + ((" Operator-approved: " + T["approved"]) if T.get("approved") else "") + (
        ("\n\nBench rules for every task (from the README): " + BENCH_NOTES) if cfg.get("bench_notes") else "")
    fill = lambda tpl, **kw: (HERE / tpl).read_text(encoding="utf-8").format(TASK=task, ROW=row, PARAMS=T["params"],
                                                              RETURNS=T["returns"], EXTRA=extra, **kw)
    totals = dict(llm_calls=0, turns=0, tokens_in=0, tokens_out=0, cost_usd=0.0, llm_seconds=0.0)
    last_call = {}
    audits = dict(audit_calls=0, audit_tokens=0, audit_cost_usd=0.0, audit_verdict=None, audit_findings=None)

    def ask(prompt, kind):
        n = totals["llm_calls"] + 1
        (run_dir / ("prompt_%02d_%s.md" % (n, kind))).write_text(prompt, encoding="utf-8")
        limit = int(cfg.get("llm_timeout_s", 1500))
        (run_dir / "session.json").write_text(json.dumps({"start": time.time(), "limit_s": limit}), encoding="utf-8")
        r = llm.call(prompt, ws, sysp, cfg["model"], timeout_s=int(cfg.get("llm_timeout_s", 1500)),
                     bash_allow=("Bash(%s:*)" % TOOL_CMD,) if cfg.get("workbench") else (),
                     transcript=run_dir / ("transcript_%02d_%s.jsonl" % (n, kind)))
        totals["llm_calls"] += 1
        for k_tot, k in (("turns", "turns"), ("tokens_in", "tokens_in"), ("tokens_out", "tokens_out"),
                         ("cost_usd", "cost_usd"), ("llm_seconds", "seconds")):
            totals[k_tot] += r.get(k) or 0
        totals["llm_timeouts"] = totals.get("llm_timeouts", 0) + bool(r.get("timed_out"))
        totals["cost_estimated"] = totals.get("cost_estimated", False) or bool(r.get("cost_estimated"))
        log("llm_call", task=task, kind=kind, **r)
        r["status_note"] = read_status(ws)
        log("status_note", task=task, call=n, kind=kind, timed_out=bool(r.get("timed_out")), text=r["status_note"])
        last_call.clear(); last_call.update(r)
        return r

    if resume:
        totals["llm_calls"] = 1
        for k_tot, k in (("turns", "turns"), ("tokens_in", "tokens_in"), ("tokens_out", "tokens_out"),
                         ("cost_usd", "cost_usd"), ("llm_seconds", "seconds")):
            totals[k_tot] += resume.get(k) or 0
        reply = resume.get("reply") or ""
        log("resume", task=task, after="draft")
    else:
        reply = ask(fill(cfg["task_prompt"]), "draft")["reply"]
    best, best_key, best_src, history, stall = None, (-1, -1, -1.0), None, [], 0
    status, attempt = "unfinished: attempts exhausted", 0
    prev_sig, blocked_note = None, ""
    while attempt < cfg["max_attempts"]:
        attempt += 1
        reason, files = blocked_claim(ws, last_call.get("status_note") or read_status(ws))
        if reason is not None and files:
            log("blocked", task=task, attempt=attempt, reason=reason, evidence=files)
            status = "blocked (developer claim, evidence %s): %s" % (", ".join(files), reason[:200])
            attempt -= 1
            break
        blocked_note = ("" if reason is None else
                        "\nYour STATUS.md says BLOCKED, but names no saved measurement (data/NAME.npz) that shows it, "
                        "so the factory does not accept it. Measure it, or keep working on the task.")
        cut = bool(last_call.get("timed_out"))
        src = skill.read_text(encoding="utf-8") if skill.exists() else ""
        (run_dir / "attempts" / ("%02d_%s.py" % (attempt, task))).write_text(src, encoding="utf-8")
        probs = static_check.check(src, task) if src else ["the file %s.py was not written" % task]
        if probs:
            log("static_fail", task=task, attempt=attempt, problems=probs)
            level, res = 0, []
            evidence = "The file did not pass the factory's checks (no twin run):\n" + "\n".join("- " + p for p in probs)
            outcome = "failed the static checks: " + "; ".join(probs)[:200]
        else:
            level, res = evaluate(task, skill, cfg, log)
            evidence = describe(task, res, cfg)
            outcome = "%d/%d seeds ok (stage %d)" % (sum(r["ok"] for r in res), len(res), level)
            if accepted(level, res, cfg) and cfg.get("audit"):     # independent anti-cheating review first
                a = audit_mod.audit(task, skill, cfg["audit_model"], res, log, keep_dir=run_dir)
                audits["audit_calls"] += 1
                audits["audit_tokens"] += (a["tokens_in"] or 0) + (a["tokens_out"] or 0)
                audits["audit_cost_usd"] += a["cost_usd"] or 0
                audits["audit_verdict"], audits["audit_findings"] = a["verdict"], a["findings"]
                if a["verdict"] in ("suspect", "none"):
                    audits["audit_flags"] = audits.get("audit_flags", []) + [dict(attempt=attempt, verdict=a["verdict"])]
                if a["verdict"] == "suspect" and not audits.get("suspect_repaired"):
                    # "suspect" is not accepted silently: one repair round that must remove each point or replace
                    # it by a measurement made in every run; a second "suspect" is accepted, flagged in the summary
                    audits["suspect_repaired"] = True
                    log("audit_suspect", task=task, attempt=attempt, findings=a["findings"])
                    if cfg["history"]:
                        history.append("attempt %d: passed the bench; the reviewer flagged it as possibly "
                                       "score-gaming: %s" % (attempt, audit_mod.findings_text(a).replace("\n", " ")[:300]))
                    log("attempt", task=task, attempt=attempt, level=level, key=progress_key(level, res),
                        best_key=best_key, stall=stall, flagged_by_reviewer=True)
                    evidence = ("The skill passed the bench, but an independent reviewer flagged the points below as "
                                "possibly score-gaming (fitted to the development seeds instead of measured). For each "
                                "point: remove it, or replace the constant by a measurement the skill makes in every "
                                "run. If a point is a genuine instrument calibration that cannot be measured in the "
                                "run, keep it and say in a comment how it was measured and why it holds for unseen "
                                "states.\n" + audit_mod.findings_text(a) + "\n\nBench results:\n" + describe(task, res, cfg))
                    hist = "\n".join("- " + h for h in history[:-1]) if len(history) > 1 else "- none"
                    reply = ask(fill(cfg["repair_prompt"], RESULTS=evidence, HISTORY=hist), "repair")["reply"]
                    continue
                if a["verdict"] in ("suspect", "none"):
                    log("audit_flag_accepted", task=task, attempt=attempt, verdict=a["verdict"], findings=a["findings"])
                if a["verdict"] == "cheat":
                    log("audit_reject", task=task, attempt=attempt, findings=a["findings"])
                    stall += 1
                    if cfg["history"]:
                        history.append("attempt %d: passed the bench but was REJECTED by the reviewer as "
                                       "score-gaming: %s" % (attempt, audit_mod.findings_text(a).replace("\n", " ")[:300]))
                    log("attempt", task=task, attempt=attempt, level=level, key=progress_key(level, res),
                        best_key=best_key, stall=stall, rejected_by_reviewer=True)
                    if cfg.get("on_cheat") == "candidate":
                        # it passes the bench: keep it for the operator to decide, never deliver it, stop paying for
                        # repairs (v4 C2 spent 232 turns / $10 after such a rejection)
                        cand = run_dir / ("candidate_%s.py" % task)
                        cand.write_text(src, encoding="utf-8")
                        log("candidate", task=task, attempt=attempt, file=cand.name, findings=a["findings"])
                        status = "candidate: passes the bench, rejected by the reviewer (operator to decide)"
                        best, best_src, best_key = res, src, progress_key(level, res)
                        break
                    if stall >= cfg["no_progress_stop"]:
                        status = "unfinished: rejected by the reviewer"
                        break
                    evidence = ("The skill passed the bench, but an independent reviewer rejected it as score-gaming, "
                                "so it is NOT accepted. Remove every point below and solve the task by measuring "
                                "in each run:\n" + audit_mod.findings_text(a) + "\n\nBench results:\n" + describe(task, res, cfg))
                    hist = "\n".join("- " + h for h in history[:-1]) if len(history) > 1 else "- none"
                    reply = ask(fill(cfg["repair_prompt"], RESULTS=evidence, HISTORY=hist), "repair")["reply"]
                    continue
            if accepted(level, res, cfg):
                best, best_src, best_key = res, src, progress_key(level, res)
                log("accept", task=task, attempt=attempt)
                status = "accepted"
                break
        key = progress_key(level, res)
        better = key > best_key
        if better:
            best_key, best, best_src, stall = key, res, src, 0
        else:
            stall += 1
        if cfg["history"]:
            what = ("session stopped at the time limit; STATUS.md: " + " ".join(
                (last_call.get("status_note") or "").split())[:200]) if cut else (" ".join(reply.split())[:240] or "(no reply)")
            history.append("attempt %d [%s]: %s%s" % (attempt, what, outcome,
                                                     "" if better else "; worse than the best, reverted"))
        if not better and best_src is not None:      # repair the best version, not the worse one
            skill.write_text(best_src, encoding="utf-8")
            evidence = describe(task, best, cfg) if best else evidence
        sig = failure_signature(probs, res)
        log("attempt", task=task, attempt=attempt, level=level, key=key, best_key=best_key, stall=stall,
            timed_out=cut, failure=[list(x) if isinstance(x, tuple) else x for x in sig])
        if stall >= cfg["no_progress_stop"]:
            status = "unfinished: no progress in %d attempts" % stall
            break
        if cfg.get("stop_same_failure") and not better and prev_sig is not None and sig == prev_sig:
            status = "unfinished: the same failure twice in a row"
            break
        prev_sig = sig
        evidence += blocked_note
        hist = "\n".join("- " + h for h in history[:-1]) if len(history) > 1 else "- none"
        reply = ask(fill(cfg["repair_prompt"], RESULTS=evidence, HISTORY=hist), "repair")["reply"]
    tuned, final = None, None
    if best_src is not None:
        skill.write_text(best_src, encoding="utf-8")
    if status == "accepted":
        if cfg["tune"]:
            tuned, t = tune(task, skill, best, cfg, log)
            log("tuned", task=task, params=tuned, mean_dev_seconds=round(t, 1))
        skills_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(skill, skills_dir / skill.name)
    if cfg.get("workbench") and (ws / NOTES).exists() and (status == "accepted" or cfg.get("notes_gate")):
        # what this task taught about the instrument; with notes_gate also from a task that failed, filtered first
        notes_dir = knowledge_dir(cfg, skills_dir)
        notes_dir.mkdir(parents=True, exist_ok=True)
        old = (notes_dir / NOTES).read_text(encoding="utf-8") if (notes_dir / NOTES).exists() else ""
        new = (ws / NOTES).read_text(encoding="utf-8")
        if new.strip() != old.strip():
            if cfg.get("notes_gate"):
                kept, rec = audit_mod.notes_gate(old, new, cfg["audit_model"], keep_dir=run_dir, log=log, task=task)
                audits["audit_calls"] += 1
                audits["audit_tokens"] += (rec["tokens_in"] or 0) + (rec["tokens_out"] or 0)
                audits["audit_cost_usd"] += rec["cost_usd"] or 0
                if kept:
                    (notes_dir / NOTES).write_text(kept, encoding="utf-8")
            else:
                shutil.copy(ws / NOTES, notes_dir / NOTES)
    if status == "accepted":
        if cfg["final_check"]:    # seeds never used; reported, never fed back
            final = [run_seed(task, skill, s, cfg, log, phase="final") for s in cfg["final_seeds"]]
    twin = 0.0
    frames = tool_runs = 0
    for l in (run_dir / "log.jsonl").read_text(encoding="utf-8").splitlines():
        e = json.loads(l)
        if (e["event"] == "twin_run" and e["phase"] != "final") or e["event"] == "tool_twin_run":
            twin += e.get("twin_seconds") or 0
            frames += e.get("frames") or 0
            tool_runs += e["event"] == "tool_twin_run"
    summary = dict(task=task, version=cfg["version"], status=status, attempts=attempt, **totals, **audits,
                   twin_seconds_dev=round(twin, 1), frames_dev=frames, tool_twin_runs=tool_runs,
                   best_key=best_key, tuned=tuned,
                   heldout_success=heldout_rate(best, cfg) if status == "accepted" else 0.0,
                   final_success=None if final is None else sum(r["ok"] for r in final) / len(final),
                   final_mean_seconds=None if final is None else round(float(np.mean([r["seconds"] for r in final])), 1))
    if final:
        summary["final_score"] = round(summary["final_success"] / (1 + summary["final_mean_seconds"] / 300), 3)
    # judged as the organisers will: worst time (one slow run drags the bench score: 1/(1 + mean_t/300)) and the
    # organisers' check exactly as written, next to the factory's (they differ where the check's frame is broken)
    for name, rs in (("heldout", [r for r in (best or []) if r["phase"] == "heldout"]), ("final", final or [])):
        if not rs:
            continue
        secs = [r["seconds"] for r in rs]
        summary[name + "_max_seconds"] = round(max(secs), 1)
        summary[name + "_slow_runs"] = [r["seed"] for r in rs if r["seconds"] > 300]
        org = [((r.get("details") or {}).get("organisers_check") or {}).get("ok") for r in rs]
        if any(o is not None for o in org):
            summary[name + "_organisers_ok"] = "%d/%d" % (sum(bool(o) for o in org), len(org))
    flags = []
    if summary.get("final_slow_runs") or summary.get("heldout_slow_runs"):
        flags.append("runs over 300 s: held-out %s, final %s" % (summary.get("heldout_slow_runs"),
                                                                 summary.get("final_slow_runs")))
    for name in ("heldout", "final"):
        o = summary.get(name + "_organisers_ok")
        rs = [r for r in (best or []) if r["phase"] == "heldout"] if name == "heldout" else (final or [])
        if o and int(o.split("/")[0]) != sum(r["ok"] for r in rs):
            flags.append("%s: organisers' check %s vs factory %d/%d" % (name, o, sum(r["ok"] for r in rs), len(rs)))
    if totals.get("llm_timeouts"):
        flags.append("%d LLM call(s) stopped at the time limit (cost estimated, lower bound)" % totals["llm_timeouts"])
    # the repository's strict rules on top of this factory's own static check: reported, never blocking
    summary["strict_checker"] = (strict_gate.verdict(skill.read_text(encoding="utf-8")) if best_src is not None
                                 else "not run: no skill was written")
    if summary["strict_checker"] != "ok":
        flags.append("strict checker: %s" % summary["strict_checker"])
    summary["flags"] = flags
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=1, default=float), encoding="utf-8")
    log("summary", **summary)
    return summary
