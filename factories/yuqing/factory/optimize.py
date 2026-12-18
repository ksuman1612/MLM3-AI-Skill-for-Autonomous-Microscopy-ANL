"""Outer loop: improves the factory itself (FACTORY_SPEC.md §5).

A factory *version* = one config file + its prompt files. Each round one LLM call (the proposer) reads the search
archive on disk -- evolution.jsonl (every change tried, its prediction and its measured effect) and the raw run folders
of every version (prompts, full LLM transcripts, twin logs, the skills written) -- and makes exactly one change (one
switch or one prompt file). A change that names a benchmark task, a skill or a seed is rejected before any run (the
factory must stay general). The new version develops the development tasks `reps` times from scratch, and is stopped
early once it is clearly worse than the best; it is kept if it passes the gate (held-out success at least the best
version's) and its factory score is lower. Stop after `patience` rounds without gain; then confirm the best version
on the untouched tasks, in a separate folder the proposer is never pointed to, and write finalized.json, after which
the search cannot be resumed. Everything is cached on disk, so `--resume <folder>` continues an interrupted run.

Factory score of a version (v0 = 1, lower is better), pooled over its runs as FACTORY_SPEC §5 says:
    ( calls/C0 + loops/L0 + twin_min/T0 ) / 3,   each = total over runs ÷ accepted runs, relative to v0.
"""
from __future__ import annotations

import csv
import json
import re
import shutil
import time
from pathlib import Path

from . import HERE, SF, llm
from .loop import Log, develop
from .tasks import TASKS

DEV_TASKS = ["tem_autofocus", "eucentric_height", "find_particles"]
CONFIRM_TASKS = ["center_c2_aperture", "raster_count"]
PROMPTS = ("system_prompt", "task_prompt", "repair_prompt", "workbench_prompt")   # the reviewer prompt is fixed
PLAIN = ("system_prompt", "workbench_prompt")     # not filled with str.format
SWITCHES = {          # the only keys a proposal may change, with their legal values
    "feedback": lambda v: v in ("full", "summary"),
    "trace_rows": lambda v: isinstance(v, int) and 5 <= v <= 80,
    "history": lambda v: isinstance(v, bool),
    "first_seed_alone": lambda v: isinstance(v, bool),
    "no_progress_stop": lambda v: isinstance(v, int) and 2 <= v <= 5,
    "tune": lambda v: isinstance(v, bool),
    "max_tune_trials": lambda v: isinstance(v, int) and 0 <= v <= 16,
    "tune_min_gain": lambda v: isinstance(v, (int, float)) and 0 <= v <= 0.3,
    "tune_measure": lambda v: v in ("seconds", "frames"),
    "tune_heldout": lambda v: v in ("every", "final_only"),
    "llm_timeout_s": lambda v: isinstance(v, int) and 300 <= v <= 3600,
    "workbench": lambda v: isinstance(v, bool),
    "tool_twin_budget_s": lambda v: isinstance(v, int) and 0 <= v <= 7200,
    "tune_max_err_frac": lambda v: v is None or (isinstance(v, (int, float)) and 0.3 <= v <= 1.0),
}
SWITCH_DEFAULTS = {"tune_measure": "seconds", "tune_heldout": "every", "llm_timeout_s": 1500, "tune_max_err_frac": None,
                   "workbench": False, "tool_twin_budget_s": 3600}   # what loop.py assumes when a key is absent
DUMMY = dict(TASK="t", ROW="r", PARAMS="p", RETURNS="x", EXTRA="e", RESULTS="res", HISTORY="h")


# ---------------------------------------------------------------- versions
def load_config(path):
    path = Path(path)
    path = path if path.is_absolute() else HERE / path
    cfg = json.loads(path.read_text(encoding="utf-8"))
    cfg["_path"] = str(path.relative_to(HERE))
    return cfg


def next_version_name():
    names = [p.stem for p in (HERE / "configs").glob("v*.json")] + [p.name for p in (HERE / "versions").glob("v*")]
    nums = [int(n[1:]) for n in names if re.fullmatch(r"v\d+", n)]
    return "v%d" % (max(nums, default=0) + 1)


def make_version(parent, name):
    """Copy the parent's config and prompt files into factory/versions/<name>/ for the LLM to edit."""
    d = HERE / "versions" / name
    (d / "prompts").mkdir(parents=True)
    cfg = {k: v for k, v in parent.items() if not k.startswith("_")}
    for k in [k for k in PROMPTS if parent.get(k)]:
        src = HERE / parent[k]
        shutil.copy(src, d / "prompts" / src.name)
        cfg[k] = "versions/%s/prompts/%s" % (name, src.name)
    cfg["version"], cfg["parent"] = name, parent["version"]
    (d / "config.json").write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    return d


def leaks(old_text, new_text):
    """Task-specific words added by a prompt edit: benchmark task / skill names, their parameter names, seed numbers.
    A general factory may not be tuned to the tasks it is measured on (it must work on tasks it has never seen)."""
    added = "\n".join(sorted(set(new_text.splitlines()) - set(old_text.splitlines())))
    words = set()
    for name, T in TASKS.items():
        words |= {name, name.replace("_", " ")}
        words |= set(re.findall(r"\b([a-z]+_[a-z_]+)\s*[:=]", T.get("params", "")))
    found = sorted(w for w in words if re.search(r"(?<![A-Za-z_])%s(?![A-Za-z_])" % re.escape(w), added, re.I))
    if re.search(r"\bseeds?\s*[#=:]?\s*\d", added, re.I):
        found.append("a seed number")
    return found


def check_proposal(parent, d):
    """Exactly one legal change? Returns (problems, description of the change)."""
    try:
        new = json.loads((d / "config.json").read_text(encoding="utf-8"))
    except Exception as e:
        return ["config.json is not valid JSON: %s" % e], ""
    old = {k: v for k, v in parent.items() if not k.startswith("_")}
    probs, changes = [], []
    for k in sorted(set(old) | set(new)):
        if k in ("version", "parent") or k in PROMPTS:
            continue
        a, b = old.get(k, SWITCH_DEFAULTS.get(k)), new.get(k, SWITCH_DEFAULTS.get(k))
        if a == b:
            continue
        if k not in SWITCHES:
            probs.append("key %s may not change" % k)
        elif not SWITCHES[k](b):
            probs.append("illegal value %s = %r" % (k, b))
        else:
            changes.append("%s: %r -> %r" % (k, a, b))
    for k in [k for k in PROMPTS if parent.get(k)]:
        if new.get(k) != "versions/%s/prompts/%s" % (d.name, Path(parent[k]).name):
            probs.append("prompt path %s may not change" % k)
            continue
        a, b = (HERE / parent[k]).read_text(encoding="utf-8"), (d / "prompts" / Path(parent[k]).name).read_text(encoding="utf-8")
        if a == b:
            continue
        changes.append("edited %s" % Path(parent[k]).name)
        bad = leaks(a, b)
        if bad:
            probs.append("%s now names task-specific things (%s); the factory must stay general"
                         % (Path(parent[k]).name, ", ".join(bad)))
        if k in PLAIN:
            if k == "system_prompt" and "{EXAMPLE_SKILL}" not in b:
                probs.append("system.md lost {EXAMPLE_SKILL}")
        else:
            if set(re.findall(r"\{([A-Z_]+)\}", a)) - set(re.findall(r"\{([A-Z_]+)\}", b)):
                probs.append("%s lost a placeholder" % Path(parent[k]).name)
            try:
                b.format(**DUMMY)
            except Exception as e:
                probs.append("%s no longer fills (%s); write literal braces as {{ }}" % (Path(parent[k]).name, e))
    if len(changes) != 1:
        probs.append("expected exactly one change, found %d: %s" % (len(changes), "; ".join(changes) or "none"))
    return probs, "; ".join(changes)


# ---------------------------------------------------------------- evaluation
def old_heldout_success(run_dir, cfg):
    """For summaries written before heldout_success existed: held-out passes of the accepted attempt."""
    ev = [json.loads(l) for l in (run_dir / "log.jsonl").read_text(encoding="utf-8").splitlines()]
    acc = [i for i, e in enumerate(ev) if e["event"] == "accept"]
    if not acc:
        return 0.0
    ho = [e for e in ev[:acc[0]] if e["event"] == "twin_run" and e["phase"] == "heldout"][-len(cfg["heldout_seeds"]):]
    return sum(e["ok"] for e in ho) / len(cfg["heldout_seeds"])


def load_summary(run_dir, cfg):
    s = json.loads((run_dir / "summary.json").read_text(encoding="utf-8"))
    if "heldout_success" not in s:
        s["heldout_success"] = old_heldout_success(run_dir, cfg) if s["status"] == "accepted" else 0.0
    s["run_dir"] = str(run_dir)
    return s


def standalone_runs(version, task):
    """Earlier `factory run` folders of this version and task (most recent first), for --reuse."""
    out = []
    for d in sorted((SF / "factory_runs").glob("*_%s_%s" % (version, task)), reverse=True):
        if (d / "summary.json").exists() and json.loads((d / "summary.json").read_text(encoding="utf-8")).get("task") == task:
            out.append(d)
    return out


def evaluate_version(cfg, opt_dir, olog, tasks, reps, reuse=False, seed_skills=None, tag="", stop_if=None):
    """Develop `tasks` in order, `reps` times from scratch; each rep has its own skills folder so later tasks call
    the siblings this version produced. Cached: a run folder with summary.json is not re-run. stop_if(runs) is asked
    after every run; a reason string stops the evaluation there (returned as the second value)."""
    runs = []
    for rep in range(1, reps + 1):
        rep_dir = opt_dir / cfg["version"] / ("%srep%d" % (tag, rep))
        skills = rep_dir / "skills"
        if not skills.exists():
            skills.mkdir(parents=True)
            for p in (Path(seed_skills).glob("*.py") if seed_skills else []):
                shutil.copy(p, skills / p.name)
        for task in tasks:
            run_dir = rep_dir / task
            if (run_dir / "summary.json").exists():
                runs.append(dict(load_summary(run_dir, cfg), rep=rep))
                continue
            prior = standalone_runs(cfg["version"], task) if reuse else []
            if len(prior) >= rep:
                src = prior[rep - 1]
                shutil.copytree(src, run_dir)
                acc = src / "workspace" / (task + ".py")
                s = load_summary(run_dir, cfg)
                if s["status"] == "accepted" and acc.exists():
                    shutil.copy(acc, skills / acc.name)
                olog("reused_run", version=cfg["version"], task=task, rep=rep, source=str(src))
                runs.append(dict(s, rep=rep, reused_from=str(src)))
                continue
            run_dir.mkdir(parents=True, exist_ok=True)
            (run_dir / "config.json").write_text(json.dumps(cfg, indent=1), encoding="utf-8")
            log = Log(run_dir / "log.jsonl")
            log("start", name=task, version=cfg["version"], rep=rep, outer_loop=str(opt_dir.name))
            olog("develop", version=cfg["version"], task=task, rep=rep)
            develop(task, cfg, run_dir, log, skills_dir=skills)
            runs.append(dict(load_summary(run_dir, cfg), rep=rep))
            why = stop_if(runs) if stop_if else None
            if why:
                olog("stopped_early", version=cfg["version"], after=len(runs), reason=why)
                return runs, why
    return runs, None


def early_stop(best_runs, base_t, ratio):
    """Stop a candidate once it failed a task the best version accepted in the same rep, or once its cost over the
    runs done so far is more than `ratio` times the best version's on the same runs."""
    ref = {(r["rep"], r["task"]): r for r in best_runs}

    def stop_if(runs):
        r = runs[-1]
        b = ref.get((r["rep"], r["task"]))
        if b and b["status"] == "accepted" and r["status"] != "accepted":
            return "%s rep %d not accepted (the best version accepted it)" % (r["task"], r["rep"])
        same = [ref[(x["rep"], x["task"])] for x in runs if (x["rep"], x["task"]) in ref]
        if len(same) == len(runs):
            c, bb = factory_score(totals(runs), base_t), factory_score(totals(same), base_t)
            if c > ratio * bb:
                return "cost so far %.2f vs best %.2f on the same runs (limit x%.1f)" % (c, bb, ratio)
        return None
    return stop_if


def totals(runs):
    acc = sum(r["status"] == "accepted" for r in runs)
    t = dict(runs=len(runs), accepted=acc,
             heldout=sum(r["heldout_success"] for r in runs) / max(len(runs), 1),
             calls=sum(r["llm_calls"] + (r.get("audit_calls") or 0) for r in runs),   # reviewer calls count too
             loops=sum(r["attempts"] for r in runs),
             twin_min=sum(r["twin_seconds_dev"] for r in runs) / 60,
             tokens=sum(r["tokens_in"] + r["tokens_out"] for r in runs),
             cost_usd=sum(r.get("cost_usd") or 0 for r in runs))
    for k in ("calls", "loops", "twin_min"):
        t[k + "_per_skill"] = t[k] / acc if acc else float("inf")
    return t


def factory_score(t, base):
    if not t["accepted"]:
        return float("inf")
    return sum(t[k + "_per_skill"] / base[k + "_per_skill"] for k in ("calls", "loops", "twin_min")) / 3


# ---------------------------------------------------------------- proposals
def evidence(cfg, runs, tried, opt_dir):
    """What the proposing LLM is given: a short index (per run costs, where twin time and LLM turns went, repeated
    failures) plus where the full archive is; it reads the raw files itself."""
    out = ["Search archive (read what you need; raw files beat this summary):",
           "- %s: one JSON row per version tried: change, prediction (CHANGE.md), measured totals, kept or not."
           % (opt_dir / "evolution.jsonl"),
           "- %s/<version>/rep<N>/<task>/: one folder per run: prompt_NN_*.md (what the LLM was told), "
           "transcript_NN_*.jsonl (the whole LLM session: every message and tool call), log.jsonl (every twin run, "
           "workbench call, attempt), summary.json, workspace/ (skill, probes, INSTRUMENT_NOTES.md)." % opt_dir,
           "- %s/<version>/: each version's config.json and prompts/ (v0/v1/v2 live in %s/configs and %s/prompts)."
           % (HERE / "versions", HERE, HERE), "",
           "Best version so far: %s. Its runs (development tasks, each developed from scratch):" % cfg["version"]]
    for r in runs:
        ev = [json.loads(l) for l in (Path(r["run_dir"]) / "log.jsonl").read_text(encoding="utf-8").splitlines()]
        acc = next((i for i, e in enumerate(ev) if e["event"] == "accept"), len(ev))
        tw = lambda es: sum(e.get("twin_seconds") or 0 for e in es if e["event"] == "twin_run" and e["phase"] != "final")
        dev_s, tune_s = tw(ev[:acc]), tw(ev[acc:])
        tt = [e for e in ev if e["event"] == "tune_trial"]
        tools = {}
        for e in ev:
            if e["event"] == "llm_call":
                for k, n in (e.get("tools") or {}).items():
                    tools[k] = tools.get(k, 0) + n
        wb = [e for e in ev if e["event"] == "tool_twin_run"]
        out.append("- %s rep %d: %s; %d loops, %d LLM calls, %d tokens; twin %.1f min developing + %.1f min tuning "
                   "(%d trials, %d kept); held-out %.0f%%; final score %s" % (
                       r["task"], r["rep"], r["status"], r["attempts"], r["llm_calls"],
                       r["tokens_in"] + r["tokens_out"], dev_s / 60, tune_s / 60, len(tt),
                       sum(bool(e.get("kept")) for e in tt), 100 * r["heldout_success"], r.get("final_score")))
        out.append("    folder %s; LLM turns %s; tool uses %s; workbench twin runs %d (%.1f min)" % (
            r["run_dir"], r.get("turns"), json.dumps(tools) if tools else "not recorded", len(wb),
            sum(e.get("twin_seconds") or 0 for e in wb) / 60))
        for e in ev:
            if e["event"] == "static_fail":
                out.append("    attempt %d failed static checks: %s" % (e["attempt"], "; ".join(e["problems"])[:300]))
            elif e["event"] == "attempt":
                out.append("    attempt %d: stage %d, progress key %s, stall %d" % (
                    e["attempt"], e["level"], e["key"], e["stall"]))
        errs = {}
        for e in ev:
            if e["event"] == "twin_run" and not e["ok"] and e["phase"] == "dev":
                msg = (e.get("error") or json.dumps(e.get("details"), default=float))[-160:].replace("\n", " ")
                errs[msg] = errs.get(msg, 0) + 1
        for m, n in sorted(errs.items(), key=lambda x: -x[1])[:4]:
            out.append("    failed dev run x%d: %s" % (n, m))
    out.append("\nChanges already tried (details in evolution.jsonl; do not repeat):")
    out += ["- %s (%s): %s -> %s" % (t["version"], t["proposer"], t["change"], t["outcome"]) for t in tried] or ["- none"]
    out.append("\nThe new version's files are in this folder (a copy of %s). Make exactly one change and write "
               "CHANGE.md." % cfg["version"])
    return "\n".join(out)


def propose(best, best_runs, tried, olog, cost, opt_dir):
    name = next_version_name()
    d = make_version(best, name)
    prompt = evidence(best, best_runs, tried, opt_dir)
    (d / "proposal_prompt.md").write_text(prompt, encoding="utf-8")
    r = llm.call(prompt, d, HERE / "prompts" / "optimizer.md", best["model"], timeout_s=3600,
                 transcript=d / "proposal_transcript.jsonl", extra_tools=("Glob", "Grep"))
    for k in ("tokens_in", "tokens_out", "seconds"):
        cost[k] += r.get(k) or 0
    cost["calls"] += 1
    cost["cost_usd"] += r.get("cost_usd") or 0
    olog("proposal_call", version=name, **r)
    probs, change = check_proposal(best, d)
    why = (d / "CHANGE.md").read_text(encoding="utf-8").strip() if (d / "CHANGE.md").exists() else r["reply"]
    olog("proposal", version=name, change=change, problems=probs, why=why)
    return d, change, why, probs


# ---------------------------------------------------------------- main
def main(a):
    opt_dir = Path(a.resume) if a.resume else SF / "factory_runs" / (time.strftime("%Y%m%d-%H%M%S") + "_optimize")
    opt_dir.mkdir(parents=True, exist_ok=True)
    olog = Log(opt_dir / "outer.jsonl")
    rounds_file = opt_dir / "rounds.json"
    rec = json.loads(rounds_file.read_text(encoding="utf-8")) if rounds_file.exists() else []
    if (opt_dir / "finalized.json").exists():
        print("%s is finalized (the best version was confirmed on the untouched tasks); start a new search instead."
              % opt_dir)
        return
    evo = opt_dir / "evolution.jsonl"
    evo_done = {json.loads(l)["version"] for l in evo.read_text(encoding="utf-8").splitlines()} if evo.exists() else set()

    def record(row, runs, parent_t):
        """One row per version in evolution.jsonl: what changed, what was predicted, what was measured."""
        if row["version"] in evo_done:
            return
        evo_done.add(row["version"])
        keys = ("calls_per_skill", "loops_per_skill", "twin_min_per_skill", "heldout")
        e = dict(row, delta_vs_parent={k: round(row[k] - parent_t[k], 3) for k in keys
                                       if parent_t and isinstance(row.get(k), (int, float))
                                       and isinstance(parent_t.get(k), (int, float))},
                 runs=[{k: r.get(k) for k in ("task", "rep", "status", "attempts", "llm_calls", "turns",
                                              "twin_seconds_dev", "tool_twin_runs", "heldout_success", "run_dir")}
                       for r in runs or []])
        with open(evo, "a", encoding="utf-8") as f:
            f.write(json.dumps(e, default=str) + "\n")
    olog("start_outer", base=a.base, candidates=a.candidates, reps=a.reps, patience=a.patience, resumed=bool(a.resume))
    cost = dict(calls=0, tokens_in=0, tokens_out=0, seconds=0.0, cost_usd=0.0)

    base = load_config(a.base)
    base_runs, _ = evaluate_version(base, opt_dir, olog, DEV_TASKS, a.reps, reuse=a.reuse)
    base_t = totals(base_runs)
    table = [dict(version=base["version"], parent="", proposer="reference", change="", why="", gate=True, kept=True,
                  score=1.0, **base_t)]
    best, best_runs, best_t, best_score = base, base_runs, base_t, 1.0
    olog("version", **table[-1])
    record(table[-1], base_runs, None)
    queue = list(a.candidates or [])
    tried, no_gain, rnd = [], 0, 0
    while no_gain < a.patience and rnd < a.max_rounds:
        rnd += 1
        if rnd <= len(rec):                                  # resume: same candidate as before
            r = rec[rnd - 1]
            cand_path, proposer, change, why, probs = r["config"], r["proposer"], r["change"], r["why"], r["problems"]
        elif queue:
            cand_path, proposer, why, probs = queue.pop(0), "human", "", []
            c = load_config(cand_path)
            change = c.get("_change_from_" + best["version"], "") or c.get("_change", "")
        else:
            d, change, why, probs = propose(best, best_runs, tried, olog, cost, opt_dir)
            cand_path, proposer = str((d / "config.json").relative_to(HERE)), "llm"
        if rnd > len(rec):
            rec.append(dict(round=rnd, config=cand_path, proposer=proposer, change=change, why=why, problems=probs))
            rounds_file.write_text(json.dumps(rec, indent=1), encoding="utf-8")
        cand = load_config(cand_path)
        if probs:
            tried.append(dict(version=cand["version"], proposer=proposer, change=change or "invalid",
                              outcome="rejected before any run: " + "; ".join(probs)))
            table.append(dict(version=cand["version"], parent=best["version"], proposer=proposer, change=change,
                              why=why, gate=False, kept=False, score=None, problems=probs))
            olog("version", **table[-1])
            record(table[-1], [], None)
            no_gain += 1
            continue
        stop = early_stop(best_runs, base_t, a.stop_ratio) if a.stop_ratio else None
        runs, stopped = evaluate_version(cand, opt_dir, olog, DEV_TASKS, a.reps, stop_if=stop)
        t = totals(runs)
        score = factory_score(t, base_t)
        gate = not stopped and t["heldout"] >= best_t["heldout"] - 1e-9
        kept = gate and score < best_score
        table.append(dict(version=cand["version"], parent=best["version"], proposer=proposer, change=change, why=why,
                          gate=gate, kept=kept, score=round(score, 3), stopped_early=stopped, **t))
        olog("version", **table[-1])
        record(table[-1], runs, best_t)
        tried.append(dict(version=cand["version"], proposer=proposer, change=change,
                          outcome=("stopped early: %s" % stopped) if stopped else
                          "score %.3f vs best %.3f, held-out %.0f%% vs %.0f%%: %s" % (
                              score, best_score, 100 * t["heldout"], 100 * best_t["heldout"],
                              "kept" if kept else "not kept")))
        if kept:
            best, best_runs, best_t, best_score, no_gain = cand, runs, t, score, 0
        else:
            no_gain += 1
    olog("outer_stop", best=best["version"], best_score=best_score, rounds=rnd, no_gain=no_gain)

    confirm = []
    if not a.no_confirm:
        seed = opt_dir / best["version"] / "rep1" / "skills"
        confirm, _ = evaluate_version(best, opt_dir / "_confirm", olog, CONFIRM_TASKS, 1, seed_skills=seed)
    all_runs = [json.loads(l) for l in (opt_dir / "outer.jsonl").read_text(encoding="utf-8").splitlines()]
    twin_total = sum(json.loads((Path(p).parent / "summary.json").read_text(encoding="utf-8")).get("twin_seconds_dev", 0)
                     for p in opt_dir.glob("v*/*/*/log.jsonl") if (Path(p).parent / "summary.json").exists())
    result = dict(best=best["version"], best_config=best["_path"], best_score=best_score, rounds=rnd,
                  versions=table, confirm=[{k: r.get(k) for k in ("task", "status", "attempts", "llm_calls",
                                                                    "twin_seconds_dev", "heldout_success",
                                                                    "final_success", "final_score")} for r in confirm],
                  outer_cost=dict(proposal_calls=cost["calls"], **{k: cost[k] for k in cost if k != "calls"},
                                  twin_minutes_all_runs_in_this_folder=round(twin_total / 60, 1)),
                  outer_events=len(all_runs))
    (opt_dir / "optimize.json").write_text(json.dumps(result, indent=1, default=str), encoding="utf-8")
    if confirm:
        (opt_dir / "finalized.json").write_text(json.dumps(dict(best=best["version"], time=time.ctime()), indent=1), encoding="utf-8")
    cols = ["version", "parent", "proposer", "change", "gate", "kept", "score", "accepted", "runs", "heldout",
            "calls_per_skill", "loops_per_skill", "twin_min_per_skill", "tokens", "cost_usd"]
    with open(opt_dir / "versions.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for row in table:
            w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()})
    print("best version %s, factory score %.3f (v0 = 1); table: %s" % (best["version"], best_score,
                                                                      opt_dir / "versions.csv"))
