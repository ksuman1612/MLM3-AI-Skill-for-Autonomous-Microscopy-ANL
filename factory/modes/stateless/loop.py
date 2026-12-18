"""Suman Kumari's factory loop: draft -> static gate -> train seeds (fail fast) -> holdout seeds -> repair ... -> freeze.

Every attempt is a version folder in runs/stateless/<task>/<run_id>/vNNN/ (prompt, response, skill.py, per-seed
results, thumbnails); run.json holds the metrics, summary.md the table. A skill that passes every seed is copied to
runs/stateless/delivered/<task>.py; a person puts it into skills/ for the hand-in.
"""
from __future__ import annotations

import json
import math
import shutil
import time
from pathlib import Path

from factory import twin

from . import config, evaluator, knowledge, report, seeds, static_check
from .llm import ClaudeCLI, ClaudeLLM, LLMError, extract_code, image_block, resolve, text_block


# ------------------------------------------------------------------ prompts
def _prompt(name: str, **fields) -> str:
    """Prompt template with {field} placeholders (plain replacement: templates may contain literal braces)."""
    text = (config.PROMPTS_DIR / name).read_text(encoding="utf-8")
    for k, v in fields.items():
        text = text.replace("{" + k + "}", str(v))
    return text


def build_system(cfg: dict) -> str:
    lessons = ("(lessons disabled for this run)" if cfg.get("no_lessons") else knowledge.prompt_text(cfg["task"]))
    return _prompt("system.md", api_reference=_prompt("api_reference.md"), task_brief=config.task_brief(cfg),
                   lessons=lessons)


def distill(llm, cfg, state, attempts, codes, best, run_dir, log=print):
    """One LLM call after the run: rewrite knowledge/general.md and knowledge/tasks/<task>.md."""
    g, t = knowledge.load(cfg["task"])
    diag = "\n\n".join(f"### v{a['version']:03d}\n{a.get('diagnosis', '')[:1500]}" for a in attempts)
    best_code = f"```python\n{codes[best['version']]}\n```" if best and best["version"] in codes else "(none)"
    text = _prompt("distill.md", task=cfg["task"], status=state["status"],
                   history="\n".join(map(attempt_line, attempts)), general=g or knowledge.NONE_YET,
                   task_lessons=t or knowledge.NONE_YET, best_code=best_code, diagnoses=diag)
    (run_dir / "distill_prompt.md").write_text(text, encoding="utf-8")
    try:
        resp = llm.complete(build_system(cfg), [text_block(text)], "distill")
    except LLMError as e:
        log(f"[lessons] distill failed: {e}")
        return []
    (run_dir / "distill_response.md").write_text(resp, encoding="utf-8")
    written = knowledge.save(cfg["task"], knowledge.parse(resp), state["run_id"])
    log(f"[lessons] updated: {written or 'nothing (no blocks in the answer)'}")
    return written


def draft_content(cfg: dict) -> list:
    example = (config.MODE_DIR / "example_skills" / "tem_autofocus.py").read_text(encoding="utf-8")
    return [text_block(_prompt("draft.md", task=cfg["task"], example_skill=example))]


def _clip(s: str, n: int) -> str:
    s = (s or "").strip()
    return s if len(s) <= n else "...\n" + s[-n:]


def truth_feedback(metric: str, trace: list, head=8, tail=22) -> str:
    """Ground-truth trajectory: the hidden metric after each watched write (the skill never sees it)."""
    def fmt(e):
        v = e["value"]
        return f"{e['after']} (call {e['call']}): {v:.4g}" if isinstance(v, (int, float)) else f"{e['after']}: {v}"
    rows = [fmt(e) for e in trace]
    if len(rows) > head + tail:
        rows = rows[:head] + [f"... {len(rows) - head - tail} more ..."] + rows[-tail:]
    vals = [e["value"] for e in trace if isinstance(e["value"], (int, float))]
    best = f"; best reached {min(vals, key=abs):.4g}" if vals else ""
    return (f"ground-truth trajectory of the hidden metric `{metric}` after each watched move "
            f"(factory-side only, closer to zero is better{best}):\n```\n" + "\n".join(rows) + "\n```")


def seed_feedback(r: dict) -> str:
    case = f" (stress case {json.dumps(r['case'])})" if r.get("case") else ""
    head = f"### seed {r['seed']}{case}: {'PASS' if r['ok'] else 'FAIL'} in {r.get('seconds', 0)} s"
    lines = [head, f"check (ground truth): {json.dumps(r.get('details', {}), default=str)}",
             f"returned: {json.dumps(r.get('result', {}), default=str)[:600]}"]
    if r.get("error"):
        lines.append("error:\n```\n" + _clip(r["error"], 1800) + "\n```")
    if not r["ok"] and r.get("truth_trace"):
        lines.append(truth_feedback(r["truth_metric"], r["truth_trace"]))
    if not r["ok"]:
        if r.get("log"):
            lines.append("log (skill's prints, tail):\n```\n" + _clip(r["log"], 2500) + "\n```")
        if r.get("top_calls"):
            top = ", ".join(f"{c['call']} x{c['n']} ({c['seconds']}s)" for c in r["top_calls"][:10])
            lines.append(f"microscope calls: {r.get('twin_calls', 0)} total, {r.get('frames', 0)} frames; most used: {top}")
        if r.get("last_calls"):
            lines.append("last calls:\n```\n" + "\n".join(r["last_calls"][-15:]) + "\n```")
    return "\n".join(lines)


def attempt_line(a: dict) -> str:
    s = f"- v{a['version']:03d}: "
    if a["status"] in ("no_code", "static_fail"):
        s += f"{a['status']} ({'; '.join(a.get('problems', []))[:200]})"
    else:
        t = a["train"]
        s += f"train {t['n_ok']}/{len(t['seeds'])}"
        if not t["complete"]:
            s += f" (stopped after seed {t['tested'][-1]})"
        if a.get("val"):
            s += f", holdout {a['val']['n_ok']}/{len(a['val']['seeds'])}"
        if a.get("stress"):
            s += f", stress {a['stress']['n_ok']}/{len(a['stress']['seeds'])}"
        if a.get("progress") is not None:
            s += f", mean final error {a['progress']:.4g}"
        s += f", mean {t['mean_seconds']} s"
        if a.get("fail_reason"):
            s += f" - {a['fail_reason'][:160]}"
    if a.get("diagnosis"):
        s += f"\n    change made: {a['diagnosis'].splitlines()[0][:200]}"
    return s


def fail_reason(ev: dict) -> str:
    for r in ev["runs"]:
        if not r["ok"]:
            if r.get("error"):
                return f"seed {r['seed']}: {r['error'].strip().splitlines()[-1]}"
            return f"seed {r['seed']}: {json.dumps(r.get('details', {}), default=str)}"
    return ""


def version_score(a: dict) -> float | None:
    """Challenge score of a version that passed every train and holdout seed (None otherwise)."""
    v, st = a.get("val") or {}, a.get("stress")
    if not (a.get("passed_train") and v.get("seeds") and v.get("n_ok") == len(v["seeds"])):
        return None
    if st is not None and st["n_ok"] < len(st["seeds"]):
        return None
    return round(1.0 / (1.0 + a["mean_seconds"] / 300.0), 4)


OPTIMIZE_TEXT = """## Optimise the score

{status} The best version that passes every seed is v{best:03d}: score {best_score:.4f} (mean {best_s} s over train
and holdout seeds). Score = success rate / (1 + mean run seconds / 300); run time is almost exactly camera frames x
~1-2.5 s. Write a version with a higher score: the same reliability with less run time (fewer frames, fewer
iterations). Do not trade reliability for speed: one failed seed in three costs about 0.3, a saved frame about 0.005.
The factory stops when a version no longer raises the best score by at least {gain}."""


def repair_content(cfg, it, attempts, best, last, last_code, best_code, run_dir, stall: dict | None = None,
                   opt: dict | None = None) -> list:
    if last["status"] in ("no_code", "static_fail"):
        feedback = "The file was rejected before running:\n" + "\n".join(f"- {p}" for p in last["problems"])
    else:
        parts = [seed_feedback(r) for r in last["train"]["runs"]]
        if not last["train"]["complete"]:
            parts.append(f"(stopped after the first failing seed; untested: "
                         f"{[s for s in last['train']['seeds'] if s not in last['train']['tested']]})")
        if last.get("val"):
            v = last["val"]
            errs = {r["error"].strip().splitlines()[-1][:120] for r in v["runs"] if r.get("error")}
            parts.append(f"### holdout seeds (details withheld against overfitting): {v['n_ok']}/{len(v['seeds'])} "
                         f"passed, mean {v['mean_seconds']} s" + (f"; errors: {sorted(errs)}" if errs else ""))
        if last.get("stress"):
            st = last["stress"]
            parts.append(f"### stress cases (harder starts): {st['n_ok']}/{len(st['seeds'])} passed; the failures:")
            parts += [seed_feedback(r) for r in st["runs"] if not r["ok"]]
        feedback = "\n\n".join(parts)
    if best and best["version"] != last["version"]:
        best_section = (f"## Best version so far (v{best['version']:03d})\n\n{attempt_line(best)}\n\n"
                        f"```python\n{best_code}\n```")
    else:
        best_section = ""
    # code and feedback go last so placeholders inside them are never replaced
    text = _prompt("repair.md", task=cfg["task"], iteration=it, history="\n".join(map(attempt_line, attempts)),
                   version=f"{last['version']:03d}", best_section=best_section, code=last_code or "(no code)",
                   feedback=feedback)
    content = [text_block(text)]
    if stall:
        content.append(text_block(PLATEAU_TEXT.format(**stall)))
    if opt:
        s = version_score(last)
        status = (f"v{last['version']:03d} passed every seed with score {s:.4f}." if s is not None else
                  f"v{last['version']:03d} did not pass every seed, so it scores nothing; fix that first.")
        content.append(text_block(OPTIMIZE_TEXT.format(status=status, best=opt["best"], best_score=opt["score"],
                                                       best_s=opt["seconds"], gain=cfg["score_min_gain"])))
    if cfg["feedback_images"] and last.get("train"):
        failing = [r for r in last["train"]["runs"] if not r["ok"]] or last["train"]["runs"][:1]
        vdir = run_dir / f"v{last['version']:03d}" / "train"
        imgs = [vdir / f"seed{failing[0]['seed']}_last.png", vdir / f"seed{failing[0]['seed']}_first.png"]
        imgs = [p for p in imgs if p.is_file()][: cfg["feedback_images"]]
        for p in imgs:
            content += [text_block(f"Camera frame {p.stem} (seed {failing[0]['seed']}, 256 px thumbnail):"), image_block(p)]
    return content


def _content_text(content: list) -> str:
    return "\n\n".join(b["text"] if b["type"] == "text" else "[image]" for b in content)


# ------------------------------------------------------------------ loop
def progress(a: dict, key: str | None) -> float | None:
    """Mean of the check's progress value (e.g. the final error `end`, lower is better) over the tested train seeds.
    A seed that crashed or returned no value counts as no progress (inf). The key may carry a prefix:
    "abs:defocus_nm" ranks by the size of a signed error, "1-:f1" by the shortfall 1 - f1 of a score in [0, 1]
    where higher is better (kept non-negative so the plateau rule's relative gain still works)."""
    if not key or a.get("status") != "tested":
        return None
    mode = None
    if key.startswith("abs:") or key.startswith("1-:"):
        mode, key = key.split(":", 1)
    vals = []
    for r in a["train"]["runs"]:
        v = (r.get("details") or {}).get(key)
        if isinstance(v, (int, float)) and math.isfinite(v):
            v = float(v)
            vals.append(abs(v) if mode == "abs" else 1.0 - v if mode == "1-" else v)
        else:
            vals.append(math.inf)
    return sum(vals) / len(vals) if vals else None


PLATEAU_TEXT = """## Progress has stalled

The final error has improved by less than {gain:.0%} over the last {window} tested versions (best before: {before:.4g};
best since: {since:.4g}). A procedure that converges cleanly to the wrong point usually has a systematic bias in
its measurement, not a bug in its search. Before writing another algorithm, decide which of these it is and make the
next version test it (print the numbers that would tell):

- measurement order or drift: does the signal change if the same setting is measured again later, or if the order
  of measurements is reversed? Symmetric sequences (A-B-A) cancel linear drift.
- history or hysteresis: does a setting read differently depending on the direction it was approached from?
  Approaching every value from the same side makes the history identical.
- signal too weak for the precision needed: compare the signal per unit of correction with the frame-to-frame
  scatter; a larger lever arm or averaging may be needed.
- image artefacts: clipping at the field edge, saturation, a threshold that moves with brightness.
- calibration: a wrong sign, scale or a Jacobian measured under different conditions than it is used in.

State in your diagnosis which cause the evidence points to and how the new version checks it."""


def plateau(attempts: list, window: int = 2, min_gain: float = 0.2) -> dict | None:
    """Stalled progress: the best mean final error of the last `window` tested versions is less than `min_gain`
    (relative) better than the best before them. Needs the task's progress_key; None when progress is fine."""
    vals = [a["progress"] for a in attempts
            if a.get("status") == "tested" and isinstance(a.get("progress"), (int, float)) and math.isfinite(a["progress"])]
    if len(vals) < window + 1:
        return None
    before, since = min(vals[:-window]), min(vals[-window:])
    if since > (1 - min_gain) * before:
        return {"window": window, "gain": min_gain, "before": before, "since": since}
    return None


def rank(a: dict, key: str | None = None) -> tuple:
    """Higher is better: passes first, then (among failures) closeness to the goal, then speed.
    Without the progress term, a fast version that got further from the target outranked a slow one that nearly
    passed, and was offered to the model as the version to start from."""
    if a["status"] != "tested":
        return (-1,)
    t, v, st = a["train"], a.get("val") or {"n_ok": 0}, a.get("stress") or {"n_ok": 0}
    p = progress(a, key)
    # among versions that pass every train and holdout seed, closeness no longer counts (all are inside the
    # tolerance): the faster one is better, as in the score
    passed_all = a["passed_train"] and bool(a.get("val")) and v["n_ok"] == len(v.get("seeds", [])) > 0
    closeness = 0.0 if passed_all else -(p if p is not None else 0.0)
    return (int(a["passed_train"]), v["n_ok"], st["n_ok"], t["n_ok"], closeness,
            -a.get("mean_seconds", t["mean_seconds"]))


def run_factory(cfg: dict, log=print) -> dict:
    """Guards, then one fresh twin for the whole run (factory.twin.fresh), then the loop."""
    task = cfg["task"]
    seeds.check_held_out(cfg)                              # the team's guard on exam, check and comparison seeds
    seeds.check_spec(cfg)                                  # before anything is created or run
    seeds.check_use(task, "train", cfg["train_seeds"])
    seeds.check_use(task, "val", cfg["val_seeds"])
    run_id = time.strftime("%Y%m%d-%H%M%S")
    run_dir = config.RUNS_DIR / task / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    log(f"[twin] starting a fresh twin on port {cfg['port']} -> {run_dir / 'twin.log'}")
    with twin.fresh(cfg["port"], run_dir / "twin.log"):
        return _develop(cfg, run_dir, run_id, log)


def _develop(cfg: dict, run_dir: Path, run_id: str, log=print) -> dict:
    task = cfg["task"]
    make = ClaudeLLM if resolve(cfg.get("llm")) == "api" else ClaudeCLI
    llm = make(cfg["model"], cfg["effort"], cfg["max_tokens"], run_dir / "llm_calls.jsonl")
    state = {"task": task, "run_id": run_id, "llm": f"{cfg['model']} via {llm.route}",
             "effort": cfg["effort"], "config": {k: cfg[k] for k in config.DEFAULTS if k in cfg},
             "started": time.strftime("%Y-%m-%d %H:%M:%S"), "status": "running", "attempts": []}
    attempts, best, codes = [], None, {}
    twin_seconds, twin_calls, no_improve = 0.0, 0, 0
    opt, stale = None, 0           # score optimisation: best passing version {"best", "score", "seconds"}; tries since
    train_order = list(cfg["train_seeds"])
    t_run = time.time()
    log(f"[factory] {task}  run {run_id}  llm={state['llm']}  -> {run_dir}")

    system = build_system(cfg)
    (run_dir / "system_prompt.md").write_text(system, encoding="utf-8")
    state["lessons_at_start"] = "disabled" if cfg.get("no_lessons") else knowledge.digest(task)
    state["general_lessons"] = "disabled" if cfg.get("no_lessons") else knowledge.general_source()
    state["seeds"] = {"train": list(cfg["train_seeds"]), "val": list(cfg["val_seeds"])}

    def save():
        state.update(attempts=attempts, best_version=best["version"] if best else None,
                     iterations=len(attempts), twin_seconds=round(twin_seconds, 1), twin_calls=twin_calls,
                     wall_seconds=round(time.time() - t_run, 1), **llm.stats())
        (run_dir / "run.json").write_text(json.dumps(state, indent=1, default=str), encoding="utf-8")

    for it in range(1, cfg["max_iterations"] + 1):
        if llm.calls >= cfg["max_llm_calls"]:
            state["status"] = "stopped: LLM call budget"; break
        if twin_seconds / 60 >= cfg["max_twin_minutes"]:
            state["status"] = "stopped: twin time budget"; break
        vdir = run_dir / f"v{it:03d}"
        vdir.mkdir(exist_ok=True)
        stall = None
        if not attempts:
            content = draft_content(cfg)
        else:
            stall = (plateau(attempts, cfg["plateau_window"], cfg["plateau_min_gain"])
                     if cfg.get("plateau_window") and opt is None else None)    # off once a version passes
            if stall:
                log(f"[v{it:03d}] plateau rule: best error {stall['before']:.4g} -> {stall['since']:.4g} over the last "
                    f"{stall['window']} versions; asking for a bias diagnosis")
            content = repair_content(cfg, it, attempts, best, attempts[-1], codes.get(attempts[-1]["version"]),
                                     codes.get(best["version"]) if best else None, run_dir, stall, opt)
        (vdir / "prompt.md").write_text(_content_text(content), encoding="utf-8")
        log(f"[v{it:03d}] LLM {'draft' if it == 1 else 'repair'} ...")
        try:
            text = llm.complete(system, content, "draft" if it == 1 else "repair")
        except LLMError as e:
            state["status"] = f"stopped: LLM error: {e}"; log(f"[v{it:03d}] {e}"); break
        (vdir / "response.md").write_text(text, encoding="utf-8")
        code, diagnosis = extract_code(text)
        a = {"version": it, "diagnosis": diagnosis[:3000], "passed_train": False, "plateau_rule": bool(stall)}
        if code is None:
            a.update(status="no_code", problems=["the answer had no ```python block"])
        else:
            codes[it] = code
            (vdir / "skill.py").write_text(code, encoding="utf-8")
            problems = static_check.gate(code, task, cfg.get("forbidden_calls"))
            if problems:
                a.update(status="static_fail", problems=problems)
        if "status" in a:
            log(f"[v{it:03d}] rejected before the twin ({a['status']}): {a['problems'][:3]}")
            attempts.append(a); save()
            if opt is not None:                  # a failed try at a better score
                stale += 1
                if stale >= cfg["score_patience"]:
                    state["status"] = "success (score stopped improving)"; break
            continue

        log(f"[v{it:03d}] train seeds {train_order}")
        tr = evaluator.evaluate(vdir / "skill.py", cfg, train_order, vdir / "train", cfg["fail_fast"], log)
        seeds.record(task, "train", tr["tested"], run_id, f"v{it:03d}")
        twin_seconds += tr["twin_seconds"]; twin_calls += tr["twin_calls"]
        a.update(status="tested", train=tr, mean_seconds=tr["mean_seconds"])
        if tr["bench_error"]:
            a["fail_reason"] = "bench error"; attempts.append(a)
            state["status"] = "stopped: bench error (is the TEM twin running on port %d?)" % cfg["port"]
            save(); break
        a["passed_train"] = tr["complete"] and tr["success_rate"] >= cfg["target_rate"]
        failed = [r["seed"] for r in tr["runs"] if not r["ok"]]
        train_order = failed + [s for s in train_order if s not in failed]      # retest the hard seed first
        if a["passed_train"]:
            log(f"[v{it:03d}] train passed; holdout seeds {cfg['val_seeds']}")
            va = evaluator.evaluate(vdir / "skill.py", cfg, cfg["val_seeds"], vdir / "val", False, log,
                                    watch_truth=False)      # holdout: no ground-truth trajectory
            seeds.record(task, "val", va["tested"], run_id, f"v{it:03d}")
            twin_seconds += va["twin_seconds"]; twin_calls += va["twin_calls"]
            a["val"] = va
            a["mean_seconds"] = round((tr["mean_seconds"] + va["mean_seconds"]) / 2, 1)
            if va["success_rate"] < cfg["target_rate"]:
                a["fail_reason"] = f"holdout {va['n_ok']}/{len(va['seeds'])}"
            elif cfg.get("stress") and cfg.get("stress_stage"):
                st = stress_stage(vdir / "skill.py", cfg, vdir / "stress", log)
                twin_seconds += st["twin_seconds"]; twin_calls += st["twin_calls"]
                a["stress"] = st
                if st["bench_error"]:
                    a["fail_reason"] = "bench error in the stress stage"; a["score"] = None; attempts.append(a)
                    state["status"] = "stopped: bench error in the stress stage"
                    save(); break
                if st["success_rate"] < cfg["target_rate"]:
                    a["fail_reason"] = f"stress {st['n_ok']}/{len(st['seeds'])}"
        else:
            a["fail_reason"] = fail_reason(tr)
        a["score"] = version_score(a)
        attempts.append(a)
        a["progress"] = progress(a, cfg.get("progress_key"))
        if best is None or rank(a, cfg.get("progress_key")) > rank(best, cfg.get("progress_key")):
            best, no_improve = a, 0
            shutil.copy(vdir / "skill.py", run_dir / "best.py")
        else:
            no_improve += 1
        save()
        if a["score"] is not None and (opt is None or a["score"] >= opt["score"] + cfg["score_min_gain"]):
            if opt is not None:
                log(f"[v{it:03d}] score {opt['score']:.4f} -> {a['score']:.4f}")
            opt, stale = {"best": it, "score": a["score"], "seconds": a["mean_seconds"]}, 0
            if not cfg.get("optimize_score"):
                state["status"] = "success"; break
            log(f"[v{it:03d}] passed every seed, score {a['score']:.4f}; asking for a higher score")
        elif opt is not None:                    # passed without enough gain, or failed: a try without improvement
            stale += 1
            log(f"[v{it:03d}] score " + (f"{a['score']:.4f}" if a["score"] is not None else "0 (a seed failed)")
                + f", best {opt['score']:.4f} (v{opt['best']:03d}); no gain >= {cfg['score_min_gain']} "
                f"({stale}/{cfg['score_patience']})")
            if stale >= cfg["score_patience"]:
                state["status"] = "success (score stopped improving)"; break
        if no_improve >= cfg["patience"] and opt is None:
            state["status"] = f"stopped: no improvement in {cfg['patience']} iterations"; break
    else:
        state["status"] = "success (max iterations while optimising the score)" if opt else "stopped: max iterations"

    if best and best["status"] == "tested" and version_score(best) is not None:
        deliver(task, run_dir / "best.py", run_id, best)
        state["delivered"] = str(config.SKILLS_DIR / f"{task}.py")
        state["delivered_score"] = version_score(best)
    calls_before = llm.calls
    if (not cfg.get("no_lessons") and not state["status"].startswith("stopped: bench")
            and any(a["status"] == "tested" for a in attempts)):
        state["lessons_written"] = distill(llm, cfg, state, attempts, codes, best, run_dir, log)
    state["distill_calls"] = llm.calls - calls_before    # reported apart from the skill-building calls
    save()
    report.write_run_summary(run_dir)
    report.write_overview()
    log(f"[factory] {state['status']}  iterations={len(attempts)}  LLM calls={llm.calls}  "
        f"twin time={twin_seconds / 60:.1f} min  best=v{best['version']:03d}" if best else f"[factory] {state['status']}")
    return state


def stress_stage(skill: Path, cfg: dict, out: Path, log=print) -> dict:
    """Justin's stress cases (factory.loop.stress_cases), after the holdout. Cases without a tilt-backlash setting run
    on the run's own twin; each backlash setting lives in the twin's environment, so it gets a fresh twin on port + 2."""
    from factory.loop import stress_cases
    cases = stress_cases(cfg["stress"])
    out.mkdir(parents=True, exist_ok=True)
    groups = {}
    for c in cases:
        groups.setdefault(c.get("backlash"), []).append(c)
    runs, skipped = [], []
    for i, (backlash, group) in enumerate(groups.items()):
        log(f"    stress: {len(group)} case(s)" + (f", tilt backlash {backlash} on a fresh twin" if backlash else ""))
        def one_by_one(c):                       # one case at a time: a start the bench cannot set up skips only itself
            for case in group:
                for r in evaluator.evaluate(skill, c, [case], out, False, log, watch_truth=False)["runs"]:
                    (skipped if r.get("bench_error") else runs).append(r)
        if backlash is None:
            one_by_one(cfg)
        else:
            port = cfg["port"] + 2
            with twin.fresh(port, out.parent / f"twin_stress{i}.log", {"TEM_TWIN_TILT_BACKLASH": backlash}):
                one_by_one({**cfg, "port": port})
    for r in skipped:                            # a bench error is not the skill's fault: record it, do not count it
        log(f"    stress case {evaluator.label(r.get('case') or r['seed'])} skipped: the bench could not set it up")
    kept = [r.get("case") or r["seed"] for r in runs]
    agg = evaluator.aggregate(runs, kept)
    agg["bench_error"] = bool(skipped) and not runs  # stop the run only if no stress case could be set up at all
    agg["skipped"] = [evaluator.label(r.get("case") or r["seed"]) for r in skipped]
    agg["tested"] = [evaluator.label(r.get("case") or r["seed"]) for r in runs]
    return agg


def deliver(task: str, src: Path, run_id: str, best: dict):
    config.SKILLS_DIR.mkdir(parents=True, exist_ok=True)
    code = src.read_text(encoding="utf-8")
    head = (f"# Generated by the skill factory: run {run_id}, version v{best['version']:03d}; "
            f"train {best['train']['n_ok']}/{len(best['train']['seeds'])}, "
            f"holdout {best['val']['n_ok']}/{len(best['val']['seeds'])}, mean {best['mean_seconds']} s\n")
    (config.SKILLS_DIR / f"{task}.py").write_text(head + code, encoding="utf-8")
