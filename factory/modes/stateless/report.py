"""Run logs of the stateless mode (Suman Kumari): runs/stateless/<task>/<run_id>/summary.md per run and
runs/stateless/SUMMARY.md over all runs.

Score is the challenge's: success rate / (1 + mean run time / 300 s), over all seeds of the set (a seed that was not
run counts as failed, so a fail-fast train score is a lower bound, marked *)."""
from __future__ import annotations

import json
from pathlib import Path

from . import config


def score(ev: dict | None) -> float | None:
    """Challenge score of one evaluation (train, holdout or test)."""
    if not ev or not ev.get("seeds"):
        return None
    if "score" in ev:
        return ev["score"]
    return (ev["n_ok"] / len(ev["seeds"])) / (1 + ev["mean_seconds"] / 300.0)


def _fmt(ev: dict | None) -> str:
    s = score(ev)
    if s is None:
        return "-"
    return f"{s:.3f}{'' if ev.get('complete', True) else '*'}"


def _progress(a: dict, key: str | None):
    """Mean final error over the tested train seeds (recorded by the loop; recomputed for runs made before that)."""
    if isinstance(a.get("progress"), (int, float)) or not key:
        return a.get("progress")
    vals = [(r.get("details") or {}).get(key) for r in a["train"]["runs"]]
    vals = [x if isinstance(x, (int, float)) else float("inf") for x in vals]
    return sum(vals) / len(vals) if vals else None


def _attempt_row(a: dict, key: str | None = None) -> str:
    v = f"v{a['version']:03d}"
    if a["status"] != "tested":
        return f"| {v} | {a['status']} | - | - | - | - | - | - | - | {'; '.join(a.get('problems', []))[:120]} |"
    t, va = a["train"], a.get("val")
    val = f"{va['n_ok']}/{len(va['seeds'])}" if va else "-"
    calls = t["twin_calls"] + (va["twin_calls"] if va else 0)
    secs = t["twin_seconds"] + (va["twin_seconds"] if va else 0)
    p = _progress(a, key)
    err = f"{p:.4g}" if isinstance(p, (int, float)) else "-"
    why = a.get("fail_reason") or ("too slow" if a.get("too_slow") else
                                   f"passed, score {a['score']:.4f}" if a.get("score") else "passed")
    return (f"| {v} | {t['n_ok']}/{len(t['seeds'])}{'' if t['complete'] else '*'} | {val} | {_fmt(t)} | {_fmt(va)} | "
            f"{err} | {t['mean_seconds']} | {calls} | {secs / 60:.1f} | {why[:120].replace('|', '/')} |")


def _best(s: dict) -> dict | None:
    best = next((a for a in s.get("attempts", []) if a["version"] == s.get("best_version")), None)
    return best if best and best["status"] == "tested" else None


def write_run_summary(run_dir: Path):
    s = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    tk = s.get("tokens", {})
    best = _best(s)
    lines = [f"# {s['task']} - run {s['run_id']}", "",
             f"- LLM: {s['llm']} (effort {s['effort']}); status: **{s['status']}**",
             f"- seeds: {s.get('seeds', '-')}; " + (f"probe (older factory): {s['probe']}; " if s.get("probe") else "")
             + f"lessons at start: {s.get('lessons_at_start', '-')}"
             + (f" (general: {s['general_lessons']})" if s.get("general_lessons") else ""),
             f"- iterations {s.get('iterations', 0)}, LLM calls {s.get('llm_calls', 0)} "
             f"(of which lessons update: {s.get('distill_calls', 0)}; failed in transit, retried: "
             f"{s.get('llm_failed_calls', 0)}), tokens in {tk.get('input', 0)} "
             f"/ out {tk.get('output', 0)} / cache read {tk.get('cache_read', 0)} / cache write {tk.get('cache_write', 0)}",
             f"- twin time {s.get('twin_seconds', 0) / 60:.1f} min, twin calls {s.get('twin_calls', 0)}, "
             f"wall time {s.get('wall_seconds', 0) / 60:.1f} min, best version v{(s.get('best_version') or 0):03d}",
             f"- score of the best version (success rate / (1 + mean s / 300)): train {_fmt(best['train']) if best else '-'}, "
             f"holdout {_fmt(best.get('val')) if best else '-'} (holdout = development estimate of the unseen-seed "
             "score; the real check is the organisers' bench on fresh seeds, `pixi run bench`)"]
    if s.get("operator_note"):
        lines.append(f"- operator note: {s['operator_note']}")
    lines += ["", "| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls "
              "| twin min | result / why it failed |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    try:
        key = config.load_task(s["task"]).get("progress_key")
    except Exception:          # task file renamed or removed: show the table without the error column
        key = None
    lines += [_attempt_row(a, key) for a in s.get("attempts", [])]
    lines += ["", "`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested "
              "seeds as failed, so it is a lower bound."]
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _status(s: dict) -> str:
    st = s["status"]
    return (st.split(":")[0] + ": LLM error" if st.startswith("stopped: LLM error") else st)[:60].replace("|", "/")


def write_overview():
    runs = [json.loads(f.read_text(encoding="utf-8")) for f in sorted(config.RUNS_DIR.glob("*/*/run.json"))]
    evals = [(f, json.loads(f.read_text(encoding="utf-8"))) for f in sorted(config.RUNS_DIR.glob("*/eval-*/eval.json"))]
    rows = ["# Skill factory runs", "",
            "Score = success rate / (1 + mean run time / 300 s), the challenge's metric. `*` = fail-fast lower bound.",
            "LLM calls are split into skill building (draft + repairs) and the lessons update at the end of a run.", "",
            "## Per task", "",
            "| task | runs | iterations | LLM calls (skill+lessons) | tokens in/out | twin min | delivered skill "
            "| test success | test score |",
            "|---|---|---|---|---|---|---|---|---|"]

    def totals(rs):
        return (f"{len(rs)} | {sum(s.get('iterations', 0) for s in rs)} | "
                f"{sum(s.get('llm_calls', 0) - s.get('distill_calls', 0) for s in rs)}+"
                f"{sum(s.get('distill_calls', 0) for s in rs)} | "
                f"{sum(s.get('tokens', {}).get('input', 0) for s in rs)}/"
                f"{sum(s.get('tokens', {}).get('output', 0) for s in rs)} | "
                f"{sum(s.get('twin_seconds', 0) for s in rs) / 60:.1f}")

    for task in sorted({s["task"] for s in runs}):
        rs = [s for s in runs if s["task"] == task and s.get("llm") != "mock"]       # mock = pipeline tests
        last = next((e for f, e in reversed(evals) if f.parent.parent.name == task), None)
        delivered = next((s["run_id"] for s in reversed(rs) if s.get("delivered")), None)
        test = f"{(str(last['n_ok']) + '/' + str(len(last['seeds']))) if last else '-'} | {_fmt(last)}"
        if delivered:      # cost up to and including the run that delivered the skill (run ids sort by time)
            upto = [s for s in rs if s["run_id"] <= delivered]
            rows.append(f"| {task}: **to the delivered skill** | {totals(upto)} | run {delivered} | {test} |")
        rows.append(f"| {task}: all runs | {totals(rs)} | {('run ' + delivered) if delivered else '-'} | {test} |")
    rows += ["", "Totals over the real (non-mock) development runs of the task, failed and stopped ones included. "
             "\"To the delivered skill\" counts the runs up to the one that delivered it: the cost of getting there. "
             "\"All runs\" adds later experiments (e.g. baseline runs without lessons).", "",
             "## Per run", "",
             "| task | run | lessons at start | status | iterations | LLM calls (skill+lessons) | tokens in/out "
             "| twin min | twin calls | best | train | holdout | train score | holdout score |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for s in runs:
        tk = s.get("tokens", {})
        best = _best(s)
        t, v = (best["train"], best.get("val")) if best else (None, None)
        tr = f"{t['n_ok']}/{len(t['seeds'])}" if t else "-"
        va = f"{v['n_ok']}/{len(v['seeds'])}" if v else "-"
        rows.append(f"| {s['task']} | [{s['run_id']}]({s['task']}/{s['run_id']}/summary.md)"
                    f"{' (mock)' if s.get('llm') == 'mock' else ''} | {s.get('lessons_at_start', '-')} | "
                    f"{_status(s)} | {s.get('iterations', 0)} | "
                    f"{s.get('llm_calls', 0) - s.get('distill_calls', 0)}+{s.get('distill_calls', 0)} | "
                    f"{tk.get('input', 0)}/{tk.get('output', 0)} | "
                    f"{s.get('twin_seconds', 0) / 60:.1f} | {s.get('twin_calls', 0)} | "
                    f"v{(s.get('best_version') or 0):03d} | {tr} | {va} | {_fmt(t)} | {_fmt(v)} |")
    if evals:
        rows += ["", "## Test-seed evaluations (unseen seeds, run once per delivered skill)", "",
                 "| task | evaluation | skill | seeds | success | mean s | score | twin calls |",
                 "|---|---|---|---|---|---|---|---|"]
        for f, e in evals:
            skill = Path(e["skill"]).name + (f" ({e['skill_sha']})" if e.get("skill_sha") else "") if e.get("skill") else "-"
            rows.append(f"| {f.parent.parent.name} | {f.parent.name} | {skill} | "
                        f"{e['seeds']} | {e['n_ok']}/{len(e['seeds'])} | {e['mean_seconds']} | {_fmt(e)} | "
                        f"{e.get('twin_calls', 0)} |")
    config.RUNS_DIR.mkdir(parents=True, exist_ok=True)
    (config.RUNS_DIR / "SUMMARY.md").write_text("\n".join(rows) + "\n", encoding="utf-8")
