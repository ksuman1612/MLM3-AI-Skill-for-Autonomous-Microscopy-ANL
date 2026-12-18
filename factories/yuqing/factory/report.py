"""`factory report`: one table over all runs and, per run, two plots the operator can check without reading code.

progress.png - every twin run of the development in order: closeness to success per seed (1 = passed), with each LLM
               call marked, so a good run climbs in few calls.
check.png    - the task's own check: the end state per seed against the success limit (development, held-out and
               final seeds), e.g. true defocus after autofocus with the +/-50 nm band.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from . import SF  # noqa: E402
from .tasks import TASKS  # noqa: E402

BLUE, ORANGE, AQUA, INK, INK2, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
PHASE = {"dev": (BLUE, "development seeds"), "heldout": (ORANGE, "held-out seeds"), "final": (AQUA, "final seeds (never used)")}
COLS = ["run", "task", "version", "status", "attempts", "llm_calls", "turns", "tokens_in", "tokens_out", "cost_usd",
        "twin_seconds_dev", "frames_dev", "final_success", "final_mean_seconds", "final_score",
        "all_llm_calls", "timed_out_calls", "dropped_events", "all_turns", "all_cost_usd", "audit_calls",
        "audit_verdicts", "factory_twin_runs", "tool_twin_runs", "tuned_heldout_drop"]


def transcript_cost(path, model="opus-5-5"):
    """Lower-bound cost of one LLM call from its transcript (usage of every assistant message that arrived)."""
    from .llm import OUT_TOKENS_PER_CHAR, PRICE_PER_MTOK
    per, chars = {}, 0
    for l in Path(path).read_text(errors="replace", encoding="utf-8").splitlines():
        try:
            e = json.loads(l)
        except Exception:
            continue
        msg = e.get("message") if isinstance(e, dict) else None
        if e.get("type") == "assistant" and isinstance(msg, dict):
            if msg.get("usage"):
                per[msg.get("id") or len(per)] = msg["usage"]
            for c in msg.get("content") or []:
                if isinstance(c, dict):
                    chars += len(json.dumps(c.get("input"))) if c.get("type") == "tool_use" else len(
                        c.get("text") or c.get("thinking") or "")
    price = next((v for k, v in PRICE_PER_MTOK.items() if k in model), None)
    if not price:
        return None
    u = {k: sum(m.get(k) or 0 for m in per.values()) for k in price}
    u["output_tokens"] = max(u["output_tokens"], int(chars * OUT_TOKENS_PER_CHAR))   # streamed counts are partial
    return round(sum(u[k] * price[k] for k in price) / 1e6, 3)


def recount(run):
    """Every LLM call, reviewer call and twin run in the task folder, counted from the logs (log.jsonl and the
    events an interrupted run set aside in log.interrupted.jsonl), so a summary cannot hide timed-out or dropped
    calls. Cost of a timed-out call is a lower bound (marked cost_estimated in its log line)."""
    ev, dropped = events(run), []
    if (run / "log.interrupted.jsonl").exists():
        dropped = [json.loads(l) for l in (run / "log.interrupted.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    allev = ev + dropped
    calls = [e for e in allev if e["event"] == "llm_call"]
    aud = [e for e in allev if e["event"] == "audit"]
    tc = [e for e in allev if e["event"] == "tune_confirm"]
    acc = max([i for i, e in enumerate(ev) if e["event"] == "accept"] or [len(ev)])
    ho = [e for e in ev[:acc] if e["event"] == "twin_run" and e.get("phase") == "heldout" and not e.get("params")]
    base_ho = sum(1 for e in ho[-5:] if e.get("ok"))       # the accepted (untuned) attempt's held-out seeds
    logged = {Path(e["transcript"]).name for e in calls + aud if e.get("transcript")}
    orphans = [t for t in sorted(run.glob("transcript_*.jsonl")) if t.name not in logged]   # killed before logging
    est = 0.0
    for e in calls:
        if e.get("cost_usd") is None and e.get("transcript") and Path(e["transcript"]).exists():
            est += transcript_cost(e["transcript"]) or 0
    orphan_cost = sum(transcript_cost(t) or 0 for t in orphans)
    return dict(all_llm_calls=len(calls) + len(orphans), unlogged_calls=[t.name for t in orphans],
                cost_from_transcripts_usd=round(est + orphan_cost, 3),
                timed_out_calls=sum(1 for e in calls if e.get("cost_estimated") or
                                    str(e.get("reply", "")).startswith("timeout after")),
                dropped_events=len(dropped),
                dropped_llm_calls=sum(1 for e in dropped if e["event"] == "llm_call"),
                all_turns=sum(e.get("turns") or 0 for e in calls) + sum(e.get("turns") or 0 for e in aud),
                all_cost_usd=round(sum(e.get("cost_usd") or 0 for e in calls) + sum(e.get("cost_usd") or 0 for e in aud)
                                   + est + orphan_cost, 3),
                audit_calls=len(aud), audit_verdicts=[e.get("verdict") for e in aud],
                factory_twin_runs=sum(1 for e in allev if e["event"] == "twin_run"),
                tool_twin_runs=sum(1 for e in allev if e["event"] == "tool_twin_run"),
                tuned_heldout_drop=bool(tc and tc[-1].get("confirmed") and tc[-1].get("heldout_ok", 0) < base_ho))


def events(run):
    return [json.loads(l) for l in (run / "log.jsonl").read_text(encoding="utf-8").splitlines()]


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def progress_plot(run, ev, task):
    xs, ys, ok, calls, n = [], [], [], [], 0
    for e in ev:
        if e["event"] == "llm_call":
            calls.append((n + 0.5, e.get("kind")))
        elif e["event"] == "twin_run" and e["phase"] in ("dev", "heldout"):
            n += 1
            q = 1.0 if e["ok"] else 0.0
            key, thr = TASKS[task]["metric"]
            v = (e.get("details") or {}).get(key)
            if v is not None and not e["ok"]:
                q = min(1.0, float(v) / thr) if key == "f1" else min(1.0, thr / max(abs(float(v)), 1e-12))
            xs.append(n); ys.append(q); ok.append(e["ok"])
    if not xs:
        return
    fig, ax = plt.subplots(figsize=(8, 3.4), dpi=130)
    style(ax)
    for x, kind in calls:
        ax.axvline(x, color=INK2, lw=1, ls=(0, (2, 2)))
        ax.text(x, 1.12, kind, rotation=90, va="bottom", ha="center", fontsize=8, color=INK2)
    ax.scatter([x for x, o in zip(xs, ok) if o], [y for y, o in zip(ys, ok) if o], s=36, color=BLUE,
               edgecolor="white", lw=1.5, label="seed passed", zorder=3)
    ax.scatter([x for x, o in zip(xs, ok) if not o], [y for y, o in zip(ys, ok) if not o], s=40, color=ORANGE,
               marker="X", edgecolor="white", lw=0.8, label="seed failed", zorder=3)
    ax.set_ylim(-0.05, 1.1)
    ax.set_xlabel("twin run (in order)", color=INK, fontsize=9)
    ax.set_ylabel("closeness to success", color=INK, fontsize=9)
    ax.set_title("%s: development progress, %d LLM call%s (dashed)" % (task, len(calls), "" if len(calls) == 1 else "s"), color=INK, fontsize=10,
                 loc="left", pad=48)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(run / "progress.png")
    plt.close(fig)


def check_plot(run, ev, task):
    key, thr = TASKS[task]["metric"]
    runs = [e for e in ev if e["event"] == "twin_run" and (e.get("details") or {}).get(key) is not None]
    if not runs:
        return
    last = {}
    for e in runs:                       # the last result per (phase, seed): the delivered version
        last[(e["phase"], e["seed"])] = e
    fig, ax = plt.subplots(figsize=(8, 3.4), dpi=130)
    style(ax)
    labels, i = [], 0
    for phase in ("dev", "heldout", "final"):
        pts = sorted((s, e) for (p, s), e in last.items() if p == phase)
        if not pts:
            continue
        color, name = PHASE[phase]
        xs = list(range(i, i + len(pts)))
        ys = [float(e["details"][key]) for _, e in pts]
        ax.scatter(xs, ys, s=40, color=color, edgecolor="white", lw=1.5, label=name, zorder=3)
        labels += [str(s) for s, _ in pts]
        i += len(pts) + 1
        labels.append("")
    if key == "f1":
        ax.axhline(thr, color=INK2, lw=1)
        ax.text(0, thr, " pass above %.1f" % thr, va="bottom", fontsize=8, color=INK2)
    else:
        lo = -thr if key in ("defocus_nm", "end_um") else 0
        ax.axhspan(lo, thr, color=GRID, zorder=0)
        ax.text(-0.4, thr, "pass band", va="bottom", fontsize=8, color=INK2)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_xlabel("seed", color=INK, fontsize=9)
    ax.set_ylabel(key, color=INK, fontsize=9)
    ax.set_title("%s: end state per seed (last version run)" % task, color=INK, fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(run / "check.png")
    plt.close(fig)


def main():
    rows = []
    for sp in sorted((SF / "factory_runs").glob("**/summary.json")):
        run = sp.parent
        if not (run / "log.jsonl").exists():
            continue
        s = json.loads(sp.read_text(encoding="utf-8"))
        if not isinstance(s, dict):      # baseline runs: a list of phase rows
            continue
        s["recount"] = recount(run)       # regenerated from the logs on every report
        sp.write_text(json.dumps(s, indent=1, default=float), encoding="utf-8")
        s.update(s["recount"])
        ev = events(run)
        progress_plot(run, ev, s["task"])
        check_plot(run, ev, s["task"])
        rows.append(dict({k: s.get(k) for k in COLS}, run=str(run.relative_to(SF / "factory_runs"))))
    out = SF / "factory_runs" / "summary.csv"
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print("  ".join("%s=%s" % (k, r[k]) for k in COLS))
    print("table:", out)
