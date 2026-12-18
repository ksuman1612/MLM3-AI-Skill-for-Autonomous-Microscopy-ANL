"""One command builds all five skills: the loop with the best record on that task first, the other on failure, then the best candidate per task.

    pixi run python -m factory.build_all [--tasks all] [--escalate failure|always] [--no-build] [--select-seeds 900-909]
                                         [--port 7601] [--jobs 1] [--install] [--dry-run] [--llm cli|api]

Build: per task, the loop named in FIRST, else Suman's stateless loop (python -m factory <task>). If that one does not deliver a skill that
passes its own tests, the other one runs (Yuqing's agentic loop: factories/yuqing). Backup, when both deliver nothing: Joseph's single loop (factory/loop.py).
Each product is a candidate. --no-build takes the skills already in the repository instead.
Gate: factory/checker.py on every candidate. Select: the organizers' scorer on the selection seeds, a fresh twin per
candidate; rank by success rate, then score, then mean time; on a full tie the earlier candidate (the incumbent) wins.
Deliver: runs/build_all/<stamp>/selection.md and .json; --install copies the winners to skills/ and the report to results/."""
import argparse
import concurrent.futures
import contextlib
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

from . import checker
from .config import ROOT, SELECTION, check_selection

TASKS = ["tem_autofocus", "eucentric_height", "center_c2_aperture", "find_particles", "raster_count"]
# Escalation order. Evidence that no single loop wins everywhere: results/factory_comparison/raw/ (seeds 900-909) and
# docs/factory_comparison/index.html. Stateless was best on three tasks, agentic on two, single on none, so single only runs when both others deliver nothing.
ESCALATION = ["stateless", "agentic", "single"]  # primary, secondary, backup; also the order for a task no loop has a record on
# Tasks that go straight to the other loop. find_particles: stateless found no working skill in the comparison and 9/10 live
# (results/live_build_17dec/README.md); the hand-in, 10/10, came from agentic. Routing uses our own test seeds, never the skill.
FIRST = {"find_particles": "agentic"}
YUQING = ROOT / "factories" / "yuqing"
EXISTING = {"handin": "skills/{t}.py", "previous_handin": "results/{t}/previous_handin/{t}.py",   # --no-build, in tie order
            "yuqing_original": "factories/yuqing/skills/{t}.py", "stateless_delivered": "runs/stateless/delivered/{t}.py"}


def order(task):
    """Loops for a task: the one with the best record on it, then the rest."""
    return sorted(ESCALATION, key=lambda mode: mode != FIRST.get(task, ESCALATION[0]))


def command(mode, task, port, llm=None, stub=False):
    """(argv, cwd) of one loop, through its own command line."""
    py = sys.executable
    if mode == "stateless":
        head = [py, "-m", "tests.stateless_stub_run"] if stub else [py, "-m", "factory"]   # stub: test only, no LLM
        return head + [task, "--port", str(port)] + (["--llm", llm] if llm else []), ROOT
    if mode == "agentic":                                      # `--task all --tasks`: her run folder keeps the product
        return [py, "-m", "factory", "run", "--task", "all", "--tasks", task, "--config", "configs/v5.json",
                "--port", str(port)], YUQING
    return [py, "-m", "factory", task, "--mode", "single", "--port", str(port)], ROOT


def product(mode, task, since):
    """The skill file a loop made after `since` (epoch seconds), or None."""
    if mode == "stateless":
        found = [ROOT / "runs" / "stateless" / "delivered" / (task + ".py")]
    elif mode == "agentic":
        found = [d / "skills" / (task + ".py") for d in (YUQING / "factory_runs").glob("*_all")]
    else:
        found = []
        for d in (ROOT / "runs" / "factory").glob("*-" + task):
            chosen = json.loads((d / "ledger.json").read_text(encoding="utf-8")).get("chosen") if (d / "ledger.json").is_file() else None
            found += [d / chosen / (task + ".py")] if chosen else []
    found = [f for f in found if f.is_file() and f.stat().st_mtime >= since]
    return max(found, key=lambda f: f.stat().st_mtime) if found else None


def build(task, out, a, port):
    """Run the loops in escalation order; returns [(origin, file)] and the build record of each loop."""
    cands, record = [], []
    for mode in order(task):
        argv, cwd = command(mode, task, port, a.llm, a.llm_stub)
        rec = {"mode": mode, "command": ["python"] + argv[1:], "cwd": cwd.relative_to(ROOT).as_posix()}
        record.append(rec)
        if a.dry_run:
            print("DRY RUN", task, mode, "cwd=%s" % cwd, " ".join(argv), flush=True)
            continue
        since, log = time.time() - 1, out / ("build_%s.log" % mode)
        from . import twin                                     # the agentic `run` starts no twin of its own (its README)
        with open(log, "w", encoding="utf-8") as f, (twin.fresh(port, str(out / "twin_agentic.log")) if mode == "agentic"
                                                     else contextlib.nullcontext()):
            rec["exit_code"] = subprocess.run(argv, cwd=cwd, stdout=f, stderr=subprocess.STDOUT).returncode
        made = product(mode, task, since)
        rec["product"] = made.relative_to(ROOT).as_posix() if made else None
        if made:
            cands.append((mode, shutil.copy(made, out / "candidates" / (mode + ".py"))))
        ok = made is not None and (rec["exit_code"] == 0 or mode != "stateless")   # stateless exits 0 only on train+holdout
        if ok and a.escalate == "failure":
            break
    return cands, record


def score(task, file, seeds, port, out):
    """The organizers' scorer on one candidate, in a child process with a fresh twin; returns its result for the task."""
    folder = out / "score" / Path(file).stem
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copy(file, folder / (task + ".py"))
    res = folder / "result.json"
    with open(folder / "score.log", "w", encoding="utf-8") as f:
        subprocess.run([sys.executable, "-u", "-m", "factory.build_all", "_score", str(folder), task, json.dumps(seeds),
                        str(port)], cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
    return json.loads(res.read_text(encoding="utf-8")) if res.is_file() else {"error": "scorer crashed, see score.log"}


def _score_child(folder, task, seeds, port):
    from mlm3 import skills
    from . import twin
    with twin.fresh(int(port), str(Path(folder) / "twin.log")):
        r = skills.evaluate(folder, json.loads(seeds), [task], int(port))
    Path(folder, "result.json").write_text(json.dumps(r["tasks"][task], indent=1, default=float), encoding="utf-8")


def rank(rows):
    """Winner among gated, scored rows: success rate, then score, then mean time; ties go to the earlier row."""
    ok = [r for r in rows if not r["gate"] and "success_rate" in r.get("result", {})]
    if not ok:
        return None
    key = lambda r: (r["result"]["success_rate"], round(r["result"]["score"], 6), -r["result"]["mean_seconds"])
    return max(ok, key=key)                                   # max keeps the first of equals: the incumbent


def why(rows, win):
    if win is None:
        return "no candidate passed the gate and the scorer"
    others = [r for r in rows if r is not win and "success_rate" in r.get("result", {})]
    if not others:
        return "the only candidate that passed the gate"
    best = max(others, key=lambda r: (r["result"]["success_rate"], r["result"]["score"]))
    w, b = win["result"], best["result"]
    if w["success_rate"] > b["success_rate"]:
        return "highest success rate (%.2f vs %.2f for %s)" % (w["success_rate"], b["success_rate"], best["origin"])
    if round(w["score"], 6) > round(b["score"], 6):
        return "same success rate, higher score (%.3f vs %.3f for %s)" % (w["score"], b["score"], best["origin"])
    return "tie on success rate and score; faster or the incumbent"


def one_task(task, stamp_dir, a, port):
    out = stamp_dir / task
    (out / "candidates").mkdir(parents=True, exist_ok=True)
    record = []
    if a.no_build:
        cands = [(o, ROOT / p.format(t=task)) for o, p in EXISTING.items() if (ROOT / p.format(t=task)).is_file()]
        cands = [(o, shutil.copy(f, out / "candidates" / (o + ".py"))) for o, f in cands]
    else:
        cands, record = build(task, out, a, port)
        if a.dry_run:
            return {"build": record}
    rows, seen = [], {}
    for origin, f in cands:
        src = Path(f).read_text(encoding="utf-8")
        row = {"origin": origin, "file": str(Path(f).relative_to(ROOT)), "gate": checker.check(src)}
        if src in seen:                                       # the same bytes as an earlier candidate: scored once, under its name
            row["same_as"] = seen[src]
        seen.setdefault(src, origin)
        if not row["gate"] and "same_as" not in row:
            row["result"] = score(task, f, a.seeds, port, out)
            print("%-20s %-20s %s" % (task, origin, {k: row["result"].get(k) for k in ("success_rate", "score", "mean_seconds")}), flush=True)
        rows.append(row)
    win = rank(rows)
    return {"build": record, "candidates": rows, "winner": win and win["origin"], "winner_file": win and win["file"],
            "why": why(rows, win)}


def report(sel, seeds):
    lines = ["# build_all selection, seeds %d-%d" % (seeds[0], seeds[-1]), "",
             "| task | candidate | gate | passes | score | mean s | winner |", "|---|---|---|---|---|---|---|"]
    for task, s in sel.items():
        for r in s.get("candidates", []):
            res = r.get("result", {})
            n = sum(x["ok"] for x in res.get("runs", []))
            lines.append("| %s | %s | %s | %s | %s | %s | %s |" % (
                task, r["origin"], "ok" if not r["gate"] else "rejected: " + "; ".join(r["gate"])[:120],
                "%d/%d" % (n, len(seeds)) if "runs" in res else res.get("error", "same file as " + r["same_as"] if "same_as" in r else "-"),
                "%.3f" % res["score"] if "score" in res else "-", "%.1f" % res["mean_seconds"] if "mean_seconds" in res else "-",
                "**yes**" if r["origin"] == s["winner"] else ""))
    lines += [""] + ["- **%s**: %s, %s" % (t, s.get("winner"), s.get("why")) for t, s in sel.items()]
    return "\n".join(lines) + "\n"


def seed_span(text):
    a, b = (int(x) for x in text.split("-"))
    return list(range(a, b + 1))


def main(argv=None):
    ap = argparse.ArgumentParser(description="Build all five skills and keep the best candidate per task.")
    ap.add_argument("--tasks", nargs="+", default=["all"], choices=TASKS + ["all"])
    ap.add_argument("--escalate", choices=["failure", "always"], default="failure",
                    help="failure: the next loop only when the previous one gave no passing skill; always: all three")
    ap.add_argument("--no-build", action="store_true", help="candidates are the skills already in the repository")
    ap.add_argument("--select-seeds", type=seed_span, default=seed_span("%d-%d" % tuple(SELECTION)), dest="seeds")
    ap.add_argument("--port", type=int, default=7601, help="task i uses port + 10*i when --jobs > 1 (each loop also uses port+1..+2 and +1000)")
    ap.add_argument("--jobs", type=int, default=1, help="tasks in parallel, each with its own twin port")
    ap.add_argument("--install", action="store_true", help="copy the winners to skills/ and the report to results/build_all/")
    ap.add_argument("--dry-run", action="store_true", help="print the loop commands, run nothing")
    ap.add_argument("--llm", help="passed to the stateless loop as --llm, if given")
    ap.add_argument("--llm-stub", action="store_true", help="TEST ONLY: the stateless loop answers from tests/stateless_stub_run.py")
    ap.add_argument("--out", help="report folder; default runs/build_all/<stamp>")
    a = ap.parse_args(argv)
    tasks = TASKS if "all" in a.tasks else a.tasks
    for t in tasks:
        check_selection(t, a.seeds)
    stamp_dir = Path(a.out).resolve() if a.out else ROOT / "runs" / "build_all" / time.strftime("%Y%m%d-%H%M%S")
    stamp_dir.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max(1, a.jobs)) as pool:
        futs = {t: pool.submit(one_task, t, stamp_dir, a, a.port + 10 * (i % a.jobs if a.jobs > 1 else 0)) for i, t in enumerate(tasks)}
        sel = {t: f.result() for t, f in futs.items()}
    if a.dry_run:
        return 0
    (stamp_dir / "selection.json").write_text(json.dumps({"seeds": a.seeds, "tasks": sel}, indent=1, default=float), encoding="utf-8")
    (stamp_dir / "selection.md").write_text(report(sel, a.seeds), encoding="utf-8")
    print(report(sel, a.seeds))
    if a.install:
        for t, s in sel.items():
            if s.get("winner_file"):
                shutil.copy(ROOT / s["winner_file"], ROOT / "skills" / (t + ".py"))
        shutil.copytree(stamp_dir, ROOT / "results" / "build_all" / stamp_dir.name, dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns("twin.log", "__pycache__"))
    return 0


if __name__ == "__main__":
    if sys.argv[1:2] == ["_score"]:
        _score_child(*sys.argv[2:6])
    else:
        sys.exit(main())
