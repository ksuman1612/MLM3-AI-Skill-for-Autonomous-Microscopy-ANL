"""Measure the hand-in skills the way the jury does: the organizers' scorer on seeds nothing has used before, then harder starts.

    pixi run python -m evaluation.jury_benchmark [skills] [--first-seed 2000] [--seeds 10] [--port 7700] [--part unseen|harder|both]

Part 1 is timed, so it runs alone: one twin, the tasks in the organizers' order. Part 2 is pass or fail only (specimens, tilt
backlash and height errors from tasks/*.yaml), so its two tasks run side by side, each on its own twin.
Writes results/jury_benchmark/{unseen_seeds,harder_starts}.json."""
import argparse
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from factory import twin
from factory.config import load_task
from factory.loop import stress_cases

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "jury_benchmark"


def harder(folder, name, port, tmp):
    task, rows = load_task(name)[0], []
    groups = {}
    for part in ("stress", "stress_exam"):
        for case in stress_cases(task[part]) if task.get(part) else []:
            groups.setdefault(case.get("backlash"), []).append((part, case))
    for backlash, cases in groups.items():               # tilt backlash lives in the twin's environment: one twin per setting
        with twin.fresh(port, str(tmp / ("twin_%s.log" % name)), backlash and {"TEM_TWIN_TILT_BACKLASH": backlash}):
            for i, (part, case) in enumerate(cases):     # one process per case: a start that cannot be set up skips only itself
                out = tmp / ("%s_%s_%d.json" % (name, port, i))
                out.unlink(missing_ok=True)
                arg = dict(path=str(folder / (name + ".py")), task=name, seeds=[case], port=port, limit=task["time_limit_s"],
                           names=task["trace_metrics"], out=str(out))
                p = subprocess.run([sys.executable, "-m", "factory.evaluate", json.dumps(arg)], cwd=ROOT, capture_output=True,
                                   text=True, encoding="utf-8", errors="replace", timeout=task["time_limit_s"] + 240)
                row = {"list": part, "case": case}
                if p.returncode or not out.is_file():
                    row.update(ok=None, why="start could not be set up: " + (p.stderr.strip().splitlines() or ["?"])[-1])
                else:
                    r = json.loads(out.read_text(encoding="utf-8"))["runs"][0]
                    row.update(ok=bool(r["ok"]), seconds=r["seconds"], check=r.get("check"), error=str(r.get("error") or "")[-300:])
                rows.append(row)
                print(name, case, {True: "pass", False: "FAIL", None: "not set up"}[row["ok"]], flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", nargs="?", default="skills")
    ap.add_argument("--first-seed", type=int, default=2000)
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--port", type=int, default=7700)
    ap.add_argument("--part", choices=["unseen", "harder", "both"], default="both")
    a = ap.parse_args()
    folder, tmp = Path(a.folder).resolve(), ROOT / "runs" / "jury_benchmark"
    OUT.mkdir(parents=True, exist_ok=True)
    tmp.mkdir(parents=True, exist_ok=True)
    sha = {p.stem: hashlib.sha256(p.read_bytes()).hexdigest()[:12] for p in sorted(folder.glob("*.py"))}

    if a.part != "harder":
        from mlm3 import skills
        with twin.fresh(a.port, str(tmp / "twin_unseen.log")):
            r = skills.evaluate(str(folder), range(a.first_seed, a.first_seed + a.seeds), port=a.port)
        (OUT / "unseen_seeds.json").write_text(json.dumps({"first_seed": a.first_seed, "seeds": a.seeds, "sha256": sha, **r}, indent=1,
                                                          default=float), encoding="utf-8")
        for name, t in r["tasks"].items():
            print(name, {k: t.get(k) for k in ("success_rate", "mean_seconds", "score")}, flush=True)
        print("total", r["score"], flush=True)
    if a.part != "unseen":
        names = ["tem_autofocus", "eucentric_height"]
        with ThreadPoolExecutor(2) as pool:
            rows = list(pool.map(lambda n: harder(folder, n[1], a.port + 10 * n[0], tmp), enumerate(names, 1)))
        (OUT / "harder_starts.json").write_text(json.dumps({"sha256": sha, "tasks": dict(zip(names, rows))}, indent=1, default=str),
                                                encoding="utf-8")


if __name__ == "__main__":
    main()
