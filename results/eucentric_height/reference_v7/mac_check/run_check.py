"""Mac check of Justin's v7 (and v6) eucentric skills through the factory's own evaluation (Factory.test), no LLM call.

    python -m results.eucentric_height.reference_v7.mac_check.run_check --port 7541   (from the repository root)

Writes every evaluation JSON next to this file and prints one summary line per group."""
import argparse
import json
import shutil
from pathlib import Path

from factory import loop

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--port", type=int, required=True)
a = ap.parse_args()

f = loop.Factory("eucentric_height", dict(calls=0, port=a.port), exam=False)
stress = loop.stress_cases(f.task["stress"])
skills = {}
for name in ("v6", "v7"):
    path = f.dir / name / "eucentric_height.py"
    path.parent.mkdir()
    shutil.copy(loop.ROOT / "reference" / ("eucentric_height_handmade_%s.py" % name), path)
    skills[name] = path

plan = [("v7", loop.span(f.task["seeds"]["train"]), "train"),
        ("v7", stress, "stress"),
        ("v6", stress, "stress"),
        ("v7", [{"seed": 6, "backlash": "0.05,0.25"}, 3], "reset_after_doubled"),   # two groups: doubled-backlash twin, then a default twin
        ("v7", [3], "seed3_alone")]
for name, seeds, label in plan:
    res = f.test(skills[name], seeds, label)
    for p in skills[name].parent.glob("%s_%s*.json" % (name, label)):
        shutil.copy(p, HERE / p.name)
    print(json.dumps({"skill": name, "label": label, "rate": res["rate"], "mean_seconds": round(res["mean_seconds"], 2),
                      "runs": [[r["seed"], r["ok"], r["seconds"], r["check"]] for r in res["runs"]]}, default=str), flush=True)
