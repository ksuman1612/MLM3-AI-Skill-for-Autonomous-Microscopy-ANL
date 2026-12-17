"""Run the organizers' own scorer on a skills folder, all tasks in their order, on a fresh twin (their suggested seeds 100-104).

    pixi run python evaluation/official_check.py [skills] [--first-seed 100] [--seeds 5] [--port 7571]"""
import argparse
import json
from pathlib import Path

from factory import twin
from mlm3 import skills

ap = argparse.ArgumentParser()
ap.add_argument("folder", nargs="?", default="skills")
ap.add_argument("--first-seed", type=int, default=100)
ap.add_argument("--seeds", type=int, default=5)
ap.add_argument("--port", type=int, default=7571)
a = ap.parse_args()
with twin.fresh(a.port, "runs/official_twin.log"):
    r = skills.evaluate(a.folder, range(a.first_seed, a.first_seed + a.seeds), port=a.port)
Path("runs/official_result.json").write_text(json.dumps(r, indent=1, default=float), encoding="utf-8")
print(json.dumps({k: v for k, v in r.items() if k != "runs"}, default=float)[:1500])
