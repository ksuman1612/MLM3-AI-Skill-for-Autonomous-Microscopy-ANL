"""find_particles on specimens other than the task's powder. The organizers grade this task on specimens the factory has
not seen, so this runs the skill on every twin specimen that has particles, with the official start and the official
matching rule (only the specimen name differs). A (size, aspect) request with fewer than --min-true particles in the
box is skipped: with no true particle the official F1 is 0 whatever the skill returns.

    pixi run python evaluation/find_particles_specimens.py [skill.py] [--seeds 201 202] [--port 7591] [--specimens ...]

Measurement only. Do not tune a skill on these results and do not show them to the LLM (CLAUDE.md, Rules)."""
import argparse
import importlib.util
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from factory import twin  # noqa: E402
from mlm3 import skills  # noqa: E402

SPECIMENS = ["MgO_Au_ZnO_powder", "Au_on_holey_carbon", "MgO_cubes_on_lacey", "MgO_small_cubes", "FeOx_core_shell",
             "needles_on_holey", "Ag_nanoprisms", "nanotubes_on_lacey"]
REQUESTS = [(size, aspect) for size in ([10.0, 30.0], [20.0, 60.0], [40.0, 120.0])       # the six requests of the
            for aspect in ([1.0, 1.6], [3.0, 50.0])]                                     # official prepare


def wanted(sample, params, truth):
    (cx, cy), (ox, oy) = truth["centre_nm"], truth["offset_nm"]
    cx, cy = cx + ox, cy + oy
    return [p for p in skills._particles(sample, cx - 3000, cy - 3000, cx + 3000, cy + 3000)
            if params["size_nm"][0] <= p["equivalent_diameter_nm"] <= params["size_nm"][1]
            and params["aspect"][0] <= skills._aspect(p) <= params["aspect"][1]]


def start(m, sample, seed):
    """The official find_particles start (skills.prepare), on another specimen."""
    skills._base(m, sample, seed, 20_000, "find_particles")
    p = m.specimen.stage.position
    return {"centre_nm": (p.x * 1e9, p.y * 1e9), "offset_nm": skills._frame_offset(m)}


def grade(ps, truth, result):
    """The official matching rule (skills.check)."""
    ox, oy = truth["offset_nm"]
    found = [(float(v[0]) + ox, float(v[1]) + oy) for v in (result or {}).get("positions_nm", [])]
    used, tp = set(), 0
    for x, y in found:
        for i, p in enumerate(ps):
            if i not in used and math.hypot(p["x_nm"] - x, p["y_nm"] - y) <= 0.5 * p["equivalent_diameter_nm"] + 5:
                used.add(i); tp += 1
                break
    prec, rec = (tp / len(found) if found else 0.0), (tp / len(ps) if ps else 1.0)
    f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
    return f1 >= 0.6, {"true": len(ps), "found": len(found), "matched": tp, "f1": round(f1, 3)}


ap = argparse.ArgumentParser()
ap.add_argument("skill", nargs="?", default="skills/find_particles.py")
ap.add_argument("--seeds", type=int, nargs="+", default=[201, 202])
ap.add_argument("--specimens", nargs="+", default=SPECIMENS)
ap.add_argument("--min-true", type=int, default=5)
ap.add_argument("--port", type=int, default=7591)
ap.add_argument("--out", default="runs/find_particles_specimens.json")
a = ap.parse_args()

spec = importlib.util.spec_from_file_location("skill", a.skill)
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
rows = []
with twin.fresh(a.port, "runs/find_particles_specimens_twin.log"):
    m = skills.connect(a.port)
    for sample in a.specimens:
        for seed in a.seeds:
            for size, aspect in REQUESTS:
                params = {"size_nm": size, "aspect": aspect}
                truth = start(m, sample, seed)
                ps = wanted(sample, params, truth)
                row = dict(specimen=sample, seed=seed, **params)
                if len(ps) < a.min_true:
                    row.update(skipped=True, true=len(ps))
                else:
                    t0, err = time.time(), None
                    try:
                        out = mod.run(m, **params)
                    except Exception as ex:
                        out, err = {}, repr(ex)
                    ok, det = grade(ps, truth, out)
                    row.update(ok=bool(ok), seconds=round(time.time() - t0, 1), error=err, **det)
                rows.append(row)
                print(json.dumps(row), flush=True)
                Path(a.out).write_text(json.dumps(rows, indent=1), encoding="utf-8")
