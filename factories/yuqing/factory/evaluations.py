"""Evaluation side of the bench tasks: what the organisers' bench defines per task besides the success check
(mlm3.skills.check), kept apart from the factory so the factory itself has no task-specific code.

Per task (all optional):
  start(m, skills, seed)        reproduce the start state the bench really gives (the bench runs tasks in a chain)
  answer_frame: True            score in the frame the skill can see: the twin's stage moves the specimen by a hidden
                                fraction of each asked move, and the bench's answer key assumes stage reading =
                                specimen position (operator's decision 2026-12-16)
  adjust(params, truth, out, h) apply that hidden offset h (nm) to what the check compares
  diagnose(skills, params, truth, out, frames)  extra ground-truth numbers for the developer's feedback
An unseen task comes with its own description and check; it needs none of these to run in the factory."""
from __future__ import annotations

import json
import math


def particle_diagnostics(skills, params, truth, out, frames):
    """Where the finds and the misses are: imaged or not, wrong class, systematic offset."""
    cx, cy = truth["centre_nm"]
    ox, oy = truth.get("offset_nm", (0.0, 0.0))      # the check's frame (bench of 17 Dec 2026): true start view
    cx, cy = cx + ox, cy + oy
    allp = skills._particles("MgO_Au_ZnO_powder", cx - 3000, cy - 3000, cx + 3000, cy + 3000)
    want = [p for p in allp if params["size_nm"][0] <= p["equivalent_diameter_nm"] <= params["size_nm"][1]
            and params["aspect"][0] <= skills._aspect(p) <= params["aspect"][1]]
    found = [(float(v[0]) + ox, float(v[1]) + oy) for v in (out or {}).get("positions_nm", [])]
    near_any, offs = 0, []
    for x, y in found:
        best = min(allp, key=lambda p: math.hypot(p["x_nm"] - x, p["y_nm"] - y), default=None)
        if best is None:
            continue
        d = math.hypot(best["x_nm"] - x, best["y_nm"] - y)
        if d <= 0.5 * best["equivalent_diameter_nm"] + 5:
            near_any += 1
        if d <= 300:
            offs.append((x - best["x_nm"], y - best["y_nm"]))

    def imaged(p):
        for f in frames:
            if "pixel_nm" not in f or "shape" not in f:
                continue
            hw, hh = 0.5 * f["shape"][1] * f["pixel_nm"], 0.5 * f["shape"][0] * f["pixel_nm"]
            c = f.get("view_nm") or f["stage_nm"]
            if abs(p["x_nm"] - c[0]) <= hw and abs(p["y_nm"] - c[1]) <= hh:
                return True
        return False
    used = set()
    for x, y in found:
        for i, p in enumerate(want):
            if i not in used and math.hypot(p["x_nm"] - x, p["y_nm"] - y) <= 0.5 * p["equivalent_diameter_nm"] + 5:
                used.add(i)
                break
    missed = [p for i, p in enumerate(want) if i not in used]
    n_not_imaged = sum(1 for p in missed if not imaged(p))
    med = None
    if offs:
        xs, ys = sorted(o[0] for o in offs), sorted(o[1] for o in offs)
        med = [round(xs[len(xs) // 2], 1), round(ys[len(ys) // 2], 1)]
    return {"finds_on_any_particle": near_any, "finds_total": len(found),
            "missed": len(missed), "missed_never_imaged": n_not_imaged,
            "median_offset_to_nearest_particle_nm": med,
            "true_sizes_nm": [round(min((p["equivalent_diameter_nm"] for p in want), default=0), 1),
                              round(max((p["equivalent_diameter_nm"] for p in want), default=0), 1)]}


def _centre_by_distance(get_pos, set_pos, dist, unit_m, step=0.05):
    """Harness only: put a 2-D control where the twin's hidden error metric (a distance, in twin units) is zero.
    Three readings give the centre exactly (|u - d e|^2 = r_e^2); repeated once for the drive's own errors."""
    from autoscript_tem_microscope_client.structures import Point
    for _ in range(2):
        p = get_pos()
        x, y = p.x / unit_m, p.y / unit_m
        r0 = dist()
        set_pos(Point((x + step) * unit_m, y * unit_m)); rx = dist()
        set_pos(Point(x * unit_m, (y + step) * unit_m)); ry = dist()
        ux = (r0 ** 2 + step ** 2 - rx ** 2) / (2 * step)
        uy = (r0 ** 2 + step ** 2 - ry ** 2) / (2 * step)
        set_pos(Point((x + ux) * unit_m, (y + uy) * unit_m))
    return dist()


def hidden_stage_offset(m, skills):
    """Harness only (operator's decision 2026-12-16): the twin's Talos stage profile moves the specimen 0.84 +- 0.12
    of each asked x/y move while the stage reads as asked; the hidden rest accumulates over the twin's whole history
    (S.calStage), and the bench's find_particles answer key wrongly assumes stage reading = specimen position. This
    measures the hidden offset (view centre - stage reading, nm) in the state the skill is in, at its own stage Z:
    the view centre extrapolated to zero true defocus from two frames (the image walks with defocus via beam tilt),
    then defocus restored. Z is not moved: the twin's stage also walks the specimen sideways with height (z_couple
    0.05 / 0.035 nm per nm from the eucentric height), and the skill images and answers at its own Z, so that walk is
    part of the view the skill sees (0.94 um off eucentric = ~57 nm; measuring at the eucentric Z instead scored a
    correct skill against a frame 57 nm away)."""
    from autoscript_tem_microscope_client.enumerations import CameraType
    cfg = skills._cfg(m)
    st = m.specimen.stage; foc = m.optics.focusing.tem
    df0 = foc.defocus
    pts = []
    for d in (-1e-6, 1e-6):
        foc.defocus = df0 + d
        m.acquisition.acquire_camera_image(CameraType.BM_CETA, 256, 0.01)
        c = json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"]
        pts.append((skills.metrics(m)["defocus_nm"], c))
    (f1, c1), (f2, c2) = pts
    w = f1 / (f1 - f2) if abs(f1 - f2) > 1e-6 else 0.0
    view = [c1[0] + w * (c2[0] - c1[0]), c1[1] + w * (c2[1] - c1[1])]
    p = st.position
    off = [view[0] - p.x * 1e9, view[1] - p.y * 1e9]
    foc.defocus = df0
    return off


def bench_like_start(m, skills, task, seed):
    """The bench (mlm3.skills.evaluate) runs the seeds of a task one after another on one twin, and its prepare()
    redraws the hidden column (twin.randomize) without resetting what the previous run moved. So on the bench, seed s
    of center_c2_aperture starts with the C2 aperture and beam shift where a successful run left them on seed s-1, and
    find_particles / raster_count start in the column of the last C2 seed (beam at crossover, height not corrected).
    The factory reproduces exactly that before each run, so a failed attempt cannot poison the next run's start
    (seen: starts 0.52 -> 2.26 -> 2.46 after failed attempts). Uses the twin's truth here in the harness only."""
    if task not in ("center_c2_aperture", "find_particles", "raster_count"):
        return None
    cfg = skills._cfg(m)
    m.optics.intensity = 0.457                       # the value every factory run of the earlier tasks started from
    # find_particles / raster_count: prepare() does not touch the column, so they inherit the column that
    # center_c2_aperture drew last (new eucentric height, 15-45 um off) with the aperture and beam centred and the
    # beam at crossover. A different column per seed (1000 + seed) so a skill cannot rely on one height.
    prev = seed - 1 if task == "center_c2_aperture" else 1000 + seed
    cfg.get_value("twin.randomize=%d" % prev)
    c2 = m.optics.aperture_mechanisms.C2
    if str(c2.insertion_state) != "Inserted":
        c2.insert()
    d = m.optics.deflectors
    r_ap = _centre_by_distance(lambda: c2.position, lambda p: setattr(c2, "position", p),
                               lambda: skills.metrics(m)["c2Aperture"], 20e-6)
    r_bs = _centre_by_distance(lambda: d.beam_shift, lambda p: setattr(d, "beam_shift", p),
                               lambda: skills.metrics(m)["beamShift"], 2.5e-6)
    return {"previous_seed": prev, "c2_left": round(r_ap, 4), "beam_shift_left": round(r_bs, 4)}


def _shift_centre(params, truth, out, h):
    hx, hy = h
    truth = dict(truth, centre_nm=(truth["centre_nm"][0] + hx, truth["centre_nm"][1] + hy))
    pos = [[float(v[0]) + hx, float(v[1]) + hy] for v in (out or {}).get("positions_nm", [])
           if isinstance(v, (list, tuple)) and len(v) == 2]
    return params, truth, dict(out or {}, positions_nm=pos)


def _shift_region(params, truth, out, h):
    x0, y0, x1, y1 = params["region_nm"]
    return dict(params, region_nm=[x0 + h[0], y0 + h[1], x1 + h[0], y1 + h[1]]), truth, out


# Since the organisers' bench of 17 Dec 2026 (MLM3 main e87da64, EDMORE main 4d8f5d6) prepare gives the same start
# for a seed whatever ran before, and the check itself grades find_particles / raster_count in the skill's frame with
# exact stage moves. So no harness start (bench_like_start) and no answer-frame shift (adjust) any more: both would
# now distort the bench. They stay in this file for the earlier versions' records (EVAL_BEFORE_2026_12_17).
EVAL_BEFORE_2026_12_17 = {
    "center_c2_aperture": dict(start=bench_like_start),
    "find_particles": dict(start=bench_like_start, answer_frame=True, adjust=_shift_centre,
                           diagnose=particle_diagnostics),
    "raster_count": dict(start=bench_like_start, answer_frame=True, adjust=_shift_region),
}
EVAL = {
    "find_particles": dict(diagnose=particle_diagnostics),
}
