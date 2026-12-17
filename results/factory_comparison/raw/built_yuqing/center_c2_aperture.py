"""Centre the C2 aperture (TEM, 20 kx): remove the beam walk through C2 crossover.

Physics: with the C2 aperture off centre, the illuminated disc moves when the C2 (intensity) setting passes through
crossover; its centre moves one way on the under-focused side and the other way on the over-focused side. The walk
vector w = centre(I_b) - centre(I_a), with I_a / I_b on opposite sides of crossover, is linear in the aperture
offset: w = M d. With the aperture centred w = 0.
Method (all measured in the run):
1. Coarse intensity scan, then a fine scan near the smallest lit area: fit disc radius r = s |I - I_c| to find the
   crossover I_c and slope s; choose I_a, I_b = I_c -/+ r_target / s (discs well inside the frame).
2. Measure w at the start aperture position, then after two known aperture moves (x, y): gives the 2x2 matrix M.
3. Move the aperture to cancel w; re-measure and correct until |w| is below tolerance (Newton with measured M).
4. Restore the starting intensity.
"""
import numpy as np
from scipy import ndimage
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

SKILL = {
    "name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
    "description": "Centre the C2 aperture by cancelling the beam-disc walk between two C2 settings on opposite "
                   "sides of crossover; aperture-move-to-walk matrix calibrated at run time, Newton iterations.",
    "parameters": {
        "frame_px": {"default": 512, "min": 512, "max": 1024, "faster": "lower"},
        "exp_s": {"default": 0.05, "min": 0.01, "max": 0.5, "faster": "lower"},
        "coarse_step": {"default": 0.1, "min": 0.02, "max": 0.1, "faster": "higher"},
        "fine_half": {"default": 0.06, "min": 0.02, "max": 0.1, "faster": "lower"},
        "fine_step": {"default": 0.02, "min": 0.005, "max": 0.03, "faster": "higher"},
        "r_target_frac": {"default": 0.25, "min": 0.1, "max": 0.4},
        "cal_step_um": {"default": 4.0, "min": 1.0, "max": 10.0},
        "tol_px": {"default": 0.3, "min": 0.05, "max": 2.0, "faster": "higher"},
        "max_iter": {"default": 4, "min": 1, "max": 8, "faster": "lower"},
        "max_move_um": {"default": 60.0, "min": 10.0, "max": 200.0},
        "thr_frac": {"default": 0.5, "min": 0.2, "max": 0.8},
        "approach_dI": {"default": 0.05, "min": 0.005, "max": 0.2},
    },
}


# ----------------------------------------------------------------------------------------------- acquisition
def acquire(m, p):
    return m.acquisition.acquire_camera_image(CameraType.BM_CETA, int(p["frame_px"]), float(p["exp_s"])).data


def acquire_at(m, p, intensity):
    m.optics.intensity = float(intensity)
    return acquire(m, p)


# ----------------------------------------------------------------------------------------------- analysis
def analyse_disc(img, p):
    """Bright disc: returns dict(r_px, cx, cy, clipped, frac) or None if no beam visible."""
    d = np.asarray(img, dtype=float)
    hi = float(np.percentile(d, 99.9))
    if hi <= 0:
        return None
    mask = d > p["thr_frac"] * hi
    lab, n = ndimage.label(mask)
    if n == 0:
        return None
    sizes = ndimage.sum(mask, lab, range(1, n + 1))
    k = int(np.argmax(sizes)) + 1
    comp = lab == k
    comp = ndimage.binary_fill_holes(comp)
    yy, xx = np.nonzero(comp)
    h, w = d.shape
    clipped = bool(comp[0, :].any() or comp[-1, :].any() or comp[:, 0].any() or comp[:, -1].any())
    area = float(comp.sum())
    return {"r_px": float(np.sqrt(area / np.pi)), "cx": float(xx.mean()), "cy": float(yy.mean()),
            "clipped": clipped, "frac": area / (h * w), "n": int(n)}


def fit_crossover(Is, rs):
    """Fit r = s |I - Ic| (least squares over a fine Ic grid); returns (Ic, s, rms)."""
    Is, rs = np.asarray(Is, float), np.asarray(rs, float)
    best = None
    for ic in np.linspace(Is.min(), Is.max(), 2001):
        a = np.abs(Is - ic)
        den = float((a * a).sum())
        if den <= 0:
            continue
        s = float((a * rs).sum() / den)
        res = float(np.sqrt(np.mean((rs - s * a) ** 2)))
        if best is None or res < best[2]:
            best = (float(ic), s, res)
    return best


# ----------------------------------------------------------------------------------------------- procedures
def find_levels(m, p, log):
    """Return (I_a, I_b): C2 settings on both sides of crossover giving discs of the target radius."""
    npx = None
    coarse = {}
    for v in np.arange(0.0, 1.0 + 1e-9, p["coarse_step"]):
        v = round(float(v), 4)
        im = acquire_at(m, p, v)
        npx = im.shape[0]
        coarse[v] = analyse_disc(im, p)
    keys = [k for k in sorted(coarse) if coarse[k] is not None]
    if not keys:
        raise RuntimeError("no beam visible at any C2 setting")
    k0 = min(keys, key=lambda k: coarse[k]["frac"])
    log["coarse_min"] = [k0, round(coarse[k0]["frac"], 4)]
    pts = {}
    for v in np.arange(k0 - p["fine_half"], k0 + p["fine_half"] + 1e-9, p["fine_step"]):
        v = round(float(v), 4)
        if not 0.0 <= v <= 1.0:
            continue
        r = coarse.get(v) or analyse_disc(acquire_at(m, p, v), p)
        if r is not None:
            pts[v] = r
    for v, r in coarse.items():
        if r is not None and v not in pts:
            pts[v] = r
    good = [(v, r["r_px"]) for v, r in sorted(pts.items()) if not r["clipped"] and r["r_px"] > 0.04 * npx]
    if len(good) < 3:
        raise RuntimeError("too few unclipped discs to locate crossover: %s" % good)
    Ic, s, rms = fit_crossover([g[0] for g in good], [g[1] for g in good])
    log["crossover"] = {"Ic": round(Ic, 5), "slope_px": round(s, 1), "rms_px": round(rms, 2), "n": len(good)}
    dI = p["r_target_frac"] * npx / s
    Ia, Ib = Ic - dI, Ic + dI
    if Ia < 0 or Ib > 1:
        raise RuntimeError("crossover too near the end of the C2 range: Ic=%.4f dI=%.4f" % (Ic, dI))
    return Ia, Ib


def walk(m, p, Ia, Ib):
    """Disc-centre walk vector (px) between I_a and I_b; also returns the two discs."""
    m.optics.intensity = float(max(0.0, Ia - p["approach_dI"]))   # C2 hysteresis: approach both from below
    a = analyse_disc(acquire_at(m, p, Ia), p)
    b = analyse_disc(acquire_at(m, p, Ib), p)
    if a is None or b is None:
        raise RuntimeError("beam disc lost at walk measurement")
    if a["clipped"] or b["clipped"]:
        raise RuntimeError("beam disc clipped by the frame edge at walk measurement")
    return np.array([b["cx"] - a["cx"], b["cy"] - a["cy"]]), a, b


def set_ap(c2, xy):
    c2.position = Point(x=float(xy[0]), y=float(xy[1]))
    q = c2.position
    return np.array([q.x, q.y])


def run(microscope, **params):
    p = {k: v["default"] for k, v in SKILL["parameters"].items()}
    p.update(params)
    m = microscope
    log = {}
    o = m.optics
    c2 = o.aperture_mechanisms.C2
    I0 = float(o.intensity)
    q = c2.position
    pos0 = np.array([q.x, q.y])
    log["start_ap_um"] = [round(v * 1e6, 3) for v in pos0]
    try:
        Ia, Ib = find_levels(m, p, log)
        log["Ia_Ib"] = [round(Ia, 5), round(Ib, 5)]
        w0, a, b = walk(m, p, Ia, Ib)
        log["r_ab_px"] = [round(a["r_px"], 1), round(b["r_px"], 1)]
        st = p["cal_step_um"] * 1e-6
        cols = []
        for e in (np.array([1.0, 0.0]), np.array([0.0, 1.0])):
            pa = set_ap(c2, pos0 + st * e)
            wk, _, _ = walk(m, p, Ia, Ib)
            cols.append((wk - w0) / float(np.dot(pa - pos0, e)))
        M = np.column_stack(cols)                       # px of walk per metre of aperture move
        log["M_px_per_um"] = (M * 1e-6).round(3).tolist()
        if abs(np.linalg.det(M)) < 1e-12 * max(np.abs(M).max(), 1e-30) ** 2:
            raise RuntimeError("singular aperture-to-walk matrix")
        Minv = np.linalg.inv(M)
        pos = pos0.copy()
        w = w0
        hist = [[round(float(w0[0]), 2), round(float(w0[1]), 2)]]
        converged = False
        for it in range(int(p["max_iter"])):
            step = -Minv @ w
            nrm = float(np.hypot(*step))
            if nrm > p["max_move_um"] * 1e-6:
                step *= p["max_move_um"] * 1e-6 / nrm
            pos = set_ap(c2, pos + step)
            w, _, _ = walk(m, p, Ia, Ib)
            hist.append([round(float(w[0]), 2), round(float(w[1]), 2)])
            if float(np.hypot(*w)) < p["tol_px"]:
                converged = True
                break
        log["walk_hist_px"] = hist
        log["converged"] = converged
        log["final_ap_um"] = [round(v * 1e6, 3) for v in pos]
        log["residual_um_est"] = (Minv @ w * 1e6).round(3).tolist()
    except Exception as e:                                # report the failure, never a silent default
        log["error"] = repr(e)
        log["converged"] = False
    finally:
        o.intensity = I0
    return log
