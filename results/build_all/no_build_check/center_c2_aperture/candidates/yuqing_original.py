"""C2 aperture centring by the beam walk through crossover (TEM, Au on holey carbon).

Physics: with the C2 aperture off centre, the beam centre on the specimen moves ("walks") linearly with the C2
setting, through crossover; the walk is linear in the aperture position: walk = K . (p - p0), where K = walk per
aperture displacement (calibrated in every run by two known aperture moves) and p0 = the aperture position at
which the beam grows and shrinks concentrically (zero walk). Everything is measured in the run; no stored offset.
Method:
1. Go to the lowest magnification (largest field) so the converged/spread beam stays in the field.
2. Pick two C2 settings, one on each side of crossover (beam spread and converged), where the beam is a
   complete or edge-fitted ellipse; beam centre = centre of a conic fitted to the beam edge (robust to clipping).
3. Walk at the start position and after +d in x and +d in y of the aperture -> K (2x2). Solve the aperture move
   that brings the walk to zero (concentric beam), move, re-measure and correct until the predicted offset is small.
4. Restore magnification and C2 intensity (beam shift is restored if it was used to recentre the beam).

Known limit on the digital twin (measured, see INSTRUMENT_NOTES.md): the twin's misalignment metric is centred
~5.7 um away from the concentric (zero-walk) position, by the same vector on every seed. No in-run observable was
found that reveals this offset (beam shape, current, clipping, diffraction, specimen image, LM mode, spot size,
defocus, stigmator, all 12 alignment registers, gun tilt/shift, C1/projector lens values, and the linearity of
the walk in the aperture position over +-100 um (linear to 0.03 px, so no symmetry centre to find) were all
tested), so this skill ends at the zero-walk position.
"""
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

SKILL = {
    "name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
    "description": "Centre the C2 aperture from the beam walk between a spread and a converged C2 setting "
                   "(edge-ellipse beam centre at the lowest magnification), with the walk-per-aperture-move matrix "
                   "calibrated in the run; target = zero walk (concentric beam).",
    "parameters": {
        "frame_px": {"default": 512, "min": 512, "max": 1024, "faster": "lower"},
        "exposure_s": {"default": 0.05, "min": 0.01, "max": 0.5},
        "i_lo": {"default": 0.38, "min": 0.25, "max": 0.44},
        "i_hi": {"default": 0.52, "min": 0.48, "max": 0.65},
        "i_pre": {"default": 0.03, "min": 0.0, "max": 0.1},
        "i_step": {"default": 0.02, "min": 0.01, "max": 0.05},
        "frac_min": {"default": 0.02, "min": 0.002, "max": 0.05},
        "frac_max": {"default": 0.6, "min": 0.3, "max": 0.9},
        "edge_min": {"default": 80, "min": 30, "max": 300},
        "cal_step_um": {"default": 5.0, "min": 1.0, "max": 15.0},
        "max_move_um": {"default": 60.0, "min": 10.0, "max": 150.0},
        "done_um": {"default": 0.025, "min": 0.01, "max": 0.2, "faster": "higher"},
        "max_iter": {"default": 4, "min": 1, "max": 8, "faster": "lower"},
        "recentre_px": {"default": 150.0, "min": 50.0, "max": 250.0},
        "bs_cal_um": {"default": 1.0, "min": 0.2, "max": 3.0},
    },
}


# ----------------------------------------------------------------------------------------------- acquisition
def acquire(m, p):
    img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, int(p["frame_px"]), float(p["exposure_s"]))
    return np.asarray(img.data, dtype=float), float(img.metadata.binary_result.pixel_size.x)


def set_intensity(m, p, value, from_below=True):
    """Approach every C2 setting from the same side (lens hysteresis)."""
    if from_below and p["i_pre"] > 0:
        m.optics.intensity = float(value - p["i_pre"])
    m.optics.intensity = float(value)


def acquire_beam(m, p, value):
    set_intensity(m, p, value)
    im, px = acquire(m, p)
    return analyse_beam(im, p), px


def acquire_walk(m, p, i_lo, i_hi):
    """Beam centres at the two C2 settings; returns (walk px (x, y) or None, fit lo, fit hi, pixel m)."""
    fa, px = acquire_beam(m, p, i_lo)
    fb, _ = acquire_beam(m, p, i_hi)
    if not (fa and fb and fa["ok"] and fb["ok"]):
        return None, fa, fb, px
    return np.array([fb["xc"] - fa["xc"], fb["yc"] - fa["yc"]]), fa, fb, px


# ----------------------------------------------------------------------------------------------- analysis
def _conic_centre(xx, yy):
    mx, my = xx.mean(), yy.mean()
    s = max(xx.std(), yy.std(), 1.0)
    x, y = (xx - mx) / s, (yy - my) / s
    A = np.column_stack([x * x, x * y, y * y, x, y])
    coef, *_ = np.linalg.lstsq(A, np.ones_like(x), rcond=None)
    a, b, c, d, e = coef
    M = np.array([[2 * a, b], [b, 2 * c]])
    if a <= 0 or np.linalg.det(M) <= 0:
        return None
    x0, y0 = np.linalg.solve(M, [-d, -e])
    r = A @ coef - 1.0
    return mx + s * x0, my + s * y0, float(np.sqrt(np.mean(r ** 2)))


def analyse_beam(im, p):
    """Beam disc: lit fraction and centre from a conic fit to its edge (frame-border pixels excluded).
    Returns None when no beam is seen; 'ok' says whether the centre is trustworthy."""
    lo, hi = np.percentile(im, 1), np.percentile(im, 99.5)
    if hi - lo < 20:
        return None
    mask = im > lo + 0.5 * (hi - lo)
    lab, n = ndi.label(mask)
    if n == 0:
        return None
    sizes = ndi.sum(mask, lab, range(1, n + 1))
    mask = lab == (1 + int(np.argmax(sizes)))
    frac = float(mask.mean())
    edge = mask & ~ndi.binary_erosion(mask)
    edge[:2, :] = False; edge[-2:, :] = False; edge[:, :2] = False; edge[:, -2:] = False
    yy, xx = np.nonzero(edge)
    out = {"frac": frac, "n": int(len(xx)), "ok": False, "xc": float("nan"), "yc": float("nan")}
    if len(xx) < 10:
        return out
    r = _conic_centre(xx.astype(float), yy.astype(float))
    if r is None:
        return out
    out.update(xc=float(r[0]), yc=float(r[1]), res=r[2])
    H, W = im.shape
    inside = 0 <= out["xc"] < W and 0 <= out["yc"] < H        # centre of a mostly-outside beam is unreliable
    out["ok"] = bool(p["frac_min"] <= frac <= p["frac_max"] and len(xx) >= p["edge_min"] and r[2] < 0.05
                     and inside)
    return out


def analyse_offset(K, w, w_target):
    """Aperture move (m) that turns the measured walk w into w_target, given K (px walk per m of aperture)."""
    return np.linalg.solve(K, w_target - w)


# ----------------------------------------------------------------------------------------------- control
def choose_setting(m, p, value, sign, log, tag):
    """Move a C2 setting until its beam is a well-fitted ellipse: too large -> towards crossover (sign),
    too small / line focus -> away from crossover."""
    f = None
    for _ in range(6):
        f, px = acquire_beam(m, p, value)
        log.append([tag, round(value, 3), None if f is None else round(f["frac"], 3),
                    None if f is None else bool(f["ok"])])
        if f is not None and f["ok"]:
            return value, f
        if (f is not None and np.isfinite(f["xc"]) and p["frac_min"] <= f["frac"] <= p["frac_max"]
                and f["n"] >= p["edge_min"]):
            return value, f                           # right size, only off the field: needs beam shift
        if f is not None and f["frac"] > p["frac_max"]:
            value += sign * p["i_step"]
        else:
            value -= sign * p["i_step"]
        value = float(np.clip(value, 0.05, 0.95))
    return value, f


def recentre_beam(m, p, value, f, log):
    """Bring the beam centre near the frame centre with beam shift (matrix calibrated by two moves)."""
    d = m.optics.deflectors
    b0 = d.beam_shift
    step = p["bs_cal_um"] * 1e-6
    cols = []
    for ex, ey in [(1.0, 0.0), (0.0, 1.0)]:
        col = None
        for sgn in (1.0, -1.0):                      # a step that pushes the beam out is retried the other way
            s_ = sgn * step
            d.beam_shift = Point(b0.x + ex * s_, b0.y + ey * s_)
            g, _ = acquire_beam(m, p, value)
            if g is not None and np.isfinite(g["xc"]) and g["n"] >= p["edge_min"]:
                col = [(g["xc"] - f["xc"]) / s_, (g["yc"] - f["yc"]) / s_]
                break
        if col is None:
            d.beam_shift = b0
            return False
        cols.append(col)
    B = np.array(cols).T
    n = p["frame_px"] / 2.0 - 0.5
    try:
        s = np.linalg.solve(B, [n - f["xc"], n - f["yc"]])
    except np.linalg.LinAlgError:
        d.beam_shift = b0
        return False
    s = np.clip(s, -5e-6, 5e-6)
    d.beam_shift = Point(b0.x + float(s[0]), b0.y + float(s[1]))
    log.append(["recentre_bs_um", round(float(s[0]) * 1e6, 3), round(float(s[1]) * 1e6, 3)])
    return True


def move_aperture(ap, pos):
    ap.position = Point(float(pos[0]), float(pos[1]))
    q = ap.position
    return np.array([float(q.x), float(q.y)])


# ----------------------------------------------------------------------------------------------- run
def run(microscope, **params):
    p = dict((k, v["default"]) for k, v in SKILL["parameters"].items())
    p.update(params)
    m = microscope
    ap = m.optics.aperture_mechanisms.C2
    mag0 = m.optics.magnification.value
    i0 = float(m.optics.intensity)
    bs0 = m.optics.deflectors.beam_shift
    log = dict(steps=[], walks=[])
    pos = np.array([float(ap.position.x), float(ap.position.y)])
    log["start_um"] = [round(v * 1e6, 3) for v in pos]
    try:
        mags = list(m.optics.magnification.available_values)
        m.optics.magnification.value = min(mags, key=lambda v: v.nominal)
        # spread / converged settings on both sides of crossover, beam fully fitted
        i_lo, f_lo = choose_setting(m, p, float(p["i_lo"]), +1.0, log["steps"], "lo")
        i_hi, f_hi = choose_setting(m, p, float(p["i_hi"]), -1.0, log["steps"], "hi")
        n = p["frame_px"] / 2.0
        for k in range(2):
            far = [f for f in (f_lo, f_hi) if f is not None and np.isfinite(f["xc"])
                   and max(abs(f["xc"] - n), abs(f["yc"] - n)) > p["recentre_px"]]
            if not far and f_lo and f_lo["ok"] and f_hi and f_hi["ok"]:
                break
            # recentre on the larger (better fitted) beam, then re-check both settings
            cands = [(f, v) for f, v in ((f_lo, i_lo), (f_hi, i_hi)) if f is not None and np.isfinite(f["xc"])]
            if cands:
                ref, v = max(cands, key=lambda c: c[0]["n"])
                recentre_beam(m, p, v, ref, log["steps"])
            i_lo, f_lo = choose_setting(m, p, i_lo, +1.0, log["steps"], "lo%d" % (k + 2))
            i_hi, f_hi = choose_setting(m, p, i_hi, -1.0, log["steps"], "hi%d" % (k + 2))
        log["i_lo_hi"] = [round(i_lo, 3), round(i_hi, 3)]

        def walk():
            w, fa, fb, px = acquire_walk(m, p, i_lo, i_hi)
            log["walks"].append(None if w is None else [round(float(w[0]), 2), round(float(w[1]), 2)])
            return w, px

        # calibration of K: walk at the start and after known aperture moves in x and y
        d = p["cal_step_um"] * 1e-6
        w0, px = walk()
        if w0 is None:
            raise RuntimeError("beam walk not measurable at the start position")
        p1 = move_aperture(ap, pos + [d, 0.0])
        w1, _ = walk()
        p2 = move_aperture(ap, pos + [0.0, d])
        w2, _ = walk()
        if w1 is None or w2 is None:
            raise RuntimeError("beam walk not measurable after calibration moves")
        K = np.column_stack([(w1 - w0) / (p1[0] - pos[0]), (w2 - w0) / (p2[1] - pos[1])])
        log["K_px_per_um"] = np.round(K * 1e-6, 4).tolist()
        # walk target = zero walk: the beam grows and shrinks concentrically through crossover
        w_t = np.zeros(2)
        cur, w = p2, w2
        for it in range(int(p["max_iter"])):
            delta = analyse_offset(K, w, w_t)
            nd = float(np.linalg.norm(delta))
            if nd > p["max_move_um"] * 1e-6:
                delta *= p["max_move_um"] * 1e-6 / nd
            cur = move_aperture(ap, cur + delta)
            w_new, _ = walk()
            if w_new is None:
                break
            w = w_new
            resid = float(np.linalg.norm(analyse_offset(K, w, w_t)))
            log.setdefault("resid_um", []).append(round(resid * 1e6, 4))
            if resid < p["done_um"] * 1e-6:
                break
    finally:
        m.optics.intensity = i0
        m.optics.deflectors.beam_shift = bs0
        m.optics.magnification.value = mag0
    q = ap.position
    log["final_um"] = [round(float(q.x) * 1e6, 3), round(float(q.y) * 1e6, 3)]
    return log
