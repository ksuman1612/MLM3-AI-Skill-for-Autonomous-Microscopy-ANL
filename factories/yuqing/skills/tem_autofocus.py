"""TEM autofocus for a thin specimen (Au on holey carbon) at ~200 kx.

Method (all decisions from measurements made in the run):
1. Illumination: the start beam may be at crossover (dark field of view) or partly lit. Check the current C2
   setting and its neighbours; if not uniformly lit, sweep C2 and keep the brightest setting whose neighbours are
   also uniformly lit (margin against beam-size changes). Exposure is then chosen for a target count level.
2. Focus metric: excess image power in a mid-frequency band over the white shot-noise floor (highest band),
   normalised by that floor. It is lowest at Gaussian focus (thin phase object) and rises on both sides.
3. Coarse: the true defocus can be tens of um (specimen far from eucentric height, defocus setting at its limit).
   The defocus setting is recentred to 0 by moving stage z (z and defocus add). Then the beam-tilt image shift
   (shift = tilt difference x defocus) gives the defocus: one +-tilt pair, a known z step calibrates
   shift-per-defocus (scale, direction, sign) at run time, then z corrections with growing tilt until small.
   Fallback if that fails: a centre-out z scan with a step narrower than the near-focus valley, each candidate
   checked for rising contrast on both sides (rejects vacuum / featureless fields; a hole triggers a side step).
4. Fine: a through-focus series with the objective defocus; the contrast minimum is the midpoint between the two
   steep walls of the metric (level crossing), window extended until both walls saturate. The minimum-contrast
   focus of a weak phase object lies at small underfocus, ~0.44 sqrt(Cs lambda); that step is added at the end.
"""
import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {
    "name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
    "description": "Focus the objective lens in TEM imaging: fix illumination, recentre defocus via stage z, coarse "
                   "focus from the run-time calibrated beam-tilt image shift (z-scan fallback), fine defocus series "
                   "with a band-power (contrast-minimum) criterion, wall-midpoint estimate and min-contrast offset.",
    "parameters": {
        "frame_px": {"default": 512, "min": 512, "max": 1024, "faster": "lower"},
        "int_step": {"default": 0.1, "min": 0.025, "max": 0.2, "faster": "higher"},
        "int_check_step": {"default": 0.05, "min": 0.02, "max": 0.1},
        "int_exp_s": {"default": 0.1, "min": 0.05, "max": 0.5},
        "lit_min_counts": {"default": 10.0, "min": 5.0, "max": 50.0},
        "uniform_min": {"default": 0.6, "min": 0.3, "max": 0.9},
        "target_counts": {"default": 1500.0, "min": 300.0, "max": 5000.0},
        "exp_min_s": {"default": 0.2, "min": 0.05, "max": 1.0},
        "exp_max_s": {"default": 6.0, "min": 0.5, "max": 10.0},
        "band_lo": {"default": 10.0, "min": 3.0, "max": 60.0},
        "band_hi": {"default": 160.0, "min": 60.0, "max": 200.0},
        "floor_lo": {"default": 200.0, "min": 170.0, "max": 230.0},
        "floor_hi": {"default": 250.0, "min": 230.0, "max": 256.0},
        "high_lo": {"default": 80.0, "min": 60.0, "max": 120.0},
        "high_hi": {"default": 160.0, "min": 130.0, "max": 200.0},
        "shift_k0": {"default": 1.0, "min": 0.1, "max": 1.0},
        "shift_pnr_min": {"default": 15.0, "min": 8.0, "max": 40.0},
        "bt_tilt0_mrad": {"default": 0.1, "min": 0.05, "max": 0.5},
        "bt_cal_um": {"default": 10.0, "min": 3.0, "max": 20.0},
        "bt_gmin_px_um": {"default": 0.5, "min": 0.1, "max": 2.0},
        "bt_iter": {"default": 4, "min": 2, "max": 8, "faster": "lower"},
        "bt_done_um": {"default": 0.3, "min": 0.1, "max": 1.0, "faster": "higher"},
        "bt_tilt_max_mrad": {"default": 1.0, "min": 0.3, "max": 2.0},
        "bt_grow_um": {"default": 20.0, "min": 5.0, "max": 50.0},
        "coarse_step_um": {"default": 1.0, "min": 0.6, "max": 1.5, "faster": "higher"},
        "coarse_range_um": {"default": 150.0, "min": 20.0, "max": 300.0, "faster": "lower"},
        "cand_E": {"default": 0.3, "min": 0.1, "max": 0.6},
        "cand_H": {"default": 1.3, "min": 1.1, "max": 1.5},
        "wall_check_um": {"default": 1.5, "min": 1.0, "max": 2.5},
        "wall_thr": {"default": 0.25, "min": 0.1, "max": 0.6},
        "relocate_um": {"default": 2.0, "min": 0.5, "max": 5.0},
        "fine_step_um": {"default": 0.2, "min": 0.1, "max": 0.4, "faster": "higher"},
        "fine_half_um": {"default": 1.6, "min": 0.8, "max": 3.0, "faster": "lower"},
        "fine_max_half_um": {"default": 3.6, "min": 2.0, "max": 6.0, "faster": "lower"},
        "level_frac": {"default": 0.5, "min": 0.15, "max": 0.7},
        "wall_min": {"default": 0.3, "min": 0.1, "max": 2.0},
        "wall_sat": {"default": 0.75, "min": 0.5, "max": 0.95},
        "min_contrast_k": {"default": 0.44, "min": 0.0, "max": 1.0},
        "cs_mm": {"default": 1.2, "min": 0.5, "max": 3.0},
        "ht_kv": {"default": 200.0, "min": 80.0, "max": 300.0},
        "defocus_limit_um": {"default": 25.0, "min": 5.0, "max": 30.0},
    },
}

_GEOM = {}


def _geom(n):
    if n not in _GEOM:
        yy, xx = np.indices((n, n))
        _GEOM[n] = (np.hypot(yy - n // 2, xx - n // 2), np.outer(np.hanning(n), np.hanning(n)))
    return _GEOM[n]


# ----------------------------------------------------------------------------------------------- acquisition
def acquire(m, p, exp):
    img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, int(p["frame_px"]), float(exp))
    return np.asarray(img.data, dtype=float)


# ----------------------------------------------------------------------------------------------- analysis
def analyse_lighting(im, p):
    """(mean counts, uniformity = min/max of 4x4 block means)."""
    n = im.shape[0] // 4 * 4
    b = im[:n, :n].reshape(4, n // 4, 4, n // 4).mean(axis=(1, 3))
    return float(im.mean()), float(b.min() / max(b.max(), 1e-9))


def analyse_power(im, p):
    """(E, H): E = band power over the shot-noise floor, normalised by the floor (0 = only noise), a broad
    valley around focus; H = high-band power / floor, ~1 only within a few 100 nm of focus (saturates beyond)."""
    n = im.shape[0]
    r, w = _geom(n)
    s = n / 512.0
    mu = max(float(im.mean()), 1e-9)
    P = np.abs(np.fft.fftshift(np.fft.fft2((im - mu) * w))) ** 2
    fl = max(P[(r >= p["floor_lo"] * s) & (r < p["floor_hi"] * s)].mean(), 1e-12)
    sig = P[(r >= p["band_lo"] * s) & (r < p["band_hi"] * s)].mean()
    hi = P[(r >= p["high_lo"] * s) & (r < p["high_hi"] * s)].mean()
    return float(sig / fl - 1.0), float(hi / fl)


def analyse_focus(im, p):
    return analyse_power(im, p)[0]


def analyse_walls(u, y, frac):
    """Midpoint of the two level crossings of a valley-shaped curve. Level = min + frac*(lower end - min).
    Returns (centre or None, need_left, need_right)."""
    u = np.asarray(u, float); y = np.asarray(y, float)
    i0 = int(np.argmin(y))
    ymin = y[i0]
    L = ymin + frac * (min(y[0], y[-1]) - ymin)
    xl = xr = None
    for k in range(i0, 0, -1):
        if y[k - 1] >= L > y[k]:
            xl = u[k] + (L - y[k]) * (u[k - 1] - u[k]) / (y[k - 1] - y[k]); break
    for k in range(i0, len(y) - 1):
        if y[k + 1] >= L > y[k]:
            xr = u[k] + (L - y[k]) * (u[k + 1] - u[k]) / (y[k + 1] - y[k]); break
    if xl is None or xr is None:
        return None, xl is None, xr is None
    return 0.5 * (xl + xr), False, False


def analyse_shift(a, b, k0=1.0):
    """Shift of image b relative to a (pixels, (dy, dx)) by (optionally low-pass weighted) phase correlation;
    returns (dy, dx, peak-to-noise ratio of the correlation surface) - the last is the reliability measure."""
    n0, n1 = a.shape
    w = np.outer(np.hanning(n0), np.hanning(n1))
    A = np.fft.fft2((a - a.mean()) * w)
    B = np.fft.fft2((b - b.mean()) * w)
    ky = np.fft.fftfreq(n0)[:, None]; kx = np.fft.fftfreq(n1)[None, :]
    lp = np.exp(-(ky ** 2 + kx ** 2) / k0 ** 2)
    F = np.conj(A) * B
    F = F / (np.abs(F) + 1e-12) * lp
    c = np.fft.fftshift(np.fft.ifft2(F).real) / lp.sum()
    i, j = np.unravel_index(int(np.argmax(c)), c.shape)

    def sub(cm, c0, cp):
        den = cm - 2 * c0 + cp
        return 0.5 * (cm - cp) / den if den < 0 else 0.0
    di = sub(c[(i - 1) % n0, j], c[i, j], c[(i + 1) % n0, j])
    dj = sub(c[i, (j - 1) % n1], c[i, j], c[i, (j + 1) % n1])
    pnr = (c[i, j] - np.median(c)) / max(float(c.std()), 1e-12)
    return float(i - n0 // 2 + di), float(j - n1 // 2 + dj), float(pnr)


def analyse_vertex(u, y):
    """Parabolic vertex through the minimum and its neighbours (u equally spaced)."""
    i = int(np.argmin(y))
    if 0 < i < len(y) - 1:
        y0, y1, y2 = y[i - 1], y[i], y[i + 1]
        den = y0 - 2 * y1 + y2
        if den > 0:
            return float(u[i] + 0.5 * (y0 - y2) / den * (u[i + 1] - u[i]))
    return float(u[i])


# ----------------------------------------------------------------------------------------------- procedures
def setup_illumination(m, p, log):
    """Choose a C2 setting that lights the whole field uniformly, with lit neighbours; return counts per second."""
    o = m.optics
    i0 = float(o.intensity)
    st = float(p["int_step"])
    cache = {}

    def look(v):
        v = round(float(v), 4)
        if v not in cache:
            o.intensity = v
            im = acquire(m, p, p["int_exp_s"])
            cache[v] = analyse_lighting(im, p)
        return cache[v]

    def good(v):
        mu, un = look(v)
        return mu >= p["lit_min_counts"] and un >= p["uniform_min"]

    cs = float(p["int_check_step"])
    lo_v, hi_v = max(0.0, i0 - cs), min(1.0, i0 + cs)
    if good(i0) and good(lo_v) and good(hi_v):
        o.intensity = i0
        log["illum"] = {"kept": i0, "checked": {str(k): v for k, v in cache.items()}}
        return i0, cache[round(i0, 4)][0] / p["int_exp_s"]
    def nb_ok(v):                                   # acceptable neighbour: uniformly lit, maybe dim
        mu, un = look(v)
        return mu >= 0.5 * p["lit_min_counts"] and un >= p["uniform_min"]

    grid = [round(v, 4) for v in np.arange(st, 1.0 + 1e-9, st)]
    ok = {v: good(v) for v in grid}
    for a, b in zip(grid[:-1], grid[1:]):          # refine at every lit / unlit transition
        if ok[a] != ok[b]:
            mid = round(0.5 * (a + b), 4)
            ok[mid] = good(mid)
    for v in [k for k in sorted(ok) if ok[k]]:     # a lit setting next to the crossover edge: try one step away
        for sgn in (-1, 1):
            nb = round(v + sgn * st / 2, 4)
            if nb in ok and not nb_ok(nb):
                w = round(v - sgn * st / 2, 4)
                if 0.0 < w <= 1.0 and w not in ok:
                    ok[w] = good(w)
    keys = sorted(ok)
    cands = [v for i, v in enumerate(keys) if ok[v]
             and (i == 0 or nb_ok(keys[i - 1])) and (i == len(keys) - 1 or nb_ok(keys[i + 1]))]
    if not cands:
        cands = [v for v in grid if ok[v]]
    if not cands:
        cands = list(cache.keys())
    best = max(cands, key=lambda v: cache[v][0])
    o.intensity = best
    log["illum"] = {"chosen": best, "sweep": {str(k): [round(a, 1), round(b, 2)] for k, (a, b) in sorted(cache.items())}}
    return best, cache[best][0] / p["int_exp_s"]


def recentre_defocus(m, p, log):
    """Move the objective defocus setting to 0 and compensate with stage z (z and defocus add)."""
    f = m.optics.focusing.tem
    d = float(f.defocus)
    if abs(d) > 1e-9:
        st = m.specimen.stage
        z = float(st.position.z)
        st.absolute_move(StagePosition(z=z + d))
        f.defocus = 0.0
    log["recentre_um"] = d * 1e6


def acquire_tilt_pair(m, p, exp, a):
    """Two frames with the illumination tilted by -a and +a (rad) about the current beam tilt; tilt restored."""
    from autoscript_tem_microscope_client.structures import Point
    d = m.optics.deflectors
    t0 = d.beam_tilt
    ims = []
    try:
        for s in (-1, 1):
            d.beam_tilt = Point(float(t0.x) + s * a, float(t0.y))
            ims.append(acquire(m, p, exp))
    finally:
        d.beam_tilt = t0
    return ims


def measure_tilt_shift(m, p, exp, a):
    """Beam-tilt image shift (pixel vector) and its reliability (peak-to-noise, uniformity of lighting)."""
    i1, i2 = acquire_tilt_pair(m, p, exp, a)
    dy, dx, pnr = analyse_shift(i1, i2, p["shift_k0"])
    un = min(analyse_lighting(i1, p)[1], analyse_lighting(i2, p)[1])
    ok = pnr >= p["shift_pnr_min"] and un >= p["uniform_min"]
    return np.array([dy, dx]), ok, {"s": [round(dy, 2), round(dx, 2)], "pnr": round(pnr, 1), "unif": round(un, 2)}


def coarse_tilt(m, p, exp, log):
    """Coarse focus from the beam-tilt image shift (shift = defocus x tilt difference): one pair, a known stage z
    step to calibrate shift-per-defocus (scale, direction, sign), then corrections with larger tilts until the
    estimate is small. Returns True when it converged."""
    st = m.specimen.stage
    a0 = p["bt_tilt0_mrad"] * 1e-3
    info = {"steps": []}
    log["coarse_tilt"] = info
    a = a0
    moved = False
    for _ in range(4):
        s0, ok, det = measure_tilt_shift(m, p, exp, a)
        info["steps"].append({"a_mrad": a * 1e3, **det})
        if ok:
            break
        if det["pnr"] >= p["shift_pnr_min"]:    # correlates but lighting uneven: beam walks off, smaller tilt
            a /= 2
        elif not moved:                         # nothing to correlate (vacuum?): look at the film next to it
            st.relative_move(StagePosition(x=p["relocate_um"] * 1e-6))
            moved = True
        else:
            return False
    if not ok:
        return False
    dz = p["bt_cal_um"] * 1e-6
    z = float(st.position.z)
    st.absolute_move(StagePosition(z=z + dz))
    s1, ok, det = measure_tilt_shift(m, p, exp, a)
    info["steps"].append({"a_mrad": a * 1e3, "cal": True, **det})
    if not ok:
        return False
    g = (s1 - s0) / dz                          # pixels per metre of defocus at tilt a
    if np.linalg.norm(g) * 1e-6 < p["bt_gmin_px_um"] * a / 1e-3:
        info["bad_cal"] = True
        return False
    df = float(s1 @ g / (g @ g))                # current defocus estimate
    a_g = a
    for _ in range(int(p["bt_iter"])):
        st.relative_move(StagePosition(z=-df))
        if abs(df) < p["bt_done_um"] * 1e-6:
            info["df_um"] = round(df * 1e6, 3)
            return True
        a = min(p["bt_tilt_max_mrad"] * 1e-3, max(a_g, a_g * p["bt_grow_um"] * 1e-6 / max(abs(df), 1e-9)))
        s, ok, det = measure_tilt_shift(m, p, exp, a)
        info["steps"].append({"a_mrad": round(a * 1e3, 3), **det})
        if not ok:                               # nothing to correlate: most likely already close to focus
            info["df_um"] = round(df * 1e6, 3)
            return abs(df) < 3e-6
        df = float(s @ g / (g @ g)) * (a_g / a)
    st.relative_move(StagePosition(z=-df))
    info["df_um"] = round(df * 1e6, 3)
    return abs(df) < 3e-6


def check_walls(m, p, exp, d0, e0):
    """A featureless field (vacuum in a hole, or everything blurred away far from focus) looks like focus in a
    single frame. Near a real focus the contrast rises steeply on both sides: measure +-wall_check around d0.
    Returns (ok, featureless, walls)."""
    f = m.optics.focusing.tem
    walls = []
    for sgn in (-1, 1):
        f.defocus = float(d0 + sgn * p["wall_check_um"] * 1e-6)
        walls.append(analyse_power(acquire(m, p, exp), p)[0])
    f.defocus = float(d0)
    ok = min(walls) - e0 > p["wall_thr"]
    featureless = max(walls + [e0]) < p["wall_thr"]
    return ok, featureless, walls


def coarse_z(m, p, exp, log):
    """Centre-out stage z scan with a step smaller than the width of the near-focus valley (the metrics are flat
    and erratic further out, so only the valley itself can be detected). A frame with low band power E and low
    high-band ratio H is a candidate; it is accepted when the contrast rises on both sides (check_walls). A
    featureless candidate (hole) triggers one sideways stage move and a re-test at the same height."""
    st = m.specimen.stage
    f = m.optics.focusing.tem
    z0 = float(st.position.z)
    d0 = float(f.defocus)
    s = p["coarse_step_um"] * 1e-6
    K = int(round(p["coarse_range_um"] / p["coarse_step_um"]))
    order = [0] + [k for j in range(1, K + 1) for k in (j, -j)]
    E, checks, n = {}, [], 0
    for k in order:
        try:
            st.absolute_move(StagePosition(z=z0 + k * s))
        except Exception:
            continue
        for attempt in range(2):
            e, hh = analyse_power(acquire(m, p, exp), p)
            n += 1
            E[k] = e
            if not (e < p["cand_E"] and hh < p["cand_H"]):
                break
            ok, featureless, walls = check_walls(m, p, exp, d0, e)
            checks.append({"k": k, "E": round(e, 3), "H": round(hh, 3), "walls": [round(w, 3) for w in walls],
                           "ok": bool(ok), "featureless": bool(featureless)})
            if ok:
                log["coarse"] = {"n": n, "dz_um": round(k * s * 1e6, 2), "checks": checks}
                return True
            if not featureless or attempt == 1:
                break
            try:                                   # probably vacuum: look at the film next to it
                st.relative_move(StagePosition(x=p["relocate_um"] * 1e-6))
            except Exception:
                break
    b = min(E, key=E.get)                  # nothing verified: best guess
    st.absolute_move(StagePosition(z=z0 + b * s))
    log["coarse"] = {"n": n, "dz_um": round(b * s * 1e6, 2), "checks": checks, "unverified": True}
    return False


def fine_defocus(m, p, exp, log):
    """Through-focus series with the objective around the current setting; wall-midpoint estimate."""
    f = m.optics.focusing.tem
    dc = float(f.defocus)
    h = p["fine_step_um"] * 1e-6
    n0 = int(round(p["fine_half_um"] / p["fine_step_um"]))
    nmax = int(round(p["fine_max_half_um"] / p["fine_step_um"]))
    lim = p["defocus_limit_um"] * 1e-6
    E = {}

    def meas(idxs):
        for i in idxs:
            if i in E:
                continue
            v = dc + i * h
            if abs(v) > lim:
                continue
            f.defocus = float(v)
            E[i] = analyse_focus(acquire(m, p, exp), p)

    meas(range(-n0, n0 + 1))
    est = None
    for _ in range(12):
        ks = sorted(E)
        y = np.array([E[k] for k in ks])
        ymin = y.min()
        top = max(y.max() - ymin, p["wall_min"])       # ends must reach the saturated part of both walls
        need_l = (y[0] - ymin < p["wall_sat"] * top) or int(np.argmin(y)) <= 1
        need_r = (y[-1] - ymin < p["wall_sat"] * top) or int(np.argmin(y)) >= len(y) - 2
        ext = []
        if need_l and -ks[0] < nmax:
            ext += list(range(ks[0] - 4, ks[0]))
        if need_r and ks[-1] < nmax:
            ext += list(range(ks[-1] + 1, ks[-1] + 5))
        ext = [i for i in ext if abs(i) <= nmax and abs(dc + i * h) <= lim and i not in E]
        if not ext:
            break
        meas(sorted(ext))
    ks = sorted(E)
    u = np.array(ks, float) * h
    y = np.array([E[k] for k in ks])
    c, _, _ = analyse_walls(u, y, p["level_frac"])
    method = "walls"
    if c is None:
        c = analyse_vertex(u, y); method = "vertex"
    log["fine"] = {"n": len(E), "method": method, "offset_nm": round(c * 1e9, 1),
                   "range_um": [round(u[0] * 1e6, 2), round(u[-1] * 1e6, 2)], "E_min": round(float(y.min()), 3)}
    return dc + c


def min_contrast_offset(p):
    """k * sqrt(Cs * lambda) in metres, lambda the relativistic electron wavelength at ht_kv."""
    V = p["ht_kv"] * 1e3
    lam = 6.62607e-34 / np.sqrt(2 * 9.10938e-31 * 1.602177e-19 * V * (1 + 1.602177e-19 * V / (2 * 9.10938e-31 * 2.99792e8 ** 2)))
    return float(p["min_contrast_k"] * np.sqrt(p["cs_mm"] * 1e-3 * lam))


# ----------------------------------------------------------------------------------------------- run
def run(microscope, **params):
    p = {k: v["default"] for k, v in SKILL["parameters"].items()}
    p.update(params)
    m = microscope
    log = {}
    _, rate = setup_illumination(m, p, log)
    exp = float(np.clip(p["target_counts"] / max(rate, 1e-6), p["exp_min_s"], p["exp_max_s"]))
    mu = analyse_lighting(acquire(m, p, exp), p)[0]          # check the count level once, correct the exposure
    if mu > 0:
        exp = float(np.clip(exp * p["target_counts"] / mu, p["exp_min_s"], p["exp_max_s"]))
    log["exposure_s"] = round(exp, 3)
    recentre_defocus(m, p, log)
    try:
        ok = coarse_tilt(m, p, exp, log)
    except Exception as e:                      # beam tilt unavailable: fall back to the z scan
        log["coarse_tilt_error"] = repr(e)[:200]
        ok = False
    if not ok:
        coarse_z(m, p, exp, log)
    d = fine_defocus(m, p, exp, log)
    # The contrast minimum of a thin phase object sits at a small underfocus, about k*sqrt(Cs*lambda)
    # (textbook minimum-contrast defocus, k ~ 0.44); step from there to Gaussian focus.
    d += min_contrast_offset(p)
    log["min_contrast_offset_nm"] = round(min_contrast_offset(p) * 1e9, 1)
    m.optics.focusing.tem.defocus = float(d - 1e-6)      # approach from below, as in the through-focus series
    m.optics.focusing.tem.defocus = float(d)
    log["defocus_m"] = float(m.optics.focusing.tem.defocus)
    log["z_m"] = float(m.specimen.stage.position.z)
    return log
