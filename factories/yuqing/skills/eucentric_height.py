"""Eucentric height by the stage-tilt image shift (TEM, ~100 kx, Au on holey carbon).

Physics: a specimen at height error e above/below the tilt axis moves sideways by e * (sin a2 - sin a1) when the
stage alpha tilt goes from a1 to a2. Two frames at two tilts and their phase-correlation shift therefore give e.
Method (every number measured in the run):
1. Illumination: check the field is lit uniformly; if not, reuse the C2 search of the sibling tem_autofocus.
   Exposure for a target count level.
2. Stage tilt has lost motion on reversal (~0.5-1.3 mrad); the tilt read-back is used as the true tilt, and a move
   that came out too small is continued in the same direction.
3. Coarse: a small tilt step (shift stays well inside the field for errors up to ~200 um) at the start height and
   again after a known z step; the two give the image-shift vector per (metre of height x unit sin tilt):
   direction, scale and sign calibrated at run time. Correct z.
4. Fine: larger tilt steps (sized from the remaining error), correct z, repeat until the estimate is small.
5. Restore alpha tilt to its start value (approached with read-back correction).
"""
import numpy as np
import importlib.util, pathlib
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {
    "name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
    "description": "Set stage Z to the eucentric height from the image shift between two stage tilts (phase "
                   "correlation), with run-time calibration of shift per height by a known z step, coarse-to-fine "
                   "tilt steps, tilt backlash handled by read-back.",
    "parameters": {
        "frame_px": {"default": 512, "min": 512, "max": 1024, "faster": "lower"},
        "target_counts": {"default": 1000.0, "min": 200.0, "max": 5000.0},
        "exp_min_s": {"default": 0.1, "min": 0.05, "max": 1.0},
        "exp_max_s": {"default": 2.0, "min": 0.5, "max": 6.0},
        "lit_min_counts": {"default": 10.0, "min": 5.0, "max": 50.0},
        "uniform_min": {"default": 0.6, "min": 0.3, "max": 0.9},
        "err_max_um": {"default": 200.0, "min": 20.0, "max": 400.0},
        "shift_target_nm": {"default": 60.0, "min": 20.0, "max": 150.0},
        "da_min_mrad": {"default": 0.3, "min": 0.1, "max": 1.0},
        "da_max_mrad": {"default": 20.0, "min": 5.0, "max": 60.0},
        "cal_min_um": {"default": 10.0, "min": 3.0, "max": 30.0},
        "resid_frac": {"default": 0.05, "min": 0.01, "max": 0.3},
        "resid_add_um": {"default": 1.0, "min": 0.2, "max": 5.0},
        "done_um": {"default": 0.15, "min": 0.05, "max": 0.4, "faster": "higher"},
        "fine_iter": {"default": 4, "min": 1, "max": 8, "faster": "lower"},
        "pnr_min": {"default": 10.0, "min": 5.0, "max": 30.0},
        "relocate_um": {"default": 2.0, "min": 0.5, "max": 5.0},
        "tilt_tol_mrad": {"default": 0.05, "min": 0.01, "max": 0.5},
        "k_check_lo": {"default": 0.5, "min": 0.2, "max": 0.9},
        "k_check_hi": {"default": 2.0, "min": 1.1, "max": 5.0},
        "defocus_limit_um": {"default": 25.0, "min": 5.0, "max": 30.0},
        "df_grid_max_um": {"default": 24.0, "min": 6.0, "max": 30.0},
        "df_grid_step_um": {"default": 2.0, "min": 0.5, "max": 4.0},
        "df_min_um": {"default": 5.0, "min": 2.0, "max": 10.0},
    },
}


def _sibling(name):
    s = importlib.util.spec_from_file_location(name, pathlib.Path(__file__).with_name(name + ".py"))
    mod = importlib.util.module_from_spec(s); s.loader.exec_module(mod); return mod


# ----------------------------------------------------------------------------------------------- acquisition
def acquire(m, p, exp):
    img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, int(p["frame_px"]), float(exp))
    return np.asarray(img.data, dtype=float), float(img.metadata.binary_result.pixel_size.x)


# ----------------------------------------------------------------------------------------------- analysis
def analyse_lighting(im):
    """(mean counts, uniformity = min/max of 4x4 block means)."""
    n = im.shape[0] // 4 * 4
    b = im[:n, :n].reshape(4, n // 4, 4, n // 4).mean(axis=(1, 3))
    return float(im.mean()), float(b.min() / max(b.max(), 1e-9))


def analyse_shift(a, b):
    """Shift of image b relative to a (pixels, (dy, dx)) by phase correlation with a Hann window; returns
    (dy, dx, peak-to-noise ratio of the correlation surface)."""
    n0, n1 = a.shape
    w = np.outer(np.hanning(n0), np.hanning(n1))
    A = np.fft.fft2((a - a.mean()) * w)
    B = np.fft.fft2((b - b.mean()) * w)
    F = np.conj(A) * B
    F = F / (np.abs(F) + 1e-12)
    c = np.fft.fftshift(np.fft.ifft2(F).real)
    i, j = np.unravel_index(int(np.argmax(c)), c.shape)

    def sub(cm, c0, cp):
        den = cm - 2 * c0 + cp
        return 0.5 * (cm - cp) / den if den < 0 else 0.0
    di = sub(c[(i - 1) % n0, j], c[i, j], c[(i + 1) % n0, j])
    dj = sub(c[i, (j - 1) % n1], c[i, j], c[i, (j + 1) % n1])
    pnr = (c[i, j] - np.median(c)) / max(float(c.std()), 1e-12)
    return float(i - n0 // 2 + di), float(j - n1 // 2 + dj), float(pnr)


def analyse_height(v, k):
    """Height error (m) from a shift-per-unit-sin vector v (px) and the calibration k (px per m per unit sin)."""
    return float(v @ k / max(float(k @ k), 1e-30))


# ----------------------------------------------------------------------------------------------- procedures
def tilt_move(m, p, target):
    """Move alpha to target. Lost motion after a reversal leaves the stage short of the command; the read-back
    (= true tilt, verified against the view shift) is checked and the command repeated until it lands.
    Returns the read-back tilt."""
    st = m.specimen.stage
    tol = p["tilt_tol_mrad"] * 1e-3
    a = float(st.position.a)
    for _ in range(5):
        st.absolute_move(StagePosition(a=float(target)))
        a = float(st.position.a)
        if abs(target - a) <= tol:
            break
    return a


def setup_light(m, p, log):
    """Check the start lighting; if the field is not lit uniformly, run the sibling's C2 search. Returns the
    exposure (s) for the target count level."""
    probe_exp = 0.1
    im, _ = acquire(m, p, probe_exp)
    mu, un = analyse_lighting(im)
    log["light0"] = [round(mu, 1), round(un, 2), float(m.optics.intensity)]
    if mu < p["lit_min_counts"] or un < p["uniform_min"]:
        T = _sibling("tem_autofocus")
        ps = {k: v["default"] for k, v in T.SKILL["parameters"].items()}
        ps["frame_px"] = int(p["frame_px"])
        ps["lit_min_counts"] = p["lit_min_counts"]; ps["uniform_min"] = p["uniform_min"]
        _, rate = T.setup_illumination(m, ps, log)
    else:
        rate = mu / probe_exp
    exp = float(np.clip(p["target_counts"] / max(rate, 1e-6), p["exp_min_s"], p["exp_max_s"]))
    return exp


def measure_pair(m, p, exp, da, a_home, info):
    """Frame at the current tilt, tilt by da (towards a_home side kept small), frame. Returns
    (v = image shift per unit sin tilt (px), ok, pixel size)."""
    st = m.specimen.stage
    a1 = float(st.position.a)
    im1, px = acquire(m, p, exp)
    dirn = -1.0 if a1 > a_home else 1.0
    a2 = tilt_move(m, p, a1 + dirn * da)
    im2, _ = acquire(m, p, exp)
    dy, dx, pnr = analyse_shift(im1, im2)
    ds = np.sin(a2) - np.sin(a1)
    un = min(analyse_lighting(im1)[1], analyse_lighting(im2)[1])
    ok = pnr >= p["pnr_min"] and un >= p["uniform_min"] and abs(a2 - a1) >= 0.5 * da
    info.append({"a1_mrad": round(a1 * 1e3, 3), "a2_mrad": round(a2 * 1e3, 3), "s": [round(dy, 2), round(dx, 2)],
                 "pnr": round(pnr, 1), "unif": round(un, 2), "ok": bool(ok)})
    v = np.array([dy, dx]) / ds if abs(ds) > 1e-9 else np.zeros(2)
    return v, ok, px, (pnr >= p["pnr_min"]), un


def choose_defocus(p, d0, cands):
    """Objective defocus setting for measuring. A thin specimen near true focus has almost no contrast and the
    correlation fails; true defocus ~ setting + height error c. Pick the setting closest to the start setting d0
    (grid of offsets) that keeps |setting + c| >= df_min for every candidate c, within the defocus limit; else
    the one with the best margin. With no candidates keep d0."""
    if not cands:
        return float(d0)
    lim = p["defocus_limit_um"] * 1e-6
    grid = d0 + np.arange(-p["df_grid_max_um"], p["df_grid_max_um"] + 1e-9, p["df_grid_step_um"]) * 1e-6
    grid = [g for g in grid if abs(g) <= lim] or [float(d0)]
    score = [min(abs(g + c) for c in cands) for g in grid]
    good = [g for g, s in zip(grid, score) if s >= p["df_min_um"] * 1e-6]
    if good:
        return float(min(good, key=lambda g: (abs(g - d0), g > d0)))
    return float(grid[int(np.argmax(score))])


def robust_pair(m, p, exp, da, a_home, info, log, d0, cands):
    """measure_pair with recovery: unlit / non-uniform field -> redo the lighting; weak correlation -> first
    change the objective defocus (no contrast near true focus: the height error is then ~ -setting), then move
    sideways to fresh film (hole, vacuum). Returns (v, ok, px, exp)."""
    st = m.specimen.stage
    f = m.optics.focusing.tem
    cands = list(cands)
    f.defocus = choose_defocus(p, d0, cands)
    moves = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    nmove = 0
    df_tried = False
    for attempt in range(6):
        v, ok, px, corr_ok, un = measure_pair(m, p, exp, da, a_home, info)
        if ok:
            return v, True, px, exp
        if un < p["uniform_min"]:
            exp = setup_light(m, p, log)
        elif not df_tried:
            df_tried = True
            cands.append(-float(f.defocus))
            f.defocus = choose_defocus(p, d0, cands)
            info.append({"defocus_um": round(float(f.defocus) * 1e6, 2)})
        elif nmove < len(moves):
            dx, dy = moves[nmove]; nmove += 1
            pos = st.position
            st.absolute_move(StagePosition(x=float(pos.x) + dx * p["relocate_um"] * 1e-6,
                                           y=float(pos.y) + dy * p["relocate_um"] * 1e-6))
            info.append({"relocate": [dx, dy]})
    return v, False, px, exp


def move_z(m, dz):
    st = m.specimen.stage
    st.absolute_move(StagePosition(z=float(st.position.z) + float(dz)))


def clip_da(p, err_m):
    """Tilt step that moves the view by ~shift_target for a height error err_m."""
    da = p["shift_target_nm"] * 1e-9 / max(abs(err_m), 1e-9)
    return float(np.clip(da, p["da_min_mrad"] * 1e-3, p["da_max_mrad"] * 1e-3))


# ----------------------------------------------------------------------------------------------- run
def run(microscope, **params):
    p = {k: v["default"] for k, v in SKILL["parameters"].items()}
    p.update(params)
    m = microscope
    st = m.specimen.stage
    log = {"pairs": []}
    info = log["pairs"]
    a_home = float(st.position.a)
    log["z0_um"] = float(st.position.z) * 1e6
    exp = setup_light(m, p, log)
    log["exposure_s"] = round(exp, 3)
    f = m.optics.focusing.tem
    d0 = float(f.defocus)
    try:
        # coarse: pair at the start height, sized for the largest plausible error
        v0, ok0, px, exp = robust_pair(m, p, exp, clip_da(p, p["err_max_um"] * 1e-6), a_home, info, log, d0, [])
        e_mag = float(np.linalg.norm(v0)) * px              # |k| ~ 1/px: magnitude only, sign unknown yet
        dz = -max(e_mag, p["cal_min_um"] * 1e-6)
        move_z(m, dz)
        v1, ok1, px, exp = robust_pair(m, p, exp, clip_da(p, e_mag + abs(dz)), a_home, info, log, d0,
                                       [e_mag + dz, -e_mag + dz])
        k = (v1 - v0) / dz                                   # px per metre of height per unit sin tilt
        kpx = float(np.linalg.norm(k)) * px
        log["cal"] = {"dz_um": round(dz * 1e6, 2), "k_px": round(kpx, 3), "ok": [bool(ok0), bool(ok1)]}
        if not (p["k_check_lo"] <= kpx <= p["k_check_hi"]):
            # calibration implausible: keep the measured direction and sign, use the scale from the pixel size
            k = k / max(np.linalg.norm(k), 1e-30) / px
            log["cal"]["rescaled"] = True
        e = analyse_height(v1, k)
        log["e_um"] = [round(e * 1e6, 3)]
        move_z(m, -e)
        resid = p["resid_frac"] * abs(e) + p["resid_add_um"] * 1e-6
        for _ in range(int(p["fine_iter"])):
            v, ok, px, exp = robust_pair(m, p, exp, clip_da(p, resid), a_home, info, log, d0,
                                         [-resid, 0.0, resid])
            if not ok:
                break
            e = analyse_height(v, k)
            log["e_um"].append(round(e * 1e6, 3))
            move_z(m, -e)
            if abs(e) < p["done_um"] * 1e-6:
                break
            resid = p["resid_frac"] * abs(e) + 0.3 * p["resid_add_um"] * 1e-6
    finally:
        f.defocus = d0
        log["a_final_mrad"] = round(tilt_move(m, p, a_home) * 1e3, 3)
    log["z_um"] = float(st.position.z) * 1e6
    return log
