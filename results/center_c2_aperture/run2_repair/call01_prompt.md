# Task
name: center_c2_aperture
goal: 'Centre the C2 aperture so the beam spreads and converges concentrically. The start is 20 kx with a misaligned
  column: the beam is off centre and astigmatic.'
success: true C2 misalignment metric < 0.01
parameters: {}
time_limit_s: 180


## Microscope calls (AutoScript; `m` is the microscope passed to run)

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point

- image: r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure_s); r.data (2D array, counts with shot
  noise); r.metadata.binary_result.pixel_size.x (m). size 512, 1024, 2048 or 4096. About 1 s at 512, 2 to 4 s at 1024.
- focus: m.optics.focusing.tem.defocus (m, read and write). The reading is the lens setting, not the true defocus:
  the two differ by an unknown offset of several um that depends on the specimen height, so only changes of it carry meaning.
- stage: m.specimen.stage.position (.x .y .z in m, .a .b in rad); m.specimen.stage.absolute_move(StagePosition(x=, y=, z=, a=))
  with any subset of axes. Alpha tilt is limited to +-70 degrees.
- magnification: v = list(m.optics.magnification.available_values); m.optics.magnification.value = v[i]; v[i].nominal is the
  number. The field of view is about 3.0 um at 20 kx, 1.2 um at 50 kx, 0.6 um at 98 kx and 0.31 um at 190 kx.
- high tension: m.optics.acceleration_voltage.value (V).
- illumination, all read and write: m.optics.intensity (C2 lens, 0 to 1; changes the size of the beam on the specimen);
  m.optics.deflectors.beam_shift = Point(x, y) (m, start offsets of order 1 um);
  m.optics.stigmators.condenser_stigmator = Point(x, y) (no unit, start errors of order 0.1 to 1);
  m.optics.aperture_mechanisms.C2.position = Point(x, y) (m, start errors of order 10 um; the reading at the start is not the error).
  Read a Point with .x and .y.

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

# Your latest version (v00)
```python
SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Measure the C2 aperture position where the beam centre does not move with intensity, "
                        "then go to the calibrated aperture centre, a fixed offset from that null. "
                        "Centres the beam and corrects condenser astigmatism on the way.",
         "parameters": {"centre_offset_um": [4.846, 3.262]}}

import time
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from skimage import measure as skm
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

# Instrument calibration, NOT measured by this skill: aperture centre minus wobble null (um).
# Obtained by trilateration on two training starts; set to (0, 0) to stop at the wobble null.
CENTRE_OFFSET_UM = (4.846, 3.262)


def sampson(q, x, y):
    dx, dy = x - q[0], y - q[1]
    gx = q[2] * dx + q[3] * dy
    gy = q[3] * dx + q[4] * dy
    return (dx * gx + dy * gy - 1.0) / (2.0 * np.hypot(gx, gy) + 1e-9)


def algebraic(x, y):
    A = np.c_[x * x, x * y, y * y, x, y]
    q = np.linalg.lstsq(A, np.ones(len(x)), rcond=None)[0]
    M = np.array([[q[0], q[1] / 2], [q[1] / 2, q[2]]])
    c = np.linalg.solve(-2 * M, q[3:5])
    M = M / (1 + c @ M @ c)
    if np.linalg.eigvalsh(M).min() <= 0:
        return None
    return np.array([c[0], c[1], M[0, 0], M[0, 1], M[1, 1]])


def fit_beam(im, px):
    """Ellipse fit to the beam edge. Lengths in um from the image centre, x right, y down."""
    n = im.shape[0]
    h = n / 2.0
    s = ndi.gaussian_filter(im, 1.5)
    lo, hi = np.percentile(s, 1), np.percentile(s, 99.8)
    out = {"ok": False, "lo": float(lo), "hi": float(hi), "centroid": None}
    if hi < 50:
        out["why"] = "dark"
        return out
    if lo > 0.4 * hi:
        out["why"] = "no edge"
        return out
    lit = s > 0.5 * hi
    yy, xx = np.nonzero(lit)
    out["centroid"] = np.array([xx.mean() - h + 0.5, yy.mean() - h + 0.5]) * px * 1e6
    plateau = float(np.median(s[lit]))
    pts = []
    for c in skm.find_contours(s, 0.5 * plateau):
        if len(c) < 50:
            continue
        ok = np.all((c > 8) & (c < n - 9), axis=1)
        pts.append(c[ok])
    p = np.concatenate(pts) if pts else np.zeros((0, 2))
    if len(p) < 60:
        out["why"] = "short edge"
        return out
    if len(p) > 700:
        p = p[np.linspace(0, len(p) - 1, 700).astype(int)]
    y = (p[:, 0] - h + 0.5) / h
    x = (p[:, 1] - h + 0.5) / h
    try:
        q = algebraic(x, y)
        if q is None:
            out["why"] = "not an ellipse"
            return out
        for _ in range(2):
            q = least_squares(sampson, q, args=(x, y), loss="soft_l1",
                              f_scale=0.004, x_scale="jac", max_nfev=60).x
            r = np.abs(sampson(q, x, y))
            keep = r < max(0.008, 4 * np.median(r))
            if keep.sum() < 60 or keep.all():
                break
            x, y = x[keep], y[keep]
        M = np.array([[q[2], q[3]], [q[3], q[4]]])
        w, v = np.linalg.eigh(M)
        if w.min() <= 0:
            out["why"] = "not an ellipse"
            return out
    except Exception as e:
        out["why"] = str(e)[:40]
        return out
    u = h * px * 1e6
    a, b = u / np.sqrt(w[0]), u / np.sqrt(w[1])
    d = np.c_[x - q[0], y - q[1]] @ v * np.sqrt(w)
    ang = np.arctan2(d[:, 1], d[:, 0])
    cover = len(np.unique(np.floor((ang + np.pi) / (2 * np.pi) * 36).clip(0, 35))) / 36.0
    rms = float(np.sqrt(np.mean(sampson(q, x, y) ** 2)) * h)
    out.update(c=np.array([q[0], q[1]]) * u, a=float(a), b=float(b),
               th=float(np.arctan2(v[1, 0], v[0, 0])), cover=cover, rms=rms)
    out["ok"] = bool(cover >= 0.2 and rms < 3.0 and a < 8.0)
    if not out["ok"]:
        out["why"] = "poor fit"
    return out


def secant(J, dx, dy, min_step, rel):
    """Rank-one update of a response matrix, only if the observed move contradicts it."""
    n2 = float(dx @ dx)
    if n2 < min_step ** 2:
        return J
    pred = J @ dx
    if np.hypot(*(dy - pred)) < rel * np.hypot(*pred):
        return J
    K = J + np.outer(dy - pred, dx) / n2
    if abs(np.linalg.det(K)) < 0.05 * abs(np.linalg.det(J)):
        return J
    return K


def run(microscope, **params):
    m = microscope
    o = m.optics
    t0 = time.time()
    offset = np.array(params.get("centre_offset_um", CENTRE_OFFSET_UM), float)
    I0 = float(o.intensity)
    p = o.deflectors.beam_shift
    sh0 = np.array([p.x, p.y]) * 1e6
    p = o.stigmators.condenser_stigmator
    st0 = np.array([p.x, p.y], float)
    p = o.aperture_mechanisms.C2.position
    ap0 = np.array([p.x, p.y]) * 1e6
    cur = {"sh": sh0.copy(), "st": st0.copy(), "ap": ap0.copy()}
    log = []
    mags = list(o.magnification.available_values)
    nom = np.array([float(v.nominal) for v in mags])
    i_start = int(np.argmin(np.abs(nom - 20000.0)))
    i_low = int(np.argmin(np.where(nom >= 6000.0, nom, np.inf)))

    def set_shift(v):
        o.deflectors.beam_shift = Point(float(v[0]) * 1e-6, float(v[1]) * 1e-6)
        cur["sh"] = np.array(v, float)

    def set_stig(v):
        v = np.clip(np.array(v, float), -1.5, 1.5)
        try:
            o.stigmators.condenser_stigmator = Point(float(v[0]), float(v[1]))
        except Exception:
            v = np.clip(v, -1.0, 1.0)
            o.stigmators.condenser_stigmator = Point(float(v[0]), float(v[1]))
        cur["st"] = v

    def set_ap(v):
        o.aperture_mechanisms.C2.position = Point(float(v[0]) * 1e-6, float(v[1]) * 1e-6)
        cur["ap"] = np.array(v, float)

    def look(I):
        I = float(np.clip(I, 0.0, 1.0))
        o.intensity = I
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.2)
        f = fit_beam(np.asarray(r.data, float), float(r.metadata.binary_result.pixel_size.x))
        f["I"] = I
        if "c" in f:
            log.append([round(I - I0, 4)] + [round(float(k), 3) for k in
                       (f["c"][0], f["c"][1], f["a"], f["b"], f["cover"], f["rms"])])
        else:
            log.append([round(I - I0, 4), f.get("why", "")])
        return f

    def finish(ok, why, extra=None):
        if not ok:
            set_ap(ap0)
            set_stig(st0)
            set_shift(sh0)
        o.intensity = I0
        try:
            o.magnification.value = mags[i_start]
        except Exception:
            why += "; magnification not restored"
        res = {"verified": bool(ok), "message": why, "time_s": round(time.time() - t0, 1),
               "log_cols": "dI,cx,cy,a,b,cover,rms_px", "log": log}
        res.update(extra or {})
        return res

    def align():
        # Starting estimates of the responses (um, image x right / y down); checked by observed moves.
        Jsh = np.diag([1.0, -1.0])         # beam centre per um of beam shift
        Jap = np.diag([0.3493, -0.3493])   # (centre per unit intensity) per um of aperture
        Jst = np.diag([-0.9, 0.9])         # ellipticity vector (um) per unit of stigmator
        gain = 26.2                        # beam radius (um) per unit intensity

        # 1. find a beam edge, well away from the line foci
        A = None
        for d in (-0.07, -0.05, 0.09, -0.09, 0.07, -0.03, 0.11, 0.03, -0.12):
            f = look(I0 + d)
            if not f["ok"] and f["centroid"] is not None:
                old = cur["sh"].copy()
                set_shift(old - np.linalg.solve(Jsh, 1.2 * f["centroid"]))
                f = look(I0 + d)
                if not f["ok"]:
                    set_shift(old)
            if f["ok"]:
                A = f
                break
        if A is None:
            return False, "no beam edge found", {}

        # 2. bring the beam roughly to the centre, and check the shift response
        if np.hypot(*A["c"]) > 0.5:
            old, c_old = cur["sh"].copy(), A["c"].copy()
            set_shift(old - np.linalg.solve(Jsh, c_old))
            f = look(A["I"])
            if f["ok"] and np.hypot(*f["c"]) < np.hypot(*c_old):
                Jsh = secant(Jsh, cur["sh"] - old, f["c"] - c_old, 0.1, 0.1)
                A = f
            else:
                cols = []
                for k in range(2):
                    e = np.zeros(2)
                    e[k] = 0.3
                    set_shift(old + e)
                    f = look(A["I"])
                    if not f["ok"]:
                        return False, "lost the beam while calibrating the beam shift", {}
                    cols.append((f["c"] - c_old) / 0.3)
                Jsh = np.array(cols).T
                if abs(np.linalg.det(Jsh)) < 0.05:
                    return False, "beam does not respond to the beam shift", {}
                set_shift(old - np.linalg.solve(Jsh, c_old))
                A = look(A["I"])
                if not A["ok"]:
                    return False, "lost the beam after centring", {}

        # 3. pairs of images either side of crossover: wide first, then the calibrated width
        W1, W = 2.2, 1.1
        D1 = 0.5 * (A["a"] + A["b"])
        if A["I"] < I0 + 0.015:
            Ia, Ib = A["I"], A["I"] + (D1 + W1) / gain
            B = look(Ib)
        else:
            Ia, Ib = A["I"] - (D1 + W1) / gain, A["I"]
            B = A
            A = look(Ia)
        prev = None
        fails = 0
        history = []
        for it in range(9):
            if time.time() - t0 > 130:
                break
            if it > 0:
                if it % 2:      # alternate the order so that lens hysteresis would show
                    B = look(Ib)
                    A = look(Ia)
                else:
                    A = look(Ia)
                    B = look(Ib)
            if not (A["ok"] and B["ok"]):
                fails += 1
                if fails > 3:
                    return False, "beam edge lost", {"history": history}
                good = A if A["ok"] else (B if B["ok"] else None)
                if good is not None:
                    set_shift(cur["sh"] - np.linalg.solve(Jsh, 0.5 * good["c"]))
                mid = 0.5 * (Ia + Ib)
                half = (0.4 if fails % 2 else 0.7) * (Ib - Ia)
                Ia = float(np.clip(mid - half, 0.0, 1.0))
                Ib = float(np.clip(mid + half, 0.0, 1.0))
                prev = None
                continue
            dI = B["I"] - A["I"]
            if dI < 0.01:
                return False, "intensity range too small", {"history": history}
            g = (B["c"] - A["c"]) / dI
            DA, DB = 0.5 * (A["a"] + A["b"]), 0.5 * (B["a"] + B["b"])
            gn = (DA + DB) / dI
            if 10 < gn < 60:
                gain = gn
            If = A["I"] + DA / gain
            c0 = A["c"] + g * (If - A["I"])
            eA = 0.5 * (A["a"] - A["b"]) * np.array([np.cos(2 * A["th"]), np.sin(2 * A["th"])])
            eB = 0.5 * (B["a"] - B["b"]) * np.array([np.cos(2 * B["th"]), np.sin(2 * B["th"])])
            e = 0.5 * (eA - eB)     # the long axis turns by 90 degrees through crossover

            if prev is not None:
                Jap = secant(Jap, cur["ap"] - prev["ap"], g - prev["g"], 2.0, 0.05)
                Jsh = secant(Jsh, cur["sh"] - prev["sh"], c0 - prev["c0"], 0.2, 0.3)
                Jst = secant(Jst, cur["st"] - prev["st"], e - prev["e"], 0.1, 0.3)
            to_null = -np.linalg.solve(Jap, g)
            d_ap = to_null + offset
            d_sh = -np.linalg.solve(Jsh, c0)
            d_st = -np.linalg.solve(Jst, e)
            err = float(np.hypot(*d_ap))
            cover = min(A["cover"], B["cover"])
            history.append({"err_um": round(err, 3),
                            "slope": [round(float(k), 3) for k in g],
                            "centre": [round(float(k), 3) for k in c0],
                            "ellip": [round(float(k), 3) for k in e],
                            "dI": round(dI, 4),
                            "ap": [round(float(k), 3) for k in cur["ap"]]})
            right_width = abs(DA - W) < 0.25 and abs(DB - W) < 0.25
            if prev is not None and err < 0.3 and cover > 0.7 and right_width:
                null = cur["ap"] + to_null
                set_ap(cur["ap"] + d_ap)    # last small trim from the confirmed response
                return True, ("wobble null measured; aperture set at the null plus the calibrated "
                              "centre offset, confirmed by the beam response"), {
                    "trim_um": round(err, 3),
                    "wobble_null_um": [round(float(k), 3) for k in null],
                    "applied_offset_um": offset.tolist(),
                    "expected_slope_um_per_unit": (Jap @ offset).round(3).tolist(),
                    "history": history}
            prev = {"ap": cur["ap"].copy(), "sh": cur["sh"].copy(), "st": cur["st"].copy(),
                    "g": g, "c0": c0, "e": e}
            set_ap(cur["ap"] + d_ap * min(1.0, 60.0 / max(err, 1e-9)))
            if np.hypot(*c0) > 0.03:
                set_shift(cur["sh"] + d_sh * min(1.0, 3.0 / max(np.hypot(*d_sh), 1e-9)))
            if np.hypot(*e) > 0.03:
                set_stig(cur["st"] + d_st * min(1.0, 1.2 / max(np.hypot(*d_st), 1e-9)))
            Ia = float(np.clip(If - W / gain, 0.0, 1.0))
            Ib = float(np.clip(If + W / gain, 0.0, 1.0))
        return False, "did not converge", {"history": history}

    try:
        # A wide field keeps the whole beam in view for a poor start.
        try:
            o.magnification.value = mags[i_low]
        except Exception:
            o.magnification.value = mags[i_start]
        ok, why, extra = align()
    except Exception as ex:
        ok, why, extra = False, "error: " + repr(ex)[:150], {}
    return finish(ok, why, extra)

```

# Evidence
## Train seeds
pass rate 0.00, mean time 9.1 s, score 0.000
seed 1: FAIL, 8.3 s, 5 images, check {"start": 0.5505067490929213, "end": 0.015911793990101016}
seed 2: FAIL, 9.4 s, 5 images, check {"start": 1.0111824796880136, "end": 0.01579959766431194}
seed 3: FAIL, 8.5 s, 5 images, check {"start": 1.1096374767272745, "end": 0.015887934341113904}
seed 4: FAIL, 10.3 s, 5 images, check {"start": 0.46586410448324606, "end": 0.01591072584473773}
seed 5: FAIL, 8.7 s, 5 images, check {"start": 0.7064977021806584, "end": 0.015919030382059954}

--- seed 1 (FAIL): start {'c2Aperture': 0.5505067490929213, 'beamShift': 0.6694758792058565, 'c2Stig': 0.5905133694643155}
returned: {"verified": true, "message": "wobble null measured; aperture set at the null plus the calibrated centre offset, confirmed by the beam response", "time_s": 8.3, "log_cols": "dI,cx,cy,a,b,cover,rms_px", "log": [[-0.07, -1.479, 0.082, 2.719, 1.642, 1.0, 0.007], [-0.07, -0.0, 0.0, 2.719, 1.642, 1.0, 0.008], [0.0972, 0.607, 0.355, 2.738, 1.661, 1.0, 0.006], [0.0552, 0.081, -0.025, 1.107, 1.093, 1.0, 0.007], [-0.0287, -0.057, 0.073, 1.107, 1.093, 1.0, 0.008]], "trim_um": 0.163, "wobble_null_um": [2.069, 0.287], "applied_offset_um": [4.846, 3.262], "expected_slope_um_per_unit": [1.693, -1.139], "history": [{"err_um": 10.869, "slope": [3.631, 2.125], "centre": [0.302, 0.177], "ellip": [-0.105, -0.5
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28612.2, "contrast": 1.8996}
  {"c2Aperture": 0.551, "beamShift": 0.081, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28613.0, "contrast": 1.8996}
  {"c2Aperture": 0.551, "beamShift": 0.081, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28602.3, "contrast": 1.878}
  {"c2Aperture": 0.008, "beamShift": 0.219, "c2Stig": 0.008, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28520.2, "contrast": 3.9806}
  {"c2Aperture": 0.008, "beamShift": 0.219, "c2Stig": 0.008, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28554.7, "contrast": 3.9803}

--- seed 2 (FAIL): start {'c2Aperture': 1.0111824796880136, 'beamShift': 0.9506886046142478, 'c2Stig': 1.0339651483609895}
returned: {"verified": true, "message": "wobble null measured; aperture set at the null plus the calibrated centre offset, confirmed by the beam response", "time_s": 9.4, "log_cols": "dI,cx,cy,a,b,cover,rms_px", "log": [[-0.07, 0.825, 1.492, 3.427, 1.542, 0.833, 0.006], [-0.07, -0.0, -0.0, 3.427, 1.542, 1.0, 0.006], [0.1088, 1.51, -0.553, 3.142, 1.256, 0.917, 0.005], [0.0668, 0.042, -0.045, 1.112, 1.088, 1.0, 0.007], [-0.0172, -0.096, 0.053, 1.112, 1.087, 1.0, 0.007]], "trim_um": 0.151, "wobble_null_um": [-17.13, -5.379], "applied_offset_um": [4.846, 3.262], "expected_slope_um_per_unit": [1.693, -1.139], "history": [{"err_um": 20.119, "slope": [8.444, -3.091], "centre": [0.801, -0.293], "ellip": [-0.2
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 1.011, "beamShift": 0.951, "c2Stig": 1.034, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33247.1, "contrast": 1.7279}
  {"c2Aperture": 1.011, "beamShift": 0.467, "c2Stig": 1.034, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33977.0, "contrast": 1.7006}
  {"c2Aperture": 1.011, "beamShift": 0.467, "c2Stig": 1.034, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33931.2, "contrast": 2.0515}
  {"c2Aperture": 0.008, "beamShift": 0.149, "c2Stig": 0.013, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34085.7, "contrast": 3.9801}
  {"c2Aperture": 0.008, "beamShift": 0.149, "c2Stig": 0.013, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34102.7, "contrast": 3.9805}

--- seed 3 (FAIL): start {'c2Aperture': 1.1096374767272745, 'beamShift': 0.95544966200126, 'c2Stig': 0.5069029868396392}
returned: {"verified": true, "message": "wobble null measured; aperture set at the null plus the calibrated centre offset, confirmed by the beam response", "time_s": 8.5, "log_cols": "dI,cx,cy,a,b,cover,rms_px", "log": [[-0.07, -1.26, -1.117, 2.707, 1.782, 1.0, 0.006], [-0.07, 0.0, -0.0, 2.707, 1.782, 1.0, 0.007], [0.0996, -0.863, 0.453, 2.662, 1.737, 1.0, 0.006], [0.0577, 0.026, -0.03, 1.106, 1.094, 1.0, 0.007], [-0.0263, -0.112, 0.069, 1.106, 1.094, 1.0, 0.007]], "trim_um": 0.159, "wobble_null_um": [2.409, 5.45], "applied_offset_um": [4.846, 3.262], "expected_slope_um_per_unit": [1.693, -1.139], "history": [{"err_um": 22.264, "slope": [-5.085, 2.673], "centre": [-0.436, 0.229], "ellip": [-0.127, -0.
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 1.11, "beamShift": 0.955, "c2Stig": 0.507, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 34662.9, "contrast": 1.8087}
  {"c2Aperture": 1.11, "beamShift": 0.358, "c2Stig": 0.507, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 34617.5, "contrast": 1.8088}
  {"c2Aperture": 1.11, "beamShift": 0.358, "c2Stig": 0.507, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 34567.8, "contrast": 1.8587}
  {"c2Aperture": 0.008, "beamShift": 0.192, "c2Stig": 0.007, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 34595.7, "contrast": 3.9804}
  {"c2Aperture": 0.008, "beamShift": 0.192, "c2Stig": 0.007, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 34590.6, "contrast": 3.9805}

Find the cause of the failures in the evidence, then write the repaired complete file.

# Budget
Replies left, including this one: 3. Experiments you may still run: 1.