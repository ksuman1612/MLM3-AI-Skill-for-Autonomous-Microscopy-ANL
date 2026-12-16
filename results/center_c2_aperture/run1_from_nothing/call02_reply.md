The evidence shows the beam centre moves linearly with C2 intensity, and the slope of that movement is proportional to the aperture error. The skill therefore drives that slope to zero.

- **Measurement:** it fits the beam edge on both sides of crossover. This gives the slope (aperture), the centre at crossover (beam shift) and the ellipticity (stigmator).
- **Correction:** all three are corrected together, so the discs become round and fully visible, which gives the most precise slope. Responses start from the measured experiment values and are updated from each observed move, so a wrong sign or scale corrects itself.
- **Precision:** 0.01 in the metric is roughly 0.2 µm of aperture, or about 1 pixel of centre movement at 512. Full discs are needed for this.
- **Open risk:** repeat fits at one intensity differed by about 8 nm, possibly from clipped edges or lens hysteresis. I alternate the sweep order and log every fit to find out which.

If convergence is not confirmed, the start settings are restored.

```python
SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Null the beam-centre movement with C2 intensity by moving the C2 aperture; "
                        "centres the beam and corrects condenser astigmatism on the way.",
         "parameters": {}}

import time
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from skimage import measure as skm
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point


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
    s = ndi.gaussian_filter(im, 2.0)
    lo, hi = np.percentile(s, 1), np.percentile(s, 99)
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
        if len(c) < 60:
            continue
        ok = np.all((c > 9) & (c < n - 10), axis=1)
        pts.append(c[ok])
    p = np.concatenate(pts) if pts else np.zeros((0, 2))
    if len(p) < 80:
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
            if keep.sum() < 80 or keep.all():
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


def secant(J, dx, dy, min_step):
    """Rank-one update of a response matrix from an observed move."""
    n2 = float(dx @ dx)
    if n2 < min_step ** 2:
        return J
    K = J + np.outer(dy - J @ dx, dx) / n2
    if abs(np.linalg.det(K)) < 0.05 * abs(np.linalg.det(J)):
        return J
    return K


def run(microscope, **params):
    m = microscope
    o = m.optics
    t0 = time.time()
    I0 = float(o.intensity)
    p = o.deflectors.beam_shift
    sh0 = np.array([p.x, p.y]) * 1e6
    p = o.stigmators.condenser_stigmator
    st0 = np.array([p.x, p.y], float)
    p = o.aperture_mechanisms.C2.position
    ap0 = np.array([p.x, p.y]) * 1e6
    cur = {"sh": sh0.copy(), "st": st0.copy(), "ap": ap0.copy()}
    log = []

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
            log.append([round(I - I0, 4)] + [round(float(k), 4) for k in
                       (f["c"][0], f["c"][1], f["a"], f["b"], np.degrees(f["th"]) % 180,
                        f["cover"], f["rms"])])
        else:
            log.append([round(I - I0, 4), f.get("why", "")])
        return f

    def finish(ok, why, extra=None):
        if not ok:
            set_ap(ap0)
            set_stig(st0)
            set_shift(sh0)
        o.intensity = I0
        res = {"verified": bool(ok), "message": why, "time_s": round(time.time() - t0, 1),
               "log_cols": "dI,cx,cy,a,b,theta,cover,rms_px", "log": log}
        res.update(extra or {})
        return res

    # Starting estimates of the responses (um, image x right / y down); corrected by observed moves.
    Jsh = np.diag([1.0, -1.0])     # beam centre per um of beam shift
    Jap = np.diag([0.35, -0.35])   # (centre per unit intensity) per um of aperture
    Jst = np.diag([-0.9, 0.9])     # ellipticity vector (um) per unit of stigmator
    gain = 26.3                    # beam radius (um) per unit intensity

    # 1. find a beam edge
    A = None
    for d in (-0.04, -0.06, 0.05, -0.08, 0.08, -0.02, 0.02, -0.12, 0.12):
        f = look(I0 + d)
        if not f["ok"] and f["centroid"] is not None:
            old = cur["sh"].copy()
            set_shift(old - np.linalg.solve(Jsh, 1.3 * f["centroid"]))
            f = look(I0 + d)
            if not f["ok"]:
                set_shift(old)
        if f["ok"]:
            A = f
            break
    if A is None:
        return finish(False, "no beam edge found")

    # 2. bring the beam roughly to the centre, and check the shift response
    if np.hypot(*A["c"]) > 0.5:
        old, c_old = cur["sh"].copy(), A["c"].copy()
        set_shift(old - np.linalg.solve(Jsh, c_old))
        f = look(A["I"])
        if f["ok"]:
            Jsh = secant(Jsh, cur["sh"] - old, f["c"] - c_old, 0.1)
            A = f
        else:
            set_shift(old)
            cols = []
            for k in range(2):
                e = np.zeros(2)
                e[k] = 0.3
                set_shift(old + e)
                f = look(A["I"])
                if not f["ok"]:
                    return finish(False, "lost the beam while calibrating the beam shift")
                cols.append((f["c"] - c_old) / 0.3)
            Jsh = np.array(cols).T
            if abs(np.linalg.det(Jsh)) < 0.05:
                return finish(False, "beam does not respond to the beam shift")
            set_shift(old - np.linalg.solve(Jsh, c_old))
            A = look(A["I"])
            if not A["ok"]:
                return finish(False, "lost the beam after centring")

    # 3. iterate on pairs of images either side of crossover
    W = 1.2
    D1 = 0.5 * (A["a"] + A["b"])
    if A["I"] < I0 + 0.015:
        Ia, Ib = A["I"], A["I"] + (D1 + W) / gain
        B = look(Ib)
    else:
        Ia, Ib = A["I"] - (D1 + W) / gain, A["I"]
        B = A
        A = look(Ia)
    prev = None
    fails = 0
    history = []
    err = None
    for it in range(9):
        if time.time() - t0 > 140:
            break
        if it > 0:
            if it % 2:          # alternate the order so that lens hysteresis would show
                B = look(Ib)
                A = look(Ia)
            else:
                A = look(Ia)
                B = look(Ib)
        if not (A["ok"] and B["ok"]):
            fails += 1
            if fails > 3:
                return finish(False, "beam edge lost", {"history": history})
            good = A if A["ok"] else (B if B["ok"] else None)
            if good is not None:
                set_shift(cur["sh"] - np.linalg.solve(Jsh, 0.5 * good["c"]))
            mid, half = 0.5 * (Ia + Ib), 0.4 * (Ib - Ia)
            Ia, Ib = mid - half, mid + half
            prev = None
            continue
        dI = B["I"] - A["I"]
        if dI < 0.01:
            return finish(False, "intensity range too small", {"history": history})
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
            Jap = secant(Jap, cur["ap"] - prev["ap"], g - prev["g"], 2.0)
            Jsh = secant(Jsh, cur["sh"] - prev["sh"], c0 - prev["c0"], 0.2)
            Jst = secant(Jst, cur["st"] - prev["st"], e - prev["e"], 0.1)
        d_ap = -np.linalg.solve(Jap, g)
        d_sh = -np.linalg.solve(Jsh, c0)
        d_st = -np.linalg.solve(Jst, e)
        err = float(np.hypot(*d_ap))
        cover = min(A["cover"], B["cover"])
        history.append({"ap_err_um": round(err, 3), "d_ap": [round(float(k), 3) for k in d_ap],
                        "slope": [round(float(k), 3) for k in g],
                        "centre": [round(float(k), 3) for k in c0],
                        "ellip": [round(float(k), 3) for k in e],
                        "dI": round(dI, 4), "cover": round(cover, 2),
                        "ap": [round(float(k), 3) for k in cur["ap"]]})
        if prev is not None and err < 0.1 and cover > 0.7 and dI > 0.05:
            return finish(True, "beam centre is independent of intensity",
                          {"ap_err_um": err, "history": history,
                           "Jap": Jap.round(4).tolist(), "gain": gain})
        prev = {"ap": cur["ap"].copy(), "sh": cur["sh"].copy(), "st": cur["st"].copy(),
                "g": g, "c0": c0, "e": e}
        lim = 60.0
        set_ap(cur["ap"] + d_ap * min(1.0, lim / max(err, 1e-9)))
        if np.hypot(*c0) > 0.03:
            set_shift(cur["sh"] + d_sh * min(1.0, 3.0 / max(np.hypot(*d_sh), 1e-9)))
        if np.hypot(*e) > 0.03:
            set_stig(cur["st"] + d_st * min(1.0, 1.2 / max(np.hypot(*d_st), 1e-9)))
        Ia = float(np.clip(If - W / gain, 0.0, 1.0))
        Ib = float(np.clip(If + W / gain, 0.0, 1.0))

    return finish(False, "did not converge", {"ap_err_um": err, "history": history})
```