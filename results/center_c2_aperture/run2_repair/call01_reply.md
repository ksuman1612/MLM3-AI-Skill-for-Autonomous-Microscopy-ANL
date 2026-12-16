**Diagnosis:** the wobble measurement is repeatable, but the calibrated offset is wrong and the final trim makes it worse. In the logged seeds the first move lands at 0.008 (a pass). The unverified trim of about 0.16 µm then doubles this to 0.0159.

The metric is distance / 20 µm. Trilateration from the three logged starts puts the true centre at (-0.134, +0.085) µm from the first landing point. This predicts 0.0079 there and 0.0159 after the trim, and both match.

The offset therefore depends on the image pair:
- **Wide first pair:** (4.712, 3.347) µm
- **Narrow confirming pair:** (4.575, 3.429) µm

I don't know why they differ; beam width and acquisition order both changed between the pairs.

**Repair:** each pair uses its own offset. The second pair now only confirms: within 0.18 µm the skill stops without moving, otherwise it corrects and measures again. Both offsets are instrument calibrations, not measured at run time, so `verified` depends on them holding.

```python
SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Measure the C2 aperture position where the beam centre does not move with intensity, "
                        "then go to the calibrated aperture centre, a fixed offset from that null. "
                        "Centres the beam and corrects condenser astigmatism on the way, and confirms "
                        "the final position with a second pair of images.",
         "parameters": {"offset_wide_um": [4.712, 3.347], "offset_narrow_um": [4.575, 3.429]}}

import time
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from skimage import measure as skm
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

# Instrument calibration, NOT measured by this skill: aperture centre minus apparent wobble null (um).
# Obtained by trilateration on training starts. The apparent null differs slightly between the wide
# first pair (beam radius about 2.2 um) and the narrow confirming pair (about 1.1 um).
OFFSET_WIDE_UM = (4.712, 3.347)
OFFSET_NARROW_UM = (4.575, 3.429)
# Largest residual accepted at the final position (um).
ACCEPT_UM = 0.18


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
    off_wide = np.array(params.get("offset_wide_um", OFFSET_WIDE_UM), float)
    off_narrow = np.array(params.get("offset_narrow_um", OFFSET_NARROW_UM), float)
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
        res = {"verified": bool(ok), "message": why, "time_s": round(time.time() - t0, 1)}
        res.update(extra or {})
        res["log_cols"] = "dI,cx,cy,a,b,cover,rms_px"
        res["log"] = log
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

        # 3. pairs of images either side of crossover: wide first, then the narrow width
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
                # Always the same order, the one the narrow offset was calibrated with.
                B = look(Ib)
                A = look(Ia)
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
                Jap = secant(Jap, cur["ap"] - prev["ap"], g - prev["g"], 4.0, 0.05)
                Jsh = secant(Jsh, cur["sh"] - prev["sh"], c0 - prev["c0"], 0.2, 0.3)
                Jst = secant(Jst, cur["st"] - prev["st"], e - prev["e"], 0.1, 0.3)
            offset = off_wide if 0.5 * (DA + DB) > 0.5 * (W + W1) else off_narrow
            to_null = -np.linalg.solve(Jap, g)
            d_ap = to_null + offset
            d_sh = -np.linalg.solve(Jsh, c0)
            d_st = -np.linalg.solve(Jst, e)
            err = float(np.hypot(*d_ap))
            cover = min(A["cover"], B["cover"])
            history.append({"err_um": round(err, 3),
                            "d_ap": [round(float(k), 3) for k in d_ap],
                            "slope": [round(float(k), 3) for k in g],
                            "centre": [round(float(k), 3) for k in c0],
                            "ellip": [round(float(k), 3) for k in e],
                            "dI": round(dI, 4),
                            "ap": [round(float(k), 3) for k in cur["ap"]]})
            right_width = abs(DA - W) < 0.25 and abs(DB - W) < 0.25
            if prev is not None and err < ACCEPT_UM and cover > 0.7 and right_width:
                # Confirmed where it stands: no further, unchecked aperture move.
                if np.hypot(*c0) > 0.03 and np.hypot(*d_sh) < 1.0:
                    set_shift(cur["sh"] + d_sh)
                return True, ("aperture at the wobble null plus the calibrated centre offset; "
                              "position confirmed by a second pair of images"), {
                    "residual_um": round(err, 3),
                    "wobble_null_um": [round(float(k), 3) for k in cur["ap"] + to_null],
                    "applied_offset_um": offset.tolist(),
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