**Diagnosis:** v02 does null the centre movement (residual < 0.05 µm), yet the metric ends at 0.288–0.294 every time, so the null is not the aperture centre. Combining the first experiment with the v02 moves gives a metric of about |error| / 20 µm. The true centre sits at the same offset from the null, roughly (+4.8, +3.3) µm in aperture reading, for seeds 1–3. So something other than the aperture also moves the beam with C2 intensity. Beam shift and stigmator do not change that slope.

Before building in a correction, this experiment:
- pins the offset down to well under the 0.2 µm tolerance;
- checks whether it depends on magnification, defocus or intensity range;
- looks for an independent sign of centring in the beam current or the illumination gradient;
- tests lower magnification as a safer way to find a lost beam, since seed 5 failed and its log is not shown.

```experiment
SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Locate the true aperture centre relative to the wobble null; test what the offset depends on",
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


def fit_beam(im, px):
    n = im.shape[0]
    h = n / 2.0
    s = ndi.gaussian_filter(im, 1.5)
    hi = np.percentile(s, 99.5)
    if hi < 50 or np.percentile(s, 1) > 0.4 * hi:
        return None
    lit = s > 0.5 * hi
    plateau = float(np.median(s[lit]))
    pts = []
    for c in skm.find_contours(s, 0.5 * plateau):
        if len(c) >= 40:
            pts.append(c[np.all((c > 8) & (c < n - 9), axis=1)])
    p = np.concatenate(pts) if pts else np.zeros((0, 2))
    if len(p) < 40:
        return None
    if len(p) > 700:
        p = p[np.linspace(0, len(p) - 1, 700).astype(int)]
    y = (p[:, 0] - h + 0.5) / h
    x = (p[:, 1] - h + 0.5) / h
    try:
        A = np.c_[x * x, x * y, y * y, x, y]
        q = np.linalg.lstsq(A, np.ones(len(x)), rcond=None)[0]
        M = np.array([[q[0], q[1] / 2], [q[1] / 2, q[2]]])
        c = np.linalg.solve(-2 * M, q[3:5])
        M = M / (1 + c @ M @ c)
        if np.linalg.eigvalsh(M).min() <= 0:
            return None
        q = np.array([c[0], c[1], M[0, 0], M[0, 1], M[1, 1]])
        q = least_squares(sampson, q, args=(x, y), loss="soft_l1", f_scale=0.004,
                          x_scale="jac", max_nfev=60).x
        M = np.array([[q[2], q[3]], [q[3], q[4]]])
        w, v = np.linalg.eigh(M)
        if w.min() <= 0:
            return None
    except Exception:
        return None
    u = h * px * 1e6
    yy, xx = np.mgrid[0:n, 0:n]
    X = (xx - h + 0.5) / h - q[0]
    Y = (yy - h + 0.5) / h - q[1]
    rho2 = M[0, 0] * X * X + 2 * M[0, 1] * X * Y + M[1, 1] * Y * Y
    ins = rho2 < 0.8
    grad = None
    if ins.sum() > 200:
        r = np.sqrt(1.0 / np.sqrt(w[0] * w[1]))
        B = np.c_[np.ones(ins.sum()), X[ins] / r, Y[ins] / r, rho2[ins]]
        k = np.linalg.lstsq(B, im[ins], rcond=None)[0]
        grad = [round(float(t / k[0]), 5) for t in k[1:]]
    return {"c": np.array([q[0], q[1]]) * u, "a": float(u / np.sqrt(w[0])),
            "b": float(u / np.sqrt(w[1])), "th": float(np.arctan2(v[1, 0], v[0, 0])),
            "grad": grad, "flux": float(im.sum())}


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
    df0 = float(o.focusing.tem.defocus)
    mags = list(o.magnification.available_values)
    nom = [float(v.nominal) for v in mags]
    i20 = int(np.argmin([abs(v - 20000.0) for v in nom]))
    cnt = [0]

    def set_shift(v):
        o.deflectors.beam_shift = Point(float(v[0]) * 1e-6, float(v[1]) * 1e-6)

    def set_stig(v):
        o.stigmators.condenser_stigmator = Point(float(v[0]), float(v[1]))

    def set_ap(v):
        o.aperture_mechanisms.C2.position = Point(float(v[0]) * 1e-6, float(v[1]) * 1e-6)

    def look(I):
        o.intensity = float(np.clip(I, 0.0, 1.0))
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.2)
        cnt[0] += 1
        px = float(r.metadata.binary_result.pixel_size.x)
        return fit_beam(np.asarray(r.data, float), px), px

    def short(f, full=False):
        if f is None:
            return None
        s = [round(float(t), 4) for t in (f["c"][0], f["c"][1], f["a"], f["b"])]
        return s + [f["grad"], round(f["flux"])] if full else s

    out = {"I0": I0, "ap0": ap0.tolist(), "df0": df0, "nominal": nom, "i20": i20,
           "cols": "cx,cy,a,b um (x right,y down) [,grad x,y,radial, flux]"}
    jap = np.array([0.35, -0.35])
    gain = 26.3
    sh, st, ap = sh0.copy(), st0.copy(), ap0.copy()
    try:
        # align to the wobble null
        f, px = look(I0 - 0.04)
        if f is None:
            out["fail"] = "first fit"
            return out
        sh = sh - f["c"] * np.array([1.0, -1.0])
        set_shift(sh)
        Ia, Ib = I0 - 0.04, I0 + 0.059
        If = I0 + 0.01
        hist = []
        for k in range(3):
            A = look(Ia)[0]
            B = look(Ib)[0]
            if A is None or B is None:
                out["fail"] = "pair %d" % k
                out["hist"] = hist
                return out
            g = (B["c"] - A["c"]) / (Ib - Ia)
            DA, DB = 0.5 * (A["a"] + A["b"]), 0.5 * (B["a"] + B["b"])
            gain = (DA + DB) / (Ib - Ia)
            If = Ia + DA / gain
            c0 = A["c"] + g * (If - Ia)
            e = 0.25 * ((A["a"] - A["b"]) * np.array([np.cos(2 * A["th"]), np.sin(2 * A["th"])])
                        - (B["a"] - B["b"]) * np.array([np.cos(2 * B["th"]), np.sin(2 * B["th"])]))
            hist.append([cnt[0]] + [round(float(t), 4) for t in (*ap, *g, *c0, *e, If, gain)])
            ap = ap - g / jap
            set_ap(ap)
            if k < 2:
                sh = sh - c0 * np.array([1.0, -1.0])
                set_shift(sh)
                st = st - e / np.array([-0.9, 0.9])
                set_stig(st)
            Ia, Ib = If - 1.1 / gain, If + 1.1 / gain
        out["hist"] = hist
        N = ap.copy()
        out["null_ap"] = N.round(4).tolist()
        out["If"] = If

        def pair(ia, ib):
            A = look(ia)[0]
            B = look(ib)[0]
            r = {"img": cnt[0], "A": short(A), "B": short(B)}
            if A is not None and B is not None:
                r["slope"] = ((B["c"] - A["c"]) / (ib - ia)).round(4).tolist()
            return r

        # true centre by trilateration from the reported true values
        tri = {}
        for d in ((4.8, 3.3), (9.6, 0.0), (0.0, 6.6)):
            set_ap(N + np.array(d))
            tri[str(d)] = pair(Ia, Ib)
        out["tri"] = tri

        # beam current and illumination gradient against aperture position
        prof = {}
        for d in ((0, 0), (10, 0), (-10, 0), (0, 10), (0, -10)):
            set_ap(N + np.array(d, float))
            prof[str(d)] = [cnt[0] + 1, short(look(If + 0.6 / gain)[0], True)]
        out["prof"] = prof
        set_ap(N)

        # does the null depend on defocus?
        foc = {}
        for d in (-5e-6, 5e-6):
            o.focusing.tem.defocus = df0 + d
            foc["%+.0fum" % (d * 1e6)] = pair(Ia, Ib)
        o.focusing.tem.defocus = df0
        out["defocus"] = foc

        # does it depend on magnification or on the intensity range?
        mg = {}
        low = [i for i in range(len(nom)) if nom[i] < 0.75 * nom[i20]]
        low = sorted(low, key=lambda i: -nom[i])
        pick = []
        for target in (10000.0, 5000.0):
            if low:
                i = min(low, key=lambda j: abs(nom[j] - target))
                if i not in pick:
                    pick.append(i)
        for i in pick:
            o.magnification.value = mags[i]
            row = {"near": pair(Ia, Ib), "wide": pair(If - 0.1, If + 0.1)}
            row["px"] = look(If + 0.05)[1]
            mg[str(nom[i])] = row
        out["mag"] = mg
    except Exception as ex:
        out["error"] = repr(ex)[:200]
    finally:
        try:
            o.magnification.value = mags[i20]
            o.focusing.tem.defocus = df0
        except Exception:
            pass
        set_ap(ap0)
        set_stig(st0)
        set_shift(sh0)
        o.intensity = I0
    out["t"] = round(time.time() - t0, 1)
    return out
```