The misalignment should show as beam-centre travel when C2 intensity changes, with the travel proportional to the aperture offset. I don't yet know the scale, sign or usable intensity range, or how strongly the stigmator and beam shift couple in. This experiment sweeps intensity, then steps the aperture, stigmator and beam shift one axis at a time at three intensities. An ellipse is fitted to the beam edge in each image.

```experiment
SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Measure beam response to intensity, C2 aperture, stigmator, shift", "parameters": {}}

import time
import numpy as np
from scipy import ndimage as ndi
from skimage import measure as skm
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point


def grab(m):
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.2)
    return np.asarray(r.data, float), float(r.metadata.binary_result.pixel_size.x)


def fit(im, px):
    n = im.shape[0]
    s = ndi.gaussian_filter(im, 3)[::2, ::2]
    lo, hi = np.percentile(s, 1), np.percentile(s, 99)
    lev = 0.5 * hi
    out = [round(float(lo), 1), round(float(hi), 1), round(float((s > lev).mean()), 3)]
    pts = []
    k = s.shape[0]
    for c in skm.find_contours(s, lev):
        if len(c) < 30:
            continue
        ok = (c[:, 0] > 4) & (c[:, 0] < k - 5) & (c[:, 1] > 4) & (c[:, 1] < k - 5)
        pts.append(c[ok])
    if not pts:
        return out
    p = np.concatenate(pts)
    if len(p) < 20:
        return out
    y = (p[:, 0] * 2 - n / 2) / (n / 2)
    x = (p[:, 1] * 2 - n / 2) / (n / 2)
    A = np.c_[x * x, x * y, y * y, x, y]
    q = np.linalg.lstsq(A, np.ones(len(x)), rcond=None)[0]
    M = np.array([[q[0], q[1] / 2], [q[1] / 2, q[2]]])
    try:
        c = np.linalg.solve(-2 * M, q[3:5])
        w, v = np.linalg.eigh(M / (1 + c @ M @ c))
        if w.min() <= 0:
            return out + ["nonellipse"]
        u = n / 2 * px * 1e6
        ax = u / np.sqrt(w)
        th = np.degrees(np.arctan2(v[1, 0], v[0, 0])) % 180
        return out + [round(float(t), 3) for t in (c[0] * u, c[1] * u, ax[0], ax[1])] + [round(float(th)), len(p)]
    except Exception as e:
        return out + [str(e)[:30]]


def coarse(im):
    b = im[:504, :504].reshape(12, 42, 12, 42).mean((1, 3))
    b = np.round(99 * b / max(b.max(), 1e-9)).astype(int)
    return [" ".join(str(v) for v in r) for r in b]


def run(microscope, **params):
    m = microscope
    o = m.optics
    t0 = time.time()
    I0 = float(o.intensity)
    b = o.deflectors.beam_shift
    b0 = (b.x, b.y)
    s = o.stigmators.condenser_stigmator
    s0 = (s.x, s.y)
    a = o.aperture_mechanisms.C2.position
    a0 = (a.x, a.y)
    out = {"I0": I0, "shift0": b0, "stig0": s0, "ap0": a0,
           "cols": "lo,hi,fill,cx_um,cy_um,semi_major,semi_minor,theta_major_deg,npts (x right, y down, from image centre)"}
    im, px = grab(m)
    out["px"] = px
    out["mean"] = float(im.mean())
    out["start_map"] = coarse(im)
    sweep = {}
    for d in (-0.2, -0.12, -0.08, -0.04, -0.02, 0.0, 0.02, 0.04, 0.08, 0.12, 0.2):
        v = I0 + d
        if not 0.0 <= v <= 1.0:
            continue
        o.intensity = v
        im, px = grab(m)
        sweep["%+.2f" % d] = fit(im, px)
        if d in (-0.08, 0.08):
            out["map%+.2f" % d] = coarse(im)
    out["sweep"] = sweep

    def setall(da=(0, 0), ds=(0, 0), db=(0, 0)):
        o.aperture_mechanisms.C2.position = Point(a0[0] + da[0], a0[1] + da[1])
        o.stigmators.condenser_stigmator = Point(s0[0] + ds[0], s0[1] + ds[1])
        o.deflectors.beam_shift = Point(b0[0] + db[0], b0[1] + db[1])

    states = {"apx+10um": dict(da=(10e-6, 0)), "apy+10um": dict(da=(0, 10e-6)),
              "apx-10um": dict(da=(-10e-6, 0)),
              "stx+0.2": dict(ds=(0.2, 0)), "sty+0.2": dict(ds=(0, 0.2)),
              "bsx+0.3um": dict(db=(0.3e-6, 0)), "bsy+0.3um": dict(db=(0, 0.3e-6))}
    resp = {}
    for name, kw in states.items():
        setall(**kw)
        rr = {}
        for d in (-0.04, 0.0, 0.04):
            o.intensity = min(1.0, max(0.0, I0 + d))
            im, px = grab(m)
            rr["%+.2f" % d] = fit(im, px)
        resp[name] = rr
    out["resp"] = resp
    setall()
    o.intensity = I0
    out["t"] = round(time.time() - t0, 1)
    return out
```