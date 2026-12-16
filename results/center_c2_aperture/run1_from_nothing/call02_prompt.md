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

# Your experiment e01
```python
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

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 30.7 s, score 0.000
seed 1: FAIL, 30.1 s, 33 images, check {"start": 0.5505067490929213, "end": 0.5505067490929213}
seed 2: FAIL, 31.3 s, 33 images, check {"start": 1.2578930890677604, "end": 1.2578930890677604}

--- seed 1 (FAIL): start {'c2Aperture': 0.5505067490929213, 'beamShift': 0.6694758792058565, 'c2Stig': 0.5905133694643155}
returned: {"I0": 0.457138, "shift0": [0.0, 0.0], "stig0": [0.0, 0.0], "ap0": [1.2326358238283266e-05, -5.710342306966546e-06], "cols": "lo,hi,fill,cx_um,cy_um,semi_major,semi_minor,theta_major_deg,npts (x right, y down, from image centre)", "px": 5.87206793e-09, "mean": 22696.944171905518, "start_map": ["0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 39 34 0 0 0 0 0 0 0 0", "0 52 97 14 0 0 0 0 0 0 0 0", "43 99 50 0 0 0 0 0 0 0 0 0", "97 72 2 0 0 0 0 0 0 0 0 0", "79 6 0 0 0 0 0 0 0 0 0 0", "5 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0"], "map-0.08": ["99 99 99 99 99 99 99 99 99 56 0 0", "99 99 99 99 99 99 99 99 99 68 0 0", "99 99 99 99 99 99 99 99 99 68 0 0", "99 99 99 99 99 99 99 99 99 58 0 0", "99 99 99 99 99 99 99 99 99 40 0 0", "99 99 99 99 99 99 99 99 98 13 0 0", "99 99 99 99 99 99 99 99 77 0 0 0", "99 99 99 99 99 99 99 99 34 0 0 0", "99 99 99 99 99 99 99 81 1 0 0 0", "99 99 99 99 99 99 98 24 0 0 0 0", "99 99 99 99 99 99 54 0 0 0 0 0", "99 99 99 99 99 72 2 0 0 0 0 0"], "map+0.08": ["0 0 0 0 0 0 0 0 0 0 0 0", "83 46 7 0 0 0 0 0 0 0 0 0", "99 99 92 43 1 0 0 0 0 0 0 0", "99 99 99 99 75 11 0 0 0 0 0 0", "99 99 99 99 99 89 18 0 0 0 0 0", "99 99 99 99 99 99 91 17 0 0 0 0", "99 99 99 99 99 99 99 86 7 0 0 0", "99 99 99 99 99 99 99 99 65 0 0 0", "99 99 99 99 99 99 99 99 99 24 0 0", "99 99 99 99 99 99 99 99 99 68 0 0", "99 99 99 99 99 99 99 99 99 95 3 0", "99 99 99 99 99 99 99 99 99 99 11 0"], "sweep": {"-0.20": [2622.5, 2686.9, 1.0], "-0.12": [3.3, 6943.4, 0.966, "nonellipse"], "-0.08": [2.4, 14522.2, 0.691, -1.515, 0.064, 2.986, 1.908, 129, 341], "-0.04": [2.3, 49584.5, 0.325, -1.367, 0.147, 1.933, 0.856, 129, 534], "-0.02": [2.2, 174471.6, 0.105, -1.295, 0.189, 1.408, 0.332, 129, 402], "+0.00": [2.2, 480452.8, 0.047, -1.223, 0.231, 0.883, 0.192, 129, 299], "+0.02": [2.2, 315570.9, 0.077, -1.152, 0.273, 0.715, 0.361, 39, 269], "+0.04": [2.2, 405674.3, 0.054, -1.079, 0.315, 1.234, 0.162, 39, 413], "+0.08": [2.4, 29620.8, 0.541, -0.937, 0.399, 2.288, 1.211, 39, 436], "+0.12": [2.9, 10975.0, 0.933, -5.58, 4.528, 8.597, 6.345, 147, 177], "+0.20": [3416.7, 3519.5, 1.0]}, "resp": {"apx+10um": {"-0.04": [2.3, 49531.4, 0.267, -1.588, 0.141, 1.931, 0.856, 129, 468], "+0.00": [2.2, 482669.4, 0.043, -1.298, 0.23, 0.882, 0.192, 129, 272], "+0.04": [2.2, 406894.5, 0.057, -1.015, 0.315, 1.235, 0.162, 39, 434]}, "apy+10um": {"-0.04": [2.3, 49694.1, 0.321, -1.375, 0.357, 1.933, 0.856, 129, 499], "+0.00": [2.2, 483639.7, 0.047, -1.223, 0.306, 0.883, 0.192, 129, 298], "+0.04": [2.2, 407532.2, 0.054, -1.079, 0.25, 1.234, 0.162, 39, 411]}, "apx-10um": {"-0.04": [2.3, 49874.3, 0.378, -1.16, 0.142, 1.933, 0.856, 129, 577], "+0.00": [2.2, 483828.2, 0.051, -1.148, 0.231, 0.883, 0.192, 129, 326], "+0.04": [2.2, 407766.2, 0.051, -1.143, 0.316, 1.234, 0.162, 39, 394]}, "stx+0.2": {"-0.04": [2.3, 51877.1, 0.308, -1.375, 0.142, 1.996, 0.794, 121, 432], "+0.00": [2.2, 340138.4, 0.069, -1.223, 0.231, 0.947, 0.254, 121, 322], "+0.04": [2.2, 629023.7, 0.033, -1.077, 0.316, 1.288, 0.1, 31, 401]}, "sty+0.2": {"-0.04": [2.3, 45266.2, 0.355, -1.375, 0.142, 1.756, 1.034, 127, 485], "+0.00": [2.2, 418447.2, 0.013, -1.199, 0.198, 1.003, 0.046, 127, 320], "+0.04": [2.2, 226565.3, 0.1, -1.08, 0.315, 1.061, 0.34, 37, 370]}, "bsx+0.3um": {"-0.04": [2.3, 49498.7, 0.399, -1.075, 0.142, 1.933, 0.856, 129, 593], "+0.00": [2.2, 480882.9, 0.059, -0.923, 0.231, 0.883, 0.192, 129, 405], "+0.04": [2.2, 405209.9, 0.065, -0.78, 0.314, 1.236, 0.162, 39, 505]}, "bsy+0.3um": {"-0.04": [2.3, 49427.1, 0.303, -1.375, -0.158, 1.933, 0.856, 129, 378], "+0.00": [2.3, 480876.0, 0.047, -1.223, -0.07, 0.883, 0.192, 129, 298], "+0.04": [2.2, 404907.4, 0.054, -1.079, 0.015, 1.234, 0.162, 39, 411]}}, "t": 30.1}
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 22696.9, "contrast": 4.4153}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 2655.0, "contrast": 0.0594}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 6643.1, "contrast": 0.1913}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 9961.9, "contrast": 0.6676}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 16045.6, "contrast": 1.433}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 18276.8, "contrast": 2.8814}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 22602.2, "contrast": 4.4044}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 24224.9, "contrast": 3.4266}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 21942.9, "contrast": 4.0754}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 15963.3, "contrast": 0.9184}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 10154.1, "contrast": 0.2695}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 3461.0, "contrast": 0.0587}
  {"c2Aperture": 0.915, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 13149.3, "contrast": 1.6495}
  {"c2Aperture": 0.915, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 20594.3, "contrast": 4.6338}
  {"c2Aperture": 0.915, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 23080.9, "contrast": 3.975}
  {"c2Aperture": 0.285, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 15895.9, "contrast": 1.4456}
  {"c2Aperture": 0.285, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 22751.1, "contrast": 4.4047}
  {"c2Aperture": 0.285, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 22045.7, "contrast": 4.0755}
  {"c2Aperture": 0.519, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 18763.1, "contrast": 1.2756}
  {"c2Aperture": 0.519, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 24710.0, "contrast": 4.2189}
  {"c2Aperture": 0.519, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 20941.3, "contrast": 4.1874}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.659, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 15907.7, "contrast": 1.4934}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.659, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 23432.0, "contrast": 3.6156}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.659, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 21006.9, "contrast": 5.1712}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.396, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 16008.1, "contrast": 1.3418}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.396, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 11946.4, "contrast": 12.2727}
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.396, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 22632.8, "contrast": 2.9626}
  {"c2Aperture": 0.551, "beamShift": 0.549, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 19642.9, "contrast": 1.2209}
  {"c2Aperture": 0.551, "beamShift": 0.549, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28340.4, "contrast": 3.8962}
  {"c2Aperture": 0.551, "beamShift": 0.549, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 26367.5, "contrast": 3.6931}

--- seed 2 (FAIL): start {'c2Aperture': 1.2578930890677604, 'beamShift': 0.7069878305192105, 'c2Stig': 0.5625863841036334}
returned: {"I0": 0.457138, "shift0": [0.0, 0.0], "stig0": [0.0, 0.0], "ap0": [1.2326358238283266e-05, -5.710342306966546e-06], "cols": "lo,hi,fill,cx_um,cy_um,semi_major,semi_minor,theta_major_deg,npts (x right, y down, from image centre)", "px": 5.87206793e-09, "mean": 17806.53876876831, "start_map": ["0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 3 9 0 0 0 0 0 0", "0 0 0 0 2 72 0 0 0 0 0 0", "0 0 0 0 0 74 34 0 0 0 0 0", "0 0 0 0 0 35 88 0 0 0 0 0", "0 0 0 0 0 3 99 30 0 0 0 0"], "map-0.08": ["99 99 99 98 76 25 0 0 0 0 0 0", "99 99 99 99 99 98 57 3 0 0 0 0", "99 99 99 99 99 99 99 73 5 0 0 0", "99 99 99 99 99 99 99 99 73 3 0 0", "99 99 99 99 99 99 99 99 99 59 0 0", "99 99 99 99 99 99 99 99 99 99 31 0", "99 99 99 99 99 99 99 99 99 99 88 4", "99 99 99 99 99 99 99 99 99 99 99 46", "99 99 99 99 99 99 99 99 99 99 99 89", "99 99 99 99 99 99 99 99 99 99 99 99", "99 99 99 99 99 99 99 99 99 99 99 99", "99 99 99 99 99 99 99 99 99 99 99 99"], "map+0.08": ["0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 0 0 5 29", "0 0 0 0 0 0 0 0 26 68 96 99", "0 0 0 0 0 0 20 76 99 99 99 99", "0 0 0 0 0 47 97 99 99 99 99 99", "0 0 0 0 58 99 99 99 99 99 99 99"], "sweep": {"-0.20": [2812.4, 2868.6, 1.0], "-0.12": [3.8, 6958.2, 0.975, "nonellipse"], "-0.08": [2.5, 13476.0, 0.816, -0.613, 1.434, 3.241, 2.216, 66, 332], "-0.04": [2.4, 37324.2, 0.455, -0.211, 1.461, 2.212, 1.186, 66, 422], "-0.02": [2.2, 87480.3, 0.199, -0.005, 1.462, 1.687, 0.661, 66, 417], "+0.00": [2.2, 607662.9, 0.029, 0.197, 1.457, 1.148, 0.137, 66, 256], "+0.02": [2.2, 394560.6, 0.046, 0.406, 1.467, 0.639, 0.386, 66, 171], "+0.04": [2.2, 915140.6, 0.02, 0.617, 1.468, 0.899, 0.116, 156, 190], "+0.08": [2.3, 53533.6, 0.165, 1.021, 1.472, 1.954, 0.929, 156, 258], "+0.12": [2.4, 16454.8, 0.437, 1.438, 1.481, 3.008, 1.983, 156, 406], "+0.20": [3.4, 4733.6, 0.964, "nonellipse"]}, "resp": {"apx+10um": {"-0.04": [2.4, 37304.0, 0.413, -0.434, 1.456, 2.212, 1.186, 66, 382], "+0.00": [2.2, 609246.8, 0.029, 0.122, 1.457, 1.148, 0.138, 66, 257], "+0.04": [2.2, 915885.5, 0.02, 0.679, 1.469, 0.904, 0.116, 156, 171]}, "apy+10um": {"-0.04": [2.3, 37396.7, 0.396, -0.219, 1.671, 2.212, 1.186, 66, 398], "+0.00": [2.2, 611134.0, 0.026, 0.196, 1.529, 1.145, 0.137, 66, 238], "+0.04": [2.3, 927315.7, 0.024, 0.615, 1.404, 0.901, 0.116, 156, 225]}, "apx-10um": {"-0.04": [2.3, 37524.6, 0.467, -0.004, 1.455, 2.211, 1.185, 66, 590], "+0.00": [2.2, 611807.6, 0.029, 0.272, 1.456, 1.148, 0.137, 66, 256], "+0.04": [2.2, 918230.1, 0.02, 0.552, 1.467, 0.899, 0.116, 156, 189]}, "stx+0.2": {"-0.04": [2.4, 39859.8, 0.438, -0.219, 1.455, 2.349, 1.047, 72, 591], "+0.00": [2.2, 309174.1, 0.014, 0.037, 0.951, 1.63, 0.036, 72, 444], "+0.04": [2.2, 368613.4, 0.048, 0.611, 1.47, 1.048, 0.254, 162, 170]}, "sty+0.2": {"-0.04": [2.4, 40080.8, 0.417, -0.219, 1.455, 2.356, 1.04, 61, 415], "+0.00": [2.2, 396817.1, 0.014, -0.023, 1.061, 1.44, 0.04, 61, 411], "+0.04": [2.2, 356121.1, 0.05, 0.612, 1.47, 1.054, 0.261, 151, 201]}, "bsx+0.3um": {"-0.04": [2.4, 37603.1, 0.467, 0.081, 1.455, 2.211, 1.185, 66, 590], "+0.00": [2.2, 612325.6, 0.029, 0.497, 1.457, 1.149, 0.138, 66, 257], "+0.04": [2.2, 914801.4, 0.017, 0.912, 1.47, 0.909, 0.116, 156, 114]}, "bsy+0.3um": {"-0.04": [2.4, 37518.8, 0.538, -0.219, 1.156, 2.211, 1.185, 66, 477], "+0.00": [2.2, 612765.7, 0.039, 0.199, 1.163, 1.156, 0.138, 66, 327], "+0.04": [2.2, 929149.6, 0.036, 0.612, 1.17, 0.905, 0.116, 156, 348]}}, "t": 31.3}
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17806.5, "contrast": 5.5766}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 2840.7, "contrast": 0.0486}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 6736.8, "contrast": 0.161}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 10951.9, "contrast": 0.4706}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 16965.8, "contrast": 1.0869}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17473.5, "contrast": 1.9818}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17684.6, "contrast": 5.5845}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 18127.1, "contrast": 4.4971}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 18729.4, "contrast": 6.6963}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 8892.2, "contrast": 2.2266}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 7191.5, "contrast": 1.1248}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 4530.0, "contrast": 0.1905}
  {"c2Aperture": 1.754, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 15372.0, "contrast": 1.1862}
  {"c2Aperture": 1.754, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17730.9, "contrast": 5.5845}
  {"c2Aperture": 1.754, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 18597.0, "contrast": 6.7451}
  {"c2Aperture": 1.282, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 14776.5, "contrast": 1.2283}
  {"c2Aperture": 1.282, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 16270.3, "contrast": 5.8394}
  {"c2Aperture": 1.282, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 22479.5, "contrast": 6.1312}
  {"c2Aperture": 0.767, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17526.7, "contrast": 1.0578}
  {"c2Aperture": 0.767, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17805.9, "contrast": 5.5848}
  {"c2Aperture": 0.767, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 18829.7, "contrast": 6.6885}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.714, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17442.9, "contrast": 1.1224}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.714, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 7793.3, "contrast": 14.8749}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.714, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17934.4, "contrast": 4.3585}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.722, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 16677.8, "contrast": 1.1757}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.722, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 10447.2, "contrast": 12.7899}
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.722, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 18030.1, "contrast": 4.262}
  {"c2Aperture": 1.258, "beamShift": 0.769, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17564.3, "contrast": 1.0576}
  {"c2Aperture": 1.258, "beamShift": 0.769, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17820.4, "contrast": 5.5845}
  {"c2Aperture": 1.258, "beamShift": 0.769, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 15628.8, "contrast": 7.4525}

Write the first version.

# Budget
Replies left, including this one: 3. Experiments you may still run: 1.