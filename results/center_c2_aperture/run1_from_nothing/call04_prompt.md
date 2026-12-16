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

# Your experiment e03
```python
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

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 35.3 s, score 0.000
seed 1: FAIL, 35.8 s, 32 images, check {"start": 0.5505067490929213, "end": 0.5505067490929213}
seed 2: FAIL, 34.8 s, 32 images, check {"start": 1.2578930890677604, "end": 1.2578930890677604}

--- seed 1 (FAIL): start {'c2Aperture': 0.5505067490929213, 'beamShift': 0.6694758792058565, 'c2Stig': 0.5905133694643155}
returned: {"I0": 0.457138, "ap0": [12.326358238283266, -5.710342306966546], "df0": 0.0, "nominal": [8300.0, 11000.0, 14000.0, 17500.0, 21500.0, 28500.0, 36000.0, 46000.0, 59000.0, 74000.0, 94000.0, 120000.0, 150000.0, 190000.0, 245000.0, 320000.0, 410000.0, 530000.0, 660000.0, 830000.0, 1050000.0, 1350000.0, 1700000.0, 2100000.0, 2700000.0, 2950000.0, 2300000.0, 1800000.0, 1450000.0, 1150000.0, 870000.0, 690000.0, 540000.0, 420000.0, 340000.0, 275000.0, 215000.0, 160000.0, 125000.0, 98000.0, 77000.0, 62000.0, 50000.0, 20000.0, 15000.0, 7300.0], "i20": 43, "cols": "cx,cy,a,b um (x right,y down) [,grad x,y,radial, flux]", "hist": [[3, 12.3264, -5.7103, 3.6636, 2.1458, 0.1953, 0.1141, -0.1046, -0.5282, 0.4704, 26.1967], [5, 1.8588, 0.4205, 0.0221, 0.0131, 0.0297, 0.0174, 0.0014, 0.007, 0.4704, 26.1973], [7, 1.7956, 0.458, 0.0001, -0.0001, 0.0002, 0.0001, -0.0, -0.0001, 0.4704, 26.1974]], "null_ap": [1.7954, 0.4578], "If": 0.4703838510049677, "tri": {"(4.8, 3.3)": {"img": 9, "A": [-0.084, 0.058, 1.1001, 1.0999], "B": [0.0568, -0.0388, 1.1001, 1.0999], "slope": [1.6767, -1.1528]}, "(9.6, 0.0)": {"img": 11, "A": [-0.1682, 0.0001, 1.1001, 1.0999], "B": [0.1134, 0.0001, 1.1001, 1.0999], "slope": [3.3535, 0.0001]}, "(0.0, 6.6)": {"img": 13, "A": [0.0002, 0.1158, 1.1001, 1.0999], "B": [0.0002, -0.0778, 1.1001, 1.0999], "slope": [0.0002, -2.3053]}}, "prof": {"(0, 0)": [14, [-0.006, -0.0037, 0.6, 0.5999, [0.00136, -0.00159, 7e-05], 7488516302]], "(10, 0)": [15, [0.0453, -0.0038, 0.6, 0.5999, [0.00137, -0.00185, -0.00045], 7488653022]], "(-10, 0)": [16, [-0.0573, -0.0037, 0.6, 0.5999, [0.00155, -0.00168, -0.0003], 7481875019]], "(0, 10)": [17, [-0.006, -0.0551, 0.6, 0.5999, [0.00144, -0.00166, -0.00035], 7482502434]], "(0, -10)": [18, [-0.006, 0.0475, 0.6, 0.5999, [0.00115, -0.00159, 4e-05], 7466825599]]}, "defocus": {"-5um": {"img": 20, "A": [0.0002, 0.0001, 1.1241, 1.1239], "B": [0.0002, 0.0001, 1.0761, 1.0759], "slope": [0.0, 0.0001]}, "+5um": {"img": 22, "A": [0.0002, 0.0001, 1.0761, 1.0759], "B": [0.0002, 0.0001, 1.1241, 1.1239], "slope": [-0.0001, 0.0002]}}, "mag": {"11000.0": {"near": {"img": 24, "A": [0.0002, 0.0001, 1.1, 1.0998], "B": [0.0002, 0.0001, 1.1, 1.0998], "slope": [0.0001, 0.0001]}, "wide": {"img": 26, "A": [0.0057, 0.0036, 2.6199, 2.6197], "B": [-0.0053, -0.0033, 2.6198, 2.6197], "slope": [-0.0552, -0.0344]}, "px": 1.08186141e-08}, "7300.0": {"near": {"img": 29, "A": [0.0002, 0.0001, 1.0999, 1.0996], "B": [0.0002, 0.0001, 1.0998, 1.0997], "slope": [-0.0001, -0.0001]}, "wide": {"img": 31, "A": [0.0057, 0.0036, 2.6199, 2.6196], "B": [-0.0054, -0.0034, 2.6197, 2.6196], "slope": [-0.0554, -0.0346]}, "px": 1.58384164e-08}}, "t": 35.8}
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 15990.4, "contrast": 1.4397}
  {"c2Aperture": 0.551, "beamShift": 0.129, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28139.1, "contrast": 0.8661}
  {"c2Aperture": 0.551, "beamShift": 0.129, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 27181.9, "contrast": 1.2674}
  {"c2Aperture": 0.291, "beamShift": 0.219, "c2Stig": 0.008, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28556.7, "contrast": 1.1656}
  {"c2Aperture": 0.291, "beamShift": 0.219, "c2Stig": 0.008, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28484.7, "contrast": 1.1654}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28566.4, "contrast": 1.1656}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28600.0, "contrast": 1.1656}
  {"c2Aperture": 0.003, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28564.5, "contrast": 1.166}
  {"c2Aperture": 0.003, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28603.6, "contrast": 1.166}
  {"c2Aperture": 0.288, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28567.4, "contrast": 1.166}
  {"c2Aperture": 0.288, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28547.6, "contrast": 1.166}
  {"c2Aperture": 0.294, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28589.9, "contrast": 1.1661}
  {"c2Aperture": 0.294, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28627.6, "contrast": 1.166}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28566.4, "contrast": 2.6206}
  {"c2Aperture": 0.305, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28566.9, "contrast": 2.6216}
  {"c2Aperture": 0.76, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28541.1, "contrast": 2.6215}
  {"c2Aperture": 0.415, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28543.5, "contrast": 2.6215}
  {"c2Aperture": 0.706, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28483.7, "contrast": 2.6215}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": -5000, "stage_xy_um": [0.05, 1.8], "mean": 28496.5, "contrast": 1.1219}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": -5000, "stage_xy_um": [0.05, 1.8], "mean": 28491.4, "contrast": 1.2098}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 28484.9, "contrast": 1.2099}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 28565.2, "contrast": 1.1219}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28572.0, "contrast": 2.632}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28572.0, "contrast": 2.632}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28583.2, "contrast": 0.6419}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28615.0, "contrast": 0.642}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28580.1, "contrast": 2.1464}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28583.8, "contrast": 3.9807}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28540.6, "contrast": 3.9808}
  {"c2Aperture": 0.292, "beamShift": 0.233, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28547.8, "contrast": 1.4199}

--- seed 2 (FAIL): start {'c2Aperture': 1.2578930890677604, 'beamShift': 0.7069878305192105, 'c2Stig': 0.5625863841036334}
returned: {"I0": 0.457138, "ap0": [12.326358238283266, -5.710342306966546], "df0": 0.0, "nominal": [8300.0, 11000.0, 14000.0, 17500.0, 21500.0, 28500.0, 36000.0, 46000.0, 59000.0, 74000.0, 94000.0, 120000.0, 150000.0, 190000.0, 245000.0, 320000.0, 410000.0, 530000.0, 660000.0, 830000.0, 1050000.0, 1350000.0, 1700000.0, 2100000.0, 2700000.0, 2950000.0, 2300000.0, 1800000.0, 1450000.0, 1150000.0, 870000.0, 690000.0, 540000.0, 420000.0, 340000.0, 275000.0, 215000.0, 160000.0, 125000.0, 98000.0, 77000.0, 62000.0, 50000.0, 20000.0, 15000.0, 7300.0], "i20": 43, "cols": "cx,cy,a,b um (x right,y down) [,grad x,y,radial, flux]", "hist": [[3, 12.3264, -5.7103, 10.3688, 0.1664, 0.6723, 0.0102, -0.3491, 0.3757, 0.482, 26.1952], [5, -17.2987, -5.2348, 0.0358, 0.0089, -0.0362, -0.0014, 0.0045, -0.0049, 0.482, 26.1974], [7, -17.4009, -5.2094, 0.0001, 0.0, -0.0001, -0.0, -0.0001, 0.0001, 0.482, 26.1974]], "null_ap": [-17.4012, -5.2094], "If": 0.48197499278449624, "tri": {"(4.8, 3.3)": {"img": 9, "A": [-0.0649, 0.0445, 1.1001, 1.0999], "B": [0.0759, -0.0523, 1.1001, 1.0999], "slope": [1.6768, -1.1526]}, "(9.6, 0.0)": {"img": 11, "A": [-0.1296, -0.0, 1.1001, 1.0999], "B": [0.152, -0.0, 1.1001, 1.0999], "slope": [3.3534, 0.0001]}, "(0.0, 6.6)": {"img": 13, "A": [-0.0001, 0.089, 1.1001, 1.0999], "B": [-0.0001, -0.1046, 1.1001, 1.0999], "slope": [-0.0001, -2.3054]}}, "prof": {"(0, 0)": [14, [-0.0063, -0.0039, 0.6, 0.5999, [0.0, 8e-05, -0.0005], 8922303854]], "(10, 0)": [15, [0.0855, -0.0039, 0.6, 0.5998, [-0.00012, 6e-05, -9e-05], 8891275020]], "(-10, 0)": [16, [-0.0981, -0.0039, 0.6, 0.5998, [-4e-05, 9e-05, -2e-05], 8886894006]], "(0, 10)": [17, [-0.0063, -0.0957, 0.6, 0.5999, [-6e-05, 5e-05, 0.00012], 8891153469]], "(0, -10)": [18, [-0.0063, 0.0879, 0.6, 0.5999, [-0.00011, 8e-05, -0.00018], 8885715731]]}, "defocus": {"-5um": {"img": 20, "A": [-0.0001, -0.0, 1.1241, 1.1239], "B": [-0.0001, -0.0, 1.0761, 1.0759], "slope": [-0.0001, 0.0001]}, "+5um": {"img": 22, "A": [-0.0001, -0.0, 1.0761, 1.0759], "B": [-0.0001, -0.0, 1.1241, 1.1239], "slope": [-0.0, 0.0001]}}, "mag": {"11000.0": {"near": {"img": 24, "A": [-0.0001, -0.0, 1.1, 1.0998], "B": [-0.0001, -0.0, 1.1, 1.0998], "slope": [-0.0, -0.0]}, "wide": {"img": 26, "A": [0.0054, 0.0034, 2.6199, 2.6197], "B": [-0.0056, -0.0035, 2.6199, 2.6197], "slope": [-0.0552, -0.0345]}, "px": 1.08186141e-08}, "7300.0": {"near": {"img": 29, "A": [-0.0001, -0.0, 1.0998, 1.0996], "B": [-0.0001, -0.0, 1.0998, 1.0996], "slope": [-0.0001, -0.0]}, "wide": {"img": 31, "A": [0.0054, 0.0034, 2.6198, 2.6196], "B": [-0.0057, -0.0035, 2.6198, 2.6196], "slope": [-0.0554, -0.0346]}, "px": 1.58384164e-08}}, "t": 34.8}
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 1.258, "beamShift": 0.707, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 17002.0, "contrast": 1.0868}
  {"c2Aperture": 1.258, "beamShift": 0.41, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 28236.5, "contrast": 0.5595}
  {"c2Aperture": 1.258, "beamShift": 0.41, "c2Stig": 0.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 24712.3, "contrast": 2.4873}
  {"c2Aperture": 0.289, "beamShift": 0.145, "c2Stig": 0.007, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33944.1, "contrast": 1.1643}
  {"c2Aperture": 0.289, "beamShift": 0.145, "c2Stig": 0.007, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33951.1, "contrast": 1.1637}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34013.5, "contrast": 1.1641}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34045.3, "contrast": 1.1641}
  {"c2Aperture": 0.003, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33994.8, "contrast": 1.1641}
  {"c2Aperture": 0.003, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34037.2, "contrast": 1.1641}
  {"c2Aperture": 0.288, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34050.9, "contrast": 1.1641}
  {"c2Aperture": 0.288, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34104.1, "contrast": 1.1641}
  {"c2Aperture": 0.294, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34105.5, "contrast": 1.1642}
  {"c2Aperture": 0.294, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34082.8, "contrast": 1.1642}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34035.9, "contrast": 2.6176}
  {"c2Aperture": 0.305, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33917.5, "contrast": 2.6176}
  {"c2Aperture": 0.76, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33900.8, "contrast": 2.6176}
  {"c2Aperture": 0.415, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33917.1, "contrast": 2.6177}
  {"c2Aperture": 0.706, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33896.3, "contrast": 2.6177}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": -5000, "stage_xy_um": [-0.95, -0.8], "mean": 33790.8, "contrast": 1.1209}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": -5000, "stage_xy_um": [-0.95, -0.8], "mean": 33854.8, "contrast": 1.2089}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.8], "mean": 33803.6, "contrast": 1.2086}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.8], "mean": 33787.4, "contrast": 1.1207}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33795.1, "contrast": 2.6317}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33879.1, "contrast": 2.6318}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33856.5, "contrast": 0.6417}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33844.2, "contrast": 0.6418}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33856.7, "contrast": 2.1462}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33916.3, "contrast": 3.9806}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34002.5, "contrast": 3.9808}
  {"c2Aperture": 0.292, "beamShift": 0.159, "c2Stig": 0.0, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34026.2, "contrast": 1.4198}

# Your latest version (v02)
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

# Evidence
## Train seeds
pass rate 0.00, mean time 6.0 s, score 0.000
seed 1: FAIL, 5.7 s, 5 images, check {"start": 0.5505067490929213, "end": 0.2909501804066097}
seed 2: FAIL, 6.6 s, 7 images, check {"start": 0.7299000146044712, "end": 0.29193910786601257}
seed 3: FAIL, 5.0 s, 5 images, check {"start": 1.4079230827938753, "end": 0.2935413280680218}
seed 4: FAIL, 5.6 s, 5 images, check {"start": 0.22352717973905262, "end": 0.2899100985527642}
seed 5: FAIL, 6.9 s, 7 images, check {"start": 0.4277523266913267, "end": 0.4277523266913267}

--- seed 1 (FAIL): start {'c2Aperture': 0.5505067490929213, 'beamShift': 0.6694758792058565, 'c2Stig': 0.5905133694643155}
returned: {"verified": true, "message": "beam centre is independent of intensity", "time_s": 5.7, "log_cols": "dI,cx,cy,a,b,theta,cover,rms_px", "log": [[-0.04, -1.3716, 0.1449, 1.9334, 0.8564, 129.4028, 0.5556, 0.0169], [-0.04, 0.0001, -0.0001, 1.9334, 0.8564, 129.4006, 0.7778, 0.014], [0.0587, 0.3616, 0.2117, 1.7281, 0.6514, 39.4019, 0.8056, 0.0141], [0.0591, 0.0304, 0.0177, 1.2072, 1.193, 129.3456, 1.0, 0.0125], [-0.0326, 0.0291, 0.017, 1.207, 1.193, 39.3651, 1.0, 0.0131]], "ap_err_um": 0.045231902252706804, "history": [{"ap_err_um": 12.133, "d_ap": [-10.469, 6.131], "slope": [3.664, 2.146], "centre": [0.195, 0.114], "ellip": [-0.105, -0.528], "dI": 0.0987, "cover": 0.78, "ap": [12.326, -5.71]}, {"
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 0.551, "beamShift": 0.669, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 16008.7, "contrast": 1.4397}
  {"c2Aperture": 0.551, "beamShift": 0.129, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28167.0, "contrast": 0.8661}
  {"c2Aperture": 0.551, "beamShift": 0.129, "c2Stig": 0.591, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 27244.1, "contrast": 1.284}
  {"c2Aperture": 0.291, "beamShift": 0.219, "c2Stig": 0.008, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28584.1, "contrast": 0.9915}
  {"c2Aperture": 0.291, "beamShift": 0.219, "c2Stig": 0.008, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 28499.1, "contrast": 0.9916}

--- seed 2 (FAIL): start {'c2Aperture': 0.7299000146044712, 'beamShift': 0.9505213891294269, 'c2Stig': 1.0339979034488411}
returned: {"verified": true, "message": "beam centre is independent of intensity", "time_s": 6.6, "log_cols": "dI,cx,cy,a,b,theta,cover,rms_px", "log": [[-0.04, 1.185, 1.3308, 2.6412, 0.7556, 52.4757, 0.4722, 0.0088], [-0.04, 0.0001, 0.0001, 2.6415, 0.7556, 52.4764, 0.3889, 0.0074], [0.0702, 0.7381, -0.2176, 2.1282, 0.2458, 142.4756, 0.6389, 0.0131], [0.0707, -0.0214, 0.0059, 1.2133, 1.1901, 52.467, 1.0, 0.0073], [-0.021, -0.0247, 0.0059, 1.2113, 1.1881, 142.4684, 1.0, 0.007], [-0.021, -0.0232, 0.0059, 1.2116, 1.1884, 142.4536, 1.0, 0.0075], [0.0706, -0.0232, 0.0059, 1.2116, 1.1884, 52.4677, 1.0, 0.0074]], "ap_err_um": 0.00047784330412328644, "history": [{"ap_err_um": 19.949, "d_ap": [-19.134, -5.644]
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 0.73, "beamShift": 0.951, "c2Stig": 1.034, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 16716.2, "contrast": 1.3774}
  {"c2Aperture": 0.73, "beamShift": 0.318, "c2Stig": 1.034, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 27079.0, "contrast": 0.8912}
  {"c2Aperture": 0.73, "beamShift": 0.318, "c2Stig": 1.034, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 26348.9, "contrast": 2.4166}
  {"c2Aperture": 0.288, "beamShift": 0.151, "c2Stig": 0.013, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33917.9, "contrast": 0.9875}
  {"c2Aperture": 0.288, "beamShift": 0.151, "c2Stig": 0.013, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33875.5, "contrast": 0.9908}
  {"c2Aperture": 0.292, "beamShift": 0.151, "c2Stig": 0.013, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33838.4, "contrast": 0.9903}
  {"c2Aperture": 0.292, "beamShift": 0.151, "c2Stig": 0.013, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 33886.8, "contrast": 0.9903}

--- seed 3 (FAIL): start {'c2Aperture': 1.4079230827938753, 'beamShift': 0.9541243150682303, 'c2Stig': 0.506271013370658}
returned: {"verified": true, "message": "beam centre is independent of intensity", "time_s": 5.0, "log_cols": "dI,cx,cy,a,b,theta,cover,rms_px", "log": [[-0.04, -1.3007, -1.11, 1.9219, 0.9989, 127.0323, 0.25, 0.0066], [-0.04, 0.0015, 0.0013, 1.9202, 0.9969, 127.0345, 0.7222, 0.0075], [0.0611, -0.6892, 0.3832, 1.6512, 0.7279, 37.0341, 0.6111, 0.0061], [0.0615, -0.0402, 0.022, 1.2061, 1.194, 127.0425, 1.0, 0.0075], [-0.0301, -0.0397, 0.0209, 1.2061, 1.1939, 37.0589, 1.0, 0.0073]], "ap_err_um": 0.03926416928995032, "history": [{"ap_err_um": 22.309, "d_ap": [19.523, 10.795], "slope": [-6.833, 3.778], "centre": [-0.379, 0.212], "ellip": [-0.127, -0.444], "dI": 0.1011, "cover": 0.61, "ap": [-17.379, -5.224]
images in order (true values from the twin, which the skill cannot see):
  {"c2Aperture": 1.408, "beamShift": 0.954, "c2Stig": 0.506, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 10347.2, "contrast": 1.9982}
  {"c2Aperture": 1.408, "beamShift": 0.34, "c2Stig": 0.506, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 33628.8, "contrast": 0.7345}
  {"c2Aperture": 1.408, "beamShift": 0.34, "c2Stig": 0.506, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 29383.7, "contrast": 1.3406}
  {"c2Aperture": 0.294, "beamShift": 0.195, "c2Stig": 0.007, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 34647.4, "contrast": 0.9907}
  {"c2Aperture": 0.294, "beamShift": 0.195, "c2Stig": 0.007, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 34629.2, "contrast": 0.9908}

Find the cause of the failures in the evidence, then write the repaired complete file.

# Budget
Replies left, including this one: 1. Experiments you may still run: 0. Reply with the complete skill in a ```python block.