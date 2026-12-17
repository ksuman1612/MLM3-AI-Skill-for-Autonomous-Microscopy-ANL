# Task
name: eucentric_height
goal: 'Set the stage Z so that the specimen is at the eucentric height. The start is 100 kx with a hidden height
  error of tens of um and a misaligned column: the beam may be off the camera.'
success: abs(true height error) < 0.5 um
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
- coordinates: specimen coordinates in nm are stage coordinates (1e9 * stage.position.x, .y). The image axes may be flipped or rotated
  against them, and the angle can change with magnification. The view also drifts against the commanded position, up to 2 um within
  minutes. Nanoparticles are almost invisible in focus at 20 kx; they show at about 50 kx with about 1 um of defocus.

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

# Your experiment e01
```python
SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Probe beam, contrast, tilt and Z responses", "parameters": {}}

import math
import time
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    out = {}
    defl = m.optics.deflectors

    def el():
        return round(time.time() - t0, 1)

    def grab(exp=0.3, size=512):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        a = np.asarray(r.data, dtype=float)
        return a, float(r.metadata.binary_result.pixel_size.x)

    vals = list(m.optics.magnification.available_values)
    noms = [float(v.nominal) for v in vals]

    def setmag(target):
        i = int(np.argmin([abs(math.log(max(n, 1.0) / target)) for n in noms]))
        m.optics.magnification.value = vals[i]
        return noms[i]

    def beam(a, px):
        s = ndi.gaussian_filter(a, 4)
        lo, hi = np.percentile(s, 1), np.percentile(s, 99.5)
        mask = s > 0.5 * hi
        yy, xx = np.nonzero(mask)
        n = a.shape[0]
        cx = (xx.mean() - n / 2) * px * 1e9 if len(xx) else 0.0
        cy = (yy.mean() - n / 2) * px * 1e9 if len(xx) else 0.0
        return {"mean": round(float(a.mean()), 1), "lo": round(float(lo), 1),
                "hi": round(float(hi), 1), "frac": round(float(mask.mean()), 3),
                "c_nm": [round(cx), round(cy)]}

    def hp(a):
        s = ndi.gaussian_filter(a, 20)
        mask = s > 0.5 * np.percentile(s, 99)
        mask = ndi.binary_erosion(mask, iterations=12, border_value=1)
        d = ndi.gaussian_filter(a, 1.5) / np.maximum(s, 1.0) - 1.0
        w = ndi.gaussian_filter(mask.astype(float), 6)
        if mask.sum() > 100:
            d = d - d[mask].mean()
        return d * w, mask

    def contrast(a):
        d, mask = hp(a)
        if mask.sum() < 500:
            return None
        return [round(float(d[mask].std()), 4),
                round(float(1 / math.sqrt(max(a[mask].mean(), 1.0))), 4)]

    def shift(a, b, px):
        A, _ = hp(a)
        B, _ = hp(b)
        n = A.shape[0]
        F = np.conj(np.fft.rfft2(A, (2 * n, 2 * n))) * np.fft.rfft2(B, (2 * n, 2 * n))
        c = ndi.gaussian_filter(np.fft.fftshift(np.fft.irfft2(F, (2 * n, 2 * n))), 1)
        iy, ix = np.unravel_index(int(np.argmax(c)), c.shape)
        pk = c[iy, ix]
        sd = c.std() + 1e-30
        c2 = c.copy()
        c2[max(0, iy - 15):iy + 16, max(0, ix - 15):ix + 16] = -1e30
        return [round((ix - n) * px * 1e9), round((iy - n) * px * 1e9),
                round(float(pk / sd), 1), round(float(c2.max() / sd), 1)]

    p = m.specimen.stage.position
    z0, a0 = float(p.z), float(p.a)
    d0 = float(m.optics.focusing.tem.defocus)
    i0 = float(m.optics.intensity)
    b0 = defl.beam_shift
    bx, by = float(b0.x), float(b0.y)
    cs = m.optics.stigmators.condenser_stigmator
    out["start"] = {"z_um": z0 * 1e6, "a_deg": math.degrees(a0), "x_um": p.x * 1e6,
                    "y_um": p.y * 1e6, "def_um": d0 * 1e6, "C2": i0,
                    "bs_um": [bx * 1e6, by * 1e6], "cstig": [cs.x, cs.y],
                    "mag": float(m.optics.magnification.value.nominal)}
    out["mags"] = noms

    def section(name, fn):
        if time.time() - t0 > 150:
            out[name] = "skipped"
            return
        try:
            out[name] = fn()
        except Exception as e:
            out[name] = "ERR " + repr(e)[:150]
        out[name + "_t"] = el()

    def s_mags():
        res = {}
        a, px = grab()
        res["start"] = beam(a, px)
        for t in (5000, 10000, 20000, 50000):
            n = setmag(t)
            a, px = grab()
            q = beam(a, px)
            q["px_nm"] = round(px * 1e9, 3)
            res[str(n)] = q
        return res
    section("mag_scan", s_mags)

    def s_beam():
        res = {"mag": setmag(5000)}
        a, px = grab()
        r0 = beam(a, px)
        st = 0.5e-6
        defl.beam_shift = Point(bx + st, by)
        r1 = beam(*grab())
        defl.beam_shift = Point(bx, by + st)
        r2 = beam(*grab())
        res["b0"], res["b+x"], res["b+y"] = r0, r1, r2
        J = np.array([[r1["c_nm"][k] - r0["c_nm"][k], r2["c_nm"][k] - r0["c_nm"][k]]
                      for k in (0, 1)], float) / (st * 1e9)
        res["J"] = np.round(J, 3).tolist()
        defl.beam_shift = Point(bx, by)
        if abs(np.linalg.det(J)) > 0.05:
            d = -np.linalg.solve(J, np.array(r0["c_nm"], float)) * 1e-9
            if np.hypot(d[0], d[1]) < 6e-6:
                defl.beam_shift = Point(bx + d[0], by + d[1])
        res["centred"] = beam(*grab())
        return res
    section("beam", s_beam)

    def s_c2():
        res = {}
        best = (-1, i0)
        for di in (-0.1, -0.05, 0.0, 0.05, 0.1):
            v = min(1.0, max(0.0, i0 + di))
            m.optics.intensity = v
            q = beam(*grab())
            res[str(round(v, 3))] = q
            if q["hi"] > 30 and q["frac"] > best[0]:
                best = (q["frac"], v)
        m.optics.intensity = best[1]
        res["chosen"] = best[1]
        return res
    section("c2", s_c2)

    def s_focus():
        res = {"mag": setmag(20000)}
        a, px = grab()
        res["beam"] = beam(a, px)
        best = (-1, d0)
        for dd in (-20, -10, -5, -2, 0, 2, 5, 10, 20):
            m.optics.focusing.tem.defocus = d0 + dd * 1e-6
            a, px = grab()
            c = contrast(a)
            res[str(dd)] = c
            if c and c[0] > best[0]:
                best = (c[0], d0 + dd * 1e-6)
        m.optics.focusing.tem.defocus = best[1]
        res["chosen_rel_um"] = (best[1] - d0) * 1e6
        return res
    section("focus", s_focus)

    def tilts(angles):
        res = []
        ref, px = grab(0.5)
        for ang in angles:
            t1 = time.time()
            m.specimen.stage.absolute_move(StagePosition(a=a0 + math.radians(ang)))
            t2 = time.time()
            b, px = grab(0.5)
            res.append([ang, shift(ref, b, px), round(t2 - t1, 1), round(time.time() - t2, 1),
                        round(float(b.mean()))])
        return res

    section("tilt_z0", lambda: tilts([0, 0.5, 1, 2, 0, -1, -2, 0]))

    def s_z():
        res = {}
        for dz in (10, -10):
            ref, px = grab(0.5)
            t1 = time.time()
            m.specimen.stage.absolute_move(StagePosition(z=z0 + dz * 1e-6))
            t2 = time.time()
            b, px = grab(0.5)
            res["move%d" % dz] = [shift(ref, b, px), round(t2 - t1, 1), contrast(b)]
            res["tilt%d" % dz] = tilts([1, -1, 0])
        return res
    section("z", s_z)

    try:
        m.specimen.stage.absolute_move(StagePosition(z=z0, a=a0))
    except Exception as e:
        out["restore"] = repr(e)[:100]
    out["total_s"] = el()
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 60.5 s, score 0.000
seed 1: FAIL, 63.0 s, 45 images, check {"start_um": 44.8446883703582, "end_um": 44.8446883703582}
seed 2: FAIL, 58.1 s, 45 images, check {"start_um": -18.420951711013913, "end_um": -18.420951711013913}

--- seed 1 (FAIL): start {'eucentricZ_um': 44.8446883703582, 'defocus_nm': 44844.69020660196, 'beamShift': 0.6694758792058565}
returned: {"start": {"z_um": 0.0, "a_deg": 0.0, "x_um": 0.04728649880102689, "y_um": 1.8018547853037414, "def_um": 0.0, "C2": 0.457138, "bs_um": [0.0, 0.0], "cstig": [0.0, 0.0], "mag": 98000.0}, "mags": [8300.0, 11000.0, 14000.0, 17500.0, 21500.0, 28500.0, 36000.0, 46000.0, 59000.0, 74000.0, 94000.0, 120000.0, 150000.0, 190000.0, 245000.0, 320000.0, 410000.0, 530000.0, 660000.0, 830000.0, 1050000.0, 1350000.0, 1700000.0, 2100000.0, 2700000.0, 2950000.0, 2300000.0, 1800000.0, 1450000.0, 1150000.0, 870000.0, 690000.0, 540000.0, 420000.0, 340000.0, 275000.0, 215000.0, 160000.0, 125000.0, 98000.0, 77000.0, 62000.0, 50000.0, 20000.0, 15000.0, 7300.0], "mag_scan": {"start": {"mean": 3.2, "lo": 2.5, "hi": 4.1, "frac": 1.0, "c_nm": [-1, -1]}, "7300.0": {"mean": 20157.8, "lo": 2.4, "hi": 1824742.8, "frac": 0.01, "c_nm": [-1232, 223], "px_nm": 15.838}, "11000.0": {"mean": 37288.4, "lo": 2.5, "hi": 2038690.6, "frac": 0.018, "c_nm": [-1229, 226], "px_nm": 10.819}, "20000.0": {"mean": 33945.1, "lo": 2.5, "hi": 725163.7, "frac": 0.047, "c_nm": [-1123, 115], "px_nm": 5.872}, "50000.0": {"mean": 3.2, "lo": 2.4, "hi": 4.1, "frac": 1.0, "c_nm": [-1, -1], "px_nm": 2.307}}, "mag_scan_t": 8.1, "beam": {"mag": 7300.0, "b0": {"mean": 20151.4, "lo": 2.5, "hi": 1824337.0, "frac": 0.01, "c_nm": [-1232, 223]}, "b+x": {"mean": 20163.9, "lo": 2.5, "hi": 1825903.6, "frac": 0.01, "c_nm": [-732, 223]}, "b+y": {"mean": 20152.4, "lo": 2.5, "hi": 1823811.7, "frac": 0.01, "c_nm": [-1233, -275]}, "J": [[1.0, -0.002], [0.0, -0.996]], "centred": {"mean": 20161.8, "lo": 2.4, "hi": 1823890.4, "frac": 0.01, "c_nm": [1, -1]}}, "beam_t": 14.0, "c2": {"0.357": {"mean": 42844.0, "lo": 2.5, "hi": 105597.9, "frac": 0.406, "c_nm": [-362, -213]}, "0.407": {"mean": 42811.5, "lo": 2.4, "hi": 365371.3, "frac": 0.117, "c_nm": [-175, -103]}, "0.457": {"mean": 20159.4, "lo": 2.5, "hi": 1821166.6, "frac": 0.01, "c_nm": [4, 1]}, "0.507": {"mean": 42820.1, "lo": 2.5, "hi": 1403497.1, "frac": 0.03, "c_nm": [183, 106]}, "0.557": {"mean": 42717.3, "lo": 2.5, "hi": 183745.6, "frac": 0.233, "c_nm": [363, 211]}, "chosen": 0.35713799999999996}, "c2_t": 21.2, "focus": {"mag": 20000.0, "beam": {"mean": 14429.6, "lo": 14355.3, "hi": 14553.3, "frac": 0.999, "c_nm": [-4, -4]}, "-20": [0.0049, 0.0086], "-10": [0.0132, 0.0085], "-5": [0.0206, 0.0084], "-2": [0.0253, 0.0084], "0": [0.0285, 0.0083], "2": [0.0318, 0.0083], "5": [0.0367, 0.0083], "10": [0.0172, 0.0082], "20": [0.018, 0.0081], "chosen_rel_um": 5.0}, "focus_t": 31.4, "tilt_z0": [[0, [0, 0, 71.3, 18.9], 0.0, 1.1, 24333], [0.5, [0, 0, 69.8, 19.0], 0.1, 1.1, 24367], [1, [0, 0, 69.8, 19.0], 0.1, 1.3, 24404], [2, [0, 0, 69.8, 19.0], 0.1, 1.2, 24378], [0, [0, 0, 70.0, 19.0], 0.1, 1.3, 24357], [-1, [0, 0, 69.9, 19.0], 0.1, 1.2, 24371], [-2, [0, 0, 69.8, 19.0], 0.1, 1.2, 24371], [0, [0, 0, 70.1, 19.0], 0.1, 1.2, 24339]], "tilt_z0_t": 42.1, "z": {"move10": [[47, 23, 49.0, 33.8], 0.1, [0.0095, 0.0063]], "tilt10": [[1, [-975, 106, 114.5, 44.2], 0.1, 1.1, 25180], [-1, [893, -100, 99.8, 56.2], 0.1, 1.5, 25149], [0, [29, 0, 132.7, 16.8], 0.1, 1.4, 25174]], "move-10": [[787, 987, 31.7, 29.1], 0.1, [0.0171, 0.0065]], "tilt-10": [[1, [0, 0, 35.0, 26.9], 0.2, 2.0, 23441], [-1, [0, 0, 35.0, 27.0], 0.1, 1.1, 23341], [0, [-6, 6, 38.8, 27.4], 0.1, 1.8, 23359]]}, "z_t": 62.8, "total_s": 63.0}
images in order (true values from the twin, which the skill cannot see):
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.695, "beamShift": 0.669, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 3.2, "contrast": 1.4665}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.694, "beamShift": 0.669, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 20157.8, "contrast": 9.7163}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.691, "beamShift": 0.669, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 37288.4, "contrast": 7.098}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.708, "beamShift": 0.669, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 33945.1, "contrast": 4.415}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.698, "beamShift": 0.669, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 3.2, "contrast": 1.4689}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.682, "beamShift": 0.669, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 20151.4, "contrast": 9.7176}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.677, "beamShift": 0.47, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 20163.9, "contrast": 9.7164}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.667, "beamShift": 0.695, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 20152.4, "contrast": 9.7182}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.664, "beamShift": 0.193, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 20161.8, "contrast": 9.7163}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.669, "beamShift": 0.193, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 42844.0, "contrast": 1.1963}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.647, "beamShift": 0.193, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 42811.5, "contrast": 2.7055}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.637, "beamShift": 0.193, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 20159.4, "contrast": 9.7159}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.633, "beamShift": 0.193, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 42820.1, "contrast": 5.4662}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.653, "beamShift": 0.193, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 42717.3, "contrast": 1.7959}
  {"eucentricZ_um": 44.845, "defocus_nm": 44844.66, "beamShift": 0.193, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 14429.6, "contrast": 0.0455}
  {"eucentricZ_um": 44.845, "defocus_nm": 24841.668, "beamShift": 0.193, "size": 512, "lens_nm": -20000, "stage_xy_um": [0.05, 1.8], "mean": 13526.8, "contrast": 0.0311}
  {"eucentricZ_um": 44.845, "defocus_nm": 34847.667, "beamShift": 0.193, "size": 512, "lens_nm": -10000, "stage_xy_um": [0.05, 1.8], "mean": 13984.6, "contrast": 0.0409}
  {"eucentricZ_um": 44.845, "defocus_nm": 39847.668, "beamShift": 0.193, "size": 512, "lens_nm": -5000, "stage_xy_um": [0.05, 1.8], "mean": 14200.4, "contrast": 0.0406}
  {"eucentricZ_um": 44.845, "defocus_nm": 42847.676, "beamShift": 0.193, "size": 512, "lens_nm": -2000, "stage_xy_um": [0.05, 1.8], "mean": 14297.4, "contrast": 0.0435}
  {"eucentricZ_um": 44.845, "defocus_nm": 44847.678, "beamShift": 0.193, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 14352.7, "contrast": 0.046}
  {"eucentricZ_um": 44.845, "defocus_nm": 46847.687, "beamShift": 0.193, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 14454.0, "contrast": 0.0491}
  {"eucentricZ_um": 44.845, "defocus_nm": 49847.681, "beamShift": 0.193, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 14611.7, "contrast": 0.059}
  {"eucentricZ_um": 44.845, "defocus_nm": 54847.691, "beamShift": 0.193, "size": 512, "lens_nm": 10000, "stage_xy_um": [0.05, 1.8], "mean": 14844.3, "contrast": 0.0626}
  {"eucentricZ_um": 44.845, "defocus_nm": 64847.69, "beamShift": 0.193, "size": 512, "lens_nm": 20000, "stage_xy_um": [0.05, 1.8], "mean": 15341.2, "contrast": 0.0763}
  {"eucentricZ_um": 44.845, "defocus_nm": 49841.693, "beamShift": 0.193, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 24348.0, "contrast": 0.0593}
  {"eucentricZ_um": 44.845, "defocus_nm": 49841.699, "beamShift": 0.193, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 24332.9, "contrast": 0.0598}
  {"eucentricZ_um": 44.845, "defocus_nm": 49841.694, "beamShift": 0.193, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 24367.1, "contrast": 0.056}
  {"eucentricZ_um": 44.845, "defocus_nm": 49841.676, "beamShift": 0.193, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 24403.9, "contrast": 0.0584}
  {"eucentricZ_um": 44.845, "defocus_nm": 49841.667, "beamShift": 0.193, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 24377.7, "contrast": 0.0579}
  {"eucentricZ_um": 44.845, "defocus_nm": 49841.677, "beamShift": 0.193, "size": 512, "lens_nm": 5000, "stage_xy_um": [0.05, 1.8], "mean": 24357.4, "contrast": 0.0603}

--- seed 2 (FAIL): start {'eucentricZ_um': -18.420951711013913, 'defocus_nm': -13420.955176042007, 'beamShift': 0.976986209571746}
returned: {"start": {"z_um": 0.0, "a_deg": 0.0, "x_um": -0.9535514630027345, "y_um": -0.7911522733722114, "def_um": 5.0, "C2": 0.3571379999999999, "bs_um": [1.2324477911646585, 0.2238955823293173], "cstig": [0.0, 0.0], "mag": 98000.0}, "mags": [8300.0, 11000.0, 14000.0, 17500.0, 21500.0, 28500.0, 36000.0, 46000.0, 59000.0, 74000.0, 94000.0, 120000.0, 150000.0, 190000.0, 245000.0, 320000.0, 410000.0, 530000.0, 660000.0, 830000.0, 1050000.0, 1350000.0, 1700000.0, 2100000.0, 2700000.0, 2950000.0, 2300000.0, 1800000.0, 1450000.0, 1150000.0, 870000.0, 690000.0, 540000.0, 420000.0, 340000.0, 275000.0, 215000.0, 160000.0, 125000.0, 98000.0, 77000.0, 62000.0, 50000.0, 20000.0, 15000.0, 7300.0], "mag_scan": {"start": {"mean": 591.3, "lo": 580.0, "hi": 630.0, "frac": 1.0, "c_nm": [-1, -1]}, "7300.0": {"mean": 47934.1, "lo": 2.5, "hi": 103930.8, "frac": 0.462, "c_nm": [358, 1025], "px_nm": 15.838}, "11000.0": {"mean": 36815.8, "lo": 2.7, "hi": 48315.3, "frac": 0.763, "c_nm": [118, 423], "px_nm": 10.819}, "20000.0": {"mean": 14206.5, "lo": 14158.8, "hi": 14261.1, "frac": 1.0, "c_nm": [-3, -3], "px_nm": 5.872}, "50000.0": {"mean": 2197.8, "lo": 2176.8, "hi": 2219.3, "frac": 1.0, "c_nm": [-1, -1], "px_nm": 2.307}}, "mag_scan_t": 9.3, "beam": {"mag": 7300.0, "b0": {"mean": 47977.0, "lo": 2.5, "hi": 104016.2, "frac": 0.462, "c_nm": [358, 1025]}, "b+x": {"mean": 47803.1, "lo": 2.5, "hi": 103645.4, "frac": 0.462, "c_nm": [858, 1024]}, "b+y": {"mean": 50195.1, "lo": 2.6, "hi": 103772.0, "frac": 0.484, "c_nm": [387, 676]}, "J": [[1.0, 0.058], [-0.002, -0.698]], "centred": {"mean": 50803.3, "lo": 2.5, "hi": 103604.9, "frac": 0.491, "c_nm": [-48, -248]}}, "beam_t": 15.3, "c2": {"0.257": {"mean": 30423.1, "lo": 15.3, "hi": 31245.7, "frac": 0.977, "c_nm": [-97, 32]}, "0.307": {"mean": 44255.9, "lo": 2.8, "hi": 52039.2, "frac": 0.852, "c_nm": [-356, -52]}, "0.357": {"mean": 50789.4, "lo": 2.5, "hi": 103570.7, "frac": 0.491, "c_nm": [-44, -245]}, "0.407": {"mean": 50789.6, "lo": 2.5, "hi": 305026.4, "frac": 0.166, "c_nm": [470, -240]}, "0.457": {"mean": 18279.8, "lo": 2.5, "hi": 1548942.2, "frac": 0.01, "c_nm": [985, -234]}, "chosen": 0.25713799999999987}, "c2_t": 22.6, "focus": {"mag": 20000.0, "beam": {"mean": 4284.3, "lo": 4257.7, "hi": 4314.7, "frac": 1.0, "c_nm": [-3, -3]}, "-20": [0.0073, 0.0155], "-10": [0.0071, 0.0154], "-5": [0.0071, 0.0153], "-2": [0.007, 0.0153], "0": [0.0069, 0.0153], "2": [0.007, 0.0153], "5": [0.0069, 0.0152], "10": [0.0069, 0.0151], "20": [0.0068, 0.015], "chosen_rel_um": -20.0}, "focus_t": 32.9, "tilt_z0": [[0, [0, 0, 28.0, 7.0], 0.0, 1.1, 6902], [0.5, [159, -18, 19.3, 7.7], 0.1, 1.2, 6900], [1, [323, -35, 18.6, 6.8], 0.1, 1.3, 6901], [2, [640, -70, 14.5, 6.7], 0.1, 1.2, 6908], [0, [18, 0, 23.6, 7.3], 0.1, 1.3, 6920], [-1, [-317, 35, 20.3, 6.9], 0.1, 1.4, 6931], [-2, [-640, 70, 15.9, 6.1], 0.1, 1.2, 6920], [0, [-23, 0, 17.2, 7.5], 0.1, 1.3, 6914]], "tilt_z0_t": 44.2, "z": {"move10": [[-352, -452, 11.8, 6.5], 0.1, [0.0056, 0.0119]], "tilt10": [[1, [159, -18, 9.4, 6.9], 0.1, 1.1, 7003], [-1, [-123, 12, 13.2, 6.6], 0.1, 1.0, 7004], [0, [6, 0, 13.5, 7.5], 0.4, 1.3, 7017]], "move-10": [[716, 904, 8.8, 6.7], 0.1, [0.0059, 0.0121]], "tilt-10": [[1, [517, -59, 25.6, 7.0], 0.1, 1.2, 6812], [-1, [-452, 47, 23.8, 6.4], 0.1, 1.3, 6807], [0, [0, 0, 40.9, 6.9], 0.1, 1.1, 6801]]}, "z_t": 58.1, "total_s": 58.1}
images in order (true values from the twin, which the skill cannot see):
  {"eucentricZ_um": -18.421, "defocus_nm": -13420.954, "beamShift": 0.977, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 591.3, "contrast": 0.1206}
  {"eucentricZ_um": -18.421, "defocus_nm": -13420.956, "beamShift": 0.977, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 47934.1, "contrast": 1.0709}
  {"eucentricZ_um": -18.421, "defocus_nm": -13420.965, "beamShift": 0.977, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 36815.8, "contrast": 0.5505}
  {"eucentricZ_um": -18.421, "defocus_nm": -13420.973, "beamShift": 0.977, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 14206.5, "contrast": 0.0233}
  {"eucentricZ_um": -18.421, "defocus_nm": -13420.987, "beamShift": 0.977, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 2197.8, "contrast": 0.0627}
  {"eucentricZ_um": -18.421, "defocus_nm": -13420.998, "beamShift": 0.977, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 47977.0, "contrast": 1.0709}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.007, "beamShift": 1.149, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 47803.1, "contrast": 1.0709}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.0, "beamShift": 0.882, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 50195.1, "contrast": 1.0229}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.009, "beamShift": 0.638, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 50803.3, "contrast": 1.008}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.021, "beamShift": 0.638, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 30423.1, "contrast": 0.1521}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.035, "beamShift": 0.638, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 44255.9, "contrast": 0.411}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.041, "beamShift": 0.638, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 50789.4, "contrast": 1.008}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.044, "beamShift": 0.638, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 50789.6, "contrast": 2.2108}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.062, "beamShift": 0.638, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 18279.8, "contrast": 10.1178}
  {"eucentricZ_um": -18.421, "defocus_nm": -13421.059, "beamShift": 0.638, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 4284.3, "contrast": 0.0422}
  {"eucentricZ_um": -18.421, "defocus_nm": -33424.047, "beamShift": 0.638, "size": 512, "lens_nm": -15000, "stage_xy_um": [-0.95, -0.79], "mean": 4153.1, "contrast": 0.0487}
  {"eucentricZ_um": -18.421, "defocus_nm": -23418.059, "beamShift": 0.638, "size": 512, "lens_nm": -5000, "stage_xy_um": [-0.95, -0.79], "mean": 4221.7, "contrast": 0.0436}
  {"eucentricZ_um": -18.421, "defocus_nm": -18418.063, "beamShift": 0.638, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 4250.3, "contrast": 0.0454}
  {"eucentricZ_um": -18.421, "defocus_nm": -15418.076, "beamShift": 0.638, "size": 512, "lens_nm": 3000, "stage_xy_um": [-0.95, -0.79], "mean": 4271.1, "contrast": 0.0397}
  {"eucentricZ_um": -18.421, "defocus_nm": -13418.074, "beamShift": 0.638, "size": 512, "lens_nm": 5000, "stage_xy_um": [-0.95, -0.79], "mean": 4284.9, "contrast": 0.0402}
  {"eucentricZ_um": -18.421, "defocus_nm": -11418.084, "beamShift": 0.638, "size": 512, "lens_nm": 7000, "stage_xy_um": [-0.95, -0.79], "mean": 4296.6, "contrast": 0.0375}
  {"eucentricZ_um": -18.421, "defocus_nm": -8418.076, "beamShift": 0.638, "size": 512, "lens_nm": 10000, "stage_xy_um": [-0.95, -0.79], "mean": 4322.0, "contrast": 0.0378}
  {"eucentricZ_um": -18.421, "defocus_nm": -3418.072, "beamShift": 0.638, "size": 512, "lens_nm": 15000, "stage_xy_um": [-0.95, -0.79], "mean": 4365.2, "contrast": 0.0367}
  {"eucentricZ_um": -18.421, "defocus_nm": 6581.909, "beamShift": 0.638, "size": 512, "lens_nm": 25000, "stage_xy_um": [-0.95, -0.79], "mean": 4431.6, "contrast": 0.0367}
  {"eucentricZ_um": -18.421, "defocus_nm": -33424.086, "beamShift": 0.638, "size": 512, "lens_nm": -15000, "stage_xy_um": [-0.95, -0.79], "mean": 6904.7, "contrast": 0.0406}
  {"eucentricZ_um": -18.421, "defocus_nm": -33424.098, "beamShift": 0.638, "size": 512, "lens_nm": -15000, "stage_xy_um": [-0.95, -0.79], "mean": 6901.8, "contrast": 0.0412}
  {"eucentricZ_um": -18.421, "defocus_nm": -33424.103, "beamShift": 0.638, "size": 512, "lens_nm": -15000, "stage_xy_um": [-0.95, -0.79], "mean": 6900.0, "contrast": 0.0484}
  {"eucentricZ_um": -18.421, "defocus_nm": -33424.108, "beamShift": 0.638, "size": 512, "lens_nm": -15000, "stage_xy_um": [-0.95, -0.79], "mean": 6901.1, "contrast": 0.0396}
  {"eucentricZ_um": -18.421, "defocus_nm": -33424.104, "beamShift": 0.638, "size": 512, "lens_nm": -15000, "stage_xy_um": [-0.95, -0.79], "mean": 6907.9, "contrast": 0.044}
  {"eucentricZ_um": -18.421, "defocus_nm": -33424.091, "beamShift": 0.638, "size": 512, "lens_nm": -15000, "stage_xy_um": [-0.95, -0.79], "mean": 6920.3, "contrast": 0.0432}

# Your latest version (v02)
```python
SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Centre and spread the beam, then null the image shift between symmetric "
                        "alpha tilts of growing size by moving Z; sign of Z checked at run time.",
         "parameters": {}}

import math
import time
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    log = []
    opt = m.optics
    defl = opt.deflectors
    stage = m.specimen.stage

    def grab(exp):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exp)
        return (np.asarray(r.data, dtype=float),
                float(r.metadata.binary_result.pixel_size.x) * 1e9)

    vals = list(opt.magnification.available_values)
    noms = [float(v.nominal) for v in vals]
    mag0 = float(opt.magnification.value.nominal)

    def setmag(target):
        i = int(np.argmin([abs(math.log(max(n, 1.0) / target)) for n in noms]))
        opt.magnification.value = vals[i]

    p0 = stage.position
    x0, y0, z0, a0 = float(p0.x), float(p0.y), float(p0.z), float(p0.a)
    d0 = float(opt.focusing.tem.defocus)
    i0 = float(opt.intensity)
    b = defl.beam_shift
    bs0 = (float(b.x), float(b.y))

    # ---------------------------------------------------------- illumination
    def look():
        """Beam at low magnification: (visible, width, centre in nm)."""
        a, px = grab(0.1)
        s = ndi.gaussian_filter(a, 3)
        hi = float(np.percentile(s, 99.9))
        if hi < 40:
            return False, 0.0, np.zeros(2)
        mask = s > 0.4 * hi
        yy, xx = np.nonzero(mask)
        n = a.shape[0]
        c = np.array([xx.mean() - n / 2, yy.mean() - n / 2]) * px
        return True, math.sqrt(float(mask.mean())), c

    state = {"J": np.array([[1.0, 0.0], [0.0, -1.0]])}

    def shift_beam(v_nm):
        q = defl.beam_shift
        defl.beam_shift = Point(float(q.x) + float(v_nm[0]) * 1e-9,
                                float(q.y) + float(v_nm[1]) * 1e-9)

    def centre(cur, tol, tries=3):
        measured = False
        for _ in range(tries):
            vis, w, c = cur
            r = float(np.hypot(c[0], c[1]))
            if not vis or r < tol:
                break
            d = -np.linalg.solve(state["J"], c)
            shift_beam(d)
            new = look()
            if new[0] and np.hypot(new[2][0], new[2][1]) < 0.6 * r:
                cur = new
                continue
            shift_beam(-d)
            if measured:
                break
            measured = True
            cols = []
            for e in (np.array([500.0, 0.0]), np.array([0.0, 500.0])):
                shift_beam(e)
                t = look()
                shift_beam(-e)
                cols.append((t[2] - c) / 500.0)
            J = np.array(cols).T
            if abs(np.linalg.det(J)) < 0.1:
                break
            state["J"] = J
        return cur

    def set_c2(v):
        v = min(1.0, max(0.0, v))
        opt.intensity = v
        return v

    def illuminate():
        setmag(7300)
        c2 = i0
        cur = look()
        if not cur[0]:
            for dv in (-0.1, 0.1, -0.2, 0.2):
                c2 = set_c2(i0 + dv)
                cur = look()
                if cur[0]:
                    break
            if not cur[0]:
                return False
        cur = centre(cur, 400.0)
        goal = 0.88
        direction = -1.0
        if cur[1] < 0.8:
            step = -0.08
            flipped = False
            for _ in range(7):
                old_w, old_c = cur[1], c2
                c2 = set_c2(c2 + step)
                new = look()
                dv = c2 - old_c
                if abs(dv) < 1e-6:
                    break
                if (not new[0] or new[1] <= old_w) and not flipped:
                    flipped = True          # wrong side of the crossover
                    c2 = set_c2(old_c)
                    step = -step
                    continue
                cur = new
                if cur[1] < 0.75:
                    cur = centre(cur, 400.0, 2)
                direction = 1.0 if dv > 0 else -1.0
                if cur[1] >= 0.8:
                    break
                slope = max((new[1] - old_w) / abs(dv), 1.0)
                step = direction * min(0.12, max(0.015, (goal - cur[1]) / slope))
        cur = centre(cur, 500.0, 2)
        setmag(20000)
        for _ in range(5):
            a, _px = grab(0.2)
            s = ndi.gaussian_filter(a, 5)
            med = float(np.median(s))
            flat = float(s.min()) / max(med, 1e-9)
            log.append(["light", round(c2, 3), round(med), round(flat, 2)])
            if med > 100 and flat > 0.7:
                return True
            c2 = set_c2(c2 + direction * 0.04)
        return med > 100

    # ---------------------------------------------------------- image shift
    def prep(a):
        s = ndi.gaussian_filter(a, 5)
        ok = s > 0.7 * np.median(s)
        if ok.all():
            w = np.ones_like(a)
        else:
            w = np.clip((ndi.distance_transform_edt(ok) - 50) / 15.0, 0, 1)
        bg = np.maximum(ndi.gaussian_filter(a, 15), 1.0)
        d = ndi.gaussian_filter(a, 1.5) / bg - 1.0
        sel = w > 0.5
        if sel.sum() < 20000:
            return None, 0.0
        d = d - d[sel].mean()
        sd = float(d[sel].std())
        d = np.clip(d, -6 * sd, 6 * sd) * w
        return d, sd

    def corr(a1, a2, px):
        A, _s = prep(a1)
        B, _s = prep(a2)
        if A is None or B is None:
            return None
        n = A.shape[0]
        F = np.conj(np.fft.rfft2(A, (2 * n, 2 * n))) * np.fft.rfft2(B, (2 * n, 2 * n))
        c = ndi.gaussian_filter(np.fft.fftshift(np.fft.irfft2(F, (2 * n, 2 * n))), 1)
        iy, ix = np.unravel_index(int(np.argmax(c)), c.shape)
        pk = float(c[iy, ix])
        sd = float(c.std()) + 1e-30
        c2 = c.copy()
        c2[max(0, iy - 15):iy + 16, max(0, ix - 15):ix + 16] = -1e30
        second = float(c2.max())
        good = pk > 7.5 * sd and pk > 1.3 * second
        return np.array([ix - n, iy - n], float) * px, good, pk / sd, second / sd

    def pick_focus(amp):
        """Particles need a large defocus here; take the side with more contrast."""
        best = None
        for s in (-1, 1):
            v = d0 + s * amp * 1e-6
            try:
                opt.focusing.tem.defocus = v
            except Exception:
                continue
            a, _px = grab(0.5)
            c = prep(a)[1]
            if best is None or c > best[0]:
                best = (c, v)
        if best is not None:
            opt.focusing.tem.defocus = best[1]
            log.append(["focus", round(best[1] * 1e6, 1), round(best[0], 4)])

    axis = {"u": np.array([0.995, -0.1]), "g": 1.0}

    def measure(deg, exp):
        """Z move (um) that would null the tilt shift, or None without a signal."""
        al = math.radians(deg)
        stage.absolute_move(StagePosition(a=-al))
        a1, px = grab(exp)
        stage.absolute_move(StagePosition(a=al))
        a2, px = grab(exp)
        r = corr(a1, a2, px)
        if r is None:
            return None
        S, good, pk, sec = r
        log.append(["tilt", deg, [round(float(S[0])), round(float(S[1]))],
                    round(pk, 1), round(sec, 1)])
        if not good:
            return None
        size = float(np.hypot(S[0], S[1]))
        sgn = 1.0 if float(np.dot(S, axis["u"])) >= 0 else -1.0
        if size > 150:
            axis["u"] = sgn * S / size
        return axis["g"] * sgn * size / (2 * math.sin(al)) * 1e-3

    # ---------------------------------------------------------- main loop
    verified = False
    residual = None
    responded = False
    error = None
    try:
        lit = illuminate()
        if lit:
            z = z0
            angles = (0.5, 4.0, 12.0)
            tol = (3.0, 0.6, 0.4)
            level = 0
            last = None          # (need before the move, move), um
            fails = 0
            exp = 0.5
            pick_focus(35.0)
            while time.time() - t0 < 140 and fails < 8:
                need = measure(angles[level], exp)
                if need is None:
                    fails += 1
                    if level > 0:
                        level -= 1
                        continue
                    # new area, other defocus, more dose
                    k = fails
                    stage.absolute_move(StagePosition(
                        x=x0 + 1.2e-6 * math.cos(2.4 * k) * math.sqrt(k),
                        y=y0 + 1.2e-6 * math.sin(2.4 * k) * math.sqrt(k)))
                    exp = 1.0
                    pick_focus(35.0 if k % 2 == 0 else 55.0)
                    continue
                if last is not None and abs(last[1]) > 1.0:
                    change = last[0] - need
                    lim = 0.3 * abs(last[1]) + tol[level]
                    dplus = abs(change - last[1])
                    dminus = abs(change + last[1])
                    if dplus <= lim and dplus <= dminus:
                        responded = True
                    elif dminus <= lim:
                        axis["g"] = -axis["g"]
                        need = -need
                        responded = True
                    else:
                        # pattern does not follow the specimen: do not trust it
                        fails += 1
                        log.append(["inconsistent", round(last[0], 2),
                                    round(last[1], 2), round(need, 2)])
                        last = None
                        responded = False
                        if level > 0:
                            level = 0
                        else:
                            stage.absolute_move(StagePosition(
                                x=x0 + 1.5e-6 * math.cos(2.4 * fails),
                                y=y0 + 1.5e-6 * math.sin(2.4 * fails)))
                            pick_focus(45.0)
                        continue
                residual = need
                if level == 2 and abs(need) < 0.2:
                    if responded:
                        verified = True
                        break
                    dz = 4.0             # nothing has moved yet: test the Z response
                    level = 1
                else:
                    dz = need
                    if level == 0:
                        level = 0 if abs(need) > 55 else 1
                    elif level == 1:
                        level = 2 if abs(need) < 8 else 1
                znew = z + dz * 1e-6
                if abs(znew - z0) > 200e-6:
                    fails += 1
                    last = None
                    level = 0
                    continue
                stage.absolute_move(StagePosition(z=znew))
                z = znew
                last = (need, dz)
                log.append(["z", round(z * 1e6, 3)])
                if abs(dz) > 8:
                    pick_focus(35.0)     # the height change also changed the defocus
        else:
            error = "no usable illumination"
    except Exception as e:
        error = repr(e)[:200]

    # ---------------------------------------------------------- leave it tidy
    def safe(fn):
        try:
            fn()
        except Exception as e:
            log.append(["restore", repr(e)[:80]])

    safe(lambda: stage.absolute_move(StagePosition(a=a0)))
    safe(lambda: setattr(opt.focusing.tem, "defocus", d0))
    if not verified:
        safe(lambda: stage.absolute_move(StagePosition(x=x0, y=y0, z=z0)))
        safe(lambda: setattr(opt, "intensity", i0))
        safe(lambda: setattr(defl, "beam_shift", Point(bs0[0], bs0[1])))
    safe(lambda: setmag(mag0))

    return {"verified": bool(verified),
            "z_um": float(stage.position.z) * 1e6,
            "residual_um": None if residual is None else round(float(residual), 3),
            "z_response_seen": bool(responded),
            "error": error,
            "time_s": round(time.time() - t0, 1),
            "log": log}

```

# Evidence
Not run, the rule checker refused it:
line 318: setattr is not allowed
line 321: setattr is not allowed
line 322: setattr is not allowed

Find the cause of the failures in the evidence, then write the repaired complete file.

# Budget
Replies left, including this one: 4. Experiments you may still run: 1.