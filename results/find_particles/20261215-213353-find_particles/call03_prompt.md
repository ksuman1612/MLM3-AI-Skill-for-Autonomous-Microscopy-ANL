# Task
name: find_particles
goal: 'Find every particle whose equivalent diameter lies in size_nm [min, max] and whose aspect ratio (length /
  diameter) lies in aspect [min, max], within a 6 x 6 um box centred on the start position, in a powder of MgO cubes,
  Au spheres and ZnO needles. Return {''positions_nm'': [[x, y], ...]} in specimen coordinates (nm).'
success: F1 >= 0.6, a match being within half a particle size + 5 nm
parameters:
  size_nm: '[min, max]'
  aspect: '[min, max]'
time_limit_s: 400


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
SKILL = {"name": "find_particles", "task": "find_particles", "instrument": "TEM",
         "description": "Measure start state, contrast vs defocus, stage matrix, drift and particle appearance",
         "parameters": {}}

import time
import math
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    out = {"params": str(params)[:200], "log": []}
    foc = m.optics.focusing.tem

    def grab(size=512, exp=0.5):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        d = np.asarray(r.data, dtype=float)
        return d, r.metadata.binary_result.pixel_size.x * 1e9, time.time() - t

    def flat(d):
        s = d.shape[0] / 12.0
        b = ndi.gaussian_filter(d, s)
        return d / np.maximum(b, 1.0) - 1.0

    def stats(d):
        n = d.shape[0]
        f = ndi.gaussian_filter(flat(d), 1.0)
        c = f[n // 6:-n // 6, n // 6:-n // 6]
        return [round(float(d.mean()), 1), round(float(c.std()), 4),
                round(float(np.percentile(c, 1)), 3), round(float(np.percentile(c, 99)), 3)]

    def setmag(target):
        v = list(m.optics.magnification.available_values)
        i = int(np.argmin([abs(math.log(x.nominal / target)) for x in v]))
        m.optics.magnification.value = v[i]
        return v[i].nominal

    def shift(a, b):
        n = a.shape[0]
        w = np.outer(np.hanning(n), np.hanning(n))
        fa = np.fft.fft2(ndi.gaussian_filter(flat(a), 1.5) * w)
        fb = np.fft.fft2(ndi.gaussian_filter(flat(b), 1.5) * w)
        c = np.real(np.fft.ifft2(fb * np.conj(fa)))
        k = np.unravel_index(np.argmax(c), c.shape)
        dy, dx = [int(q) if q < n // 2 else int(q) - n for q in k]
        return [dx, dy, round(float(c.max() / c.std()), 1)]

    def blobs(d, px, top=14):
        f = ndi.gaussian_filter(flat(d), 1.0)
        med = np.median(f)
        sg = 1.4826 * np.median(np.abs(f - med))
        mask = ndi.binary_fill_holes(f < med - 5 * sg)
        lab, n = ndi.label(mask)
        res = []
        for i, sl in enumerate(ndi.find_objects(lab)):
            q = lab[sl] == i + 1
            a = int(q.sum())
            if a < 12:
                continue
            yy, xx = np.nonzero(q)
            ev = np.linalg.eigvalsh(np.cov(np.vstack([xx, yy])) + np.eye(2) / 12.0)
            res.append([int(xx.mean() + sl[1].start), int(yy.mean() + sl[0].start),
                        round(2 * math.sqrt(a / math.pi) * px, 1),
                        round(math.sqrt(ev[1] / ev[0]), 2),
                        round(float(f[sl][q].mean()), 3)])
        res.sort(key=lambda r: -r[2])
        return {"n": len(res), "sig": round(float(sg), 4), "xy_d_asp_c": res[:top]}

    def pos():
        p = m.specimen.stage.position
        return [round(p.x * 1e9, 1), round(p.y * 1e9, 1)]

    p0 = m.specimen.stage.position
    x0, y0 = p0.x, p0.y
    d0 = foc.defocus
    bs = m.optics.deflectors.beam_shift
    cs = m.optics.stigmators.condenser_stigmator
    out["start"] = {"pos": pos(), "z": p0.z, "a": p0.a, "defocus": d0,
                    "mag": m.optics.magnification.value.nominal,
                    "HT": m.optics.acceleration_voltage.value,
                    "C2": m.optics.intensity, "bs": [bs.x, bs.y], "cs": [cs.x, cs.y]}
    out["mags"] = [int(v.nominal) for v in m.optics.magnification.available_values]

    try:
        d, px, dt = grab()
        out["start_img"] = [round(px, 3), round(dt, 2)] + stats(d)

        # illumination at 20 kx, start focus
        out["mag20"] = setmag(20000)
        d, px, dt = grab()
        g = d[:510, :510].reshape(6, 85, 6, 85).mean(axis=(1, 3))
        out["grid20"] = np.round(g).astype(int).tolist()
        out["px20"] = round(px, 3)

        # defocus series at 50 kx
        out["mag50"] = setmag(50000)
        ser = []
        for k in (-8, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 8):
            foc.defocus = d0 + k * 1e-6
            d, px, dt = grab()
            ser.append([k] + stats(d))
        out["px50"] = round(px, 3)
        out["focus50"] = ser
        best = max(ser, key=lambda r: r[2])[0]
        foc.defocus = d0 + best * 1e-6
        out["best_um"] = best

        # exposure / size timing
        tm = []
        for size, exp in ((512, 0.1), (512, 1.0), (1024, 0.5), (2048, 0.5)):
            d, px, dt = grab(size, exp)
            tm.append([size, exp, round(dt, 2)] + stats(d))
        out["timing"] = tm

        # stage response and drift, 50 kx then 20 kx
        for name, mag, step in (("50", 50000, 250e-9), ("20", 20000, 600e-9)):
            setmag(mag)
            seq = []
            a, px, dt = grab(512, 1.0)
            ta = time.time()
            for dx, dy in ((0, 0), (step, 0), (0, 0), (0, step), (0, 0)):
                t1 = time.time()
                m.specimen.stage.absolute_move(StagePosition(x=x0 + dx, y=y0 + dy))
                mv = time.time() - t1
                b, px, dt = grab(512, 1.0)
                seq.append([round(dx * 1e9), round(dy * 1e9)] + shift(a, b)
                           + [round(mv, 2), round(time.time() - ta, 1)] + pos())
            out["stage" + name] = seq

        # visibility at 20 kx with strong defocus
        vis = []
        for k in (-6, -3, 0, 3, 6):
            foc.defocus = d0 + (best + k) * 1e-6
            d, px, dt = grab(1024, 1.0)
            b = blobs(d, px, 3)
            vis.append([best + k] + stats(d) + [b["n"], b["sig"]])
        out["vis20"] = vis

        # appearance at 50 kx
        setmag(50000)
        foc.defocus = d0 + best * 1e-6
        d, px, dt = grab(1024, 1.0)
        out["blobs50"] = blobs(d, px)
        f = flat(d)[:1008, :1008].reshape(56, 18, 56, 18).mean(axis=(1, 3))
        lo, hi = np.percentile(f, [0.5, 99.5])
        q = np.clip((f - lo) / max(hi - lo, 1e-9) * 15.99, 0, 15).astype(int)
        out["pic_range"] = [round(float(lo), 3), round(float(hi), 3)]
        out["pic50"] = "/".join("".join("0123456789abcdef"[v] for v in row) for row in q)
    except Exception as e:
        out["error"] = repr(e)[:300]
    finally:
        foc.defocus = d0
        m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
    out["total_s"] = round(time.time() - t0, 1)
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 71.5 s, score 0.000
seed 1: FAIL, 75.9 s, 37 images, check {"true": 209, "found": 0, "matched": 0, "f1": 0.0}
seed 2: FAIL, 67.1 s, 37 images, check {"true": 437, "found": 0, "matched": 0, "f1": 0.0}

--- seed 1 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.024234227946212824}
returned: {"params": "{'size_nm': [10.0, 30.0], 'aspect': [3.0, 50.0]}", "log": [], "start": {"pos": [47.3, 1801.9], "z": 0.0, "a": 0.0, "defocus": 0.0, "mag": 20000.0, "HT": 300000.0, "C2": 0.457138, "bs": [0.0, 0.0], "cs": [0.0, 0.0]}, "mags": [8300, 11000, 14000, 17500, 21500, 28500, 36000, 46000, 59000, 74000, 94000, 120000, 150000, 190000, 245000, 320000, 410000, 530000, 660000, 830000, 1050000, 1350000, 1700000, 2100000, 2700000, 2950000, 2300000, 1800000, 1450000, 1150000, 870000, 690000, 540000, 420000, 340000, 275000, 215000, 160000, 125000, 98000, 77000, 62000, 50000, 20000, 15000, 7300], "start_img": [5.872, 1.43, 227593.6, 0.7073, -1.0, 1.221], "mag20": 20000.0, "grid20": [[3, 3, 3, 3, 3, 3], [3, 3, 3, 3, 3, 3], [3, 27467, 1409521, 1618360, 127150, 3], [3, 158732, 2008056, 2000146, 241227, 3], [3, 3, 349705, 317265, 3, 3], [3, 3, 3, 3, 3, 3]], "px20": 5.872, "mag50": 50000.0, "px50": 2.307, "focus50": [[-8, 276498.3, 0.1443, -0.155, 0.677], [-6, 278789.1, 0.1594, -0.155, 0.717], [-4, 281088.3, 0.176, -0.566, 0.756], [-3, 282090.0, 0.1848, -0.929, 0.772], [-2, 283082.2, 0.194, -0.994, 0.791], [-1, 284029.6, 0.2034, -0.999, 0.805], [0, 284834.4, 0.2131, -1.0, 0.816], [1, 285523.5, 0.2231, -1.0, 0.829], [2, 286083.4, 0.2333, -1.0, 0.841], [3, 286628.7, 0.2437, -1.0, 0.851], [4, 287145.9, 0.2544, -1.0, 0.862], [6, 288034.8, 0.2763, -1.0, 0.88], [8, 288738.4, 0.299, -1.0, 0.9]], "best_um": 8, "timing": [[512, 0.1, 0.61, 57866.8, 0.301, -1.0, 0.904], [512, 1.0, 0.56, 578615.4, 0.301, -1.0, 0.905], [1024, 0.5, 3.85, 72317.6, 0.3091, -1.0, 0.922], [2048, 0.5, 17.06, 18062.5, 0.3147, -1.0, 0.931]], "stage50": [[0, 0, 0, 0, 10.7, 0.03, 0.7, 47.3, 1801.9], [250, 0, 0, 0, 10.4, 0.06, 1.6, 283.6, 1801.9], [0, 0, 0, 0, 10.4, 0.05, 2.4, 60.7, 1801.9], [0, 250, 0, 0, 10.4, 0.06, 3.3, 47.3, 2051.9], [0, 0, 0, 0, 10.4, 0.06, 4.2, 47.3, 1812.9]], "stage20": [[0, 0, 0, 0, 8.7, 0.06, 1.0, 47.3, 1801.9], [600, 0, 0, 0, 8.7, 0.09, 2.1, 634.9, 1801.9], [0, 0, 0, 0, 8.7, 0.05, 3.2, 58.2, 1801.9], [0, 600, 0, 0, 8.7, 0.07, 4.3, 47.3, 2389.9], [0, 0, 0, 0, 8.7, 0.06, 5.3, 47.3, 1809.6]], "vis20": [[2, 56135.3, 0.7114, -1.0, 1.277, 0, 0.007], [5, 53351.4, 0.7069, -1.0, 1.289, 0, 0.0079], [8, 50642.2, 0.7021, -1.0, 1.302, 0, 0.0089], [11, 48002.8, 0.6972, -1.0, 1.316, 0, 0.01], [14, 45435.9, 0.6922, -1.0, 1.332, 0, 0.0113]], "blobs50": {"n": 0, "sig": 0.5576, "xy_d_asp_c": []}, "pic_range": [-1.0, 0.867], "pic50": "10000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000245677653100000000000000000000/000000000000000000000037beffffffffffea610000000000000000/000000000000000000028dfffeeeddddddeeefffb500000000000000/000000000000000002afffedddccccccccccddeeffd5000000000000/00000000000000019ffeddcccbbbbbbbbbbbbccddeffc20000000000/000000000000005efeddcbbbbaaaaaaaaaaaabbbccdeff6000000000/00000000000009ffedcbbbaaaa999999999aaaaabbbdeff900000000/000000000001cfedcbbaaaa999999988999999aaabbbcdefa0000000/00000000002dfedcbbaaa999999998a99999999999abbcdefa000000/0000000002dfedcbaaa99999998888988889999999aaabcdef700000/000000001dfeccbaa999999888888888888888999999aabcdef40000/00000000afecbbaa99999888888888888888888899999aabcdfd1000/00000007fedcbaa9999888888888888888888888899999abbcef7000/0000002fedcbaa99998888888888888888888888888999aabcdee100/000000bfdcbaa9999888888888888888888888888889999aabcde700/000004fedbba999988888888888888888888888888988999abbcdc00/00000cfdcbaa999888888888888879888888888888889999aabcdd30/00003fecbaa99988888888888888888888888888888888999aabcd60/00009fdcba999988888888888888888888888888888888999aabcc90/0000dedbaa9998888888888888888888887788888888889999abbcb0/0003fdcba99998888888888888888888888888888888888999aabcc1/0007edcba99988888888888888888888888888888888888999aabbc2/000aedbaa99988888888888888888888888888888888888999aabbc3/000cecbaa99988888888888888888888888888888888888999aabbc3/000ddcbaa99988888888888888888888888888888888888999aabbc2/001ddcbaa99988888888888888888888888888888888888999aabbc1/001ddcbaa99988888888888888888888888888888888889999aabcb1/001ddcbaa99988778888888888888888888888888888888999abbca0/000ddcbaa9998787788888888888888888888888888888999aabcd80/000cecbaa9998877778888888888888888888888888888999abbcd50/000aedbba999877778898888888888888888888888888999aabcdd10/0008edcba999988788888888888888888888888888889999abbcea00/0004fdcbaa9999888888888888888888888888888888999aabcde500/0001eedbba9999888888888888888888888888888889999abcded000/0000afdcbaa99988888888888888888888888888889999aabcdf6000/00003fedbba9999888888888888888888888888889999aabcdfc0000/00000cfdcbaa99998888888888888888888888889999aabcdef40000/000004fedcbaa999989888888888888888888889999aabbcef800000/000000afecbbaa9998888888888888888888889999aabbcefc000000/0000001efdcbbaa99998888888888888888899999aabbcdfd1000000/00000003ffdcbbaa999988888888888888899999aabbcdfe20000000/000000005ffdcbbaa999988888888888889999aaabbcefe200000000/0000000006fedcbbaa9999888888888889999aaabccefc2000000000/00000000004eedcbbaa99998888888889999aaabcdef900000000000/000000000002bedcbaa99999888888899999aabcced5000000000000/00000000000007cdcbaa999988888889999aabccd710000000000000/0000000000000017bbaa99999888889999aabbb71000000000000000/0000000000000000159aa9999888889999aa84100000000000000000", "total_s": 75.9}
parameters: {"size_nm": [10.0, 30.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [47, 1802], "true_count": 209, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[238, 1876, 18.9, 5.0], [217, 1916, 24.1, 5.0], [188, 1632, 29.4, 5.0], [-146, 1910, 29.0, 5.0], [313, 1613, 19.1, 5.0], [442, 1963, 25.4, 5.0], [-246, 1463, 27.9, 5.0], [-414, 1808, 27.1, 5.0], [-23, 2266, 24.5, 5.0], [-511, 1850, 24.4, 5.0], [-367, 1355, 27.8, 5.0], [119, 2441, 23.0, 5.0], [740, 1777, 17.7, 5.0], [-210, 2469, 20.9, 5.0]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 0.029, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 227593.6, "contrast": 2.8055}
  {"beamShift": 0.031, "defocus_nm": 0.036, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 227592.4, "contrast": 2.8055}
  {"beamShift": 0.031, "defocus_nm": -8002.951, "size": 512, "lens_nm": -8000, "stage_xy_um": [0.05, 1.8], "mean": 276498.3, "contrast": 0.5379}
  {"beamShift": 0.031, "defocus_nm": -5996.948, "size": 512, "lens_nm": -6000, "stage_xy_um": [0.05, 1.8], "mean": 278789.1, "contrast": 0.5627}
  {"beamShift": 0.031, "defocus_nm": -3996.944, "size": 512, "lens_nm": -4000, "stage_xy_um": [0.05, 1.8], "mean": 281088.3, "contrast": 0.5893}
  {"beamShift": 0.031, "defocus_nm": -2996.954, "size": 512, "lens_nm": -3000, "stage_xy_um": [0.05, 1.8], "mean": 282090.0, "contrast": 0.6035}
  {"beamShift": 0.031, "defocus_nm": -1996.955, "size": 512, "lens_nm": -2000, "stage_xy_um": [0.05, 1.8], "mean": 283082.2, "contrast": 0.618}
  {"beamShift": 0.031, "defocus_nm": -996.955, "size": 512, "lens_nm": -1000, "stage_xy_um": [0.05, 1.8], "mean": 284029.6, "contrast": 0.6329}
  {"beamShift": 0.031, "defocus_nm": 3.044, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 284834.4, "contrast": 0.6482}
  {"beamShift": 0.031, "defocus_nm": 1003.04, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.05, 1.8], "mean": 285523.5, "contrast": 0.664}
  {"beamShift": 0.031, "defocus_nm": 2003.048, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 286083.4, "contrast": 0.6805}
  {"beamShift": 0.031, "defocus_nm": 3003.046, "size": 512, "lens_nm": 3000, "stage_xy_um": [0.05, 1.8], "mean": 286628.7, "contrast": 0.6974}
  {"beamShift": 0.031, "defocus_nm": 4003.033, "size": 512, "lens_nm": 4000, "stage_xy_um": [0.05, 1.8], "mean": 287145.9, "contrast": 0.7145}
  {"beamShift": 0.031, "defocus_nm": 6003.033, "size": 512, "lens_nm": 6000, "stage_xy_um": [0.05, 1.8], "mean": 288034.8, "contrast": 0.7493}
  {"beamShift": 0.031, "defocus_nm": 8003.036, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 288738.4, "contrast": 0.7853}
  {"beamShift": 0.031, "defocus_nm": 8003.033, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 57866.8, "contrast": 0.7868}
  {"beamShift": 0.031, "defocus_nm": 8003.04, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 578615.4, "contrast": 0.7866}
  {"beamShift": 0.031, "defocus_nm": 8003.041, "size": 1024, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 72317.6, "contrast": 0.7915}
  {"beamShift": 0.031, "defocus_nm": 8002.984, "size": 2048, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 18062.5, "contrast": 0.7958}
  {"beamShift": 0.031, "defocus_nm": 8002.984, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 578960.5, "contrast": 0.7866}
  {"beamShift": 0.031, "defocus_nm": 8002.979, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 578962.7, "contrast": 0.7867}
  {"beamShift": 0.031, "defocus_nm": 8002.968, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.28, 1.8], "mean": 578012.8, "contrast": 0.7852}
  {"beamShift": 0.031, "defocus_nm": 8002.979, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.06, 1.8], "mean": 577851.6, "contrast": 0.7853}
  {"beamShift": 0.031, "defocus_nm": 8002.967, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 2.05], "mean": 577607.9, "contrast": 0.7849}
  {"beamShift": 0.031, "defocus_nm": 8002.954, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 1.81], "mean": 577820.9, "contrast": 0.7854}
  {"beamShift": 0.031, "defocus_nm": 8002.97, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 1.81], "mean": 202684.7, "contrast": 2.9989}
  {"beamShift": 0.031, "defocus_nm": 8002.977, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 202683.9, "contrast": 2.9989}
  {"beamShift": 0.031, "defocus_nm": 8002.981, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.63, 1.8], "mean": 202685.9, "contrast": 2.9989}
  {"beamShift": 0.031, "defocus_nm": 8002.997, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.06, 1.8], "mean": 202685.9, "contrast": 2.9989}
  {"beamShift": 0.031, "defocus_nm": 8002.998, "size": 512, "lens_nm": 8000, "stage_xy_um": [0.05, 2.39], "mean": 202680.0, "contrast": 2.9989}

--- seed 2 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': -3.050702376951459}
returned: {"params": "{'size_nm': [20.0, 60.0], 'aspect': [1.0, 1.6]}", "log": [], "start": {"pos": [-953.6, -806.0], "z": 0.0, "a": 0.0, "defocus": 0.0, "mag": 20000.0, "HT": 300000.0, "C2": 0.457138, "bs": [0.0, 0.0], "cs": [0.0, 0.0]}, "mags": [8300, 11000, 14000, 17500, 21500, 28500, 36000, 46000, 59000, 74000, 94000, 120000, 150000, 190000, 245000, 320000, 410000, 530000, 660000, 830000, 1050000, 1350000, 1700000, 2100000, 2700000, 2950000, 2300000, 1800000, 1450000, 1150000, 870000, 690000, 540000, 420000, 340000, 275000, 215000, 160000, 125000, 98000, 77000, 62000, 50000, 20000, 15000, 7300], "start_img": [5.872, 1.32, 227609.3, 0.7073, -1.0, 1.221], "mag20": 20000.0, "grid20": [[3, 3, 3, 3, 3, 3], [3, 3, 3, 3, 3, 3], [3, 27473, 1409502, 1618344, 127127, 3], [3, 158748, 2008049, 2000170, 241188, 3], [3, 3, 349693, 317236, 3, 3], [3, 3, 3, 3, 3, 3]], "px20": 5.872, "mag50": 50000.0, "px50": 2.307, "focus50": [[-8, 276702.8, 0.143, -0.131, 0.675], [-6, 279302.8, 0.1585, -0.134, 0.72], [-4, 281640.5, 0.1754, -0.567, 0.759], [-3, 282700.3, 0.1842, -0.929, 0.774], [-2, 283692.3, 0.1935, -0.993, 0.79], [-1, 284616.0, 0.2029, -0.999, 0.804], [0, 285424.0, 0.2126, -1.0, 0.817], [1, 286150.0, 0.2226, -1.0, 0.828], [2, 286756.3, 0.2329, -1.0, 0.841], [3, 287311.9, 0.2433, -1.0, 0.852], [4, 287806.8, 0.2539, -1.0, 0.861], [6, 288758.3, 0.2758, -1.0, 0.878], [8, 289511.9, 0.2984, -1.0, 0.898]], "best_um": 8, "timing": [[512, 0.1, 0.49, 58038.5, 0.2993, -1.0, 0.897], [512, 1.0, 0.55, 579107.5, 0.2983, -1.0, 0.897], [1024, 0.5, 2.8, 72529.2, 0.3074, -1.0, 0.912], [2048, 0.5, 10.84, 18113.6, 0.3133, -1.0, 0.923]], "stage50": [[0, 0, 0, 0, 10.5, 0.03, 0.7, -953.6, -806.0], [250, 0, 0, 0, 10.4, 0.05, 1.5, -716.6, -806.0], [0, 0, 0, 0, 10.4, 0.07, 2.5, -943.9, -806.0], [0, 250, 0, 0, 10.4, 0.12, 3.5, -953.6, -567.6], [0, 0, 0, 0, 10.4, 0.09, 4.4, -953.6, -797.2]], "stage20": [[0, 0, 0, 0, 8.7, 0.06, 1.0, -953.6, -806.0], [600, 0, 0, 0, 8.7, 0.07, 2.1, -364.0, -806.0], [0, 0, 0, 0, 8.7, 0.08, 3.2, -940.3, -806.0], [0, 600, 0, 0, 8.7, 0.1, 4.3, -953.6, -223.0], [0, 0, 0, 0, 8.7, 0.08, 5.4, -953.6, -791.2]], "vis20": [[2, 56135.8, 0.7114, -1.0, 1.276, 0, 0.007], [5, 53351.7, 0.7069, -1.0, 1.289, 0, 0.0078], [8, 50642.0, 0.7021, -1.0, 1.302, 0, 0.0088], [11, 48004.9, 0.6972, -1.0, 1.316, 0, 0.01], [14, 45438.2, 0.6922, -1.0, 1.331, 0, 0.0113]], "blobs50": {"n": 0, "sig": 0.5551, "xy_d_asp_c": []}, "pic_range": [-1.0, 0.866], "pic50": "10000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000000000000000000000000000000000/00000000000000000000000000245677653100000000000000000000/000000000000000000000037beffffffffffea610000000000000000/000000000000000000027dfffeeeddddddeeefffb500000000000000/000000000000000002afffedddccccccccccddeeffd5000000000000/00000000000000019ffeddcccbbbbbbbbbbbbccddeffc20000000000/000000000000005efeddcbbbbaaaaaaaaaaaabbbccdeff6000000000/00000000000009ffedcbbbaaaaa99999999aaaaabbcdeff900000000/000000000001cfedcbbaaaa999999999999999aaaabbcdefa0000000/00000000002dfedcbbaaa99999999999999999999aabbcdefa000000/0000000002dfedcbaaa99999999988888889998899aaabcdef700000/000000001dfeccbaa999999888888898888888998999aabcdef40000/00000000afecbbaa99999888889988988888888889999aabcdfd1000/00000007fedcbaa9999988888888888888888888899999abbcef7000/0000002fedcbaa99998888888888888888888888889999aabcdee100/000000bfdcbaa9999888888888888888888888888889999aabcde700/000004fedbba999988888888888888888888888888888999aabcdc00/00000cfdcbaa999888888888888888888888888888888899aabcdd30/00003fecbaa99988888888888888888888888888888889999aabcd60/00009fdcba999988888888888888888888888888888889899aabcc90/0000dedbaa9998888888888888888888888888888888888999abbcb0/0003fdcbaa9998888888888888888888889888888888888999aabcc1/0007edcba99998888888888888888888888988888888888999aabcc2/000aedbaa999888888888888888888888888888888888889999abbc3/000cdcbaa99988888888888888888888888888888888888999abbbc3/000ddcaaa999888888888888888888888888888888888889999aabc2/001ddcbaa99988888888888888888888888888888888888999aabcc1/001ecbaa999988888888888888888888888888888888888999aabcb1/001ddcbaa99988888888888888888888888888888888889999abbca0/000ddcbaa9998888888888887788888888888888888888999aabcd80/000cecbaa9998888888888888888888888888888888889999abbcd50/000aecbaa999888888888888888888888888888888888999aabcdd10/0008edcba999888888888888888888888888888888889999abbcea00/0004fdcbaa9998888888888888888888888888888888999aabcde500/0001eedbaa9998888888888888888888888888888889999abcded000/00009fdcbaa99988888888888888888888888888889999aabcdf6000/00003fedbba9999888888888888888888888888889999aabcdfc0000/00000cfdcbaa99998888888888888888888888889999aabcdef40000/000004fedcbaa999988888888888888888888889999aabbdef800000/000000afecbbaa9999888888888888888888889999aabbcefc000000/0000001efdcbbaa99998888888888888888899999aabbcdfd1000000/00000003ffdcbbaa999988888888888888899999aabbcdfe20000000/000000005ffdcbbaa9998888888888888899999aabccefe200000000/0000000006fedcbbaa9999888888888889999aaabcdefc2000000000/00000000004eedcbbaa99998888888889999aaabcdef900000000000/000000000002bedcbaa99999888888999999aabcded5000000000000/00000000000007cdcbaa999988888889899aabccd710000000000000/0000000000000017bbba99999888888899aabbb71000000000000000/0000000000000000159aa9999888889999aa84100000000000000000", "total_s": 67.1}
parameters: {"size_nm": [20.0, 60.0], "aspect": [1.0, 1.6]}
true particles (the skill cannot see them): {"centre_nm": [-954, -806], "true_count": 437, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-787, -624, 33.0, 1.0], [-643, -666, 36.0, 1.0], [-1268, -943, 35.8, 1.0], [-769, -1162, 34.6, 1.0], [-549, -782, 37.4, 1.0], [-1259, -1101, 44.9, 1.0], [-865, -1271, 54.7, 1.0], [-715, -1220, 41.4, 1.0], [-852, -296, 39.5, 1.0], [-777, -1304, 26.3, 1.0], [-429, -620, 57.4, 1.0], [-634, -343, 41.6, 1.0], [-1533, -929, 44.9, 1.0], [-546, -374, 36.4, 1.0]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": -3.081, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 227609.3, "contrast": 2.8054}
  {"beamShift": 0.031, "defocus_nm": -3.08, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 227589.6, "contrast": 2.8055}
  {"beamShift": 0.031, "defocus_nm": -8003.077, "size": 512, "lens_nm": -8000, "stage_xy_um": [-0.95, -0.81], "mean": 276702.8, "contrast": 0.5377}
  {"beamShift": 0.031, "defocus_nm": -5997.079, "size": 512, "lens_nm": -6000, "stage_xy_um": [-0.95, -0.81], "mean": 279302.8, "contrast": 0.5625}
  {"beamShift": 0.031, "defocus_nm": -3997.07, "size": 512, "lens_nm": -4000, "stage_xy_um": [-0.95, -0.81], "mean": 281640.5, "contrast": 0.5892}
  {"beamShift": 0.031, "defocus_nm": -2997.064, "size": 512, "lens_nm": -3000, "stage_xy_um": [-0.95, -0.81], "mean": 282700.3, "contrast": 0.6034}
  {"beamShift": 0.031, "defocus_nm": -1997.075, "size": 512, "lens_nm": -2000, "stage_xy_um": [-0.95, -0.81], "mean": 283692.3, "contrast": 0.6179}
  {"beamShift": 0.031, "defocus_nm": -997.075, "size": 512, "lens_nm": -1000, "stage_xy_um": [-0.95, -0.81], "mean": 284616.0, "contrast": 0.6328}
  {"beamShift": 0.031, "defocus_nm": 2.936, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 285424.0, "contrast": 0.6481}
  {"beamShift": 0.031, "defocus_nm": 1002.933, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.95, -0.81], "mean": 286150.0, "contrast": 0.6639}
  {"beamShift": 0.031, "defocus_nm": 2002.939, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.81], "mean": 286756.3, "contrast": 0.6804}
  {"beamShift": 0.031, "defocus_nm": 3002.955, "size": 512, "lens_nm": 3000, "stage_xy_um": [-0.95, -0.81], "mean": 287311.9, "contrast": 0.6973}
  {"beamShift": 0.031, "defocus_nm": 4002.949, "size": 512, "lens_nm": 4000, "stage_xy_um": [-0.95, -0.81], "mean": 287806.8, "contrast": 0.7144}
  {"beamShift": 0.031, "defocus_nm": 6002.952, "size": 512, "lens_nm": 6000, "stage_xy_um": [-0.95, -0.81], "mean": 288758.3, "contrast": 0.7493}
  {"beamShift": 0.031, "defocus_nm": 8002.954, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.81], "mean": 289511.9, "contrast": 0.7852}
  {"beamShift": 0.031, "defocus_nm": 8002.94, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.81], "mean": 58038.5, "contrast": 0.7863}
  {"beamShift": 0.031, "defocus_nm": 8002.94, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.81], "mean": 579107.5, "contrast": 0.7852}
  {"beamShift": 0.031, "defocus_nm": 8002.924, "size": 1024, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.81], "mean": 72529.2, "contrast": 0.7913}
  {"beamShift": 0.031, "defocus_nm": 8002.918, "size": 2048, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.81], "mean": 18113.6, "contrast": 0.7954}
  {"beamShift": 0.031, "defocus_nm": 8002.831, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.81], "mean": 580217.5, "contrast": 0.7861}
  {"beamShift": 0.031, "defocus_nm": 8002.83, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.81], "mean": 580214.6, "contrast": 0.7861}
  {"beamShift": 0.031, "defocus_nm": 8002.837, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.72, -0.81], "mean": 578987.1, "contrast": 0.7853}
  {"beamShift": 0.031, "defocus_nm": 8002.84, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.94, -0.81], "mean": 578977.6, "contrast": 0.7852}
  {"beamShift": 0.031, "defocus_nm": 8002.833, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.57], "mean": 579003.5, "contrast": 0.7849}
  {"beamShift": 0.031, "defocus_nm": 8002.834, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.8], "mean": 579015.6, "contrast": 0.785}
  {"beamShift": 0.031, "defocus_nm": 8002.84, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.8], "mean": 202686.5, "contrast": 2.9989}
  {"beamShift": 0.031, "defocus_nm": 8002.841, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.81], "mean": 202684.6, "contrast": 2.9989}
  {"beamShift": 0.031, "defocus_nm": 8002.835, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.36, -0.81], "mean": 202683.3, "contrast": 2.9989}
  {"beamShift": 0.031, "defocus_nm": 8002.832, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.94, -0.81], "mean": 202682.1, "contrast": 2.9989}
  {"beamShift": 0.031, "defocus_nm": 8002.828, "size": 512, "lens_nm": 8000, "stage_xy_um": [-0.95, -0.22], "mean": 202680.5, "contrast": 2.9989}

# Your experiment e02
```python
SKILL = {"name": "find_particles", "task": "find_particles", "instrument": "TEM",
         "description": "Spread beam, then measure particle contrast, sizes, stage matrix and drift",
         "parameters": {}}

import time
import math
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    out = {}
    foc = m.optics.focusing.tem

    def grab(size=512, exp=0.5):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        d = np.asarray(r.data, dtype=float)
        return d, r.metadata.binary_result.pixel_size.x * 1e9, time.time() - t

    def flat(d):
        b = ndi.gaussian_filter(d, d.shape[0] / 10.0)
        return d / np.maximum(b, 1.0) - 1.0

    def setmag(target):
        v = list(m.optics.magnification.available_values)
        i = int(np.argmin([abs(math.log(x.nominal / target)) for x in v]))
        m.optics.magnification.value = v[i]
        return v[i].nominal

    def shift(a, b, px):
        n = a.shape[0]
        w = np.outer(np.hanning(n), np.hanning(n))
        fa = np.fft.fft2(ndi.gaussian_filter(flat(a), 1.0) * w)
        fb = np.fft.fft2(ndi.gaussian_filter(flat(b), 1.0) * w)
        c = np.real(np.fft.ifft2(fb * np.conj(fa)))
        k = np.unravel_index(np.argmax(c), c.shape)
        dy, dx = [int(q) if q < n // 2 else int(q) - n for q in k]
        return [round(dx * px), round(dy * px), round(float(c.max() / c.std()), 1)]

    def blobs(d, px, top=0):
        n0 = d.shape[0]
        f = ndi.gaussian_filter(flat(d), 1.0)
        med = np.median(f)
        sg = 1.4826 * np.median(np.abs(f - med))
        mask = ndi.binary_fill_holes(f < med - 5 * sg)
        lab, n = ndi.label(mask)
        res = []
        for i, sl in enumerate(ndi.find_objects(lab)):
            q = lab[sl] == i + 1
            a = int(q.sum())
            if a < 9:
                continue
            yy, xx = np.nonzero(q)
            ev = np.linalg.eigvalsh(np.cov(np.vstack([xx, yy])) + np.eye(2) / 12.0)
            res.append([round((xx.mean() + sl[1].start - (n0 - 1) / 2.0) * px),
                        round((yy.mean() + sl[0].start - (n0 - 1) / 2.0) * px),
                        round(2 * math.sqrt(a / math.pi) * px, 1),
                        round(math.sqrt(ev[1] / ev[0]), 1),
                        round(float(f[sl][q].min()), 3)])
        res.sort(key=lambda r: r[0] ** 2 + r[1] ** 2)
        s = [len(res), round(float(sg), 4), round(float(f.min()), 3), round(float(f.max()), 3)]
        return s, res[:top]

    def pos():
        p = m.specimen.stage.position
        return [round(p.x * 1e9), round(p.y * 1e9)]

    p0 = m.specimen.stage.position
    x0, y0 = p0.x, p0.y
    d0 = foc.defocus
    i0 = m.optics.intensity
    mag0 = m.optics.magnification.value
    out["start"] = [pos(), d0, i0]

    def lit():
        d, px, dt = grab(512, 0.2)
        s = ndi.gaussian_filter(d, 4)
        c = float(np.median(s[206:306, 206:306]))
        return [round(float((s > 0.3 * c).mean()), 3), round(c),
                round(float(np.percentile(s, 1)) / max(c, 1.0), 3),
                round(float(np.percentile(s, 99)) / max(c, 1.0), 3)]

    try:
        # 1. beam size against C2
        setmag(20000)
        scan = [[round(i0, 4)] + lit()]
        for k in (-0.02, 0.02):
            m.optics.intensity = min(1.0, max(0.0, i0 + k))
            scan.append([round(i0 + k, 4)] + lit())
        sgn = 1.0 if scan[2][1] > scan[1][1] else -1.0
        step = 0.04
        while step < 0.5:
            v = i0 + sgn * step
            if v <= 0.0 or v >= 1.0:
                break
            m.optics.intensity = v
            r = lit()
            scan.append([round(v, 4)] + r)
            if r[0] > 0.995 and r[2] > 0.85 and r[3] < 1.15:
                break
            step *= 1.35
        out["c2_lit_med_p1_p99"] = scan
        out["t_beam"] = round(time.time() - t0, 1)

        # 2. contrast against defocus at 50 kx: [um, n, noise, min, max]
        setmag(50000)
        ser = []
        for k in (-6, -4, -2, -1, -0.5, 0, 0.5, 1, 2, 4, 6):
            foc.defocus = d0 + k * 1e-6
            d, px, dt = grab(512, 1.0)
            ser.append([k] + blobs(d, px)[0])
        out["def50_n_sg_min_max"] = ser

        # 3. appearance at 50 kx, nm from the image centre
        app = []
        for size, k in ((512, 0), (512, -1), (512, 1), (1024, 1)):
            foc.defocus = d0 + k * 1e-6
            d, px, dt = grab(size, 1.0)
            s, b = blobs(d, px, 22)
            app.append([size, k, round(px, 3), round(dt, 2), round(time.time() - t0, 1), pos(), s, b])
        out["app50_x_y_d_asp_min"] = app

        # 4. stage matrix: [cmd, image shift nm, peak, stage reading, t]
        ref = None
        for mag, k, st in ((50000, 1, 250e-9), (36000, 2, 350e-9),
                           (28500, 2, 400e-9), (20000, 3, 600e-9)):
            nm = setmag(mag)
            foc.defocus = d0 + k * 1e-6
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            a, px, dt = grab(512, 1.0)
            if ref is None:
                ref = (a, round(time.time() - t0, 1), pos())
            rows = [pos()]
            for dx, dy in ((st, 0), (0, st), (0, 0)):
                m.specimen.stage.absolute_move(StagePosition(x=x0 + dx, y=y0 + dy))
                b, px, dt = grab(512, 1.0)
                rows.append([round(dx * 1e9), round(dy * 1e9)] + shift(a, b, px)
                            + pos() + [round(time.time() - t0, 1)])
            out["stage%d" % nm] = rows

        # 5. visibility at lower magnification: [size, um, px, dt, n, noise, min, max]
        vis = {}
        for mag in (36000, 28500, 20000):
            nm = setmag(mag)
            rows = []
            for size, k in ((512, 1), (1024, 1), (1024, 3)):
                foc.defocus = d0 + k * 1e-6
                d, px, dt = grab(size, 1.0)
                rows.append([size, k, round(px, 3), round(dt, 2)] + blobs(d, px)[0])
            vis[str(int(nm))] = rows
        out["vis"] = vis

        # 6. drift against the first 50 kx reference
        setmag(50000)
        foc.defocus = d0 + 1e-6
        dr = [["ref", ref[1], ref[2]]]
        for w in (0, 10, 10):
            time.sleep(w)
            b, px, dt = grab(512, 1.0)
            dr.append([round(time.time() - t0, 1)] + shift(ref[0], b, px) + pos())
        out["drift50"] = dr
    except Exception as e:
        out["error"] = repr(e)[:300]
    finally:
        foc.defocus = d0
        m.optics.intensity = i0
        m.optics.magnification.value = mag0
        m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
    out["total_s"] = round(time.time() - t0, 1)
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 90.8 s, score 0.000
seed 1: FAIL, 87.4 s, 51 images, check {"true": 209, "found": 0, "matched": 0, "f1": 0.0}
seed 2: FAIL, 94.2 s, 51 images, check {"true": 437, "found": 0, "matched": 0, "f1": 0.0}

--- seed 1 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.02299847910323411}
returned: {"start": [[47, 1802], 0.0, 0.457138], "c2_lit_med_p1_p99": [[0.4571, 0.115, 1060058, 0.0, 1.0], [0.4371, 0.42, 283598, 0.0, 1.001], [0.4771, 1.0, 4, 0.706, 20.81], [0.4971, 0.086, 1419006, 0.0, 1.0], [0.5111, 0.26, 459742, 0.0, 1.002], [0.53, 0.643, 183836, 0.0, 1.003], [0.5556, 0.988, 82139, 0.129, 1.003], [0.59, 1.0, 39191, 0.993, 1.004]], "t_beam": 7.1, "def50_n_sg_min_max": [[-6, 47, 0.0045, -0.291, 0.217], [-4, 47, 0.0044, -0.205, 0.137], [-2, 49, 0.0044, -0.168, 0.081], [-1, 27, 0.0043, -0.159, 0.049], [-0.5, 7, 0.0043, -0.158, 0.028], [0, 4, 0.0043, -0.157, 0.021], [0.5, 3, 0.0043, -0.157, 0.026], [1, 17, 0.0043, -0.158, 0.051], [2, 53, 0.0044, -0.158, 0.101], [4, 51, 0.0044, -0.197, 0.213], [6, 56, 0.0046, -0.255, 0.345]], "app50_x_y_d_asp_min": [[512, 0, 2.307, 0.61, 17.2, [47, 1802], [5, 0.0043, -0.16, 0.02], [[204, 152, 43.9, 1.0, -0.139], [-251, -254, 9.0, 1.0, -0.038], [-133, -338, 13.8, 3.1, -0.03], [-204, 357, 82.7, 1.0, -0.16], [23, 525, 33.4, 1.0, -0.056]]], [512, -1, 2.307, 0.58, 18.1, [47, 1802], [29, 0.0043, -0.158, 0.048], [[85, 76, 18.9, 2.7, -0.044], [121, -61, 15.2, 4.3, -0.05], [112, -87, 10.4, 4.5, -0.043], [-19, 170, 15.4, 1.1, -0.034], [-20, 210, 12.8, 1.3, -0.034], [80, 204, 12.8, 3.3, -0.053], [204, 152, 44.2, 1.1, -0.139], [-317, -36, 11.9, 6.2, -0.041], [-334, -50, 10.1, 6.8, -0.033], [322, 105, 8.6, 3.0, -0.027], [164, 306, 10.4, 1.2, -0.066], [-252, -253, 10.1, 1.1, -0.09], [347, 97, 8.2, 3.0, -0.034], [-131, -336, 21.8, 3.3, -0.055], [-110, 373, 11.6, 1.6, -0.032], [-129, 389, 14.3, 1.5, -0.037], [-204, 357, 82.9, 1.0, -0.158], [332, -264, 8.2, 3.4, -0.025], [324, -300, 8.2, 1.5, -0.025], [-253, -439, 13.0, 3.1, -0.027], [-243, -458, 8.2, 1.9, -0.024], [431, 290, 13.5, 2.5, -0.031]]], [512, 1, 2.307, 0.57, 18.9, [47, 1802], [11, 0.0043, -0.155, 0.049], [[77, 80, 7.8, 3.3, -0.034], [118, -53, 10.1, 5.9, -0.035], [114, -93, 10.7, 6.3, -0.038], [204, 153, 44.2, 1.0, -0.137], [-311, -34, 7.8, 4.2, -0.03], [-334, -57, 9.0, 4.2, -0.03], [-137, -331, 8.6, 3.0, -0.033], [-122, -339, 11.0, 5.3, -0.032], [-204, 357, 83.2, 1.0, -0.155], [23, 525, 35.2, 1.1, -0.055], [-570, -192, 15.4, 10.5, -0.04]]], [1024, 1, 1.153, 3.58, 23.6, [47, 1802], [85, 0.0088, -0.298, 0.291], [[78, 80, 10.7, 11.8, -0.121], [94, 77, 10.5, 8.9, -0.124], [100, -72, 11.6, 11.8, -0.16], [129, -64, 16.0, 2.1, -0.145], [118, -92, 10.2, 9.7, -0.093], [-7, 189, 13.5, 20.5, -0.107], [-29, 191, 14.3, 20.6, -0.109], [84, 201, 7.7, 8.0, -0.093], [76, 209, 6.9, 7.3, -0.086], [118, -199, 3.9, 2.7, -0.052], [205, 153, 44.3, 1.1, -0.263], [-173, 231, 7.4, 9.0, -0.099], [-189, 231, 6.5, 8.3, -0.097], [-173, 248, 7.1, 7.2, -0.111], [298, -79, 7.0, 5.4, -0.106], [-190, 247, 7.8, 6.8, -0.11], [150, -282, 8.7, 6.9, -0.122], [132, -291, 11.3, 2.3, -0.118], [311, -94, 8.5, 14.7, -0.066], [317, -75, 7.9, 10.2, -0.077], [-324, -43, 37.2, 1.1, -0.128], [150, -298, 6.9, 6.0, -0.11]]]], "stage50000": [[47, 1802], [250, 0, -23, -217, 26.5, 284, 1802, 25.1], [0, 250, -194, 0, 32.0, 61, 2052, 26.1], [0, 0, 7, -12, 29.4, 47, 1813, 27.0]], "stage36000": [[47, 1802], [350, 0, -39, -356, 35.7, 385, 1802, 29.5], [0, 350, -263, -80, 37.5, 58, 2141, 30.4], [0, 0, 6, -96, 36.6, 47, 1810, 31.3]], "stage28500": [[47, 1802], [400, 0, -29, -284, 42.4, 432, 1802, 33.5], [0, 400, -314, 113, 42.8, 58, 2190, 34.4], [0, 0, -21, 92, 43.1, 47, 1809, 35.2]], "stage20000": [[47, 1802], [600, 0, -59, -552, 53.1, 639, 1802, 37.2], [0, 600, -452, -47, 55.4, 63, 2387, 38.2], [0, 0, 147, -100, 51.7, 47, 1815, 39.3]], "vis": {"36000": [[512, 1, 3.21, 0.48, 8, 0.0031, -0.157, 0.029], [1024, 1, 1.605, 5.08, 113, 0.006, -0.167, 0.127], [1024, 3, 1.605, 2.49, 127, 0.0063, -0.363, 0.515]], "28500": [[512, 1, 4.18, 0.67, 9, 0.0025, -0.302, 0.02], [1024, 1, 2.09, 2.06, 43, 0.0047, -0.309, 0.093], [1024, 3, 2.09, 1.47, 194, 0.0048, -0.307, 0.316]], "20000": [[512, 1, 5.872, 0.62, 22, 0.0019, -0.306, 0.01], [1024, 1, 2.936, 3.0, 30, 0.0034, -0.309, 0.042], [1024, 3, 2.936, 2.19, 246, 0.0034, -0.295, 0.183]]}, "drift50": [["ref", 24.2, [47, 1802]], [65.6, 161, -118, 23.2, 47, 1815], [76.3, 161, -115, 23.1, 47, 1815], [87.0, 161, -113, 23.1, 47, 1815]], "total_s": 87.4}
parameters: {"size_nm": [10.0, 30.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [47, 1802], "true_count": 209, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[238, 1876, 18.9, 5.0], [217, 1916, 24.1, 5.0], [188, 1632, 29.4, 5.0], [-146, 1910, 29.0, 5.0], [313, 1613, 19.1, 5.0], [442, 1963, 25.4, 5.0], [-246, 1463, 27.9, 5.0], [-414, 1808, 27.1, 5.0], [-23, 2266, 24.5, 5.0], [-511, 1850, 24.4, 5.0], [-367, 1355, 27.8, 5.0], [119, 2441, 23.0, 5.0], [740, 1777, 17.7, 5.0], [-210, 2469, 20.9, 5.0]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 0.028, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 116157.2, "contrast": 2.8182}
  {"beamShift": 0.031, "defocus_nm": 0.029, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 116199.5, "contrast": 1.1897}
  {"beamShift": 0.031, "defocus_nm": 0.039, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 2607.0, "contrast": 26.9882}
  {"beamShift": 0.031, "defocus_nm": 0.043, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 115899.6, "contrast": 3.31}
  {"beamShift": 0.031, "defocus_nm": 0.049, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 116023.5, "contrast": 1.7066}
  {"beamShift": 0.031, "defocus_nm": 0.043, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 116067.6, "contrast": 0.7565}
  {"beamShift": 0.031, "defocus_nm": 0.049, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 81087.3, "contrast": 0.113}
  {"beamShift": 0.031, "defocus_nm": 0.048, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 39214.6, "contrast": 0.0145}
  {"beamShift": 0.031, "defocus_nm": -6002.95, "size": 512, "lens_nm": -6000, "stage_xy_um": [0.05, 1.8], "mean": 30833.2, "contrast": 0.0445}
  {"beamShift": 0.031, "defocus_nm": -3996.955, "size": 512, "lens_nm": -4000, "stage_xy_um": [0.05, 1.8], "mean": 30580.9, "contrast": 0.0329}
  {"beamShift": 0.031, "defocus_nm": -1996.969, "size": 512, "lens_nm": -2000, "stage_xy_um": [0.05, 1.8], "mean": 30378.6, "contrast": 0.0222}
  {"beamShift": 0.031, "defocus_nm": -996.955, "size": 512, "lens_nm": -1000, "stage_xy_um": [0.05, 1.8], "mean": 30279.9, "contrast": 0.0184}
  {"beamShift": 0.031, "defocus_nm": -496.961, "size": 512, "lens_nm": -500, "stage_xy_um": [0.05, 1.8], "mean": 30232.6, "contrast": 0.0173}
  {"beamShift": 0.031, "defocus_nm": 3.038, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 30183.8, "contrast": 0.0169}
  {"beamShift": 0.031, "defocus_nm": 503.047, "size": 512, "lens_nm": 500, "stage_xy_um": [0.05, 1.8], "mean": 30134.3, "contrast": 0.0172}
  {"beamShift": 0.031, "defocus_nm": 1003.056, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.05, 1.8], "mean": 30090.5, "contrast": 0.0183}
  {"beamShift": 0.031, "defocus_nm": 2003.056, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 29991.8, "contrast": 0.0224}
  {"beamShift": 0.031, "defocus_nm": 4003.045, "size": 512, "lens_nm": 4000, "stage_xy_um": [0.05, 1.8], "mean": 29801.1, "contrast": 0.0334}
  {"beamShift": 0.031, "defocus_nm": 6003.041, "size": 512, "lens_nm": 6000, "stage_xy_um": [0.05, 1.8], "mean": 29608.0, "contrast": 0.0451}
  {"beamShift": 0.031, "defocus_nm": -2.97, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 30193.3, "contrast": 0.0169}
  {"beamShift": 0.031, "defocus_nm": -1002.97, "size": 512, "lens_nm": -1000, "stage_xy_um": [0.05, 1.8], "mean": 30293.5, "contrast": 0.0184}
  {"beamShift": 0.031, "defocus_nm": 1003.039, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.05, 1.8], "mean": 30095.5, "contrast": 0.0183}
  {"beamShift": 0.031, "defocus_nm": 1003.065, "size": 1024, "lens_nm": 1000, "stage_xy_um": [0.05, 1.8], "mean": 7535.9, "contrast": 0.0404}
  {"beamShift": 0.031, "defocus_nm": 1003.069, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.05, 1.8], "mean": 30143.7, "contrast": 0.0236}
  {"beamShift": 0.031, "defocus_nm": 1003.07, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.28, 1.8], "mean": 30104.9, "contrast": 0.0185}
  {"beamShift": 0.031, "defocus_nm": 1003.075, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.06, 2.05], "mean": 30079.2, "contrast": 0.0184}
  {"beamShift": 0.031, "defocus_nm": 1003.072, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.05, 1.81], "mean": 30100.1, "contrast": 0.0184}
  {"beamShift": 0.031, "defocus_nm": 2003.063, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 58140.6, "contrast": 0.0156}
  {"beamShift": 0.031, "defocus_nm": 2003.059, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.38, 1.8], "mean": 58175.7, "contrast": 0.0152}
  {"beamShift": 0.031, "defocus_nm": 2003.064, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.06, 2.14], "mean": 58123.4, "contrast": 0.0155}

--- seed 2 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': -2.923521205545359}
returned: {"start": [[-954, -806], 0.0, 0.457138], "c2_lit_med_p1_p99": [[0.4571, 0.115, 1060915, 0.0, 1.0], [0.4371, 0.42, 283351, 0.0, 1.002], [0.4771, 1.0, 4, 0.673, 20.087], [0.4971, 0.086, 1420592, 0.0, 1.0], [0.5111, 0.26, 460215, 0.0, 1.001], [0.53, 0.643, 184013, 0.0, 1.002], [0.5556, 0.988, 82209, 0.129, 1.002], [0.59, 1.0, 39224, 0.994, 1.003]], "t_beam": 7.6, "def50_n_sg_min_max": [[-6, 67, 0.0044, -0.331, 0.324], [-4, 62, 0.0043, -0.239, 0.298], [-2, 60, 0.0043, -0.142, 0.304], [-1, 39, 0.0042, -0.095, 0.305], [-0.5, 11, 0.0042, -0.08, 0.317], [0, 6, 0.0042, -0.076, 0.31], [0.5, 2, 0.0041, -0.076, 0.305], [1, 16, 0.0042, -0.074, 0.308], [2, 51, 0.0043, -0.082, 0.332], [4, 79, 0.0043, -0.163, 0.345], [6, 75, 0.0044, -0.264, 0.493]], "app50_x_y_d_asp_min": [[512, 0, 2.307, 0.61, 18.6, [-954, -806], [5, 0.0042, -0.078, 0.308], [[-262, -145, 11.6, 3.7, -0.023], [59, -347, 9.0, 1.6, -0.03], [-366, -167, 35.3, 1.0, -0.078], [-132, 492, 34.1, 1.0, -0.074], [343, 541, 7.8, 1.3, -0.027]]], [512, -1, 2.307, 0.59, 19.5, [-954, -806], [40, 0.0042, -0.097, 0.315], [[-32, -33, 20.0, 2.0, -0.08], [63, -70, 10.4, 1.3, -0.037], [99, -48, 17.5, 4.6, -0.032], [-165, 30, 13.3, 3.5, -0.04], [-175, 6, 11.6, 5.1, -0.035], [74, 173, 7.8, 1.8, -0.046], [-137, 199, 9.0, 1.1, -0.06], [205, 150, 9.0, 1.0, -0.051], [-252, -147, 19.8, 1.1, -0.034], [-269, -137, 8.6, 2.6, -0.028], [59, -346, 13.3, 1.1, -0.053], [-366, -166, 34.6, 1.0, -0.097], [-408, 22, 9.7, 2.0, -0.038], [-426, 26, 10.4, 2.5, -0.035], [385, 189, 12.8, 2.6, -0.034], [413, 146, 8.2, 1.6, -0.027], [425, 113, 16.5, 2.6, -0.031], [424, 134, 9.4, 3.4, -0.029], [381, -242, 30.6, 1.0, -0.048], [190, 453, 8.2, 1.2, -0.033], [-132, 493, 34.8, 1.0, -0.07], [185, 476, 9.7, 1.2, -0.027]]], [512, 1, 2.307, 0.58, 20.3, [-954, -806], [15, 0.0042, -0.073, 0.307], [[-42, -28, 9.0, 4.5, -0.034], [-31, -45, 8.6, 3.3, -0.039], [-166, 38, 11.0, 6.1, -0.038], [-177, 0, 12.8, 8.0, -0.032], [-254, -143, 15.6, 2.0, -0.029], [-365, -166, 38.6, 1.1, -0.072], [376, -224, 9.7, 5.3, -0.032], [397, -233, 10.7, 4.1, -0.037], [388, -257, 9.4, 3.9, -0.041], [167, 476, 8.6, 4.1, -0.029], [-132, 493, 33.9, 1.0, -0.073], [206, 483, 8.2, 2.9, -0.044], [171, 537, 8.2, 3.6, -0.032], [110, 565, 9.4, 5.0, -0.033], [430, 522, 8.6, 3.3, -0.035]]], [1024, 1, 1.153, 3.87, 25.4, [-954, -806], [115, 0.0085, -0.23, 0.679], [[-29, -29, 16.5, 1.2, -0.23], [-46, -42, 4.1, 2.7, -0.059], [68, -58, 5.8, 5.0, -0.063], [90, -44, 5.4, 6.1, -0.065], [100, -37, 4.9, 4.9, -0.066], [90, -62, 5.0, 4.2, -0.078], [107, -51, 8.0, 10.9, -0.071], [-173, 12, 17.8, 1.3, -0.162], [-169, 39, 11.9, 9.9, -0.103], [84, 178, 30.7, 1.0, -0.141], [-147, 137, 6.2, 6.0, -0.094], [-161, 128, 7.0, 7.2, -0.104], [-7, 207, 8.1, 2.6, -0.078], [-160, 147, 8.8, 2.2, -0.095], [2, 218, 5.0, 6.7, -0.072], [-9, 225, 6.0, 6.0, -0.087], [-131, 200, 7.1, 2.3, -0.068], [204, 147, 5.5, 2.7, -0.059], [211, 152, 5.2, 3.0, -0.068], [250, 91, 9.5, 8.3, -0.119], [-250, -134, 3.9, 1.7, -0.05], [-253, -130, 3.9, 2.3, -0.052]]]], "stage50000": [[-954, -806], [250, 0, -23, -212, 49.3, -718, -806, 27.1], [0, 250, -224, -2, 43.4, -940, -563, 28.4], [0, 0, -39, -7, 59.5, -954, -798, 29.5]], "stage36000": [[-954, -806], [350, 0, -32, -289, 83.3, -616, -806, 31.9], [0, 350, -244, -10, 76.6, -940, -469, 32.9], [0, 0, 51, -29, 85.7, -954, -792, 33.7]], "stage28500": [[-954, -806], [400, 0, -38, -334, 77.0, -562, -806, 36.0], [0, 400, -401, -8, 56.4, -941, -420, 37.0], [0, 0, -159, -21, 80.8, -954, -797, 38.0]], "stage20000": [[-954, -806], [600, 0, -59, -534, 83.7, -364, -806, 40.2], [0, 600, -423, 6, 76.6, -943, -221, 41.3], [0, 0, 112, -47, 87.4, -954, -796, 42.4]], "vis": {"36000": [[512, 1, 3.21, 0.53, 6, 0.003, -0.189, 0.239], [1024, 1, 1.605, 5.54, 66, 0.0082, -0.196, 0.352], [1024, 3, 1.605, 2.67, 150, 0.0063, -0.334, 0.526]], "28500": [[512, 1, 4.18, 0.8, 11, 0.0023, -0.185, 0.2], [1024, 1, 2.09, 2.3, 54, 0.0046, -0.191, 0.314], [1024, 3, 2.09, 1.77, 270, 0.0047, -0.202, 0.356]], "20000": [[512, 1, 5.872, 1.24, 27, 0.0018, -0.189, 0.085], [1024, 1, 2.936, 3.4, 33, 0.0033, -0.194, 0.274], [1024, 3, 2.936, 1.85, 361, 0.0033, -0.197, 0.282]]}, "drift50": [["ref", 26.1, [-954, -806]], [71.8, -5, -97, 56.8, -954, -796], [82.6, -5, -95, 63.6, -954, -796], [93.5, -7, -92, 62.8, -954, -796]], "total_s": 94.2}
parameters: {"size_nm": [20.0, 60.0], "aspect": [1.0, 1.6]}
true particles (the skill cannot see them): {"centre_nm": [-954, -806], "true_count": 437, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-787, -624, 33.0, 1.0], [-643, -666, 36.0, 1.0], [-1268, -943, 35.8, 1.0], [-769, -1162, 34.6, 1.0], [-549, -782, 37.4, 1.0], [-1259, -1101, 44.9, 1.0], [-865, -1271, 54.7, 1.0], [-715, -1220, 41.4, 1.0], [-852, -296, 39.5, 1.0], [-777, -1304, 26.3, 1.0], [-429, -620, 57.4, 1.0], [-634, -343, 41.6, 1.0], [-1533, -929, 44.9, 1.0], [-546, -374, 36.4, 1.0]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": -2.916, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 116342.9, "contrast": 2.818}
  {"beamShift": 0.031, "defocus_nm": -2.925, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 116164.3, "contrast": 1.1897}
  {"beamShift": 0.031, "defocus_nm": -2.916, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 2609.0, "contrast": 26.9784}
  {"beamShift": 0.031, "defocus_nm": -2.909, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 116150.2, "contrast": 3.3099}
  {"beamShift": 0.031, "defocus_nm": -2.915, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 116120.1, "contrast": 1.7066}
  {"beamShift": 0.031, "defocus_nm": -2.919, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 116096.6, "contrast": 0.7565}
  {"beamShift": 0.031, "defocus_nm": -2.925, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 81095.6, "contrast": 0.1128}
  {"beamShift": 0.031, "defocus_nm": -2.928, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 39219.2, "contrast": 0.0131}
  {"beamShift": 0.031, "defocus_nm": -6002.941, "size": 512, "lens_nm": -6000, "stage_xy_um": [-0.95, -0.81], "mean": 30867.0, "contrast": 0.0452}
  {"beamShift": 0.031, "defocus_nm": -3996.955, "size": 512, "lens_nm": -4000, "stage_xy_um": [-0.95, -0.81], "mean": 30621.7, "contrast": 0.0328}
  {"beamShift": 0.031, "defocus_nm": -1996.963, "size": 512, "lens_nm": -2000, "stage_xy_um": [-0.95, -0.81], "mean": 30418.6, "contrast": 0.0209}
  {"beamShift": 0.031, "defocus_nm": -996.966, "size": 512, "lens_nm": -1000, "stage_xy_um": [-0.95, -0.81], "mean": 30318.6, "contrast": 0.0163}
  {"beamShift": 0.031, "defocus_nm": -496.965, "size": 512, "lens_nm": -500, "stage_xy_um": [-0.95, -0.81], "mean": 30267.8, "contrast": 0.0149}
  {"beamShift": 0.031, "defocus_nm": 3.046, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 30219.1, "contrast": 0.0143}
  {"beamShift": 0.031, "defocus_nm": 503.042, "size": 512, "lens_nm": 500, "stage_xy_um": [-0.95, -0.81], "mean": 30174.4, "contrast": 0.0147}
  {"beamShift": 0.031, "defocus_nm": 1003.053, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.95, -0.81], "mean": 30127.0, "contrast": 0.0161}
  {"beamShift": 0.031, "defocus_nm": 2003.051, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.81], "mean": 30029.0, "contrast": 0.0209}
  {"beamShift": 0.031, "defocus_nm": 4003.057, "size": 512, "lens_nm": 4000, "stage_xy_um": [-0.95, -0.81], "mean": 29832.6, "contrast": 0.0334}
  {"beamShift": 0.031, "defocus_nm": 6003.057, "size": 512, "lens_nm": 6000, "stage_xy_um": [-0.95, -0.81], "mean": 29640.0, "contrast": 0.0469}
  {"beamShift": 0.031, "defocus_nm": -2.947, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 30228.3, "contrast": 0.0143}
  {"beamShift": 0.031, "defocus_nm": -1002.957, "size": 512, "lens_nm": -1000, "stage_xy_um": [-0.95, -0.81], "mean": 30322.8, "contrast": 0.0163}
  {"beamShift": 0.031, "defocus_nm": 1003.04, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.95, -0.81], "mean": 30122.8, "contrast": 0.0161}
  {"beamShift": 0.031, "defocus_nm": 1003.036, "size": 1024, "lens_nm": 1000, "stage_xy_um": [-0.95, -0.81], "mean": 7547.0, "contrast": 0.0374}
  {"beamShift": 0.031, "defocus_nm": 1003.047, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.95, -0.81], "mean": 30184.8, "contrast": 0.0172}
  {"beamShift": 0.031, "defocus_nm": 1003.042, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.72, -0.81], "mean": 30117.6, "contrast": 0.016}
  {"beamShift": 0.031, "defocus_nm": 1003.05, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.94, -0.56], "mean": 30117.1, "contrast": 0.0161}
  {"beamShift": 0.031, "defocus_nm": 1003.048, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.95, -0.8], "mean": 30115.5, "contrast": 0.0161}
  {"beamShift": 0.031, "defocus_nm": 2003.067, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.81], "mean": 58123.4, "contrast": 0.0142}
  {"beamShift": 0.031, "defocus_nm": 2003.075, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.62, -0.81], "mean": 58120.8, "contrast": 0.0149}
  {"beamShift": 0.031, "defocus_nm": 2003.091, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.94, -0.47], "mean": 58124.6, "contrast": 0.0137}

Write the first version.

# Budget
Replies left, including this one: 4. Experiments you may still run: 1.