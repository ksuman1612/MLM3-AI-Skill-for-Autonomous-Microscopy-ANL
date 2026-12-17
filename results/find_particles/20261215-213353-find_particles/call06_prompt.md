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

# Your experiment e03
```python
SKILL = {"name": "find_particles", "task": "find_particles", "instrument": "TEM",
         "description": "Single low-mag overview: coverage, view offset, rotation, particle appearance, stage error",
         "parameters": {}}

import time
import math
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point

# particles listed in the evidence of e01/e02, used here only to calibrate the measurement
KNOWN = [
    ((47, 1802), [[238, 1876, 18.9], [217, 1916, 24.1], [188, 1632, 29.4], [-146, 1910, 29.0],
                  [313, 1613, 19.1], [442, 1963, 25.4], [-246, 1463, 27.9], [-414, 1808, 27.1],
                  [-23, 2266, 24.5], [-511, 1850, 24.4], [-367, 1355, 27.8], [119, 2441, 23.0],
                  [740, 1777, 17.7], [-210, 2469, 20.9]]),
    ((-954, -806), [[-787, -624, 33.0], [-643, -666, 36.0], [-1268, -943, 35.8], [-769, -1162, 34.6],
                    [-549, -782, 37.4], [-1259, -1101, 44.9], [-865, -1271, 54.7], [-715, -1220, 41.4],
                    [-852, -296, 39.5], [-777, -1304, 26.3], [-429, -620, 57.4], [-634, -343, 41.6],
                    [-1533, -929, 44.9], [-546, -374, 36.4]])]


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    out = {}
    foc = m.optics.focusing.tem

    def el():
        return round(time.time() - t0, 1)

    def grab(size=512, exp=0.5):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        return np.asarray(r.data, dtype=np.float32), r.metadata.binary_result.pixel_size.x * 1e9

    def setmag(target):
        v = list(m.optics.magnification.available_values)
        i = int(np.argmin([abs(math.log(x.nominal / target)) for x in v]))
        m.optics.magnification.value = v[i]
        return v[i].nominal

    def flat(d, px, bg_nm=180.0):
        n = d.shape[0]
        k = n // 256
        b = d.reshape(256, k, 256, k).mean(axis=(1, 3))
        b = ndi.gaussian_filter(b, max(1.0, bg_nm / (px * k)))
        if k > 1:
            b = ndi.zoom(b, k, order=1, mode="nearest", grid_mode=True)
        return d / np.maximum(b, 1.0) - 1.0

    def detect(d, px, both, smooth_nm=2.6, kk=4.5):
        n0 = d.shape[0]
        f = ndi.gaussian_filter(flat(d, px), smooth_nm / px)
        sub = f[::5, ::5]
        med = float(np.median(sub))
        sg = 1.4826 * float(np.median(np.abs(sub - med)))
        f = f - med
        mask = (np.abs(f) > kk * sg) if both else (f < -kk * sg)
        if both:
            mask = ndi.binary_closing(mask, iterations=max(1, int(round(3.0 / px))))
        mask = ndi.binary_fill_holes(mask)
        lab, n = ndi.label(mask)
        yy, xx = np.nonzero(mask)
        l = lab[yy, xx]
        a = np.bincount(l, minlength=n + 1).astype(float)
        a[0] = 1.0
        a = np.maximum(a, 1.0)
        cx = np.bincount(l, xx, n + 1) / a
        cy = np.bincount(l, yy, n + 1) / a
        vx = np.bincount(l, (xx - cx[l]) ** 2, n + 1) / a + 1 / 12.0
        vy = np.bincount(l, (yy - cy[l]) ** 2, n + 1) / a + 1 / 12.0
        vxy = np.bincount(l, (xx - cx[l]) * (yy - cy[l]), n + 1) / a
        c = np.bincount(l, f[yy, xx], n + 1) / a
        h = np.sqrt((vx - vy) ** 2 / 4 + vxy ** 2)
        asp = np.sqrt((vx + vy + 2 * h) / np.maximum(vx + vy - 2 * h, 1e-6))
        dia = 2 * np.sqrt(a / math.pi) * px
        t = np.column_stack([(cx - (n0 - 1) / 2.0) * px, (cy - (n0 - 1) / 2.0) * px, dia, asp, c])[1:]
        return t[dia[1:] > 5.0], sg, f

    def match(det, known, rows=False):
        s = np.array([[k[0] - k0[0], k[1] - k0[1]] for k in known], float)
        if len(det) < 5:
            return {"n": len(det)}, None
        u = det[:, :2]
        best = (-1,)
        ed = np.arange(-1500, 1501, 20)
        for deg in np.arange(-15, 15.01, 0.5):
            q = math.radians(deg)
            A = np.array([[math.sin(q), math.cos(q)], [math.cos(q), -math.sin(q)]])
            p = s @ A.T
            df = (u[None, :, :] - p[:, None, :]).reshape(-1, 2)
            H = np.histogram2d(df[:, 0], df[:, 1], bins=[ed, ed])[0]
            H = H[:-1, :-1] + H[1:, :-1] + H[:-1, 1:] + H[1:, 1:]
            k = np.unravel_index(np.argmax(H), H.shape)
            if H[k] > best[0]:
                best = (float(H[k]), float(deg), A, np.array([ed[k[0] + 1], ed[k[1] + 1]], float))
        votes, deg, A, b = best
        for tol in (35, 25, 18, 18):
            p = s @ A.T + b
            dist = np.hypot(p[:, None, 0] - u[None, :, 0], p[:, None, 1] - u[None, :, 1])
            j = dist.argmin(axis=1)
            ok = dist.min(axis=1) < tol
            if ok.sum() < 5:
                break
            X = np.column_stack([s[ok], np.ones(int(ok.sum()))])
            co = np.linalg.lstsq(X, u[j[ok]], rcond=None)[0]
            A, b = co[:2].T, co[2]
        p = s @ A.T + b
        dist = np.hypot(p[:, None, 0] - u[None, :, 0], p[:, None, 1] - u[None, :, 1])
        j = dist.argmin(axis=1)
        r = {"votes": int(votes), "deg": deg, "n_ok": int((dist.min(axis=1) < 18).sum()),
             "A": np.round(A, 4).tolist(), "b": np.round(b, 1).tolist()}
        if rows:
            r["true_d|err,d,asp,c%"] = [[known[i][2], round(float(dist[i, j[i]])), round(float(det[j[i], 2]), 1),
                                        round(float(det[j[i], 3]), 1), round(100 * float(det[j[i], 4]), 1)]
                                       for i in range(len(known))]
        return r, (A, b)

    def table(det):
        q = det[(np.abs(det[:, 0]) < 3000) & (np.abs(det[:, 1]) < 3000)]
        return np.histogram2d(q[:, 2], q[:, 3], bins=[[0, 10, 20, 30, 45, 60, 1e4],
                                                     [0, 1.3, 1.6, 2.2, 3, 4, 1e4]])[0].astype(int).tolist()

    def shift(a, b, px):
        n = a.shape[0]
        w = np.outer(np.hanning(n), np.hanning(n))
        fa = np.fft.fft2(ndi.gaussian_filter(flat(a, px), 0.7) * w)
        fb = np.fft.fft2(ndi.gaussian_filter(flat(b, px), 0.7) * w)
        c = np.real(np.fft.ifft2(fb * np.conj(fa)))
        k = np.unravel_index(np.argmax(c), c.shape)
        r = []
        for ax in (1, 0):
            e = [0, 0]
            e[ax] = 1
            cm = c[(k[0] - e[0]) % n, (k[1] - e[1]) % n]
            cp = c[(k[0] + e[0]) % n, (k[1] + e[1]) % n]
            o = 0.5 * (cm - cp) / min(cm - 2 * c[k] + cp, -1e-12)
            v = k[ax] if k[ax] < n // 2 else k[ax] - n
            r.append(round(float(v + o) * px))
        return r + [round(float(c[k] / c.std()))]

    def pos():
        p = m.specimen.stage.position
        return [round(p.x * 1e9), round(p.y * 1e9)]

    def stamp(f, px, cxy):
        n = f.shape[0]
        cx = int(round(cxy[0] / px + (n - 1) / 2.0))
        cy = int(round(cxy[1] / px + (n - 1) / 2.0))
        if min(cx, cy) < 15 or max(cx, cy) > n - 16:
            return None
        q = f[cy - 14:cy + 14, cx - 14:cx + 14]
        lo, hi = float(q.min()), float(q.max())
        z = np.clip((q - lo) / max(hi - lo, 1e-9) * 15.99, 0, 15).astype(int)
        return [round(lo, 3), round(hi, 3), "/".join("".join("0123456789abcdef"[v] for v in row) for row in z)]

    p0 = m.specimen.stage.position
    x0, y0 = p0.x, p0.y
    d0 = foc.defocus
    i0 = m.optics.intensity
    mag0 = m.optics.magnification.value
    here = (x0 * 1e9, y0 * 1e9)
    k0, known = min(KNOWN, key=lambda k: math.hypot(k[0][0] - here[0], k[0][1] - here[1]))

    try:
        # beam wide enough for the 8300x field
        setmag(8300)
        scan = []
        for st in (0.16, 0.20, 0.24, 0.29, 0.35, 0.42):
            v = min(0.99, i0 + st)
            m.optics.intensity = v
            d, px = grab(512, 0.2)
            s = ndi.gaussian_filter(d, 4)
            c = float(np.median(s[206:306, 206:306]))
            lo = float(np.percentile(s, 0.5)) / max(c, 1.0)
            scan.append([round(v, 3), round(c), round(lo, 3)])
            if lo > 0.9:
                break
        out["beam8300"] = scan
        out["px512"] = round(px, 3)

        # overviews before any stage move
        keep = {}
        for um in (0, 2):
            foc.defocus = d0 + um * 1e-6
            t1 = time.time()
            d, px = grab(4096, 4.0)
            ta = time.time() - t1
            t1 = time.time()
            det, sg, f = detect(d, px, um != 0)
            r, fit = match(det, known, True)
            r.update({"px": round(px, 4), "acq_s": round(ta, 1), "proc_s": round(time.time() - t1, 1),
                      "med": round(float(np.median(d[::9, ::9]))), "sg": round(sg, 5), "n": len(det),
                      "tab_d_asp": table(det)})
            out["ov%d" % um] = r
            keep[um] = (f, fit, r.get("n_ok", 0))
            if um == 0:
                d2 = d.reshape(2048, 2, 2048, 2).sum(axis=(1, 3))
                det, sg, f2 = detect(d2, 2 * px, False)
                r, fit2 = match(det, known)
                r.update({"sg": round(sg, 5), "n": len(det), "tab": table(det)})
                out["ov0_bin2"] = r
        good = max(keep, key=lambda k: keep[k][2])
        fit = keep[good][1]

        # 20 kx, still before any stage move
        setmag(20000)
        d, px = grab(1024, 2.0)
        det, sg, f = detect(d, px, True)
        out["m20_before"] = match(det, known)[0]

        # stage moves seen at 8300x: [cmd x, y, shift x, y, peak, reading before, after image, t]
        setmag(8300)
        a, px = grab(512, 2.0)
        b, px = grab(512, 2.0)
        rows = [["idle"] + shift(a, b, px) + [el()]]
        S = 2000
        for cx, cy in ((0, 0), (S, 0), (0, 0), (-S, 0), (0, 0), (0, S), (0, 0), (0, -S), (0, 0), (200, 0), (0, 0)):
            m.specimen.stage.absolute_move(StagePosition(x=x0 + cx * 1e-9, y=y0 + cy * 1e-9))
            r0 = pos()
            b, px = grab(512, 2.0)
            rows.append([cx, cy] + shift(a, b, px) + r0 + pos() + [el()])
        time.sleep(3)
        b, px = grab(512, 2.0)
        rows.append(["wait3"] + shift(a, b, px) + pos() + [el()])
        out["stage"] = rows

        setmag(20000)
        d, px = grab(1024, 2.0)
        det, sg, f = detect(d, px, True)
        out["m20_after"] = match(det, known)[0]

        # what two known particles look like, in and out of focus
        if fit is not None:
            st = []
            for i in (2, 3):
                s = np.array([known[i][0] - k0[0], known[i][1] - k0[1]], float)
                for um in (0, 2):
                    st.append([i, um, stamp(keep[um][0], out["ov0"]["px"], fit[0] @ s + fit[1])])
            out["stamps"] = st
    except Exception as e:
        out["error"] = repr(e)[:300]
    finally:
        foc.defocus = d0
        m.optics.intensity = i0
        m.optics.magnification.value = mag0
        m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
    out["total_s"] = el()
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 160.6 s, score 0.000
seed 1: FAIL, 179.8 s, 21 images, check {"true": 209, "found": 0, "matched": 0, "f1": 0.0}
seed 2: FAIL, 141.4 s, 21 images, check {"true": 437, "found": 0, "matched": 0, "f1": 0.0}

--- seed 1 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.02438850013555574}
returned: {"beam8300": [[0.617, 143380, 0.0], [0.657, 86316, 0.0], [0.697, 57545, 0.998]], "px512": 13.962, "ov0": {"votes": 5, "deg": -15.0, "n_ok": 4, "A": [[-0.2588, 0.9659], [0.9659, 0.2588]], "b": [1340.0, -140.0], "true_d|err,d,asp,c%": [[18.9, 154, 38.9, 4.9, -2.6], [24.1, 192, 38.9, 4.9, -2.6], [29.4, 15, 13.1, 1.4, -2.2], [29.0, 309, 20.5, 1.1, -2.2], [19.1, 15, 5.6, 1.2, -1.6], [25.4, 166, 38.9, 4.9, -2.6], [27.9, 6, 7.6, 1.3, -1.8], [27.1, 198, 20.5, 1.1, -2.2], [24.5, 183, 30.3, 1.0, -4.0], [24.4, 221, 34.1, 1.1, -2.7], [27.8, 14, 5.6, 1.2, -1.6], [23.0, 72, 30.3, 1.0, -4.0], [17.7, 132, 6.2, 1.2, -1.7], [20.9, 67, 6.2, 1.6, -1.6]], "px": 1.7452, "acq_s": 41.0, "proc_s": 3.1, "med": 18008, "sg": 0.0033, "n": 315, "tab_d_asp": [[45, 25, 16, 2, 2, 0], [31, 4, 5, 5, 2, 3], [16, 1, 0, 0, 1, 0], [37, 0, 0, 0, 3, 8], [8, 1, 1, 2, 0, 2], [2, 0, 0, 0, 0, 1]]}, "ov0_bin2": {"votes": 5, "deg": -15.0, "n_ok": 4, "A": [[-0.2588, 0.9659], [0.9659, 0.2588]], "b": [1340.0, -140.0], "sg": 0.0032, "n": 317, "tab": [[19, 35, 34, 4, 0, 0], [24, 10, 4, 3, 4, 2], [16, 1, 0, 1, 1, 0], [36, 0, 0, 0, 3, 8], [9, 1, 1, 2, 0, 2], [2, 0, 0, 0, 0, 1]]}, "ov2": {"votes": 14, "deg": 5.5, "n_ok": 14, "A": [[0.1105, 0.9956], [0.9937, -0.1101]], "b": [240.4, -73.1], "true_d|err,d,asp,c%": [[18.9, 2, 26.0, 2.5, 0.3], [24.1, 0, 36.1, 3.0, 0.5], [29.4, 1, 35.5, 1.8, 0.5], [29.0, 1, 42.3, 2.8, 0.3], [19.1, 1, 22.2, 1.3, 1.1], [25.4, 1, 34.6, 2.2, 0.4], [27.9, 2, 36.0, 2.0, -0.5], [27.1, 2, 42.5, 3.3, 0.1], [24.5, 1, 37.8, 3.0, 0.4], [24.4, 0, 34.9, 3.0, 0.5], [27.8, 2, 43.1, 3.0, -0.1], [23.0, 1, 34.2, 2.9, 0.4], [17.7, 0, 22.5, 1.5, 0.8], [20.9, 1, 31.4, 2.2, 0.1]], "px": 1.7452, "acq_s": 33.6, "proc_s": 3.6, "med": 17960, "sg": 0.00344, "n": 2063, "tab_d_asp": [[178, 82, 91, 75, 15, 8], [78, 79, 102, 69, 23, 9], [66, 32, 50, 81, 32, 8], [56, 8, 47, 61, 48, 2], [24, 2, 6, 30, 33, 1], [3, 2, 3, 4, 18, 2]]}, "m20_before": {"votes": 19, "deg": 5.5, "n_ok": 14, "A": [[0.1039, 0.9906], [1.0034, -0.0991]], "b": [231.9, -83.9]}, "stage": [["idle", 0, 0, 129, 110.8], [0, 0, 0, 0, 128, 47, 1802, 47, 1802, 115.9], [2000, 0, -200, -1831, 33, 2034, 1802, 2034, 1802, 121.1], [0, 0, -11, -86, 49, 61, 1802, 61, 1802, 125.4], [-2000, 0, 161, 1459, 43, -1953, 1802, -1953, 1802, 131.2], [0, 0, -5, -55, 54, 36, 1802, 36, 1802, 137.5], [0, 2000, -2101, 166, 32, 47, 3802, 47, 3802, 142.4], [0, 0, 7, -67, 35, 47, 1814, 47, 1814, 147.5], [0, -2000, 1563, -237, 28, 47, -198, 47, -198, 152.8], [0, 0, 54, -70, 33, 47, 1791, 47, 1791, 158.0], [200, 0, 27, -253, 47, 247, 1802, 247, 1802, 163.0], [0, 0, 42, -98, 43, 62, 1802, 62, 1802, 168.6], ["wait3", 42, -96, 78, 62, 1802, 175.7]], "m20_after": {"votes": 24, "deg": 5.5, "n_ok": 14, "A": [[0.106, 1.0097], [0.9981, -0.1083]], "b": [275.7, -175.5]}, "stamps": [[2, 0, [-0.011, 0.008, "8999766786300235799999999abc/7789866787434456677788888899/779a976788778876556678887777/99aa97789aaaba86545677877777/aaaa9778abcbba85545578888778/aa99988acddb9865444569aba999/9999aaacdeda7643322369ceecbb/889acccdeed96543210148cffedc/899bcdededc97653200026adeedc/999abddddcb9887531012479abcc/aa889bddcba999975323334579ab/a9878acccba9888765554334689a/aa8789bccb987766668864458aa9/aa999aabcb97654457897557adda/abbbaaabba86543245776557beeb/aabbcbbba986642123455567beec/99acdcba9877763111135678addd/889cddb98789986310024789accc/668beeca878aba853101368abbcc/446aefdb889abb974100147accbb/335adfec988899974100137acba9/2259deeca87778874212358bcb97/2259cedc976678985445679bba86/2358bcca876789a97667889aa987/34689aa976689aba887888899988/456788998779abbaaaa99899aaaa/5667789bba99abbbcddcbaabbccc/567778bdecb999abdffedcbbbccc"]], [2, 2, [-0.042, 0.067, "8776666666543333445566666655/7766666555433333334566666555/7766655544333444433456655555/7666555443345666543345555555/7665555433457888753334444555/66655554335799aa974234444556/666655543359bbbcb84223444566/666656543359cdddc94112445566/666666643259deffda4102455566/666666653248dfffea4002455566/666666653127beffd94003555666/666666653115adeec94102566666/6666666531149cddca5102566666/6666666531148bddda6101466666/6666666531038bdddb7201456666/6666666531038bdeec7200356666/5556666531037beeec8300355555/5555555541037ceffd9300245555/5555555542138cfffea400245555/5555566653248cfffeb510245555/6555666654358ceeedb621245555/6666666654358bcccca732355666/66666666543479bbbb9643456666/7766666654335899997543456666/7766666654334677775434566667/7766666654333455554334566677/6766666655433344443345566677/6676666665544334444455666666"]], [3, 0, [-0.012, 0.008, "aa98778877887668aceeeedca89a/bba9877645677668acddcccb8779/ccba9864335677789bbbaaa86557/cccba97433567667889887765446/bcbbbb9644566655556666665445/abbbcca876665532234556677666/aaabcdca8776653101356789aa98/99abcdca988775300135789acccb/889bcdca888987310135778acddc/678acdc98899974101346679accb/5579bbb9889997421123456789aa/3457899999999753222345666789/33467778899a9864333456776789/434688899aabca8655568998889b/5568abbbbcdeeca8788abcba99ac/778acddccdeffdbaabcdeedb99bd/889bdedcbcdedbaaceeffedb99ac/99abdeca99aa9879ceeeedca989a/99acddb977776557abcbbbaa9888/99abcca876654345788899999877/89abcca987655444556778888888/78acddcba9877665456777778899/79bdedccccbaa98655688777899a/89cddcbcdddccca8767777789a99/9bccb989bdddddc987766679aa99/bbcb97679abbcdca87655579a988/bcca8655789accba875335799999/cdca7655668abcba975335799a99"]], [3, 2, [-0.03, 0.038, "5554337cffffd941146677776666/5554325adeedc951135677777766/66653237bcccca62124667777777/666532258bcccb73113566677777/777642137acddc94102455677777/777653115acddda6201245677776/7766531149deedb7300134567776/7666541149ceeed9410134567776/7666542138ceeeda610134567776/6666542137bdeedb720135667777/6666542126addddb730146777777/6666542126acddcb830146888877/66666532359cddcb830147888877/76666543348bdddc941147888877/66666654336adddca63246888777/666677652148ceddb85335787777/666677752127bdddca7434677666/666777753015acdccb8423566666/7667777530149ccddc9411466677/7777777531038bdddc9411367777/7777777531037bddeda511467777/7777777542126adeedb622467777/77777765421249cdddb842356777/66666665432126acddc952235667/666666655420159cdddb73124567/777766655420049cdeec94113567/777766666530049deeeda5213677/78776666653114aefffeb7324678"]]], "total_s": 179.8}
parameters: {"size_nm": [10.0, 30.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [47, 1802], "true_count": 209, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[238, 1876, 18.9, 5.0], [217, 1916, 24.1, 5.0], [188, 1632, 29.4, 5.0], [-146, 1910, 29.0, 5.0], [313, 1613, 19.1, 5.0], [442, 1963, 25.4, 5.0], [-246, 1463, 27.9, 5.0], [-414, 1808, 27.1, 5.0], [-23, 2266, 24.5, 5.0], [-511, 1850, 24.4, 5.0], [-367, 1355, 27.8, 5.0], [119, 2441, 23.0, 5.0], [740, 1777, 17.7, 5.0], [-210, 2469, 20.9, 5.0]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 0.007, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 113688.1, "contrast": 0.5039}
  {"beamShift": 0.031, "defocus_nm": -0.015, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 84808.2, "contrast": 0.1306}
  {"beamShift": 0.031, "defocus_nm": -0.022, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57569.2, "contrast": 0.0101}
  {"beamShift": 0.031, "defocus_nm": -0.103, "size": 4096, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 18004.9, "contrast": 0.0109}
  {"beamShift": 0.031, "defocus_nm": 2002.938, "size": 4096, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 17956.2, "contrast": 0.0142}
  {"beamShift": 0.031, "defocus_nm": 2002.955, "size": 1024, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 25425.5, "contrast": 0.0189}
  {"beamShift": 0.031, "defocus_nm": 2002.939, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 574093.6, "contrast": 0.0056}
  {"beamShift": 0.031, "defocus_nm": 2002.932, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 574218.7, "contrast": 0.0056}
  {"beamShift": 0.031, "defocus_nm": 2002.926, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 574263.8, "contrast": 0.0057}
  {"beamShift": 0.031, "defocus_nm": 2002.941, "size": 512, "lens_nm": 2000, "stage_xy_um": [2.03, 1.8], "mean": 574257.4, "contrast": 0.0057}
  {"beamShift": 0.031, "defocus_nm": 2002.938, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.06, 1.8], "mean": 574275.9, "contrast": 0.0053}
  {"beamShift": 0.031, "defocus_nm": 2002.918, "size": 512, "lens_nm": 2000, "stage_xy_um": [-1.95, 1.8], "mean": 574033.0, "contrast": 0.0058}
  {"beamShift": 0.031, "defocus_nm": 2002.9, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.04, 1.8], "mean": 573938.9, "contrast": 0.0058}
  {"beamShift": 0.031, "defocus_nm": 2002.894, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 3.8], "mean": 574395.0, "contrast": 0.0045}
  {"beamShift": 0.031, "defocus_nm": 2002.914, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.81], "mean": 574159.7, "contrast": 0.0051}
  {"beamShift": 0.031, "defocus_nm": 2002.969, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, -0.2], "mean": 574271.3, "contrast": 0.005}
  {"beamShift": 0.031, "defocus_nm": 2002.985, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.05, 1.79], "mean": 574441.5, "contrast": 0.0044}
  {"beamShift": 0.031, "defocus_nm": 2003.018, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.25, 1.8], "mean": 574188.3, "contrast": 0.0051}
  {"beamShift": 0.031, "defocus_nm": 2002.992, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.06, 1.8], "mean": 574259.1, "contrast": 0.0047}
  {"beamShift": 0.031, "defocus_nm": 2002.983, "size": 512, "lens_nm": 2000, "stage_xy_um": [0.06, 1.8], "mean": 574499.4, "contrast": 0.0044}
  {"beamShift": 0.031, "defocus_nm": 2002.994, "size": 1024, "lens_nm": 2000, "stage_xy_um": [0.06, 1.8], "mean": 25420.2, "contrast": 0.0189}

--- seed 2 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': -3.0023060268757553}
returned: {"beam8300": [[0.617, 143500, 0.0], [0.657, 86187, 0.0], [0.697, 57529, 0.998]], "px512": 13.962, "ov0": {"votes": 4, "deg": -13.0, "n_ok": 2, "A": [[-0.225, 0.9744], [0.9744, 0.225]], "b": [580.0, -660.0], "true_d|err,d,asp,c%": [[33.0, 156, 11.5, 1.4, -1.8], [36.0, 24, 11.5, 1.4, -1.8], [35.8, 180, 31.3, 1.0, -3.8], [34.6, 10, 6.5, 1.0, -1.9], [37.4, 16, 15.3, 1.7, -1.6], [44.9, 150, 20.5, 1.0, -2.7], [54.7, 145, 6.5, 1.0, -1.9], [41.4, 69, 6.5, 1.0, -1.9], [39.5, 237, 14.5, 2.5, -1.9], [26.3, 135, 6.5, 1.0, -1.9], [57.4, 141, 6.8, 1.3, -1.7], [41.6, 203, 11.8, 1.2, -2.2], [44.9, 137, 31.2, 1.1, -3.9], [36.4, 190, 11.8, 1.2, -2.2]], "px": 1.7452, "acq_s": 32.5, "proc_s": 2.9, "med": 18018, "sg": 0.00331, "n": 298, "tab_d_asp": [[30, 19, 14, 5, 0, 0], [39, 10, 7, 2, 3, 2], [17, 0, 0, 2, 1, 1], [31, 0, 0, 1, 0, 5], [8, 0, 0, 1, 1, 2], [3, 0, 0, 0, 0, 2]]}, "ov0_bin2": {"votes": 5, "deg": -14.0, "n_ok": 2, "A": [[-0.2419, 0.9703], [0.9703, 0.2419]], "b": [20.0, 600.0], "sg": 0.00321, "n": 305, "tab": [[15, 27, 34, 2, 0, 0], [31, 15, 10, 3, 1, 2], [16, 0, 0, 2, 1, 1], [30, 0, 0, 0, 1, 5], [9, 0, 0, 2, 0, 2], [3, 0, 0, 0, 0, 2]]}, "ov2": {"votes": 21, "deg": 7.0, "n_ok": 12, "A": [[0.1043, 1.0013], [0.9978, -0.1213]], "b": [-435.6, -442.3], "true_d|err,d,asp,c%": [[33.0, 10, 8.6, 2.5, -0.6], [36.0, 8, 45.6, 1.0, -0.0], [35.8, 12, 13.4, 1.4, 0.6], [34.6, 11, 32.8, 1.1, 0.1], [37.4, 9, 6.2, 2.0, -1.4], [44.9, 8, 36.8, 1.3, -2.3], [54.7, 12, 5.6, 1.6, 1.9], [41.4, 11, 21.1, 2.4, 0.1], [39.5, 145, 11.0, 1.6, 0.7], [26.3, 14, 6.2, 2.8, -0.2], [57.4, 15, 10.4, 1.1, -0.8], [41.6, 89, 16.8, 1.9, -0.1], [44.9, 11, 24.4, 3.2, 0.5], [36.4, 18, 16.8, 1.9, -0.1]], "px": 1.7452, "acq_s": 31.3, "proc_s": 3.8, "med": 17951, "sg": 0.00345, "n": 2047, "tab_d_asp": [[118, 86, 109, 54, 18, 9], [69, 74, 103, 65, 17, 17], [69, 31, 53, 85, 34, 7], [55, 16, 44, 61, 46, 1], [20, 1, 6, 19, 44, 3], [6, 0, 5, 5, 24, 2]]}, "m20_before": {"votes": 11, "deg": -2.0, "n_ok": 6, "A": [[-0.0447, 1.0166], [1.0032, 0.0259]], "b": [-117.6, -628.0]}, "stage": [["idle", 0, 0, 129, 97.1], [0, 0, 0, 1, 129, -954, -796, -954, -796, 101.7], [2000, 0, -168, -1516, 72, 1034, -796, 1034, -796, 108.3], [0, 0, 11, 88, 86, -944, -796, -944, -796, 112.8], [-2000, 0, 197, 1798, 67, -2954, -796, -2954, -796, 118.1], [0, 0, 11, 83, 97, -965, -796, -965, -796, 123.6], [0, 2000, -1381, 225, 83, -954, 1188, -954, 1188, 125.4], [0, 0, 675, -1, 79, -954, -781, -954, -781, 127.2], [0, -2000, 2204, -168, 54, -954, -2796, -954, -2796, 129.1], [0, 0, 688, -2, 81, -954, -809, -954, -809, 131.1], [200, 0, 656, -210, 87, -754, -796, -754, -796, 132.9], [0, 0, 674, -35, 69, -942, -796, -942, -796, 134.8], ["wait3", 673, -33, 83, -942, -796, 139.8]], "m20_after": {"votes": 13, "deg": -12.0, "n_ok": 6, "A": [[-0.2077, 1.0185], [0.984, 0.2154]], "b": [-895.4, -200.1]}, "stamps": [[2, 0, [-0.008, 0.008, "469a864467776677665543333334/57ab975567764455554433333223/579a976566542234444443333333/678a986444421123444444443334/7789875322221223444455555445/9987653212232234543345677655/b986432112443335653234688876/b964333224565346764234689988/a7532343346654578754457889aa/86422444445665678865678889ac/86433455544467788876788889ac/875433455434688877778998889b/9876322454357997667899988889/99a841146667ab97558aaa999999/89a96335789abb96458bbbbbbaa9/78aa866789bcca75458bcddddca9/67abba999abca865569bdeffeca9/57accbba99aa8667789bdefedba9/669ccba866776679aaaaabbcba98/778aba853345669bba988779aa97/8779a9742234679aa98765579a97/766799864334556777666657aba8/54469bb97655432234567778bcba/32359cedb976310002478989bdcb/42259dffdb96420002579aaacddd/64469dffeb9753222358abbbbcdd/8778adeedb9765433468accaaabb/9999abcccca9776545578aba8888"]], [2, 2, [-0.023, 0.03, "7787777766677888998876788876/6778888766667788998876777766/6788888776666678888776666666/6788887776666567777666666666/6789888776665445554455554556/6789888766665322332123322346/6788887654687532221001100134/77788876436ab965554212210123/77777765336adda9998655654333/776776542259ddcbccb989aa9864/777776532259bbbbbbba9accca75/777776533479a99999999aaba865/7777776545899877777888887655/6777776545788766677887765556/6777766434577766677877655567/6776654223567666778876555689/777654311468776678887665578a/7776542237998767788777777789/887765446acca877888778887667/777777679ceeca98898889986445/77778878adffecbaaa9999974224/667788779befeccccbaaaa852135/66777765579baaaccb99ab952246/667776532235556899779a963356/7666664310013234665458864456/7666665320123322454224665456/7666666543345544564223555556/7666776655567777776434565555"]], [3, 0, [-0.009, 0.009, "7655445567777899888888898888/87655555556668aaa876679aaaaa/877665555565579bb986679bbbbb/777666776676569bca97779abbbb/666656788887668aba9766799aaa/7775456888875568998655677778/8886445678865555666556666556/9987544567765554455678876545/888765456777665555678aa97557/77887777788777776678abb98789/87888999999889998889bcb988ab/99889abbbbbaaaa98889bcb989bd/aa99aabbccccba987678abb99ace/baa99abbcdddb97654569abaaacd/aa999aabcddca75433468abbaa9a/78889bccddca8643345789aa9766/6789cdeeedc97644456788887533/679bdfffedb97666666665554321/789bdffecba87677665433333222/999acddcaa875556543111123333/9899abbaa9864445431000134566/77889aaa99753455542101247899/6556788899753467765323469bbb/532345678985457999864468accb/421123469aa76579aa986568bcb9/63223458bdca75679a975458aa86/7545668adfeb7445898643468865/9767899bdfea6324787533457877"]], [3, 2, [-0.03, 0.047, "6666655555555555567775432345/6665554445555444456665321124/6555554444554443334555543223/6555554444444332112467887423/5555555544322211124679aca633/555555554321111224799abcb732/5555666542112344579aa99aa741/555666654335788778aa87789841/666666654469ccb9888766679950/66677665458beec9776655679961/66777765446addb8665555679973/667777653248cca7655555678985/666777652126bca76555556789a8/6666776531159ba7655555678abb/6556666642248a97655556678bdd/6556666653235898655556678bef/6666666664323699866566778bef/776666666521159ba87678878acd/776666655420049cb98899987788/766655555420039dda9899865554/665555555420049deb9777532333/655555555542249dda7654212344/655555666654357a975443222455/6665556677665556543444434556/6666666677766543333455555555/6666666677776654445566655555/6555566677766665566666665555/5544556667666666677777665666"]]], "total_s": 141.4}
parameters: {"size_nm": [20.0, 60.0], "aspect": [1.0, 1.6]}
true particles (the skill cannot see them): {"centre_nm": [-954, -796], "true_count": 437, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-787, -624, 33.0, 1.0], [-643, -666, 36.0, 1.0], [-1268, -943, 35.8, 1.0], [-549, -782, 37.4, 1.0], [-769, -1162, 34.6, 1.0], [-1259, -1101, 44.9, 1.0], [-865, -1271, 54.7, 1.0], [-715, -1220, 41.4, 1.0], [-852, -296, 39.5, 1.0], [-777, -1304, 26.3, 1.0], [-429, -620, 57.4, 1.0], [-634, -343, 41.6, 1.0], [-546, -374, 36.4, 1.0], [-1533, -929, 44.9, 1.0]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": -3.023, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 113787.3, "contrast": 0.5039}
  {"beamShift": 0.031, "defocus_nm": -3.015, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 84773.0, "contrast": 0.1306}
  {"beamShift": 0.031, "defocus_nm": -3.036, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 57569.6, "contrast": 0.0101}
  {"beamShift": 0.031, "defocus_nm": -3.023, "size": 4096, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 18015.4, "contrast": 0.0107}
  {"beamShift": 0.031, "defocus_nm": 2002.99, "size": 4096, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.8], "mean": 17946.8, "contrast": 0.014}
  {"beamShift": 0.031, "defocus_nm": 2002.958, "size": 1024, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.8], "mean": 25399.5, "contrast": 0.0187}
  {"beamShift": 0.031, "defocus_nm": 2002.954, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.8], "mean": 574405.1, "contrast": 0.0048}
  {"beamShift": 0.031, "defocus_nm": 2002.931, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.8], "mean": 574321.8, "contrast": 0.0049}
  {"beamShift": 0.031, "defocus_nm": 2002.892, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.8], "mean": 574438.8, "contrast": 0.0048}
  {"beamShift": 0.031, "defocus_nm": 2002.884, "size": 512, "lens_nm": 2000, "stage_xy_um": [1.03, -0.8], "mean": 573816.3, "contrast": 0.0052}
  {"beamShift": 0.031, "defocus_nm": 2002.901, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.94, -0.8], "mean": 573734.7, "contrast": 0.0051}
  {"beamShift": 0.031, "defocus_nm": 2002.924, "size": 512, "lens_nm": 2000, "stage_xy_um": [-2.95, -0.8], "mean": 573652.8, "contrast": 0.0053}
  {"beamShift": 0.031, "defocus_nm": 2002.934, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.97, -0.8], "mean": 573758.8, "contrast": 0.0051}
  {"beamShift": 0.031, "defocus_nm": 2002.932, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, 1.19], "mean": 573943.8, "contrast": 0.0047}
  {"beamShift": 0.031, "defocus_nm": 2002.949, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.78], "mean": 574059.2, "contrast": 0.0045}
  {"beamShift": 0.031, "defocus_nm": 2002.956, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -2.8], "mean": 573977.3, "contrast": 0.0049}
  {"beamShift": 0.031, "defocus_nm": 2002.972, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.95, -0.81], "mean": 574031.4, "contrast": 0.0046}
  {"beamShift": 0.031, "defocus_nm": 2002.978, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.75, -0.8], "mean": 574131.2, "contrast": 0.0042}
  {"beamShift": 0.031, "defocus_nm": 2002.972, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.94, -0.8], "mean": 574054.0, "contrast": 0.0047}
  {"beamShift": 0.031, "defocus_nm": 2002.988, "size": 512, "lens_nm": 2000, "stage_xy_um": [-0.94, -0.8], "mean": 574348.2, "contrast": 0.0045}
  {"beamShift": 0.031, "defocus_nm": 2002.982, "size": 1024, "lens_nm": 2000, "stage_xy_um": [-0.94, -0.8], "mean": 25396.4, "contrast": 0.0182}

# Your latest version (v05)
```python
SKILL = {"name": "find_particles", "task": "find_particles", "instrument": "TEM",
         "description": "Phase map and in-focus map of the whole box at low magnification, particle sizing, "
                        "image axes from single-axis stage moves",
         "parameters": {}}

import time
import math
import numpy as np
from scipy import ndimage as ndi
from scipy import fft as sfft
from skimage.measure import regionprops
from skimage.segmentation import watershed
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def wavelength_nm(volt):
    return 1.22643 / math.sqrt(volt * (1.0 + 0.978476e-6 * volt))


def flat(d, px, bg_nm=300.0):
    n = d.shape[0]
    k = max(1, n // 256)
    b = d.reshape(n // k, k, n // k, k).mean(axis=(1, 3))
    b = ndi.gaussian_filter(b, max(1.0, bg_nm / (px * k)))
    if k > 1:
        b = ndi.zoom(b, k, order=1, mode="nearest", grid_mode=True)
    return (d / np.maximum(b, 1.0) - 1.0).astype(np.float32)


def image_shift_nm(a, b, px):
    """Movement of the features from a to b, in nm (x, y), and the peak height in sigma."""
    n = a.shape[0]
    w = np.outer(np.hanning(n), np.hanning(n))
    fa = np.fft.fft2(ndi.gaussian_filter(flat(a, px), 0.7) * w)
    fb = np.fft.fft2(ndi.gaussian_filter(flat(b, px), 0.7) * w)
    c = np.real(np.fft.ifft2(fb * np.conj(fa)))
    k = np.unravel_index(np.argmax(c), c.shape)
    r = []
    for ax in (1, 0):
        e = [0, 0]
        e[ax] = 1
        cm = c[(k[0] - e[0]) % n, (k[1] - e[1]) % n]
        cp = c[(k[0] + e[0]) % n, (k[1] + e[1]) % n]
        o = 0.5 * (cm - cp) / min(cm - 2 * c[k] + cp, -1e-12)
        v = k[ax] if k[ax] < n // 2 else k[ax] - n
        r.append(float(v + o) * px)
    return np.array(r), float(c[k] / max(c.std(), 1e-12))


def solve_axes(moves):
    """moves: (axis, signed travel, shift, peak). Returns theta, det, spread in deg, number used."""
    best = None
    for det in (1.0, -1.0):
        th = []
        for axis, step, s, pk in moves:
            if pk < 8 or np.hypot(*s) < 0.3 * abs(step):
                continue
            d = -s * np.sign(step)
            a = math.atan2(d[1], d[0])
            if axis == 1:
                a -= det * math.pi / 2
            th.append((axis, a))
        if len(th) < 2 or len(set(q[0] for q in th)) < 2:
            continue
        ang = np.array([q[1] for q in th])
        # consensus: the estimate with the most neighbours within 1.5 degrees
        diff = np.angle(np.exp(1j * (ang[:, None] - ang[None, :])))
        near = np.abs(diff) < math.radians(1.5)
        i = int(np.argmax(near.sum(axis=1)))
        use = near[i]
        if len(set(th[j][0] for j in np.nonzero(use)[0])) < 2:
            continue                          # both stage axes must agree
        rel = -diff[i][use]
        theta = float(ang[i] + rel.mean())
        cand = (int(use.sum()), -float(np.degrees(rel.std())), theta, det)
        if best is None or cand[:2] > best[:2]:
            best = cand
    if best is None:
        return None
    return best[2], best[3], -best[1], best[0]


def phase_map(plus, minus, px, lam, df_nm, reg_nm):
    """Regularised inversion of the defocus difference: projected phase."""
    g = flat(plus, px) - flat(minus, px)
    n = g.shape[0]
    F = sfft.rfft2(g, workers=-1)
    qy = sfft.fftfreq(n, px).astype(np.float32)[:, None]
    qx = sfft.rfftfreq(n, px).astype(np.float32)[None, :]
    q2 = qy ** 2 + qx ** 2
    chi = math.pi * lam * df_nm * q2
    s = np.where(chi < math.pi / 2, np.sin(np.minimum(chi, math.pi / 2)), 1.0)
    chi_r = math.pi * lam * df_nm / reg_nm ** 2
    F *= np.exp(-2 * math.pi ** 2 * px ** 2 * q2) / (4.0 * (s + chi_r))
    F[0, 0] = 0
    t = sfft.irfft2(F, s=g.shape, workers=-1).astype(np.float32)
    t -= float(np.median(t[::5, ::5]))
    sg = 1.4826 * float(np.median(np.abs(t[::5, ::5])))
    return t, sg


def shape_of(r):
    yy, xx = np.nonzero(r)
    ev = np.linalg.eigvalsh(np.cov(np.vstack([xx, yy])) + np.eye(2) / 12.0)
    return xx, yy, ev, math.sqrt(ev[1] / max(ev[0], 1e-6))


def measure(r, oy, ox, peak, px):
    xx, yy, ev, asp_m = shape_of(r)
    a = float(len(yy))
    d_area = 2.0 * math.sqrt(a / math.pi) * px
    if asp_m > 1.6:
        length = math.sqrt(12.0 * ev[1]) * px
        width = a * px * px / length
        width = math.sqrt(max(width ** 2 - (2 * px) ** 2, 0.25 * width ** 2))
        length = max(length - px, width)
        asp = length / width
        dia = (1.5 * width ** 2 * length) ** (1.0 / 3.0)   # volume-equivalent sphere
    else:
        asp, dia = asp_m, d_area
    return [float(xx.mean()) + ox, float(yy.mean()) + oy, dia, asp, peak, d_area]


def detect_dark(d, px):
    """Strongly absorbing particles (Au) in the focused image."""
    f = ndi.gaussian_filter(flat(d, px), 1.5)
    f -= float(np.median(f[::5, ::5]))
    sg = 1.4826 * float(np.median(np.abs(f[::5, ::5])))
    lab, n = ndi.label(f < -6.0 * sg)
    H, W = f.shape
    res = []
    for i, sl in enumerate(ndi.find_objects(lab)):
        y0, y1 = max(0, sl[0].start - 4), min(H, sl[0].stop + 4)
        x0, x1 = max(0, sl[1].start - 4), min(W, sl[1].stop + 4)
        if y0 == 0 or x0 == 0 or y1 == H or x1 == W:
            continue
        own = lab[y0:y1, x0:x1] == i + 1
        c = np.where(own | (lab[y0:y1, x0:x1] == 0), -f[y0:y1, x0:x1], 0.0)
        pk = float(c[own].max())
        l2 = ndi.label(c > max(0.3 * pk, 3.0 * sg))[0]
        r = l2 == l2[np.unravel_index(int(np.argmax(np.where(own, c, 0))), c.shape)]
        r = ndi.binary_fill_holes(r)
        if r.sum() < 12:
            continue
        xx, yy, ev, asp = shape_of(r)
        if asp > 1.6:
            continue                          # edge fringe or touching pair: leave to the phase map
        # chord of a sphere at 30 % of its full thickness; remove the smoothing width
        dia = 2.0 * math.sqrt(r.sum() / math.pi) * px / 0.954
        dia = math.sqrt(max(dia ** 2 - (2.0 * px) ** 2, 0.25 * dia ** 2))
        res.append([float(xx.mean()) + x0, float(yy.mean()) + y0, dia, asp, pk, dia])
    return np.array(res, float).reshape(-1, 6), sg


def detect(t, sg, px, min_nm):
    base = 3.5 * sg
    lab, n = ndi.label(t > base)
    minpx = max(8, int(0.3 * math.pi / 4 * (min_nm / px) ** 2))
    sizes = np.bincount(lab.ravel(), minlength=n + 1)
    H, W = t.shape
    res = []
    for i, sl in enumerate(ndi.find_objects(lab)):
        if sl is None or sizes[i + 1] < minpx:
            continue
        y0, y1 = max(0, sl[0].start - 3), min(H, sl[0].stop + 3)
        x0, x1 = max(0, sl[1].start - 3), min(W, sl[1].stop + 3)
        if y0 == 0 or x0 == 0 or y1 == H or x1 == W:
            continue
        tc = t[y0:y1, x0:x1]
        work = np.where(lab[y0:y1, x0:x1] == i + 1, tc, 0.0)
        for it in range(8):
            j = np.unravel_index(int(np.argmax(work)), work.shape)
            pk = float(work[j])
            if pk < 1.2 * base:
                break
            l2 = ndi.label(work > max(base, 0.35 * pk))[0]
            r = l2 == l2[j]
            q = float(np.percentile(work[r], 75))
            l2 = ndi.label(work > min(max(base, 0.4 * q), 0.95 * pk))[0]
            r = l2 == l2[j]
            work[ndi.binary_dilation(r, iterations=2)] = 0.0
            r = ndi.binary_fill_holes(r)
            if r.sum() < minpx:
                continue
            sol = float(regionprops(r.astype(np.uint8))[0].solidity)
            if it > 0 and sol < 0.75:
                continue                      # rim left over from a stronger neighbour
            parts = [r]
            if sol < 0.85:
                dist = ndi.distance_transform_edt(np.pad(r, 1))[1:-1, 1:-1]
                mk, nm = ndi.label(dist > 0.65 * dist.max())
                if nm > 1:
                    ws = watershed(-dist, mk, mask=r)
                    parts = [ws == k for k in range(1, nm + 1)]
            for p in parts:
                if p.sum() >= minpx:
                    res.append(measure(p, y0, x0, q, px))
    return np.array(res, float).reshape(-1, 6)


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    size_nm = [float(v) for v in params.get("size_nm", [10.0, 60.0])]
    aspect = [float(v) for v in params.get("aspect", [1.0, 50.0])]
    foc = m.optics.focusing.tem
    # diagnostics first, the long position list last
    out = {"verified": False}
    positions = []

    def finish():
        out["total_s"] = round(time.time() - t0, 1)
        out["positions_nm"] = positions
        return out

    def grab(size, exp):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        return np.asarray(r.data, dtype=np.float32), r.metadata.binary_result.pixel_size.x * 1e9

    def setmag(target):
        v = list(m.optics.magnification.available_values)
        i = int(np.argmin([abs(math.log(x.nominal / target)) for x in v]))
        m.optics.magnification.value = v[i]

    def pos():
        p = m.specimen.stage.position
        return np.array([p.x * 1e9, p.y * 1e9])

    def light():
        d, px = grab(512, 0.2)
        s = ndi.gaussian_filter(d, 4)
        c = float(np.median(s[206:306, 206:306]))
        ok = c > 200 and np.percentile(s, 0.5) > 0.9 * c and np.percentile(s, 99.5) < 1.15 * c
        return bool(ok), c

    p0 = m.specimen.stage.position
    x0, y0 = p0.x, p0.y
    start = np.array([x0 * 1e9, y0 * 1e9])
    d0 = foc.defocus
    i0 = m.optics.intensity
    mag0 = m.optics.magnification.value
    moved = False
    ish = None

    try:
        # 0. an image shift left on would displace the view from the stage axis
        try:
            q = m.optics.deflectors.image_shift
            out["ish_nm"] = [round(q.x * 1e9, 1), round(q.y * 1e9, 1)]
            if abs(q.x) + abs(q.y) > 1e-10:
                old = (q.x, q.y)
                m.optics.deflectors.image_shift = Point(0.0, 0.0)
                ish = old
        except Exception:
            out["ish_nm"] = None

        # 1. spread the beam until it lights the whole low-magnification field evenly
        setmag(8300)
        lit, c = False, 0.0
        for st in (0.24, 0.30, 0.37, 0.45, 0.52, -0.15, -0.25, -0.35):
            v = i0 + st
            if not 0.02 < v < 0.99:
                continue
            m.optics.intensity = v
            lit, c = light()
            if lit:
                break
        if not lit:
            out["reason"] = "could not light the field evenly"
            return finish()
        rate = c / 0.2                        # counts per 512 pixel per s

        # 2. focus: image variance is symmetric about true focus
        setmag(50000)
        centre, focus_ok = 0.0, False
        for attempt in range(4):
            ks = np.array([-6.0, -3.0, 0.0, 3.0, 6.0])
            va = []
            for k in ks:
                foc.defocus = d0 + (centre + k) * 1e-6
                d, px = grab(512, 0.5)
                f = ndi.gaussian_filter(flat(d, px), 1.0)
                va.append(float(f[20:-20, 20:-20].var()))
            co = np.polyfit(ks, va, 2)
            vert = float(-co[1] / (2 * co[0])) if co[0] > 0 else None
            if vert is not None and abs(vert) < 2.0:
                centre += vert
                focus_ok = True
                break
            if vert is not None and abs(vert) < 6.0:
                centre += vert
            else:
                centre += float(ks[int(np.argmin(va))])
        if not focus_ok:
            centre = 0.0
        out["focus"] = [round(centre, 2), focus_ok]

        # 3. overviews of the whole box, before any stage move
        setmag(8300)
        df = 4.0
        exp = float(np.clip(9000.0 * 64.0 / max(rate, 1.0), 0.5, 4.0))
        foc.defocus = d0 + centre * 1e-6
        infoc, px = grab(4096, exp)
        foc.defocus = d0 + (centre + df) * 1e-6
        plus, px = grab(4096, exp)
        foc.defocus = d0 + (centre - df) * 1e-6
        minus, px = grab(4096, exp)

        # 4. image axes: every move changes one stage axis only, and each frame is
        #    compared with the one just before it, so errors in travel do not turn the axes
        exp2 = float(np.clip(1.0e5 / max(rate, 1.0), 0.2, 2.0))
        sol = None
        moves = []
        prev, pxs = grab(512, exp2)
        for step in (1500.0, 800.0):
            for axis, off in ((0, step), (1, step), (0, 0.0), (1, 0.0)):
                r0 = pos()
                moved = True
                if axis == 0:
                    m.specimen.stage.absolute_move(StagePosition(x=x0 + off * 1e-9))
                else:
                    m.specimen.stage.absolute_move(StagePosition(y=y0 + off * 1e-9))
                r1 = pos()
                cur, pxs = grab(512, exp2)
                s, pk = image_shift_nm(prev, cur, pxs)
                moves.append((axis, float((r1 - r0)[axis]), s, pk))
                prev = cur
            sol = solve_axes(moves)
            if sol is not None and sol[3] >= 3:
                break
        out["mv"] = [[a, round(st), round(float(s[0])), round(float(s[1])), round(pk)]
                     for a, st, s, pk in moves]
        if sol is None:
            out["reason"] = "image axes could not be measured"
            return finish()
        theta, det, spread, used = sol
        ax = np.array([math.cos(theta), math.sin(theta)])
        ay = det * np.array([-ax[1], ax[0]])
        A = np.column_stack([ax, ay])         # specimen -> image, orthonormal
        out["axes"] = [round(math.degrees(theta), 2), det, round(spread, 2), used]
        good_moves = [(st, float(np.hypot(*s))) for a, st, s, pk in moves if pk >= 8]
        stage_err = max(abs(n - abs(st)) for st, n in good_moves)

        # 5. absorbing particles in focus, then the phase map for the weak ones
        dark, dsg = detect_dark(infoc, px)
        lam = wavelength_nm(float(m.optics.acceleration_voltage.value))
        reg = float(np.clip(3.0 * size_nm[1], 90.0, 200.0))
        t, sg = phase_map(plus, minus, px, lam, df * 1000.0, reg)
        # an absorbing particle must also have positive phase: this fixes the sign
        sign = 0.0
        if len(dark) >= 3:
            strong = dark[np.argsort(-dark[:, 4])[:40]]
            iy = np.round(strong[:, 1]).astype(int)
            ix = np.round(strong[:, 0]).astype(int)
            sign = float(np.median(t[iy, ix])) / max(sg, 1e-9)
            if sign < -2.0:
                t = -t
        ph = detect(t, sg, px, size_nm[0])
        if len(dark) and len(ph):
            dist = np.hypot(ph[:, None, 0] - dark[None, :, 0], ph[:, None, 1] - dark[None, :, 1]) * px
            ph = ph[~(dist < 0.6 * dark[None, :, 2] + 3.0).any(axis=1)]
        allp = np.vstack([dark, ph])
        out["n"] = [len(dark), len(ph), round(dsg, 4), round(sg, 4), round(sign, 1)]
        if len(allp) == 0:
            out["reason"] = "no particles seen"
            return finish()

        u = (allp[:, :2] - (t.shape[0] - 1) / 2.0) * px
        s = u @ A                             # A is orthonormal: inverse = transpose
        dia, asp = allp[:, 2], allp[:, 3]
        # a tilted needle looks shorter than it is, so its lower limit is relaxed
        lo = 0.0 if aspect[0] <= 1.2 else 1.0 + 0.4 * (aspect[0] - 1.0)
        hi = aspect[1] * 1.15
        inbox = (np.abs(s[:, 0]) <= 3000) & (np.abs(s[:, 1]) <= 3000)
        good = inbox & (dia >= size_nm[0]) & (dia <= size_nm[1]) & (asp >= lo) & (asp <= hi)
        p = s[good] + start
        order = np.argsort(np.hypot(s[good][:, 0], s[good][:, 1]))
        p = p[order]
        out["sel"] = ";".join("%d,%d" % (round(float(a)), round(float(b))) for a, b in p[:45])
        positions = [[round(float(a), 1), round(float(b), 1)] for a, b in p]
        out["tab"] = np.histogram2d(
            dia[inbox], asp[inbox],
            bins=[[0, 10, 20, 30, 45, 60, 1e4], [0, 1.3, 1.6, 2.2, 3, 4, 1e4]])[0].astype(int).tolist()

        # absolute positions are only as good as the stage reading
        out["stage_err_nm"] = round(float(stage_err), 1)
        tol = 0.25 * (size_nm[0] + size_nm[1]) + 5.0
        out["verified"] = bool(focus_ok and used >= 3 and spread < 0.5
                               and len(p) >= 3 and stage_err < tol)
        if stage_err >= tol:
            out["reason"] = "view does not follow the stage reading; absolute position is uncertain"
    except Exception as e:
        out["error"] = repr(e)[:300]
        out["verified"] = False
    finally:
        foc.defocus = d0
        m.optics.intensity = i0
        m.optics.magnification.value = mag0
        if ish is not None:
            m.optics.deflectors.image_shift = Point(ish[0], ish[1])
        if moved:
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
    return finish()

```

# Evidence
## Train seeds
pass rate 0.00, mean time 54.5 s, score 0.000
seed 1: FAIL, 50.1 s, 14 images, check {"true": 209, "found": 419, "matched": 2, "f1": 0.006369426751592357}
seed 2: FAIL, 47.9 s, 14 images, check {"true": 437, "found": 189, "matched": 5, "f1": 0.015974440894568693}
seed 3: FAIL, 60.5 s, 14 images, check {"true": 239, "found": 391, "matched": 5, "f1": 0.015873015873015872}
seed 4: FAIL, 53.5 s, 14 images, check {"true": 149, "found": 38, "matched": 0, "f1": 0.0}
seed 5: FAIL, 60.7 s, 14 images, check {"true": 445, "found": 212, "matched": 9, "f1": 0.027397260273972605}

--- seed 1 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.008008085894365304}
returned: {"verified": false, "ish_nm": [0.0, 0.0], "focus": [0.14, true], "mv": [[0, 1486, -152, -1371, 70], [1, 1500, -1325, 145, 65], [0, -1473, 125, 1133, 85], [1, -1489, 1133, -125, 79]], "axes": [83.71, -1.0, 0.03, 4], "n": [125, 1805, 0.0046, 0.1067, 1.1], "sel": "142,1882;241,1767;267,1862;192,2126;-3,2156;172,2166;422,1644;-194,2159;-413,1605;396,2212;580,1699;590,1720;569,1625;-461,2054;568,1502;296,1250;655,1883;675,1918;581,1420;-75,2456;696,1961;-555,2100;-20,2472;-458,1346;693,2027;591,1383;-348,1199;-67,2516;743,2061;-585,2209;622,1297;311,1056;-113,1016;-298,2551;366,2565;94,975;656,1226;790,2188;-543,1149;242,2661;811,2253;72,2689;690,1166;-846,1959;287,915", "tab": [[155, 55, 25, 30,
parameters: {"size_nm": [10.0, 30.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [47, 1802], "true_count": 209, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[238, 1876, 18.9, 5.0], [217, 1916, 24.1, 5.0], [188, 1632, 29.4, 5.0], [-146, 1910, 29.0, 5.0], [313, 1613, 19.1, 5.0], [442, 1963, 25.4, 5.0], [-246, 1463, 27.9, 5.0], [-414, 1808, 27.1, 5.0], [-23, 2266, 24.5, 5.0], [-511, 1850, 24.4, 5.0], [-367, 1355, 27.8, 5.0], [119, 2441, 23.0, 5.0], [740, 1777, 17.7, 5.0], [-210, 2469, 20.9, 5.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[1213, -873, -4, -12], [554, 2816, 14, 3], [2535, 1850, 2, 17], [487, -215, 23, -1], [267, 1862, -29, 14], [2636, 547, 32, 6], [-1733, 3049, 20, -26], [1181, 202, -34, -16], [2320, 996, -181, -514], [-1027, 2029, 517, -179], [2358, 1017, 310, -463], [2530, 1174, 213, 522], [2580, 1143, 163, 553], [-1694, 2157, 237, -531]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": -0.002, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57632.1, "contrast": 0.0101}
  {"beamShift": 0.031, "defocus_nm": -6002.988, "size": 512, "lens_nm": -6000, "stage_xy_um": [0.05, 1.8], "mean": 3966.0, "contrast": 0.0565}
  {"beamShift": 0.031, "defocus_nm": -2996.987, "size": 512, "lens_nm": -3000, "stage_xy_um": [0.05, 1.8], "mean": 3946.1, "contrast": 0.0451}
  {"beamShift": 0.031, "defocus_nm": 3.017, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 3922.0, "contrast": 0.0394}
  {"beamShift": 0.031, "defocus_nm": 3003.013, "size": 512, "lens_nm": 3000, "stage_xy_um": [0.05, 1.8], "mean": 3902.1, "contrast": 0.0452}
  {"beamShift": 0.031, "defocus_nm": 6003.002, "size": 512, "lens_nm": 6000, "stage_xy_um": [0.05, 1.8], "mean": 3882.7, "contrast": 0.0571}
  {"beamShift": 0.031, "defocus_nm": 137.775, "size": 4096, "lens_nm": 141, "stage_xy_um": [0.05, 1.8], "mean": 8988.5, "contrast": 0.0145}
  {"beamShift": 0.031, "defocus_nm": 4143.784, "size": 4096, "lens_nm": 4141, "stage_xy_um": [0.05, 1.8], "mean": 8926.6, "contrast": 0.024}
  {"beamShift": 0.031, "defocus_nm": -3862.213, "size": 4096, "lens_nm": -3859, "stage_xy_um": [0.05, 1.8], "mean": 9047.7, "contrast": 0.0229}
  {"beamShift": 0.031, "defocus_nm": -3862.205, "size": 512, "lens_nm": -3859, "stage_xy_um": [0.05, 1.8], "mean": 100498.1, "contrast": 0.0118}
  {"beamShift": 0.031, "defocus_nm": -3862.211, "size": 512, "lens_nm": -3859, "stage_xy_um": [1.53, 1.8], "mean": 100476.1, "contrast": 0.0114}
  {"beamShift": 0.031, "defocus_nm": -3862.197, "size": 512, "lens_nm": -3859, "stage_xy_um": [1.53, 3.3], "mean": 100479.8, "contrast": 0.0111}
  {"beamShift": 0.031, "defocus_nm": -3862.195, "size": 512, "lens_nm": -3859, "stage_xy_um": [0.06, 3.3], "mean": 100490.9, "contrast": 0.0105}
  {"beamShift": 0.031, "defocus_nm": -3862.186, "size": 512, "lens_nm": -3859, "stage_xy_um": [0.06, 1.81], "mean": 100474.2, "contrast": 0.0104}

--- seed 2 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 3.0390703270212707}
returned: {"verified": false, "ish_nm": [0.0, 0.0], "focus": [0.0, true], "mv": [[0, 1484, -123, -1105, 87], [1, 1489, -1351, 150, 75], [0, -1473, 163, 1482, 72], [1, -1475, 1361, -150, 68]], "axes": [83.68, -1.0, 0.02, 4], "n": [140, 855, 0.0046, 0.2125, 1.3], "sel": "-974,-853;-1040,-752;-793,-863;-1265,-897;-614,-1027;-608,-390;-590,-1217;-1036,-1349;-1362,-1190;-1376,-419;-1100,-206;-607,-177;-981,-1530;-1200,-1622;-45,-817;-1731,-247;-1164,-1772;-694,-1779;-1490,-1687;-1956,-391;-1751,-68;-219,-1623;-2036,-552;-1870,-169;-2017,-437;-2119,-710;-1374,295;-775,-1998;245,-658;-1373,-1940;-20,-1578;139,-1371;241,-466;16,-1613;189,-264;-1271,418;-701,-2082;-1973,-1619;-1991,-1629;413,-825;-2253,-376;-1
parameters: {"size_nm": [20.0, 60.0], "aspect": [1.0, 1.6]}
true particles (the skill cannot see them): {"centre_nm": [-954, -806], "true_count": 437, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-787, -624, 33.0, 1.0], [-643, -666, 36.0, 1.0], [-1268, -943, 35.8, 1.0], [-769, -1162, 34.6, 1.0], [-549, -782, 37.4, 1.0], [-1259, -1101, 44.9, 1.0], [-865, -1271, 54.7, 1.0], [-715, -1220, 41.4, 1.0], [-852, -296, 39.5, 1.0], [-777, -1304, 26.3, 1.0], [-429, -620, 57.4, 1.0], [-634, -343, 41.6, 1.0], [-1533, -929, 44.9, 1.0], [-546, -374, 36.4, 1.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[1755, -3433, -1, -2], [-3472, -2817, 1, 6], [-2132, -3290, 19, -5], [1012, -454, 3, 27], [-45, -817, 24, 13], [-981, -3219, 26, -10], [1710, -3126, 28, -12], [-2530, 876, 12, 29], [-1156, 2104, -419, -329], [2046, 1097, -49, -531], [1396, 1703, -536, 377], [1937, 1257, 61, -691], [1594, 2104, -733, -25], [1940, 1340, 57, -774]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 3.041, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 57632.9, "contrast": 0.01}
  {"beamShift": 0.031, "defocus_nm": -6002.954, "size": 512, "lens_nm": -6000, "stage_xy_um": [-0.95, -0.81], "mean": 3969.3, "contrast": 0.0577}
  {"beamShift": 0.031, "defocus_nm": -2996.953, "size": 512, "lens_nm": -3000, "stage_xy_um": [-0.95, -0.81], "mean": 3949.0, "contrast": 0.0445}
  {"beamShift": 0.031, "defocus_nm": 3.048, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 3923.9, "contrast": 0.0385}
  {"beamShift": 0.031, "defocus_nm": 3003.04, "size": 512, "lens_nm": 3000, "stage_xy_um": [-0.95, -0.81], "mean": 3904.3, "contrast": 0.0449}
  {"beamShift": 0.031, "defocus_nm": 6003.038, "size": 512, "lens_nm": 6000, "stage_xy_um": [-0.95, -0.81], "mean": 3885.1, "contrast": 0.0589}
  {"beamShift": 0.031, "defocus_nm": -1.175, "size": 4096, "lens_nm": 2, "stage_xy_um": [-0.95, -0.81], "mean": 8996.8, "contrast": 0.0142}
  {"beamShift": 0.031, "defocus_nm": 4004.845, "size": 4096, "lens_nm": 4002, "stage_xy_um": [-0.95, -0.81], "mean": 8936.6, "contrast": 0.0232}
  {"beamShift": 0.031, "defocus_nm": -4001.179, "size": 4096, "lens_nm": -3998, "stage_xy_um": [-0.95, -0.81], "mean": 9062.6, "contrast": 0.0231}
  {"beamShift": 0.031, "defocus_nm": -4001.186, "size": 512, "lens_nm": -3998, "stage_xy_um": [-0.95, -0.81], "mean": 100624.9, "contrast": 0.0103}
  {"beamShift": 0.031, "defocus_nm": -4001.186, "size": 512, "lens_nm": -3998, "stage_xy_um": [0.53, -0.81], "mean": 100592.8, "contrast": 0.011}
  {"beamShift": 0.031, "defocus_nm": -4001.162, "size": 512, "lens_nm": -3998, "stage_xy_um": [0.53, 0.68], "mean": 100608.8, "contrast": 0.0104}
  {"beamShift": 0.031, "defocus_nm": -4001.168, "size": 512, "lens_nm": -3998, "stage_xy_um": [-0.94, 0.68], "mean": 100627.2, "contrast": 0.0097}
  {"beamShift": 0.031, "defocus_nm": -4001.175, "size": 512, "lens_nm": -3998, "stage_xy_um": [-0.94, -0.79], "mean": 100631.1, "contrast": 0.0098}

--- seed 3 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 3.0402856957357978}
returned: {"verified": false, "ish_nm": [0.0, 0.0], "focus": [-0.11, true], "mv": [[0, 1488, -137, -1231, 84], [1, 1493, -1433, 157, 74], [0, -1476, 140, 1273, 87], [1, -1476, 1320, -144, 77]], "axes": [83.73, -1.0, 0.04, 4], "n": [178, 1722, 0.0046, 0.1074, -1.3], "sel": "-1917,-1119;-1682,-1391;-1542,-695;-2040,-969;-1257,-1098;-1794,-647;-1760,-1511;-1648,-1529;-2188,-1032;-2151,-1392;-1440,-1616;-1153,-718;-1372,-1591;-1151,-645;-2260,-723;-2285,-709;-930,-1163;-928,-1194;-2018,-1710;-1771,-1797;-1992,-1780;-2446,-1233;-2077,-1748;-976,-1527;-1623,-212;-2505,-1089;-1208,-1774;-948,-570;-2095,-1805;-2379,-1542;-1744,-130;-849,-593;-1478,-1973;-1102,-1865;-1938,-2047;-1764,-23;-2180,-2061;-2176,-209
parameters: {"size_nm": [10.0, 30.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [-1657, -1053], "true_count": 239, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-1598, -1243, 23.2, 5.0], [-1496, -1218, 17.4, 5.0], [-1898, -984, 22.6, 5.0], [-1914, -999, 11.5, 5.0], [-1505, -704, 15.5, 5.0], [-1274, -1236, 24.8, 5.0], [-1950, -672, 27.5, 5.0], [-1441, -1483, 23.2, 5.0], [-1924, -1491, 15.2, 5.0], [-1149, -968, 25.4, 5.0], [-1187, -829, 23.9, 5.0], [-1421, -558, 24.6, 5.0], [-1691, -472, 23.6, 5.0], [-2006, -527, 28.0, 5.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[-2484, 1721, 8, -1], [-3051, -1216, -9, 5], [-2935, -1812, -11, 3], [-2095, -1805, 5, -11], [-720, -3616, -2, 15], [-1261, -2554, 4, 20], [-2446, -1233, 8, -19], [-2377, 1260, 8, -20], [-4163, -284, 6, 502], [1250, 1841, -510, -65], [-4180, -299, 22, 517], [-4317, -490, 60, -537], [-4359, -284, 201, 502], [1105, -4042, -35, 590]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 3.048, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 57633.9, "contrast": 0.01}
  {"beamShift": 0.031, "defocus_nm": -6002.964, "size": 512, "lens_nm": -6000, "stage_xy_um": [-1.66, -1.05], "mean": 3974.1, "contrast": 0.0541}
  {"beamShift": 0.031, "defocus_nm": -2996.962, "size": 512, "lens_nm": -3000, "stage_xy_um": [-1.66, -1.05], "mean": 3950.0, "contrast": 0.0437}
  {"beamShift": 0.031, "defocus_nm": 3.037, "size": 512, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 3929.3, "contrast": 0.0387}
  {"beamShift": 0.031, "defocus_nm": 3003.031, "size": 512, "lens_nm": 3000, "stage_xy_um": [-1.66, -1.05], "mean": 3909.5, "contrast": 0.0438}
  {"beamShift": 0.031, "defocus_nm": 6003.031, "size": 512, "lens_nm": 6000, "stage_xy_um": [-1.66, -1.05], "mean": 3889.6, "contrast": 0.0559}
  {"beamShift": 0.031, "defocus_nm": -115.024, "size": 4096, "lens_nm": -112, "stage_xy_um": [-1.66, -1.05], "mean": 9014.8, "contrast": 0.0143}
  {"beamShift": 0.031, "defocus_nm": 3891.013, "size": 4096, "lens_nm": 3888, "stage_xy_um": [-1.66, -1.05], "mean": 8957.2, "contrast": 0.0229}
  {"beamShift": 0.031, "defocus_nm": -4114.975, "size": 4096, "lens_nm": -4112, "stage_xy_um": [-1.66, -1.05], "mean": 9075.9, "contrast": 0.0236}
  {"beamShift": 0.031, "defocus_nm": -4114.968, "size": 512, "lens_nm": -4112, "stage_xy_um": [-1.66, -1.05], "mean": 100765.4, "contrast": 0.0119}
  {"beamShift": 0.031, "defocus_nm": -4114.969, "size": 512, "lens_nm": -4112, "stage_xy_um": [-0.17, -1.05], "mean": 100746.8, "contrast": 0.0102}
  {"beamShift": 0.031, "defocus_nm": -4114.978, "size": 512, "lens_nm": -4112, "stage_xy_um": [-0.17, 0.44], "mean": 100748.8, "contrast": 0.0101}
  {"beamShift": 0.031, "defocus_nm": -4114.994, "size": 512, "lens_nm": -4112, "stage_xy_um": [-1.65, 0.44], "mean": 100711.0, "contrast": 0.0117}
  {"beamShift": 0.031, "defocus_nm": -4114.996, "size": 512, "lens_nm": -4112, "stage_xy_um": [-1.65, -1.04], "mean": 100718.5, "contrast": 0.0114}

# Best version so far (v04), better than the latest
```python
SKILL = {"name": "find_particles", "task": "find_particles", "instrument": "TEM",
         "description": "Two-defocus phase map of the whole box at low magnification, particle sizing, "
                        "image axes from stage moves",
         "parameters": {}}

import time
import math
import numpy as np
from scipy import ndimage as ndi
from scipy import fft as sfft
from skimage.measure import regionprops
from skimage.segmentation import watershed
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def wavelength_nm(volt):
    return 1.22643 / math.sqrt(volt * (1.0 + 0.978476e-6 * volt))


def flat(d, px, bg_nm=300.0):
    n = d.shape[0]
    k = max(1, n // 256)
    b = d.reshape(n // k, k, n // k, k).mean(axis=(1, 3))
    b = ndi.gaussian_filter(b, max(1.0, bg_nm / (px * k)))
    if k > 1:
        b = ndi.zoom(b, k, order=1, mode="nearest", grid_mode=True)
    return (d / np.maximum(b, 1.0) - 1.0).astype(np.float32)


def image_shift(a, b, px):
    """Movement of the features from a to b, in nm (x, y), and the peak height in sigma."""
    n = a.shape[0]
    w = np.outer(np.hanning(n), np.hanning(n))
    fa = np.fft.fft2(ndi.gaussian_filter(flat(a, px), 0.7) * w)
    fb = np.fft.fft2(ndi.gaussian_filter(flat(b, px), 0.7) * w)
    c = np.real(np.fft.ifft2(fb * np.conj(fa)))
    k = np.unravel_index(np.argmax(c), c.shape)
    r = []
    for ax in (1, 0):
        e = [0, 0]
        e[ax] = 1
        cm = c[(k[0] - e[0]) % n, (k[1] - e[1]) % n]
        cp = c[(k[0] + e[0]) % n, (k[1] + e[1]) % n]
        o = 0.5 * (cm - cp) / min(cm - 2 * c[k] + cp, -1e-12)
        v = k[ax] if k[ax] < n // 2 else k[ax] - n
        r.append(float(v + o) * px)
    return np.array(r), float(c[k] / max(c.std(), 1e-12))


def phase_map(plus, minus, px, lam, df_nm):
    """Regularised inversion of the defocus difference: projected phase, particles positive."""
    g = flat(plus, px) - flat(minus, px)
    n = g.shape[0]
    F = sfft.rfft2(g, workers=-1)
    qy = sfft.fftfreq(n, px).astype(np.float32)[:, None]
    qx = sfft.rfftfreq(n, px).astype(np.float32)[None, :]
    q2 = qy ** 2 + qx ** 2
    chi = math.pi * lam * df_nm * q2
    s = np.where(chi < math.pi / 2, np.sin(np.minimum(chi, math.pi / 2)), 1.0)
    chi_r = math.pi * lam * df_nm / 300.0 ** 2
    F *= np.exp(-2 * math.pi ** 2 * px ** 2 * q2) / (4.0 * (s + chi_r))
    F[0, 0] = 0
    t = sfft.irfft2(F, s=g.shape, workers=-1).astype(np.float32)
    sub = t[::5, ::5]
    med = float(np.median(sub))
    t -= med
    sub = sub - med
    flipped = float(np.mean(sub.astype(float) ** 3)) < 0
    if flipped:
        t = -t
        sub = -sub
    sg = 1.4826 * float(np.median(np.abs(sub)))
    return t, sg, flipped


def measure(r, oy, ox, peak, px):
    yy, xx = np.nonzero(r)
    a = float(len(yy))
    cov = np.cov(np.vstack([xx, yy])) + np.eye(2) / 12.0
    ev = np.linalg.eigvalsh(cov)
    asp_m = math.sqrt(ev[1] / max(ev[0], 1e-6))
    d_area = 2.0 * math.sqrt(a / math.pi) * px
    if asp_m > 1.6:
        length = math.sqrt(12.0 * ev[1]) * px
        width = a * px * px / length
        width = math.sqrt(max(width ** 2 - (2 * px) ** 2, 0.25 * width ** 2))
        length = max(length - px, width)
        asp = length / width
        dia = (1.5 * width ** 2 * length) ** (1.0 / 3.0)   # volume-equivalent sphere
    else:
        asp, dia = asp_m, d_area
    return [float(xx.mean()) + ox, float(yy.mean()) + oy, dia, asp, peak, d_area]


def detect(t, sg, px, min_nm):
    base = 4.5 * sg
    lab, n = ndi.label(t > base)
    minpx = max(8, int(0.3 * math.pi / 4 * (min_nm / px) ** 2))
    sizes = np.bincount(lab.ravel(), minlength=n + 1)
    H, W = t.shape
    res = []
    for i, sl in enumerate(ndi.find_objects(lab)):
        if sl is None or sizes[i + 1] < minpx:
            continue
        y0, y1 = max(0, sl[0].start - 3), min(H, sl[0].stop + 3)
        x0, x1 = max(0, sl[1].start - 3), min(W, sl[1].stop + 3)
        if y0 == 0 or x0 == 0 or y1 == H or x1 == W:
            continue
        tc = t[y0:y1, x0:x1]
        work = np.where(lab[y0:y1, x0:x1] == i + 1, tc, 0.0)
        for it in range(8):
            j = np.unravel_index(int(np.argmax(work)), work.shape)
            pk = float(work[j])
            if pk < 1.2 * base:
                break
            l2 = ndi.label(work > max(base, 0.35 * pk))[0]
            r = l2 == l2[j]
            # second pass with a level that a single spike cannot set
            q = float(np.percentile(work[r], 75))
            l2 = ndi.label(work > min(max(base, 0.4 * q), 0.95 * pk))[0]
            r = l2 == l2[j]
            work[ndi.binary_dilation(r, iterations=2)] = 0.0
            r = ndi.binary_fill_holes(r)
            if r.sum() < minpx:
                continue
            sol = float(regionprops(r.astype(np.uint8))[0].solidity)
            if it > 0 and sol < 0.75:
                continue                      # rim left over from a stronger neighbour
            parts = [r]
            if sol < 0.85:
                dist = ndi.distance_transform_edt(np.pad(r, 1))[1:-1, 1:-1]
                mk, nm = ndi.label(dist > 0.65 * dist.max())
                if nm > 1:
                    ws = watershed(-dist, mk, mask=r)
                    parts = [ws == k for k in range(1, nm + 1)]
            for p in parts:
                if p.sum() >= minpx:
                    res.append(measure(p, y0, x0, q, px))
    return np.array(res, float).reshape(-1, 6)


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    size_nm = [float(v) for v in params.get("size_nm", [10.0, 60.0])]
    aspect = [float(v) for v in params.get("aspect", [1.0, 50.0])]
    foc = m.optics.focusing.tem
    out = {"positions_nm": [], "verified": False}

    def grab(size, exp):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        return np.asarray(r.data, dtype=np.float32), r.metadata.binary_result.pixel_size.x * 1e9

    def setmag(target):
        v = list(m.optics.magnification.available_values)
        i = int(np.argmin([abs(math.log(x.nominal / target)) for x in v]))
        m.optics.magnification.value = v[i]

    def pos():
        p = m.specimen.stage.position
        return np.array([p.x * 1e9, p.y * 1e9])

    def light():
        d, px = grab(512, 0.2)
        s = ndi.gaussian_filter(d, 4)
        c = float(np.median(s[206:306, 206:306]))
        ok = c > 200 and np.percentile(s, 0.5) > 0.9 * c and np.percentile(s, 99.5) < 1.15 * c
        return bool(ok), c

    p0 = m.specimen.stage.position
    x0, y0 = p0.x, p0.y
    start = np.array([x0 * 1e9, y0 * 1e9])
    d0 = foc.defocus
    i0 = m.optics.intensity
    mag0 = m.optics.magnification.value
    moved = False

    try:
        # 1. spread the beam until it lights the whole low-magnification field evenly
        setmag(8300)
        lit, c = False, 0.0
        for st in (0.24, 0.30, 0.37, 0.45, 0.52, -0.15, -0.25, -0.35):
            v = i0 + st
            if not 0.02 < v < 0.99:
                continue
            m.optics.intensity = v
            lit, c = light()
            if lit:
                break
        out["beam"] = [round(float(m.optics.intensity), 3), round(c), lit]
        if not lit:
            out["reason"] = "could not light the field evenly"
            return out
        rate = c / 0.2                        # counts per 512 pixel per s

        # 2. focus: image variance is symmetric about true focus
        setmag(50000)
        centre, focus_ok, trace = 0.0, False, []
        for attempt in range(4):
            ks = np.array([-6.0, -3.0, 0.0, 3.0, 6.0])
            va = []
            for k in ks:
                foc.defocus = d0 + (centre + k) * 1e-6
                d, px = grab(512, 0.5)
                f = ndi.gaussian_filter(flat(d, px), 1.0)
                va.append(float(f[20:-20, 20:-20].var()))
            co = np.polyfit(ks, va, 2)
            vert = -co[1] / (2 * co[0]) if co[0] > 0 else None
            trace.append([round(centre, 2), None if vert is None else round(float(vert), 2)])
            if vert is not None and abs(vert) < 2.0:
                centre += float(vert)
                focus_ok = True
                break
            if vert is not None and abs(vert) < 6.0:
                centre += float(vert)
            else:
                centre += float(ks[int(np.argmin(va))])
        out["focus_um"] = trace
        if not focus_ok:
            centre = 0.0

        # 3. two overviews of the whole box, before any stage move
        setmag(8300)
        df = 4.0
        exp = float(np.clip(9000.0 * 64.0 / max(rate, 1.0), 0.5, 4.0))
        foc.defocus = d0 + (centre + df) * 1e-6
        plus, px = grab(4096, exp)
        foc.defocus = d0 + (centre - df) * 1e-6
        minus, px = grab(4096, exp)
        out["t_images"] = round(time.time() - t0, 1)

        # 4. image axes from the direction of two stage moves
        ref = minus.reshape(512, 8, 512, 8).sum(axis=(1, 3))
        exp2 = float(np.clip(1.0e5 / max(rate, 1.0), 0.2, 2.0))
        axes_ok = False
        ax = np.array([1.0, 0.0])
        det = 1.0
        stage_err = 1e9
        for step in (1500.0, 800.0):
            moved = True
            r0 = pos()
            m.specimen.stage.absolute_move(StagePosition(x=x0 + step * 1e-9))
            r1 = pos()
            a, pxs = grab(512, exp2)
            sx, kx = image_shift(ref, a, pxs)
            m.specimen.stage.absolute_move(StagePosition(y=y0 + step * 1e-9))
            r2 = pos()
            b, pxs = grab(512, exp2)
            sy, ky = image_shift(a, b, pxs)
            nx, ny = float(np.hypot(*sx)), float(np.hypot(*sy))
            out["moves"] = [[round(float(v)) for v in (*(r1 - r0), *sx, kx)],
                            [round(float(v)) for v in (*(r2 - r1), *sy, ky)]]
            if min(nx, ny) > 0.3 * step and min(kx, ky) > 8:
                ux, uy = -sx / nx, -sy / ny
                det = 1.0 if ux[0] * uy[1] - ux[1] * uy[0] > 0 else -1.0
                e2 = np.array([uy[1], -uy[0]]) * det
                ang = math.degrees(math.acos(float(np.clip(ux @ e2, -1, 1))))
                out["axis_disagreement_deg"] = round(ang, 2)
                if ang < 4.0:
                    ax = (ux + e2) / np.hypot(*(ux + e2))
                    axes_ok = True
                    stage_err = max(abs(nx - abs(float((r1 - r0)[0]))),
                                    abs(ny - abs(float((r2 - r1)[1]))))
                    break
            # new reference at the start position for the second attempt
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            ref, pxs = grab(512, exp2)
        if not axes_ok:
            out["reason"] = "image axes could not be measured"
            return out
        ay = det * np.array([-ax[1], ax[0]])
        A = np.column_stack([ax, ay])         # specimen -> image, orthonormal
        out["A"] = np.round(A, 4).tolist()

        # 5. phase map and particles
        lam = wavelength_nm(float(m.optics.acceleration_voltage.value))
        t, sg, flipped = phase_map(plus, minus, px, lam, df * 1000.0)
        det_all = detect(t, sg, px, size_nm[0])
        out["phase_noise"] = round(sg, 4)
        out["sign_flipped"] = bool(flipped)
        out["n_all"] = int(len(det_all))
        if len(det_all) == 0:
            out["reason"] = "no particles seen"
            return out
        u = (det_all[:, :2] - (t.shape[0] - 1) / 2.0) * px
        s = u @ A                             # A is orthonormal: inverse = transpose
        dia, asp = det_all[:, 2], det_all[:, 3]

        # a tilted needle looks shorter than it is, so its lower limit is relaxed
        lo = 0.0 if aspect[0] <= 1.2 else 1.0 + 0.4 * (aspect[0] - 1.0)
        hi = aspect[1] * 1.15
        inbox = (np.abs(s[:, 0]) <= 3000) & (np.abs(s[:, 1]) <= 3000)
        good = inbox & (dia >= size_nm[0]) & (dia <= size_nm[1]) & (asp >= lo) & (asp <= hi)
        p = s[good] + start
        out["positions_nm"] = [[round(float(a), 1), round(float(b), 1)] for a, b in p]
        out["n_selected"] = int(good.sum())

        # summaries for checking
        out["table_d_asp"] = np.histogram2d(
            dia[inbox], asp[inbox],
            bins=[[0, 10, 20, 30, 45, 60, 1e4], [0, 1.3, 1.6, 2.2, 3, 4, 1e4]])[0].astype(int).tolist()
        near = np.argsort(np.hypot(s[:, 0], s[:, 1]))[:45]
        out["nearest"] = [[round(float(s[i, 0] + start[0])), round(float(s[i, 1] + start[1])),
                           round(float(dia[i]), 1), round(float(asp[i]), 1),
                           round(float(det_all[i, 4]), 2), round(float(det_all[i, 5]), 1)] for i in near]

        # the positions are only as good as the stage reading: compare it with the observed moves
        out["stage_error_nm"] = round(float(stage_err), 1)
        tol = 0.25 * (size_nm[0] + size_nm[1]) + 5.0
        out["verified"] = bool(focus_ok and axes_ok and good.sum() >= 3 and stage_err < tol)
        if stage_err >= tol:
            out["reason"] = "view does not follow the stage reading; absolute position is uncertain"
    except Exception as e:
        out["error"] = repr(e)[:300]
        out["verified"] = False
    finally:
        foc.defocus = d0
        m.optics.intensity = i0
        m.optics.magnification.value = mag0
        if moved:
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
        out["total_s"] = round(time.time() - t0, 1)
    return out

```
## Train seeds
pass rate 0.00, mean time 38.1 s, score 0.000
seed 1: FAIL, 46.3 s, 10 images, check {"true": 209, "found": 86, "matched": 0, "f1": 0.0}
seed 2: FAIL, 38.8 s, 13 images, check {"true": 437, "found": 37, "matched": 1, "f1": 0.004219409282700422}
seed 3: FAIL, 36.0 s, 13 images, check {"true": 239, "found": 112, "matched": 0, "f1": 0.0}
seed 4: FAIL, 30.3 s, 13 images, check {"true": 151, "found": 9, "matched": 0, "f1": 0.0}
seed 5: FAIL, 39.0 s, 13 images, check {"true": 444, "found": 40, "matched": 0, "f1": 0.0}

--- seed 1 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.02205790622200212}
returned: {"positions_nm": [[-2812.6, 2574.0], [-2547.7, 3746.8], [-2555.5, 3292.3], [-2522.9, 3281.0], [-2404.5, 3946.5], [-2909.8, -422.2], [-2835.2, 64.5], [-2635.6, 1375.3], [-2436.0, 1950.2], [-2030.1, 4343.0], [-1994.8, 3299.3], [-2042.1, 1619.0], [-1751.5, 3474.2], [-1891.6, 2222.0], [-1951.5, -738.1], [-1293.1, 4460.3], [-1084.3, 3764.0], [-1439.8, 41.2], [-976.0, 4052.2], [-1316.8, 789.1], [-1087.0, 1778.9], [-1044.7, 1779.9], [-847.1, 3354.9], [-1326.1, -988.9], [-555.4, 4651.6], [-847.9, 1960.3], [-712.1, 1116.6], [-249.9, 4729.3], [-708.3, 168.9], [-221.1, 3984.5], [-414.7, 1605.4], [-460.1, 1348.1], [-531.3, 467.0], [-307.1, 2534.4], [-495.9, 243.4], [-455.3, 667.5], [-295.3, 1711.7], [21
parameters: {"size_nm": [10.0, 30.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [47, 1802], "true_count": 209, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[238, 1876, 18.9, 5.0], [217, 1916, 24.1, 5.0], [188, 1632, 29.4, 5.0], [-146, 1910, 29.0, 5.0], [313, 1613, 19.1, 5.0], [442, 1963, 25.4, 5.0], [-246, 1463, 27.9, 5.0], [-414, 1808, 27.1, 5.0], [-23, 2266, 24.5, 5.0], [-511, 1850, 24.4, 5.0], [-367, 1355, 27.8, 5.0], [119, 2441, 23.0, 5.0], [740, 1777, 17.7, 5.0], [-210, 2469, 20.9, 5.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[1160, 200, -12, -15], [-2813, 2574, -40, 4], [1790, -433, 34, -36], [-496, 243, -44, -23], [1198, 202, -50, -17], [614, 4491, 62, 9], [-1952, -738, 2, 66], [1463, -826, -48, 48], [-1892, 2222, -249, 342], [-1045, 1780, -413, -154], [2817, 1004, -149, -451], [2472, 1011, 196, -458], [37, 3931, 507, -26], [21, 3972, 523, -67]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 0.014, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57629.9, "contrast": 0.0101}
  {"beamShift": 0.031, "defocus_nm": -6002.974, "size": 512, "lens_nm": -6000, "stage_xy_um": [0.05, 1.8], "mean": 3967.1, "contrast": 0.0563}
  {"beamShift": 0.031, "defocus_nm": -2996.975, "size": 512, "lens_nm": -3000, "stage_xy_um": [0.05, 1.8], "mean": 3942.8, "contrast": 0.045}
  {"beamShift": 0.031, "defocus_nm": 3.03, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 3922.3, "contrast": 0.0394}
  {"beamShift": 0.031, "defocus_nm": 3003.035, "size": 512, "lens_n

Find the cause of the failures in the evidence, then write the repaired complete file.

# Budget
Replies left, including this one: 1. Experiments you may still run: 0. Reply with the complete skill in a ```python block.