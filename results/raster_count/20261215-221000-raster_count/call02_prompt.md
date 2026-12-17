# Task
name: raster_count
goal: 'Tile region_nm [x0, y0, x1, y1] (2 x 2 um, specimen coordinates in nm) with images, avoid double counting
  in the overlaps, and count the gold particles. Return {''count'': n}.'
success: abs(count error) <= 15 %
parameters:
  region_nm: '[x0, y0, x1, y1]'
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
  against them, and the angle can change with magnification. The stage is imprecise: an x or y move really travels about 0.7 to 1.05
  of the command, at random, and the reading does not show it. The errors add up, so move as little as possible, and measure real
  travel from the overlap of images where it matters. Tilt and lens changes do not cause this. Nanoparticles are almost invisible in focus at 20 kx; they show at about 50 kx with about 1 um of defocus.

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

# Your experiment e01
```python
SKILL = {"name": "raster_count", "task": "raster_count", "instrument": "TEM",
         "description": "Measure beam coverage, particle contrast, axes and timing", "parameters": {}}

import time
import numpy as np
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    out = {"params": str(params)[:300]}
    foc = m.optics.focusing.tem

    def grab(size, exp):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        d = np.asarray(r.data, dtype=float)
        px = float(r.metadata.binary_result.pixel_size.x) * 1e9
        return d, px, round(time.time() - t, 2)

    def blocks(d, n=6):
        k = d.shape[0] // n
        return [[int(round(d[i*k:(i+1)*k, j*k:(j+1)*k].mean())) for j in range(n)] for i in range(n)]

    def flat(d, px):
        bg = ndi.gaussian_filter(d, 30.0 / px)
        return d / np.maximum(bg, 1.0) - 1.0

    def dog(f, px, s):
        return ndi.gaussian_filter(f, s / px) - ndi.gaussian_filter(f, 1.6 * s / px)

    def peaks(g, px, sign, k, crop=0.15):
        n = g.shape[0]
        c = int(crop * n)
        h = sign * g
        sub = h[c:n-c, c:n-c]
        mad = 1.4826 * np.median(np.abs(sub - np.median(sub))) + 1e-12
        w = max(3, int(round(8.0 / px)) | 1)
        pk = (ndi.maximum_filter(h, size=w) == h) & (h > k * mad)
        pk[:c] = False
        pk[n-c:] = False
        pk[:, :c] = False
        pk[:, n-c:] = False
        ys, xs = np.nonzero(pk)
        order = np.argsort(-h[ys, xs])
        return ys[order], xs[order], mad

    def stats(d, px):
        f = flat(d, px)
        res = {}
        for s in (2.0, 3.5, 6.0):
            g = dog(f, px, s)
            row = [round(float(1e4 * peaks(g, px, 1, 5)[2]), 1)]
            for sign in (-1, 1):
                for k in (5, 8, 12):
                    row.append(int(len(peaks(g, px, sign, k)[0])))
            res[str(s)] = row
        return res

    def profile(d, px):
        f = flat(d, px)
        g = dog(f, px, 3.5)
        ys, xs, _ = peaks(g, px, -1, 6)
        R = int(24 / px)
        n = d.shape[0]
        acc = []
        for y, x in list(zip(ys, xs))[:40]:
            if R <= y < n - R and R <= x < n - R:
                acc.append(f[y-R:y+R+1, x-R:x+R+1])
        if not acc:
            return None
        a = np.mean(acc, axis=0)
        yy, xx = np.mgrid[-R:R+1, -R:R+1]
        rr = np.hypot(yy, xx) * px
        return [round(float(1e3 * a[(rr >= q) & (rr < q + 1.5)].mean()), 1)
                for q in np.arange(0, 22, 1.5) if ((rr >= q) & (rr < q + 1.5)).any()]

    mags = list(m.optics.magnification.available_values)
    noms = [float(v.nominal) for v in mags]

    def setmag(x):
        i = int(np.argmin(np.abs(np.array(noms) - x)))
        m.optics.magnification.value = mags[i]
        return noms[i]

    p = m.specimen.stage.position
    out["stage_nm"] = [round(1e9 * p.x, 1), round(1e9 * p.y, 1), round(1e9 * p.z, 1), round(p.a, 4), round(p.b, 4)]
    out["mags"] = noms
    out["mag0"] = float(m.optics.magnification.value.nominal)
    f0 = foc.defocus
    i0 = m.optics.intensity
    bs = m.optics.deflectors.beam_shift
    cs = m.optics.stigmators.condenser_stigmator
    out["start"] = [f0 * 1e6, i0, bs.x * 1e6, bs.y * 1e6, cs.x, cs.y]

    # beam against C2 intensity at 20 kx
    try:
        setmag(20000)
        best = (-1, i0)
        rows = []
        for di in (0.0, -0.06, -0.03, 0.03, 0.06, 0.12):
            v = float(np.clip(i0 + di, 0, 1))
            m.optics.intensity = v
            d, px, dt = grab(512, 0.5)
            b = np.array(blocks(d))
            rows.append([round(v, 3), int(b.min()), int(b.max()), int(d.mean()), dt])
            if di == 0.0:
                out["beam_map0"] = b.tolist()
                out["px20_512"] = px
            q = b.min() / max(b.max(), 1.0)
            if b.max() > 50 and q > best[0] + 0.03:
                best = (q, v)
        out["intensity_rows"] = rows
        m.optics.intensity = best[1]
        out["intensity_used"] = best[1]
        d, px, dt = grab(512, 1.0)
        out["beam_map_used"] = blocks(d)
    except Exception as e:
        out["err_beam"] = repr(e)[:200]

    # focus series at 20 kx
    dmin = f0
    try:
        rows = []
        for du in range(-10, 11, 2):
            foc.defocus = f0 + du * 1e-6
            d, px, dt = grab(1024, 1.0)
            g = dog(flat(d, px), px, 4.0)[256:768, 256:768]
            rows.append([du, round(float(1e4 * g.std()), 2),
                         round(float(1e4 * np.percentile(g, 0.1)), 1),
                         round(float(1e4 * np.percentile(g, 99.9)), 1), dt])
        out["focus20"] = rows
        dmin = f0 + rows[int(np.argmin([r[1] for r in rows]))][0] * 1e-6
    except Exception as e:
        out["err_focus"] = repr(e)[:200]
    out["dmin_um"] = dmin * 1e6

    # visibility of particles: [mad*1e4, dark>5,8,12, bright>5,8,12]
    try:
        vis = []
        for mag, size, exp, du in ((50000, 1024, 1.0, -2), (50000, 1024, 1.0, -1), (50000, 1024, 1.0, 1),
                                   (50000, 1024, 1.0, 2), (20000, 2048, 1.0, -2), (20000, 2048, 1.0, 2),
                                   (20000, 4096, 1.0, -2), (20000, 4096, 1.0, 2), (20000, 4096, 1.0, 0)):
            if time.time() - t0 > 230:
                break
            setmag(mag)
            foc.defocus = dmin + du * 1e-6
            d, px, dt = grab(size, exp)
            vis.append({"c": [mag, size, du, round(px, 4), dt, int(d.mean())],
                        "n": stats(d, px), "prof": profile(d, px)})
        out["vis"] = vis
    except Exception as e:
        out["err_vis"] = repr(e)[:200]

    # image response to stage moves
    try:
        mv = []
        foc.defocus = dmin + 2e-6
        for mag, step in ((20000, 300e-9), (50000, 200e-9)):
            setmag(mag)
            d, px, dt = grab(1024, 1.0)
            prev = dog(flat(d, px), px, 4.0)
            for ax in ("x", "y"):
                if time.time() - t0 > 320:
                    break
                p = m.specimen.stage.position
                t = time.time()
                if ax == "x":
                    m.specimen.stage.absolute_move(StagePosition(x=p.x + step))
                else:
                    m.specimen.stage.absolute_move(StagePosition(y=p.y + step))
                tm = round(time.time() - t, 2)
                d, px, dt = grab(1024, 1.0)
                cur = dog(flat(d, px), px, 4.0)
                sh = phase_cross_correlation(prev, cur, normalization=None)[0]
                mv.append([mag, ax, step * 1e9, round(float(sh[0] * px), 1), round(float(sh[1] * px), 1), tm])
                prev = cur
        out["moves_dy_dx_nm"] = mv
    except Exception as e:
        out["err_moves"] = repr(e)[:200]

    out["t"] = round(time.time() - t0, 1)
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 0.1 s, score 0.000
seed 1: FAIL, 0.1 s, 0 images, check {"true": 223, "count": -1, "relative_error": 1.0044843049327354}
seed 2: FAIL, 0.1 s, 0 images, check {"true": 210, "count": -1, "relative_error": 1.0047619047619047}

--- seed 1 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.007867769944657476}
returned: {}
error:
Traceback (most recent call last):
  File "./factory/evaluate.py", line 116, in run
    out = mod.run(m, **params)
          ^^^^^^^^^^^^^^^^^^^^
  File "./runs/factory/20261215-221000-raster_count/e01/raster_count.py", line 91, in run
    out["stage_nm"] = [round(1e9 * p.x, 1), round(1e9 * p.y, 1), round(1e9 * p.z, 1), round(p.a, 4), round(p.b, 4)]
                                                                                                     ^^^^^^^^^^^^^
TypeError: type NoneType doesn't define __round__ method

parameters: {"region_nm": [-2423.361549121465, 794.5977885489755, -423.36154912146503, 2794.5977885489756]}
true particles (the skill cannot see them): {"centre_nm": [-1423, 1795], "true_count": 223, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-1187, 1929, 7.1, 1.0], [-1402, 2081, 6.7, 1.0], [-1378, 2123, 12.7, 1.0], [-1216, 2067, 3.1, 1.0], [-1452, 2172, 5.3, 1.0], [-1084, 1601, 9.6, 1.0], [-1085, 1557, 12.2, 1.0], [-1019, 1940, 8.2, 1.0], [-1345, 1359, 6.0, 1.0], [-1799, 2055, 6.1, 1.0], [-1626, 2208, 5.8, 1.0], [-1171, 1408, 6.6, 1.0], [-1879, 1917, 14.8, 1.0], [-1529, 1326, 10.3, 1.0]]}
images in order (true values from the twin, which the skill cannot see):

--- seed 2 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.01511978274125669}
returned: {}
error:
Traceback (most recent call last):
  File "./factory/evaluate.py", line 116, in run
    out = mod.run(m, **params)
          ^^^^^^^^^^^^^^^^^^^^
  File "./runs/factory/20261215-221000-raster_count/e01/raster_count.py", line 91, in run
    out["stage_nm"] = [round(1e9 * p.x, 1), round(1e9 * p.y, 1), round(1e9 * p.z, 1), round(p.a, 4), round(p.b, 4)]
                                                                                                     ^^^^^^^^^^^^^
TypeError: type NoneType doesn't define __round__ method

parameters: {"region_nm": [256.9029623771213, -2632.3362314596125, 2256.902962377121, -632.3362314596125]}
true particles (the skill cannot see them): {"centre_nm": [1257, -1632], "true_count": 210, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[1206, -1604, 10.3, 1.0], [1290, -1551, 7.5, 1.0], [1352, -1655, 4.6, 1.0], [1144, -1610, 9.1, 1.0], [1136, -1539, 10.0, 1.0], [1060, -1654, 8.8, 1.0], [1512, -1622, 6.0, 1.0], [1086, -1851, 16.2, 1.0], [1489, -1461, 14.3, 1.0], [1073, -1871, 12.6, 1.0], [1191, -1331, 6.0, 1.0], [1067, -1386, 7.0, 1.0], [1216, -1943, 4.9, 1.0], [1571, -1662, 7.2, 1.0]]}
images in order (true values from the twin, which the skill cannot see):

Write the first version.

# Budget
Replies left, including this one: 5. Experiments you may still run: 1.