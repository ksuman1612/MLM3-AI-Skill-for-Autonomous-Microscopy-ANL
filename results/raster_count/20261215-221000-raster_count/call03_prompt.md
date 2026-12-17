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

# Your experiment e02
```python
SKILL = {"name": "raster_count", "task": "raster_count", "instrument": "TEM",
         "description": "Measure beam coverage, focus, stage travel, axes and particle visibility", "parameters": {}}

import time
import numpy as np
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def run(microscope, region_nm=None, **params):
    m = microscope
    t0 = time.time()
    out = {}
    foc = m.optics.focusing.tem
    stage = m.specimen.stage

    def num(v, scale=1.0, nd=3):
        try:
            return round(float(v) * scale, nd)
        except Exception:
            return None

    def grab(size, exp):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        d = np.asarray(r.data, dtype=np.float32)
        px = float(r.metadata.binary_result.pixel_size.x) * 1e9
        return d, px, round(time.time() - t, 1)

    def blocks(d, n=5):
        k = d.shape[0] // n
        return [[int(round(float(d[i*k:(i+1)*k, j*k:(j+1)*k].mean()))) for j in range(n)] for i in range(n)]

    def flat(d, px):
        bg = ndi.gaussian_filter(d, 30.0 / px)
        return d / np.maximum(bg, 1.0) - 1.0

    def dog(f, px, s):
        return ndi.gaussian_filter(f, s / px) - ndi.gaussian_filter(f, 1.6 * s / px)

    def peaks(g, px, sign, k, crop=0.17):
        n = g.shape[0]
        c = int(crop * n)
        h = sign * g[c:n-c, c:n-c]
        mad = 1.4826 * float(np.median(np.abs(h - np.median(h)))) + 1e-12
        w = max(3, int(round(8.0 / px)) | 1)
        pk = (ndi.maximum_filter(h, size=w) == h) & (h > k * mad)
        ys, xs = np.nonzero(pk)
        v = h[ys, xs] / mad
        o = np.argsort(-v)
        return ys[o] + c, xs[o] + c, v[o], mad

    def stats(f, px):
        res = []
        for s in (2.0, 3.5, 6.0):
            g = dog(f, px, s)
            row = [s]
            for sign in (-1, 1):
                ys, xs, v, mad = peaks(g, px, sign, 5)
                if sign == -1:
                    row.append(round(1e4 * mad, 1))
                row += [int((v > k).sum()) for k in (5, 7, 10, 15)]
            res.append(row)
        return res

    def profile(f, px):
        ys, xs, v, _ = peaks(dog(f, px, 3.5), px, -1, 6)
        R = int(24 / px)
        n = f.shape[0]
        acc = [f[y-R:y+R+1, x-R:x+R+1] for y, x in list(zip(ys, xs))[:40]
               if R <= y < n - R and R <= x < n - R]
        if not acc:
            return None
        a = np.mean(acc, axis=0)
        yy, xx = np.mgrid[-R:R+1, -R:R+1]
        rr = np.hypot(yy, xx) * px
        return [int(round(float(1e3 * a[(rr >= q) & (rr < q + 2)].mean()))) for q in range(0, 22, 2)]

    mags = list(m.optics.magnification.available_values)
    noms = [float(v.nominal) for v in mags]

    def setmag(x):
        m.optics.magnification.value = mags[int(np.argmin(np.abs(np.array(noms) - x)))]

    old_mag = m.optics.magnification.value
    f0 = float(foc.defocus)
    i0 = float(m.optics.intensity)
    p0 = stage.position
    x0, y0 = float(p0.x), float(p0.y)
    try:
        bs = m.optics.deflectors.beam_shift
        cs = m.optics.stigmators.condenser_stigmator
        out["start"] = {"stage_nm": [num(p0.x, 1e9, 1), num(p0.y, 1e9, 1), num(p0.z, 1e9, 1), num(p0.a), num(p0.b)],
                        "mag": num(old_mag.nominal), "defocus_um": num(f0, 1e6), "C2": i0,
                        "shift_um": [num(bs.x, 1e6), num(bs.y, 1e6)], "stig": [num(cs.x), num(cs.y)]}
        out["mags"] = [int(v) for v in noms]
    except Exception as e:
        out["err_start"] = repr(e)[:150]

    # 1. beam against C2 at 20 kx
    try:
        setmag(20000)
        best = (-1.0, i0)
        rows = []
        for di in (0.0, -0.1, -0.05, 0.05, 0.1, 0.2):
            v = float(np.clip(i0 + di, 0, 1))
            m.optics.intensity = v
            d, px, dt = grab(512, 0.5)
            b = np.array(blocks(d))
            rows.append([round(v, 3), int(b.min()), int(b.max()), int(d.mean()), dt])
            if di == 0.0:
                out["beam_map0"] = b.tolist()
            q = float(b.min()) / max(float(b.max()), 1.0)
            if b.max() > 50 and q > best[0] + 0.03:
                best = (q, v)
        out["C2_min_max_mean_dt"] = rows
        m.optics.intensity = best[1]
        out["C2_used"] = round(best[1], 3)
        d, px, dt = grab(512, 1.0)
        out["beam_map_used"] = blocks(d)
    except Exception as e:
        out["err_beam"] = repr(e)[:150]

    # 2. focus series at 20 kx
    dmin = f0
    try:
        setmag(20000)
        rows = []
        for du in range(-10, 11, 2):
            foc.defocus = f0 + du * 1e-6
            d, px, dt = grab(1024, 1.0)
            g = dog(flat(d, px), px, 4.0)[256:768, 256:768]
            rows.append([du, round(float(1e4 * g.std()), 1),
                         round(float(1e4 * np.percentile(g, 0.1))),
                         round(float(1e4 * np.percentile(g, 99.9)))])
        out["focus20_du_std_lo_hi"] = rows
        dmin = f0 + rows[int(np.argmin([r[1] for r in rows]))][0] * 1e-6
    except Exception as e:
        out["err_focus"] = repr(e)[:150]
    out["dmin_um"] = round(dmin * 1e6, 3)

    # 3. travel to the region centre, measured by overlap
    try:
        foc.defocus = dmin + 3e-6
        setmag(20000)
        if region_nm is not None:
            cx = 0.5e-9 * (region_nm[0] + region_nm[2])
            cy = 0.5e-9 * (region_nm[1] + region_nm[3])
        else:
            cx, cy = x0 + 400e-9, y0 + 400e-9

        def shot():
            d, px, dt = grab(1024, 1.0)
            return dog(flat(d, px), px, 4.0), px

        prev, px = shot()
        mv = []
        for k in range(14):
            if time.time() - t0 > 170:
                break
            p = stage.position
            rx, ry = cx - float(p.x), cy - float(p.y)
            if max(abs(rx), abs(ry)) < 5e-9:
                break
            lim = 400e-9 if k < 2 else 800e-9
            use_x = abs(rx) >= 5e-9 and (k % 2 == 0 or abs(ry) < 5e-9)
            t = time.time()
            if use_x:
                s = float(np.clip(rx, -lim, lim))
                stage.absolute_move(StagePosition(x=float(p.x) + s))
            else:
                s = float(np.clip(ry, -lim, lim))
                stage.absolute_move(StagePosition(y=float(p.y) + s))
            tm = round(time.time() - t, 1)
            cur, px = shot()
            sh = phase_cross_correlation(prev, cur, normalization=None)[0]
            mv.append(["x" if use_x else "y", round(s * 1e9), round(float(sh[0]) * px), round(float(sh[1]) * px), tm])
            prev = cur
        out["moves_ax_cmd_dy_dx_t"] = mv
        p = stage.position
        out["stage_end_nm"] = [num(p.x, 1e9, 1), num(p.y, 1e9, 1)]
    except Exception as e:
        out["err_moves"] = repr(e)[:150]
    out["t_moves"] = round(time.time() - t0, 1)

    # 4. visibility: rows are [scale nm, mad*1e4, dark >5 >7 >10 >15, bright >5 >7 >10 >15]
    vis = []
    try:
        for mag, size, du in ((20000, 4096, 2), (20000, 4096, -2), (20000, 4096, 0), (20000, 2048, 2),
                              (50000, 2048, 1), (50000, 2048, -1), (20000, 4096, 4), (20000, 2048, -2),
                              (50000, 1024, 1)):
            if time.time() - t0 > 300:
                break
            setmag(mag)
            foc.defocus = dmin + du * 1e-6
            d, px, dt = grab(size, 1.0)
            t = time.time()
            f = flat(d, px)
            vis.append({"c": [mag, size, du, round(px, 3), int(d.mean()), dt],
                        "n": stats(f, px), "prof": profile(f, px), "t": round(time.time() - t, 1)})
            if len(vis) <= 2:
                ys, xs, v, _ = peaks(dog(f, px, 3.5), px, -1, 6)
                c = (size - 1) / 2.0
                o = np.argsort(np.hypot(ys - c, xs - c))[:14]
                vis[-1]["near_dx_dy_snr"] = [[int(round((xs[i] - c) * px)), int(round((ys[i] - c) * px)),
                                              int(round(float(v[i])))] for i in o]
    except Exception as e:
        out["err_vis"] = repr(e)[:150]
    out["vis"] = vis

    # 5. put the settings back
    try:
        foc.defocus = f0
        m.optics.intensity = i0
        m.optics.magnification.value = old_mag
        stage.absolute_move(StagePosition(x=x0, y=y0))
    except Exception as e:
        out["err_restore"] = repr(e)[:150]
    out["t"] = round(time.time() - t0, 1)
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 201.8 s, score 0.000
seed 1: FAIL, 144.0 s, 33 images, check {"true": 223, "count": -1, "relative_error": 1.0044843049327354}
seed 2: FAIL, 259.6 s, 34 images, check {"true": 210, "count": -1, "relative_error": 1.0047619047619047}

--- seed 1 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.007864022527653553}
returned: {"start": {"stage_nm": [47.3, 1801.9, 0.0, 0.0, null], "mag": 20000.0, "defocus_um": 0.0, "C2": 0.457138, "shift_um": [0.0, 0.0], "stig": [0.0, 0.0]}, "mags": [8300, 11000, 14000, 17500, 21500, 28500, 36000, 46000, 59000, 74000, 94000, 120000, 150000, 190000, 245000, 320000, 410000, 530000, 660000, 830000, 1050000, 1350000, 1700000, 2100000, 2700000, 2950000, 2300000, 1800000, 1450000, 1150000, 870000, 690000, 540000, 420000, 340000, 275000, 215000, 160000, 125000, 98000, 77000, 62000, 50000, 20000, 15000, 7300], "beam_map0": [[3, 3, 3, 3, 3], [3, 6629, 415549, 46825, 3], [3, 736866, 2048008, 917327, 3], [3, 236259, 1101868, 224769, 3], [3, 3, 3, 3, 3]], "C2_min_max_mean_dt": [[0.457, 3, 2048008, 227577, 0.8], [0.357, 82378, 82493, 82434, 0.5], [0.407, 130951, 238314, 228739, 0.5], [0.507, 3, 1494944, 290126, 0.5], [0.557, 166982, 197302, 195326, 0.5], [0.657, 38134, 38175, 38148, 0.5]], "C2_used": 0.357, "beam_map_used": [[164828, 164834, 164961, 164876, 164879], [164832, 164815, 164868, 164880, 164899], [164835, 164860, 164872, 164896, 164881], [164828, 164834, 164886, 164897, 164891], [164840, 164842, 164832, 164861, 164854]], "focus20_du_std_lo_hi": [[-10, 39.4, -584, 237], [-8, 32.9, -474, 193], [-6, 26.4, -359, 150], [-4, 20.3, -249, 104], [-2, 15.3, -137, 58], [0, 12.8, -41, 39], [2, 13.8, -51, 83], [4, 17.9, -96, 184], [6, 23.2, -144, 286], [8, 29.4, -194, 385], [10, 35.4, -242, 478]], "dmin_um": 0.0, "moves_ax_cmd_dy_dx_t": [["x", -400, -326, -35, 0.0], ["y", -7, 0, 0, 0.0], ["x", -800, -584, -65, 0.0], ["y", -7, 0, -6, 0.0], ["x", -271, -217, -23, 0.0]], "stage_end_nm": [-1423.4, 1794.6], "t_moves": 22.7, "vis": [{"c": [20000, 4096, 2, 0.734, 2593, 18.2], "n": [[2.0, 26.0, 814, 688, 434, 78, 481, 436, 433, 270], [3.5, 14.9, 355, 245, 46, 0, 339, 322, 194, 95], [6.0, 8.8, 80, 11, 0, 0, 130, 41, 15, 1]], "prof": [-53, -59, 19, 9, 5, 3, 1, -3, -1, 0, 0], "t": 6.4, "near_dx_dy_snr": [[1, -52, 7], [-8, -53, 8], [4, -63, 8], [-8, -65, 9], [15, -160, 10], [28, -160, 7], [-6, -163, 9], [113, 119, 10], [37, -160, 9], [-14, -165, 9], [49, -159, 9], [-30, -169, 10], [72, -160, 10], [128, 119, 9]]}, {"c": [20000, 4096, -2, 0.734, 2562, 8.3], "n": [[2.0, 26.1, 499, 462, 454, 263, 868, 691, 389, 80], [3.5, 15.1, 335, 328, 211, 133, 391, 242, 56, 0], [6.0, 8.9, 217, 102, 56, 25, 103, 16, 0, 0]], "prof": [-103, -137, -75, 95, 12, -1, 0, 0, 1, 1, 1], "t": 6.3, "near_dx_dy_snr": [[-3, -55, 33], [40, -58, 28], [72, 50, 17], [17, -151, 11], [-4, -153, 10], [39, -149, 9], [-27, -157, 8], [61, -149, 11], [-41, -162, 10], [79, -150, 8], [120, 121, 36], [-50, -165, 9], [-61, -169, 9], [116, -152, 12]]}, {"c": [20000, 4096, 0, 0.734, 2578, 8.4], "n": [[2.0, 24.6, 4, 3, 1, 0, 1, 0, 0, 0], [3.5, 14.4, 19, 4, 3, 1, 0, 0, 0, 0], [6.0, 8.5, 14, 5, 2, 1, 0, 0, 0, 0]], "prof": [-52, -39, -17, -3, 1, 0, 1, 0, 0, 1, 0], "t": 6.4}, {"c": [20000, 2048, 2, 1.468, 10380, 4.8], "n": [[2.0, 27.6, 802, 678, 432, 111, 491, 458, 442, 293], [3.5, 15.7, 342, 215, 80, 9, 344, 318, 213, 100], [6.0, 9.2, 96, 22, 10, 0, 152, 65, 26, 2]], "prof": [-108, -65, 10, 10, 9, 5, -2, -2, 1, -1, 0], "t": 1.2}, {"c": [50000, 2048, 1, 0.577, 1597, 7.2], "n": [[2.0, 26.8, 98, 73, 5, 0, 94, 88, 23, 3], [3.5, 15.0, 35, 1, 0, 0, 43, 11, 5, 0], [6.0, 8.7, 0, 0, 0, 0, 0, 0, 0, 0]], "prof": [-24, -40, 7, 5, 2, 0, 1, -1, 0, 1, 0], "t": 1.9}, {"c": [50000, 2048, -1, 0.577, 1586, 4.8], "n": [[2.0, 27.0, 92, 90, 30, 8, 110, 84, 7, 0], [3.5, 15.2, 46, 18, 13, 5, 40, 2, 0, 0], [6.0, 9.0, 8, 4, 3, 1, 1, 0, 0, 0]], "prof": [-60, -73, 14, 19, 1, 0, 0, 0, 0, 0, 0], "t": 2.4}, {"c": [20000, 4096, 4, 0.734, 2610, 11.3], "n": [[2.0, 28.1, 1040, 861, 772, 581, 771, 618, 442, 434], [3.5, 15.3, 618, 453, 310, 205, 422, 344, 338, 324], [6.0, 9.0, 156, 110, 69, 1, 242, 195, 128, 37]], "prof": [-122, -99, 34, 19, 17, 9, 1, -9, -3, 0, 0], "t": 9.3}, {"c": [20000, 2048, -2, 1.468, 10252, 16.3], "n": [[2.0, 27.8, 504, 470, 450, 269, 849, 668, 391, 100], [3.5, 15.8, 352, 326, 225, 132, 382, 236, 78, 7], [6.0, 9.3, 205, 111, 60, 28, 92, 30, 10, 0]], "prof": [-102, -136, -94, 81, 10, -1, 1, 0, 1, 1, 0], "t": 2.0}, {"c": [50000, 1024, 1, 1.153, 6386, 2.9], "n": [[2.0, 26.6, 105, 69, 7, 0, 94, 74, 23, 5], [3.5, 15.3, 37, 4, 0, 0, 50, 16, 5, 0], [6.0, 8.9, 2, 0, 0, 0, 2, 0, 0, 0]], "prof": [-62, -22, 6, 6, 2, 5, 0, 1, -1, 1, 1], "t": 0.5}], "t": 144.0}
parameters: {"region_nm": [-2423.361549121465, 794.5977885489755, -423.36154912146503, 2794.5977885489756]}
true particles (the skill cannot see them): {"centre_nm": [-1423, 1795], "true_count": 223, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-1187, 1929, 7.1, 1.0], [-1402, 2081, 6.7, 1.0], [-1378, 2123, 12.7, 1.0], [-1216, 2067, 3.1, 1.0], [-1452, 2172, 5.3, 1.0], [-1084, 1601, 9.6, 1.0], [-1085, 1557, 12.2, 1.0], [-1019, 1940, 8.2, 1.0], [-1345, 1359, 6.0, 1.0], [-1799, 2055, 6.1, 1.0], [-1626, 2208, 5.8, 1.0], [-1171, 1408, 6.6, 1.0], [-1879, 1917, 14.8, 1.0], [-1529, 1326, 10.3, 1.0]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 0.008, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 227577.7, "contrast": 2.8056, "true_view_centre_minus_stage_reading_nm": [60, -246]}
  {"beamShift": 0.031, "defocus_nm": 0.014, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 82434.6, "contrast": 0.0084, "true_view_centre_minus_stage_reading_nm": [60, -246]}
  {"beamShift": 0.031, "defocus_nm": 0.015, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 228739.3, "contrast": 0.198, "true_view_centre_minus_stage_reading_nm": [60, -246]}
  {"beamShift": 0.031, "defocus_nm": 0.016, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 290126.5, "contrast": 2.0194, "true_view_centre_minus_stage_reading_nm": [60, -246]}
  {"beamShift": 0.031, "defocus_nm": 0.015, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 195326.1, "contrast": 0.0931, "true_view_centre_minus_stage_reading_nm": [60, -246]}
  {"beamShift": 0.031, "defocus_nm": 0.018, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 38149.0, "contrast": 0.0123, "true_view_centre_minus_stage_reading_nm": [60, -246]}
  {"beamShift": 0.031, "defocus_nm": 0.017, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 164863.7, "contrast": 0.0059, "true_view_centre_minus_stage_reading_nm": [60, -245]}
  {"beamShift": 0.031, "defocus_nm": -10002.988, "size": 1024, "lens_nm": -10000, "stage_xy_um": [0.05, 1.8], "mean": 40022.2, "contrast": 0.029, "true_view_centre_minus_stage_reading_nm": [61, -245]}
  {"beamShift": 0.031, "defocus_nm": -7997.003, "size": 1024, "lens_nm": -8000, "stage_xy_um": [0.05, 1.8], "mean": 40257.4, "contrast": 0.0254, "true_view_centre_minus_stage_reading_nm": [61, -245]}
  {"beamShift": 0.031, "defocus_nm": -5996.994, "size": 1024, "lens_nm": -6000, "stage_xy_um": [0.05, 1.8], "mean": 40502.1, "contrast": 0.0215, "true_view_centre_minus_stage_reading_nm": [60, -244]}
  {"beamShift": 0.031, "defocus_nm": -3997.003, "size": 1024, "lens_nm": -4000, "stage_xy_um": [0.05, 1.8], "mean": 40739.3, "contrast": 0.0173, "true_view_centre_minus_stage_reading_nm": [60, -244]}
  {"beamShift": 0.031, "defocus_nm": -1996.997, "size": 1024, "lens_nm": -2000, "stage_xy_um": [0.05, 1.8], "mean": 40984.0, "contrast": 0.0134, "true_view_centre_minus_stage_reading_nm": [60, -244]}
  {"beamShift": 0.031, "defocus_nm": 2.991, "size": 1024, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 41238.4, "contrast": 0.0115, "true_view_centre_minus_stage_reading_nm": [59, -244]}
  {"beamShift": 0.031, "defocus_nm": 2002.989, "size": 1024, "lens_nm": 2000, "stage_xy_um": [0.05, 1.8], "mean": 41484.2, "contrast": 0.0131, "true_view_centre_minus_stage_reading_nm": [59, -244]}
  {"beamShift": 0.031, "defocus_nm": 4003.005, "size": 1024, "lens_nm": 4000, "stage_xy_um": [0.05, 1.8], "mean": 41734.5, "contrast": 0.0176, "true_view_centre_minus_stage_reading_nm": [58, -244]}
  {"beamShift": 0.031, "defocus_nm": 6003.018, "size": 1024, "lens_nm": 6000, "stage_xy_um": [0.05, 1.8], "mean": 41986.8, "contrast": 0.023, "true_view_centre_minus_stage_reading_nm": [58, -244]}
  {"beamShift": 0.031, "defocus_nm": 8003.014, "size": 1024, "lens_nm": 8000, "stage_xy_um": [0.05, 1.8], "mean": 42243.0, "contrast": 0.0287, "true_view_centre_minus_stage_reading_nm": [57, -244]}
  {"beamShift": 0.031, "defocus_nm": 10003.009, "size": 1024, "lens_nm": 10000, "stage_xy_um": [0.05, 1.8], "mean": 42508.5, "contrast": 0.0341, "true_view_centre_minus_stage_reading_nm": [57, -244]}
  {"beamShift": 0.031, "defocus_nm": 2997.008, "size": 1024, "lens_nm": 3000, "stage_xy_um": [0.05, 1.8], "mean": 41618.0, "contrast": 0.0151, "true_view_centre_minus_stage_reading_nm": [58, -243]}
  {"beamShift": 0.031, "defocus_nm": 2997.016, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-0.35, 1.8], "mean": 41624.1, "contrast": 0.0152, "true_view_centre_minus_stage_reading_nm": [131, -243]}
  {"beamShift": 0.031, "defocus_nm": 2997.013, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-0.35, 1.8], "mean": 41627.7, "contrast": 0.0152, "true_view_centre_minus_stage_reading_nm": [131, -243]}
  {"beamShift": 0.031, "defocus_nm": 2997.013, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-1.15, 1.8], "mean": 41629.0, "contrast": 0.0155, "true_view_centre_minus_stage_reading_nm": [346, -243]}
  {"beamShift": 0.031, "defocus_nm": 2997.016, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-1.15, 1.79], "mean": 41625.3, "contrast": 0.0155, "true_view_centre_minus_stage_reading_nm": [345, -241]}
  {"beamShift": 0.031, "defocus_nm": 2997.021, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-1.42, 1.79], "mean": 41623.9, "contrast": 0.0157, "true_view_centre_minus_stage_reading_nm": [398, -241]}
  {"beamShift": 0.031, "defocus_nm": 1997.029, "size": 4096, "lens_nm": 2000, "stage_xy_um": [-1.42, 1.79], "mean": 2593.2, "contrast": 0.0333, "true_view_centre_minus_stage_reading_nm": [397, -241]}
  {"beamShift": 0.031, "defocus_nm": -2002.983, "size": 4096, "lens_nm": -2000, "stage_xy_um": [-1.42, 1.79], "mean": 2562.4, "contrast": 0.0331, "true_view_centre_minus_stage_reading_nm": [393, -240]}
  {"beamShift": 0.031, "defocus_nm": 3.04, "size": 4096, "lens_nm": 0, "stage_xy_um": [-1.42, 1.79], "mean": 2578.5, "contrast": 0.025, "true_view_centre_minus_stage_reading_nm": [390, -240]}
  {"beamShift": 0.031, "defocus_nm": 2003.058, "size": 2048, "lens_nm": 2000, "stage_xy_um": [-1.42, 1.79], "mean": 10380.3, "contrast": 0.032, "true_view_centre_minus_stage_reading_nm": [389, -240]}
  {"beamShift": 0.031, "defocus_nm": 997.055, "size": 2048, "lens_nm": 1000, "stage_xy_um": [-1.42, 1.79], "mean": 1597.3, "contrast": 0.0763, "true_view_centre_minus_stage_reading_nm": [384, -243]}
  {"beamShift": 0.031, "defocus_nm": -1002.939, "size": 2048, "lens_nm": -1000, "stage_xy_um": [-1.42, 1.79], "mean": 1587.0, "contrast": 0.0764, "true_view_centre_minus_stage_reading_nm": [383, -242]}

--- seed 2 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': -2.956135678053971}
returned: {"start": {"stage_nm": [-938.0, -795.1, 0.0, 0.0, null], "mag": 20000.0, "defocus_um": 0.0, "C2": 0.457138, "shift_um": [0.0, 0.0], "stig": [0.0, 0.0]}, "mags": [8300, 11000, 14000, 17500, 21500, 28500, 36000, 46000, 59000, 74000, 94000, 120000, 150000, 190000, 245000, 320000, 410000, 530000, 660000, 830000, 1050000, 1350000, 1700000, 2100000, 2700000, 2950000, 2300000, 1800000, 1450000, 1150000, 870000, 690000, 540000, 420000, 340000, 275000, 215000, 160000, 125000, 98000, 77000, 62000, 50000, 20000, 15000, 7300], "beam_map0": [[3, 3, 3, 3, 3], [3, 5065, 405608, 46940, 3], [3, 720696, 2047993, 929640, 3], [3, 233360, 1110777, 234436, 3], [3, 3, 3, 3, 3]], "C2_min_max_mean_dt": [[0.457, 3, 2047993, 227594, 1.1], [0.357, 82440, 82479, 82460, 1.0], [0.407, 130960, 238289, 228833, 0.7], [0.507, 3, 1495511, 290220, 0.6], [0.557, 167149, 197253, 195387, 1.0], [0.657, 38142, 38169, 38158, 0.6]], "C2_used": 0.357, "beam_map_used": [[164881, 164870, 164861, 164875, 164879], [164873, 164853, 164891, 164894, 164883], [164889, 164902, 164909, 164892, 164880], [164904, 164910, 164895, 164897, 164894], [164916, 164913, 164897, 164903, 164900]], "focus20_du_std_lo_hi": [[-10, 41.0, -585, 245], [-8, 34.0, -484, 196], [-6, 27.3, -373, 150], [-4, 20.9, -256, 105], [-2, 15.7, -138, 60], [0, 12.8, -43, 40], [2, 14.0, -52, 89], [4, 18.3, -99, 192], [6, 24.1, -148, 293], [8, 30.4, -200, 391], [10, 36.7, -250, 478]], "dmin_um": 0.0, "moves_ax_cmd_dy_dx_t": [["x", 400, 358, 38, 0.0], ["y", -400, 44, -402, 0.0], ["x", 800, 740, 79, 0.1], ["y", -437, 38, -344, 0.0], ["x", 800, 505, 56, 0.0], ["x", 207, 153, 18, 0.1]], "stage_end_nm": [1256.9, -1632.3], "t_moves": 39.0, "vis": [{"c": [20000, 4096, 2, 0.734, 2594, 12.9], "n": [[2.0, 25.8, 575, 466, 238, 7, 232, 226, 223, 203], [3.5, 14.7, 233, 70, 14, 0, 194, 178, 157, 103], [6.0, 8.6, 10, 3, 0, 0, 69, 31, 7, 3]], "prof": [-53, -41, 11, 10, 8, 7, -5, -8, -5, -1, -2], "t": 9.8, "near_dx_dy_snr": [[-26, -230, 8], [177, 230, 7], [188, 221, 6], [-277, 152, 11], [-276, 169, 11], [-287, 163, 9], [92, -398, 7], [-386, -185, 6], [-199, -407, 7], [-446, -99, 6], [-212, -406, 9], [-451, -113, 7], [-204, -419, 8], [-199, -428, 6]]}, {"c": [20000, 4096, -2, 0.734, 2562, 31.1], "n": [[2.0, 26.0, 242, 237, 230, 200, 621, 487, 159, 6], [3.5, 14.8, 203, 189, 180, 133, 265, 89, 15, 0], [6.0, 8.6, 136, 102, 62, 19, 17, 6, 1, 0]], "prof": [-98, -145, -30, 65, 14, 0, 1, 1, 1, 0, 0], "t": 11.6, "near_dx_dy_snr": [[47, 119, 24], [13, 142, 19], [-31, 143, 12], [-17, 171, 20], [93, -158, 20], [-15, -207, 10], [171, -143, 11], [-33, -226, 26], [-182, -150, 12], [80, 245, 21], [206, -197, 20], [183, 228, 30], [295, -72, 15], [-279, 160, 31]]}, {"c": [20000, 4096, 0, 0.734, 2579, 25.2], "n": [[2.0, 24.6, 3, 1, 0, 0, 2, 0, 0, 0], [3.5, 14.4, 11, 3, 1, 1, 0, 0, 0, 0], [6.0, 8.5, 12, 5, 2, 1, 0, 0, 0, 0]], "prof": [-53, -39, -26, -8, -1, 1, 2, -1, 1, 1, 2], "t": 11.8}, {"c": [20000, 2048, 2, 1.468, 10383, 9.8], "n": [[2.0, 27.6, 559, 448, 218, 18, 241, 234, 227, 201], [3.5, 15.5, 215, 92, 12, 0, 195, 179, 142, 102], [6.0, 9.0, 10, 2, 0, 0, 83, 41, 10, 4]], "prof": [-77, -48, 14, 10, 8, 3, -5, -4, -5, 0, -1], "t": 1.9}, {"c": [50000, 2048, 1, 0.577, 1596, 8.2], "n": [[2.0, 26.5, 39, 6, 0, 0, 28, 26, 21, 8], [3.5, 14.8, 4, 0, 0, 0, 18, 12, 5, 0], [6.0, 8.5, 0, 0, 0, 0, 0, 0, 0, 0]], "prof": null, "t": 3.0}, {"c": [50000, 2048, -1, 0.577, 1586, 10.9], "n": [[2.0, 26.6, 29, 26, 19, 7, 44, 5, 0, 0], [3.5, 14.9, 22, 20, 14, 2, 5, 1, 0, 0], [6.0, 8.6, 11, 2, 1, 1, 0, 0, 0, 0]], "prof": [-73, -90, 48, 0, 3, -1, -1, 1, 0, 0, -1], "t": 3.6}, {"c": [20000, 4096, 4, 0.734, 2609, 30.5], "n": [[2.0, 28.2, 632, 601, 563, 385, 326, 241, 222, 219], [3.5, 15.0, 446, 325, 197, 31, 212, 202, 192, 176], [6.0, 8.8, 71, 20, 7, 1, 148, 112, 82, 36]], "prof": [-106, -80, 31, 29, 22, 20, -8, -19, -8, -3, -2], "t": 14.4}, {"c": [20000, 2048, -2, 1.468, 10258, 24.9], "n": [[2.0, 27.8, 249, 249, 243, 199, 615, 466, 176, 11], [3.5, 15.7, 201, 185, 169, 125, 257, 98, 17, 0], [6.0, 9.1, 142, 101, 59, 22, 19, 6, 2, 0]], "prof": [-101, -143, -63, 63, 16, 2, 2, 0, 0, 0, -1], "t": 2.4}, {"c": [50000, 1024, 1, 1.153, 6390, 3.3], "n": [[2.0, 26.1, 36, 4, 0, 0, 30, 28, 21, 2], [3.5, 14.9, 3, 0, 0, 0, 18, 13, 4, 0], [6.0, 8.7, 0, 0, 0, 0, 0, 0, 0, 0]], "prof": null, "t": 0.5}], "t": 259.6}
parameters: {"region_nm": [256.9029623771213, -2632.3362314596125, 2256.902962377121, -632.3362314596125]}
true particles (the skill cannot see them): {"centre_nm": [1257, -1632], "true_count": 210, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[1206, -1604, 10.3, 1.0], [1290, -1551, 7.5, 1.0], [1352, -1655, 4.6, 1.0], [1144, -1610, 9.1, 1.0], [1136, -1539, 10.0, 1.0], [1060, -1654, 8.8, 1.0], [1512, -1622, 6.0, 1.0], [1086, -1851, 16.2, 1.0], [1489, -1461, 14.3, 1.0], [1073, -1871, 12.6, 1.0], [1191, -1331, 6.0, 1.0], [1067, -1386, 7.0, 1.0], [1216, -1943, 4.9, 1.0], [1571, -1662, 7.2, 1.0]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": -2.934, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 227594.1, "contrast": 2.8055, "true_view_centre_minus_stage_reading_nm": [543, 380]}
  {"beamShift": 0.031, "defocus_nm": -2.916, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 82460.3, "contrast": 0.0084, "true_view_centre_minus_stage_reading_nm": [543, 380]}
  {"beamShift": 0.031, "defocus_nm": -2.917, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 228833.1, "contrast": 0.1979, "true_view_centre_minus_stage_reading_nm": [542, 380]}
  {"beamShift": 0.031, "defocus_nm": -2.907, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 290220.1, "contrast": 2.0195, "true_view_centre_minus_stage_reading_nm": [542, 380]}
  {"beamShift": 0.031, "defocus_nm": -2.903, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 195387.6, "contrast": 0.0931, "true_view_centre_minus_stage_reading_nm": [542, 380]}
  {"beamShift": 0.031, "defocus_nm": -2.895, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 38158.7, "contrast": 0.0123, "true_view_centre_minus_stage_reading_nm": [542, 380]}
  {"beamShift": 0.031, "defocus_nm": -2.907, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 164890.5, "contrast": 0.0059, "true_view_centre_minus_stage_reading_nm": [542, 379]}
  {"beamShift": 0.031, "defocus_nm": -10002.904, "size": 1024, "lens_nm": -10000, "stage_xy_um": [-0.94, -0.8], "mean": 40036.2, "contrast": 0.0282, "true_view_centre_minus_stage_reading_nm": [543, 380]}
  {"beamShift": 0.031, "defocus_nm": -7996.901, "size": 1024, "lens_nm": -8000, "stage_xy_um": [-0.94, -0.8], "mean": 40277.0, "contrast": 0.0248, "true_view_centre_minus_stage_reading_nm": [542, 380]}
  {"beamShift": 0.031, "defocus_nm": -5996.915, "size": 1024, "lens_nm": -6000, "stage_xy_um": [-0.94, -0.8], "mean": 40523.4, "contrast": 0.0211, "true_view_centre_minus_stage_reading_nm": [542, 379]}
  {"beamShift": 0.031, "defocus_nm": -3996.909, "size": 1024, "lens_nm": -4000, "stage_xy_um": [-0.94, -0.8], "mean": 40773.2, "contrast": 0.0171, "true_view_centre_minus_stage_reading_nm": [541, 379]}
  {"beamShift": 0.031, "defocus_nm": -1996.912, "size": 1024, "lens_nm": -2000, "stage_xy_um": [-0.94, -0.8], "mean": 41019.7, "contrast": 0.0133, "true_view_centre_minus_stage_reading_nm": [540, 379]}
  {"beamShift": 0.031, "defocus_nm": 3.099, "size": 1024, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 41261.2, "contrast": 0.0115, "true_view_centre_minus_stage_reading_nm": [540, 379]}
  {"beamShift": 0.031, "defocus_nm": 2003.092, "size": 1024, "lens_nm": 2000, "stage_xy_um": [-0.94, -0.8], "mean": 41512.0, "contrast": 0.013, "true_view_centre_minus_stage_reading_nm": [539, 378]}
  {"beamShift": 0.031, "defocus_nm": 4003.095, "size": 1024, "lens_nm": 4000, "stage_xy_um": [-0.94, -0.8], "mean": 41764.6, "contrast": 0.0174, "true_view_centre_minus_stage_reading_nm": [538, 378]}
  {"beamShift": 0.031, "defocus_nm": 6003.089, "size": 1024, "lens_nm": 6000, "stage_xy_um": [-0.94, -0.8], "mean": 42014.1, "contrast": 0.0228, "true_view_centre_minus_stage_reading_nm": [537, 378]}
  {"beamShift": 0.031, "defocus_nm": 8003.077, "size": 1024, "lens_nm": 8000, "stage_xy_um": [-0.94, -0.8], "mean": 42263.5, "contrast": 0.0284, "true_view_centre_minus_stage_reading_nm": [537, 378]}
  {"beamShift": 0.031, "defocus_nm": 10003.088, "size": 1024, "lens_nm": 10000, "stage_xy_um": [-0.94, -0.8], "mean": 42526.2, "contrast": 0.0338, "true_view_centre_minus_stage_reading_nm": [536, 378]}
  {"beamShift": 0.031, "defocus_nm": 2997.097, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-0.94, -0.8], "mean": 41629.2, "contrast": 0.015, "true_view_centre_minus_stage_reading_nm": [537, 378]}
  {"beamShift": 0.031, "defocus_nm": 2997.104, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-0.55, -0.8], "mean": 41629.2, "contrast": 0.0149, "true_view_centre_minus_stage_reading_nm": [507, 378]}
  {"beamShift": 0.031, "defocus_nm": 2997.101, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-0.55, -1.2], "mean": 41626.8, "contrast": 0.0149, "true_view_centre_minus_stage_reading_nm": [508, 373]}
  {"beamShift": 0.031, "defocus_nm": 2997.098, "size": 1024, "lens_nm": 3000, "stage_xy_um": [0.25, -1.2], "mean": 41627.9, "contrast": 0.0149, "true_view_centre_minus_stage_reading_nm": [449, 373]}
  {"beamShift": 0.031, "defocus_nm": 2997.099, "size": 1024, "lens_nm": 3000, "stage_xy_um": [0.25, -1.63], "mean": 41623.9, "contrast": 0.0148, "true_view_centre_minus_stage_reading_nm": [449, 465]}
  {"beamShift": 0.031, "defocus_nm": 2997.102, "size": 1024, "lens_nm": 3000, "stage_xy_um": [1.05, -1.63], "mean": 41625.0, "contrast": 0.015, "true_view_centre_minus_stage_reading_nm": [156, 465]}
  {"beamShift": 0.031, "defocus_nm": 2997.092, "size": 1024, "lens_nm": 3000, "stage_xy_um": [1.26, -1.63], "mean": 41632.5, "contrast": 0.0148, "true_view_centre_minus_stage_reading_nm": [103, 465]}
  {"beamShift": 0.031, "defocus_nm": 1997.116, "size": 4096, "lens_nm": 2000, "stage_xy_um": [1.26, -1.63], "mean": 2594.7, "contrast": 0.0323, "true_view_centre_minus_stage_reading_nm": [103, 465]}
  {"beamShift": 0.031, "defocus_nm": -2002.84, "size": 4096, "lens_nm": -2000, "stage_xy_um": [1.26, -1.63], "mean": 2563.0, "contrast": 0.0321, "true_view_centre_minus_stage_reading_nm": [103, 466]}
  {"beamShift": 0.031, "defocus_nm": 3.043, "size": 4096, "lens_nm": 0, "stage_xy_um": [1.26, -1.63], "mean": 2579.9, "contrast": 0.025, "true_view_centre_minus_stage_reading_nm": [100, 468]}
  {"beamShift": 0.031, "defocus_nm": 2003.08, "size": 2048, "lens_nm": 2000, "stage_xy_um": [1.26, -1.63], "mean": 10383.8, "contrast": 0.0307, "true_view_centre_minus_stage_reading_nm": [97, 468]}
  {"beamShift": 0.031, "defocus_nm": 997.087, "size": 2048, "lens_nm": 1000, "stage_xy_um": [1.26, -1.63], "mean": 1596.7, "contrast": 0.0758, "true_view_centre_minus_stage_reading_nm": [92, 466]}

Write the first version.

# Budget
Replies left, including this one: 4. Experiments you may still run: 0. Reply with the complete skill in a ```python block.