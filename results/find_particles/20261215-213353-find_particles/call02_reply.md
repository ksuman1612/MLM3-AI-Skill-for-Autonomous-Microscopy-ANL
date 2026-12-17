The first run had an unspread beam: at 20 kx it lit only a small disc, and at 50 kx its edge swamped every measurement. I therefore have no data yet on particle contrast, image axes or drift, and a skill written now would be a guess.

This experiment measures, in order:
1. **Beam:** find which way C2 spreads the beam, and stop once the 20 kx frame is evenly lit.
2. **Contrast:** particle visibility against defocus at 50 kx, and the number of detections at 20, 28.5 and 36 kx, to find the fastest usable tiling.
3. **Appearance:** blob positions, diameters and aspect ratios in nm at several defoci, to compare with the true list.
4. **Axes:** the stage-to-image matrix at each magnification.
5. **Drift:** repeated views of the start position over the run.

```experiment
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