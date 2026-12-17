**Rationale:** I'm running an experiment first because the best strategy depends on things I can't infer from the task text. The 2 um region fits inside one 3 um field at 20 kx. If particles show there with enough defocus and 2048 or 4096 sampling, one image avoids most stage error and overlap handling. Otherwise I need 50 kx tiles registered by their overlaps.

The experiment measures:
- **Start state:** stage position relative to the region, plus the optics readings.
- **Beam:** coverage of the field, and its response to C2 intensity.
- **Focus:** contrast against defocus at 20 kx, to find the in-focus reading.
- **Particles:** size profile and detection counts at 20 kx (2048 and 4096) and 50 kx (1024), for several defocus values.
- **Geometry:** image shift for known stage x and y moves at both magnifications, which gives axes, flips and travel.
- **Time:** cost per image.

```experiment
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