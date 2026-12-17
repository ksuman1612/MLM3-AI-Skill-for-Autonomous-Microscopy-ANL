The first experiment crashed at its first reading because the stage has no beta value, so nothing has been measured yet. I'm using the second experiment rather than guessing contrast, beam width and focus.

**Design idea to test:** the 3 µm field at 20 kx covers the whole 2 µm region. One defocused 4096 image (about 0.7 nm per pixel) near the region centre may therefore replace tiling and avoid overlaps.

**What this run measures:**
- beam coverage against C2
- a focus series
- real stage travel and image axes, using overlapping images on the way to the region centre
- detection counts against threshold, filter scale, defocus and magnification
- offsets of detected particles near the image centre, to compare with the true positions

Each section is guarded, so one failure cannot lose the rest. The lens settings are restored at the end, and the stage is sent back by command.

```experiment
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