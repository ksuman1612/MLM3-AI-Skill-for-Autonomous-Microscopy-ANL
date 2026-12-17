The first version depends on things I would otherwise guess, so I'm starting with an experiment. It measures:

- the start state and how evenly the beam lights the image
- contrast against defocus at 50 kx and 20 kx
- the stage-to-image matrix at both magnifications
- drift over time
- time per image at each size and exposure
- particle size, shape and contrast, from a blob list and a coarse picture

The main design choice is the tiling. At 20 kx with strong defocus, about 9 to 16 tiles cover the box, against about 36 at 50 kx. The true values returned for each image will also show whether the stage readback follows the drift, and so whether tiles must be registered by their overlaps.

```experiment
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