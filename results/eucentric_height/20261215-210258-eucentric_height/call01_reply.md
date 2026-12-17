The plan is to find the height from tilt-induced image shift: for a height error dz, a tilt change moves the specimen by about dz·sin(alpha), perpendicular to the tilt axis. Moving Z by a known step calibrates the sign and scale at run time.

Before writing the skill I need to know:
- which magnification shows the beam, and how the beam responds to beam shift and C2
- which defocus gives enough contrast to register images
- how repeatable the shift is against tilt and against Z
- how long each call takes

This experiment measures all of these in one run. It has a time guard, and each section is isolated so that one failure does not lose the rest.

```experiment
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