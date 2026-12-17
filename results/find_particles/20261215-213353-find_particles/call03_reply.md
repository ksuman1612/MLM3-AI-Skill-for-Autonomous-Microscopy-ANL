The spread beam works, but three things are still guesses, so I'm using the last experiment now.

- **Field:** 8300x gives about 7.2 um. One 4096 image (about 1.8 nm/px) could cover the whole box with no stitching.
- **Coordinates:** e02 suggests the view jumps by tens to 150 nm with each stage move and holds still when idle. Matches must be within 10-35 nm over 6 um, so I need the true view offset, the rotation and the size of the stage error.
- **Appearance:** I need the contrast, measured diameter and aspect of known particles, in and out of focus.

The experiment takes overviews at two defocus values, then makes 2 um stage moves. To calibrate, it fits detections to the 14 particles per start that your evidence already listed. That list is for this measurement only and will not go into the skill.

```experiment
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