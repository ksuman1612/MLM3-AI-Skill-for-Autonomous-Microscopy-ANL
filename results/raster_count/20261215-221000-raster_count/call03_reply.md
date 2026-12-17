The evidence shows that one 20 kx frame (3.0 µm) covers the 2 µm region with about 400 nm of margin, so no tiling or overlap handling is needed.

- **Illumination:** step C2 until the view is evenly lit.
- **Focus:** fit contrast variance at three defocus values, then work about 2 µm under focus.
- **Position:** measure each stage move by image correlation. This gives real travel and the image axes, and the region mask absorbs the remaining error.
- **False peaks:** in seed 1, long chains of peaks follow an arc of roughly 400 nm radius, probably a film-hole edge. They roughly double the raw count. Connected ridges of 60 nm or more are rejected, unless a peak is far stronger than the ridge.
- **Double peaks:** maxima within 12 nm are merged, because large particles show several.

**Remaining risk:** the stage reading is already wrong by up to about 0.5 µm at the start. The skill cannot see this, and `verified` does not cover it.

```python
SKILL = {"name": "raster_count", "task": "raster_count", "instrument": "TEM",
         "description": "Count gold particles in a region from one defocused 20 kx frame, with stage travel "
                        "measured by image correlation and film-edge fringes rejected",
         "parameters": {}}

import time
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def run(microscope, region_nm=None, **params):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    stage = m.specimen.stage
    info = {}

    def grab(size, exp):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        d = np.asarray(r.data, dtype=np.float32)
        return d, float(r.metadata.binary_result.pixel_size.x) * 1e9

    def dog(d, px, s):
        bg = ndi.gaussian_filter(d, 30.0 / px)
        f = d / np.maximum(bg, 1.0) - 1.0
        return ndi.gaussian_filter(f, s / px) - ndi.gaussian_filter(f, 1.6 * s / px)

    def noise(g):
        return 1.4826 * float(np.median(np.abs(g - np.median(g)))) + 1e-12

    f0 = float(foc.defocus)
    i0 = float(m.optics.intensity)
    mag0 = m.optics.magnification.value
    p0 = stage.position
    sx0, sy0 = float(p0.x), float(p0.y)

    if region_nm is None:
        region_nm = [sx0 * 1e9 - 1000, sy0 * 1e9 - 1000, sx0 * 1e9 + 1000, sy0 * 1e9 + 1000]
    rx0, rx1 = sorted((float(region_nm[0]), float(region_nm[2])))
    ry0, ry1 = sorted((float(region_nm[1]), float(region_nm[3])))
    target = np.array([0.5 * (rx0 + rx1), 0.5 * (ry0 + ry1)])

    mags = list(m.optics.magnification.available_values)
    i20 = int(np.argmin([abs(float(v.nominal) - 20000) for v in mags]))
    if abs(float(mag0.nominal) - float(mags[i20].nominal)) > 1:
        m.optics.magnification.value = mags[i20]

    # ---- 1. even illumination ------------------------------------------------
    best = None
    lit = False
    for di in (0.0, -0.1, 0.1, -0.15, 0.15, -0.2, 0.2, -0.3, 0.3):
        v = i0 + di
        if not 0.0 <= v <= 1.0:
            continue
        m.optics.intensity = v
        d, px = grab(512, 0.5)
        b = d[:512, :512].reshape(8, 64, 8, 64).mean(axis=(1, 3))
        q = float(b.min()) / max(float(b.max()), 1.0)
        mean = float(d.mean())
        if mean < 5000:
            q *= mean / 5000.0
        if best is None or q > best[0]:
            best = (q, v, mean)
        if q > 0.93:
            lit = True
            break
    if not lit:
        m.optics.intensity = best[1]
        lit = best[0] > 0.6
    info["C2"] = round(best[1], 4)
    info["evenness"] = round(best[0], 3)
    # exposure giving about 10000 counts per pixel at size 2048 (16 times fewer than at 512)
    rate = max(2.0 * best[2] / 16.0, 1.0)
    exp = float(np.clip(10000.0 / rate, 0.5, 4.0))

    # ---- 2. defocus of least contrast ----------------------------------------
    def frame():
        d, px = grab(1024, exp)
        return dog(d, px, 4.0), px

    def var(g):
        c = g.shape[0] // 10
        s = noise(g)
        return float(np.var(np.clip(g[c:-c, c:-c], -40 * s, 40 * s))) * 1e8

    centre = f0
    focus_ok = False
    prev = None
    step = 6e-6
    for k in range(5):
        vals = []
        for off in (0.0, step, -step):
            foc.defocus = centre + off
            prev, px = frame()
            vals.append(var(prev))
        v0, vp, vm = vals
        curv = vp + vm - 2 * v0
        if curv > 0.3 * v0:
            d = step * (vm - vp) / (2 * curv)
            if abs(d) <= 0.4 * step:
                centre += d
                focus_ok = True
                break
            centre += float(np.clip(d, -1.5 * step, 1.5 * step))
        else:
            if max(vals) < 1.15 * min(vals):
                break                       # no contrast that depends on focus
            centre += 1.5 * step if vp < vm else -1.5 * step
    info["focus_um"] = round(centre * 1e6, 2)
    # the last frame was taken under focus by about one step: keep this setting for registration

    # ---- 3. go to the region, measuring the real travel ----------------------
    def shift(a, b):
        sa, sb = noise(a), noise(b)
        A = np.fft.rfft2(np.clip(a, -10 * sa, 10 * sa))
        B = np.fft.rfft2(np.clip(b, -10 * sb, 10 * sb))
        c = np.fft.irfft2(A * np.conj(B), s=a.shape)
        i = np.array(np.unravel_index(int(np.argmax(c)), c.shape), dtype=float)
        z = float((c.max() - c.mean()) / (c.std() + 1e-30))
        n = np.array(c.shape)
        i = np.where(i > n / 2, i - n, i)
        return i, z

    view = np.array([sx0, sy0]) * 1e9       # believed view centre, specimen nm
    axes = [None, None]                     # image direction (row, col) of specimen x and y
    reg_ok = True
    moves = []

    def matrix():
        ex, ey = axes
        if ex is None and ey is None:
            ex, ey = np.array([1.0, 0.0]), np.array([0.0, 1.0])
        elif ey is None:
            ey = np.array([-ex[1], ex[0]])
        elif ex is None:
            ex = np.array([ey[1], -ey[0]])
        return np.column_stack([ex, ey])

    for k in range(9):
        if time.time() - t0 > 220:
            break
        rem = target - view
        need = []
        for j in (0, 1):
            # an axis of unknown direction needs a smaller remainder, since its sign is a guess
            need.append(abs(rem[j]) > (200.0 if axes[j] is not None else 60.0))
        cmd = np.zeros(2)
        single = None
        unknown = [j for j in (0, 1) if axes[j] is None]
        if not any(need):
            if len(unknown) < 2:
                break
            single = 0
            cmd[0] = 300.0 if rem[0] >= 0 else -300.0
        else:
            todo = [j for j in unknown if need[j]]
            if len(unknown) == 2 or todo:
                cand = todo if todo else [0, 1]
                single = max(cand, key=lambda j: abs(rem[j]))
                s = rem[single] / 0.9
                if abs(s) < 150:
                    s = 150.0 * np.sign(s)
                cmd[single] = np.clip(s, -1000, 1000)
            else:
                for j in (0, 1):
                    if need[j]:
                        cmd[j] = np.clip(rem[j] / 0.9, -1000, 1000)
        p = stage.position
        kw = {}
        if cmd[0] != 0:
            kw["x"] = float(p.x) + cmd[0] * 1e-9
        if cmd[1] != 0:
            kw["y"] = float(p.y) + cmd[1] * 1e-9
        stage.absolute_move(StagePosition(**kw))
        cur, px = frame()
        sh, z = shift(prev, cur)
        v = sh * px                         # travel of the view in the image frame
        length = float(np.hypot(v[0], v[1]))
        ratio = length / max(float(np.hypot(cmd[0], cmd[1])), 1.0)
        good = z > 7 and 0.55 < ratio < 1.2
        if good:
            if single is not None:
                axes[single] = v / length * np.sign(cmd[single])
                view[single] += length * np.sign(cmd[single])
            else:
                view = view + np.linalg.solve(matrix(), v)
        else:
            reg_ok = False
            view = view + 0.88 * cmd
        moves.append([int(cmd[0]), int(cmd[1]), int(v[0]), int(v[1]), round(z, 1)])
        prev = cur
    info["moves"] = moves
    M = matrix()
    if abs(np.linalg.det(M)) < 0.8:         # the axes must be nearly perpendicular
        reg_ok = False
        axes[1] = None
        M = matrix()

    # ---- 4. counting frame ---------------------------------------------------
    # Amplitude contrast puts the contrast minimum about 0.5 um above true focus,
    # so 2.5 um below the minimum is about 2 um of true underfocus.
    foc.defocus = centre - 2.5e-6
    d, px = grab(2048, exp)
    n = d.shape[0]
    mid = (n - 1) / 2.0
    g = dog(d, px, 2.0)
    lo, hi = np.percentile(g, [0.05, 99.95])
    sign = -1.0 if -lo >= hi else 1.0       # particle cores carry the stronger tail
    g = g * sign
    g = g - float(np.median(g))
    mad = noise(g)
    info["polarity"] = int(sign)

    h = max(1, int(round(4.0 / px)))
    edge = int(np.ceil(15.0 / px))
    pk = (ndi.maximum_filter(g, size=2 * h + 1) == g) & (g > 7.0 * mad)
    pk[:edge] = False
    pk[-edge:] = False
    pk[:, :edge] = False
    pk[:, -edge:] = False
    ys, xs = np.nonzero(pk)
    snr = g[ys, xs] / mad

    # Fresnel fringes of film edges are long connected ridges, particles are compact.
    rad = max(1, int(round(3.0 / px)))
    yy, xx = np.mgrid[-rad:rad + 1, -rad:rad + 1]
    disk = (yy ** 2 + xx ** 2) <= rad ** 2 + 0.5
    wide = ndi.binary_dilation(g > 5.0 * mad, structure=disk)
    lab, nlab = ndi.label(wide, structure=np.ones((3, 3)))
    is_long = np.zeros(nlab + 1, dtype=bool)
    for i, sl in enumerate(ndi.find_objects(lab)):
        if sl is None:
            continue
        a = (sl[0].stop - sl[0].start - 2 * rad) * px
        b = (sl[1].stop - sl[1].start - 2 * rad) * px
        is_long[i + 1] = np.hypot(max(a, 0), max(b, 0)) >= 60.0
    n_fringe = 0
    if is_long.any() and len(ys):
        on = is_long[lab[ys, xs]]
        dist = ndi.distance_transform_edt(~is_long[lab]) * px
        near = dist[ys, xs] <= 12.0
        level = float(np.median(snr[on])) if on.any() else 12.0
        drop = near & (snr < 2.0 * level)
        n_fringe = int(drop.sum())
        ys, xs, snr = ys[~drop], xs[~drop], snr[~drop]
    info["fringe_peaks_rejected"] = n_fringe

    # large particles give several maxima along the rim: merge close ones
    if len(ys):
        pts = np.column_stack([ys, xs]).astype(float)
        pairs = cKDTree(pts).query_pairs(12.0 / px, output_type="ndarray").reshape(-1, 2)
        gr = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(pts), len(pts)))
        ng, gl = connected_components(gr, directed=False)
        cnt = np.bincount(gl, minlength=ng).astype(float)
        cy = np.bincount(gl, weights=pts[:, 0], minlength=ng) / cnt
        cx = np.bincount(gl, weights=pts[:, 1], minlength=ng) / cnt
        top = np.zeros(ng)
        np.maximum.at(top, gl, snr)
        vec = np.vstack([(cy - mid) * px, (cx - mid) * px])
        spec = np.linalg.solve(M, vec)
        X, Y = view[0] + spec[0], view[1] + spec[1]
        inside = (X >= rx0) & (X < rx1) & (Y >= ry0) & (Y < ry1)
        raw = int(inside.sum())
        strict = int((inside & (top > 10.0)).sum())
    else:
        raw = strict = 0

    # part of the region that the frame really covers
    gx, gy = np.meshgrid(np.linspace(rx0, rx1, 61), np.linspace(ry0, ry1, 61))
    im = M @ np.vstack([gx.ravel() - view[0], gy.ravel() - view[1]]) / px + mid
    cover = float(np.mean((im[0] >= edge) & (im[0] < n - edge) & (im[1] >= edge) & (im[1] < n - edge)))
    count = int(round(raw / cover)) if cover > 0.2 else raw

    stable = raw >= 10 and strict >= 0.8 * raw
    verified = bool(lit and focus_ok and reg_ok and stable and cover > 0.98)
    info.update({"raw": raw, "strict": strict, "coverage": round(cover, 3),
                 "view_nm": [round(float(view[0])), round(float(view[1]))],
                 "axes": np.round(M, 3).tolist(), "lit": bool(lit), "focus_ok": focus_ok,
                 "registration_ok": reg_ok, "exposure_s": round(exp, 2)})

    if not verified:
        try:
            foc.defocus = f0
            m.optics.intensity = i0
            m.optics.magnification.value = mag0
            stage.absolute_move(StagePosition(x=sx0, y=sy0))
        except Exception as e:
            info["restore_error"] = repr(e)[:150]

    info["t"] = round(time.time() - t0, 1)
    return {"count": count, "verified": verified, "info": info}
```