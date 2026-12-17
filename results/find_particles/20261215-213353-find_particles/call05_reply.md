**Diagnosis**
- **Absolute position:** the detections are real. On seed 1, `[-414.7, 1605.4]` and `[-295.3, 1711.7]` are true particles shifted by the same (-48, +249) nm, which agrees with e03. The view is already offset from the stage reading before any move.
- **Stage travel:** e03 moves run in a clean direction, but their length is about 0.7 to 1.07 of the command. The reading therefore can't give the offset.
- **Recall:** too few particles were selected, probably because of low-frequency noise and a skewness-based sign test.

**Changes**
- Zero any image shift, a possible cause of the offset.
- Fit the axes from four single-axis moves.
- Use stronger low-frequency regularisation.
- Find Au in a focused image, which also sets the phase sign.

**Open problem:** if image shift isn't the cause, the offset remains and this will probably still fail. `verified` stays False when the stage doesn't track. Compact diagnostics come first, so the offset can be worked out for each seed.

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