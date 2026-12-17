**Design.** Defocus contrast from MgO and ZnO is nearly all phase. I take two whole-field 8300x images at ±4 µm about a measured focus and invert their difference to a projected-phase map, where cubes, spheres and needles all become solid blobs. Each blob is cut at a fraction of its own peak and then sized. Needles use volume-equivalent diameter, which fits the e03 sizes. Both overviews precede any stage move. Image axes come from the directions of two later stage moves.

**Known risk.** In seed 1 (e02 and e03), the view centre was already about 250 nm from the stage reading before any move, and 2 µm moves came out up to 27% short. I found no observable that gives this absolute offset. This version therefore uses the stage reading as the centre, so F1 may fail even if detection is good. It returns `verified: True` only if the measured moves match the stage readings. The `nearest` list lets the next version separate offset errors from detection errors.

```python
SKILL = {"name": "find_particles", "task": "find_particles", "instrument": "TEM",
         "description": "Two-defocus phase map of the whole box at low magnification, particle sizing, "
                        "image axes from stage moves",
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


def image_shift(a, b, px):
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


def phase_map(plus, minus, px, lam, df_nm):
    """Regularised inversion of the defocus difference: projected phase, particles positive."""
    g = flat(plus, px) - flat(minus, px)
    n = g.shape[0]
    F = sfft.rfft2(g, workers=-1)
    qy = sfft.fftfreq(n, px).astype(np.float32)[:, None]
    qx = sfft.rfftfreq(n, px).astype(np.float32)[None, :]
    q2 = qy ** 2 + qx ** 2
    chi = math.pi * lam * df_nm * q2
    s = np.where(chi < math.pi / 2, np.sin(np.minimum(chi, math.pi / 2)), 1.0)
    chi_r = math.pi * lam * df_nm / 300.0 ** 2
    F *= np.exp(-2 * math.pi ** 2 * px ** 2 * q2) / (4.0 * (s + chi_r))
    F[0, 0] = 0
    t = sfft.irfft2(F, s=g.shape, workers=-1).astype(np.float32)
    sub = t[::5, ::5]
    med = float(np.median(sub))
    t -= med
    sub = sub - med
    flipped = float(np.mean(sub.astype(float) ** 3)) < 0
    if flipped:
        t = -t
        sub = -sub
    sg = 1.4826 * float(np.median(np.abs(sub)))
    return t, sg, flipped


def measure(r, oy, ox, peak, px):
    yy, xx = np.nonzero(r)
    a = float(len(yy))
    cov = np.cov(np.vstack([xx, yy])) + np.eye(2) / 12.0
    ev = np.linalg.eigvalsh(cov)
    asp_m = math.sqrt(ev[1] / max(ev[0], 1e-6))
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


def detect(t, sg, px, min_nm):
    base = 4.5 * sg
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
            # second pass with a level that a single spike cannot set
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
    out = {"positions_nm": [], "verified": False}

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

    try:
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
        out["beam"] = [round(float(m.optics.intensity), 3), round(c), lit]
        if not lit:
            out["reason"] = "could not light the field evenly"
            return out
        rate = c / 0.2                        # counts per 512 pixel per s

        # 2. focus: image variance is symmetric about true focus
        setmag(50000)
        centre, focus_ok, trace = 0.0, False, []
        for attempt in range(4):
            ks = np.array([-6.0, -3.0, 0.0, 3.0, 6.0])
            va = []
            for k in ks:
                foc.defocus = d0 + (centre + k) * 1e-6
                d, px = grab(512, 0.5)
                f = ndi.gaussian_filter(flat(d, px), 1.0)
                va.append(float(f[20:-20, 20:-20].var()))
            co = np.polyfit(ks, va, 2)
            vert = -co[1] / (2 * co[0]) if co[0] > 0 else None
            trace.append([round(centre, 2), None if vert is None else round(float(vert), 2)])
            if vert is not None and abs(vert) < 2.0:
                centre += float(vert)
                focus_ok = True
                break
            if vert is not None and abs(vert) < 6.0:
                centre += float(vert)
            else:
                centre += float(ks[int(np.argmin(va))])
        out["focus_um"] = trace
        if not focus_ok:
            centre = 0.0

        # 3. two overviews of the whole box, before any stage move
        setmag(8300)
        df = 4.0
        exp = float(np.clip(9000.0 * 64.0 / max(rate, 1.0), 0.5, 4.0))
        foc.defocus = d0 + (centre + df) * 1e-6
        plus, px = grab(4096, exp)
        foc.defocus = d0 + (centre - df) * 1e-6
        minus, px = grab(4096, exp)
        out["t_images"] = round(time.time() - t0, 1)

        # 4. image axes from the direction of two stage moves
        ref = minus.reshape(512, 8, 512, 8).sum(axis=(1, 3))
        exp2 = float(np.clip(1.0e5 / max(rate, 1.0), 0.2, 2.0))
        axes_ok = False
        ax = np.array([1.0, 0.0])
        det = 1.0
        stage_err = 1e9
        for step in (1500.0, 800.0):
            moved = True
            r0 = pos()
            m.specimen.stage.absolute_move(StagePosition(x=x0 + step * 1e-9))
            r1 = pos()
            a, pxs = grab(512, exp2)
            sx, kx = image_shift(ref, a, pxs)
            m.specimen.stage.absolute_move(StagePosition(y=y0 + step * 1e-9))
            r2 = pos()
            b, pxs = grab(512, exp2)
            sy, ky = image_shift(a, b, pxs)
            nx, ny = float(np.hypot(*sx)), float(np.hypot(*sy))
            out["moves"] = [[round(float(v)) for v in (*(r1 - r0), *sx, kx)],
                            [round(float(v)) for v in (*(r2 - r1), *sy, ky)]]
            if min(nx, ny) > 0.3 * step and min(kx, ky) > 8:
                ux, uy = -sx / nx, -sy / ny
                det = 1.0 if ux[0] * uy[1] - ux[1] * uy[0] > 0 else -1.0
                e2 = np.array([uy[1], -uy[0]]) * det
                ang = math.degrees(math.acos(float(np.clip(ux @ e2, -1, 1))))
                out["axis_disagreement_deg"] = round(ang, 2)
                if ang < 4.0:
                    ax = (ux + e2) / np.hypot(*(ux + e2))
                    axes_ok = True
                    stage_err = max(abs(nx - abs(float((r1 - r0)[0]))),
                                    abs(ny - abs(float((r2 - r1)[1]))))
                    break
            # new reference at the start position for the second attempt
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            ref, pxs = grab(512, exp2)
        if not axes_ok:
            out["reason"] = "image axes could not be measured"
            return out
        ay = det * np.array([-ax[1], ax[0]])
        A = np.column_stack([ax, ay])         # specimen -> image, orthonormal
        out["A"] = np.round(A, 4).tolist()

        # 5. phase map and particles
        lam = wavelength_nm(float(m.optics.acceleration_voltage.value))
        t, sg, flipped = phase_map(plus, minus, px, lam, df * 1000.0)
        det_all = detect(t, sg, px, size_nm[0])
        out["phase_noise"] = round(sg, 4)
        out["sign_flipped"] = bool(flipped)
        out["n_all"] = int(len(det_all))
        if len(det_all) == 0:
            out["reason"] = "no particles seen"
            return out
        u = (det_all[:, :2] - (t.shape[0] - 1) / 2.0) * px
        s = u @ A                             # A is orthonormal: inverse = transpose
        dia, asp = det_all[:, 2], det_all[:, 3]

        # a tilted needle looks shorter than it is, so its lower limit is relaxed
        lo = 0.0 if aspect[0] <= 1.2 else 1.0 + 0.4 * (aspect[0] - 1.0)
        hi = aspect[1] * 1.15
        inbox = (np.abs(s[:, 0]) <= 3000) & (np.abs(s[:, 1]) <= 3000)
        good = inbox & (dia >= size_nm[0]) & (dia <= size_nm[1]) & (asp >= lo) & (asp <= hi)
        p = s[good] + start
        out["positions_nm"] = [[round(float(a), 1), round(float(b), 1)] for a, b in p]
        out["n_selected"] = int(good.sum())

        # summaries for checking
        out["table_d_asp"] = np.histogram2d(
            dia[inbox], asp[inbox],
            bins=[[0, 10, 20, 30, 45, 60, 1e4], [0, 1.3, 1.6, 2.2, 3, 4, 1e4]])[0].astype(int).tolist()
        near = np.argsort(np.hypot(s[:, 0], s[:, 1]))[:45]
        out["nearest"] = [[round(float(s[i, 0] + start[0])), round(float(s[i, 1] + start[1])),
                           round(float(dia[i]), 1), round(float(asp[i]), 1),
                           round(float(det_all[i, 4]), 2), round(float(det_all[i, 5]), 1)] for i in near]

        # the positions are only as good as the stage reading: compare it with the observed moves
        out["stage_error_nm"] = round(float(stage_err), 1)
        tol = 0.25 * (size_nm[0] + size_nm[1]) + 5.0
        out["verified"] = bool(focus_ok and axes_ok and good.sum() >= 3 and stage_err < tol)
        if stage_err >= tol:
            out["reason"] = "view does not follow the stage reading; absolute position is uncertain"
    except Exception as e:
        out["error"] = repr(e)[:300]
        out["verified"] = False
    finally:
        foc.defocus = d0
        m.optics.intensity = i0
        m.optics.magnification.value = mag0
        if moved:
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
        out["total_s"] = round(time.time() - t0, 1)
    return out
```