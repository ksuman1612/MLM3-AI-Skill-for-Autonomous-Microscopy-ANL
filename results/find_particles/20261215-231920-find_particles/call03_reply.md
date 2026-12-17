**Diagnosis**

- **Drift (seeds 29 and 34, likely 23 and 25):** The start was in focus in the four seeds shown, yet every run used 11 images. The focus ratio limit of 0.25 is too strict, because a focused start already gives about 0.25 to 0.35. The view drifts by 5 to 15 nm during the needless series, while the tolerance for a 10 nm particle is only 10 nm. `VIEW_OFFSET_NM` matches the second image, not the eleventh.
- **Needles cut into beads (seeds 22, 24 and probably 35):** Returned positions form lines spaced 15 to 20 nm apart. `split_mask` splits rough, thin needles at pixel-scale bumps, which loses needles and adds false round particles.

**Repair**

- The focus limit now separates a focused start from an error of about 2.5 µm.
- If the series does run, the first image is kept when focus was fine. Otherwise drift is measured by correlation and removed.
- Splitting now needs a real neck, and elongated outlines are closed or kept whole.

This version has not been run.

```python
import math
import time
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import label, regionprops
from skimage.morphology import disk
from skimage.segmentation import watershed
from skimage.feature import peak_local_max
from autoscript_tem_microscope_client.enumerations import CameraType

SKILL = {
    "name": "find_particles",
    "task": "find_particles",
    "instrument": "TEM",
    "description": "Takes one in-focus check image and one underfocused overview, selects particles by "
                   "equivalent diameter and aspect ratio; runs a through-focus series only if the "
                   "focus check fails, and then removes the drift it caused.",
    "parameters": {"size_nm": "[min, max]", "aspect": "[min, max]"},
}

MAG = 8300.0
C2 = 0.70
UNDERFOCUS_UM = 16.0
# Image to specimen calibration at 8300x.
ANGLE_DEG = 276.28
SCALE = 0.9987
VIEW_OFFSET_NM = (-8.5, -6.0)   # view centre at 8300x minus start position
HALF_BOX_NM = 3000.0
STEP_UM = 6.0
# Start contrast / contrast at 16 um underfocus. In focus the start image still
# holds absorption contrast and noise (ratio about 0.3); an error of 2.5 um
# more than doubles its contrast.
FOCUS_RATIO_MAX = 0.45
FOCUS_KEEP_UM = 3.0     # a smaller focus error does not need a new image
NECK = 0.75             # a neck must be narrower than this part of the smaller body


def grab(m, size, exposure):
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure)
    px = float(r.metadata.binary_result.pixel_size.x) * 1e9
    return np.asarray(r.data, dtype=np.float32), px


def evenness(im):
    """Darkest / brightest block of a 8 x 8 grid of block medians."""
    n = im.shape[0] // 8
    b = np.array([[np.median(im[i * n:(i + 1) * n, j * n:(j + 1) * n])
                   for j in range(8)] for i in range(8)])
    return float(b.min() / max(b.max(), 1e-6)), float(b.mean())


def contrast(im):
    """Variance of fine detail relative to the local brightness."""
    bg = np.maximum(ndi.gaussian_filter(im, 15), 1e-3)
    f = im / bg
    g = ndi.gaussian_filter(f, 0.7) - ndi.gaussian_filter(f, 3.0)
    return float(np.var(np.clip(g, -0.2, 0.2)))


def rms_contrast(im):
    """Standard deviation of the image divided by its wide local mean."""
    bg = np.maximum(ndi.uniform_filter(im, 51), 1e-3)
    return float(np.std(im / bg))


def bin2(im):
    n = im.shape[0] // 2 * 2
    k = im.shape[1] // 2 * 2
    return im[:n, :k].reshape(n // 2, 2, k // 2, 2).mean(axis=(1, 3))


def drift_between(a, b, reach=40):
    """Shift (rows, cols) of the specimen from image a to image b, and a
    flag. Uses the size of the contrast, so its sign does not matter."""
    def prep(im):
        bg = np.maximum(ndi.uniform_filter(im, 101), 1e-3)
        e = np.clip(np.abs(im / bg - 1.0), 0, 0.3)
        e = ndi.gaussian_filter(e, 2.0)
        return np.fft.rfft2(e - e.mean())
    cc = np.fft.irfft2(np.conj(prep(a)) * prep(b), s=a.shape)
    cc = np.fft.fftshift(cc)
    r0, c0 = a.shape[0] // 2, a.shape[1] // 2
    win = cc[r0 - reach:r0 + reach + 1, c0 - reach:c0 + reach + 1]
    i, j = np.unravel_index(int(np.argmax(win)), win.shape)
    ok = (win[i, j] > 6.0 * float(np.std(cc))
          and 0 < i < 2 * reach and 0 < j < 2 * reach)
    if not ok:
        return (0.0, 0.0), False
    return (float(i - reach), float(j - reach)), True


def fit_focus(d, v):
    """Symmetric, saturating well: a + b s^2 / (1 + s^2 / w^2), s = d - c."""
    d = np.asarray(d, float)
    v = np.asarray(v, float)
    scale = max(float(v.max()), 1e-12)
    y = v / scale
    best = None
    for w in (3.0, 5.0, 8.0, 12.0, 20.0, 40.0):
        for c in np.arange(d.min(), d.max() + 0.01, 0.25):
            s2 = (d - c) ** 2
            q = s2 / (1.0 + s2 / w ** 2)
            q0 = q - q.mean()
            den = float((q0 ** 2).sum())
            if den <= 0:
                continue
            b = float((q0 * (y - y.mean())).sum()) / den
            if b <= 0:
                continue
            res = float(((y - y.mean() - b * q0) ** 2).sum())
            if best is None or res < best[0]:
                best = (res, float(c), w)
    if best is None:
        return None, 0.0
    tot = max(float(((y - y.mean()) ** 2).sum()), 1e-12)
    return best[1], 1.0 - best[0] / tot


def focus_series(m, base, first):
    """Full through-focus series; returns centre (um from base), ok, info."""
    scan = {0.0: contrast(first)}

    def measure(rel):
        rel = round(float(rel), 2)
        if rel not in scan:
            m.optics.focusing.tem.defocus = base + rel * 1e-6
            scan[rel] = contrast(grab(m, 1024, 0.5)[0])

    for k in (-3, -2, -1, 1, 2, 3):
        measure(k * STEP_UM)
    centre, r2 = None, 0.0
    for attempt in range(4):
        ds = sorted(scan)
        vs = [scan[d] for d in ds]
        centre, r2 = fit_focus(ds, vs)
        guess = centre if centre is not None else ds[int(np.argmin(vs))]
        low = guess < ds[0] + STEP_UM
        high = guess > ds[-1] - STEP_UM
        if attempt == 3 or not (low or high):
            break
        for k in (1, 2):
            measure(ds[0] - k * STEP_UM if low else ds[-1] + k * STEP_UM)
    if centre is not None:
        measure(centre - 3.0)
        measure(centre + 3.0)
        ds = sorted(scan)
        centre, r2 = fit_focus(ds, [scan[d] for d in ds])
    ds = sorted(scan)
    vs = np.array([scan[d] for d in ds])
    rise = float(vs.max() / max(vs.min(), 1e-12))
    ok = (centre is not None and r2 > 0.75 and rise > 1.15
          and ds[0] + 3 < centre < ds[-1] - 3)
    if centre is None:
        centre = float(ds[int(np.argmin(vs))])
    info = dict(focus_fit_r2=round(r2, 3), focus_rise=round(rise, 3),
                focus_scan=[[d, float("%.4g" % scan[d])] for d in ds])
    return centre, bool(ok), info


def shape_of(coords):
    """Centre, length and width (pixels) of a set of pixels."""
    c = coords.mean(axis=0)
    q = coords - c
    cov = q.T @ q / len(coords) + np.eye(2) / 12.0
    e, vec = np.linalg.eigh(cov)
    return c, math.sqrt(12 * e[1]), math.sqrt(12 * e[0]), vec[:, 1]


def solidity_of(mask):
    p = regionprops(mask.astype(np.uint8))
    return float(p[0].solidity) if p else 0.0


def merge_without_neck(lab, dist, n):
    """Join watershed parts unless a real neck lies between them. A needle of
    constant width has no neck, so its pieces are joined again."""
    peak = {i: float(dist[lab == i].max()) for i in range(1, n + 1)
            if np.any(lab == i)}
    saddle = {}
    h, w = lab.shape
    pairs = ((lab[:, :-1], lab[:, 1:], dist[:, :-1], dist[:, 1:]),
             (lab[:-1, :], lab[1:, :], dist[:-1, :], dist[1:, :]))
    for la, lb, da, db in pairs:
        sel = (la != lb) & (la > 0) & (lb > 0)
        for a, b, s in zip(la[sel], lb[sel], np.minimum(da[sel], db[sel])):
            key = (int(min(a, b)), int(max(a, b)))
            saddle[key] = max(saddle.get(key, 0.0), float(s))
    lab = lab.copy()
    while saddle:
        key = max(saddle, key=lambda k: saddle[k] / max(min(peak[k[0]], peak[k[1]]), 1e-6))
        a, b = key
        if saddle[key] / max(min(peak[a], peak[b]), 1e-6) <= NECK:
            break
        lab[lab == b] = a
        peak[a] = max(peak[a], peak[b])
        del peak[b]
        new = {}
        for (p, q), s in saddle.items():
            p = a if p == b else p
            q = a if q == b else q
            if p == q:
                continue
            k2 = (min(p, q), max(p, q))
            new[k2] = max(new.get(k2, 0.0), s)
        saddle = new
    return lab, sorted(peak)


def split_mask(mask):
    """Split touching particles at the real necks of the distance map."""
    dist = ndi.gaussian_filter(ndi.distance_transform_edt(mask), 0.7)
    md = max(2, int(round(0.6 * dist.max())))
    pk = peak_local_max(dist, min_distance=md, threshold_abs=0.4 * dist.max(),
                        labels=mask.astype(np.int32), exclude_border=False)
    if len(pk) < 2:
        return [np.argwhere(mask)]
    mk = np.zeros(mask.shape, np.int32)
    for i, (r, c) in enumerate(pk):
        mk[r, c] = i + 1
    lab = watershed(-dist, mk, mask=mask)
    lab, ids = merge_without_neck(lab, dist, len(pk))
    out = [np.argwhere(lab == i) for i in ids]
    out = [o for o in out if len(o) >= 8]
    return out if out else [np.argwhere(mask)]


def close_outline(image, area, elongated):
    """Close an open outline locally. Returns pixel coordinates or None."""
    for rad in (2, 3):
        pad = np.pad(image, 8)
        cl = ndi.binary_fill_holes(ndi.binary_closing(pad, structure=disk(rad)))
        grown = cl.sum() > 1.25 * area
        if not (grown or elongated):
            continue
        if solidity_of(cl) <= 0.85:
            continue
        co = np.argwhere(cl) - 8
        if elongated:
            # The closed shape must still be a needle.
            _, L, W, _ = shape_of(co.astype(float))
            if L / W < 2.3:
                continue
        return co
    return None


def detect(im, want_round):
    """List of (row, col, area, length, width), all in pixels."""
    bg = np.maximum(ndi.uniform_filter(im, 101), 1e-3)
    f = ndi.gaussian_filter(im / bg, 0.5)
    med = float(np.median(f))
    sig = 1.4826 * float(np.median(np.abs(f - med)))
    mask = f < med - 5.0 * max(sig, 1e-6)
    mask = ndi.binary_closing(mask, iterations=1) | mask
    mask = ndi.binary_fill_holes(mask)
    out = []
    for p in regionprops(label(mask, connectivity=2)):
        if p.area < 8:
            continue
        off = np.array(p.bbox[:2], float)
        coords = np.argwhere(p.image)
        parts = [coords]
        if p.area >= 40:
            c, L, W, ax = shape_of(coords.astype(float))
            ratio = L / W
            sol = float(p.solidity)
            elongated = ratio >= 2.6
            if sol < 0.85:
                closed = close_outline(p.image, p.area, elongated)
                if closed is not None:
                    parts = [closed]
                elif elongated and sol >= 0.70:
                    parts = [coords]        # a needle with a rough edge
                elif p.area >= 80:
                    parts = [q - 1 for q in split_mask(np.pad(p.image, 1))]
            elif want_round and 1.5 <= ratio < 2.6 and p.area >= 80:
                parts = [q - 1 for q in split_mask(np.pad(p.image, 1))]
                if len(parts) < 2:
                    s = (coords - c) @ ax
                    parts = [coords[s < 0], coords[s >= 0]]
        for q in parts:
            if len(q) < 8:
                continue
            c, L, W, ax = shape_of(q.astype(float))
            out.append((c[0] + off[0], c[1] + off[1], float(len(q)), L, W))
    return out, sig


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    size = params.get("size_nm") or [0.0, 1e9]
    asp = params.get("aspect") or [0.0, 1e9]
    smin, smax = float(size[0]), float(size[1])
    amin, amax = float(asp[0]), float(asp[1])
    want_round = amin <= 1.1 and amax >= 1.0

    pos = m.specimen.stage.position
    x0, y0 = float(pos.x) * 1e9, float(pos.y) * 1e9
    mag0 = m.optics.magnification.value
    int0 = float(m.optics.intensity)
    df0 = float(m.optics.focusing.tem.defocus)
    info = {}
    drift = (0.0, 0.0)
    drift_ok = True
    try:
        vals = list(m.optics.magnification.available_values)
        target = min(vals, key=lambda v: abs(float(v.nominal) - MAG))
        m.optics.magnification.value = target
        info["magnification"] = float(target.nominal)
        mag_ok = abs(float(target.nominal) / MAG - 1.0) < 0.03

        # Illumination: keep the known value unless the view is unevenly lit.
        m.optics.intensity = C2
        base = float(m.optics.focusing.tem.defocus)
        first, px = grab(m, 1024, 0.5)
        even, level = evenness(first)
        c2 = C2
        if even < 0.5:
            tried = [(even, C2, first)]
            for trial in (0.76, 0.82, 0.64, 0.90):
                m.optics.intensity = trial
                im2, px = grab(m, 1024, 0.5)
                e2, l2 = evenness(im2)
                if l2 > 5:
                    tried.append((e2, trial, im2))
                if e2 >= 0.6 and l2 > 5:
                    break
            even, c2, first = max(tried, key=lambda q: q[0])
            m.optics.intensity = c2
        info["intensity"] = c2

        # The measuring image, taken at once so that drift stays small.
        m.optics.focusing.tem.defocus = base - UNDERFOCUS_UM * 1e-6
        im, px = grab(m, 2048, 1.0)

        # Focus check: the start must show far less contrast than this image.
        c_start = rms_contrast(first)
        c_under = rms_contrast(bin2(im))
        ratio_f = c_start / max(c_under, 1e-9)
        focus_ok = ratio_f < FOCUS_RATIO_MAX and c_under > 0.02
        info.update(contrast_start=round(c_start, 4),
                    contrast_under=round(c_under, 4),
                    focus_ratio=round(ratio_f, 3), focus_series_run=False)
        if not focus_ok:
            centre, focus_ok, finfo = focus_series(m, base, first)
            info.update(finfo)
            info.update(focus_series_run=True, focus_rel_um=round(centre, 2))
            # A small error leaves the early image valid, and it has no drift.
            if not (focus_ok and abs(centre) <= FOCUS_KEEP_UM):
                early = im
                m.optics.focusing.tem.defocus = base + (centre - UNDERFOCUS_UM) * 1e-6
                im, px = grab(m, 2048, 1.0)
                drift, drift_ok = drift_between(early, im)
                info.update(drift_px=list(drift), drift_ok=bool(drift_ok))
        even, level = evenness(im)
    finally:
        m.optics.magnification.value = mag0
        m.optics.intensity = int0
        m.optics.focusing.tem.defocus = df0

    objs, sig = detect(im, want_round)
    t = math.radians(ANGLE_DEG)
    ct, st = math.cos(t), math.sin(t)
    cr, cc = (im.shape[0] - 1) / 2.0, (im.shape[1] - 1) / 2.0
    found, all_d, all_r = [], [], []
    for row, col, area, L, W in objs:
        ratio = L / W
        if ratio < 1.5:
            d = 1.2407 * (math.sqrt(area) * px - 5.0)
            shape_ok = want_round
        else:
            d = (1.5 * (W * px) ** 2 * (L * px)) ** (1.0 / 3.0)
            # The outline adds to the width, so the measured ratio reads low.
            shape_ok = 0.87 * amin <= ratio <= 1.1 * amax
            if ratio < 2.6 and amin >= 2.95:
                shape_ok = False
        all_d.append(d)
        all_r.append(ratio)
        if not shape_ok or not (smin <= d <= smax):
            continue
        u = (col - drift[1] - cc) * px * SCALE
        v = -(row - drift[0] - cr) * px * SCALE
        dx = u * ct + v * st + VIEW_OFFSET_NM[0]
        dy = -u * st + v * ct + VIEW_OFFSET_NM[1]
        if abs(dx) <= HALF_BOX_NM and abs(dy) <= HALF_BOX_NM:
            found.append([float(x0 + dx), float(y0 + dy)])

    n = len(objs)
    if n:
        r = np.array(all_r)
        info["diameter_percentiles_nm"] = [
            round(float(q), 1) for q in np.percentile(all_d, [5, 25, 50, 75, 95])]
        info["n_round"] = int((r < 1.5).sum())
        info["n_between"] = int(((r >= 1.5) & (r < 2.6)).sum())
        info["n_needle"] = int((r >= 2.6).sum())
    info.update(n_detected=n, n_selected=len(found), pixel_nm=round(px, 4),
                noise_sigma=round(float(sig), 5), final_evenness=round(even, 3),
                final_level=round(level, 1), seconds=round(time.time() - t0, 1))
    covers = px * im.shape[0] >= 2 * HALF_BOX_NM
    verified = bool(mag_ok and focus_ok and drift_ok and covers and even > 0.4
                    and n >= 10 and len(found) > 0)
    return {"positions_nm": found, "verified": verified, "diagnostics": info}
```