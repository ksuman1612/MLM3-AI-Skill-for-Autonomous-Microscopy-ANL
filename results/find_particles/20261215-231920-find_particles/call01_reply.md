The start's focus offset is unknown, so the skill measures focus first. It runs a through-focus series at 8300x and fits the minimum of fine-detail contrast, which is roughly symmetric about focus. It extends the series if the minimum lies near an edge, then adds two images close to the minimum.

It then goes 16 um under focus and takes one 2048 image for detection with your recipe. Open outlines are re-closed locally, and touching particles are split. Illumination evenness is checked, with other C2 values as a fallback.

The aspect limits have a small tolerance because the dark outline widens needles. Lens settings are always restored and the stage never moves.

`verified` requires a clear focus curve, even light and a plausible number of detections. It does not prove that each particle is classified correctly. Nothing has been run yet. The main risks are a focus bias from absorption contrast and Au spheres being sized as cubes (about 10 % too large).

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
    "description": "Finds focus from a through-focus contrast series, takes one underfocused overview "
                   "and selects particles by equivalent diameter and aspect ratio.",
    "parameters": {"size_nm": "[min, max]", "aspect": "[min, max]"},
}

MAG = 8300.0
C2 = 0.70
UNDERFOCUS_UM = 16.0
ANGLE_DEG = 276.5
HALF_BOX_NM = 3000.0
STEP_UM = 6.0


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


def split_mask(mask):
    """Split touching particles at the necks of the distance map."""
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
    out = [np.argwhere(lab == i) for i in range(1, len(pk) + 1)]
    return [o for o in out if len(o) >= 8]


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
            if sol < 0.85:
                # An open outline: close it locally before splitting.
                pad = np.pad(p.image, 5)
                cl = ndi.binary_fill_holes(ndi.binary_closing(pad, structure=disk(2)))
                if cl.sum() > 1.25 * p.area and solidity_of(cl) > 0.85:
                    parts = [np.argwhere(cl) - 5]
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
    try:
        vals = list(m.optics.magnification.available_values)
        target = min(vals, key=lambda v: abs(float(v.nominal) - MAG))
        m.optics.magnification.value = target
        info["magnification"] = float(target.nominal)
        mag_ok = abs(float(target.nominal) / MAG - 1.0) < 0.03

        # Illumination: keep the known value unless the view is unevenly lit.
        m.optics.intensity = C2
        base = float(m.optics.focusing.tem.defocus)
        im, px = grab(m, 1024, 0.5)
        even, level = evenness(im)
        c2 = C2
        if even < 0.5:
            tried = [(even, C2, im)]
            for trial in (0.76, 0.82, 0.64, 0.90):
                m.optics.intensity = trial
                im2, px = grab(m, 1024, 0.5)
                e2, l2 = evenness(im2)
                if l2 > 5:
                    tried.append((e2, trial, im2))
                if e2 >= 0.6 and l2 > 5:
                    break
            even, c2, im = max(tried, key=lambda q: q[0])
            m.optics.intensity = c2
            level = evenness(im)[1]
        info.update(intensity=c2, evenness=round(even, 3), level=round(level, 1))

        # Focus: centre of the well of fine contrast against defocus.
        scan = {0.0: contrast(im)}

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
        focus_ok = (centre is not None and r2 > 0.75 and rise > 1.15
                    and ds[0] + 3 < centre < ds[-1] - 3)
        if centre is None:
            centre = float(ds[int(np.argmin(vs))])
        info.update(focus_rel_um=round(centre, 2), focus_fit_r2=round(r2, 3),
                    focus_rise=round(rise, 3),
                    focus_scan=[[d, float("%.4g" % scan[d])] for d in ds])

        # The measuring image.
        m.optics.focusing.tem.defocus = base + (centre - UNDERFOCUS_UM) * 1e-6
        im, px = grab(m, 2048, 1.0)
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
        u = (col - cc) * px
        v = -(row - cr) * px
        dx = u * ct + v * st
        dy = -u * st + v * ct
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
    verified = bool(mag_ok and focus_ok and covers and even > 0.4
                    and n >= 10 and len(found) > 0)
    return {"positions_nm": found, "verified": verified, "diagnostics": info}
```