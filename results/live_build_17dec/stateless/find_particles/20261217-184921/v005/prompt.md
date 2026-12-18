Repair the skill for the task `find_particles`. This is iteration 5.

## Attempts so far

- v001: static_fail (factory/checker.py: line 514: setattr is not allowed; factory/checker.py: line 515: setattr is not allowed; factory/checker.py: line 516: setattr is not allowed)
    change made: This is a first version and has not been run on the twin. The choices below come from the hints and earlier lessons.
- v002: train 3/3, holdout 2/3, mean final error 0.192, mean 32.3 s - holdout 2/3
    change made: **Diagnosis**
- v003: train 3/3, holdout 2/3, mean final error 0.1503, mean 40.7 s - holdout 2/3
    change made: **Diagnosis**
- v004: train 3/3, holdout 3/3, mean final error 0.1206, mean 39.4 s
    change made: **Diagnosis**



## The version just tested (v004)

```python
"""find_particles: defocused tiles, run-time image-to-stage calibration, outline segmentation, size/shape filter."""
import math
import time

import numpy as np
from scipy import fft as sfft
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.measure import regionprops
from skimage.segmentation import watershed

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "find_particles", "task": "find_particles", "instrument": "TEM",
         "description": "Find all particles in a size and aspect-ratio range in a 6 x 6 um box from defocused, "
                        "stage-calibrated TEM images.",
         "parameters": {"size_nm": [10, 30], "aspect": [1.0, 1.6]}}

# columns of a detection row
X, Y, D, AR, DLOW, LEN, WID = range(7)


# ----------------------------------------------------------------------------------------------- image analysis
def _shape(mask):
    """centroid (row, col), area, length, width of a binary mask (second moments, rectangle convention)."""
    r, c = np.nonzero(mask)
    n = len(r)
    r0, c0 = r.mean(), c.mean()
    crr = ((r - r0) ** 2).mean() + 1 / 12.0
    ccc = ((c - c0) ** 2).mean() + 1 / 12.0
    crc = ((r - r0) * (c - c0)).mean()
    tr, df = 0.5 * (crr + ccc), math.sqrt((0.5 * (crr - ccc)) ** 2 + crc ** 2)
    l1, l2 = tr + df, max(tr - df, 1 / 12.0)
    return r0, c0, n, math.sqrt(12 * l1), math.sqrt(12 * l2)


def _solidity(mask):
    try:
        return float(regionprops(mask.astype(np.uint8))[0].solidity)
    except Exception:
        return 1.0


def _is_rod(blob):
    """True for an elongated blob of uniform width (one needle), False if a thicker particle is attached."""
    area = float(blob.sum())
    if area < 12:
        return False
    _, _, _, ln, wd = _shape(blob)
    if ln < 2.5 * wd:
        return False
    rmax = float(ndi.distance_transform_edt(np.pad(blob, 1)).max())
    return 2 * rmax < 1.5 * area / ln + 2.0


def _split(mask):
    """Split a clearly concave blob at its necks; returns a list of masks (the blob itself if not convincing)."""
    if mask.sum() < 60:
        return [mask]
    sol = _solidity(mask)
    if sol >= 0.90:
        return [mask]
    dist = ndi.distance_transform_edt(np.pad(mask, 1))[1:-1, 1:-1]
    dmax = dist.max()
    area = float(mask.sum())
    best, best_sol = [mask], sol + 0.04
    for k in (0.45, 0.55, 0.65, 0.75):
        seeds, n = ndi.label(dist > k * dmax, structure=np.ones((3, 3)))
        if n < 2 or n > 6:
            continue
        lab = watershed(-dist, seeds, mask=mask)
        parts = [lab == i for i in range(1, n + 1)]
        areas = [float(p.sum()) for p in parts]
        if min(areas) < max(12.0, 0.12 * area):
            continue
        s = sum(_solidity(p) * a for p, a in zip(parts, areas)) / area
        if s > best_sol:
            best, best_sol = parts, s
    return best


def _segment(img, px_nm, edge_level=0.4, max_hole_nm=250.0, needles=False):
    """Detect dark-outlined particles. Returns (rows, correlation map, info); x, y are pixels from the centre."""
    img = np.asarray(img, dtype=np.float32)
    H, W = img.shape
    b = 16
    h, w = H // b, W // b
    blocks = img[:h * b, :w * b].reshape(h, b, w, b).swapaxes(1, 2).reshape(h, w, b * b)
    bmed = np.median(blocks, axis=2)
    lit_b = bmed > 0.35 * np.percentile(bmed, 90)
    k = int(np.clip(round(350.0 / (b * px_nm)), 5, 25)) | 1
    filled = np.where(lit_b, bmed, np.median(bmed[lit_b]) if lit_b.any() else 1.0)
    bg = ndi.gaussian_filter(ndi.median_filter(filled, size=k, mode="nearest"), 1.0, mode="nearest")
    bg = ndi.zoom(bg.astype(np.float32), b, order=1, mode="nearest", grid_mode=True)
    lit = np.repeat(np.repeat(ndi.binary_erosion(lit_b, border_value=1), b, 0), b, 1)
    img = img[:h * b, :w * b]
    rel = img / np.maximum(bg, 1e-6)

    dark, sig, sm = None, 1.0, 0.8
    for sm in (0.8, 1.2, 1.8):
        dark = 1.0 - ndi.gaussian_filter(rel, sm)
        sub = dark[::4, ::4][lit[::4, ::4]]
        if sub.size < 100:
            sub = dark[::4, ::4].ravel()
        med = float(np.median(sub))
        sig = float(1.4826 * np.median(np.abs(sub - med)))
        dark = dark - med
        if sig < 0.015:
            break
    low, high = max(3.0 * sig, 0.025), max(6.0 * sig, 0.05)
    dark[~lit] = 0.0

    cmap = np.clip(dark, low, 5 * low) - low
    hh, ww = cmap.shape
    cmap = cmap.reshape(hh // 2, 2, ww // 2, 2).mean(axis=(1, 3))
    cmap = ndi.gaussian_filter(cmap, 0.8)
    cmap = (cmap - cmap.mean()).astype(np.float32)

    mask = ndi.binary_closing(dark > low, structure=np.ones((3, 3)))
    mask |= dark > low
    # fill closed outlines, but not arbitrarily large areas enclosed by chains of particles
    holes, nh = ndi.label(~mask)
    if nh:
        area = np.bincount(holes.ravel(), minlength=nh + 1)
        is_hole = area < math.pi / 4 * (max_hole_nm / px_nm) ** 2
        rim = np.unique(np.concatenate([holes[0], holes[-1], holes[:, 0], holes[:, -1]]))
        is_hole[rim] = False
        is_hole[0] = False
        mask |= is_hole[holes]

    lab, n = ndi.label(mask, structure=np.ones((3, 3)))
    rows = []
    n_border = n_split = n_rod = 0
    if n:
        peak = np.asarray(ndi.maximum(dark, lab, index=np.arange(1, n + 1)))
        for i, sl in enumerate(ndi.find_objects(lab), start=1):
            if sl is None or peak[i - 1] < high:
                continue
            r0, r1, c0, c1 = sl[0].start, sl[0].stop, sl[1].start, sl[1].stop
            if r0 <= 1 or c0 <= 1 or r1 >= hh - 1 or c1 >= ww - 1:
                n_border += 1
                continue
            blob = lab[sl] == i
            a_low = float(blob.sum())
            if a_low < 6:
                continue
            dk = dark[sl]
            vals = dk[blob & (dk > low)]
            if vals.size == 0:
                continue
            rod = bool(needles and _is_rod(blob))
            n_rod += rod
            level = max(low, edge_level * float(np.percentile(vals, 85)))
            core = ndi.binary_fill_holes(np.pad((dk > level) & blob, 1))[1:-1, 1:-1]
            if not rod:                                  # a needle keeps all pieces along its length
                cl, nc = ndi.label(core, structure=np.ones((3, 3)))
                if nc > 1:
                    core = cl == (1 + int(np.argmax(np.bincount(cl.ravel())[1:])))
            if core.sum() < max(4.0, 0.45 * a_low):      # broken outline: trust the low-threshold blob
                core = blob
            parts = [core] if rod else _split(core)
            n_split += len(parts) > 1
            scale = math.sqrt(a_low / max(float(core.sum()), 1.0))
            for p in parts:
                rc, cc, a, ln, wd = _shape(p)
                d = 2 * math.sqrt(a / math.pi) * px_nm
                rows.append([c0 + cc - (W - 1) / 2.0, r0 + rc - (H - 1) / 2.0, d, ln / wd, d * scale,
                             ln * px_nm, wd * px_nm])
    rows = np.array(rows, dtype=float).reshape(-1, 7)
    info = {"sigma": sig, "smooth": sm, "low": low, "lit": float(lit_b.mean()), "n": len(rows),
            "border": n_border, "split": int(n_split), "rods": int(n_rod), "mean": float(img.mean())}
    return rows, cmap, info


def _shift(a, b, r_lo, r_hi):
    """Feature displacement (x, y) in full pixels from map a to map b, searched for r_lo <= |shift| <= r_hi."""
    n0, n1 = a.shape
    s = (2 * n0, 2 * n1)
    cc = sfft.irfft2(np.conj(sfft.rfft2(a, s)) * sfft.rfft2(b, s), s)
    fy = np.fft.fftfreq(s[0], 1.0 / s[0])
    fx = np.fft.fftfreq(s[1], 1.0 / s[1])
    ov = np.maximum(n0 - np.abs(fy), 1)[:, None] * np.maximum(n1 - np.abs(fx), 1)[None, :]
    cc = cc / np.sqrt(ov)
    rad = 2.0 * np.hypot(fy[:, None], fx[None, :])
    ok = (rad >= r_lo) & (rad <= r_hi) & (ov > 0.08 * n0 * n1)
    if not ok.any():
        return np.zeros(2), 0.0, 0.0
    v = cc[ok]
    mean, std = float(v.mean()), float(v.std()) + 1e-12
    work = np.where(ok, cc, -np.inf)
    iy, ix = np.unravel_index(int(np.argmax(work)), work.shape)
    pk = float(cc[iy, ix])

    def sub(m, c, p):
        den = m - 2 * c + p
        return float(np.clip(0.5 * (m - p) / den, -0.5, 0.5)) if den < 0 else 0.0

    dy = sub(cc[iy - 1, ix], pk, cc[(iy + 1) % s[0], ix])
    dx = sub(cc[iy, ix - 1], pk, cc[iy, (ix + 1) % s[1]])
    yy = (np.arange(-8, 9) + iy) % s[0]
    xx = (np.arange(-8, 9) + ix) % s[1]
    work[np.ix_(yy, xx)] = -np.inf
    second = float(work.max())
    ratio = (pk - mean) / max(second - mean, 1e-12) if np.isfinite(second) else 99.0
    return np.array([2 * (fx[ix] + dx), 2 * (fy[iy] + dy)]), (pk - mean) / std, ratio


def _mutual(p, q, tol):
    """Index pairs of mutually nearest points closer than tol."""
    if len(p) == 0 or len(q) == 0:
        return np.zeros(0, int), np.zeros(0, int)
    d, j = cKDTree(q).query(p)
    _, i = cKDTree(p).query(q)
    k = np.arange(len(p))
    ok = (d < tol) & (i[j] == k)
    return k[ok], j[ok]


def _point_offset(p, q, dp, dq, reach=600.0, cell=8.0):
    """Offset c (nm) with q = p + c at the origin, for two particle lists (nm). Returns (c or None, matches, ratio)."""
    if len(p) < 15 or len(q) < 15:
        return None, 0, 0.0
    diffs = []
    for i, js in enumerate(cKDTree(q).query_ball_point(p, reach)):
        if js:
            js = np.asarray(js, int)
            r = dq[js] / max(dp[i], 1e-6)
            js = js[(r > 0.7) & (r < 1.43)]
            if len(js):
                diffs.append(q[js] - p[i])
    if not diffs:
        return None, 0, 0.0
    diffs = np.vstack(diffs)
    nb = int(math.ceil(reach / cell))
    edges = (np.arange(2 * nb + 2) - nb - 0.5) * cell
    hist = np.histogram2d(diffs[:, 0], diffs[:, 1], bins=[edges, edges])[0]
    hist = ndi.uniform_filter(hist, 3, mode="constant") * 9.0
    ix, iy = np.unravel_index(int(np.argmax(hist)), hist.shape)
    peak = float(hist[ix, iy])
    rest = hist.copy()
    rest[max(ix - 4, 0):ix + 5, max(iy - 4, 0):iy + 5] = 0.0
    ratio = peak / max(float(rest.max()), 1.0)
    c = np.array([(ix - nb) * cell, (iy - nb) * cell], dtype=float)
    i, j = _mutual(p + c, q, 22.0)
    if len(i) < 15:
        return None, len(i), ratio
    disp = q[j] - p[i]
    A = np.column_stack([np.ones(len(i)), p[i] / 1000.0])
    keep = np.ones(len(i), bool)
    coef = None
    for _ in range(4):
        coef, *_r = np.linalg.lstsq(A[keep], disp[keep], rcond=None)
        res = np.hypot(*(disp - A @ coef).T)
        new = res < max(1.5, 2.5 * np.median(res))
        if new.sum() < 12:
            break
        keep = new
    return coef[0], int(keep.sum()), ratio


def _focus_estimate(img, px_nm, wavelength_nm=1.9687e-3):
    """Diagnostic only: |defocus| (um) from the first zero of the transfer function in the power spectrum."""
    img = np.asarray(img, dtype=np.float32)
    n = 512
    win = np.hanning(n)[:, None] * np.hanning(n)[None, :]
    power, count = 0.0, 0
    for r in range(0, img.shape[0] - n + 1, n):
        for c in range(0, img.shape[1] - n + 1, n):
            t = img[r:r + n, c:c + n]
            t = t / max(float(t.mean()), 1e-6) - 1.0
            power = power + np.abs(sfft.rfft2(t * win)) ** 2
            count += 1
    if not count:
        return float("nan")
    k = np.hypot(np.fft.fftfreq(n)[:, None], np.fft.rfftfreq(n)[None, :])
    idx = np.round(k * n).astype(int)
    prof = np.bincount(idx.ravel(), power.ravel()) / np.maximum(np.bincount(idx.ravel()), 1)
    f = np.arange(len(prof)) / float(n) / px_nm
    lp = ndi.gaussian_filter1d(np.log(prof + 1e-12), 2.0)
    use = (f > 0.10) & (f < min(0.225, 0.47 / px_nm))
    if use.sum() < 12:
        return float("nan")
    ff, yy = f[use], lp[use]
    yy = yy - np.polyval(np.polyfit(ff, yy, 1), ff)
    f0 = float(ff[int(np.argmin(yy))])
    return 1.0 / (wavelength_nm * f0 ** 2) / 1000.0


# ----------------------------------------------------------------------------------------------- geometry
def _fit_matrix(dq, ds):
    """R (nm/px) with specimen = stage + R q; features move by dq when the stage moves by ds."""
    sol, *_ = np.linalg.lstsq(np.asarray(dq, float), -np.asarray(ds, float), rcond=None)
    return sol.T


def _orthogonal(R, px):
    u, _, vt = np.linalg.svd(R)
    return px * (u @ vt)


def _uncovered(points, centres, Rinv, half_px):
    un = np.ones(len(points), bool)
    for s in centres:
        q = (points - s) @ Rinv.T
        un &= ~(np.abs(q).max(axis=1) < half_px)
    return un


def _measured_size(rows, kind="area"):
    if kind == "volume":                                  # sphere of equal volume, for a rod: (1.5 d^2 L)^(1/3)
        rod = (1.5 * rows[:, WID] ** 2 * rows[:, LEN]) ** (1 / 3.0)
        return np.where(rows[:, AR] > 2.0, rod, rows[:, D])
    return rows[:, DLOW] if kind == "low" else rows[:, D]


# ----------------------------------------------------------------------------------------------- procedure
def run(microscope, size_nm=(10, 30), aspect=(1.0, 1.6), box_um=6.0, defocus_um=-16.0, defocus2_um=-8.0,
        intensity=0.70, frame_px=2048, exposure=1.0, mag_wide=8300, mag_close=14000, wide_from_nm=30.0,
        edge_level=0.4, needle_min_aspect=2.5, size_kind="auto", needle_hi_slack=1.0, max_tiles=12,
        centre_check=True, **_ignored):
    m = microscope
    t0 = time.time()
    lo, hi = float(size_nm[0]), float(size_nm[1])
    a_lo, a_hi = float(aspect[0]), float(aspect[1])
    needles = a_lo > 2.0
    kind_used = ("volume" if needles else "area") if size_kind == "auto" else size_kind
    hi_slack = float(needle_hi_slack) if needles else 1.0
    opt, stage, foc = m.optics, m.specimen.stage, m.optics.focusing.tem

    pos0 = stage.position
    x0, y0 = float(pos0.x), float(pos0.y)
    mag0, int0, def0 = opt.magnification.value, float(opt.intensity), float(foc.defocus)
    nominal0 = float(mag0.nominal)
    frames = [0]
    half_box = box_um * 500.0                             # nm
    print("start x=%.1f y=%.1f nm, mag %s, intensity %.4f, defocus %.3f um; size %s aspect %s, size measure %s"
          % (x0 * 1e9, y0 * 1e9, mag0.nominal, int0, def0 * 1e6, [lo, hi], [a_lo, a_hi], kind_used))
    ish, tilt = [0.0, 0.0], [0.0, 0.0]
    try:
        p = opt.deflectors.image_shift
        ish = [float(p.x) * 1e9, float(p.y) * 1e9]
        p = opt.deflectors.beam_tilt
        tilt = [float(p.x) * 1e3, float(p.y) * 1e3]
    except Exception as e:
        print("reading the deflectors failed: %s" % e)
    print("image shift (%.2f, %.2f) nm, beam tilt (%.3f, %.3f) mrad" % (ish[0], ish[1], tilt[0], tilt[1]))

    def grab(size, exp):
        t = time.time()
        im = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exp)
        frames[0] += 1
        data = np.asarray(im.data)
        return data, float(im.metadata.binary_result.pixel_size.x) * 1e9, time.time() - t

    def goto(s):
        stage.absolute_move(StagePosition(x=x0 + float(s[0]) * 1e-9, y=y0 + float(s[1]) * 1e-9))
        p = stage.position
        return np.array([(float(p.x) - x0) * 1e9, (float(p.y) - y0) * 1e9])

    tiles = []
    focus_est = [float("nan")]

    def tile(s):
        s = goto(s)
        data, px, dt = grab(frame_px, exposure)
        t = time.time()
        rows, cmap, info = _segment(data, px, edge_level, needles=needles)
        if not tiles:
            try:
                focus_est[0] = _focus_estimate(data, px)
            except Exception as e:
                print("focus estimate failed: %s" % e)
        tiles.append({"s": s, "rows": rows, "map": cmap, "px": px, "n": min(data.shape)})
        print("tile %d at (%.0f, %.0f) nm: px %.3f nm, mean %.0f, lit %.2f, noise %.4f (smooth %.1f), low %.3f, "
              "%d particles, %d border, %d split, %d rods; camera %.1fs cpu %.1fs"
              % (len(tiles) - 1, s[0], s[1], px, info["mean"], info["lit"], info["sigma"], info["smooth"],
                 info["low"], info["n"], info["border"], info["split"], info["rods"], dt, time.time() - t))
        return tiles[-1]

    try:
        # --- 1. imaging conditions
        mags = [(float(v.nominal), str(v.objective_lens_mode).split(".")[-1].upper(), v)
                for v in opt.magnification.available_values]
        usable = [v for v in mags if v[1] != "LM"] or mags
        # needles are only a few pixels wide, and their width decides the size: always take the closer pictures
        target = mag_wide if (lo >= wide_from_nm and not needles) else mag_close
        nominal, _, chosen = min(usable, key=lambda v: abs(math.log(max(v[0], 1.0) / target)))
        opt.magnification.value = chosen
        opt.intensity = float(intensity)
        foc.defocus = def0 + defocus_um * 1e-6

        best = None
        for val in (intensity, intensity + 0.06, intensity - 0.06):
            opt.intensity = float(val)
            data, px, dt = grab(512, 0.2)
            d = np.asarray(data, float)
            g = ndi.uniform_filter(d, 16)[8::16, 8::16]
            lit = float((g > 0.35 * np.percentile(g, 90)).mean())
            field = px * data.shape[1]
            print("probe: mag %.0f, intensity %.3f, field %.0f nm, lit %.3f, mean %.0f, %.1fs"
                  % (nominal, val, field, lit, d.mean(), dt))
            if best is None or lit > best[0] + 0.01:
                best = (lit, val, field)
            if lit > 0.97:
                break
        opt.intensity = float(best[1])
        field = best[2]

        # --- 2. three tiles in an L: data and orientation calibration at once
        a = max(0.0, (2 * half_box + 160.0 - field) / 2)
        if a < 150.0:
            base, step = np.array([0.0, 0.0]), min(600.0, 0.2 * field)
        else:
            base, step = np.array([-a, -a]), min(2 * a, 0.5 * field)
        step = max(step, 0.08 * field)
        tile(base)
        dq, ds, quality = [], [], []

        def calibrate(move):
            t = tile(base + move)
            s = t["s"] - tiles[0]["s"]
            r = float(np.hypot(*s)) / t["px"]
            q, z, ratio = _shift(tiles[0]["map"], t["map"], 0.96 * r - 4, 1.04 * r + 4)
            good = z > 7.0 and ratio > 1.15
            print("  shift for stage (%.0f, %.0f) nm: (%.2f, %.2f) px, z %.1f, peak/2nd %.2f %s"
                  % (s[0], s[1], q[0], q[1], z, ratio, "ok" if good else "WEAK"))
            return q, s, z, good

        for axis in (np.array([1.0, 0.0]), np.array([0.0, 1.0])):
            q, s, z, good = calibrate(step * axis)
            if not good:                                  # more overlap: shorter move
                q2, s2, z2, good2 = calibrate(0.4 * step * axis)
                if good2 or z2 > z:
                    q, s, z, good = q2, s2, z2, good2
            dq.append(q)
            ds.append(s)
            quality.append(bool(good))
        px = tiles[0]["px"]
        R_raw = _fit_matrix(dq, ds)
        sv = np.linalg.svd(R_raw, compute_uv=False) / px
        calibration_ok = bool(all(quality) and abs(sv[0] - 1) < 0.04 and abs(sv[1] - 1) < 0.04)
        R = _orthogonal(R_raw, px)
        print("calibration: singular values / pixel size %.4f %.4f, det %+.0f, angle %.2f deg, ok=%s"
              % (sv[0], sv[1], np.sign(np.linalg.det(R)), math.degrees(math.atan2(R[1, 0], R[0, 0])),
                 calibration_ok))

        # --- 3. cover the rest of the box, using the measured orientation
        ax = np.linspace(-half_box, half_box, 41)
        pts = np.array([(u, v) for u in ax for v in ax])
        half_px = tiles[0]["n"] / 2.0 - 50.0 / px
        reach = max(a, 800.0)
        cand_ax = np.unique(np.round(np.concatenate([np.linspace(-reach, reach, 11), [0.0, -a, a],
                                                     [-1.15 * reach, 1.15 * reach]]), 1))
        cands = np.array([(u, v) for u in cand_ax for v in cand_ax])
        Rinv = np.linalg.inv(R)
        while len(tiles) < max_tiles:
            un = _uncovered(pts, [t["s"] for t in tiles], Rinv, half_px)
            if un.mean() <= 0.015:
                break
            rest = pts[un]
            gain = np.array([(np.abs((rest - c) @ Rinv.T).max(axis=1) < half_px).sum() for c in cands], float)
            gain -= 1e-5 * np.hypot(*(cands - rest.mean(axis=0)).T)
            if gain.max() < 1:
                break
            print("uncovered %.1f %% of the box" % (100 * un.mean()))
            tile(cands[int(np.argmax(gain))])
        uncovered = float(_uncovered(pts, [t["s"] for t in tiles], Rinv, half_px).mean())

        # --- 4. image displacement caused by the defocus (residual beam tilt), extrapolated to focus
        off = np.zeros(2)
        defocus_matches = 0
        ref = tiles[-1]
        foc.defocus = def0 + defocus2_um * 1e-6
        data, px2, dt = grab(frame_px, exposure)
        rows2, map2, info2 = _segment(data, px2, edge_level, needles=needles)
        q, z, ratio = _shift(map2, ref["map"], 0.0, 250.0 / px)       # from defocus 2 to the working defocus
        i, j = _mutual(rows2[:, :2] + q, ref["rows"][:, :2], 4.0)
        defocus_matches = len(i)
        print("defocus pair: %d particles at %.0f um, shift (%.2f, %.2f) px, z %.1f, %d matches"
              % (len(rows2), defocus2_um, q[0], q[1], z, defocus_matches))
        if defocus_matches >= 15 and z > 7.0:
            p2, p1 = rows2[i], ref["rows"][j]
            disp = p1[:, :2] - p2[:, :2]
            A = np.column_stack([np.ones(len(p1)), p1[:, :2] / 1000.0])
            keep = np.ones(len(p1), bool)
            coef = None
            for _ in range(3):
                coef, *_r = np.linalg.lstsq(A[keep], disp[keep], rcond=None)
                res = np.hypot(*(disp - A @ coef).T)
                keep = res < max(0.5, 2.5 * np.median(res))
                if keep.sum() < 10:
                    keep[:] = True
                    break
            off = coef[0] * defocus_um / (defocus_um - defocus2_um)
            if np.hypot(*off) * px > 400.0:
                off = np.zeros(2)
            print("defocus displacement to focus: (%.2f, %.2f) px = %.1f nm; size ratio (%.0f/%.0f um) median %.3f"
                  % (off[0], off[1], np.hypot(*off) * px, defocus_um, defocus2_um,
                     float(np.median(p1[:, D] / p2[:, D]))))
        foc.defocus = def0 + defocus_um * 1e-6

        # --- 4b. the same place and defocus at the start magnification: does the image centre move with it?
        start_rows, start_px = None, None
        if centre_check and abs(nominal0 / nominal - 1.0) > 0.02:
            try:
                opt.magnification.value = mag0
                data, start_px, dt = grab(frame_px, exposure)
                start_rows, _map3, info3 = _segment(data, start_px, edge_level, needles=needles)
                print("start magnification %.0f: px %.3f nm, lit %.2f, %d particles, camera %.1fs"
                      % (nominal0, start_px, info3["lit"], len(start_rows), dt))
            except Exception as e:
                start_rows = None
                print("frame at the start magnification failed: %s" % e)

        # --- 5. refine the matrix on particles seen in several tiles
        n_pairs, rms, pair_bias = 0, float("nan"), float("nan")
        for tol_px in (8.0, 4.0, 3.0):
            Q, S, E = [], [], []
            for i1 in range(len(tiles)):
                for i2 in range(i1 + 1, len(tiles)):
                    t1, t2 = tiles[i1], tiles[i2]
                    if np.hypot(*(t1["s"] - t2["s"])) < 100 or not len(t1["rows"]) or not len(t2["rows"]):
                        continue
                    P1 = t1["s"] + t1["rows"][:, :2] @ R.T
                    P2 = t2["s"] + t2["rows"][:, :2] @ R.T
                    i, j = _mutual(P1, P2, tol_px * px)
                    if len(i) < 5:
                        continue
                    Q.append(t2["rows"][j, :2] - t1["rows"][i, :2])
                    S.append(np.repeat((t2["s"] - t1["s"])[None, :], len(i), axis=0))
                    E.append(P1[i] - P2[j])
            if not Q:
                break
            pair_bias = float(max(np.hypot(*np.median(e, axis=0)) for e in E))
            Q, S, E = np.vstack(Q), np.vstack(S), np.vstack(E)
            n_pairs, rms = len(Q), float(np.sqrt((E ** 2).sum(axis=1).mean()))
            if n_pairs < 30:
                break
            cand = _fit_matrix(Q, S)
            s_c = np.linalg.svd(cand, compute_uv=False) / px
            if abs(s_c[0] - 1) < 0.012 and abs(s_c[1] - 1) < 0.012:
                R = cand
            else:
                print("  refinement rejected, singular values %.4f %.4f" % (s_c[0], s_c[1]))
                break
        Rinv = np.linalg.inv(R)
        print("refined on %d overlap pairs, rms %.2f nm, largest tile-to-tile bias %.2f nm, R = %s"
              % (n_pairs, rms, pair_bias, np.round(R, 4).tolist()))

        # --- 5b. centre offset between the working and the start magnification (specimen nm)
        mag_off, mag_matches, mag_ratio = np.zeros(2), 0, 0.0
        if start_rows is not None and len(start_rows) and len(ref["rows"]):
            P_ref = ref["rows"][:, :2] @ R.T
            P_start = (start_rows[:, :2] * (start_px / px)) @ R.T
            big_r, big_s = ref["rows"][:, D] > 12.0, start_rows[:, D] > 12.0
            c, mag_matches, mag_ratio = _point_offset(P_ref[big_r], P_start[big_s],
                                                      ref["rows"][big_r, D], start_rows[big_s, D])
            if c is not None and mag_matches >= 25 and mag_ratio > 1.8 and np.hypot(*c) < 500.0:
                mag_off = np.asarray(c, float)
            print("centre offset start - working magnification: %s nm, %d matches, peak/2nd %.1f, applied (%.1f, %.1f)"
                  % (None if c is None else np.round(c, 2).tolist(), mag_matches, mag_ratio,
                     mag_off[0], mag_off[1]))

        # --- 6. merge the tiles
        merged = []                                        # lists of rows in specimen nm
        for t in tiles:
            rows = t["rows"].copy()
            if not len(rows):
                continue
            rows[:, :2] = t["s"] + (rows[:, :2] - off) @ R.T + mag_off
            if not merged:
                merged = [[r] for r in rows]
                continue
            cen = np.array([np.mean([g[:2] for g in grp], axis=0) for grp in merged])
            siz = np.array([np.median([g[D] for g in grp]) for grp in merged])
            i, j = _mutual(rows[:, :2], cen, 60.0)
            used = set()
            for p, g in zip(i, j):
                dist = np.hypot(*(rows[p, :2] - cen[g]))
                if dist < max(7.0, 0.3 * min(rows[p, D], siz[g])):
                    merged[g].append(rows[p])
                    used.add(int(p))
            merged.extend([rows[p]] for p in range(len(rows)) if p not in used)

        allp = np.array([np.median(np.array(g), axis=0) for g in merged], dtype=float).reshape(-1, 7)
        seen = np.array([len(g) for g in merged], dtype=float)
        visible = np.zeros(len(allp))
        for t in tiles:
            q = (allp[:, :2] - t["s"] - mag_off) @ Rinv.T + off
            visible += np.abs(q).max(axis=1) < t["n"] / 2.0 - (0.6 * allp[:, LEN] / px + 4)
        inside = np.abs(allp[:, :2]).max(axis=1) <= half_box if len(allp) else np.zeros(0, bool)
        stable = seen >= 0.4 * visible
        parts = allp[inside & stable]
        n_unstable = int((inside & ~stable).sum())

        # --- 7. size and shape filter, with alternatives for the diagnostics
        lim_lo = min(a_lo, needle_min_aspect) if needles else 0.0

        def select(kind="area", f_lo=1.0, f_hi=1.0, ar_lo=lim_lo, ar_hi=a_hi):
            s = _measured_size(parts, kind)
            return (s >= lo * f_lo) & (s <= hi * f_hi) & (parts[:, AR] >= ar_lo) & (parts[:, AR] <= ar_hi)

        sel = select(kind_used, 1.0, hi_slack)
        alternatives = {
            "area": int(select("area").sum()),
            "vol": int(select("volume").sum()),
            "lo.85": int(select(kind_used, 0.85, 1.0).sum()),
            "lo1.15": int(select(kind_used, 1.15, 1.0).sum()),
            "hi.9": int(select(kind_used, 1.0, 0.9).sum()),
            "hi1.1": int(select(kind_used, 1.0, 1.1).sum()),
            "strict_ar": int(select(kind_used, 1.0, hi_slack, a_lo, a_hi).sum())}
        found = parts[sel]
        out = [[round(float(x0 * 1e9 + r[X]), 1), round(float(y0 * 1e9 + r[Y]), 1)] for r in found]

        # 10/50/90 % quantiles of the whole class (needles or round), before the size filter
        in_class = parts[(parts[:, AR] >= lim_lo) & (parts[:, AR] <= a_hi)]
        quant = {}
        if len(in_class):
            for name, v in (("dA", in_class[:, D]), ("dV", _measured_size(in_class, "volume")),
                            ("L", in_class[:, LEN]), ("W", in_class[:, WID]), ("AR", in_class[:, AR])):
                quant[name] = [round(float(u), 1) for u in np.percentile(v, [10, 50, 90])]

        size_hist = aspect_hist = None
        if len(parts):
            edges_d = [0, 5, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100, 120, 160, 1e9]
            edges_a = [0, 1.1, 1.2, 1.3, 1.4, 1.6, 1.8, 2, 2.5, 3, 4, 6, 10, 1e9]
            size_hist = np.histogram(parts[:, D], edges_d)[0].tolist()
            aspect_hist = np.histogram(parts[:, AR], edges_a)[0].tolist()
            print("size histogram, edges %s: %s" % (edges_d[:-1], size_hist))
            print("aspect histogram, edges %s: %s" % (edges_a[:-1], aspect_hist))
        print("in box %d (dropped %d unstable), class %d, selected %d; alternatives %s; quantiles %s"
              % (len(parts), n_unstable, len(in_class), len(out), alternatives, quant))
        for r in found[:15]:
            print("  dx %.0f dy %.0f d %.1f (low %.1f) aspect %.2f L %.1f W %.1f"
                  % (r[X], r[Y], r[D], r[DLOW], r[AR], r[LEN], r[WID]))
        print("frames %d, elapsed %.1f s" % (frames[0], time.time() - t0))

        # position diagnostics first (specimen nm), so that they survive a truncated report
        off_nm = R @ off
        summary = ("defoc_off %.1f,%.1f nm (n%d) | mag_off %.1f,%.1f nm (n%d r%.1f) | rms %.1f bias %.1f nm | "
                   "ish %.1f,%.1f nm tilt %.2f,%.2f mrad | focus_est %.1f um | "
                   "size %g-%g ar %g-%g px %.2f tiles %d cal %s box %d unst %d class %d sel %d | %s | %s"
                   % (off_nm[0], off_nm[1], defocus_matches, mag_off[0], mag_off[1], mag_matches, mag_ratio,
                      rms, pair_bias, ish[0], ish[1], tilt[0], tilt[1], focus_est[0],
                      lo, hi, a_lo, a_hi, px, len(tiles), "ok" if calibration_ok else "BAD", len(parts),
                      n_unstable, len(in_class), len(out),
                      " ".join("%s=%d" % kv for kv in alternatives.items()),
                      " ".join("%s=%s" % (k, "/".join("%g" % u for u in v)) for k, v in quant.items())))
        print(summary)

        return {"summary": summary,
                "size_histogram": size_hist, "aspect_histogram": aspect_hist,
                "size_measure": kind_used,
                "magnification": nominal, "pixel_size_nm": px, "field_nm": field,
                "defocus_start_m": def0, "defocus_used_m": def0 + defocus_um * 1e-6,
                "intensity_used": float(best[1]), "lit_fraction": float(best[0]),
                "image_to_stage_nm_per_px": R.tolist(),
                "orientation_deg": math.degrees(math.atan2(R[1, 0], R[0, 0])),
                "handedness": float(np.sign(np.linalg.det(R))),
                "calibration_ok": calibration_ok, "overlap_pairs": int(n_pairs), "overlap_rms_nm": rms,
                "tile_bias_nm": pair_bias,
                "defocus_displacement_px": [float(off[0]), float(off[1])],
                "defocus_matches": int(defocus_matches),
                "centre_offset_nm": [float(mag_off[0]), float(mag_off[1])],
                "centre_matches": int(mag_matches),
                "focus_estimate_um": float(focus_est[0]),
                "detected_in_box": int(len(parts)), "dropped_unstable": n_unstable,
                "selected": len(out), "alternative_counts": alternatives,
                "uncovered_fraction": uncovered, "tiles": len(tiles), "frames": frames[0],
                "elapsed_s": time.time() - t0,
                "positions_nm": out}
    finally:
        # restore each setting on its own, so that one failure does not block the others
        try:
            foc.defocus = def0
        except Exception as e:
            print("restoring defocus failed: %s" % e)
        try:
            opt.intensity = int0
        except Exception as e:
            print("restoring intensity failed: %s" % e)
        try:
            opt.magnification.value = mag0
        except Exception as e:
            print("restoring magnification failed: %s" % e)
        try:
            stage.absolute_move(StagePosition(x=x0, y=y0))
        except Exception as e:
            print("restoring stage failed: %s" % e)

```

## What happened

### seed 1: PASS in 42.6 s
check (ground truth): {"true": 212, "found": 209, "matched": 177, "f1": 0.840855106888361}
returned: {"summary": "defoc_off 5.1,0.9 nm (n624) | mag_off -7.5,-6.8 nm (n212 r24.1) | rms 1.9 bias 0.9 nm | ish 0.0,0.0 nm tilt 0.00,0.00 mrad | focus_est 17.8 um | size 10-30 ar 3-50 px 2.14 tiles 6 cal ok box 1129 unst 5 class 298 sel 209 | area=142 vol=209 lo.85=210 lo1.15=204 hi.9=181 hi1.1=232 strict_ar=195 | dA=19.7/30.7/48.1 dV=16/24.5/38.3 L=37/61.3/93.8 W=8.3/12.8/20.8 AR=3.1/4.9/5.9", "size_histogram": [0, 78, 114, 73, 50, 80, 92, 127, 267, 154, 57, 30, 3, 1, 2, 1], "aspect_histogram": [596, 125, 57, 21, 7, 8, 4, 13, 23, 56, 201, 18, 0], "size_measure": "volume", "magnification": 14000.0, "

### seed 2: PASS in 38.0 s
check (ground truth): {"true": 437, "found": 440, "matched": 425, "f1": 0.9692132269099202}
returned: {"summary": "defoc_off -1.9,-4.8 nm (n630) | mag_off -7.4,-6.7 nm (n217 r28.9) | rms 2.0 bias 0.9 nm | ish 0.0,0.0 nm tilt 0.00,0.00 mrad | focus_est 19.0 um | size 20-60 ar 1-1.6 px 2.14 tiles 6 cal ok box 1283 unst 61 class 912 sel 440 | area=440 vol=440 lo.85=476 lo1.15=420 hi.9=419 hi1.1=452 strict_ar=440 | dA=8/21.1/46.6 dV=8/21.1/46.6 L=7.9/19.7/41.9 W=6.5/17.7/41.4 AR=1/1/1.2", "size_histogram": [0, 81, 126, 95, 104, 113, 98, 130, 278, 169, 56, 27, 5, 1, 0, 0], "aspect_histogram": [633, 146, 71, 33, 29, 18, 21, 27, 22, 55, 207, 21, 0], "size_measure": "area", "magnification": 14000.0, "

### seed 3: PASS in 37.7 s
check (ground truth): {"true": 237, "found": 234, "matched": 195, "f1": 0.8280254777070064}
returned: {"summary": "defoc_off -3.3,-0.7 nm (n630) | mag_off -7.5,-6.7 nm (n227 r29.9) | rms 1.9 bias 1.0 nm | ish 0.0,0.0 nm tilt 0.00,0.00 mrad | focus_est 15.4 um | size 10-30 ar 3-50 px 2.14 tiles 6 cal ok box 1246 unst 40 class 331 sel 234 | area=154 vol=234 lo.85=235 lo1.15=228 hi.9=200 hi1.1=262 strict_ar=214 | dA=19.4/30.8/47.9 dV=15.9/24.7/38.6 L=37/61.3/98 W=8.3/12.9/20.4 AR=3.1/5/5.9", "size_histogram": [0, 98, 112, 74, 88, 89, 91, 149, 288, 169, 50, 33, 4, 1, 0, 0], "aspect_histogram": [662, 130, 54, 22, 7, 10, 8, 22, 25, 61, 220, 25, 0], "size_measure": "volume", "magnification": 14000.0,

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 36.7 s

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


## Optimise the score

v004 passed every seed with score 0.8876. The best version that passes every seed is v004: score 0.8876 (mean 38.0 s over train
and holdout seeds). Score = success rate / (1 + mean run seconds / 300); run time is almost exactly camera frames x
~1-2.5 s. Write a version with a higher score: the same reliability with less run time (fewer frames, fewer
iterations). Do not trade reliability for speed: one failed seed in three costs about 0.3, a saved frame about 0.005.
The factory stops when a version no longer raises the best score by at least 0.005.

Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]