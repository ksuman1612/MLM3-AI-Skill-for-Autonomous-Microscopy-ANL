Repair the skill for the task `find_particles`. This is iteration 3.

## Attempts so far

- v001: static_fail (factory/checker.py: line 514: setattr is not allowed; factory/checker.py: line 515: setattr is not allowed; factory/checker.py: line 516: setattr is not allowed)
    change made: This is a first version and has not been run on the twin. The choices below come from the hints and earlier lessons.
- v002: train 3/3, holdout 2/3, mean final error 0.192, mean 32.3 s - holdout 2/3
    change made: **Diagnosis**



## The version just tested (v002)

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


def _segment(img, px_nm, edge_level=0.4, max_hole_nm=250.0):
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
    n_border = n_split = 0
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
            level = max(low, edge_level * float(np.percentile(vals, 85)))
            core = ndi.binary_fill_holes(np.pad((dk > level) & blob, 1))[1:-1, 1:-1]
            cl, nc = ndi.label(core, structure=np.ones((3, 3)))
            if nc > 1:
                core = cl == (1 + int(np.argmax(np.bincount(cl.ravel())[1:])))
            if core.sum() < max(4.0, 0.45 * a_low):      # broken outline: trust the low-threshold blob
                core = blob
            parts = _split(core)
            n_split += len(parts) > 1
            scale = math.sqrt(a_low / max(float(core.sum()), 1.0))
            for p in parts:
                rc, cc, a, ln, wd = _shape(p)
                d = 2 * math.sqrt(a / math.pi) * px_nm
                rows.append([c0 + cc - (W - 1) / 2.0, r0 + rc - (H - 1) / 2.0, d, ln / wd, d * scale,
                             ln * px_nm, wd * px_nm])
    rows = np.array(rows, dtype=float).reshape(-1, 7)
    info = {"sigma": sig, "smooth": sm, "low": low, "lit": float(lit_b.mean()), "n": len(rows),
            "border": n_border, "split": int(n_split), "mean": float(img.mean())}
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
        edge_level=0.4, needle_min_aspect=2.5, size_kind="area", max_tiles=12, **_ignored):
    m = microscope
    t0 = time.time()
    lo, hi = float(size_nm[0]), float(size_nm[1])
    a_lo, a_hi = float(aspect[0]), float(aspect[1])
    needles = a_lo > 2.0
    opt, stage, foc = m.optics, m.specimen.stage, m.optics.focusing.tem

    pos0 = stage.position
    x0, y0 = float(pos0.x), float(pos0.y)
    mag0, int0, def0 = opt.magnification.value, float(opt.intensity), float(foc.defocus)
    frames = [0]
    half_box = box_um * 500.0                             # nm
    print("start x=%.1f y=%.1f nm, mag %s, intensity %.4f, defocus %.3f um; size %s aspect %s"
          % (x0 * 1e9, y0 * 1e9, mag0.nominal, int0, def0 * 1e6, [lo, hi], [a_lo, a_hi]))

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

    def tile(s):
        s = goto(s)
        data, px, dt = grab(frame_px, exposure)
        t = time.time()
        rows, cmap, info = _segment(data, px, edge_level)
        tiles.append({"s": s, "rows": rows, "map": cmap, "px": px, "n": min(data.shape)})
        print("tile %d at (%.0f, %.0f) nm: px %.3f nm, mean %.0f, lit %.2f, noise %.4f (smooth %.1f), low %.3f, "
              "%d particles, %d border, %d split; camera %.1fs cpu %.1fs"
              % (len(tiles) - 1, s[0], s[1], px, info["mean"], info["lit"], info["sigma"], info["smooth"],
                 info["low"], info["n"], info["border"], info["split"], dt, time.time() - t))
        return tiles[-1]

    try:
        # --- 1. imaging conditions
        mags = [(float(v.nominal), str(v.objective_lens_mode).split(".")[-1].upper(), v)
                for v in opt.magnification.available_values]
        usable = [v for v in mags if v[1] != "LM"] or mags
        target = mag_wide if lo >= wide_from_nm else mag_close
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
        rows2, map2, info2 = _segment(data, px2, edge_level)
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

        # --- 5. refine the matrix on particles seen in several tiles
        n_pairs, rms = 0, float("nan")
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
        print("refined on %d overlap pairs, rms %.2f nm, R = %s" % (n_pairs, rms, np.round(R, 4).tolist()))

        # --- 6. merge the tiles
        merged = []                                        # lists of rows in specimen nm
        for t in tiles:
            rows = t["rows"].copy()
            if not len(rows):
                continue
            rows[:, :2] = t["s"] + (rows[:, :2] - off) @ R.T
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
            q = (allp[:, :2] - t["s"]) @ Rinv.T + off
            visible += np.abs(q).max(axis=1) < t["n"] / 2.0 - (0.6 * allp[:, LEN] / px + 4)
        inside = np.abs(allp[:, :2]).max(axis=1) <= half_box if len(allp) else np.zeros(0, bool)
        stable = seen >= 0.4 * visible
        parts = allp[inside & stable]
        n_unstable = int((inside & ~stable).sum())

        # --- 7. size and shape filter, with alternatives for the diagnostics
        lim_lo = min(a_lo, needle_min_aspect) if needles else 0.0

        def select(kind="area", scale=1.0, ar_lo=lim_lo, ar_hi=a_hi):
            s = _measured_size(parts, kind) * scale
            return (s >= lo) & (s <= hi) & (parts[:, AR] >= ar_lo) & (parts[:, AR] <= ar_hi)

        sel = select(size_kind)
        alternatives = {
            "area": int(select("area").sum()), "volume": int(select("volume").sum()),
            "low_threshold": int(select("low").sum()),
            "area_x0.9": int(select("area", 0.9).sum()), "area_x1.1": int(select("area", 1.1).sum()),
            "area_x0.8": int(select("area", 0.8).sum()), "area_x1.25": int(select("area", 1.25).sum()),
            "strict_aspect": int(select("area", 1.0, a_lo, a_hi).sum()),
            "aspect_min_2": int(select("area", 1.0, 2.0, 50.0).sum()),
            "aspect_max_1.4": int(select("area", 1.0, 0.0, 1.4).sum()),
            "aspect_max_1.8": int(select("area", 1.0, 0.0, 1.8).sum())}
        found = parts[sel]
        out = [[float(x0 * 1e9 + r[X]), float(y0 * 1e9 + r[Y])] for r in found]

        size_hist = aspect_hist = None
        if len(parts):
            edges_d = [0, 5, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100, 120, 160, 1e9]
            edges_a = [0, 1.1, 1.2, 1.3, 1.4, 1.6, 1.8, 2, 2.5, 3, 4, 6, 10, 1e9]
            size_hist = np.histogram(parts[:, D], edges_d)[0].tolist()
            aspect_hist = np.histogram(parts[:, AR], edges_a)[0].tolist()
            print("size histogram, edges %s: %s" % (edges_d[:-1], size_hist))
            print("aspect histogram, edges %s: %s" % (edges_a[:-1], aspect_hist))
        print("in box %d (dropped %d unstable), selected %d; alternatives %s"
              % (len(parts), n_unstable, len(out), alternatives))
        for r in found[:15]:
            print("  dx %.0f dy %.0f d %.1f (low %.1f) aspect %.2f L %.1f W %.1f"
                  % (r[X], r[Y], r[D], r[DLOW], r[AR], r[LEN], r[WID]))
        print("frames %d, elapsed %.1f s" % (frames[0], time.time() - t0))

        return {"positions_nm": out,
                "magnification": nominal, "pixel_size_nm": px, "field_nm": field,
                "defocus_start_m": def0, "defocus_used_m": def0 + defocus_um * 1e-6,
                "intensity_used": float(best[1]), "lit_fraction": float(best[0]),
                "image_to_stage_nm_per_px": R.tolist(),
                "orientation_deg": math.degrees(math.atan2(R[1, 0], R[0, 0])),
                "handedness": float(np.sign(np.linalg.det(R))),
                "calibration_ok": calibration_ok, "overlap_pairs": int(n_pairs), "overlap_rms_nm": rms,
                "defocus_displacement_px": [float(off[0]), float(off[1])],
                "defocus_matches": int(defocus_matches),
                "detected_in_box": int(len(parts)), "dropped_unstable": n_unstable,
                "selected": len(out), "alternative_counts": alternatives,
                "size_histogram": size_hist, "aspect_histogram": aspect_hist,
                "uncovered_fraction": uncovered, "tiles": len(tiles), "frames": frames[0],
                "elapsed_s": time.time() - t0}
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

### seed 1: PASS in 31.8 s
check (ground truth): {"true": 212, "found": 125, "matched": 121, "f1": 0.7181008902077151}
returned: {"positions_nm": [[-2863.388618477104, 1525.9815100595938], [-2834.9205403171504, 878.8281060766328], [-2754.842626175079, 1015.9871035538056], [-2919.464272759557, -719.5688872939174], [-2550.0359605712847, 2532.9613277133258], [-2829.806346364563, -156.10556608765046], [-2540.33149956584, 1675.485890188969], [-2537.2786040395895, 1220.3186087408178], [-2315.0808893602025, 2725.100603277831], [-2378.4677230321004, 1984.4071165102555], [-2302.7127031002756, 2485.8234873523534], [-2409.0901857662975, 751.2514626659736], [-2204.7846737010777, 2520.5614773162088], [-2208.7719209180696, 620.316281

### seed 2: PASS in 34.2 s
check (ground truth): {"true": 437, "found": 438, "matched": 425, "f1": 0.9714285714285714}
returned: {"positions_nm": [[-3720.8784039579787, 660.3977620637509], [-3853.967704498532, -845.5179189254966], [-3703.379568067706, 274.45210903873], [-3770.666551791904, -664.7037270035837], [-3639.954982373568, 293.4914815138702], [-3862.772412369267, -1752.0982114576009], [-3927.374067870597, -2917.951994151763], [-3560.8101863662814, 471.5307300723273], [-3575.438846545647, -20.134531558095432], [-3913.7818511952923, -2998.9668507575443], [-3573.8035579913394, 162.69680118035285], [-3511.9497660204897, 429.6404454762019], [-3548.594331627596, 42.2943713281461], [-3658.340528590799, -1019.8818946831

### seed 3: PASS in 31.0 s
check (ground truth): {"true": 237, "found": 147, "matched": 141, "f1": 0.7343749999999999}
returned: {"positions_nm": [[-4571.427971835553, -2023.3399765244885], [-4280.299682193584, 363.0595181572719], [-4459.791982322386, -2319.797330460424], [-4201.726566271749, 190.26522728765508], [-4236.818369013812, -1628.010019786178], [-4253.850908231554, -1894.748120465551], [-4297.747649085429, -2286.8983747173525], [-4353.106509253215, -3325.72411999984], [-4279.586680581275, -3171.09336570307], [-4117.887260556582, -2133.9726517615654], [-4136.1140541883315, -2471.10085429181], [-4022.0939660748745, -1578.2225461091336], [-3977.2595705102694, -1669.2208333754957], [-3867.398875355685, -1452.51573

### holdout seeds (details withheld against overfitting): 2/3 passed, mean 29.5 s

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]