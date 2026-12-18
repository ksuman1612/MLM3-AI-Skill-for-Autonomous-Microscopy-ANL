**Diagnosis / plan** (first version, so no run evidence yet; built on the v004 procedure that passed before)

- **Measure:** 80 kx, 512 px, 0.5 s frames. Gold is dark at about 1 % contrast. The detector takes a grey closing as background, so film holes stay as steps, then applies a hysteresis threshold to the relative residual. Each blob counts as one particle, because splitting overcounted before.
- **Calibrate:** take stage steps along +x and +y from a reference frame, correlate the particle maps, and solve the 2x2 pixel-to-stage matrix, including any mirror. It is accepted only if scale and anisotropy agree with the metadata pixel size. Otherwise I add -x and -y steps, then search rotation and mirror at fixed pixel size.
- **Tile:** use the smallest grid whose cells, mapped into the frame, lie inside the lit area minus a margin. Each particle belongs to one cell, and close cross-tile pairs are merged.
- **Frame saving:** the reference sits at a likely cell centre and is reused as a tile if it covers that cell.
- **Safeguards:**
  - The reference moves elsewhere if it lands on a hole.
  - Exposure drops if the frame saturates.
  - Any uncovered area is corrected by its measured fraction.
  - Magnification and stage are restored at the end.
- **Stop:** when every cell has been imaged once. There is no iterative loop that could diverge.
- **Diagnostics:** counts at looser and stricter thresholds are returned, so any bias can be fixed in one iteration.

I haven't run this file. Earlier runs of the same procedure took about 31 s for 15-16 frames, and this one should need about the same or slightly fewer.

```python
"""Count gold particles in a specimen region: calibrated tiling at ~80 kx, closing-based detector, cell ownership."""
import math
import time

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "raster_count", "task": "raster_count", "instrument": "TEM",
         "description": "Tile a specimen region at about 80 kx with a measured image-to-stage mapping and count the "
                        "gold particles, each one once.",
         "parameters": {"region_nm": None, "mag": 80000, "exposure": 0.5, "max_grid": 9}}

EIGHT = np.ones((3, 3), int)


# ---------------------------------------------------------------- microscope helpers
def _grab(m, exposure):
    img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exposure)
    data = np.asarray(img.data).astype(np.float32)
    return data, float(img.metadata.binary_result.pixel_size.x)


def _goto(m, xy):
    m.specimen.stage.absolute_move(StagePosition(x=float(xy[0]), y=float(xy[1])))
    p = m.specimen.stage.position
    return np.array([float(p.x), float(p.y)])


# ---------------------------------------------------------------- image analysis
def _lit_distance(img):
    """Distance (px) of every pixel to the edge of the lit area or of the frame."""
    s = ndi.gaussian_filter(img, 4)
    top = float(np.percentile(s, 95))
    bright = s[s > 0.2 * top]
    level = float(np.median(bright)) if bright.size else top
    lit = ndi.binary_fill_holes(s > 0.5 * level)
    lab, n = ndi.label(lit)
    if n > 1:
        sizes = np.bincount(lab.ravel())
        sizes[0] = 0
        lit = lab == int(np.argmax(sizes))
    return ndi.distance_transform_edt(np.pad(lit, 1))[1:-1, 1:-1], float(lit.mean())


def _residual(img, d, lit):
    """Relative darkness against a grey closing; returns the median-free map and its noise sigma."""
    k = int(round(3 * d)) + 1
    k += 1 - k % 2
    s = ndi.gaussian_filter(img, 1.0)
    bg = ndi.grey_closing(s, size=(k, k))
    bg = np.maximum(bg, 1e-3 * max(float(bg.max()), 1e-6))
    r = ndi.gaussian_filter((bg - s) / bg, max(0.8, d / 8.0))
    v = r[lit] if lit.any() else r.ravel()
    med = float(np.median(v))
    sig = 1.4826 * float(np.median(np.abs(v - med)))
    return r - med, max(sig, 1e-9)


def _clear_blobs(r, sig, lit, zmin=6.0, amin=12):
    """Equivalent diameters and peaks of the unmistakable particles."""
    lab, n = ndi.label((r > zmin * sig) & lit, structure=EIGHT)
    if n == 0:
        return np.zeros(0), np.zeros(0)
    idx = np.arange(1, n + 1)
    area = np.bincount(lab.ravel(), minlength=n + 1)[1:]
    peak = np.asarray(ndi.maximum(r, lab, idx))
    ok = area >= amin
    return np.sqrt(4 * area[ok] / np.pi), peak[ok]


def _detect(r, sig, lit, P, d):
    """Hysteresis blobs. Rows: col, row, peak, area. The peak cut here is loose; the caller applies the final one."""
    lo = max(3.5 * sig, 0.15 * P)
    hi = max(5.0 * sig, 0.20 * P)
    lab, n = ndi.label((r > lo) & lit, structure=EIGHT)
    if n == 0:
        return np.zeros((0, 4))
    idx = np.arange(1, n + 1)
    area = np.bincount(lab.ravel(), minlength=n + 1)[1:]
    peak = np.asarray(ndi.maximum(r, lab, idx))
    boxes = ndi.find_objects(lab)
    out = []
    for i in np.nonzero((peak >= hi) & (area >= 3))[0]:
        sl = boxes[i]
        yy, xx = np.nonzero(lab[sl] == i + 1)
        w = r[sl][yy, xx]
        cy, cx = float(np.average(yy, weights=w)), float(np.average(xx, weights=w))
        if len(yy) > 10:
            ev = np.linalg.eigvalsh(np.cov(np.vstack([xx, yy])) + np.eye(2) / 12.0)
            major, minor = 4 * math.sqrt(ev[1]), 4 * math.sqrt(max(ev[0], 1e-6))
            if major > 4 * d and major > 3.5 * minor:      # a hole-edge fringe, not a particle
                continue
        out.append((cx + sl[1].start, cy + sl[0].start, peak[i], area[i]))
    return np.array(out, float).reshape(-1, 4)


# ---------------------------------------------------------------- image-to-stage calibration
def _particle_map(r, sig, lit):
    q = np.where(lit, np.clip(r / sig - 3.5, 0, 6), 0)
    q = ndi.gaussian_filter(q, 1.5)
    q = np.where(lit, q - q[lit].mean(), 0)
    return q


def _pair_shift(qa, qb, lit, radius, d):
    """Shift (dcol, drow) of the particles from frame a to frame b, searched in an annulus around radius."""
    h, w = qa.shape
    N = 2 * max(h, w)
    shape = (N, N)
    fa, fb, fm = (np.fft.rfft2(a, shape) for a in (qa, qb, lit.astype(float)))
    cc = np.fft.irfft2(np.conj(fa) * fb, shape)
    ov = np.fft.irfft2(np.conj(fm) * fm, shape)
    cc = np.where(ov > 0.25 * ov.max(), cc / np.maximum(ov, 1.0), 0)
    f = np.fft.fftfreq(N) * N
    X, Y = np.meshgrid(f, f)
    R = np.hypot(X, Y)
    ring = (R > 0.82 * radius) & (R < 1.18 * radius)
    vals = cc[ring]
    zmap = (cc - vals.mean()) / max(float(vals.std()), 1e-12)
    zr = np.where(ring, zmap, -1e9)
    iy, ix = np.unravel_index(int(np.argmax(zr)), zr.shape)
    peak = float(zr[iy, ix])
    far = np.hypot(X - f[ix], Y - f[iy]) > max(8.0, 1.2 * d)
    second = float(zr[far].max())

    def sub(a, b, c):
        den = a - 2 * b + c
        return float(np.clip(0.5 * (a - c) / den, -0.5, 0.5)) if den < 0 else 0.0
    sx = sub(zmap[iy, (ix - 1) % N], zmap[iy, ix], zmap[iy, (ix + 1) % N])
    sy = sub(zmap[(iy - 1) % N, ix], zmap[iy, ix], zmap[(iy + 1) % N, ix])
    return np.array([f[ix] + sx, f[iy] + sy]), peak, peak / max(second, 1e-6), zmap.astype(np.float32)


def _solve_matrix(pairs, px):
    """A with specimen = stage + A (pixel - centre). A fixed feature obeys A dp = -ds."""
    good = [p for p in pairs if p["z"] > 6.0 and p["ratio"] > 1.15]
    if len(good) < 2:
        return None
    DP = np.array([p["dp"] for p in good]).T
    DS = np.array([p["ds"] for p in good]).T
    if np.linalg.cond(DP) > 5 or np.linalg.cond(DS) > 5:
        return None
    A = -DS @ DP.T @ np.linalg.inv(DP @ DP.T)
    sv = np.linalg.svd(A, compute_uv=False)
    scale, aniso = math.sqrt(sv[0] * sv[1]) / px, sv[0] / max(sv[1], 1e-30)
    print("  matrix check: scale/metadata %.4f, anisotropy %.4f" % (scale, aniso))
    return A if 0.88 < scale < 1.12 and aniso < 1.12 else None


def _search_matrix(pairs, px):
    """Fallback: fixed pixel size, joint search over rotation and mirror on all correlation maps."""
    maps = [ndi.maximum_filter(p["zmap"], size=5, mode="wrap") for p in pairs]
    best = (-1e9, None)
    for det in (1.0, -1.0):
        for th in np.deg2rad(np.arange(0, 360, 0.5)):
            c, s = math.cos(th), math.sin(th)
            A = px * np.array([[c, -s * det], [s, c * det]])
            Ai = np.linalg.inv(A)
            score = 0.0
            for p, zm in zip(pairs, maps):
                dx, dy = -Ai @ p["ds"]
                score += float(zm[int(round(dy)) % zm.shape[0], int(round(dx)) % zm.shape[1]])
            if score > best[0]:
                best = (score, A)
    print("  fallback rotation search: score %.1f" % best[0])
    return best[1]


# ---------------------------------------------------------------- tiling geometry
def _look(dist, pts):
    """Distance value at pixel points (..., 2) given as (col, row); -1 outside the frame."""
    c = np.rint(pts[..., 0]).astype(int)
    r = np.rint(pts[..., 1]).astype(int)
    h, w = dist.shape
    ok = (c >= 0) & (r >= 0) & (c < w) & (r < h)
    return np.where(ok, dist[np.clip(r, 0, h - 1), np.clip(c, 0, w - 1)], -1.0)


def _outline(cw, ch, n=13):
    t = np.linspace(-0.5, 0.5, n)
    o = np.full(n, 0.5)
    e = np.concatenate([np.c_[t, -o], np.c_[t, o], np.c_[-o, t], np.c_[o, t]])
    return e * np.array([cw, ch])


def _plan(reg, A, dist, margin, centre, frames, max_grid):
    """Smallest grid whose cells fit in the usable area; ties go to the grid that reuses frames, then to slack."""
    x0, y0, x1, y1 = reg
    Ai = np.linalg.inv(A)
    g = np.arange(-160, 161, 8.0)
    offs = np.array([(a, b) for a in g for b in g])
    grids = sorted(((nx, ny) for nx in range(1, max_grid + 1) for ny in range(1, max_grid + 1)),
                   key=lambda q: q[0] * q[1])
    best = None
    for nx, ny in grids:
        if best is not None and nx * ny > best["n"]:
            break
        cw, ch = (x1 - x0) / nx, (y1 - y0) / ny
        out = _outline(cw, ch)
        q = out @ Ai.T
        slack = _look(dist, centre + offs[:, None, :] + q[None, :, :]).min(axis=1)
        i = int(np.argmax(slack))
        if slack[i] <= margin:
            continue
        reuse = {}
        for a in range(nx):
            for b in range(ny):
                cc = np.array([x0 + (a + 0.5) * cw, y0 + (b + 0.5) * ch])
                for k, fr in enumerate(frames):
                    pts = centre + (cc + out - fr["stage"]) @ Ai.T
                    if _look(dist, pts).min() > margin:
                        reuse[(a, b)] = k
                        break
        key = (len(reuse), float(slack[i]))
        if best is None or key > best["key"]:
            best = {"n": nx * ny, "nx": nx, "ny": ny, "off": offs[i], "reuse": reuse, "key": key}
    return best


# ---------------------------------------------------------------- main
def run(microscope, region_nm=None, mag=80000, exposure=0.5, max_grid=9, **_ignored):
    m = microscope
    t0 = time.time()
    p0 = m.specimen.stage.position
    start = np.array([float(p0.x), float(p0.y)])
    mag0 = m.optics.magnification.value
    if region_nm is None:
        reg = np.array([start[0] - 1e-6, start[1] - 1e-6, start[0] + 1e-6, start[1] + 1e-6])
    else:
        reg = np.array([float(v) for v in region_nm]) * 1e-9
    reg = np.array([min(reg[0], reg[2]), min(reg[1], reg[3]), max(reg[0], reg[2]), max(reg[1], reg[3])])
    x0, y0, x1, y1 = reg
    W, H = x1 - x0, y1 - y0
    try:
        return _count(m, reg, x0, y0, W, H, mag, exposure, max_grid, t0)
    finally:
        try:
            m.optics.magnification.value = mag0
            m.specimen.stage.absolute_move(StagePosition(x=float(start[0]), y=float(start[1])))
        except Exception as e:
            print("restore failed:", e)


def _count(m, reg, x0, y0, W, H, mag, exposure, max_grid, t0):
    mags = [v for v in m.optics.magnification.available_values if "LM" != str(v.objective_lens_mode).split(".")[-1]]
    target = min(mags, key=lambda v: abs(v.nominal - mag))
    m.optics.magnification.value = target
    print("magnification %s" % target.nominal)

    frames = []
    n_frames = 0

    def shoot(xy):
        nonlocal n_frames
        st = _goto(m, xy)
        img, px_ = _grab(m, exposure)
        n_frames += 1
        frames.append({"stage": st, "img": img})
        return frames[-1], px_

    # 1. reference frame at a likely cell centre (3 x 4 grid); go elsewhere if it shows too few particles
    spots = [(1, 1), (1, 2), (0, 0), (2, 3), (2, 0), (0, 3)]
    best_ref, d, dist, lit, px, lit_frac = None, 11.0, None, None, None, 0.0
    for a, b in spots:
        xy = (x0 + (a + 0.5) * W / 3, y0 + (b + 0.5) * H / 4)
        fr, px = shoot(xy)
        if best_ref is None:
            for _ in range(3):                              # saturation check on the first frame only
                top = fr["img"].max()
                lit_px = fr["img"] > 0.3 * top
                sat = float((fr["img"][lit_px] >= top).mean()) if lit_px.any() else 0.0
                if sat < 0.005:
                    break
                exposure = exposure / 4.0
                print("saturated (%.3f of lit pixels): exposure -> %.3f s" % (sat, exposure))
                frames.pop()
                fr, px = shoot(xy)
            dist, lit_frac = _lit_distance(fr["img"])
            lit = dist > 3
        r, sig = _residual(fr["img"], 13.0, lit)
        ds_, pk = _clear_blobs(r, sig, lit)
        print("reference try (%d,%d): mean %.1f, lit %.3f, sigma %.5f, clear particles %d, t %.1f s"
              % (a, b, fr["img"].mean(), lit_frac, sig, len(ds_), time.time() - t0))
        if best_ref is None or len(ds_) > best_ref[0]:
            best_ref = (len(ds_), fr, ds_)
        if len(ds_) >= 10:
            break
    ref = best_ref[1]
    if best_ref[0] >= 5:
        d = float(np.clip(np.median(best_ref[2]), 6.0, 30.0))
    h, w = ref["img"].shape
    centre = np.array([(w - 1) / 2.0, (h - 1) / 2.0])
    print("pixel %.4f nm, particle diameter %.1f px" % (px * 1e9, d))

    # 2. image-to-stage matrix from known stage steps
    rad = math.sqrt(float((dist > 0).sum()) / math.pi)
    step_px = min(0.2 * min(h, w), 0.4 * rad)
    step = step_px * px
    r, sig = _residual(ref["img"], d, lit)
    qref = _particle_map(r, sig, lit)
    pairs, A, how = [], None, "steps"
    for ux, uy in ((1, 0), (0, 1), (-1, 0), (0, -1)):
        fr, _ = shoot(ref["stage"] + step * np.array([ux, uy], float))
        ds = fr["stage"] - ref["stage"]
        r, sig = _residual(fr["img"], d, lit)
        dp, z, ratio, zmap = _pair_shift(qref, _particle_map(r, sig, lit), lit,
                                         float(np.hypot(ds[0], ds[1])) / px, d)
        pairs.append({"ds": ds, "dp": dp, "z": z, "ratio": ratio, "zmap": zmap})
        print("step (%+.1f, %+.1f) nm -> shift (%.2f, %.2f) px, z %.1f, peak/second %.2f, t %.1f s"
              % (ds[0] * 1e9, ds[1] * 1e9, dp[0], dp[1], z, ratio, time.time() - t0))
        if len(pairs) >= 2:
            A = _solve_matrix(pairs, px)
            if A is not None:
                break
    if A is None:
        A, how = _search_matrix(pairs, px), "rotation search"
    Ai = np.linalg.inv(A)
    rot = math.degrees(math.atan2(A[1, 0], A[0, 0]))
    det = 1 if np.linalg.det(A) > 0 else -1
    print("matrix by %s: rotation %.2f deg, det sign %+d, A (nm/px) %s"
          % (how, rot, det, np.round(A * 1e9, 4).tolist()))

    # 3. plan the grid and image the cells that no earlier frame covers
    k_close = int(round(3 * d)) + 1
    margin = k_close / 2.0 + 0.6 * d + 5.0
    plan = _plan(reg, A, dist, margin, centre, frames, max_grid)
    if plan is None:
        n1 = min(max_grid, max(1, int(math.ceil(W / (0.5 * rad * 2 * px)))))
        n2 = min(max_grid, max(1, int(math.ceil(H / (0.5 * rad * 2 * px)))))
        ii = np.unravel_index(int(np.argmax(dist)), dist.shape)
        plan = {"nx": n1, "ny": n2, "off": np.array([ii[1], ii[0]], float) - centre, "reuse": {}}
        print("no grid fits completely: fallback grid with coverage correction")
    nx, ny = plan["nx"], plan["ny"]
    cw, ch = W / nx, H / ny
    print("grid %d x %d, cell %.0f x %.0f nm, margin %.1f px, reused frames %d"
          % (nx, ny, cw * 1e9, ch * 1e9, margin, len(plan["reuse"])))
    tiles = []
    for a in range(nx):
        for b in (range(ny) if a % 2 == 0 else range(ny - 1, -1, -1)):
            cell_c = np.array([x0 + (a + 0.5) * cw, y0 + (b + 0.5) * ch])
            if (a, b) in plan["reuse"]:
                fr = frames[plan["reuse"][(a, b)]]
            else:
                fr, _ = shoot(cell_c - A @ plan["off"])
            tiles.append((a, b, cell_c, fr))
    print("all tiles imaged: %d frames, t %.1f s" % (n_frames, time.time() - t0))

    # 4. detection with one common contrast scale for all tiles
    peaks = []
    for _, _, _, fr in tiles:
        if "r" not in fr:
            fr["r"], fr["sig"] = _residual(fr["img"], d, lit)
            peaks.append(_clear_blobs(fr["r"], fr["sig"], lit)[1])
    peaks = np.concatenate(peaks) if peaks else np.zeros(0)
    P = float(np.median(peaks)) if len(peaks) >= 5 else 0.0
    print("typical particle contrast %.4f from %d clear particles" % (P, len(peaks)))

    g = (np.arange(20) + 0.5) / 20 - 0.5
    inner = np.array([(u * cw, v * ch) for u in g for v in g])
    rows, per_tile, cover = [], [], []
    for t, (a, b, cell_c, fr) in enumerate(tiles):
        usable = _look(dist, centre + (cell_c + inner - fr["stage"]) @ Ai.T) > margin - 3
        cover.append(float(usable.mean()))
        det_ = _detect(fr["r"], fr["sig"], lit, P, d)
        kept = 0
        if len(det_):
            spec = fr["stage"] + (det_[:, :2] - centre) @ A.T
            u = (spec[:, 0] - (x0 + a * cw)) / cw
            v = (spec[:, 1] - (y0 + b * ch)) / ch
            own = (u >= 0) & (u < 1) & (v >= 0) & (v < 1) & (_look(dist, det_[:, :2]) > margin - 3)
            for s, q in zip(spec[own], det_[own]):
                strict = q[2] >= max(6 * fr["sig"], 0.30 * P)
                tight = q[2] >= max(8 * fr["sig"], 0.45 * P)
                rows.append((s[0], s[1], q[2], q[3], t, float(strict), float(tight)))
                kept += int(strict)
        per_tile.append(kept)
        print("tile (%d,%d): mean %.1f, sigma %.5f, blobs %d, kept %d, coverage %.3f"
              % (a, b, fr["img"].mean(), fr["sig"], len(det_), kept, cover[-1]))
    rows = np.array(rows, float).reshape(-1, 7)

    # 5. merge the same particle seen from two neighbouring tiles
    def merged(sel):
        q = sel[np.argsort(-sel[:, 2])]
        if len(q) < 2:
            return q, 0
        drop = set()
        for i, j in sorted(cKDTree(q[:, :2]).query_pairs(0.5 * d * px)):
            if q[i, 4] != q[j, 4] and i not in drop:
                drop.add(j)
        keep = np.array([i not in drop for i in range(len(q))])
        return q[keep], len(drop)

    final, removed = merged(rows[rows[:, 5] > 0])
    loose, _ = merged(rows)
    tight, _ = merged(rows[rows[:, 6] > 0])
    coverage = float(np.mean(cover)) if cover else 0.0
    count = int(round(len(final) / max(coverage, 0.05)))
    med_area = float(np.median(final[:, 3])) if len(final) else 0.0
    by_area = float(final[:, 3].sum() / med_area) if med_area > 0 else 0.0
    seconds = time.time() - t0
    print("count %d (raw %d, coverage %.3f, duplicates %d); loose %d, tight %d, area/median %.1f; %d frames, %.1f s"
          % (count, len(final), coverage, removed, len(loose), len(tight), by_area, n_frames, seconds))
    return {"count": count, "raw_count": int(len(final)), "coverage": coverage,
            "count_loose_threshold": int(len(loose)), "count_tight_threshold": int(len(tight)),
            "count_by_area_ratio": by_area, "median_blob_area_px": med_area,
            "tiles_imaged": len(tiles), "grid": [nx, ny], "frames": n_frames,
            "frames_reused": len(plan["reuse"]), "particles_per_tile": per_tile,
            "duplicates_removed": int(removed), "pixel_size_nm": px * 1e9,
            "matrix_nm_per_px": (A * 1e9).tolist(), "rotation_deg": rot, "det_sign": det,
            "calibration": how, "pair_z": [float(p["z"]) for p in pairs],
            "pair_ratio": [float(p["ratio"]) for p in pairs], "particle_diameter_px": d,
            "particle_contrast": P, "lit_fraction": lit_frac, "exposure_s": exposure, "seconds": seconds}
```