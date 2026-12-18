Repair the skill for the task `raster_count`. This is iteration 4.

## Attempts so far

- v001: train 0/3 (stopped after seed 1), mean final error 0.2658, mean 17.1 s - seed 1: {"true": 222, "count": 163, "relative_error": 0.26576576576576577}
    change made: **Diagnosis / plan** (first version, so no run evidence yet; built on the v004 procedure that passed before)
- v002: train 0/3 (stopped after seed 1), mean final error 0.2658, mean 13.1 s - seed 1: {"true": 222, "count": 281, "relative_error": 0.26576576576576577}
    change made: **Diagnosis**
- v003: train 3/3, holdout 3/3, mean final error 0.05806, mean 13.1 s
    change made: **Diagnosis** (I had no way to run code here, so this fix is untested)



## The version just tested (v003)

```python
"""Count gold particles in a specimen region: calibrated tiling at ~80 kx, median background, one peak per particle,
hole edges rejected by a line test."""
import math
import time

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.filters import rank
from skimage.morphology import disk

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "raster_count", "task": "raster_count", "instrument": "TEM",
         "description": "Tile a specimen region at about 80 kx with a measured image-to-stage mapping and count the "
                        "gold particles, each one once.",
         "parameters": {"region_nm": None, "mag": 80000, "exposure": 0.5, "max_grid": 9,
                        "sep_nm": 20.0, "z_min": 5.0, "margin_px": 12.0, "line_max": 0.45}}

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
    """Distance (px) of every pixel to the edge of the lit area or frame, the same with a guard at the beam edge,
    and the lit fraction."""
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
    dist = ndi.distance_transform_edt(np.pad(lit, 1))[1:-1, 1:-1]
    safe = dist
    if not lit.all():
        beam = ndi.distance_transform_edt(lit)              # distance to the beam edge only
        safe = np.minimum(dist, np.maximum(beam - 8.0, 0.0))
    return dist, safe, float(lit.mean())


def _residual(img, d, lit):
    """Relative darkness against a grey closing (used for the calibration)."""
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


def _median_residual(img, valid):
    """Relative darkness against a masked local median (radius ~24 px, computed on 2x2 bins)."""
    s = ndi.gaussian_filter(img, 1.0)
    h, w = s.shape
    h2, w2 = h // 2, w // 2
    b = s[:2 * h2, :2 * w2].reshape(h2, 2, w2, 2).mean(axis=(1, 3))
    mb = valid[:2 * h2, :2 * w2].reshape(h2, 2, w2, 2).all(axis=(1, 3))
    if not mb.any():
        mb = np.ones_like(mb)
    lo, hi = (float(v) for v in np.percentile(b[mb], [0.5, 99.5]))
    span = max(hi - lo, 1e-6 * max(abs(hi), 1.0))
    q = np.clip(np.rint((b - lo) / span * 254.0) + 1, 1, 255).astype(np.uint8)
    med = rank.median(q, disk(12), mask=mb.astype(np.uint8)).astype(np.float32)
    bgb = lo + (med - 1.0) / 254.0 * span
    bg = np.repeat(np.repeat(bgb, 2, axis=0), 2, axis=1)
    if bg.shape != s.shape:
        bg = np.pad(bg, ((0, h - bg.shape[0]), (0, w - bg.shape[1])), mode="edge")
    bg = np.maximum(bg, 1e-3 * max(float(bg.max()), 1e-6))
    r = np.where(valid, (bg - s) / bg, 0.0)
    r = ndi.gaussian_filter(r, 1.0)
    v = r[valid] if valid.any() else r.ravel()
    m0 = float(np.median(v))
    sig = max(1.4826 * float(np.median(np.abs(v - m0))), 1e-9)
    return np.where(valid, r - m0, 0.0), sig


def _line_mask(r, sig, valid):
    """Long thin dark lines (only used to reproduce the older count as a diagnostic)."""
    lab, n = ndi.label((r > 3.5 * sig) & valid, structure=EIGHT)
    out = np.zeros(r.shape, bool)
    if n == 0:
        return out, 0
    area = np.bincount(lab.ravel(), minlength=n + 1)[1:]
    boxes = ndi.find_objects(lab)
    lines = 0
    for i in np.nonzero(area > 40)[0]:
        sl = boxes[i]
        if max(sl[0].stop - sl[0].start, sl[1].stop - sl[1].start) < 30:
            continue
        here = lab[sl] == i + 1
        yy, xx = np.nonzero(here)
        ev = np.linalg.eigvalsh(np.cov(np.vstack([xx, yy])) + np.eye(2) / 12.0)
        major, minor = 4 * math.sqrt(max(ev[1], 1e-6)), 4 * math.sqrt(max(ev[0], 1e-6))
        if major > 42 and major > 4 * minor:
            out[sl] |= here
            lines += 1
    return out, lines


def _arm_ratio(M, valid, yy, xx):
    """Line test. Energy 12-18 px away from each peak, in the two best directions at least 90 degrees apart,
    relative to the peak itself: ~1 on a hole edge (also at its corners), ~0 for a particle."""
    if len(yy) == 0:
        return np.zeros(0)
    cover = ndi.gaussian_filter(valid.astype(np.float32), 3.0)
    Mn = np.where(valid, M / np.maximum(cover, 0.3), 0.0)
    th = np.deg2rad(np.arange(0, 360, 10.0))
    radii = np.array([12.0, 15.0, 18.0])
    dy = np.sin(th)[:, None] * radii[None, :]
    dx = np.cos(th)[:, None] * radii[None, :]
    Y = np.asarray(yy, float)[:, None, None] + dy[None]
    X = np.asarray(xx, float)[:, None, None] + dx[None]
    val = ndi.map_coordinates(Mn, [Y, X], order=1, mode="constant", cval=0.0)
    wt = ndi.map_coordinates(valid.astype(np.float32), [Y, X], order=1, mode="constant", cval=0.0) > 0.99
    arm = (val * wt).sum(axis=2) / np.maximum(wt.sum(axis=2), 1)
    best = np.zeros(len(yy))
    for k in range(9, 19):                                  # directions 90 ... 180 degrees apart
        best = np.maximum(best, np.minimum(arm, np.roll(arm, -k, axis=1)).max(axis=1))
    own = M[np.asarray(yy, int), np.asarray(xx, int)]
    return best / np.maximum(own, 1e-12)


def _peaks(r, sig, valid, sep, both, line_max=None, mask=None, zfloor=4.5):
    """One detection per particle: peaks of the blurred fringe energy, at least sep px apart, without line pieces.
    Rows: col, row, dark peak (relative contrast), energy, arm ratio, bright peak (relative contrast)."""
    dev = np.abs(r) if both else np.maximum(r, 0)
    e = np.where(valid, np.clip(dev - 3.0 * sig, 0, None), 0)
    M = ndi.gaussian_filter(e, 3.0)
    inside = np.where(valid, r, 0)
    dark = ndi.maximum_filter(inside, size=13)
    bright = ndi.maximum_filter(-inside, size=5)
    cand = (M >= ndi.maximum_filter(M, size=5)) & (M > 1e-3 * sig) & (dark >= zfloor * sig) & valid
    if mask is not None:
        cand &= ~mask
    yy, xx = np.nonzero(cand)
    if len(yy) == 0:
        return np.zeros((0, 6))
    order = np.argsort(-M[yy, xx])
    yy, xx = yy[order], xx[order]
    val = M[yy, xx]
    ratio = _arm_ratio(M, valid, yy, xx)
    is_line = ratio > line_max if line_max is not None else np.zeros(len(yy), bool)
    fy, fx = yy.astype(float), xx.astype(float)
    keep, seen = [], []                                     # seen = particles and line pieces, strongest first
    for i in range(len(yy)):
        if is_line[i]:
            seen.append(i)
            continue
        if keep:
            k = np.array(keep)
            if (np.hypot(fy[k] - fy[i], fx[k] - fx[i]) < sep).any():
                continue
        if seen:                                            # outer fringe of a strong particle or of an edge
            k = np.array(seen)
            dd = np.hypot(fy[k] - fy[i], fx[k] - fx[i])
            if ((dd < max(24.0, sep)) & (val[i] < 0.15 * val[k])).any():
                continue
        keep.append(i)
        seen.append(i)
    if not keep:
        return np.zeros((0, 6))
    k = np.array(keep)
    return np.c_[fx[k], fy[k], dark[yy[k], xx[k]], val[k], ratio[k], bright[yy[k], xx[k]]]


def _components(r, sig, valid, zlo, zhi):
    """Diagnostic: plain hysteresis components. Rows as in _peaks (energy column = area)."""
    lab, n = ndi.label((r > zlo * sig) & valid, structure=EIGHT)
    if n == 0:
        return np.zeros((0, 6))
    idx = np.arange(1, n + 1)
    area = np.bincount(lab.ravel(), minlength=n + 1)[1:]
    peak = np.asarray(ndi.maximum(r, lab, idx))
    com = np.array(ndi.center_of_mass(np.maximum(r, 1e-12), lab, idx)).reshape(-1, 2)
    ok = (peak >= zhi * sig) & (area >= 3)
    zero = np.zeros(int(ok.sum()))
    return np.c_[com[ok, 1], com[ok, 0], peak[ok], area[ok], zero, zero]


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
    g = np.arange(-160, 161, 4.0)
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
        if max(np.ptp(q[:, 0]), np.ptp(q[:, 1])) > max(dist.shape):
            continue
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
def run(microscope, region_nm=None, mag=80000, exposure=0.5, max_grid=9, sep_nm=20.0, z_min=5.0, margin_px=12.0,
        line_max=0.45, **_ignored):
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
    try:
        return _count(m, reg, mag, exposure, max_grid, sep_nm, z_min, margin_px, line_max, t0)
    finally:
        try:
            m.optics.magnification.value = mag0
            m.specimen.stage.absolute_move(StagePosition(x=float(start[0]), y=float(start[1])))
        except Exception as e:
            print("restore failed:", e)


def _count(m, reg, mag, exposure, max_grid, sep_nm, z_min, margin, line_max, t0):
    x0, y0, x1, y1 = reg
    W, H = x1 - x0, y1 - y0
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

    # 1. reference frame at the region centre (a tile of a 3 x 3 grid); go elsewhere if it shows too few particles
    best_ref, d, dist, safe, lit, px, lit_frac = None, 11.0, None, None, None, None, 0.0
    for a, b in [(1, 1), (0, 0), (2, 2), (0, 2), (2, 0)]:
        xy = (x0 + (a + 0.5) * W / 3, y0 + (b + 0.5) * H / 3)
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
            dist, safe, lit_frac = _lit_distance(fr["img"])
            lit = dist > 3
        r, sig = _residual(fr["img"], 13.0, lit)
        ds_, _ = _clear_blobs(r, sig, lit)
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
    print("pixel %.4f nm, closing blob diameter %.1f px" % (px * 1e9, d))

    # 2. image-to-stage matrix from known stage steps
    rad = math.sqrt(float((dist > 0).sum()) / math.pi)
    step = min(0.2 * min(h, w), 0.4 * rad) * px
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
    plan = _plan(reg, A, safe, margin, centre, frames, max_grid)
    if plan is None:
        n1 = min(max_grid, max(1, int(math.ceil(W / (rad * px)))))
        n2 = min(max_grid, max(1, int(math.ceil(H / (rad * px)))))
        ii = np.unravel_index(int(np.argmax(safe)), safe.shape)
        plan = {"nx": n1, "ny": n2, "off": np.array([ii[1], ii[0]], float) - centre, "reuse": {}, "key": (0, 0.0)}
        print("no grid fits completely: fallback grid with coverage correction")
    nx, ny = plan["nx"], plan["ny"]
    cw, ch = W / nx, H / ny
    print("grid %d x %d, cell %.0f x %.0f nm, margin %.1f px, slack %.1f px, offset %s, reused frames %d"
          % (nx, ny, cw * 1e9, ch * 1e9, margin, plan["key"][1], plan["off"].tolist(), len(plan["reuse"])))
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

    # 4. detection: the main variant and a few alternatives that are only reported
    sep = sep_nm * 1e-9 / px
    g = (np.arange(20) + 0.5) / 20 - 0.5
    inner = np.array([(u * cw, v * ch) for u in g for v in g])
    names = ["main", "no_line_test", "line_0.30", "line_0.65", "sep12nm", "components"]
    rows = {k: [] for k in names}
    cover, tile_info = [], []
    valid = dist > 4
    prof = {"strong": [], "weak": []}
    R = np.arange(0, 21, 2)
    oy, ox = np.mgrid[-21:22, -21:22]
    rr = np.hypot(ox, oy)
    rings = [np.abs(rr - q) <= 1.0 for q in R]
    for t, (a, b, cell_c, fr) in enumerate(tiles):
        r, sig = _median_residual(fr["img"], valid)
        lines, n_lines = _line_mask(r, sig, valid)
        found = {"main": _peaks(r, sig, valid, sep, True, line_max),
                 "no_line_test": _peaks(r, sig, valid, sep, True, None, lines),
                 "line_0.30": _peaks(r, sig, valid, sep, True, 0.30),
                 "line_0.65": _peaks(r, sig, valid, sep, True, 0.65),
                 "sep12nm": _peaks(r, sig, valid, 12e-9 / px, True, line_max),
                 "components": _components(r, sig, valid, 3.5, 5.0)}
        usable = _look(safe, centre + (cell_c + inner - fr["stage"]) @ Ai.T) > margin - 4
        cover.append(float(usable.mean()))
        for name, q in found.items():
            if not len(q):
                continue
            spec = fr["stage"] + (q[:, :2] - centre) @ A.T
            u = (spec[:, 0] - (x0 + a * cw)) / cw
            v = (spec[:, 1] - (y0 + b * ch)) / ch
            own = (u >= 0) & (u < 1) & (v >= 0) & (v < 1) & (_look(safe, q[:, :2]) > margin - 4)
            for s, p in zip(spec[own], q[own]):
                rows[name].append((s[0], s[1], p[2], p[2] / sig, p[3], t, p[4], p[5] / sig))
        q = found["main"]
        if len(q) > 1:                                      # mean radial profile of isolated particles
            nn = cKDTree(q[:, :2]).query(q[:, :2], k=2)[0][:, 1]
            for p, gap in zip(q, nn):
                c0, r0 = int(p[0]), int(p[1])
                if gap < 32 or not (21 <= c0 < w - 21 and 21 <= r0 < h - 21):
                    continue
                cut = r[r0 - 21:r0 + 22, c0 - 21:c0 + 22] / sig
                prof["strong" if p[2] > 12 * sig else "weak"].append([float(cut[k].mean()) for k in rings])
        tile_info.append((a, b, float(fr["img"].mean()), sig, len(q), len(found["no_line_test"]), n_lines))
    rows = {k: np.array(v, float).reshape(-1, 8) for k, v in rows.items()}
    for k in ("strong", "weak"):
        if prof[k]:
            print("mean profile (%s, n=%d) in sigma at r = 0,2,..20 px: %s"
                  % (k, len(prof[k]), np.round(np.mean(prof[k], axis=0), 1).tolist()))

    # 5. threshold, then merge the same particle seen from two neighbouring tiles
    def merged(sel):
        q = sel[np.argsort(-sel[:, 2])]
        if len(q) < 2:
            return q, 0
        drop = set()
        for i, j in sorted(cKDTree(q[:, :2]).query_pairs(8.0 * px)):
            if q[i, 5] != q[j, 5] and i not in drop:
                drop.add(j)
        keep = np.array([i not in drop for i in range(len(q))])
        return q[keep], len(drop)

    main = rows["main"]
    clear = main[main[:, 3] > 8, 2]
    P = float(np.median(clear)) if len(clear) >= 5 else 0.0
    final, removed = merged(main[(main[:, 3] >= z_min) & (main[:, 2] >= 0.15 * P)])
    coverage = float(np.mean(cover)) if cover else 0.0
    count = int(round(len(final) / max(coverage, 0.05)))
    alt = {}
    for name in names[1:]:
        q = rows[name]
        alt[name] = int(len(merged(q[q[:, 3] >= z_min])[0]))
    alt["bright_core_8sigma"] = int((final[:, 7] >= 8.0).sum())
    by_z = {str(z): int(len(merged(main[main[:, 3] >= z])[0])) for z in (4.5, 5.0, 5.5, 6.0, 7.0, 9.0, 12.0)}
    nl = rows["no_line_test"]
    edges = [0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.75, 0.9, 1e9]
    arm_hist = [int(v) for v in np.histogram(nl[:, 6], bins=edges)[0]]
    per_tile = [int((final[:, 5] == t).sum()) for t in range(len(tiles))]
    for t, (a, b, mean, sig, nb, nb_old, n_l) in enumerate(tile_info):
        print("tile (%d,%d): mean %.1f, sigma %.5f, detections %d (%d without line test), kept %d, dark lines %d, "
              "coverage %.3f" % (a, b, mean, sig, nb, nb_old, per_tile[t], n_l, cover[t]))
    close = {}
    if len(final) > 1:
        tree = cKDTree(final[:, :2])
        for q in (20, 25, 30, 40, 60):
            close[str(q)] = [int(len(tree.query_pairs(q * 1e-9))),
                             round(float(len(final) ** 2 * math.pi * (q * 1e-9) ** 2 / (2 * W * H)), 1)]
    seconds = time.time() - t0
    print("typical dark peak %.4f; count by z threshold %s" % (P, by_z))
    print("arm ratio histogram, bins 0/.1/.2/.3/.45/.6/.75/.9/inf: %s" % arm_hist)
    print("alternative counts %s" % alt)
    print("pairs closer than q nm [found, random expectation]: %s" % close)
    print("count %d (raw %d, coverage %.3f, duplicates %d); %d frames, %.1f s"
          % (count, len(final), coverage, removed, n_frames, seconds))
    return {"count": count, "raw_count": int(len(final)), "coverage": coverage,
            "alternative_counts": alt, "count_by_z_threshold": by_z, "arm_ratio_histogram": arm_hist,
            "close_pairs": close, "tiles_imaged": len(tiles), "grid": [nx, ny], "frames": n_frames,
            "frames_reused": len(plan["reuse"]), "particles_per_tile": per_tile,
            "duplicates_removed": int(removed), "pixel_size_nm": px * 1e9,
            "matrix_nm_per_px": (A * 1e9).tolist(), "rotation_deg": rot, "det_sign": det,
            "calibration": how, "pair_z": [float(p["z"]) for p in pairs],
            "pair_ratio": [float(p["ratio"]) for p in pairs], "closing_blob_diameter_px": d,
            "particle_contrast": P, "lit_fraction": lit_frac, "exposure_s": exposure, "seconds": seconds}

```

## What happened

### seed 1: PASS in 10.2 s
check (ground truth): {"true": 222, "count": 208, "relative_error": 0.06306306306306306}
returned: {"count": 208, "raw_count": 208, "coverage": 1.0, "alternative_counts": {"no_line_test": 271, "line_0.30": 207, "line_0.65": 210, "sep12nm": 208, "components": 223, "bright_core_8sigma": 207}, "count_by_z_threshold": {"4.5": 216, "5.0": 208, "5.5": 203, "6.0": 200, "7.0": 193, "9.0": 182, "12.0": 162}, "arm_ratio_histogram": [212, 1, 2, 1, 1, 9, 32, 21], "close_pairs": {"20": [0, 6.8], "25": [4, 10.6], "30": [6, 15.3], "40": [15, 27.2], "60": [63, 61.2]}, "tiles_imaged": 9, "grid": [3, 3], "frames": 11, "frames_reused": 2, "particles_per_tile": [21, 17, 31, 39, 5, 26, 23, 20, 26], "duplicates_

### seed 2: PASS in 16.0 s
check (ground truth): {"true": 210, "count": 205, "relative_error": 0.023809523809523808}
returned: {"count": 205, "raw_count": 205, "coverage": 1.0, "alternative_counts": {"no_line_test": 206, "line_0.30": 205, "line_0.65": 205, "sep12nm": 206, "components": 209, "bright_core_8sigma": 3}, "count_by_z_threshold": {"4.5": 209, "5.0": 205, "5.5": 205, "6.0": 205, "7.0": 205, "9.0": 203, "12.0": 200}, "arm_ratio_histogram": [208, 1, 0, 0, 0, 0, 0, 1], "close_pairs": {"20": [0, 6.6], "25": [3, 10.3], "30": [7, 14.9], "40": [21, 26.4], "60": [61, 59.4]}, "tiles_imaged": 12, "grid": [3, 4], "frames": 15, "frames_reused": 0, "particles_per_tile": [10, 15, 22, 19, 14, 17, 14, 27, 15, 21, 14, 17], "d

### seed 3: PASS in 13.2 s
check (ground truth): {"true": 252, "count": 230, "relative_error": 0.0873015873015873}
returned: {"count": 230, "raw_count": 230, "coverage": 1.0, "alternative_counts": {"no_line_test": 232, "line_0.30": 230, "line_0.65": 232, "sep12nm": 235, "components": 260, "bright_core_8sigma": 225}, "count_by_z_threshold": {"4.5": 239, "5.0": 230, "5.5": 224, "6.0": 218, "7.0": 212, "9.0": 198, "12.0": 162}, "arm_ratio_histogram": [238, 1, 1, 0, 2, 0, 0, 0], "close_pairs": {"20": [0, 8.3], "25": [2, 13.0], "30": [7, 18.7], "40": [18, 33.2], "60": [70, 74.8]}, "tiles_imaged": 9, "grid": [3, 3], "frames": 11, "frames_reused": 1, "particles_per_tile": [33, 31, 15, 35, 20, 28, 22, 19, 27], "duplicates_r

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 14.3 s

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


## Optimise the score

v003 passed every seed with score 0.9563. The best version that passes every seed is v003: score 0.9563 (mean 13.7 s over train
and holdout seeds). Score = success rate / (1 + mean run seconds / 300); run time is almost exactly camera frames x
~1-2.5 s. Write a version with a higher score: the same reliability with less run time (fewer frames, fewer
iterations). Do not trade reliability for speed: one failed seed in three costs about 0.3, a saved frame about 0.005.
The factory stops when a version no longer raises the best score by at least 0.005.

Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]