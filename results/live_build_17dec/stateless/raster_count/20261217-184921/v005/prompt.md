Repair the skill for the task `raster_count`. This is iteration 5.

## Attempts so far

- v001: train 0/3 (stopped after seed 1), mean final error 0.2658, mean 17.1 s - seed 1: {"true": 222, "count": 163, "relative_error": 0.26576576576576577}
    change made: **Diagnosis / plan** (first version, so no run evidence yet; built on the v004 procedure that passed before)
- v002: train 0/3 (stopped after seed 1), mean final error 0.2658, mean 13.1 s - seed 1: {"true": 222, "count": 281, "relative_error": 0.26576576576576577}
    change made: **Diagnosis**
- v003: train 3/3, holdout 3/3, mean final error 0.05806, mean 13.1 s
    change made: **Diagnosis** (I had no way to run code here, so this fix is untested)
- v004: train 3/3, holdout 3/3, mean final error 0.0449, mean 10.8 s
    change made: **Diagnosis**



## The version just tested (v004)

```python
"""Count gold particles in a specimen region: tiles at ~80 kx, image-to-stage mapping from the tile overlaps,
median background, one peak per particle, hole edges rejected by a line test."""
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
         "description": "Tile a specimen region at about 80 kx, measure the image-to-stage mapping from the tile "
                        "overlaps and count the gold particles, each one once.",
         "parameters": {"region_nm": None, "mag": 80000, "exposure": 0.5, "max_grid": 9, "sep_nm": 20.0,
                        "z_min": 4.5, "edge_px": 8.0, "line_max": 0.45, "min_coverage": 0.97, "max_extra": 10}}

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


def _peaks(r, sig, valid, sep, line_max, zfloor=4.5):
    """One detection per particle: peaks of the blurred fringe energy, at least sep px apart, without line pieces.
    Rows: col, row, dark peak (relative contrast). Also returns the number of rejected line pieces."""
    e = np.where(valid, np.clip(np.abs(r) - 3.0 * sig, 0, None), 0)
    M = ndi.gaussian_filter(e, 3.0)
    dark = ndi.maximum_filter(np.where(valid, r, 0), size=13)
    cand = (M >= ndi.maximum_filter(M, size=5)) & (M > 1e-3 * sig) & (dark >= zfloor * sig) & valid
    yy, xx = np.nonzero(cand)
    if len(yy) == 0:
        return np.zeros((0, 3)), 0
    order = np.argsort(-M[yy, xx])
    yy, xx = yy[order], xx[order]
    val = M[yy, xx]
    is_line = _arm_ratio(M, valid, yy, xx) > line_max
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
    n_line = int(is_line.sum())
    if not keep:
        return np.zeros((0, 3)), n_line
    k = np.array(keep)
    return np.c_[fx[k], fy[k], dark[yy[k], xx[k]]], n_line


def _look(dist, pts):
    """Distance value at pixel points (..., 2) given as (col, row); -1 outside the frame."""
    c = np.rint(pts[..., 0]).astype(int)
    r = np.rint(pts[..., 1]).astype(int)
    h, w = dist.shape
    ok = (c >= 0) & (r >= 0) & (c < w) & (r < h)
    return np.where(ok, dist[np.clip(r, 0, h - 1), np.clip(c, 0, w - 1)], -1.0)


# ---------------------------------------------------------------- mapping from the tile overlaps
def _matrix_from_overlaps(tiles, px, safe, tol=4.5):
    """A with specimen = stage + A (pixel - centre), from particles seen in two tiles. The pixel size is known, so
    only rotation and mirror are searched. Returns (A or None, diagnostics)."""
    info = {"hits": 0, "rival": 0}
    pts = [t["det"][t["det"][:, 2] >= 5.0 * t["sig"], :2] for t in tiles]
    reach = 1.3 * max(safe.shape)
    pairs, Ds, Ss = [], [], []
    for i in range(len(tiles)):
        for j in range(i + 1, len(tiles)):
            ds = (tiles[j]["stage"] - tiles[i]["stage"]) / px
            L = float(np.hypot(ds[0], ds[1]))
            if L > reach or L < 20 or not len(pts[i]) or not len(pts[j]):
                continue
            pairs.append((i, j, ds))
            D = (pts[j][None, :, :] - pts[i][:, None, :]).reshape(-1, 2)
            D = D[np.abs(np.hypot(D[:, 0], D[:, 1]) - L) < tol + 2.0]
            if len(D):
                Ds.append(D)
                Ss.append(np.repeat(ds[None, :], len(D), axis=0))
    if not Ds:
        return None, info
    D, S = np.concatenate(Ds), np.concatenate(Ss)

    deg = np.arange(0, 360, 0.25)
    c, s = np.cos(np.deg2rad(deg))[:, None], np.sin(np.deg2rad(deg))[:, None]
    u = -(c * S[None, :, 0] + s * S[None, :, 1])            # expected shift -A^-1 ds for det = +1
    v = -(-s * S[None, :, 0] + c * S[None, :, 1])
    ex = (D[None, :, 0] - u) ** 2
    hits, soft = {}, {}
    for det in (1, -1):
        r2 = (ex + (D[None, :, 1] - det * v) ** 2) / tol ** 2
        hits[det] = (r2 < 1).sum(axis=1)
        soft[det] = np.clip(1 - r2, 0, None).sum(axis=1)
    det = 1 if soft[1].max() >= soft[-1].max() else -1
    k = int(np.argmax(soft[det]))
    n_hit = int(hits[det][k])
    away = np.abs((deg - deg[k] + 180) % 360 - 180) > 3
    rival = int(max(hits[det][away].max(), hits[-det].max()))
    cc, ss = math.cos(math.radians(deg[k])), math.sin(math.radians(deg[k]))
    A1 = np.array([[cc, -ss * det], [ss, cc * det]])        # in units of the pixel size

    # how many particles should have been seen twice, separately for x and y neighbours
    Ai = np.linalg.inv(A1)
    group = np.where(np.abs(S[:, 0]) > 2 * np.abs(S[:, 1]), 0, np.where(np.abs(S[:, 1]) > 2 * np.abs(S[:, 0]), 1, 2))
    err = np.hypot(*(D + S @ Ai.T).T)
    got = [int(((err < tol) & (group == q)).sum()) for q in (0, 1)]
    due = [0, 0]
    for i, j, ds in pairs:
        q = 0 if abs(ds[0]) > 2 * abs(ds[1]) else (1 if abs(ds[1]) > 2 * abs(ds[0]) else 2)
        if q < 2:
            both = (_look(safe, pts[i] - Ai @ ds) > 10) & (_look(safe, pts[i]) > 10)
            due[q] += int(both.sum())
    info = {"hits": n_hit, "rival": rival, "hits_xy": got, "expected_xy": due}
    print("overlap match: rotation %.2f deg, det %+d, hits %d (best rival %d), x/y hits %s of about %s"
          % (deg[k], det, n_hit, rival, got, due))
    ok = (n_hit >= 10 and n_hit - rival >= 4 and min(got) >= 4
          and got[0] >= 0.4 * due[0] and got[1] >= 0.4 * due[1])
    if not ok:
        return None, info

    best = A1
    for limit in (tol, 3.0):                                # least-squares refinement on the matched particles
        e = np.hypot(*(D + S @ np.linalg.inv(best).T).T)
        use = e < limit
        if use.sum() < 8:
            break
        B = np.linalg.lstsq(S[use], D[use], rcond=None)[0].T
        if abs(np.linalg.det(B)) < 0.5:
            break
        trial = -np.linalg.inv(B)
        sv = np.linalg.svd(trial, compute_uv=False)
        if sv[0] > 1.02 or sv[1] < 0.98:
            print("  refinement rejected, singular values %s" % np.round(sv, 4).tolist())
            break
        best = trial
    e = np.hypot(*(D + S @ np.linalg.inv(best).T).T)
    info["rms_px"] = float(np.sqrt(np.mean(e[e < tol] ** 2))) if (e < tol).any() else -1.0
    sv = np.linalg.svd(best, compute_uv=False)
    print("  refined: scale/metadata %.4f, anisotropy %.4f, rms %.2f px"
          % (math.sqrt(sv[0] * sv[1]), sv[0] / sv[1], info["rms_px"]))
    return best * px, info


# ---------------------------------------------------------------- fallback: mapping from known stage steps
def _residual(img, d, lit):
    """Relative darkness against a grey closing."""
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


def _blob_diameter(r, sig, lit):
    lab, n = ndi.label((r > 6.0 * sig) & lit, structure=EIGHT)
    if n == 0:
        return 11.0
    area = np.bincount(lab.ravel(), minlength=n + 1)[1:]
    area = area[area >= 12]
    if len(area) < 5:
        return 11.0
    return float(np.clip(np.median(np.sqrt(4 * area / np.pi)), 6.0, 30.0))


def _particle_map(r, sig, lit):
    q = np.where(lit, np.clip(r / sig - 3.5, 0, 6), 0)
    q = ndi.gaussian_filter(q, 1.5)
    return np.where(lit, q - q[lit].mean(), 0)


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
    """A fixed feature obeys A dp = -ds."""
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
    """Last resort: fixed pixel size, joint search over rotation and mirror on all correlation maps."""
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
    print("  rotation search: score %.1f" % best[0])
    return best[1]


def _matrix_from_steps(shoot, ref, dist, px):
    lit = dist > 3
    rad = math.sqrt(float((dist > 0).sum()) / math.pi)
    step = min(0.2 * min(dist.shape), 0.4 * rad) * px
    r, sig = _residual(ref["img"], 13.0, lit)
    d = _blob_diameter(r, sig, lit)
    r, sig = _residual(ref["img"], d, lit)
    qref = _particle_map(r, sig, lit)
    pairs = []
    for ux, uy in ((1, 0), (0, 1), (-1, 0), (0, -1)):
        fr = shoot(ref["stage"] + step * np.array([ux, uy], float))
        ds = fr["stage"] - ref["stage"]
        r, sig = _residual(fr["img"], d, lit)
        dp, z, ratio, zmap = _pair_shift(qref, _particle_map(r, sig, lit), lit,
                                         float(np.hypot(ds[0], ds[1])) / px, d)
        pairs.append({"ds": ds, "dp": dp, "z": z, "ratio": ratio, "zmap": zmap})
        print("step (%+.1f, %+.1f) nm -> shift (%.2f, %.2f) px, z %.1f, peak/second %.2f"
              % (ds[0] * 1e9, ds[1] * 1e9, dp[0], dp[1], z, ratio))
        if len(pairs) >= 2:
            A = _solve_matrix(pairs, px)
            if A is not None:
                return A, "stage steps"
    return _search_matrix(pairs, px), "rotation search"


# ---------------------------------------------------------------- main
def run(microscope, region_nm=None, mag=80000, exposure=0.5, max_grid=9, sep_nm=20.0, z_min=4.5, edge_px=8.0,
        line_max=0.45, min_coverage=0.97, max_extra=10, **_ignored):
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
        return _count(m, reg, mag, exposure, max_grid, sep_nm, z_min, edge_px, line_max, min_coverage, max_extra, t0)
    finally:
        try:
            m.optics.magnification.value = mag0
            m.specimen.stage.absolute_move(StagePosition(x=float(start[0]), y=float(start[1])))
        except Exception as e:
            print("restore failed:", e)


def _count(m, reg, mag, exposure, max_grid, sep_nm, z_min, edge, line_max, min_coverage, max_extra, t0):
    x0, y0, x1, y1 = reg
    W, H = x1 - x0, y1 - y0
    mags = [v for v in m.optics.magnification.available_values if "LM" != str(v.objective_lens_mode).split(".")[-1]]
    target = min(mags, key=lambda v: abs(v.nominal - mag))
    m.optics.magnification.value = target
    state = {"frames": 0, "px": None, "exposure": exposure}

    def shoot(xy):
        st = _goto(m, xy)
        img, state["px"] = _grab(m, state["exposure"])
        state["frames"] += 1
        return {"stage": st, "img": img}

    # 1. first frame at the region centre (the centre tile of a 3 x 3 grid), with a saturation check
    mid = np.array([(x0 + x1) / 2, (y0 + y1) / 2])
    first = shoot(mid)
    for _ in range(3):
        top = first["img"].max()
        lit_px = first["img"] > 0.3 * top
        sat = float((first["img"][lit_px] >= top).mean()) if lit_px.any() else 0.0
        if sat < 0.005:
            break
        state["exposure"] /= 4.0
        print("saturated (%.3f of lit pixels): exposure -> %.3f s" % (sat, state["exposure"]))
        first = shoot(mid)
    px = state["px"]
    h, w = first["img"].shape
    centre = np.array([(w - 1) / 2.0, (h - 1) / 2.0])

    # 2. all tiles at the cell centres
    field = (min(h, w) - 28) * px
    nx = int(np.clip(math.ceil(W / field - 1e-6), 1, max_grid))
    ny = int(np.clip(math.ceil(H / field - 1e-6), 1, max_grid))
    cw, ch = W / nx, H / ny
    print("magnification %s, pixel %.4f nm, region %.0f x %.0f nm, grid %d x %d, first frame mean %.1f, t %.1f s"
          % (target.nominal, px * 1e9, W * 1e9, H * 1e9, nx, ny, first["img"].mean(), time.time() - t0))
    tiles = []
    first_used = False
    for a in range(nx):
        for b in (range(ny) if a % 2 == 0 else range(ny - 1, -1, -1)):
            xy = np.array([x0 + (a + 0.5) * cw, y0 + (b + 0.5) * ch])
            if np.hypot(*(xy - mid)) < 2 * px:
                tiles.append(first)
                first_used = True
            else:
                tiles.append(shoot(xy))
    if not first_used:
        tiles.append(first)                                 # even grid: the centre frame still adds overlap
    print("%d tiles imaged with %d frames, t %.1f s" % (len(tiles), state["frames"], time.time() - t0))

    # 3. lit area (the beam is the same in all frames) and detection
    stack = np.median(np.stack([t["img"] for t in tiles]), axis=0) if len(tiles) > 2 else first["img"]
    dist, safe, lit_frac = _lit_distance(stack)
    valid = dist > 4
    sep = sep_nm * 1e-9 / px

    def detect(t):
        r, t["sig"] = _median_residual(t["img"], valid)
        t["det"], t["lines"] = _peaks(r, t["sig"], valid, sep, line_max)

    for t in tiles:
        detect(t)
    print("lit fraction %.3f, detections per frame %s, line pieces %s, t %.1f s"
          % (lit_frac, [len(t["det"]) for t in tiles], [t["lines"] for t in tiles], time.time() - t0))

    # 4. image-to-stage matrix: from the overlaps, else from extra stage steps
    A, match = _matrix_from_overlaps(tiles, px, safe)
    how = "tile overlaps"
    if A is None:
        print("overlap match too weak: measuring stage steps")
        ref = max(tiles, key=lambda t: len(t["det"]))
        A, how = _matrix_from_steps(shoot, ref, dist, px)
    Ai = np.linalg.inv(A)
    rot = math.degrees(math.atan2(A[1, 0], A[0, 0]))
    det = 1 if np.linalg.det(A) > 0 else -1
    print("matrix by %s: rotation %.2f deg, det sign %+d, A (nm/px) %s"
          % (how, rot, det, np.round(A * 1e9, 4).tolist()))

    # 5. coverage of the region; extra tiles only where a real gap is left
    n = 70
    g = (np.arange(n) + 0.5) / n
    G = np.array([(x0 + u * W, y0 + v * H) for u in g for v in g])

    def seen_from(stage, pts):
        return _look(safe, centre + (pts - stage) @ Ai.T)

    covered = np.zeros(len(G), bool)
    for t in tiles:
        covered |= seen_from(t["stage"], G) > edge
    first_coverage = float(covered.mean())
    rc = np.unravel_index(int(np.argmax(safe)), safe.shape)
    shift = A @ (np.array([rc[1], rc[0]], float) - centre)
    extra = 0
    while covered.mean() < min_coverage and extra < max_extra:
        gap = G[~covered]
        sub = gap[::max(1, len(gap) // 80)]
        cand = np.concatenate([sub, G[::23]]) - shift
        gain = np.array([(seen_from(c, gap) > edge).sum() for c in cand])
        k = int(np.argmax(gain))
        if gain[k] < 0.003 * len(G):
            break
        t = shoot(cand[k])
        detect(t)
        tiles.append(t)
        covered |= seen_from(t["stage"], G) > edge
        extra += 1
        print("extra tile %d: coverage %.3f, detections %d" % (extra, covered.mean(), len(t["det"])))
    coverage = float(covered.mean())

    # 6. each particle once: keep it in the tile that sees it best, then merge pairs across tiles
    rows = []
    for i, t in enumerate(tiles):
        q = t["det"]
        if not len(q):
            continue
        spec = t["stage"] + (q[:, :2] - centre) @ A.T
        own = _look(safe, q[:, :2])
        other = np.full(len(q), -1.0)
        for j, o in enumerate(tiles):
            if j != i:
                other = np.maximum(other, seen_from(o["stage"], spec))
        ok = ((spec[:, 0] >= x0) & (spec[:, 0] < x1) & (spec[:, 1] >= y0) & (spec[:, 1] < y1)
              & (own > edge) & (own >= other - 6.0))
        rows.append(np.c_[spec[ok], q[ok, 2], q[ok, 2] / t["sig"], np.full(int(ok.sum()), float(i))])
    rows = np.concatenate(rows) if rows else np.zeros((0, 5))

    def merged(sel):
        q = sel[np.argsort(-sel[:, 2])]
        if len(q) < 2:
            return q, 0
        drop = set()
        for i, j in sorted(cKDTree(q[:, :2]).query_pairs(8.0 * px)):
            if q[i, 4] != q[j, 4] and i not in drop:
                drop.add(j)
        return q[np.array([i not in drop for i in range(len(q))])], len(drop)

    clear = rows[rows[:, 3] > 8, 2]
    P = float(np.median(clear)) if len(clear) >= 5 else 0.0
    final, removed = merged(rows[(rows[:, 3] >= z_min) & (rows[:, 2] >= 0.15 * P)])
    count = int(round(len(final) / max(coverage, 0.05)))
    by_z = {str(z): int(len(merged(rows[rows[:, 3] >= z])[0])) for z in (4.5, 5.0, 6.0, 8.0, 12.0)}
    per_tile = [int((final[:, 4] == i).sum()) for i in range(len(tiles))]
    seconds = time.time() - t0
    print("kept per tile %s; count by z threshold %s; typical dark peak %.4f" % (per_tile, by_z, P))
    print("count %d (raw %d, coverage %.4f, first pass %.4f, duplicates merged %d); %d frames, %.1f s"
          % (count, len(final), coverage, first_coverage, removed, state["frames"], seconds))
    return {"count": count, "raw_count": int(len(final)), "coverage": round(coverage, 4),
            "frames": state["frames"], "seconds": round(seconds, 2), "calibration": how,
            "rotation_deg": round(rot, 3), "det_sign": det, "overlap_match": match,
            "lit_fraction": round(lit_frac, 4), "grid": [nx, ny], "extra_tiles": extra,
            "count_by_z_threshold": by_z, "particles_per_tile": per_tile, "tiles_imaged": len(tiles),
            "duplicates_removed": int(removed), "pixel_size_nm": px * 1e9,
            "matrix_nm_per_px": (A * 1e9).tolist(), "first_pass_coverage": first_coverage,
            "particle_contrast": P, "exposure_s": state["exposure"]}

```

## What happened

### seed 1: PASS in 8.4 s
check (ground truth): {"true": 222, "count": 215, "relative_error": 0.03153153153153153}
returned: {"count": 215, "raw_count": 215, "coverage": 1.0, "frames": 9, "seconds": 8.29, "calibration": "tile overlaps", "rotation_deg": 84.109, "det_sign": -1, "overlap_match": {"hits": 34, "rival": 19, "hits_xy": [18, 16], "expected_xy": [17, 12], "rms_px": 1.3141946521631627}, "lit_fraction": 0.9969, "grid": [3, 3], "extra_tiles": 0, "count_by_z_threshold": {"4.5": 215, "5.0": 211, "6.0": 202, "8.0": 190, "12.0": 164}, "particles_per_tile": [21, 18, 32, 38, 7, 28, 25, 19, 27], "tiles_imaged": 9, "duplicates_removed": 4, "pixel_size_nm": 1.5127486399999999, "matrix_nm_per_px": [[0.1553071108399133, 1

### seed 2: PASS in 10.5 s
check (ground truth): {"true": 210, "count": 205, "relative_error": 0.023809523809523808}
returned: {"count": 205, "raw_count": 205, "coverage": 1.0, "frames": 9, "seconds": 10.43, "calibration": "tile overlaps", "rotation_deg": 84.075, "det_sign": -1, "overlap_match": {"hits": 50, "rival": 25, "hits_xy": [23, 24], "expected_xy": [17, 19], "rms_px": 1.078396336723435}, "lit_fraction": 0.9995, "grid": [3, 3], "extra_tiles": 0, "count_by_z_threshold": {"4.5": 209, "5.0": 205, "6.0": 205, "8.0": 205, "12.0": 200}, "particles_per_tile": [18, 24, 25, 19, 20, 32, 25, 21, 21], "tiles_imaged": 9, "duplicates_removed": 2, "pixel_size_nm": 1.5127486399999999, "matrix_nm_per_px": [[0.1562777467177472, 

### seed 3: PASS in 13.6 s
check (ground truth): {"true": 252, "count": 232, "relative_error": 0.07936507936507936}
returned: {"count": 232, "raw_count": 232, "coverage": 1.0, "frames": 9, "seconds": 13.42, "calibration": "tile overlaps", "rotation_deg": 84.118, "det_sign": -1, "overlap_match": {"hits": 46, "rival": 26, "hits_xy": [18, 26], "expected_xy": [18, 22], "rms_px": 1.356999315203536}, "lit_fraction": 0.9993, "grid": [3, 3], "extra_tiles": 0, "count_by_z_threshold": {"4.5": 232, "5.0": 225, "6.0": 213, "8.0": 193, "12.0": 144}, "particles_per_tile": [32, 31, 16, 34, 20, 31, 22, 20, 26], "tiles_imaged": 9, "duplicates_removed": 8, "pixel_size_nm": 1.5127486399999999, "matrix_nm_per_px": [[0.15505827748092899,

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 11.1 s

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


## Optimise the score

v004 passed every seed with score 0.9649. The best version that passes every seed is v004: score 0.9649 (mean 10.9 s over train
and holdout seeds). Score = success rate / (1 + mean run seconds / 300); run time is almost exactly camera frames x
~1-2.5 s. Write a version with a higher score: the same reliability with less run time (fewer frames, fewer
iterations). Do not trade reliability for speed: one failed seed in three costs about 0.3, a saved frame about 0.005.
The factory stops when a version no longer raises the best score by at least 0.005.

Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]