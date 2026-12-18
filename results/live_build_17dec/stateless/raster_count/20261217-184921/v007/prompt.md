Repair the skill for the task `raster_count`. This is iteration 7.

## Attempts so far

- v001: train 0/3 (stopped after seed 1), mean final error 0.2658, mean 17.1 s - seed 1: {"true": 222, "count": 163, "relative_error": 0.26576576576576577}
    change made: **Diagnosis / plan** (first version, so no run evidence yet; built on the v004 procedure that passed before)
- v002: train 0/3 (stopped after seed 1), mean final error 0.2658, mean 13.1 s - seed 1: {"true": 222, "count": 281, "relative_error": 0.26576576576576577}
    change made: **Diagnosis**
- v003: train 3/3, holdout 3/3, mean final error 0.05806, mean 13.1 s
    change made: **Diagnosis** (I had no way to run code here, so this fix is untested)
- v004: train 3/3, holdout 3/3, mean final error 0.0449, mean 10.8 s
    change made: **Diagnosis**
- v005: train 3/3, holdout 3/3, mean final error 0.03662, mean 11.0 s
    change made: **Diagnosis**
- v006: train 3/3, holdout 3/3, mean final error 0.04693, mean 6.7 s
    change made: **Diagnosis**



## The version just tested (v006)

```python
"""Count gold particles in a specimen region. Fast path: one 80 kx frame at the centre plus a 2 x 2 grid at ~50 kx with
a wider beam, accepted only if both magnifications find the same particles. Otherwise: tiles at 80 kx."""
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
         "description": "Tile a specimen region, measure the image-to-stage mapping from the tile overlaps and count "
                        "the gold particles, each one once; low-magnification tiles are checked against 80 kx.",
         "parameters": {"region_nm": None, "mag": 80000, "exposure": 0.5, "max_grid": 9, "sep_nm": 20.0,
                        "z_min": 4.5, "edge_px": 8.0, "line_max": 0.45, "min_coverage": 0.97, "max_extra": 10,
                        "fast": True, "beam0_nm": 1100.0, "low_gain": 2.0, "lit_radius_nm": 557.0,
                        "radius_per_intensity_um": 26.0}}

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


def _reset_beam(m, state):
    """Undo the beam widening of the fast path."""
    if state.get("bd") is not None:
        try:
            m.optics.beam_diameter = state["bd"]
        except Exception as e:
            print("beam diameter restore failed:", e)
        state["bd"] = None
    if state.get("i0") is not None:
        try:
            if abs(float(m.optics.intensity) - state["i0"]) > 1e-7:
                m.optics.intensity = state["i0"]
        except Exception as e:
            print("intensity restore failed:", e)
        state["i0"] = None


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


def _geometry(img):
    dist, safe, frac = _lit_distance(img)
    h, w = img.shape
    return {"dist": dist, "safe": safe, "valid": dist > 4, "lit": frac,
            "centre": np.array([(w - 1) / 2.0, (h - 1) / 2.0])}


def _resample(img, f):
    """Enlarge by f about the image centre, so that every frame has the pixel size the detector is tuned for."""
    h, w = img.shape
    H, W = int(round(h * f)), int(round(w * f))
    off = [(h - 1) / 2.0 - (H - 1) / 2.0 / f, (w - 1) / 2.0 - (W - 1) / 2.0 / f]
    out = ndi.affine_transform(img, np.array([1.0 / f, 1.0 / f]), offset=off, output_shape=(H, W), order=3,
                               mode="nearest")
    return out.astype(np.float32)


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


def _to_spec(t, A):
    return t["stage"] + (t["det"][:, :2] - t["geo"]["centre"]) @ A.T


def _seen(t, Ai, pts):
    """Safe distance at which tile t sees the specimen points."""
    return _look(t["geo"]["safe"], t["geo"]["centre"] + (pts - t["stage"]) @ Ai.T)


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
    info["rms_px"] = round(float(np.sqrt(np.mean(e[e < tol] ** 2))), 2) if (e < tol).any() else -1.0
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


# ---------------------------------------------------------------- fast path: 2 x 2 tiles at lower magnification
def _register(first, lows, A):
    """Offset (px) of the low-magnification image centre against the 80 kx one, from the common particles."""
    Ai = np.linalg.inv(A)
    p = first["det"][:, :2] - first["geo"]["centre"]
    E = []
    for t in lows:
        q = t["det"][:, :2] - t["geo"]["centre"]
        if len(p) and len(q):
            e = (q[None, :, :] - p[:, None, :]).reshape(-1, 2) + Ai @ (t["stage"] - first["stage"])
            E.append(e[np.abs(e).max(axis=1) < 60])
    E = np.concatenate(E) if E else np.zeros((0, 2))
    if len(E) < 4:
        return None, 0, 0
    near = np.array([len(v) for v in cKDTree(E).query_ball_point(E, 5.0)])
    b = E[int(np.argmax(near))]
    for _ in range(3):
        sel = np.hypot(*(E - b).T) < 5.0
        if not sel.any():
            break
        b = E[sel].mean(axis=0)
    hits = int((np.hypot(*(E - b).T) < 5.0).sum())
    far = np.hypot(*(E - b).T) > 12.0
    rival = int(near[far].max()) if far.any() else 0
    return b, hits, rival


def _agreement(first, lows, A, margin=12.0):
    """Same area at both magnifications: particles at 80 kx, how many of them the low tiles find, and the number of
    low-magnification detections there."""
    Ai = np.linalg.inv(A)
    spec = _to_spec(first, A)
    inside = _look(first["geo"]["safe"], first["det"][:, :2]) > margin
    views = np.stack([_seen(t, Ai, spec) for t in lows])
    best = views.argmax(axis=0)
    n_hi = found = 0
    for i in np.nonzero(inside & (views.max(axis=0) > margin))[0]:
        n_hi += 1
        t = lows[int(best[i])]
        if len(t["det"]):
            dd = np.hypot(*(_to_spec(t, A) - spec[i]).T)
            found += int(dd.min() < 7.0 * math.sqrt(abs(np.linalg.det(A))))
    n_lo = 0
    for k, t in enumerate(lows):
        if not len(t["det"]):
            continue
        s = _to_spec(t, A)
        v = np.stack([_seen(o, Ai, s) for o in lows])
        n_lo += int(((v.argmax(axis=0) == k) & (v[k] > margin) & (_seen(first, Ai, s) > margin)).sum())
    return n_hi, found, n_lo


def _fast_path(m, reg, mags, target, first, px, shoot, detect, state, beam, info):
    """Returns (tiles, A, match, shoot_low, low geometry), or None when a check fails. info keeps the reasons."""
    x0, y0, x1, y1 = reg
    cw, ch = (x1 - x0) / 2, (y1 - y0) / 2
    need = 1.105 * max(cw, ch)                              # cell plus a few degrees of camera rotation
    cands = [v for v in mags if 0.5 * target.nominal <= v.nominal < target.nominal
             and px * target.nominal / v.nominal * (512 - 14) >= need]
    if not cands:
        info["why"] = "no suitable magnification"
        return None
    low = max(cands, key=lambda v: v.nominal)
    info["mag"] = float(low.nominal)

    first["geo"] = _geometry(first["img"])
    detect(first)
    if len(first["det"]) < 6:
        info["why"] = "too few particles in the centre frame for a check"
        return None

    def shoot_low(xy):
        t = shoot(xy)
        t["raw"] = t["img"]
        t["img"] = _resample(t["raw"], t["px"] / px)
        return t

    def cell_lit(t):
        """Lit share of the cell in the middle of the frame, and the radius of the lit area (m)."""
        dist, _, _ = _lit_distance(t["raw"])
        h, w = dist.shape
        a = int(min(0.5 * max(cw, ch) / t["px"], h / 2 - 1, w / 2 - 1))
        box = dist[h // 2 - a:h // 2 + a, w // 2 - a:w // 2 + a] > 0
        return float(box.mean()), math.sqrt(float((dist > 0).sum()) / math.pi) * t["px"]

    cells = [np.array([x0 + a * cw, y0 + b * ch]) for a, b in ((0.5, 0.5), (0.5, 1.5), (1.5, 1.5), (1.5, 0.5))]
    base = state["exposure"]
    r_goal = 0.5 * math.hypot(cw, ch) + 85e-9
    m.optics.magnification.value = low
    state["i0"] = float(m.optics.intensity)
    info["i0"] = round(state["i0"], 5)

    # widen the beam: directly where the column offers a beam diameter, else by the known intensity slope,
    # else by a measured intensity step
    tile, how = None, None
    factor = float(np.clip(2 * r_goal / beam["d0"], 1.0, 2.0))
    gain = max(float(beam["gain"]), 1.0)
    state["exposure"] = min(base * factor ** 2, 2.0) * gain
    try:
        bd = float(m.optics.beam_diameter)
        if math.isfinite(bd) and bd > 0:
            state["bd"] = bd
            m.optics.beam_diameter = bd * factor
            how = "beam_diameter"
            info["bd_um"] = [round(bd * 1e6, 3), round(bd * factor * 1e6, 3)]
    except Exception as e:
        print("beam diameter not usable: %s" % str(e)[:120])
        how = None
    if how:
        tile = shoot_low(cells[0])
        share, radius = cell_lit(tile)
        info["beam"] = [how, round(share, 3), round(radius * 1e9)]
    else:
        how = "intensity"
        i0 = state["i0"]
        trace = []
        share = 0.0
        di = max(r_goal - beam["r0"], 0.0) / beam["slope"]  # lower intensity value = wider beam
        if di < 0.03 and i0 - di > 0:
            m.optics.intensity = i0 - di
            tile = shoot_low(cells[0])
            share, r = cell_lit(tile)
            trace.append([round(i0 - di, 5), round(share, 3), round(r * 1e9)])
        if share < 0.96:                                    # the default does not fit: measure the slope
            m.optics.intensity = i0
            tile = shoot_low(cells[0])
            share, r0 = cell_lit(tile)
            trace.append([round(i0, 5), round(share, 3), round(r0 * 1e9)])
            if share < 0.96:
                i1 = i0 * 1.03
                m.optics.intensity = i1
                tile = shoot_low(cells[0])
                share, r1 = cell_lit(tile)
                trace.append([round(i1, 5), round(share, 3), round(r1 * 1e9)])
                if share < 0.96 and abs(r1 - r0) > 0.01 * r0:
                    i2 = i0 + (r_goal - r0) * (i1 - i0) / (r1 - r0)
                    if abs(i2 - i0) < 0.2 and 0 < i2 < 1:
                        m.optics.intensity = i2
                        tile = shoot_low(cells[0])
                        share, r2 = cell_lit(tile)
                        trace.append([round(i2, 5), round(share, 3), round(r2 * 1e9)])
        info["beam"] = [how, trace]
    print("beam widening: %s, cell lit %.3f, exposure %.2f s" % (info["beam"], share, state["exposure"]))
    if share < 0.96:
        info["why"] = "beam does not fill the cell"
        return None

    for cut in (gain if gain > 1.0 else 4.0, 4.0):          # first back to the plain dose, then lower
        raw = tile["raw"]
        if float((raw >= raw.max()).mean()) <= 0.005:
            break
        state["exposure"] /= cut
        print("saturated at low magnification: exposure -> %.3f s" % state["exposure"])
        tile = shoot_low(cells[0])
    info["exp"] = round(state["exposure"], 3)
    lows = [tile] + [shoot_low(c) for c in cells[1:]]

    geo = _geometry(np.median(np.stack([t["img"] for t in lows]), axis=0))
    for t in lows:
        t["geo"] = geo
        detect(t)
    info["sig_hi_lo"] = [round(float(first["sig"]), 5), round(float(np.median([t["sig"] for t in lows])), 5)]
    print("low magnification %s, pixel %.4f nm, lit %.3f, detections %s (centre frame %d), noise 80 kx / low %s"
          % (low.nominal, tile["px"] * 1e9, geo["lit"], [len(t["det"]) for t in lows], len(first["det"]),
             info["sig_hi_lo"]))
    A, match = _matrix_from_overlaps(lows, px, geo["safe"])
    if A is None:
        info["why"] = "overlap match weak %s" % match
        return None
    b, hits, rival = _register(first, lows, A)
    info["reg"] = [None if b is None else np.round(b, 1).tolist(), hits, rival]
    if b is None or hits < 6 or hits < rival + 3:
        info["why"] = "centre frame does not match"
        return None
    geo["centre"] = geo["centre"] + b
    n_hi, found, n_lo = _agreement(first, lows, A)
    info["hi_found_lo"] = [n_hi, found, n_lo]
    print("centre offset %s px (hits %d, rival %d); same area: %d particles at 80 kx, %d of them found, %d low-mag "
          "detections" % (np.round(b, 2).tolist(), hits, rival, n_hi, found, n_lo))
    good = (n_hi >= 6 and found >= 0.8 * n_hi and n_hi - n_lo <= max(1.0, 0.1 * n_hi)
            and n_lo - n_hi <= max(2.0, 0.12 * n_hi))
    if not good:
        info["why"] = "magnifications disagree"
        return None
    return lows + [first], A, match, shoot_low, geo


# ---------------------------------------------------------------- main
def run(microscope, region_nm=None, mag=80000, exposure=0.5, max_grid=9, sep_nm=20.0, z_min=4.5, edge_px=8.0,
        line_max=0.45, min_coverage=0.97, max_extra=10, fast=True, beam0_nm=1100.0, low_gain=2.0,
        lit_radius_nm=557.0, radius_per_intensity_um=26.0, **_ignored):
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
    state = {"frames": 0, "exposure": exposure, "bd": None, "i0": None}
    beam = {"d0": beam0_nm * 1e-9, "gain": low_gain, "r0": lit_radius_nm * 1e-9,
            "slope": radius_per_intensity_um * 1e-6}
    try:
        return _count(m, reg, mag, max_grid, sep_nm, z_min, edge_px, line_max, min_coverage, max_extra, fast,
                      beam, state, t0)
    finally:
        _reset_beam(m, state)
        try:
            m.optics.magnification.value = mag0
            m.specimen.stage.absolute_move(StagePosition(x=float(start[0]), y=float(start[1])))
        except Exception as e:
            print("restore failed:", e)


def _count(m, reg, mag, max_grid, sep_nm, z_min, edge, line_max, min_coverage, max_extra, fast, beam, state, t0):
    x0, y0, x1, y1 = reg
    W, H = x1 - x0, y1 - y0
    mags = [v for v in m.optics.magnification.available_values if "LM" != str(v.objective_lens_mode).split(".")[-1]]
    target = min(mags, key=lambda v: abs(v.nominal - mag))
    m.optics.magnification.value = target

    def shoot(xy):
        st = _goto(m, xy)
        img, p = _grab(m, state["exposure"])
        state["frames"] += 1
        return {"stage": st, "img": img, "px": p}

    # 1. first frame at the region centre, with a saturation check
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
    px = first["px"]
    h, w = first["img"].shape
    sep = sep_nm * 1e-9 / px
    exposure_hi = state["exposure"]

    def detect(t):
        valid = t["geo"]["valid"]
        r, t["sig"] = _median_residual(t["img"], valid)
        t["det"], t["lines"] = _peaks(r, t["sig"], valid, sep, line_max)

    field = (min(h, w) - 28) * px
    nx = int(np.clip(math.ceil(W / field - 1e-6), 1, max_grid))
    ny = int(np.clip(math.ceil(H / field - 1e-6), 1, max_grid))
    print("magnification %s, pixel %.4f nm, region %.0f x %.0f nm, 80 kx grid %d x %d, first frame mean %.1f, t %.1f s"
          % (target.nominal, px * 1e9, W * 1e9, H * 1e9, nx, ny, first["img"].mean(), time.time() - t0))

    # 2. fast path, checked against the first frame
    info = {"used": False}
    result = None
    if fast and nx * ny > 6:
        try:
            result = _fast_path(m, reg, mags, target, first, px, shoot, detect, state, beam, info)
        except Exception as e:
            info["why"] = "error: %s" % str(e)[:150]
            result = None
        info["frames"] = state["frames"]
        print("fast path %s: %s, t %.1f s" % ("accepted" if result else "rejected", info, time.time() - t0))

    if result is not None:
        info["used"] = True
        tiles, A, match, snap, geo = result
        how, grid = "tile overlaps (low mag)", [2, 2]
    else:
        # 3. all tiles at the cell centres at 80 kx
        _reset_beam(m, state)
        m.optics.magnification.value = target
        state["exposure"] = exposure_hi
        snap, grid = shoot, [nx, ny]
        cw, ch = W / nx, H / ny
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
            tiles.append(first)                             # even grid: the centre frame still adds overlap
        print("%d tiles imaged, %d frames, t %.1f s" % (len(tiles), state["frames"], time.time() - t0))
        stack = np.median(np.stack([t["img"] for t in tiles]), axis=0) if len(tiles) > 2 else first["img"]
        geo = _geometry(stack)
        for t in tiles:
            t["geo"] = geo
            detect(t)
        print("lit fraction %.3f, detections per frame %s, line pieces %s, t %.1f s"
              % (geo["lit"], [len(t["det"]) for t in tiles], [t["lines"] for t in tiles], time.time() - t0))
        A, match = _matrix_from_overlaps(tiles, px, geo["safe"])
        how = "tile overlaps"
        if A is None:
            print("overlap match too weak: measuring stage steps")
            ref = max(tiles, key=lambda t: len(t["det"]))
            A, how = _matrix_from_steps(shoot, ref, geo["dist"], px)
    Ai = np.linalg.inv(A)
    rot = math.degrees(math.atan2(A[1, 0], A[0, 0]))
    det = 1 if np.linalg.det(A) > 0 else -1
    print("matrix by %s: rotation %.2f deg, det sign %+d, A (nm/px) %s"
          % (how, rot, det, np.round(A * 1e9, 4).tolist()))

    # 4. coverage of the region; extra tiles only where a real gap is left
    n = 70
    g = (np.arange(n) + 0.5) / n
    G = np.array([(x0 + u * W, y0 + v * H) for u in g for v in g])
    covered = np.zeros(len(G), bool)
    for t in tiles:
        covered |= _seen(t, Ai, G) > edge
    first_coverage = float(covered.mean())
    rc = np.unravel_index(int(np.argmax(geo["safe"])), geo["safe"].shape)
    shift = A @ (np.array([rc[1], rc[0]], float) - geo["centre"])
    extra = 0
    while covered.mean() < min_coverage and extra < max_extra:
        gap = G[~covered]
        sub = gap[::max(1, len(gap) // 80)]
        cand = np.concatenate([sub, G[::23]]) - shift
        gain = np.array([(_seen({"stage": c, "geo": geo}, Ai, gap) > edge).sum() for c in cand])
        k = int(np.argmax(gain))
        if gain[k] < 0.003 * len(G):
            break
        t = snap(cand[k])
        t["geo"] = geo
        detect(t)
        tiles.append(t)
        covered |= _seen(t, Ai, G) > edge
        extra += 1
        print("extra tile %d: coverage %.3f, detections %d" % (extra, covered.mean(), len(t["det"])))
    coverage = float(covered.mean())

    # 5. each particle once: keep it in the tile that sees it best, then merge pairs across tiles
    rows = []
    for i, t in enumerate(tiles):
        q = t["det"]
        if not len(q):
            continue
        spec = _to_spec(t, A)
        own = _look(t["geo"]["safe"], q[:, :2])
        other = np.full(len(q), -1.0)
        for j, o in enumerate(tiles):
            if j != i:
                other = np.maximum(other, _seen(o, Ai, spec))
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
    return {"count": count, "fast": info, "frames": state["frames"], "seconds": round(seconds, 2),
            "raw_count": int(len(final)), "coverage": round(coverage, 4), "count_by_z_threshold": by_z,
            "calibration": how, "rotation_deg": round(rot, 3), "det_sign": det, "overlap_match": match,
            "particles_per_tile": per_tile, "lit_fraction": round(geo["lit"], 4), "grid": grid,
            "extra_tiles": extra, "tiles_imaged": len(tiles), "duplicates_removed": int(removed),
            "pixel_size_nm": px * 1e9, "matrix_nm_per_px": (A * 1e9).tolist(),
            "first_pass_coverage": first_coverage, "particle_contrast": P, "exposure_s": state["exposure"]}

```

## What happened

### seed 1: PASS in 11.1 s
check (ground truth): {"true": 222, "count": 214, "relative_error": 0.036036036036036036}
returned: {"count": 214, "fast": {"used": false, "mag": 50000.0, "i0": 0.45714, "beam": ["intensity", [["0.4481", "1.0", "663"]]], "exp": 2.074, "sig_hi_lo": [0.00132, 0.00088], "reg": [[-0.6, -1.2], 12, 2], "hi_found_lo": [10, 8, 8], "why": "magnifications disagree", "frames": 5}, "frames": 13, "seconds": 11.0, "raw_count": 214, "coverage": 1.0, "count_by_z_threshold": {"4.5": 214, "5.0": 206, "6.0": 199, "8.0": 188, "12.0": 158}, "calibration": "tile overlaps", "rotation_deg": 84.129, "det_sign": -1, "overlap_match": {"hits": 35, "rival": 19, "hits_xy": [19, 16], "expected_xy": [17, 12], "rms_px": 1.6

### seed 2: PASS in 4.8 s
check (ground truth): {"true": 210, "count": 203, "relative_error": 0.03333333333333333}
returned: {"count": 203, "fast": {"used": true, "mag": 50000.0, "i0": 0.45714, "beam": ["intensity", [["0.4481", "1.0", "664"]]], "exp": 2.074, "sig_hi_lo": [0.00125, 0.00084], "reg": [[-1.4, -1.7], 34, 5], "hi_found_lo": [23, 23, 24], "frames": 5}, "frames": 5, "seconds": 4.46, "raw_count": 203, "coverage": 1.0, "count_by_z_threshold": {"4.5": 206, "5.0": 203, "6.0": 202, "8.0": 202, "12.0": 198}, "calibration": "tile overlaps (low mag)", "rotation_deg": 83.812, "det_sign": -1, "overlap_match": {"hits": 31, "rival": 16, "hits_xy": [16, 13], "expected_xy": [17, 9], "rms_px": 1.01}, "particles_per_tile":

### seed 3: PASS in 4.1 s
check (ground truth): {"true": 252, "count": 234, "relative_error": 0.07142857142857142}
returned: {"count": 234, "fast": {"used": true, "mag": 50000.0, "i0": 0.45714, "beam": ["intensity", [["0.4481", "1.0", "664"]]], "exp": 2.074, "sig_hi_lo": [0.00137, 0.00086], "reg": [[-2.6, -2.0], 45, 5], "hi_found_lo": [30, 29, 28], "frames": 5}, "frames": 5, "seconds": 3.92, "raw_count": 234, "coverage": 1.0, "count_by_z_threshold": {"4.5": 234, "5.0": 231, "6.0": 216, "8.0": 189, "12.0": 108}, "calibration": "tile overlaps (low mag)", "rotation_deg": 83.811, "det_sign": -1, "overlap_match": {"hits": 45, "rival": 25, "hits_xy": [24, 20], "expected_xy": [21, 20], "rms_px": 0.86}, "particles_per_tile"

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 4.3 s

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


## Optimise the score

v006 passed every seed with score 0.9820. The best version that passes every seed is v006: score 0.9820 (mean 5.5 s over train
and holdout seeds). Score = success rate / (1 + mean run seconds / 300); run time is almost exactly camera frames x
~1-2.5 s. Write a version with a higher score: the same reliability with less run time (fewer frames, fewer
iterations). Do not trade reliability for speed: one failed seed in three costs about 0.3, a saved frame about 0.005.
The factory stops when a version no longer raises the best score by at least 0.005.

Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]