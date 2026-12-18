**Diagnosis**

- v006 is reliable, so only frame count is left to gain. Seeds 2 and 3 took 5 frames (about 4 s). Seed 1 took 13 frames (11 s), because the 80 kx cross-check rejected the 50 kx tiles on a sample of only 10 particles (8 found).
- **One wide frame:** a 1024 px frame at ~25 kx has the same ~2.4 nm pixel as the 512 px, 50 kx tiles that passed, and it covers the whole region. Detector and analysis pixel size are unchanged.
- **Beam:** it is widened through the intensity. In v006 the lit radius grew less than assumed, so I use a cautious slope. Exposure is scaled to keep roughly the same dose; the v006 timings show exposure adds no run time.
- **Mapping:** one frame cannot measure the camera rotation. The fast path uses the instrument value from earlier runs (83.9°, mirrored) and reports it as assumed. The region is centred in the frame, so this only affects its border. The skill recounts with other orientations and rejects the frame if the count moves by more than 12 %.
- **Other checks:** saturation, noise, lit coverage and the share of clear detections. If any fails, it runs the proven 80 kx tiling with measured mapping. The 2 x 2 path is removed.
- **Undercount:** all three seeds read 3-7 % low. Particles closer than the 20 nm separation merge, so I add the matching random-overlap correction. It would turn 214/203/234 into about 221/210/243 (truth 222/210/252).
- **Untested:** I could not run this here. The main unknowns are the time of a 1024 px frame and whether ~25 kx is available. Without a suitable magnification it uses the slower tiling.

```python
"""Count gold particles in a specimen region. Fast path: one 1024 px frame that holds the whole region, with a widened
beam, accepted only if its own quality checks pass. Otherwise: overlapping 512 px tiles at 80 kx."""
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
         "description": "Count the gold particles of a specimen region in one wide, quality-checked frame, or in "
                        "overlapping 80 kx tiles with a measured image-to-stage mapping when a check fails.",
         "parameters": {"region_nm": None, "mag": 80000, "exposure": 0.5, "max_grid": 9, "sep_nm": 20.0,
                        "z_min": 4.5, "edge_px": 8.0, "line_max": 0.45, "min_coverage": 0.97, "max_extra": 10,
                        "fast": True, "work_px_nm": 1.513, "max_px_nm": 2.8, "rotation_deg": 83.9, "det_sign": -1,
                        "lit_radius_nm": 557.0, "radius_per_intensity_um": 16.0, "ref_exposure": 2.074,
                        "ref_radius_nm": 702.0}}

EIGHT = np.ones((3, 3), int)


# ---------------------------------------------------------------- microscope helpers
def _grab(m, exposure, size=512):
    img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure)
    data = np.asarray(img.data).astype(np.float32)
    return data, float(img.metadata.binary_result.pixel_size.x)


def _goto(m, xy):
    m.specimen.stage.absolute_move(StagePosition(x=float(xy[0]), y=float(xy[1])))
    p = m.specimen.stage.position
    return np.array([float(p.x), float(p.y)])


def _reset_beam(m, state):
    """Undo the beam widening of the fast path."""
    if state.get("i0") is not None:
        try:
            m.optics.intensity = state["i0"]
        except Exception as e:
            print("intensity restore failed:", e)
        state["i0"] = None


# ---------------------------------------------------------------- image analysis
def _lit_distance(img):
    """Distance (px) of every pixel to the edge of the lit area or frame, the same with a guard at the beam edge,
    and the lit fraction."""
    s = ndi.gaussian_filter(img, 4)
    top = float(np.percentile(s[::2, ::2], 95))
    bright = s[s > 0.2 * top]
    level = float(np.median(bright)) if bright.size else top
    lit = ndi.binary_fill_holes(s > 0.5 * level)
    lab, n = ndi.label(lit)
    if n > 1:
        sizes = np.bincount(lab.ravel())
        sizes[0] = 0
        lit = lab == int(np.argmax(sizes))
    if lit.all():                                           # only the frame border counts
        h, w = lit.shape
        dr = np.minimum(np.arange(h) + 1, h - np.arange(h)).astype(float)
        dc = np.minimum(np.arange(w) + 1, w - np.arange(w)).astype(float)
        dist = np.minimum(dr[:, None], dc[None, :])
        return dist, dist, 1.0
    dist = ndi.distance_transform_edt(np.pad(lit, 1))[1:-1, 1:-1]
    beam = ndi.distance_transform_edt(lit)                  # distance to the beam edge only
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


def _region_grid(reg, n=70):
    x0, y0, x1, y1 = reg
    g = (np.arange(n) + 0.5) / n
    return np.array([(x0 + u * (x1 - x0), y0 + v * (y1 - y0)) for u in g for v in g])


def _unmerge(n, area, sep):
    """Randomly placed particles closer than sep are detected as one: n = N - N^2 pi sep^2 / (2 area). Returns N."""
    k = math.pi * sep ** 2 / (2.0 * area)
    if n <= 0 or 4 * k * n > 0.8:
        return float(n)
    return (1.0 - math.sqrt(1.0 - 4.0 * k * n)) / (2.0 * k)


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


# ---------------------------------------------------------------- fast path: the whole region in one 1024 px frame
def _orientation(px, rot_deg, det):
    c, s = math.cos(math.radians(rot_deg)), math.sin(math.radians(rot_deg))
    return px * np.array([[c, -s * det], [s, c * det]])


def _region_count(t, A, reg, G, edge, z_min):
    """Particles of one frame inside the region for the mapping A."""
    x0, y0, x1, y1 = reg
    cov = float((_seen(t, np.linalg.inv(A), G) > edge).mean())
    q = t["det"]
    out = {"n": 0, "cov": cov, "strong": 0, "P": 0.0, "by_z": {}}
    if not len(q):
        return out
    s = _to_spec(t, A)
    ok = ((s[:, 0] >= x0) & (s[:, 0] < x1) & (s[:, 1] >= y0) & (s[:, 1] < y1)
          & (_look(t["geo"]["safe"], q[:, :2]) > edge))
    c = q[ok, 2]
    z = c / t["sig"]
    clear = c[z > 8]
    out["P"] = float(np.median(clear)) if len(clear) >= 5 else 0.0
    keep = (z >= z_min) & (c >= 0.15 * out["P"])
    out["n"] = int(keep.sum())
    out["strong"] = int((keep & (z >= 6.0)).sum())
    out["by_z"] = {str(v): int((z >= v).sum()) for v in (4.5, 5.0, 6.0, 8.0, 12.0)}
    return out


def _single_frame(m, reg, mags, state, cfg, info, t0):
    """Image the whole region once. Returns the result dict, or None when a check fails (reason in info)."""
    x0, y0, x1, y1 = reg
    W, H = x1 - x0, y1 - y0
    mid = np.array([(x0 + x1) / 2, (y0 + y1) / 2])
    work, edge, size = cfg["work"], cfg["edge"], 1024
    G = _region_grid(reg)
    A = _orientation(work, cfg["rot"], cfg["det"])

    # highest magnification whose field still holds the (slightly rotated) region; same pixel as 50 kx at 512 px
    rel = np.abs((G - mid) @ np.linalg.inv(_orientation(1.0, cfg["rot"], cfg["det"])).T).max(axis=1)
    wide = None
    for goal in (0.985, 0.93):
        for v in sorted(mags, key=lambda q: -q.nominal):
            field = 1.513e-9 * 80000.0 / v.nominal * 512.0
            if field / size > cfg["max_px"]:
                break
            if float((rel < 0.97 * field / 2 - 12 * work).mean()) >= goal:
                wide = v
                break
        if wide is not None:
            break
    if wide is None:
        info["why"] = "no suitable magnification"
        info["mags"] = [float(v.nominal) for v in mags][:40]
        return None
    info["mag"] = float(wide.nominal)

    # beam: lower intensity value = wider beam; the exposure keeps the dose per area
    m.optics.magnification.value = wide
    i0 = float(m.optics.intensity)
    state["i0"] = i0
    r_need = 0.5 * math.hypot(W, H) + 200e-9
    di = max(r_need - cfg["r0"], 0.0) / cfg["slope"]
    if not 0 < i0 - di < 1 or di > 0.15:
        info["why"] = "beam setting out of range"
        return None
    m.optics.intensity = i0 - di
    state["exposure"] = cfg["ref_exposure"] * max((r_need / cfg["ref_radius"]) ** 2, 1.0)
    st = _goto(m, mid)

    log = []
    info["shots"] = log
    tile = None
    for attempt in range(3):
        try:
            raw, p = _grab(m, state["exposure"], size)
        except Exception as e:
            print("exposure %.2f s refused: %s" % (state["exposure"], str(e)[:120]))
            if state["exposure"] <= 2.0:
                raise
            state["exposure"] = 2.0
            continue
        state["frames"] += 1
        t_cam = time.time() - t0
        top = float(raw.max())
        sat = float((raw >= top).mean())
        rec = {"i": round(i0 - di, 5), "exp": round(state["exposure"], 3), "shape": list(raw.shape),
               "px_nm": round(p * 1e9, 4), "mean": round(float(raw.mean()), 1), "sat": round(sat, 5),
               "t_cam": round(t_cam, 2)}
        log.append(rec)
        print("wide frame: %s" % rec)
        if p > 1.05 * cfg["max_px"]:
            info["why"] = "pixel too coarse"
            return None
        if sat > 0.005:
            state["exposure"] /= 4.0
            continue
        t = {"stage": st, "img": _resample(raw, p / work), "px": p}
        t["geo"] = _geometry(t["img"])
        cov = float((_seen(t, np.linalg.inv(A), G) > edge).mean())
        rec["lit"], rec["cov"] = round(t["geo"]["lit"], 4), round(cov, 4)
        if cov < 0.97 and t["geo"]["lit"] < 0.985:          # beam still too small: use the measured radius
            r_now = math.sqrt(float((t["geo"]["dist"] > 0).sum()) / math.pi) * work
            rec["radius_nm"] = round(r_now * 1e9)
            if r_now < 1.05 * cfg["r0"]:
                info["why"] = "beam does not widen"
                return None
            di *= float(np.clip((r_need - cfg["r0"]) / (r_now - cfg["r0"]), 1.15, 2.5))
            if not 0 < i0 - di < 1 or di > 0.2:
                info["why"] = "beam setting out of range"
                return None
            m.optics.intensity = i0 - di
            state["exposure"] *= float(np.clip((r_need / r_now) ** 2, 1.0, 4.0))
            print("lit radius %.0f nm: intensity -> %.5f" % (r_now * 1e9, i0 - di))
            continue
        r, t["sig"] = _median_residual(t["img"], t["geo"]["valid"])
        rec["sig"] = round(float(t["sig"]), 5)
        if t["sig"] > 0.0018 and attempt == 0:              # too noisy for the weak particles
            state["exposure"] *= float(np.clip((t["sig"] / 0.0009) ** 2, 2.0, 8.0))
            print("noise %.5f: exposure -> %.2f s" % (t["sig"], state["exposure"]))
            continue
        t["det"], t["lines"] = _peaks(r, t["sig"], t["geo"]["valid"], cfg["sep"] / work, cfg["line_max"])
        tile = t
        break
    if tile is None:
        info["why"] = "no usable wide frame"
        return None

    res = _region_count(tile, A, reg, G, edge, cfg["z_min"])
    # the mapping is the instrument default here: the count must not depend on it
    variants = {"rot-5": (cfg["rot"] - 5, cfg["det"]), "rot+5": (cfg["rot"] + 5, cfg["det"]),
                "rot+90": (cfg["rot"] + 90, cfg["det"]), "mirror": (cfg["rot"], -cfg["det"])}
    base = res["n"] / max(res["cov"], 0.05)
    other = {}
    for name, (rot, det) in variants.items():
        q = _region_count(tile, _orientation(work, rot, det), reg, G, edge, cfg["z_min"])
        other[name] = round(q["n"] / max(q["cov"], 0.05), 1)
    spread = max(abs(v - base) for v in other.values()) / max(base, 1.0)
    share = res["strong"] / max(res["n"], 1)
    info.update({"n": res["n"], "cov": round(res["cov"], 4), "strong_share": round(share, 3), "by_z": res["by_z"],
                 "P": round(res["P"], 5), "variants": other, "spread": round(spread, 3), "lines": tile["lines"]})
    print("one frame: %d particles, coverage %.4f, share above 6 sigma %.3f, by z %s, other orientations %s, t %.1f s"
          % (res["n"], res["cov"], share, res["by_z"], other, time.time() - t0))
    if res["cov"] < 0.92:
        info["why"] = "region not covered"
    elif tile["sig"] > 0.0022:
        info["why"] = "too noisy"
    elif res["strong"] < 25 or share < 0.80:
        info["why"] = "detections too weak"
    elif spread > 0.12:
        info["why"] = "count depends on the mapping"
    else:
        res["A"], res["lit"], res["px"] = A, tile["geo"]["lit"], tile["px"]
        return res
    return None


# ---------------------------------------------------------------- main
def run(microscope, region_nm=None, mag=80000, exposure=0.5, max_grid=9, sep_nm=20.0, z_min=4.5, edge_px=8.0,
        line_max=0.45, min_coverage=0.97, max_extra=10, fast=True, work_px_nm=1.513, max_px_nm=2.8,
        rotation_deg=83.9, det_sign=-1, lit_radius_nm=557.0, radius_per_intensity_um=16.0, ref_exposure=2.074,
        ref_radius_nm=702.0, **_ignored):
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
    state = {"frames": 0, "exposure": exposure, "i0": None}
    cfg = {"work": work_px_nm * 1e-9, "max_px": max_px_nm * 1e-9, "rot": float(rotation_deg), "det": int(det_sign),
           "r0": lit_radius_nm * 1e-9, "slope": radius_per_intensity_um * 1e-6, "ref_exposure": float(ref_exposure),
           "ref_radius": ref_radius_nm * 1e-9, "sep": sep_nm * 1e-9, "edge": edge_px, "z_min": z_min,
           "line_max": line_max}
    info = {"used": False}
    try:
        mags = [v for v in m.optics.magnification.available_values
                if "LM" != str(v.objective_lens_mode).split(".")[-1]]
        res = None
        if fast:
            try:
                res = _single_frame(m, reg, mags, state, cfg, info, t0)
            except Exception as e:
                info["why"] = "error: %s" % str(e)[:150]
            info["frames"] = state["frames"]
            print("one-frame path %s: %s, t %.1f s" % ("accepted" if res else "rejected", info.get("why", "ok"),
                                                       time.time() - t0))
        if res is not None:
            info["used"] = True
            raw = res["n"] / max(res["cov"], 0.05)
            count = int(round(_unmerge(raw, (reg[2] - reg[0]) * (reg[3] - reg[1]), cfg["sep"])))
            seconds = time.time() - t0
            print("count %d (detected %d, coverage %.4f); %d frames, %.1f s"
                  % (count, res["n"], res["cov"], state["frames"], seconds))
            return {"count": count, "raw_count": res["n"], "frames": state["frames"], "seconds": round(seconds, 2),
                    "fast": info, "coverage": round(res["cov"], 4), "count_by_z_threshold": res["by_z"],
                    "calibration": "instrument default orientation (assumed, not measured in this run)",
                    "rotation_deg": cfg["rot"], "det_sign": cfg["det"], "tiles_imaged": 1,
                    "particles_per_tile": [res["n"]], "duplicates_removed": 0, "lit_fraction": round(res["lit"], 4),
                    "pixel_size_nm": res["px"] * 1e9, "analysis_pixel_nm": work_px_nm,
                    "matrix_nm_per_px": (res["A"] * 1e9).tolist(), "particle_contrast": res["P"],
                    "exposure_s": state["exposure"]}
        _reset_beam(m, state)
        state["exposure"] = exposure
        return _tiled(m, reg, mags, mag, max_grid, sep_nm, z_min, edge_px, line_max, min_coverage, max_extra,
                      state, info, t0)
    finally:
        _reset_beam(m, state)
        try:
            m.optics.magnification.value = mag0
            m.specimen.stage.absolute_move(StagePosition(x=float(start[0]), y=float(start[1])))
        except Exception as e:
            print("restore failed:", e)


def _tiled(m, reg, mags, mag, max_grid, sep_nm, z_min, edge, line_max, min_coverage, max_extra, state, info, t0):
    """Reliable path: overlapping 80 kx tiles, mapping measured from the overlaps."""
    x0, y0, x1, y1 = reg
    W, H = x1 - x0, y1 - y0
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

    def detect(t):
        valid = t["geo"]["valid"]
        r, t["sig"] = _median_residual(t["img"], valid)
        t["det"], t["lines"] = _peaks(r, t["sig"], valid, sep, line_max)

    field = (min(h, w) - 28) * px
    nx = int(np.clip(math.ceil(W / field - 1e-6), 1, max_grid))
    ny = int(np.clip(math.ceil(H / field - 1e-6), 1, max_grid))
    print("magnification %s, pixel %.4f nm, region %.0f x %.0f nm, grid %d x %d, first frame mean %.1f, t %.1f s"
          % (target.nominal, px * 1e9, W * 1e9, H * 1e9, nx, ny, first["img"].mean(), time.time() - t0))

    # 2. all tiles at the cell centres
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
        tiles.append(first)                                 # even grid: the centre frame still adds overlap
    print("%d tiles imaged, %d frames, t %.1f s" % (len(tiles), state["frames"], time.time() - t0))
    stack = np.median(np.stack([t["img"] for t in tiles]), axis=0) if len(tiles) > 2 else first["img"]
    geo = _geometry(stack)
    for t in tiles:
        t["geo"] = geo
        detect(t)
    print("lit fraction %.3f, detections per frame %s, line pieces %s, t %.1f s"
          % (geo["lit"], [len(t["det"]) for t in tiles], [t["lines"] for t in tiles], time.time() - t0))

    # 3. image-to-stage mapping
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
    G = _region_grid(reg)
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
        t = shoot(cand[k])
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
    count = int(round(_unmerge(len(final) / max(coverage, 0.05), W * H, sep_nm * 1e-9)))
    by_z = {str(z): int(len(merged(rows[rows[:, 3] >= z])[0])) for z in (4.5, 5.0, 6.0, 8.0, 12.0)}
    per_tile = [int((final[:, 4] == i).sum()) for i in range(len(tiles))]
    seconds = time.time() - t0
    print("kept per tile %s; count by z threshold %s; typical dark peak %.4f" % (per_tile, by_z, P))
    print("count %d (detected %d, coverage %.4f, first pass %.4f, duplicates merged %d); %d frames, %.1f s"
          % (count, len(final), coverage, first_coverage, removed, state["frames"], seconds))
    return {"count": count, "raw_count": int(len(final)), "frames": state["frames"], "seconds": round(seconds, 2),
            "fast": info, "coverage": round(coverage, 4), "count_by_z_threshold": by_z,
            "calibration": how, "rotation_deg": round(rot, 3), "det_sign": det, "overlap_match": match,
            "particles_per_tile": per_tile, "lit_fraction": round(geo["lit"], 4), "grid": [nx, ny],
            "extra_tiles": extra, "tiles_imaged": len(tiles), "duplicates_removed": int(removed),
            "pixel_size_nm": px * 1e9, "matrix_nm_per_px": (A * 1e9).tolist(),
            "first_pass_coverage": first_coverage, "particle_contrast": P, "exposure_s": state["exposure"]}
```