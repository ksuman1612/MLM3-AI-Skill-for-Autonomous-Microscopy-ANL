**Diagnosis**

- **Au seeds (train):** the pair method works, but both fits read slightly short (csum 0.988-0.996), leaving 10, -17 and 22 nm. Dividing D0 by csum would have given about 0, -5 and +13 nm on the same frames, so I now do that. The path still uses two frames.
- **MgO on lacey:** the rings are there, but the whole-frame spectrum is contaminated, probably by the cubes and hole edges. One fit was 180 nm off at rho 0.93, and the csum check correctly rejected the pairs. The "joint" and "single" fallbacks then used those same biased fits.
  - **Fix:** re-analyse the same frames in 49 overlapping 128 px tiles. Empty tiles are dropped, and only tiles that agree on one defocus are averaged.
- **SrTiO3:** all five positions were vacuum. The spectrum was flat, and the mean counts matched to about 3e-4 at equal defocus. The hole is therefore larger than the ±2.5 µm search.
  - **Fix:** after three vacuum positions, walk outward (6 to 96 µm) until the specimen appears, then bisect back to its thin edge.
- **Last-resort order:** two positions that agree, then the median of plausible pairs, then the joint tile fit, then a single frame. Only the first counts as verified.

I could not run this version. The tile thresholds and the SrTiO3 walk are untested, and SrTiO3 may have no usable rings even at its edge. The stage stays where focus was measured, which can be many µm from the start.

```python
"""TEM autofocus from Thon rings at two known, large defocus offsets (+S and -S).

The start defocus D0 is within about +-3 um, so at +S and -S (S = 5 um) the sign of the defocus is known and
the rings are well developed:  E+ = S + D0,  E- = S - D0  ->  D0 = (E+ - E-)/2.  csum = (E+ + E-)/(2S) = 1 is a
built-in check, and dividing by it removes a common scale error.

Fallbacks: (1) the same frames analysed in small tiles, keeping the tiles that agree on one defocus (strong objects
and holes spoil the whole-frame spectrum); (2) other stage positions; (3) a walk out of a large hole to its edge."""
import math
import time

import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Bring the objective lens to true focus from Thon-ring fits at two known defocus offsets.",
         "parameters": {"step_um": 5.0, "exposure_s": 0.2, "ht_kv": 300.0, "rho_min": 0.6, "rho_good": 0.8,
                        "csum_tol": 0.025, "max_d0_um": 3.6, "settle_s": 0.1, "max_frames": 28,
                        "max_time_s": 60.0}}

DF_STEP = 12.5e-9
DF_GRID = np.arange(0.3e-6, 11.0e-6, DF_STEP)      # |defocus| candidates (m)
PHASE = 0.07                                       # amplitude-contrast phase of the template (rad)
K_MIN, K_MAX = 0.15e9, 1.15e9                      # fit band (1/m)
TILE, HOP = 128, 64                                # tile analysis (px)


def _wavelength(kv):
    v = kv * 1e3
    return 12.2643e-10 / math.sqrt(v * (1.0 + 0.978476e-6 * v))


def _parabolic(curve, i):
    df = float(DF_GRID[i])
    if 0 < i < curve.size - 1:
        y0, y1, y2 = curve[i - 1], curve[i], curve[i + 1]
        c = y0 - 2 * y1 + y2
        if c < 0:
            df += float(np.clip(0.5 * (y0 - y2) / c, -1, 1)) * DF_STEP
    return df


def _square(data):
    a = np.asarray(data, dtype=float)
    n = min(a.shape[0], a.shape[1])
    r0, c0 = (a.shape[0] - n) // 2, (a.shape[1] - n) // 2
    return a[r0:r0 + n, c0:c0 + n], n


def _rings(n):
    """Mask without the axis lines, ring index and r^2 (in samples) of an n x n rfft2 spectrum."""
    ky = np.fft.fftfreq(n) * n
    kx = np.fft.rfftfreq(n) * n
    r2 = ky[:, None] ** 2 + kx[None, :] ** 2
    use = np.ones(r2.shape, dtype=bool)
    use[0, :] = False
    use[:, 0] = False
    return use, np.rint(np.sqrt(r2[use])).astype(int), r2[use]


def _templates(ks, k2s, w, dk, lam):
    """Background basis q, normalised detrended templates t, and the mask of well-sampled candidates."""
    x = 2 * (ks - ks[0]) / (ks[-1] - ks[0]) - 1
    q, _ = np.linalg.qr(w[:, None] * np.vander(x, 5))     # degree-4 background, weighted
    t = np.sin(math.pi * lam * DF_GRID[:, None] * k2s[None, :] + PHASE) ** 2 * w[None, :]
    t = t - (t @ q) @ q.T
    t = t / np.maximum(np.sqrt((t ** 2).sum(axis=1)), 1e-30)[:, None]
    ring_px = 1.0 / (2 * lam * DF_GRID * ks[-1]) / dk     # ring period at the band edge, in samples
    return q, t, ring_px >= 2.3


def _thon_fit(data, px, lam):
    """Whole-frame fit of |defocus|: df (m), rho (fit quality), flat (low/high power ratio)."""
    a, n = _square(data)
    med = float(np.median(a))
    sig = 1.4826 * float(np.median(np.abs(a - med)))
    if sig <= 0:
        sig = float(a.std())
    if sig > 0:
        a = np.clip(a, med - 5 * sig, med + 5 * sig)      # limits the weight of the gold particles
    a = a - a.mean()
    win = np.hanning(n)
    spec = np.abs(np.fft.rfft2(a * win[:, None] * win[None, :])) ** 2
    use, idx, r2 = _rings(n)
    nb = n // 2
    cnt = np.bincount(idx, minlength=nb + 1)[:nb].astype(float)
    p = np.bincount(idx, weights=spec[use], minlength=nb + 1)[:nb]
    k2 = np.bincount(idx, weights=r2, minlength=nb + 1)[:nb]
    ok = cnt > 0
    dk = 1.0 / (n * px)
    k2, p, cnt = k2[ok] / cnt[ok] * dk ** 2, p[ok] / cnt[ok], cnt[ok]
    k = np.sqrt(k2)
    nyq = 0.5 / px
    sel = (k >= max(K_MIN, 4 * dk)) & (k <= min(K_MAX, 0.72 * nyq)) & (p > 0)
    if int(sel.sum()) < 25:
        return {"df": float("nan"), "rho": 0.0, "flat": 1.0}
    low = (k >= K_MIN) & (k <= 0.35 * nyq)
    high = (k >= 0.85 * nyq) & (k <= nyq)
    flat = 1.0
    if low.any() and high.any():
        flat = float(p[low].mean() / max(p[high].mean(), 1e-30))
    w = np.sqrt(cnt[sel])
    q, t, sampled = _templates(k[sel], k2[sel], w, dk, lam)
    y = w * np.log(p[sel])
    y = y - q @ (q.T @ y)
    rho = np.where(sampled, (t @ y) / max(float(np.sqrt((y ** 2).sum())), 1e-30), 0.0)
    i = int(np.argmax(rho))
    return {"df": _parabolic(rho, i), "rho": float(rho[i]), "flat": flat}


def _tile_fit(data, px, lam, df_lo, df_hi):
    """Fit |defocus| from the small tiles that agree with each other. Empty tiles are dropped; tiles dominated by
    a strong object point to other values and are left out of the average."""
    out = {"df": float("nan"), "rho": 0.0, "n_film": 0, "n_in": 0, "curve": np.zeros(DF_GRID.size)}
    a, n = _square(data)
    if n < TILE:
        return out
    starts = range(0, n - TILE + 1, HOP)
    tiles = np.stack([a[i:i + TILE, j:j + TILE] for i in starts for j in starts])
    med = np.median(tiles, axis=(1, 2), keepdims=True)
    sig = 1.4826 * np.median(np.abs(tiles - med), axis=(1, 2), keepdims=True)
    sig = np.where(sig > 0, sig, tiles.std(axis=(1, 2), keepdims=True) + 1e-9)
    tiles = np.clip(tiles, med - 5 * sig, med + 5 * sig)
    tiles = tiles - tiles.mean(axis=(1, 2), keepdims=True)
    win = np.hanning(TILE)
    spec = np.abs(np.fft.rfft2(tiles * win[None, :, None] * win[None, None, :], axes=(1, 2))) ** 2

    use, idx, r2 = _rings(TILE)
    nb = TILE // 2
    cnt = np.bincount(idx, minlength=nb + 1)[:nb].astype(float)
    k2 = np.bincount(idx, weights=r2, minlength=nb + 1)[:nb]
    prof = np.stack([np.bincount(idx, weights=s[use], minlength=nb + 1)[:nb] for s in spec])
    ok = cnt > 0
    dk = 1.0 / (TILE * px)
    k2 = k2[ok] / cnt[ok] * dk ** 2
    prof = np.maximum(prof[:, ok] / cnt[ok][None, :], 1e-30)
    cnt = cnt[ok]
    k = np.sqrt(k2)
    nyq = 0.5 / px
    sel = (k >= max(K_MIN, 4 * dk)) & (k <= min(K_MAX, 0.72 * nyq))
    low = (k >= K_MIN) & (k <= 0.35 * nyq)
    high = (k >= 0.85 * nyq) & (k <= nyq)
    if int(sel.sum()) < 18 or not low.any() or not high.any():
        return out
    film = prof[:, low].mean(axis=1) / prof[:, high].mean(axis=1) > 1.3
    out["n_film"] = int(film.sum())
    if out["n_film"] < 3:
        return out

    w = np.sqrt(cnt[sel])
    q, t, sampled = _templates(k[sel], k2[sel], w, dk, lam)
    allowed = sampled & (DF_GRID >= df_lo) & (DF_GRID <= df_hi)
    if not allowed.any():
        return out
    y = np.log(prof[film][:, sel]) * w[None, :]
    y = y - (y @ q) @ q.T
    y = y / np.maximum(np.sqrt((y ** 2).sum(axis=1)), 1e-30)[:, None]
    rho_t = np.where(allowed[None, :], y @ t.T, 0.0)
    cons = (np.clip(rho_t, 0, None) ** 2).mean(axis=0)
    i0 = int(np.argmax(cons))
    inl = rho_t[:, i0] >= np.maximum(0.35, 0.8 * rho_t.max(axis=1))
    out["n_in"] = int(inl.sum())
    if out["n_in"] < 1:
        return out
    yc = y[inl].mean(axis=0)
    curve = (t @ yc) / max(float(np.sqrt((yc ** 2).sum())), 1e-30)
    curve = np.where(allowed, curve, 0.0)
    i = int(np.argmax(curve))
    out.update({"df": _parabolic(curve, i), "rho": float(curve[i]), "curve": curve})
    return out


def _joint_d0(frames, max_d0):
    """Late fallback: the D0 that explains all the tile curves together."""
    use = [f for f in frames if f.get("tile") is not None and f["tile"]["n_in"] >= 3]
    if len(use) < 2 or len({round(f["r"] * 1e9) for f in use}) < 2:
        return None
    d = np.arange(-max_d0, max_d0 + 5e-9, 10e-9)
    j = np.mean([np.interp(np.abs(d + f["r"]), DF_GRID, f["tile"]["curve"]) for f in use], axis=0)
    i = int(np.argmax(j))
    away = np.abs(d - d[i]) > 0.3e-6
    return float(d[i]), float(j[i]), float(j[away].max()) if away.any() else 0.0


def run(microscope, step_um=5.0, exposure_s=0.2, ht_kv=300.0, rho_min=0.6, rho_good=0.8, csum_tol=0.025,
        max_d0_um=3.6, settle_s=0.1, max_frames=28, max_time_s=60.0, **_ignored):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    lam = _wavelength(ht_kv)
    s = step_um * 1e-6
    max_d0 = max_d0_um * 1e-6
    d_start = float(foc.defocus)
    target = d_start                                      # written in `finally`, whatever happens
    frames, cands, notes = [], [], []
    st = {"d0": None, "method": "none", "verified": False, "csum": None, "stage0": None, "offset": (0.0, 0.0),
          "vac_ref": None}

    def budget():
        return len(frames) + 2 <= max_frames and time.time() - t0 < max_time_s

    def measure(r, expo):
        foc.defocus = float(d_start + r)
        if settle_s > 0:
            time.sleep(settle_s)
        img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, expo)
        px = float(img.metadata.binary_result.pixel_size.x)
        data = np.asarray(img.data)
        f = _thon_fit(data, px, lam)
        f.update({"r": float(r), "px": px, "data": data, "tile": None, "rate": float(data.mean()) / expo,
                  "offset": st["offset"]})
        frames.append(f)
        print("frame %d: at (%.1f, %.1f) um r=%+.1f um |df|=%.1f nm rho=%.3f flat=%.2f rate=%.0f/s t=%.1fs" % (
            len(frames), f["offset"][0], f["offset"][1], r * 1e6, f["df"] * 1e9, f["rho"], f["flat"], f["rate"],
            time.time() - t0))
        return f

    def tile(f):
        if f["tile"] is None:
            f["tile"] = _tile_fit(f["data"], f["px"], lam, max(s - max_d0, 0.8e-6), s + max_d0)
            print("  tiles r=%+.1f um: |df|=%.1f nm rho=%.3f film=%d agreeing=%d" % (
                f["r"] * 1e6, f["tile"]["df"] * 1e9, f["tile"]["rho"], f["tile"]["n_film"], f["tile"]["n_in"]))
        return f["tile"]

    def go(ox, oy):
        if st["stage0"] is None:
            p = m.specimen.stage.position
            st["stage0"] = (float(p.x), float(p.y))
        m.specimen.stage.absolute_move(StagePosition(x=st["stage0"][0] + ox * 1e-6, y=st["stage0"][1] + oy * 1e-6))
        st["offset"] = (ox, oy)

    def accept(d0, method, verified, csum=None):
        st.update({"d0": float(d0), "method": method, "verified": verified, "csum": csum})

    def visit(ox, oy, expo):
        """Measure at one stage position. Returns 'done', 'vacuum' or 'weak'."""
        if (ox, oy) != st["offset"]:
            go(ox, oy)
        fp = measure(+s, expo)
        if fp["rho"] < rho_min:
            tp = tile(fp)
            if tp["n_film"] < 3 and fp["flat"] < 1.3:
                if st["vac_ref"] is None:
                    st["vac_ref"] = fp["rate"]
                if abs(fp["rate"] / st["vac_ref"] - 1) < 0.01:
                    return "vacuum"
                return "weak"                             # no texture, but not the vacuum level: thick crystal
            if tp["n_in"] < 3 or tp["rho"] < 0.5:
                return "weak"
        fm = measure(-s, expo)

        # whole-frame pair
        glob = None
        g_rho = min(fp["rho"], fm["rho"])
        if g_rho >= rho_min:
            csum = (fp["df"] + fm["df"]) / (2 * s)
            d = 0.5 * (fp["df"] - fm["df"]) / csum
            print("pair: D0=%+.1f nm csum=%.4f min rho=%.3f" % (d * 1e9, csum, g_rho))
            if abs(csum - 1) <= csum_tol and abs(d) <= max_d0:
                glob = (d, csum)
                if g_rho >= rho_good:
                    accept(d, "pair", True, csum)
                    return "done"

        # the same two frames, tile by tile
        tp, tm = tile(fp), tile(fm)
        n_in, t_rho = min(tp["n_in"], tm["n_in"]), min(tp["rho"], tm["rho"])
        if n_in >= 3 and t_rho >= 0.5:
            csum = (tp["df"] + tm["df"]) / (2 * s)
            d = 0.5 * (tp["df"] - tm["df"]) / csum
            print("tile pair: D0=%+.1f nm csum=%.4f min rho=%.3f agreeing=%d" % (d * 1e9, csum, t_rho, n_in))
            notes.append("tile pair D0=%.0f csum=%.4f rho=%.2f n=%d" % (d * 1e9, csum, t_rho, n_in))
            if abs(d) <= max_d0:
                if n_in >= 4 and t_rho >= 0.7 and abs(csum - 1) <= csum_tol:
                    accept(d, "tile_pair", True, csum)
                    return "done"
                if glob is None and abs(csum - 1) <= 0.05:
                    for other in cands:
                        if abs(other[0] - d) < 50e-9:
                            accept(0.5 * (other[0] + d), "two_positions", True, csum)
                            return "done"
                    cands.append((d, csum))
        if glob is not None:
            accept(glob[0], "pair_low_rho", True, glob[1])
            return "done"
        return "weak"

    def walk(ux, uy, expo):
        """From inside a large hole: go out until the specimen appears, then bisect back to its thin edge."""
        lo, hi = 0.0, None
        for dist in (6.0, 12.0, 24.0, 48.0, 96.0):
            if not budget():
                return
            state = visit(ux * dist, uy * dist, expo)
            if state == "done":
                return
            if state != "vacuum":
                hi = dist
                break
            lo = dist
        if hi is None:
            notes.append("walk (%g, %g): only vacuum up to %.0f um" % (ux, uy, lo))
            return
        while hi - lo > 0.3 and budget():
            mid = 0.5 * (lo + hi)
            state = visit(ux * mid, uy * mid, expo)
            if state == "done":
                return
            if state == "vacuum":
                lo = mid
            else:
                hi = mid
        notes.append("walk (%g, %g): edge at %.1f-%.1f um, no usable rings" % (ux, uy, lo, hi))

    near = [(1.5, 0.5), (-1.0, 1.8), (-2.0, -2.0), (2.5, -2.0), (0.8, -3.0), (-3.2, 0.4)]
    expo2 = 2 * exposure_s
    try:
        try:
            states = [visit(0.0, 0.0, exposure_s)]
            for ox, oy in near:
                if st["d0"] is not None or not budget():
                    break
                if len(states) == 3 and all(q == "vacuum" for q in states):
                    print("three vacuum positions: large hole, walking out to its edge")
                    for ux, uy in ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)):
                        if st["d0"] is None and budget():
                            walk(ux, uy, expo2)
                    if st["d0"] is not None or not budget():
                        break
                states.append(visit(ox, oy, expo2))
        except Exception as exc:                          # keep what was measured so far
            notes.append("search stopped: %s" % str(exc)[:120])
            print(notes[-1])

        if st["d0"] is None and len(cands) >= 2:
            accept(float(np.median([c[0] for c in cands])), "median_of_pairs", False)
        if st["d0"] is None:
            joint = _joint_d0(frames, max_d0)
            if joint is not None:
                print("joint fit: D0=%+.1f nm score=%.3f second=%.3f" % (joint[0] * 1e9, joint[1], joint[2]))
                notes.append("joint D0=%.0f score=%.3f second=%.3f" % (joint[0] * 1e9, joint[1], joint[2]))
                if joint[1] > 0.3 and joint[2] < 0.85 * joint[1]:
                    accept(joint[0], "joint", False)
        if st["d0"] is None and cands:
            accept(min(cands, key=lambda c: abs(c[1] - 1))[0], "one_pair", False)
        if st["d0"] is None:
            for f in sorted(frames, key=lambda q: -q["rho"]):
                cand = math.copysign(1.0, f["r"]) * (f["df"] - abs(f["r"]))
                if f["rho"] >= rho_min and abs(cand) <= max_d0:
                    accept(cand, "single", False)
                    break

        if st["d0"] is not None:
            target = d_start - st["d0"]
        elif st["offset"] != (0.0, 0.0):
            go(0.0, 0.0)
    finally:
        foc.defocus = float(target)

    final = float(foc.defocus)
    print("done: method=%s verified=%s final readback=%.1f nm, %d frames, %.1f s" % (
        st["method"], st["verified"], final * 1e9, len(frames), time.time() - t0))
    return {
        "method": st["method"],
        "verified": st["verified"],
        "start_defocus_estimate_nm": None if st["d0"] is None else st["d0"] * 1e9,
        "final_defocus_readback_nm": final * 1e9,
        "start_defocus_readback_nm": d_start * 1e9,
        "n_frames": len(frames),
        "pair_csum": st["csum"],
        "stage_offset_um": list(st["offset"]),
        "notes": notes,
        "frames": [{"at_um": list(f["offset"]), "r_nm": round(f["r"] * 1e9), "df_nm": round(f["df"] * 1e9, 1)
                    if math.isfinite(f["df"]) else None, "rho": round(f["rho"], 3), "flat": round(f["flat"], 2),
                    "rate": round(f["rate"]),
                    "tile_df_nm": None if f["tile"] is None or not math.isfinite(f["tile"]["df"])
                    else round(f["tile"]["df"] * 1e9, 1),
                    "tile_rho": None if f["tile"] is None else round(f["tile"]["rho"], 3),
                    "tiles_film_in": None if f["tile"] is None else [f["tile"]["n_film"], f["tile"]["n_in"]]}
                   for f in frames],
        "elapsed_s": time.time() - t0,
    }
```