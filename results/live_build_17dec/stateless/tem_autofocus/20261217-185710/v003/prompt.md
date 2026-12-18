Repair the skill for the task `tem_autofocus`. This is iteration 3.

## Attempts so far

- v001: train 3/3, holdout 3/3, stress 3/9, mean final error 16.46, mean 1.8 s - stress 3/9
    change made: **Status:** this first version has not been run. It relies on the facts in your lessons, and I flag what needs checking below.
- v002: train 3/3, holdout 3/3, stress 2/9, mean final error 8.053, mean 2.1 s - stress 2/9
    change made: **Diagnosis**

## Best version so far (v001)

- v001: train 3/3, holdout 3/3, stress 3/9, mean final error 16.46, mean 1.8 s - stress 3/9
    change made: **Status:** this first version has not been run. It relies on the facts in your lessons, and I flag what needs checking below.

```python
"""TEM autofocus from Thon rings at two known, large defocus offsets (+S and -S).

The start defocus D0 is within about +-3 um, so at +S and -S (S = 5 um) the sign of the defocus is known and
the rings are well developed:  E+ = S + D0,  E- = S - D0  ->  D0 = (E+ - E-)/2.  A bias common to both frames
cancels, and (E+ + E-)/(2S) = 1 is a built-in check of the fits and of the length scale."""
import math
import time

import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Bring the objective lens to true focus from Thon-ring fits at two known defocus offsets.",
         "parameters": {"step_um": 5.0, "exposure_s": 0.2, "ht_kv": 300.0, "rho_min": 0.6,
                        "csum_tol": 0.025, "max_d0_um": 3.6, "settle_s": 0.1}}

DF_GRID = np.arange(0.3e-6, 11.0e-6, 12.5e-9)      # |defocus| candidates (m)
PHASE = 0.07                                       # amplitude-contrast phase of the template (rad)
K_MIN, K_MAX = 0.15e9, 1.15e9                      # fit band (1/m)


def _wavelength(kv):
    v = kv * 1e3
    return 12.2643e-10 / math.sqrt(v * (1.0 + 0.978476e-6 * v))


def _radial_spectrum(data, px):
    """Radially averaged power spectrum: k^2 (1/m^2), mean power, number of samples, per 1-px ring."""
    a = np.asarray(data, dtype=float)
    n = min(a.shape[0], a.shape[1])
    r0, c0 = (a.shape[0] - n) // 2, (a.shape[1] - n) // 2
    a = a[r0:r0 + n, c0:c0 + n]
    med = float(np.median(a))
    sig = 1.4826 * float(np.median(np.abs(a - med)))
    if sig <= 0:
        sig = float(a.std())
    if sig > 0:
        a = np.clip(a, med - 5 * sig, med + 5 * sig)      # limits the weight of the gold particles
    a = a - a.mean()
    w = np.hanning(n)
    p = np.abs(np.fft.rfft2(a * w[:, None] * w[None, :])) ** 2
    ky = np.fft.fftfreq(n) * n
    kx = np.fft.rfftfreq(n) * n
    r2 = ky[:, None] ** 2 + kx[None, :] ** 2
    use = np.ones(p.shape, dtype=bool)
    use[0, :] = False                                     # axis lines: edge and read-out artefacts
    use[:, 0] = False
    idx = np.rint(np.sqrt(r2[use])).astype(int)
    nb = n // 2
    cnt = np.bincount(idx, minlength=nb + 1)[:nb].astype(float)
    pw = np.bincount(idx, weights=p[use], minlength=nb + 1)[:nb]
    k2 = np.bincount(idx, weights=r2[use], minlength=nb + 1)[:nb]
    ok = cnt > 0
    dk = 1.0 / (n * px)
    return k2[ok] / cnt[ok] * dk ** 2, pw[ok] / cnt[ok], cnt[ok], dk


def _thon_fit(data, px, lam):
    """Fit |defocus|. Returns a dict with df (m), rho (fit quality), flat (low/high power ratio), curve."""
    k2, p, cnt, dk = _radial_spectrum(data, px)
    k = np.sqrt(k2)
    nyq = 0.5 / px
    k_hi = min(K_MAX, 0.72 * nyq)
    sel = (k >= max(K_MIN, 4 * dk)) & (k <= k_hi) & (p > 0)
    bad = {"df": float("nan"), "rho": 0.0, "flat": 1.0, "curve": np.zeros(DF_GRID.size)}
    if int(sel.sum()) < 25:
        return bad
    low = (k >= K_MIN) & (k <= 0.35 * nyq)
    high = (k >= 0.85 * nyq) & (k <= nyq)
    flat = 1.0
    if low.any() and high.any():
        flat = float(p[low].mean() / max(p[high].mean(), 1e-30))

    ks, k2s = k[sel], k2[sel]
    w = np.sqrt(cnt[sel])
    x = 2 * (ks - ks[0]) / (ks[-1] - ks[0]) - 1
    q, _ = np.linalg.qr(w[:, None] * np.vander(x, 5))     # degree-4 background, weighted
    y = w * np.log(p[sel])
    y = y - q @ (q.T @ y)
    t = np.sin(math.pi * lam * DF_GRID[:, None] * k2s[None, :] + PHASE) ** 2 * w[None, :]
    t = t - (t @ q) @ q.T
    den = np.sqrt((t ** 2).sum(axis=1)) * math.sqrt(float((y ** 2).sum()))
    rho = (t @ y) / np.maximum(den, 1e-30)
    ring_px = 1.0 / (2 * lam * DF_GRID * ks[-1]) / dk     # ring period at the band edge, in samples
    rho = np.where(ring_px >= 2.3, rho, 0.0)

    i = int(np.argmax(rho))
    df = float(DF_GRID[i])
    if 0 < i < rho.size - 1:
        y0, y1, y2 = rho[i - 1], rho[i], rho[i + 1]
        c = y0 - 2 * y1 + y2
        if c < 0:
            shift = 0.5 * (y0 - y2) / c
            df += float(np.clip(shift, -1, 1)) * float(DF_GRID[1] - DF_GRID[0])
    return {"df": df, "rho": float(rho[i]), "flat": flat, "curve": rho}


def _joint_d0(frames, max_d0):
    """Last resort: the D0 that explains all the frames together."""
    use = [f for f in frames if not f["vacuum"]]
    if len(use) < 2 or len({round(f["r"] * 1e9) for f in use}) < 2:
        return None
    d = np.arange(-max_d0, max_d0 + 5e-9, 10e-9)
    j = np.mean([np.interp(np.abs(d + f["r"]), DF_GRID, f["curve"]) for f in use], axis=0)
    i = int(np.argmax(j))
    away = np.abs(d - d[i]) > 0.3e-6
    second = float(j[away].max()) if away.any() else 0.0
    return float(d[i]), float(j[i]), second


def run(microscope, step_um=5.0, exposure_s=0.2, ht_kv=300.0, rho_min=0.6, csum_tol=0.025,
        max_d0_um=3.6, settle_s=0.1, **_ignored):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    lam = _wavelength(ht_kv)
    max_d0 = max_d0_um * 1e-6
    d_start = float(foc.defocus)
    target = d_start                                      # written in `finally`, whatever happens
    frames, pairs, notes = [], [], []
    stage0 = None
    moved = False
    d0, method, verified = None, "none", False

    def measure(r, expo):
        foc.defocus = float(d_start + r)
        if settle_s > 0:
            time.sleep(settle_s)
        img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, expo)
        px = float(img.metadata.binary_result.pixel_size.x)
        f = _thon_fit(img.data, px, lam)
        f["r"] = float(r)
        f["mean"] = float(np.mean(img.data))
        f["vacuum"] = bool(f["rho"] < 0.4 and f["flat"] < 1.3)
        frames.append(f)
        print("frame %d: r=%+.2f um |df|=%.1f nm rho=%.3f flat=%.2f mean=%.1f px=%.4f nm vacuum=%s t=%.1fs" % (
            len(frames), r * 1e6, f["df"] * 1e9, f["rho"], f["flat"], f["mean"], px * 1e9, f["vacuum"],
            time.time() - t0))
        return f

    # (stage offset x, y in um; factor on the defocus step; factor on the exposure)
    attempts = [(0.0, 0.0, 1.0, 1.0), (1.5, 0.5, 1.0, 2.0), (-1.0, 1.8, 1.2, 2.0),
                (-2.0, -2.0, 1.0, 2.5), (2.5, -2.0, 1.2, 2.5)]
    try:
        for n_try, (ox, oy, fs, fe) in enumerate(attempts):
            if n_try > 0:
                if stage0 is None:
                    p = m.specimen.stage.position
                    stage0 = (float(p.x), float(p.y))
                m.specimen.stage.absolute_move(StagePosition(x=stage0[0] + ox * 1e-6, y=stage0[1] + oy * 1e-6))
                moved = True
                print("stage moved by (%.1f, %.1f) um from the start" % (ox, oy))
            s = step_um * 1e-6 * fs
            expo = exposure_s * fe
            fp = measure(+s, expo)
            if fp["vacuum"]:
                notes.append("try %d: vacuum" % n_try)
                continue
            fm = measure(-s, expo)
            if fp["rho"] < rho_min or fm["rho"] < rho_min:
                notes.append("try %d: weak rings (%.2f, %.2f)" % (n_try, fp["rho"], fm["rho"]))
                continue

            csum = (fp["df"] + fm["df"]) / (2 * s)
            d_pair = 0.5 * (fp["df"] - fm["df"])
            d_scaled = d_pair / csum
            pairs.append({"csum": csum, "d0": d_pair, "d0_scaled": d_scaled, "s": s})
            print("pair: D0=%+.1f nm csum=%.4f pair bias=%+.1f nm" % (
                d_pair * 1e9, csum, (csum - 1) * s * 1e9))
            if abs(csum - 1) <= csum_tol and abs(d_pair) <= max_d0:
                d0, method, verified = d_pair, "pair", True
                break
            notes.append("try %d: pair rejected, csum=%.4f D0=%.0f nm" % (n_try, csum, d_pair * 1e9))

            # The same scale error in two independent pairs is a wrong wavelength or pixel size: correct it.
            for other in pairs[:-1]:
                if (abs(other["csum"] - csum) < 0.015 and abs(other["d0_scaled"] - d_scaled) < 60e-9
                        and 0.6 < csum < 1.6 and abs(d_scaled) <= max_d0):
                    d0 = 0.5 * (other["d0_scaled"] + d_scaled)
                    method, verified = "scaled_pairs", True
                    break
            if d0 is not None:
                break

        if d0 is None:
            joint = _joint_d0(frames, max_d0)
            if joint is not None:
                print("joint fit: D0=%+.1f nm score=%.3f second=%.3f" % (joint[0] * 1e9, joint[1], joint[2]))
                notes.append("joint D0=%.0f nm score=%.3f second=%.3f" % (joint[0] * 1e9, joint[1], joint[2]))
                if joint[1] > 0.3 and joint[2] < 0.8 * joint[1]:
                    d0, method = joint[0], "joint"
        if d0 is None:
            for f in sorted(frames, key=lambda q: -q["rho"]):
                cand = math.copysign(1.0, f["r"]) * (f["df"] - abs(f["r"]))
                if f["rho"] >= rho_min and abs(cand) <= max_d0:
                    d0, method = cand, "single"
                    break

        if d0 is not None:
            target = d_start - d0
        elif moved:
            m.specimen.stage.absolute_move(StagePosition(x=stage0[0], y=stage0[1]))
            moved = False
    finally:
        foc.defocus = float(target)

    final = float(foc.defocus)
    last = pairs[-1] if pairs else None
    print("done: method=%s verified=%s final readback=%.1f nm, %d frames, %.1f s" % (
        method, verified, final * 1e9, len(frames), time.time() - t0))
    return {
        "method": method,
        "verified": verified,
        "start_defocus_estimate_nm": None if d0 is None else d0 * 1e9,
        "final_defocus_readback_nm": final * 1e9,
        "start_defocus_readback_nm": d_start * 1e9,
        "n_frames": len(frames),
        "frames": [{"offset_nm": f["r"] * 1e9, "abs_df_nm": f["df"] * 1e9, "rho": f["rho"],
                    "flat": f["flat"], "mean_counts": f["mean"], "vacuum": f["vacuum"]} for f in frames],
        "pair_csum": None if last is None else last["csum"],
        "pair_bias_nm": None if last is None else (last["csum"] - 1) * last["s"] * 1e9,
        "stage_moved": moved,
        "notes": notes,
        "elapsed_s": time.time() - t0,
    }

```

## The version just tested (v002)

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

## What happened

### seed 1: PASS in 2.1 s
check (ground truth): {"defocus_nm": -2.24642910967719}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 868.646111345066, "final_defocus_readback_nm": -868.6461113450658, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 0.989608486225136, "stage_offset_um": [0.0, 0.0], "notes": [], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 5807.7, "rho": 0.953, "flat": 9.87, "rate": 63250, "tile_df_nm": null, "tile_rho": null, "tiles_film_in": null}, {"at_um": [0.0, 0.0], "r_nm": -5000, "df_nm": 4088.4, "rho": 0.943, "flat": 9.1, "rate": 53225, "tile_df_nm": null, "tile_rho": null, "tiles_film_in": null}], "elapsed_s": 2

### seed 2: PASS in 2.2 s
check (ground truth): {"defocus_nm": 3.709248960318282}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": -2539.2621589220444, "final_defocus_readback_nm": 2539.2621589220444, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 0.9944899161596193, "stage_offset_um": [0.0, 0.0], "notes": [], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 2447.2, "rho": 0.925, "flat": 6.34, "rate": 59515, "tile_df_nm": null, "tile_rho": null, "tiles_film_in": null}, {"at_um": [0.0, 0.0], "r_nm": -5000, "df_nm": 7497.7, "rho": 0.935, "flat": 9.78, "rate": 50334, "tile_df_nm": null, "tile_rho": null, "tiles_film_in": null}], "elapsed_

### seed 3: PASS in 1.9 s
check (ground truth): {"defocus_nm": 18.204175708933107}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 2491.002756581323, "final_defocus_readback_nm": -2491.002756581323, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 0.996030821990125, "stage_offset_um": [0.0, 0.0], "notes": [], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 7461.3, "rho": 0.946, "flat": 10.87, "rate": 65169, "tile_df_nm": null, "tile_rho": null, "tiles_film_in": null}, {"at_um": [0.0, 0.0], "r_nm": -5000, "df_nm": 2499.0, "rho": 0.903, "flat": 7.21, "rate": 54675, "tile_df_nm": null, "tile_rho": null, "tiles_film_in": null}], "elapsed_s"

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 2.2 s

### stress cases (harder starts): 2/9 passed; the failures:

### seed 2 (stress case {"seed": 2, "specimen": "hole"}): FAIL in 2.8 s
check (ground truth): {"defocus_nm": 86.82148701404682}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": -2817.422926656203, "final_defocus_readback_nm": 636.5190664609711, "start_defocus_readback_nm": -2180.903860195232, "n_frames": 3, "pair_csum": 0.984523516109407, "stage_offset_um": [1.5, 0.5], "notes": [], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 6860.8, "rho": 0.212, "flat": 1.0, "rate": 59434, "tile_df_nm": null, "tile_rho": 0.0, "tiles_film_in": [0, 0]}, {"at_um": [1.5, 0.5], "r_nm": 5000, "df_nm": 2148.8, "rho": 0.866, "flat": 5.35, "rate": 59353, "tile_df_nm": null, "tile_rho": null, "tiles_film_in": null},
log (skill's prints, tail):
```
frame 1: at (0.0, 0.0) um r=+5.0 um |df|=6860.8 nm rho=0.212 flat=1.00 rate=59434/s t=0.7s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 2: at (1.5, 0.5) um r=+5.0 um |df|=2148.8 nm rho=0.866 flat=5.35 rate=59353/s t=1.8s
frame 3: at (1.5, 0.5) um r=-5.0 um |df|=7696.4 nm rho=0.935 flat=11.04 rate=50205/s t=2.6s
pair: D0=-2817.4 nm csum=0.9845 min rho=0.866
done: method=pair verified=True final readback=636.5 nm, 3 frames, 2.8 s
```
microscope calls: 11 total, 3 frames; most used: set m.optics.focusing.tem.defocus x4 (0.56s), call m.acquisition.acquire_camera_image x3 (1.56s), get m.optics.focusing.tem.defocus x2 (0.09s), get m.specimen.stage.position x1 (0.05s), call m.specimen.stage.absolute_move x1 (0.12s)
last calls:
```
get  m.optics.focusing.tem.defocus  [0.05s]
set  m.optics.focusing.tem.defocus = 2.8190961398047676e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.2)  [0.46s]
get  m.specimen.stage.position  [0.05s]
call m.specimen.stage.absolute_move(StagePosition(x=5.8292044e-06, y=-2.2592)  [0.12s]
set  m.optics.focusing.tem.defocus = 2.8190961398047676e-06  [0.18s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.56s]
set  m.optics.focusing.tem.defocus = -7.180903860195232e-06  [0.13s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.55s]
set  m.optics.focusing.tem.defocus = 6.365190664609711e-07  [0.16s]
get  m.optics.focusing.tem.defocus  [0.04s]
```

### seed 1 (stress case {"seed": 1, "specimen": "MgO_cubes_on_lacey"}): FAIL in 8.9 s
check (ground truth): {"defocus_nm": -475.55642508009714}
returned: {"method": "joint", "verified": false, "start_defocus_estimate_nm": 1329.999999999953, "final_defocus_readback_nm": -1817.937300142014, "start_defocus_readback_nm": -487.937300142061, "n_frames": 10, "pair_csum": null, "stage_offset_um": [-3.2, 0.4], "notes": ["tile pair D0=-423 csum=0.6588 rho=0.61 n=8", "tile pair D0=1230 csum=1.0337 rho=0.67 n=16", "tile pair D0=-757 csum=0.6690 rho=0.79 n=8", "joint D0=1330 score=0.557 second=0.428"], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 3583.4, "rho": 0.181, "flat": 1.01, "rate": 63322, "tile_df_nm": null, "tile_rho": 0.0, "tiles_film_i
log (skill's prints, tail):
```
frame 1: at (0.0, 0.0) um r=+5.0 um |df|=3583.4 nm rho=0.181 flat=1.01 rate=63322/s t=0.7s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 2: at (1.5, 0.5) um r=+5.0 um |df|=9241.2 nm rho=0.160 flat=1.04 rate=63315/s t=1.5s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 3: at (-1.0, 1.8) um r=+5.0 um |df|=8472.0 nm rho=0.340 flat=1.60 rate=64230/s t=2.4s
  tiles r=+5.0 um: |df|=3015.3 nm rho=0.612 film=11 agreeing=8
frame 4: at (-1.0, 1.8) um r=-5.0 um |df|=3772.3 nm rho=0.336 flat=2.06 rate=53479/s t=3.1s
  tiles r=-5.0 um: |df|=3573.2 nm rho=0.786 film=12 agreeing=8
tile pair: D0=-423.4 nm csum=0.6588 min rho=0.612 agreeing=8
frame 5: at (-2.0, -2.0) um r=+5.0 um |df|=6433.5 nm rho=0.760 flat=13.60 rate=63786/s t=4.1s
frame 6: at (-2.0, -2.0) um r=-5.0 um |df|=3903.4 nm rho=0.795 flat=11.52 rate=53337/s t=4.8s
pair: D0=+1223.8 nm csum=1.0337 min rho=0.760
  tiles r=+5.0 um: |df|=6440.1 nm rho=0.669 film=22 agreeing=16
  tiles r=-5.0 um: |df|=3896.6 nm rho=0.863 film=21 agreeing=17
tile pair: D0=+1230.3 nm csum=1.0337 min rho=0.669 agreeing=16
frame 7: at (2.5, -2.0) um r=+5.0 um |df|=4526.8 nm rho=0.294 flat=1.04 rate=63322/s t=5.7s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=1 agreeing=0
frame 8: at (0.8, -3.0) um r=+5.0 um |df|=2725.1 nm rho=0.671 flat=5.72 rate=64409/s t=6.7s
frame 9: at (0.8, -3.0) um r=-5.0 um |df|=3859.7 nm rho=0.671 flat=5.04 rate=53672/s t=7.5s
pair: D0=-861.6 nm csum=0.6585 min rho=0.671
  tiles r=+5.0 um: |df|=2838.4 nm rho=0.792 film=16 agreeing=8
  tiles r=-5.0 um: |df|=3851.2 nm rho=0.890 film=16 agreeing=10
tile pair: D0=-757.0 nm csum=0.6690 min rho=0.792 agreeing=8
frame 10: at (-3.2, 0.4) um r=+5.0 um |df|=4418.1 nm rho=0.301 flat=1.03 rate=63313/s t=8.7s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
joint fit: D0=+1330.0 nm score=0.557 second=0.428
done: method=joint verified=False final readback=-1817.9 nm, 10 frames, 8.9 s
```
microscope calls: 30 total, 10 frames; most used: set m.optics.focusing.tem.defocus x11 (1.09s), call m.acquisition.acquire_camera_image x10 (5.56s), call m.specimen.stage.absolute_move x6 (0.59s), get m.optics.focusing.tem.defocus x2 (0.07s), get m.specimen.stage.position x1 (0.05s)
last calls:
```
set  m.optics.focusing.tem.defocus = -5.487937300142061e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.53s]
call m.specimen.stage.absolute_move(StagePosition(x=2.5639374e-06, y=-1.8245)  [0.10s]
set  m.optics.focusing.tem.defocus = 4.512062699857938e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.50s]
call m.specimen.stage.absolute_move(StagePosition(x=8.6393744e-07, y=-1.1824)  [0.11s]
set  m.optics.focusing.tem.defocus = 4.512062699857938e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.60s]
set  m.optics.focusing.tem.defocus = -5.487937300142061e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.64s]
call m.specimen.stage.absolute_move(StagePosition(x=-3.1360626e-06, y=2.2175)  [0.09s]
set  m.optics.focusing.tem.defocus = 4.512062699857938e-06  [0.12s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.72s]
set  m.optics.focusing.tem.defocus = -1.817937300142014e-06  [0.11s]
get  m.optics.focusing.tem.defocus  [0.05s]
```

### seed 2 (stress case {"seed": 2, "specimen": "MgO_cubes_on_lacey"}): FAIL in 9.2 s
check (ground truth): {"defocus_nm": -335.60943121824954}
returned: {"method": "joint", "verified": false, "start_defocus_estimate_nm": -2200.000000000013, "final_defocus_readback_nm": 214.0662295615896, "start_defocus_readback_nm": -1985.9337704384236, "n_frames": 11, "pair_csum": null, "stage_offset_um": [-3.2, 0.4], "notes": ["tile pair D0=1235 csum=0.4302 rho=0.76 n=4", "tile pair D0=1331 csum=0.4377 rho=0.68 n=4", "tile pair D0=1301 csum=0.4434 rho=0.67 n=4", "tile pair D0=1059 csum=0.4444 rho=0.78 n=16", "joint D0=-2200 score=0.596 second=0.452"], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 3704.5, "rho": 0.512, "flat": 2.79, "rate": 59729, "
log (skill's prints, tail):
```
frame 1: at (0.0, 0.0) um r=+5.0 um |df|=3704.5 nm rho=0.512 flat=2.79 rate=59729/s t=0.7s
  tiles r=+5.0 um: |df|=2682.3 nm rho=0.893 film=12 agreeing=4
frame 2: at (0.0, 0.0) um r=-5.0 um |df|=3899.2 nm rho=0.642 flat=4.10 rate=50917/s t=1.5s
  tiles r=-5.0 um: |df|=1619.5 nm rho=0.760 film=14 agreeing=10
tile pair: D0=+1235.3 nm csum=0.4302 min rho=0.760 agreeing=4
frame 3: at (1.5, 0.5) um r=+5.0 um |df|=9416.1 nm rho=0.268 flat=1.07 rate=59618/s t=2.3s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=2 agreeing=0
frame 4: at (-1.0, 1.8) um r=+5.0 um |df|=2375.6 nm rho=0.153 flat=1.04 rate=59697/s t=3.2s
  tiles r=+5.0 um: |df|=2771.4 nm rho=0.907 film=6 agreeing=4
frame 5: at (-1.0, 1.8) um r=-5.0 um |df|=6899.6 nm rho=0.424 flat=1.14 rate=50750/s t=3.9s
  tiles r=-5.0 um: |df|=1605.9 nm rho=0.680 film=6 agreeing=5
tile pair: D0=+1331.2 nm csum=0.4377 min rho=0.680 agreeing=4
frame 6: at (-2.0, -2.0) um r=+5.0 um |df|=10662.0 nm rho=0.233 flat=1.04 rate=59614/s t=4.8s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=2 agreeing=0
frame 7: at (2.5, -2.0) um r=+5.0 um |df|=7050.4 nm rho=0.294 flat=1.05 rate=59688/s t=5.7s
  tiles r=+5.0 um: |df|=2794.1 nm rho=0.775 film=5 agreeing=4
frame 8: at (2.5, -2.0) um r=-5.0 um |df|=7114.2 nm rho=0.243 flat=1.11 rate=50734/s t=6.5s
  tiles r=-5.0 um: |df|=1640.0 nm rho=0.668 film=5 agreeing=4
tile pair: D0=+1301.4 nm csum=0.4434 min rho=0.668 agreeing=4
frame 9: at (0.8, -3.0) um r=+5.0 um |df|=1150.1 nm rho=0.133 flat=1.04 rate=59612/s t=7.2s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 10: at (-3.2, 0.4) um r=+5.0 um |df|=2680.5 nm rho=0.716 flat=7.41 rate=59778/s t=8.2s
frame 11: at (-3.2, 0.4) um r=-5.0 um |df|=1820.9 nm rho=0.711 flat=14.83 rate=50921/s t=9.0s
pair: D0=+954.9 nm csum=0.4501 min rho=0.711
  tiles r=+5.0 um: |df|=2692.9 nm rho=0.942 film=27 agreeing=16
  tiles r=-5.0 um: |df|=1751.3 nm rho=0.780 film=27 agreeing=23
tile pair: D0=+1059.4 nm csum=0.4444 min rho=0.780 agreeing=16
joint fit: D0=-2200.0 nm score=0.596 second=0.452
done: method=joint verified=False final readback=214.1 nm, 11 frames, 9.2 s
```
microscope calls: 32 total, 11 frames; most used: set m.optics.focusing.tem.defocus x12 (1.21s), call m.acquisition.acquire_camera_image x11 (5.6s), call m.specimen.stage.absolute_move x6 (0.63s), get m.optics.focusing.tem.defocus x2 (0.09s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=1.5329164e-06, y=-2.7988)  [0.11s]
set  m.optics.focusing.tem.defocus = 3.014066229561576e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.55s]
set  m.optics.focusing.tem.defocus = -6.985933770438423e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.55s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.6708364e-07, y=-3.798)  [0.13s]
set  m.optics.focusing.tem.defocus = 3.014066229561576e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.39s]
call m.specimen.stage.absolute_move(StagePosition(x=-4.1670836e-06, y=-3.988)  [0.10s]
set  m.optics.focusing.tem.defocus = 3.014066229561576e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.59s]
set  m.optics.focusing.tem.defocus = -6.985933770438423e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.59s]
set  m.optics.focusing.tem.defocus = 2.140662295615896e-07  [0.11s]
get  m.optics.focusing.tem.defocus  [0.05s]
```

### seed 3 (stress case {"seed": 3, "specimen": "MgO_cubes_on_lacey"}): FAIL in 14.5 s
check (ground truth): {"defocus_nm": -256.0158971541059}
returned: {"method": "tile_pair", "verified": true, "start_defocus_estimate_nm": 2765.2037886730673, "final_defocus_readback_nm": -1206.3612538415261, "start_defocus_readback_nm": 1558.842534831541, "n_frames": 17, "pair_csum": 1.003619785903144, "stage_offset_um": [0.0, 48.0], "notes": ["tile pair D0=515 csum=0.4476 rho=0.59 n=9", "tile pair D0=2832 csum=1.0390 rho=0.62 n=6", "tile pair D0=1703 csum=0.6385 rho=0.73 n=3", "walk (1, 0): edge at 3.8-3.9 um, no usable rings", "tile pair D0=2765 csum=1.0036 rho=0.75 n=8"], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 4656.6, "rho": 0.318, "flat":
log (skill's prints, tail):
```
...
66514/s t=3.3s
  tiles r=+5.0 um: |df|=2468.6 nm rho=0.588 film=16 agreeing=9
frame 5: at (6.0, 0.0) um r=-5.0 um |df|=1971.5 nm rho=0.453 flat=2.43 rate=54958/s t=4.0s
  tiles r=-5.0 um: |df|=2007.3 nm rho=0.843 film=15 agreeing=10
tile pair: D0=+515.2 nm csum=0.4476 min rho=0.588 agreeing=9
frame 6: at (3.0, 0.0) um r=+5.0 um |df|=2117.1 nm rho=0.245 flat=1.03 rate=65239/s t=4.8s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 7: at (4.5, 0.0) um r=+5.0 um |df|=8243.7 nm rho=0.642 flat=9.88 rate=66036/s t=5.7s
frame 8: at (4.5, 0.0) um r=-5.0 um |df|=2248.5 nm rho=0.913 flat=4.09 rate=54905/s t=6.5s
pair: D0=+2857.0 nm csum=1.0492 min rho=0.642
  tiles r=+5.0 um: |df|=8137.7 nm rho=0.623 film=19 agreeing=6
  tiles r=-5.0 um: |df|=2252.3 nm rho=0.887 film=17 agreeing=13
tile pair: D0=+2832.2 nm csum=1.0390 min rho=0.623 agreeing=6
frame 9: at (3.8, 0.0) um r=+5.0 um |df|=3068.2 nm rho=0.233 flat=1.02 rate=65252/s t=7.4s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 10: at (4.1, 0.0) um r=+5.0 um |df|=4159.8 nm rho=0.428 flat=9.61 rate=66198/s t=8.3s
  tiles r=+5.0 um: |df|=4280.0 nm rho=0.730 film=16 agreeing=3
frame 11: at (4.1, 0.0) um r=-5.0 um |df|=4347.9 nm rho=0.724 flat=4.06 rate=54927/s t=9.1s
  tiles r=-5.0 um: |df|=2105.4 nm rho=0.858 film=15 agreeing=11
tile pair: D0=+1702.8 nm csum=0.6385 min rho=0.730 agreeing=3
frame 12: at (3.9, 0.0) um r=+5.0 um |df|=10019.1 nm rho=0.292 flat=1.61 rate=65760/s t=9.9s
  tiles r=+5.0 um: |df|=4020.2 nm rho=0.782 film=9 agreeing=1
frame 13: at (0.0, 6.0) um r=+5.0 um |df|=4023.0 nm rho=0.258 flat=1.00 rate=65429/s t=10.8s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=1 agreeing=0
frame 14: at (0.0, 12.0) um r=+5.0 um |df|=1060.1 nm rho=0.147 flat=0.97 rate=65244/s t=11.7s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 15: at (0.0, 24.0) um r=+5.0 um |df|=8242.4 nm rho=0.367 flat=1.07 rate=65235/s t=12.5s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 16: at (0.0, 48.0) um r=+5.0 um |df|=7814.1 nm rho=0.747 flat=5.61 rate=65572/s t=13.5s
frame 17: at (0.0, 48.0) um r=-5.0 um |df|=2077.6 nm rho=0.666 flat=4.24 rate=54809/s t=14.3s
pair: D0=+2899.6 nm csum=0.9892 min rho=0.666
  tiles r=+5.0 um: |df|=7793.3 nm rho=0.746 film=14 agreeing=9
  tiles r=-5.0 um: |df|=2242.9 nm rho=0.843 film=14 agreeing=8
tile pair: D0=+2765.2 nm csum=1.0036 min rho=0.746 agreeing=8
done: method=tile_pair verified=True final readback=-1206.4 nm, 17 frames, 14.5 s
```
microscope calls: 50 total, 17 frames; most used: set m.optics.focusing.tem.defocus x18 (1.68s), call m.acquisition.acquire_camera_image x17 (8.89s), call m.specimen.stage.absolute_move x12 (1.27s), get m.optics.focusing.tem.defocus x2 (0.1s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
set  m.optics.focusing.tem.defocus = 6.55884253483154e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.53s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.6723324e-06, y=1.0960)  [0.12s]
set  m.optics.focusing.tem.defocus = 6.55884253483154e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.54s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.6723324e-06, y=2.2960)  [0.11s]
set  m.optics.focusing.tem.defocus = 6.55884253483154e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.53s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.6723324e-06, y=4.6960)  [0.11s]
set  m.optics.focusing.tem.defocus = 6.55884253483154e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.57s]
set  m.optics.focusing.tem.defocus = -3.4411574651684587e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.57s]
set  m.optics.focusing.tem.defocus = -1.2063612538415263e-06  [0.11s]
get  m.optics.focusing.tem.defocus  [0.06s]
```

### seed 1 (stress case {"seed": 1, "specimen": "SrTiO3_ion_milled"}): FAIL in 63.4 s
check (ground truth): {"defocus_nm": 854.4179681371719}
returned: {"method": "none", "verified": false, "start_defocus_estimate_nm": null, "final_defocus_readback_nm": -487.94214396837094, "start_defocus_readback_nm": -487.94214396837094, "n_frames": 18, "pair_csum": null, "stage_offset_um": [0.0, 0.0], "notes": ["walk (1, 0): edge at 11.8-12.0 um, no usable rings", "walk (0, 1): edge at 11.2-11.4 um, no usable rings"], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 9601.8, "rho": 0.25, "flat": 1.04, "rate": 63319, "tile_df_nm": null, "tile_rho": 0.0, "tiles_film_in": [1, 0]}, {"at_um": [1.5, 0.5], "r_nm": 5000, "df_nm": 9959.2, "rho": 0.203, "flat"
log (skill's prints, tail):
```
...
7/s t=2.1s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
three vacuum positions: large hole, walking out to its edge
frame 4: at (6.0, 0.0) um r=+5.0 um |df|=8669.5 nm rho=0.325 flat=1.07 rate=63316/s t=2.8s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=1 agreeing=0
frame 5: at (12.0, 0.0) um r=+5.0 um |df|=5831.2 nm rho=0.418 flat=1.37 rate=63313/s t=6.1s
  tiles r=+5.0 um: |df|=5923.2 nm rho=0.792 film=10 agreeing=5
frame 6: at (12.0, 0.0) um r=-5.0 um |df|=10716.2 nm rho=0.291 flat=1.26 rate=53276/s t=9.5s
  tiles r=-5.0 um: |df|=1651.1 nm rho=0.805 film=8 agreeing=2
frame 7: at (9.0, 0.0) um r=+5.0 um |df|=5429.1 nm rho=0.201 flat=1.02 rate=63326/s t=10.3s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 8: at (10.5, 0.0) um r=+5.0 um |df|=6525.9 nm rho=0.275 flat=1.02 rate=63328/s t=11.1s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 9: at (11.2, 0.0) um r=+5.0 um |df|=3944.2 nm rho=0.250 flat=1.05 rate=63331/s t=11.9s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 10: at (11.6, 0.0) um r=+5.0 um |df|=6344.4 nm rho=0.212 flat=1.00 rate=63325/s t=12.7s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 11: at (11.8, 0.0) um r=+5.0 um |df|=10958.4 nm rho=0.344 flat=1.01 rate=63317/s t=13.5s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 12: at (0.0, 6.0) um r=+5.0 um |df|=7829.0 nm rho=0.293 flat=1.04 rate=63318/s t=14.4s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 13: at (0.0, 12.0) um r=+5.0 um |df|=753.7 nm rho=0.216 flat=1.02 rate=62574/s t=23.8s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 14: at (0.0, 9.0) um r=+5.0 um |df|=9984.7 nm rho=0.426 flat=1.04 rate=63337/s t=25.9s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 15: at (0.0, 10.5) um r=+5.0 um |df|=9175.2 nm rho=0.176 flat=1.03 rate=63084/s t=34.9s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 16: at (0.0, 11.2) um r=+5.0 um |df|=7625.4 nm rho=0.211 flat=1.03 rate=62781/s t=44.9s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 17: at (0.0, 11.6) um r=+5.0 um |df|=1784.2 nm rho=0.345 flat=1.41 rate=62009/s t=53.8s
  tiles r=+5.0 um: |df|=4367.7 nm rho=0.667 film=10 agreeing=2
frame 18: at (0.0, 11.4) um r=+5.0 um |df|=6705.6 nm rho=0.257 flat=1.03 rate=62089/s t=63.1s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
done: method=none verified=False final readback=-487.9 nm, 18 frames, 63.4 s
```
microscope calls: 57 total, 18 frames; most used: set m.optics.focusing.tem.defocus x19 (2.19s), call m.acquisition.acquire_camera_image x18 (56.35s), call m.specimen.stage.absolute_move x17 (1.93s), get m.optics.focusing.tem.defocus x2 (0.1s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=3.858837e-08, y=1.231412)  [0.18s]
set  m.optics.focusing.tem.defocus = 4.512057856031628e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [8.54s]
call m.specimen.stage.absolute_move(StagePosition(x=3.858837e-08, y=1.306412)  [0.10s]
set  m.optics.focusing.tem.defocus = 4.512057856031628e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [9.75s]
call m.specimen.stage.absolute_move(StagePosition(x=3.858837e-08, y=1.343912)  [0.09s]
set  m.optics.focusing.tem.defocus = 4.512057856031628e-06  [0.07s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [8.50s]
call m.specimen.stage.absolute_move(StagePosition(x=3.858837e-08, y=1.325162)  [0.10s]
set  m.optics.focusing.tem.defocus = 4.512057856031628e-06  [0.06s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [9.05s]
call m.specimen.stage.absolute_move(StagePosition(x=3.858837e-08, y=1.814126)  [0.11s]
set  m.optics.focusing.tem.defocus = -4.87942143968371e-07  [0.10s]
get  m.optics.focusing.tem.defocus  [0.05s]
```

### seed 2 (stress case {"seed": 2, "specimen": "SrTiO3_ion_milled"}): FAIL in 82.9 s
check (ground truth): {"defocus_nm": -2541.4654674333938}
returned: {"method": "none", "verified": false, "start_defocus_estimate_nm": null, "final_defocus_readback_nm": -1985.931129400101, "start_defocus_readback_nm": -1985.931129400101, "n_frames": 10, "pair_csum": null, "stage_offset_um": [0.0, 0.0], "notes": ["walk (1, 0): edge at 15.0-15.8 um, no usable rings"], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 2875.8, "rho": 0.271, "flat": 1.01, "rate": 59623, "tile_df_nm": null, "tile_rho": 0.0, "tiles_film_in": [0, 0]}, {"at_um": [1.5, 0.5], "r_nm": 5000, "df_nm": 5537.6, "rho": 0.356, "flat": 1.06, "rate": 59621, "tile_df_nm": null, "tile_rho": 
log (skill's prints, tail):
```
frame 1: at (0.0, 0.0) um r=+5.0 um |df|=2875.8 nm rho=0.271 flat=1.01 rate=59623/s t=0.6s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 2: at (1.5, 0.5) um r=+5.0 um |df|=5537.6 nm rho=0.356 flat=1.06 rate=59621/s t=1.4s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=2 agreeing=0
frame 3: at (-1.0, 1.8) um r=+5.0 um |df|=8952.7 nm rho=0.328 flat=1.04 rate=59615/s t=2.1s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
three vacuum positions: large hole, walking out to its edge
frame 4: at (6.0, 0.0) um r=+5.0 um |df|=6664.1 nm rho=0.301 flat=1.02 rate=59618/s t=2.9s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 5: at (12.0, 0.0) um r=+5.0 um |df|=4586.0 nm rho=0.202 flat=0.99 rate=59616/s t=3.7s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 6: at (24.0, 0.0) um r=+5.0 um |df|=4916.6 nm rho=0.266 flat=1.03 rate=57424/s t=30.1s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 7: at (18.0, 0.0) um r=+5.0 um |df|=9387.2 nm rho=0.202 flat=1.03 rate=58768/s t=43.1s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 8: at (15.0, 0.0) um r=+5.0 um |df|=2303.8 nm rho=0.184 flat=1.04 rate=59398/s t=50.7s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 9: at (16.5, 0.0) um r=+5.0 um |df|=5548.5 nm rho=0.285 flat=1.02 rate=59004/s t=58.6s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 10: at (15.8, 0.0) um r=+5.0 um |df|=8429.1 nm rho=0.290 flat=1.04 rate=62575/s t=82.7s
  tiles r=+5.0 um: |df|=5290.5 nm rho=0.534 film=8 agreeing=2
done: method=none verified=False final readback=-1985.9 nm, 10 frames, 82.9 s
```
microscope calls: 34 total, 10 frames; most used: set m.optics.focusing.tem.defocus x11 (1.2s), call m.acquisition.acquire_camera_image x10 (78.99s), call m.specimen.stage.absolute_move x10 (1.09s), get m.optics.focusing.tem.defocus x2 (0.08s), get m.specimen.stage.position x1 (0.03s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=1.7046449e-05, y=-8.0603)  [0.09s]
set  m.optics.focusing.tem.defocus = 3.0140688705998984e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [12.70s]
call m.specimen.stage.absolute_move(StagePosition(x=1.4046449e-05, y=-8.0603)  [0.09s]
set  m.optics.focusing.tem.defocus = 3.0140688705998984e-06  [0.07s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [7.32s]
call m.specimen.stage.absolute_move(StagePosition(x=1.5546449e-05, y=-8.0603)  [0.09s]
set  m.optics.focusing.tem.defocus = 3.0140688705998984e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [7.52s]
call m.specimen.stage.absolute_move(StagePosition(x=1.4796449e-05, y=-8.0603)  [0.09s]
set  m.optics.focusing.tem.defocus = 3.0140688705998984e-06  [0.07s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [23.79s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.5355146e-07, y=-8.060)  [0.09s]
set  m.optics.focusing.tem.defocus = -1.985931129400101e-06  [0.10s]
get  m.optics.focusing.tem.defocus  [0.03s]
```

### seed 3 (stress case {"seed": 3, "specimen": "SrTiO3_ion_milled"}): FAIL in 61.1 s
check (ground truth): {"defocus_nm": 2497.186963303443}
returned: {"method": "none", "verified": false, "start_defocus_estimate_nm": null, "final_defocus_readback_nm": 1552.8437050018485, "start_defocus_readback_nm": 1552.8437050018485, "n_frames": 7, "pair_csum": null, "stage_offset_um": [0.0, 0.0], "notes": ["walk (1, 0): edge at 12.0-18.0 um, no usable rings"], "frames": [{"at_um": [0.0, 0.0], "r_nm": 5000, "df_nm": 7685.5, "rho": 0.22, "flat": 1.06, "rate": 65236, "tile_df_nm": null, "tile_rho": 0.0, "tiles_film_in": [1, 0]}, {"at_um": [1.5, 0.5], "r_nm": 5000, "df_nm": 1800.7, "rho": 0.296, "flat": 1.0, "rate": 65239, "tile_df_nm": null, "tile_rho": 0.0
log (skill's prints, tail):
```
frame 1: at (0.0, 0.0) um r=+5.0 um |df|=7685.5 nm rho=0.220 flat=1.06 rate=65236/s t=1.1s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=1 agreeing=0
frame 2: at (1.5, 0.5) um r=+5.0 um |df|=1800.7 nm rho=0.296 flat=1.00 rate=65239/s t=2.1s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 3: at (-1.0, 1.8) um r=+5.0 um |df|=7756.5 nm rho=0.260 flat=1.02 rate=65234/s t=2.8s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
three vacuum positions: large hole, walking out to its edge
frame 4: at (6.0, 0.0) um r=+5.0 um |df|=5114.7 nm rho=0.155 flat=1.02 rate=65230/s t=3.6s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 5: at (12.0, 0.0) um r=+5.0 um |df|=3857.1 nm rho=0.340 flat=1.04 rate=65231/s t=4.5s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
frame 6: at (24.0, 0.0) um r=+5.0 um |df|=745.0 nm rho=0.199 flat=1.03 rate=66395/s t=44.6s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=2 agreeing=0
frame 7: at (18.0, 0.0) um r=+5.0 um |df|=6200.1 nm rho=0.208 flat=1.03 rate=64315/s t=60.9s
  tiles r=+5.0 um: |df|=nan nm rho=0.000 film=0 agreeing=0
done: method=none verified=False final readback=1552.8 nm, 7 frames, 61.1 s
```
microscope calls: 25 total, 7 frames; most used: set m.optics.focusing.tem.defocus x8 (1.09s), call m.acquisition.acquire_camera_image x7 (57.78s), call m.specimen.stage.absolute_move x7 (0.8s), get m.optics.focusing.tem.defocus x2 (0.3s), get m.specimen.stage.position x1 (0.05s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=4.3425967e-06, y=-1.0527)  [0.12s]
set  m.optics.focusing.tem.defocus = 6.552843705001848e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.39s]
call m.specimen.stage.absolute_move(StagePosition(x=1.0342597e-05, y=-1.0527)  [0.13s]
set  m.optics.focusing.tem.defocus = 6.552843705001848e-06  [0.19s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.39s]
call m.specimen.stage.absolute_move(StagePosition(x=2.2342597e-05, y=-1.0527)  [0.12s]
set  m.optics.focusing.tem.defocus = 6.552843705001848e-06  [0.13s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [39.75s]
call m.specimen.stage.absolute_move(StagePosition(x=1.6342597e-05, y=-1.0527)  [0.10s]
set  m.optics.focusing.tem.defocus = 6.552843705001848e-06  [0.06s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [15.95s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.6574033e-06, y=-1.052)  [0.08s]
set  m.optics.focusing.tem.defocus = 1.5528437050018485e-06  [0.09s]
get  m.optics.focusing.tem.defocus  [0.05s]
```

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]