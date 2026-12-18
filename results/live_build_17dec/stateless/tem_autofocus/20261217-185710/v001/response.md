**Status:** this first version has not been run. It relies on the facts in your lessons, and I flag what needs checking below.

**Plan**
- **Measure:** take a 512 px frame and compute its radial power spectrum. Correlate the detrended log profile with sin²(πλ·df·k² + φ) templates to get |df| and a quality value, rho.
- **Sign:** the start defocus D0 is within ±3 µm, so frames at +5 µm and −5 µm always have known signs and lie 2-8 µm from focus, where the rings are reliable.
- **Correct:** E+ = S + D0 and E− = S − D0, so D0 = (E+ − E−)/2. A bias common to both frames cancels. The −33.6 nm bias in the lessons belongs to the earlier code, so I don't reuse it.
- **Calibrate and verify:** the two frames are a known 2S apart, so (E+ + E−)/2S must be about 1. This checks the wavelength, pixel size and both ring fits without a third frame near focus, where readings are unreliable.
- **Stop:** if both rho values are at least 0.6, the sum agrees within 2.5 % and |D0| is at most 3.6 µm, write the focus and finish after two frames.
- **Fallbacks:** on vacuum or weak rings, move the stage and repeat. If that keeps failing, use two pairs that agree on a scale error, then a joint fit of all frames, then the best single frame. If nothing is usable, restore the starting state.

**Check in the feedback:** `pair_bias_nm` is this code's own estimator bias. If it is constant across seeds, the next version can use one frame.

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