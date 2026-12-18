Repair the skill for the task `tem_autofocus`. This is iteration 2.

## Attempts so far

- v001: train 3/3, holdout 3/3, stress 3/9, mean final error 16.46, mean 1.8 s - stress 3/9
    change made: **Status:** this first version has not been run. It relies on the facts in your lessons, and I flag what needs checking below.



## The version just tested (v001)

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

## What happened

### seed 1: PASS in 1.8 s
check (ground truth): {"defocus_nm": 10.388026833640176}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 850.0143710414945, "final_defocus_readback_nm": -850.0143710414945, "start_defocus_readback_nm": 0.0, "n_frames": 2, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 5788.551371483889, "rho": 0.9505047730909848, "flat": 9.776274874228303, "mean_counts": 12649.577617645264, "vacuum": false}, {"offset_nm": -5000.0, "abs_df_nm": 4088.5226294008994, "rho": 0.9470186434267345, "flat": 8.943859702938525, "mean_counts": 10643.4592628479, "vacuum": false}], "pair_csum": 0.9877074000884789, "pair_bias_nm": -61.46299955760548, "stage_moved":

### seed 2: PASS in 1.8 s
check (ground truth): {"defocus_nm": -16.729198296228155}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": -2518.813575918671, "final_defocus_readback_nm": 2518.813575918671, "start_defocus_readback_nm": 0.0, "n_frames": 2, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 2458.081523536337, "rho": 0.9260646431524654, "flat": 6.268655472226365, "mean_counts": 11905.046669006348, "vacuum": false}, {"offset_nm": -5000.0, "abs_df_nm": 7495.70867537368, "rho": 0.9317432729414076, "flat": 9.706463210846726, "mean_counts": 10068.382556915283, "vacuum": false}], "pair_csum": 0.9953790198910017, "pair_bias_nm": -23.104900544991256, "stage_moved"

### seed 3: PASS in 1.8 s
check (ground truth): {"defocus_nm": 22.251187378459722}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 2486.9534594028223, "final_defocus_readback_nm": -2486.9534594028223, "start_defocus_readback_nm": 0.0, "n_frames": 2, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 7467.825005902485, "rho": 0.9495084073562605, "flat": 11.039796143902834, "mean_counts": 13033.497341156006, "vacuum": false}, {"offset_nm": -5000.0, "abs_df_nm": 2493.91808709684, "rho": 0.9082703116914879, "flat": 7.185254300115633, "mean_counts": 10934.195789337158, "vacuum": false}], "pair_csum": 0.9961743092999326, "pair_bias_nm": -19.128453500337205, "stage_mov

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 1.8 s

### stress cases (harder starts): 3/9 passed; the failures:

### seed 1 (stress case {"seed": 1, "specimen": "MgO_cubes_on_lacey"}): FAIL in 8.2 s
check (ground truth): {"defocus_nm": -439.6033667008329}
returned: {"method": "joint", "verified": false, "start_defocus_estimate_nm": 1299.9999999999532, "final_defocus_readback_nm": -1787.9423944039975, "start_defocus_readback_nm": -487.9423944040442, "n_frames": 7, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 10612.296246205718, "rho": 0.3120446677191947, "flat": 1.0042725398702974, "mean_counts": 12663.77102279663, "vacuum": true}, {"offset_nm": 5000.0, "abs_df_nm": 10734.804767117628, "rho": 0.21654548476489874, "flat": 1.019955477454906, "mean_counts": 25325.61838531494, "vacuum": true}, {"offset_nm": 5999.999999999999, "abs_df_nm": 7598.706153183767, 
log (skill's prints, tail):
```
frame 1: r=+5.00 um |df|=10612.3 nm rho=0.312 flat=1.00 mean=12663.8 px=0.6087 nm vacuum=True t=1.4s
stage moved by (1.5, 0.5) um from the start
frame 2: r=+5.00 um |df|=10734.8 nm rho=0.217 flat=1.02 mean=25325.6 px=0.6087 nm vacuum=True t=2.3s
stage moved by (-1.0, 1.8) um from the start
frame 3: r=+6.00 um |df|=7598.7 nm rho=0.671 flat=11.46 mean=26094.8 px=0.6087 nm vacuum=False t=3.3s
frame 4: r=-6.00 um |df|=4796.4 nm rho=0.867 flat=10.70 mean=21143.2 px=0.6087 nm vacuum=False t=4.4s
pair: D0=+1401.1 nm csum=1.0329 pair bias=+197.6 nm
stage moved by (-2.0, -2.0) um from the start
frame 5: r=+5.00 um |df|=6003.5 nm rho=0.252 flat=1.06 mean=31881.9 px=0.6087 nm vacuum=True t=5.6s
stage moved by (2.5, -2.0) um from the start
frame 6: r=+6.00 um |df|=7422.7 nm rho=0.753 flat=14.02 mean=32217.2 px=0.6087 nm vacuum=False t=6.7s
frame 7: r=-6.00 um |df|=4932.7 nm rho=0.737 flat=11.27 mean=26440.4 px=0.6087 nm vacuum=False t=8.0s
pair: D0=+1245.0 nm csum=1.0296 pair bias=+177.7 nm
joint fit: D0=+1300.0 nm score=0.648 second=0.438
done: method=joint verified=False final readback=-1787.9 nm, 7 frames, 8.2 s
```
microscope calls: 22 total, 7 frames; most used: set m.optics.focusing.tem.defocus x8 (0.96s), call m.acquisition.acquire_camera_image x7 (5.68s), call m.specimen.stage.absolute_move x4 (0.48s), get m.optics.focusing.tem.defocus x2 (0.1s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=-9.4140635e-07, y=3.6128)  [0.11s]
set  m.optics.focusing.tem.defocus = 5.512057605595955e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.71s]
set  m.optics.focusing.tem.defocus = -6.487942394404044e-06  [0.14s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.80s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.9414064e-06, y=-1.871)  [0.12s]
set  m.optics.focusing.tem.defocus = 4.512057605595955e-06  [0.12s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.78s]
call m.specimen.stage.absolute_move(StagePosition(x=2.5585936e-06, y=-1.8717)  [0.15s]
set  m.optics.focusing.tem.defocus = 5.512057605595955e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.75s]
set  m.optics.focusing.tem.defocus = -6.487942394404044e-06  [0.13s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [1.02s]
set  m.optics.focusing.tem.defocus = -1.7879423944039976e-06  [0.16s]
get  m.optics.focusing.tem.defocus  [0.05s]
```

### seed 2 (stress case {"seed": 2, "specimen": "MgO_cubes_on_lacey"}): FAIL in 9.9 s
check (ground truth): {"defocus_nm": -1451.1384750382954}
returned: {"method": "single", "verified": false, "start_defocus_estimate_nm": -1084.45827155763, "final_defocus_readback_nm": -901.4730923242107, "start_defocus_readback_nm": -1985.9313638818408, "n_frames": 9, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 3915.5417284423697, "rho": 0.6996295893804365, "flat": 3.256330023570491, "mean_counts": 11947.908241271973, "vacuum": false}, {"offset_nm": -5000.0, "abs_df_nm": 6822.779529072781, "rho": 0.5922292002581888, "flat": 5.24180119503836, "mean_counts": 10186.988037109375, "vacuum": false}, {"offset_nm": 5000.0, "abs_df_nm": 765.4745047403964, "rho": 0.1
log (skill's prints, tail):
```
frame 1: r=+5.00 um |df|=3915.5 nm rho=0.700 flat=3.26 mean=11947.9 px=0.6087 nm vacuum=False t=1.1s
frame 2: r=-5.00 um |df|=6822.8 nm rho=0.592 flat=5.24 mean=10187.0 px=0.6087 nm vacuum=False t=2.0s
stage moved by (1.5, 0.5) um from the start
frame 3: r=+5.00 um |df|=765.5 nm rho=0.190 flat=1.01 mean=23847.9 px=0.6087 nm vacuum=True t=3.1s
stage moved by (-1.0, 1.8) um from the start
frame 4: r=+6.00 um |df|=3983.6 nm rho=0.580 flat=2.15 mean=24343.3 px=0.6087 nm vacuum=False t=4.8s
frame 5: r=-6.00 um |df|=7896.2 nm rho=0.693 flat=3.24 mean=20134.7 px=0.6087 nm vacuum=False t=5.8s
stage moved by (-2.0, -2.0) um from the start
frame 6: r=+5.00 um |df|=9864.5 nm rho=0.412 flat=7.05 mean=29941.3 px=0.6087 nm vacuum=False t=6.9s
frame 7: r=-5.00 um |df|=6323.9 nm rho=0.451 flat=9.30 mean=25679.1 px=0.6087 nm vacuum=False t=7.8s
stage moved by (2.5, -2.0) um from the start
frame 8: r=+6.00 um |df|=3902.2 nm rho=0.382 flat=1.33 mean=30434.5 px=0.6087 nm vacuum=False t=8.7s
frame 9: r=-6.00 um |df|=7625.4 nm rho=0.531 flat=1.53 mean=24997.0 px=0.6087 nm vacuum=False t=9.7s
joint fit: D0=-1740.0 nm score=0.391 second=0.319
done: method=single verified=False final readback=-901.5 nm, 9 frames, 9.9 s
```
microscope calls: 26 total, 9 frames; most used: set m.optics.focusing.tem.defocus x10 (1.2s), call m.acquisition.acquire_camera_image x9 (6.97s), call m.specimen.stage.absolute_move x4 (0.44s), get m.optics.focusing.tem.defocus x2 (0.09s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.36s]
set  m.optics.focusing.tem.defocus = -7.98593136388184e-06  [0.12s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.72s]
call m.specimen.stage.absolute_move(StagePosition(x=-2.9455192e-06, y=-2.806)  [0.10s]
set  m.optics.focusing.tem.defocus = 3.0140686361181588e-06  [0.13s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.79s]
set  m.optics.focusing.tem.defocus = -6.985931363881841e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.62s]
call m.specimen.stage.absolute_move(StagePosition(x=1.5544808e-06, y=-2.8060)  [0.13s]
set  m.optics.focusing.tem.defocus = 4.014068636118159e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.59s]
set  m.optics.focusing.tem.defocus = -7.98593136388184e-06  [0.12s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.69s]
set  m.optics.focusing.tem.defocus = -9.014730923242107e-07  [0.14s]
get  m.optics.focusing.tem.defocus  [0.04s]
```

### seed 3 (stress case {"seed": 3, "specimen": "MgO_cubes_on_lacey"}): FAIL in 9.3 s
check (ground truth): {"defocus_nm": -179.4354584597702}
returned: {"method": "single", "verified": false, "start_defocus_estimate_nm": 2682.6237220356998, "final_defocus_readback_nm": -1129.7893421501021, "start_defocus_readback_nm": 1552.8343798855976, "n_frames": 8, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 4741.6939483265005, "rho": 0.1845130267745167, "flat": 1.059124211328459, "mean_counts": 13045.728202819824, "vacuum": true}, {"offset_nm": 5000.0, "abs_df_nm": 862.3181517465969, "rho": 0.12595044303418768, "flat": 1.0332871994036832, "mean_counts": 26095.668426513672, "vacuum": true}, {"offset_nm": 5999.999999999999, "abs_df_nm": 9329.836428221484
log (skill's prints, tail):
```
frame 1: r=+5.00 um |df|=4741.7 nm rho=0.185 flat=1.06 mean=13045.7 px=0.6087 nm vacuum=True t=1.2s
stage moved by (1.5, 0.5) um from the start
frame 2: r=+5.00 um |df|=862.3 nm rho=0.126 flat=1.03 mean=26095.7 px=0.6087 nm vacuum=True t=2.7s
stage moved by (-1.0, 1.8) um from the start
frame 3: r=+6.00 um |df|=9329.8 nm rho=0.410 flat=15.40 mean=27120.6 px=0.6087 nm vacuum=False t=3.7s
frame 4: r=-6.00 um |df|=3317.4 nm rho=0.932 flat=6.88 mean=21659.1 px=0.6087 nm vacuum=False t=4.5s
stage moved by (-2.0, -2.0) um from the start
frame 5: r=+5.00 um |df|=728.1 nm rho=0.420 flat=2.18 mean=32931.9 px=0.6087 nm vacuum=False t=5.9s
frame 6: r=-5.00 um |df|=4184.8 nm rho=0.438 flat=2.04 mean=27399.4 px=0.6087 nm vacuum=False t=6.7s
stage moved by (2.5, -2.0) um from the start
frame 7: r=+6.00 um |df|=9640.9 nm rho=0.342 flat=2.01 mean=33195.7 px=0.6087 nm vacuum=False t=8.0s
frame 8: r=-6.00 um |df|=3607.0 nm rho=0.517 flat=1.54 mean=27158.9 px=0.6087 nm vacuum=False t=9.2s
joint fit: D0=+2920.0 nm score=0.161 second=0.150
done: method=single verified=False final readback=-1129.8 nm, 8 frames, 9.3 s
```
microscope calls: 24 total, 8 frames; most used: set m.optics.focusing.tem.defocus x9 (1.18s), call m.acquisition.acquire_camera_image x8 (6.52s), call m.specimen.stage.absolute_move x4 (0.47s), get m.optics.focusing.tem.defocus x2 (0.09s), get m.specimen.stage.position x1 (0.05s)
last calls:
```
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.71s]
set  m.optics.focusing.tem.defocus = -4.447165620114402e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.62s]
call m.specimen.stage.absolute_move(StagePosition(x=-3.6452546e-06, y=-3.069)  [0.13s]
set  m.optics.focusing.tem.defocus = 6.552834379885597e-06  [0.13s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.96s]
set  m.optics.focusing.tem.defocus = -3.447165620114402e-06  [0.14s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.56s]
call m.specimen.stage.absolute_move(StagePosition(x=8.5474542e-07, y=-3.0691)  [0.10s]
set  m.optics.focusing.tem.defocus = 7.552834379885597e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.93s]
set  m.optics.focusing.tem.defocus = -4.447165620114402e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.96s]
set  m.optics.focusing.tem.defocus = -1.1297893421501021e-06  [0.12s]
get  m.optics.focusing.tem.defocus  [0.06s]
```

### seed 1 (stress case {"seed": 1, "specimen": "SrTiO3_ion_milled"}): FAIL in 4.7 s
check (ground truth): {"defocus_nm": 854.3827100198044}
returned: {"method": "none", "verified": false, "start_defocus_estimate_nm": null, "final_defocus_readback_nm": -487.949462885594, "start_defocus_readback_nm": -487.949462885594, "n_frames": 5, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 3907.772951629691, "rho": 0.2211249790642568, "flat": 1.0197770191110018, "mean_counts": 12663.155921936035, "vacuum": true}, {"offset_nm": 5000.0, "abs_df_nm": 9367.270555154004, "rho": 0.3623023802226173, "flat": 1.0081677167113774, "mean_counts": 25326.918460845947, "vacuum": true}, {"offset_nm": 5999.999999999999, "abs_df_nm": 10239.600905206773, "rho": 0.34039806
log (skill's prints, tail):
```
frame 1: r=+5.00 um |df|=3907.8 nm rho=0.221 flat=1.02 mean=12663.2 px=0.6087 nm vacuum=True t=0.7s
stage moved by (1.5, 0.5) um from the start
frame 2: r=+5.00 um |df|=9367.3 nm rho=0.362 flat=1.01 mean=25326.9 px=0.6087 nm vacuum=True t=2.0s
stage moved by (-1.0, 1.8) um from the start
frame 3: r=+6.00 um |df|=10239.6 nm rho=0.340 flat=1.00 mean=25788.8 px=0.6087 nm vacuum=True t=2.7s
stage moved by (-2.0, -2.0) um from the start
frame 4: r=+5.00 um |df|=2665.3 nm rho=0.307 flat=1.02 mean=31655.4 px=0.6087 nm vacuum=True t=3.5s
stage moved by (2.5, -2.0) um from the start
frame 5: r=+6.00 um |df|=5637.2 nm rho=0.142 flat=1.02 mean=32237.9 px=0.6087 nm vacuum=True t=4.3s
done: method=none verified=False final readback=-487.9 nm, 5 frames, 4.7 s
```
microscope calls: 19 total, 5 frames; most used: set m.optics.focusing.tem.defocus x6 (0.86s), call m.acquisition.acquire_camera_image x5 (2.41s), call m.specimen.stage.absolute_move x5 (0.59s), get m.optics.focusing.tem.defocus x2 (0.17s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=1.5550247e-06, y=2.29132)  [0.13s]
set  m.optics.focusing.tem.defocus = 4.512050537114405e-06  [0.16s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.92s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.4497528e-07, y=3.5913)  [0.12s]
set  m.optics.focusing.tem.defocus = 5.512050537114405e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.37s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.9449753e-06, y=-2.086)  [0.12s]
set  m.optics.focusing.tem.defocus = 4.512050537114405e-06  [0.17s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.37s]
call m.specimen.stage.absolute_move(StagePosition(x=2.5550247e-06, y=-2.0867)  [0.12s]
set  m.optics.focusing.tem.defocus = 5.512050537114405e-06  [0.18s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.37s]
call m.specimen.stage.absolute_move(StagePosition(x=5.5024719e-08, y=1.79132)  [0.11s]
set  m.optics.focusing.tem.defocus = -4.87949462885594e-07  [0.12s]
get  m.optics.focusing.tem.defocus  [0.12s]
```

### seed 2 (stress case {"seed": 2, "specimen": "SrTiO3_ion_milled"}): FAIL in 4.4 s
check (ground truth): {"defocus_nm": -2541.5836929201882}
returned: {"method": "none", "verified": false, "start_defocus_estimate_nm": null, "final_defocus_readback_nm": -1985.9287804227022, "start_defocus_readback_nm": -1985.9287804227022, "n_frames": 5, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 7938.577719094209, "rho": 0.18772289566406383, "flat": 1.0324420632735007, "mean_counts": 11924.623523712158, "vacuum": true}, {"offset_nm": 5000.0, "abs_df_nm": 7743.27850055747, "rho": 0.2153340890717101, "flat": 1.0048457523676104, "mean_counts": 23848.08391571045, "vacuum": true}, {"offset_nm": 5999.999999999999, "abs_df_nm": 1934.048375200983, "rho": 0.135099
log (skill's prints, tail):
```
frame 1: r=+5.00 um |df|=7938.6 nm rho=0.188 flat=1.03 mean=11924.6 px=0.6087 nm vacuum=True t=0.6s
stage moved by (1.5, 0.5) um from the start
frame 2: r=+5.00 um |df|=7743.3 nm rho=0.215 flat=1.00 mean=23848.1 px=0.6087 nm vacuum=True t=1.4s
stage moved by (-1.0, 1.8) um from the start
frame 3: r=+6.00 um |df|=1934.0 nm rho=0.135 flat=1.06 mean=24266.6 px=0.6087 nm vacuum=True t=2.4s
stage moved by (-2.0, -2.0) um from the start
frame 4: r=+5.00 um |df|=7586.8 nm rho=0.210 flat=1.01 mean=29802.5 px=0.6087 nm vacuum=True t=3.3s
stage moved by (2.5, -2.0) um from the start
frame 5: r=+6.00 um |df|=8008.7 nm rho=0.262 flat=1.02 mean=30336.7 px=0.6087 nm vacuum=True t=4.1s
done: method=none verified=False final readback=-1985.9 nm, 5 frames, 4.4 s
```
microscope calls: 19 total, 5 frames; most used: set m.optics.focusing.tem.defocus x6 (0.79s), call m.acquisition.acquire_camera_image x5 (2.08s), call m.specimen.stage.absolute_move x5 (0.68s), get m.optics.focusing.tem.defocus x2 (0.18s), get m.specimen.stage.position x1 (0.06s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=5.4644854e-07, y=-2.9165)  [0.13s]
set  m.optics.focusing.tem.defocus = 3.0140712195772974e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.41s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.9535515e-06, y=1.0083)  [0.15s]
set  m.optics.focusing.tem.defocus = 4.014071219577297e-06  [0.18s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.49s]
call m.specimen.stage.absolute_move(StagePosition(x=-2.9535515e-06, y=-2.791)  [0.16s]
set  m.optics.focusing.tem.defocus = 3.0140712195772974e-06  [0.17s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.40s]
call m.specimen.stage.absolute_move(StagePosition(x=1.5464485e-06, y=-2.7916)  [0.13s]
set  m.optics.focusing.tem.defocus = 4.014071219577297e-06  [0.12s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.43s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.5355146e-07, y=-7.916)  [0.11s]
set  m.optics.focusing.tem.defocus = -1.985928780422702e-06  [0.12s]
get  m.optics.focusing.tem.defocus  [0.13s]
```

### seed 3 (stress case {"seed": 3, "specimen": "SrTiO3_ion_milled"}): FAIL in 5.4 s
check (ground truth): {"defocus_nm": 2497.187918875207}
returned: {"method": "none", "verified": false, "start_defocus_estimate_nm": null, "final_defocus_readback_nm": 1552.8358437333388, "start_defocus_readback_nm": 1552.8358437333388, "n_frames": 5, "frames": [{"offset_nm": 5000.0, "abs_df_nm": 3721.25418577767, "rho": 0.27053103608202567, "flat": 1.0179076187951652, "mean_counts": 13045.878700256348, "vacuum": true}, {"offset_nm": 5000.0, "abs_df_nm": 4942.295950822256, "rho": 0.3172339394291592, "flat": 1.0083724891324541, "mean_counts": 26095.10814666748, "vacuum": true}, {"offset_nm": 5999.999999999999, "abs_df_nm": 2661.491887115747, "rho": 0.23048086
log (skill's prints, tail):
```
frame 1: r=+5.00 um |df|=3721.3 nm rho=0.271 flat=1.02 mean=13045.9 px=0.6087 nm vacuum=True t=1.1s
stage moved by (1.5, 0.5) um from the start
frame 2: r=+5.00 um |df|=4942.3 nm rho=0.317 flat=1.01 mean=26095.1 px=0.6087 nm vacuum=True t=2.1s
stage moved by (-1.0, 1.8) um from the start
frame 3: r=+6.00 um |df|=2661.5 nm rho=0.230 flat=1.03 mean=26578.1 px=0.6087 nm vacuum=True t=3.1s
stage moved by (-2.0, -2.0) um from the start
frame 4: r=+5.00 um |df|=2054.6 nm rho=0.165 flat=1.02 mean=32612.9 px=0.6087 nm vacuum=True t=4.1s
stage moved by (2.5, -2.0) um from the start
frame 5: r=+6.00 um |df|=4665.9 nm rho=0.234 flat=1.01 mean=33219.8 px=0.6087 nm vacuum=True t=5.1s
done: method=none verified=False final readback=1552.8 nm, 5 frames, 5.4 s
```
microscope calls: 19 total, 5 frames; most used: set m.optics.focusing.tem.defocus x6 (0.84s), call m.acquisition.acquire_camera_image x5 (3.03s), call m.specimen.stage.absolute_move x5 (0.72s), get m.optics.focusing.tem.defocus x2 (0.11s), get m.specimen.stage.position x1 (0.08s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=-1.5740333e-07, y=-5.372)  [0.17s]
set  m.optics.focusing.tem.defocus = 6.552835843733338e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.58s]
call m.specimen.stage.absolute_move(StagePosition(x=-2.6574033e-06, y=7.6276)  [0.12s]
set  m.optics.focusing.tem.defocus = 7.552835843733338e-06  [0.07s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.70s]
call m.specimen.stage.absolute_move(StagePosition(x=-3.6574033e-06, y=-3.037)  [0.14s]
set  m.optics.focusing.tem.defocus = 6.552835843733338e-06  [0.16s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.52s]
call m.specimen.stage.absolute_move(StagePosition(x=8.4259667e-07, y=-3.0372)  [0.18s]
set  m.optics.focusing.tem.defocus = 7.552835843733338e-06  [0.19s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.55s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.6574033e-06, y=-1.037)  [0.11s]
set  m.optics.focusing.tem.defocus = 1.5528358437333388e-06  [0.17s]
get  m.optics.focusing.tem.defocus  [0.04s]
```

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]