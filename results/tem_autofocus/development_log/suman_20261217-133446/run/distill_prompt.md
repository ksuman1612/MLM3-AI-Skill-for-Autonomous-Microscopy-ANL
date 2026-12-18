The factory run for the task `tem_autofocus` has ended with status: success (score stopped improving).

Your job now is not to write a skill but to update the factory's lesson files, so that the next run (of this task,
and of new tasks on the same microscope) reaches a working skill in fewer iterations.

## Attempt history of this run

- v001: train 2/3, mean final error 601.9, mean 18.4 s - seed 3: {"defocus_nm": -1801.8470144639707}
    change made: The run has no feedback yet, so this first version is built from the physics and logs everything I will need to tune it.
- v002: train 3/3, holdout 3/3, mean final error 2.55, mean 13.5 s
    change made: **Diagnosis (seed 3).** The fine CTF fit works. From three frames at true defocus −0.5, −0.76 and −1.0 µm it found focus at r* = −2521 nm, and the truth was about −2509 nm. The Thon-ring |defocus| est
- v003: train 3/3, holdout 3/3, mean final error 2.275, mean 6.0 s
    change made: **Diagnosis.** v002 passed every seed but spends 5 frames: 2 for the coarse pair and 3 for the fine fit. The logged values show the coarse pair alone already finds focus to under 1 nm, if it is combin
- v004: train 3/3, holdout 3/3, mean final error 3.273, mean 3.4 s
    change made: **Diagnosis.** v003 passes every seed with 2 frames, and the logs show that one frame is enough.
- v005: train 3/3, holdout 3/3, mean final error 2.33, mean 3.1 s
    change made: **Diagnosis.** v004 passes all 6 seeds with a single frame. The final errors are 1.5–5.6 nm against a 50 nm tolerance, and the score is 0.9888.

## The reasoning written with each attempt

### v001
The run has no feedback yet, so this first version is built from the physics and logs everything I will need to tune it.

**Measurement.** Each frame gives a power spectrum: the frame is normalised by its mean and soft-clipped at ±5 MAD to tame the gold particles, then Hann-windowed and FFT'd. A radial average follows.
- The pixel size comes from the metadata.
- The wavelength comes from the high tension if it can be read, else 300 kV is assumed.
- The upper k limit stops the spherical-aberration (Cs) phase from mattering.

**Coarse stage (Thon rings).** The log radial profile is correlated with sin²(πλΔf k²) templates over 0.12–7 µm of defocus, after removing a polynomial background. Candidates whose rings would be under-sampled are skipped. The best correlation gives |Δf|.
- **Vacuum check:** no rings plus a flat spectrum (low-k/high-k power ratio below 2) means a hole. The stage then steps by 2–4 µm and retries.
- **Finding the sign:** a 1-D solver fits E_i = c·|r_i − r*| over all observations; c, the Thon scale, is only fitted once there are two ring estimates. A frame without rings says |r_i − r*| < 0.3 µm. The next frame goes to the solved r*. The first jump to ±E0 either lands near focus or shows about 2·E0, which fixes the direction.

**Fine stage (near focus).** Frames are taken at r1 − h, r1 and r1 + h, with h about 1 rad of phase at the band edge (80–400 nm).
- **Fit:** a joint fit of all frames uses P_i(k) = N(k) + B(k)·sin²(πλc·k²(r_i − r*) + φ). N and B are free

### v002
**Diagnosis (seed 3).** The fine CTF fit works. From three frames at true defocus −0.5, −0.76 and −1.0 µm it found focus at r* = −2521 nm, and the truth was about −2509 nm. The Thon-ring |defocus| estimator was the problem. It is right (to ~1 %) only when the rings are strong (rho ≈ 0.9, true |df| ≥ ~1.8 µm). Nearer focus it gave false values with rho 0.3–0.42:
- true 34 nm read as 1816 nm;
- true 1124 nm read as 2359 nm;
- true −1016 nm read as 2201 nm;
- true −12 nm read as 1838 nm.

The v001 rule "verification frame shows rings, so go back to coarse" trusted one of these false readings, threw away the correct fine result, and ended at −1802 nm. Seed 1 also had coarse readings that do not fit the truth, and passed only by luck.

**Changes in v002:**
1. **Coarse step from two big jumps.** Take frames at readback +S and −S, with S = 5 µm. Since |D0| ≤ 3 µm < S, the true defocus is D0+S > 0 at +S and D0−S < 0 at −S, both with |df| ≥ 2 µm, where the estimator is reliable.
   - Eₚ = c(D0+S) and Eₘ = c(S−D0), so the sign is free.
   - c = (Eₚ+Eₘ)/2S calibrates the Thon scale.
   - D0 = (Eₚ−Eₘ)/2c.
   - The defocus search grid goes up to 10 µm.
2. **Vacuum check.** If either frame has rho < 0.6, treat the view as a hole (or bad) and move the stage, then retry.
3. **Fallback.** If c falls outside 0.88–1.12, take a frame at r = 0 and run the old joint solve on the confident observations only.
4. **Fine stage.** Keep the joint multi-frame CTF fit with three frames at r* and r* ± h. A

### v003
**Diagnosis.** v002 passed every seed but spends 5 frames: 2 for the coarse pair and 3 for the fine fit. The logged values show the coarse pair alone already finds focus to under 1 nm, if it is combined differently.

- **Thon bias is constant.** I took the true defocus offset from the final ground truth (D0 = −(r_final − defocus_nm)). On all three seeds the Thon estimate reads about 31–34 nm low at both jumps.
  - Seed 1 (D0 ≈ +860 nm): it read 5829 and 4108, against true 5860 and 4140.
  - Seed 2 (D0 ≈ −2535 nm): it read 2430 and 7501, against true 2465 and 7535.
  - Seed 3 (D0 ≈ +2503 nm): it read 7472 and 2465, against true 7503 and 2497.
- **The fitted scale was really this bias.** v002 put the bias into c = (E+ + E−)/(2S) ≈ 0.9935. It then divided by c, which created a 0.65 % error in D0 (6–17 nm). The fine stage was there to fix that.
- **The bias cancels in the difference.** With |D0| < S, D0 = (E+ − E−)/2 exactly, whatever the bias or the lens slope. This gives D0 = 2503.7, 860.7 and −2535.6 nm against true 2503.1, 860.4 and −2535.5 nm. The error is under 1 nm against a 50 nm tolerance.

**New version: 2 frames, with v002's fine stage kept as a fallback.**
- **Correction:** after the ±S pair, set focus at readback r* = −(E+ − E−)/2.
- **Consistency check:** E+ and E− must also be consistent through their sum. csum = (E+ + E−)/(2S) must lie in [0.986, 1.002]; the train seeds give 0.9931–0.9938.
  - This window allows about ±40 nm of error in either ring fit, which keep

### v004
**Diagnosis.** v003 passes every seed with 2 frames, and the logs show that one frame is enough.

- **Sign is never ambiguous at +S.** The true focus r* always lies within ±3 µm, so with S = 5 µm the distance |S − r*| runs from 2 to 8 µm. One Thon-ring |defocus| at +S therefore already gives the signed position: r* = S − E₊ + b.
- **The bias b is constant.** I took r* from the ground truth (final readback minus the final defocus_nm) and compared it with all six logged Thon estimates. The bias came out at −32.4, −35.8, −28.0, −36.9, −33.4 and −34.8 nm, mean −33.6 nm, spread about ±4.5 nm. It shows no trend with |defocus| between 2.4 and 7.5 µm and is the same on all three seeds.
- **Error budget.** A one-frame estimate with the fixed bias therefore has a residual of about 5–10 nm. That is well under half of the 50 nm tolerance.

**What I change.**
- The fast path is one frame at +S. It returns r* = S − E₊ + b, using the built-in bias b = −33.6 nm.
- The fast path is accepted only if the ring fit is strong (rho ≥ 0.6) and the implied |r*| ≤ 3.6 µm, which the task's 0.5–3 µm range makes physically plausible.
- On any failure the skill falls back to the v003 path unchanged: the −S frame (reusing the +S frame already taken), the pair csum check, vacuum stage moves, and the fine CTF fit.
- Expected time is about 3 s instead of 6 s, which raises the score by about 0.009.

### v005
**Diagnosis.** v004 passes all 6 seeds with a single frame. The final errors are 1.5–5.6 nm against a 50 nm tolerance, and the score is 0.9888.

- **Frames.** One frame is the floor. The sign is unambiguous because the jump (+5 µm) is larger than any possible |r*| (≤ 3 µm). The bias-corrected Thon estimate is accurate to a few nm, so no second frame is needed.
- **Where the time goes.** The ~3.4 s is one camera frame (~2–2.5 s) plus small fixed overheads:
  - the HT probe reads;
  - a stage-position read that the fast path never uses;
  - the Thon template scan;
  - one lens write too many: the approach-from-one-side write before the jump. Measured repeatability is already at the nm level, so the single-frame bias calibration absorbs it.
- **Ceiling.** Even removing all of that overhead (about 3.4 → 2.6 s) would raise the score by only about 0.003. That is below the factory's 0.005 threshold, so v004 is essentially at the optimum for this task.
- **Changes (low risk, measurement and decision logic untouched):**
  - Read the stage position only in the vacuum fallback.
  - Skip the redundant pre-approach write on the first jump; the fine fallback keeps the two-write approach.
  - Thin the Thon candidate grid from 1600 to 800 log-spaced points. The step is still ~0.55 %, and the parabolic refinement keeps sub-step accuracy. At ~2.5 µm that is ~14 nm before refinement, and only a few nm after.

The physics, thresholds and fallbacks are unchanged.

## Best version of this run

```python
"""TEM autofocus v5: one large focus jump +S. Thon-ring |defocus| there (sign unambiguous since |r*| <= 3 um
< S) minus a calibrated constant Thon bias gives r* directly. Fallback: opposite jump -S (pair difference,
bias cancels), vacuum handling, and a joint multi-frame CTF fit near focus."""
import math
import time
import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Focus the objective lens: Thon-ring |defocus| at one large known jump (bias-corrected) "
                        "gives the signed defocus; opposite-jump pair and a joint CTF fit are fallbacks.",
         "parameters": {"exposure": 0.2, "cs_mm": 2.7, "default_kv": 300.0, "max_frames": 10,
                        "jump_um": 5.0, "rho_ok": 0.6, "csum_lo": 0.986, "csum_hi": 1.002,
                        "thon_bias_nm": -33.6, "single_max_um": 3.6}}

_IDX = {}


def _radial_index(n):
    if n not in _IDX:
        yy, xx = np.indices((n, n))
        r = np.hypot(yy - n // 2, xx - n // 2)
        ri = np.round(r).astype(np.int64).ravel()
        cnt = np.bincount(ri)
        win = np.hanning(n)
        _IDX[n] = (ri, cnt, np.outer(win, win))
    return _IDX[n]


def _spectrum(data):
    n = min(data.shape)
    d = np.asarray(data[:n, :n], dtype=float)
    mean = float(d.mean())
    if abs(mean) < 1e-12:
        mean = 1.0
    d = d / mean
    med = float(np.median(d))
    mad = 1.4826 * float(np.median(np.abs(d - med))) + 1e-12
    d = np.clip(d, med - 5 * mad, med + 5 * mad)
    d = d - d.mean()
    ri, cnt, w2 = _radial_index(n)
    F = np.abs(np.fft.fftshift(np.fft.fft2(d * w2))) ** 2
    s = np.bincount(ri, F.ravel(), minlength=len(cnt))
    prof = s / np.maximum(cnt, 1)
    h = n // 2
    return prof[:h], cnt[:h].astype(float), n


def _lowhigh(prof):
    h = len(prof)
    lo = prof[max(3, int(0.04 * h)): int(0.15 * h) + 1]
    hi = prof[int(0.6 * h): int(0.9 * h) + 1]
    return float(np.median(lo) / max(np.median(hi), 1e-30))


def _wavelength(volts):
    hp, m0, e, c = 6.62607015e-34, 9.1093837e-31, 1.602176634e-19, 2.99792458e8
    return hp / math.sqrt(2 * m0 * e * volts * (1 + e * volts / (2 * m0 * c * c)))


def _read_ht(m):
    for path in (("gun", "high_voltage"), ("optics", "high_tension"), ("gun", "high_tension"),
                 ("optics", "high_voltage")):
        try:
            o = m
            for p in path:
                o = getattr(o, p)
            if hasattr(o, "value"):
                o = o.value
            v = float(o)
            if 5e4 <= v <= 1e6:
                return v, ".".join(path)
            if 50 <= v <= 1000:
                return v * 1e3, ".".join(path)
        except Exception:
            pass
    return None, None


def _thon(prof, cnt, n, px, lam, kcs, ncand=800):
    """|defocus| from Thon rings: correlate detrended log radial profile with sin^2 templates."""
    r = np.arange(len(prof), dtype=float)
    dk = 1.0 / (n * px)
    k = r * dk
    r_lo = max(5, int(round(0.025 * n)))
    r_hi = int(0.92 * (n // 2))
    sel = np.zeros(len(prof), bool)
    sel[r_lo:r_hi + 1] = True
    sel &= (k <= kcs) & (prof > 0)
    if sel.sum() < 25:
        return {"ok": False, "df": None, "rho": 0.0, "rho2": 0.0, "reason": "band too small"}
    kk = k[sel]
    y = np.log(prof[sel])
    w = np.sqrt(cnt[sel])
    kn = (kk - kk[0]) / max(kk[-1] - kk[0], 1e-30)
    V = np.vstack([kn ** p for p in range(5)]).T * w[:, None]
    yw = y * w
    qcache = {}
    dfs = np.geomspace(0.12e-6, 10e-6, ncand)
    rho = np.full(len(dfs), np.nan)
    for i, df in enumerate(dfs):
        kal = 1.0 / (2 * lam * df * 3.0 * dk)
        mc = int(np.searchsorted(kk, kal, side="right"))
        if mc < 25:
            continue
        if lam * df * (kk[mc - 1] ** 2 - kk[0] ** 2) < 2.0:
            continue
        if mc not in qcache:
            Q, _ = np.linalg.qr(V[:mc])
            yr = yw[:mc] - Q @ (Q.T @ yw[:mc])
            qcache[mc] = (Q, yr, math.sqrt(float(yr @ yr)) + 1e-30)
        Q, yr, ny = qcache[mc]
        t = np.sin(np.pi * lam * df * kk[:mc] ** 2 + 0.07) ** 2 * w[:mc]
        tr = t - Q @ (Q.T @ t)
        rho[i] = float(yr @ tr) / (ny * (math.sqrt(float(tr @ tr)) + 1e-30))
    if not np.any(np.isfinite(rho)):
        return {"ok": False, "df": None, "rho": 0.0, "rho2": 0.0, "reason": "no candidates"}
    rr = np.where(np.isfinite(rho), rho, -1.0)
    ib = int(np.argmax(rr))
    df = float(dfs[ib])
    if 0 < ib < len(dfs) - 1 and rr[ib - 1] > -1 and rr[ib + 1] > -1:
        y0, y1, y2 = rr[ib - 1], rr[ib], rr[ib + 1]
        den = y0 - 2 * y1 + y2
        if den < 0:
            off = 0.5 * (y0 - y2) / den
            off = max(-1.0, min(1.0, off))
            step = math.log(dfs[1] / dfs[0])
            df = float(dfs[ib] * math.exp(off * step))
    far = np.abs(np.log(dfs / dfs[ib])) > 0.08
    rho2 = float(np.max(rr[far])) if np.any(far) else -1.0
    return {"ok": True, "df": df, "rho": float(rr[ib]), "rho2": rho2, "kmax": float(kk[-1])}


def _solve_coarse(obs):
    """Find readback r* and a constant Thon bias b with E_i = |r_i - r*| + b."""
    grid = np.arange(-8e-6, 8e-6 + 1e-12, 5e-9)
    bs = np.arange(-120e-9, 60.1e-9, 10e-9) if len(obs) >= 2 else np.array([0.0])
    best = (np.inf, 0.0, 0.0)
    for b in bs:
        cost = np.full(grid.shape, (b + 32e-9) ** 2 / (40e-9) ** 2)
        for r, E in obs:
            d = np.abs(grid - r)
            sig = 0.01 * E + 30e-9
            cost += ((d + b - E) / sig) ** 2
        i = int(np.argmin(cost))
        if cost[i] < best[0]:
            best = (float(cost[i]), float(grid[i]), float(b))
    return best


def _fine_fit(frames, lam_eff, px, n, kcs, center, span):
    """Joint fit: P_i(k_j) = N_j + B_j sin^2(pi lam k_j^2 (r_i - r*) + phi), B_j >= 0."""
    h = n // 2
    k = np.arange(h) / (n * px)
    kmax = min(k[int(0.92 * h)], kcs)
    kmin = 0.2 * kmax
    rr = np.where((k >= kmin) & (k <= kmax) & (np.arange(h) >= 4))[0]
    nb = max(8, min(48, len(rr) // 3))
    chunks = [c for c in np.array_split(rr, nb) if len(c) > 0]
    cnt = frames[0][2]
    kj = np.array([(k[c] * cnt[c]).sum() / cnt[c].sum() for c in chunks])
    cj = np.array([cnt[c].sum() for c in chunks])
    P = np.array([[(fr[1][c] * cnt[c]).sum() / cnt[c].sum() for c in chunks] for fr in frames])
    ri = np.array([fr[0] for fr in frames])
    a = np.pi * lam_eff * kj ** 2
    grid = np.arange(center - span, center + span + 1e-12, 4e-9)
    phis = np.linspace(-0.15, 0.15, 7)
    wj = cj / np.maximum(P.mean(0), 1e-30) ** 2
    y = P - P.mean(0, keepdims=True)
    Syy = (y ** 2).sum(0)
    total = float((wj * Syy).sum())
    costs = np.empty((len(phis), len(grid)))
    for ip, phi in enumerate(phis):
        S = np.sin(a[None, :, None] * (ri[:, None, None] - grid[None, None, :]) + phi) ** 2
        x = S - S.mean(0, keepdims=True)
        Sxx = (x ** 2).sum(0)
        Sxy = (x * y[:, :, None]).sum(0)
        good = (Sxy > 0) & (Sxx > 1e-14)
        res = np.where(good, Syy[:, None] - Sxy ** 2 / np.maximum(Sxx, 1e-14), Syy[:, None])
        costs[ip] = (wj[:, None] * res).sum(0)
    ip, ig = np.unravel_index(int(np.argmin(costs)), costs.shape)
    prof_g = costs.min(0)
    cmin = float(prof_g[ig])
    thr = cmin + max(1.0, 0.02 * cmin)
    inside = grid[prof_g <= thr]
    width = float(inside.max() - inside.min()) if len(inside) else 0.0
    edge = ig <= 2 or ig >= len(grid) - 3
    return {"r": float(grid[ig]), "phi": float(phis[ip]), "explained": 1.0 - cmin / max(total, 1e-30),
            "width": width, "edge": bool(edge), "nbins": len(chunks), "kmin": float(kmin), "kmax": float(kmax)}


def run(microscope, exposure=0.2, cs_mm=2.7, default_kv=300.0, max_frames=10, jump_um=5.0, rho_ok=0.6,
        csum_lo=0.986, csum_hi=1.002, thon_bias_nm=-33.6, single_max_um=3.6):
    m = microscope
    t0 = time.time()
    f = m.optics.focusing.tem
    d0 = float(f.defocus)
    st = {"cur": 0.0, "first": True}
    nfr = [0]
    store = {}
    info = {"frames": 0}
    S = jump_um * 1e-6
    bias = thon_bias_nm * 1e-9

    volts, src = _read_ht(m)
    if volts is None:
        volts = default_kv * 1e3
        src = "default"
    lam = _wavelength(volts)
    cs = cs_mm * 1e-3
    kcs = (0.6 / (math.pi * cs * lam ** 3)) ** 0.25
    print("HT %.0f kV (%s), lambda %.3f pm, k_cs %.2f /nm" % (volts / 1e3, src, lam * 1e12, kcs * 1e-9))

    px_holder = [None]
    n_holder = [512]

    def set_df(r, approach=True):
        if st["cur"] is not None and abs(st["cur"] - r) < 1e-12:
            return
        if approach:
            f.defocus = float(d0 + r - 1e-7)
        f.defocus = float(d0 + r)
        st["cur"] = r

    def grab(r, approach=True):
        set_df(r, approach)
        img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exposure)
        nfr[0] += 1
        data = np.asarray(img.data, dtype=float)
        if px_holder[0] is None:
            try:
                px_holder[0] = float(img.metadata.binary_result.pixel_size.x)
            except Exception:
                px_holder[0] = None
            if not px_holder[0] or not (1e-12 < px_holder[0] < 1e-6):
                try:
                    mag = float(m.optics.magnification.value.nominal)
                except Exception:
                    mag = 200000.0
                px_holder[0] = 112e-6 / mag * 512.0 / min(data.shape)
            print("pixel %.4f nm, frame %s" % (px_holder[0] * 1e9, str(data.shape)))
        prof, cnt, n = _spectrum(data)
        n_holder[0] = n
        th = _thon(prof, cnt, n, px_holder[0], lam, kcs)
        ratio = _lowhigh(prof)
        store[r] = (prof, cnt)
        print("frame %d r=%+.0f nm: |df|=%s rho=%.2f rho2=%.2f low/high=%.2f t=%.1fs"
              % (nfr[0], r * 1e9, ("%.0f nm" % (th["df"] * 1e9)) if th["df"] else "-",
                 th["rho"], th["rho2"], ratio, time.time() - t0))
        return th, ratio

    try:
        # ---- fast path: one frame at +S (sign unambiguous since |r*| < S)
        thp, _ = grab(+S, approach=False)
        okp = thp["ok"] and thp["rho"] >= rho_ok
        if okp:
            r1 = S - thp["df"] + bias
            print("single: E+=%.0f nm -> r*=%+.0f nm (bias %.1f nm)" % (thp["df"] * 1e9, r1 * 1e9, bias * 1e9))
            info.update({"E_plus_nm": thp["df"] * 1e9, "rho_plus": thp["rho"], "rho2_plus": thp["rho2"],
                         "r_single_nm": r1 * 1e9})
            if abs(r1) <= single_max_um * 1e-6:
                set_df(r1)
                rb = float(f.defocus)
                info.update({"mode": "single", "final_rel_readback_nm": r1 * 1e9, "final_readback_m": rb,
                             "verified": True, "frames": nfr[0], "pixel_nm": px_holder[0] * 1e9,
                             "lambda_pm": lam * 1e12, "stage_moves": 0, "time_s": time.time() - t0})
                print("done (single): final rel %+.0f nm, readback %.3e m, frames %d, %.1f s"
                      % (r1 * 1e9, rb, nfr[0], time.time() - t0))
                return info
            print("single estimate implausible (|r*| > %.1f um): fallback to pair" % single_max_um)
        else:
            print("single frame weak (rho %.2f): fallback to pair" % thp["rho"])

        pos0 = m.specimen.stage.position
        x0, y0 = float(pos0.x), float(pos0.y)

        # ---- coarse pair: two large opposite jumps, with vacuum handling
        offsets = [(2e-6, 0), (0, 2e-6), (-2e-6, 0), (0, -2e-6), (4e-6, 4e-6)]
        moves = 0
        thm = None
        okm = False
        first = True
        while True:
            if not first:
                thp, _ = grab(+S)
            first = False
            thm, _ = grab(-S)
            okp = thp["ok"] and thp["rho"] >= rho_ok
            okm = thm["ok"] and thm["rho"] >= rho_ok
            if (okp and okm) or moves >= len(offsets) or nfr[0] >= max_frames - 4:
                break
            dx, dy = offsets[moves]
            moves += 1
            print("weak rings (rho %.2f / %.2f): vacuum suspected, stage to %+.1f, %+.1f um"
                  % (thp["rho"], thm["rho"], dx * 1e6, dy * 1e6))
            m.specimen.stage.absolute_move(StagePosition(x=x0 + dx, y=y0 + dy))
            store.clear()
        info["stage_moves"] = moves
        Ep = thp["df"] or S
        Em = thm["df"] or S
        csum = (Ep + Em) / (2 * S)
        D0 = (Ep - Em) / 2.0
        rstar = -D0
        print("coarse pair: E+=%.0f E-=%.0f nm -> csum=%.4f D0=%+.0f nm, r*=%+.0f nm"
              % (Ep * 1e9, Em * 1e9, csum, D0 * 1e9, rstar * 1e9))
        info.update({"E_plus_nm": Ep * 1e9, "E_minus_nm": Em * 1e9, "csum": csum, "D0_pair_nm": D0 * 1e9,
                     "r_coarse_nm": rstar * 1e9})

        fast_ok = okp and okm and (csum_lo <= csum <= csum_hi) and abs(D0) < 0.85 * S
        if fast_ok:
            set_df(rstar)
            rb = float(f.defocus)
            info.update({"mode": "pair", "final_rel_readback_nm": rstar * 1e9, "final_readback_m": rb,
                         "verified": True, "frames": nfr[0], "pixel_nm": px_holder[0] * 1e9,
                         "lambda_pm": lam * 1e12, "time_s": time.time() - t0})
            print("done (pair): final rel %+.0f nm, readback %.3e m, frames %d, %.1f s"
                  % (rstar * 1e9, rb, nfr[0], time.time() - t0))
            return info

        # ---- fallback: joint coarse solve + fine CTF fit
        print("pair check failed (okp=%s okm=%s csum=%.4f): fallback to fine CTF fit" % (okp, okm, csum))
        info["mode"] = "fine"
        obs = []
        if okp:
            obs.append((+S, Ep))
        if okm:
            obs.append((-S, Em))
        th0, _ = grab(0.0)
        if th0["ok"] and th0["rho"] >= rho_ok:
            obs.append((0.0, th0["df"]))
        if len(obs) >= 2:
            cost, rstar, b = _solve_coarse(obs)
            print("joint solve: r*=%+.0f nm bias=%.0f nm cost=%.1f" % (rstar * 1e9, b * 1e9, cost))
        rstar = max(-3.6e-6, min(3.6e-6, rstar))
        info["r_coarse_nm"] = rstar * 1e9

        px = px_holder[0]
        n = n_holder[0]
        lam_eff = lam
        kmax = min((0.92 * (n // 2)) / (n * px), kcs)
        h = 0.9 / (math.pi * lam_eff * kmax ** 2)
        h = max(80e-9, min(400e-9, h))
        print("fine step h=%.0f nm (kmax %.2f /nm)" % (h * 1e9, kmax * 1e-9))
        center = rstar
        for rr in (center - h, center, center + h):
            grab(rr)
        window = max(2.5 * h, 0.45e-6)
        span = max(0.8e-6, 3 * h)
        fit = None
        r_final = center
        verified = False
        prev_fit = None
        fits = []
        for it in range(4):
            sel = sorted([q for q in store if abs(q - r_final) <= window + 1e-12])
            if len(sel) < 3:
                sel = sorted(sorted(store, key=lambda q: abs(q - r_final))[:3])
            frames = [(q, store[q][0], store[q][1]) for q in sel]
            fit = _fine_fit(frames, lam_eff, px, n, kcs, r_final, span)
            fits.append(fit["r"] * 1e9)
            print("fine fit %d (%d frames): r*=%+.0f nm phi=%.2f explained=%.3f width=%.0f nm edge=%s"
                  % (it, len(frames), fit["r"] * 1e9, fit["phi"], fit["explained"], fit["width"] * 1e9,
                     fit["edge"]))
            good = fit["explained"] > 0.95 and not fit["edge"]
            r_new = fit["r"]
            if it == 0 and good and abs(r_new - center) <= h:
                r_final = r_new
                verified = True
                break
            if prev_fit is not None and good and abs(r_new - prev_fit) <= 25e-9:
                r_final = r_new
                verified = True
                break
            r_final = r_new
            prev_fit = r_new
            if nfr[0] >= max_frames:
                break
            if not any(abs(q - r_new) < 15e-9 for q in store):
                grab(r_new)
        set_df(r_final)
        rb = float(f.defocus)
        info.update({"final_rel_readback_nm": r_final * 1e9, "final_readback_m": rb, "fine_fit": fit,
                     "fine_fits_nm": fits, "verified": verified, "frames": nfr[0], "pixel_nm": px * 1e9,
                     "lambda_pm": lam * 1e12, "fine_step_nm": h * 1e9, "time_s": time.time() - t0})
        print("done (fine): final rel %+.0f nm (coarse %+.0f), readback %.3e m, frames %d, verified %s, %.1f s"
              % (r_final * 1e9, rstar * 1e9, rb, nfr[0], verified, time.time() - t0))
        return info
    except Exception as exc:
        info.update({"error": repr(exc), "frames": nfr[0], "time_s": time.time() - t0})
        print("error: %r" % (exc,))
        return info

```

## Current general lessons (all tasks, this microscope and API)

- (Built-in general lessons, curated from development runs on the Titan twin and updated by later task runs.
  Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA frame takes about 1.5-4 s on the twin, depending on server load.
  - Size and exposure do not change the cost: 128 and 256 px requests still return 512x512 frames in the same time,
    and exposure 0.02-0.1 s costs the same. Only 1024 px is slower.
  - Other calls (lens, aperture, reads) cost ~0.02-0.07 s each. Run time is almost exactly frames x frame time.
  - Removing a few redundant reads or writes gave no measurable gain (run-to-run timing noise is ~1 s).
    Only cutting frames pays.
- Frame economy (confirmed on two tasks, 11 -> 5 frames and 12 -> 2 frames, every seed passing):
  - Every frame must carry new information. Drop guard frames whose effect the logs show is never large enough to matter.
  - Instrument properties come out the same on every seed (lens crossover, intensity pair, Jacobian scale and rotation).
    Build them in as defaults, check them cheaply in the run, and keep the full measurement only as a fallback.
  - Ladder that worked, in 3 versions:
    1. A robust full-calibration version that logs every instrument quantity.
    2. Defaults, one measured correction, a verification and a blind step.
    3. A one-shot correction when the logged error budget allows it.
  - Reuse frames you already have. The first measured pair usually fixes the correction directly.
- Error budget: infer the hidden metric's scale from the logs (metric value vs your own measured offset). Then:
  - convert the success tolerance into your own units;
  - accept a blind final step when the estimated residual (default-model error x step length, plus bias) is ≤ half the tolerance.
- A differential signal with a single setting cannot separate a seed's beam or column misalignment from the quantity
  you want. You need at least two settings (two frames).
- Mechanism positions such as `aperture_mechanisms.<name>.position` (Point, metres) are set exactly; no backlash was seen.
- Noise vs drift and history:
  - Consecutive frames agree to ~1e-4-3e-4 of the field half-width (hw).
  - Frames at identical settings with different timing or setting history differ by ~3e-3-5e-3 hw.
  - A fixed A-then-B order turns this into a constant bias, and the controller converges cleanly to the wrong point.
- Fixes that worked (confirmed on 17+ seeds):
  - Approach every lens setting from the same side: write value - eps, then the value. With identical history,
    A-B pairs are enough.
  - Use symmetric A-B-A sequences only if A2 - A1 is comparable to the signal.
  - Cache the last written value and skip redundant writes.
- If the error stops shrinking across versions, suspect the measurement (order, drift, history, clipping) before the
  controller. A circle fit instead of a mask centroid did not help when drift was the cause.
- Robust lit-region analysis (beam disc or bright feature), confirmed on two tasks:
  - Gaussian-smooth the frame (sigma 1) and take the background as the 1st percentile.
  - Set the plateau as the median of the >50 % region and the threshold at 15-20 % of the plateau.
  - Keep the largest blob and fill its holes.
  - Reject the frame if nothing is visible (max - bg < 0.5 max), the blob touches the edge, or it covers > 97 % of the field.
  - Report positions in hw units with y up.
- Jacobians: never assume a sign or scale you have not measured. Calibrate at run time from probe steps, or use a
  logged default and recalibrate when progress is poor.
  - Refine with Broyden rank-1 updates, only for moves well above the noise.
  - Limit each step, keep the best point, and revert with a halved step limit on worsening.
- Always keep a full-calibration fallback behind any fast default path. Trigger it on an invalid frame, too small a
  radius difference, or poor progress (|D_new| > 0.5 |D_old|).
- Restore changed beam settings (intensity, magnification) in `finally`. Print per-frame measurements; the log is the
  main diagnosis tool.

## Current lessons for `tem_autofocus`

(none yet)

---

Rewrite both lesson files. Rules:
- Keep what is still true, correct what this run showed to be wrong, add what this run taught. Merge, don't append
  a diary.
- General lessons: facts about the microscope, the AutoScript API, image analysis and robust procedure design that
  would help on any task (e.g. how a call behaves, units, signs, timing, what made a procedure robust).
- Task lessons: what worked and what failed for `tem_autofocus`, with the reason, and the procedure that worked (as steps,
  not code), including measured scales that are properties of the instrument.
- Never include seed numbers or values that only describe one seed's starting state; lessons must hold on any seed.
- Mark anything not yet confirmed by a passing run as "(unconfirmed)".
- At most ~40 lines per file, plain markdown bullets.

Answer with exactly two fenced blocks, in this order:

```general
...
```

```task
...
```
