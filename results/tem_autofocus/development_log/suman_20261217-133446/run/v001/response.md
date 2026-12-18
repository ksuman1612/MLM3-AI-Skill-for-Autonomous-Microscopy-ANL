The run has no feedback yet, so this first version is built from the physics and logs everything I will need to tune it.

**Measurement.** Each frame gives a power spectrum: the frame is normalised by its mean and soft-clipped at ±5 MAD to tame the gold particles, then Hann-windowed and FFT'd. A radial average follows.
- The pixel size comes from the metadata.
- The wavelength comes from the high tension if it can be read, else 300 kV is assumed.
- The upper k limit stops the spherical-aberration (Cs) phase from mattering.

**Coarse stage (Thon rings).** The log radial profile is correlated with sin²(πλΔf k²) templates over 0.12–7 µm of defocus, after removing a polynomial background. Candidates whose rings would be under-sampled are skipped. The best correlation gives |Δf|.
- **Vacuum check:** no rings plus a flat spectrum (low-k/high-k power ratio below 2) means a hole. The stage then steps by 2–4 µm and retries.
- **Finding the sign:** a 1-D solver fits E_i = c·|r_i − r*| over all observations; c, the Thon scale, is only fitted once there are two ring estimates. A frame without rings says |r_i − r*| < 0.3 µm. The next frame goes to the solved r*. The first jump to ±E0 either lands near focus or shows about 2·E0, which fixes the direction.

**Fine stage (near focus).** Frames are taken at r1 − h, r1 and r1 + h, with h about 1 rad of phase at the band edge (80–400 nm).
- **Fit:** a joint fit of all frames uses P_i(k) = N(k) + B(k)·sin²(πλc·k²(r_i − r*) + φ). N and B are free per k-bin, with B ≥ 0. The fit is a grid search over r* and φ (φ allows for amplitude contrast).
- **Verify:** one frame is taken at r*, the fit is redone with it, and the result is accepted when it moves less than 25 nm. Otherwise up to two more frames are added.

Expected cost is about 5 frames. All lens writes approach from the same side. Every frame logs |Δf|, the correlation, the vacuum ratio and the fit quality.

```python
"""TEM autofocus v1: Thon-ring |defocus| from the amorphous-film power spectrum, sign from a jump,
then a joint multi-frame CTF fit (sin^2 model, per-k free noise floor and amplitude) near focus."""
import math
import time
import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Focus the objective lens: Thon-ring |defocus| estimate, sign by a jump, then a joint "
                        "multi-frame CTF fit of the film power spectrum near focus.",
         "parameters": {"exposure": 0.2, "cs_mm": 2.7, "default_kv": 300.0, "max_frames": 12,
                        "rho_min": 0.3}}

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


def _thon(prof, cnt, n, px, lam, kcs):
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
    dfs = np.geomspace(0.12e-6, 7e-6, 1400)
    rho = np.full(len(dfs), np.nan)
    for i, df in enumerate(dfs):
        kal = 1.0 / (2 * lam * df * 3.0 * dk)          # ring period >= 3 radial bins
        mc = int(np.searchsorted(kk, kal, side="right"))
        if mc < 25:
            continue
        if lam * df * (kk[mc - 1] ** 2 - kk[0] ** 2) < 2.0:   # at least two ring periods in band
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
    """Find readback r* (and Thon scale c) with E_i = c*|r_i - r*|; E=None means |r_i - r*| < 0.3 um."""
    grid = np.arange(-8e-6, 8e-6 + 1e-12, 5e-9)
    ring = [o for o in obs if o[1] is not None]
    cs = np.arange(0.75, 1.3501, 0.01) if len(ring) >= 2 else np.array([1.0])
    best = (np.inf, 0.0, 1.0)
    for c in cs:
        cost = np.full(grid.shape, ((c - 1.0) / 0.08) ** 2 if len(cs) > 1 else 0.0)
        for r, E in obs:
            d = np.abs(grid - r)
            if E is None:
                cost += (np.maximum(d - 0.3e-6, 0.0) / 0.1e-6) ** 2
            else:
                sig = 0.04 * E + 40e-9
                cost += ((c * d - E) / sig) ** 2
        i = int(np.argmin(cost))
        if cost[i] < best[0]:
            best = (float(cost[i]), float(grid[i]), float(c))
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


def run(microscope, exposure=0.2, cs_mm=2.7, default_kv=300.0, max_frames=12, rho_min=0.3):
    m = microscope
    t0 = time.time()
    f = m.optics.focusing.tem
    d0 = float(f.defocus)
    st = {"cur": 0.0}
    nfr = [0]
    store = {}          # relative readback -> (prof, cnt)
    obs = []
    info = {"frames": 0}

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

    def set_df(r):
        if abs(st["cur"] - r) < 1e-12:
            return
        f.defocus = float(d0 + r - 1e-7)     # approach every setting from the same side
        f.defocus = float(d0 + r)
        st["cur"] = r

    def grab(r):
        set_df(r)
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
        rings = th["ok"] and th["rho"] >= rho_min
        store[r] = (prof, cnt)
        print("frame %d r=%+.0f nm: rings=%s |df|=%s rho=%.2f rho2=%.2f low/high=%.2f t=%.1fs"
              % (nfr[0], r * 1e9, rings, ("%.0f nm" % (th["df"] * 1e9)) if th["df"] else "-",
                 th["rho"], th["rho2"], ratio, time.time() - t0))
        return th, ratio, rings

    def near_obs(th, rings):
        if rings and th["df"] >= 0.3e-6:
            return th["df"], False
        if rings:
            return th["df"], True
        return None, True

    try:
        # ---- first frame, with vacuum handling
        pos0 = m.specimen.stage.position
        x0, y0 = float(pos0.x), float(pos0.y)
        offsets = [(2e-6, 0), (0, 2e-6), (-2e-6, 0), (0, -2e-6), (4e-6, 4e-6), (-4e-6, -4e-6)]
        th, ratio, rings = grab(0.0)
        moves = 0
        while not rings and ratio < 2.0 and moves < len(offsets):
            dx, dy = offsets[moves]
            moves += 1
            print("vacuum suspected (low/high %.2f): stage to %+.1f, %+.1f um" % (ratio, dx * 1e6, dy * 1e6))
            m.specimen.stage.absolute_move(StagePosition(x=x0 + dx, y=y0 + dy))
            store.clear()
            th, ratio, rings = grab(0.0)
        info["stage_moves"] = moves
        E, near = near_obs(th, rings)
        obs.append((0.0, E))
        if not rings:
            # film without measurable rings: probe a known step away
            print("no rings at start: probing +1.5 um")
            th, ratio, rings = grab(1.5e-6)
            E, near = near_obs(th, rings)
            obs.append((1.5e-6, E))
            if not rings:
                th, ratio, rings = grab(-1.5e-6)
                E, near = near_obs(th, rings)
                obs.append((-1.5e-6, E))
        info["E0_nm"] = obs[0][1] * 1e9 if obs[0][1] else None

        # ---- coarse loop: jump to the solved r* until a frame is near focus
        cost, rstar, cfit = _solve_coarse(obs)
        last_near = obs[-1][1] is None or obs[-1][1] < 0.3e-6
        coarse_it = 0
        while not last_near and coarse_it < 4 and nfr[0] < max_frames - 3:
            cost, rstar, cfit = _solve_coarse(obs)
            if any(abs(rstar - rr) < 30e-9 for rr in store):
                break
            print("coarse solve: r*=%+.0f nm c=%.2f cost=%.1f" % (rstar * 1e9, cfit, cost))
            th, ratio, rings = grab(rstar)
            E, last_near = near_obs(th, rings)
            obs.append((rstar, E))
            coarse_it += 1
        cost, r1, cfit = _solve_coarse(obs)
        print("coarse result: r1=%+.0f nm c=%.2f cost=%.1f obs=%s"
              % (r1 * 1e9, cfit, cost, [(round(o[0] * 1e9), None if o[1] is None else round(o[1] * 1e9))
                                        for o in obs]))
        info["coarse_obs_nm"] = [(o[0] * 1e9, None if o[1] is None else o[1] * 1e9) for o in obs]
        info["c_fit"] = cfit

        # ---- fine stage: joint CTF fit near focus
        px = px_holder[0]
        n = n_holder[0]
        lam_eff = lam * cfit
        kmax = min((0.92 * (n // 2)) / (n * px), kcs)
        h = 0.9 / (math.pi * lam_eff * kmax ** 2)
        h = max(80e-9, min(400e-9, h))
        print("fine step h=%.0f nm (kmax %.2f /nm)" % (h * 1e9, kmax * 1e-9))
        center = r1
        if not any(abs(rr - center) < 0.3 * h for rr in store):
            # use the nearest stored frame as center if close, else take one
            near_r = min(store, key=lambda q: abs(q - center))
            if abs(near_r - center) < 0.5 * h:
                center = near_r
            else:
                grab(center)
        else:
            center = min(store, key=lambda q: abs(q - center))
        for rr in (center - h, center + h):
            if not any(abs(q - rr) < 0.3 * h for q in store) and nfr[0] < max_frames:
                grab(rr)
        window = max(2.5 * h, 0.45e-6)
        fit = None
        r_final = center
        verified = False
        for it in range(4):
            sel = sorted([q for q in store if abs(q - r_final) <= window + 1e-12])
            if len(sel) < 3:
                sel = sorted(store, key=lambda q: abs(q - r_final))[:3]
            frames = [(q, store[q][0], store[q][1]) for q in sel]
            span = max(0.8e-6, 3 * h)
            fit = _fine_fit(frames, lam_eff, px, n, kcs, r_final, span)
            print("fine fit %d (%d frames): r*=%+.0f nm phi=%.2f explained=%.3f width=%.0f nm edge=%s"
                  % (it, len(frames), fit["r"] * 1e9, fit["phi"], fit["explained"], fit["width"] * 1e9,
                     fit["edge"]))
            prev = r_final
            r_final = fit["r"]
            nearest = min(store, key=lambda q: abs(q - r_final))
            if abs(nearest - r_final) <= 25e-9 and it > 0 and abs(prev - r_final) <= 25e-9:
                verified = True
                break
            if abs(nearest - r_final) <= 15e-9:
                verified = it > 0
                break
            if nfr[0] >= max_frames:
                break
            th, ratio, rings = grab(r_final)
            if rings and th["df"] >= 0.3e-6:
                print("verification frame shows rings |df|=%.0f nm: back to coarse" % (th["df"] * 1e9))
                obs.append((r_final, th["df"]))
                cost, r1b, cfit = _solve_coarse(obs)
                r_final = r1b
                lam_eff = lam * cfit
        set_df(r_final)
        rb = float(f.defocus)
        info.update({"final_rel_readback_nm": r_final * 1e9, "final_readback_m": rb, "fine_fit": fit,
                     "verified": verified, "frames": nfr[0], "pixel_nm": px * 1e9,
                     "lambda_pm": lam * 1e12, "fine_step_nm": h * 1e9, "time_s": time.time() - t0})
        if info.get("E0_nm") and r_final != 0:
            info["thon_scale_check"] = info["E0_nm"] / abs(r_final * 1e9)
        print("done: final rel %+.0f nm, readback %.3e m, frames %d, verified %s, %.1f s"
              % (r_final * 1e9, rb, nfr[0], verified, time.time() - t0))
        return info
    except Exception as exc:
        info.update({"error": repr(exc), "frames": nfr[0], "time_s": time.time() - t0})
        print("error: %r" % (exc,))
        return info
```