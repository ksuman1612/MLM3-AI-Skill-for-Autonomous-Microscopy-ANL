**Plan (first version, no run evidence yet)**

- **Measure:** one 512 px frame's Thon rings give |defocus|. I fit the detrended log radial power spectrum with sin² CTF templates. Near focus this fit gives false readings, so I never measure there.
- **Correction:** take frames at readback d0 + 5 µm and d0 − 5 µm. The true defocus is then 2-8 µm with a known sign on both sides. Focus is at d0 + (E₋ − E₊)/2, where an estimator bias common to both sides cancels. The −33.6 nm bias in the notes belongs to different code, so I use it only as a last resort.
- **Run-time calibration:** (E₊ + E₋)/(2S) must be about 1, which checks the lens scale, wavelength and pixel size together. If it matches another standard high voltage instead, the result is rescaled.
- **Robustness:** six analysis variants (three k bands, two radial averages) are fitted to each frame. The answer is the median of those that pass the fit-quality and scale checks.
- **Vacuum or weak rings:** if fewer than two variants reach rho ≥ 0.6, the stage moves a few µm and the frame is repeated. The stage position is restored at the end.
- **Stopping:** stop after a consistent pair, normally 2 frames. There is no near-focus "verification" frame, because it could overrule a good result. If the pair is inconsistent, repeat with another step size and position, up to a frame cap.
- **Not making things worse:** corrections above 3.6 µm are rejected. If nothing is usable, the starting defocus is restored.
- **Next step:** the log gives each variant's bias, which should show whether one frame is enough in a later version.

```python
"""TEM autofocus from Thon rings at two large, symmetric defocus offsets.

|defocus| is measured at readback d0 + S and d0 - S (S larger than any start defocus), where the rings are
plentiful and the sign is known. Focus is at d0 + (E_minus - E_plus) / 2; a constant estimator bias cancels, and
(E_plus + E_minus) / (2 S) checks the scale."""
import math
import time

import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Focus the objective lens from Thon-ring defocus measurements at two symmetric lens offsets.",
         "parameters": {"step_um": 5.0, "exposure_s": 0.2, "rho_min": 0.6, "max_corr_um": 3.6,
                        "max_frames": 14, "single_bias_nm": -33.6}}

KMIN = 0.20e9                          # 1/m
KMAXS = (1.25e9, 0.95e9, 0.70e9)       # 1/m, analysis bands
METHODS = ("logmean", "meanlog")       # log of the ring mean / mean of the log power (robust to spots, streaks)
AMP_PHASE = 0.07                       # rad
DF_GRID = np.arange(1.0e-6, 10.5e-6, 20e-9)
STAGE_OFFSETS_UM = ((0.0, 0.0), (1.5, 0.0), (-1.5, 1.0), (0.0, -2.5), (3.0, 2.0), (-3.0, -2.5), (2.5, -4.0),
                    (-4.5, 2.0))


def _wavelength(kv):
    v = kv * 1e3
    return 12.2643e-10 / math.sqrt(v * (1.0 + 0.978476e-6 * v))


LAM = _wavelength(300.0)


class ThonFitter:
    """Radial power spectrum and CTF template fit; geometry and templates are cached."""

    def __init__(self):
        self.geom = {}
        self.templ = {}

    def _geometry(self, n):
        if n not in self.geom:
            f = np.fft.fftfreq(n) * n
            r = np.hypot(f[:, None], f[None, :])
            idx = np.rint(r).astype(int).ravel()
            cnt = np.bincount(idx).astype(float)
            rmean = np.bincount(idx, weights=r.ravel()) / np.maximum(cnt, 1)
            h = np.hanning(n)
            self.geom[n] = (idx, cnt, rmean, h[:, None] * h[None, :])
        return self.geom[n]

    def _templates(self, n, px, kmax):
        key = (n, round(px * 1e15), kmax)
        if key in self.templ:
            return self.templ[key]
        _, cnt, rmean, _ = self._geometry(n)
        dk = 1.0 / (n * px)
        k = rmean * dk
        top = min(kmax, 0.85 * 0.5 / px)
        sel = np.where((k >= KMIN) & (k <= top) & (np.arange(len(k)) < n // 2))[0]
        if len(sel) < 25:
            self.templ[key] = None
            return None
        ks = k[sel]
        w = np.sqrt(cnt[sel])
        w = w / w.mean()
        x = 2.0 * (ks - ks[0]) / (ks[-1] - ks[0]) - 1.0
        q, _ = np.linalg.qr(np.vander(x, 5) * w[:, None])
        t = np.sin(math.pi * LAM * DF_GRID[:, None] * ks[None, :] ** 2 + AMP_PHASE) ** 2 * w[None, :]
        full = np.linalg.norm(t - t.mean(axis=1, keepdims=True), axis=1)
        t = t - (t @ q) @ q.T
        nrm = np.linalg.norm(t, axis=1)
        # drop templates that the background absorbs, or whose rings are under-sampled
        ok = (nrm > 0.15 * full) & (2 * math.pi * LAM * DF_GRID * ks[-1] * dk < 1.3)
        t = t / np.maximum(nrm, 1e-12)[:, None]
        self.templ[key] = (sel, w, q, t, ok)
        return self.templ[key]

    def fit(self, data, px):
        """Return ({(kmax, method): (|df| in m, rho)}, frame statistics)."""
        a = np.asarray(data, dtype=float)
        n = min(a.shape[0], a.shape[1])
        n -= n % 2
        r0, c0 = (a.shape[0] - n) // 2, (a.shape[1] - n) // 2
        a = a[r0:r0 + n, c0:c0 + n]
        med = float(np.median(a))
        mad = 1.4826 * float(np.median(np.abs(a - med)))
        if mad <= 0:
            mad = float(a.std()) or 1.0
        a = np.clip(a, med - 5 * mad, med + 5 * mad)
        idx, cnt, _, win = self._geometry(n)
        a = (a - a.mean()) * win
        p = np.abs(np.fft.fft2(a)).ravel() ** 2
        p = p + 1e-12 * p.mean() + 1e-30
        c = np.maximum(cnt, 1)
        prof = {"logmean": np.log(np.bincount(idx, weights=p) / c + 1e-300),
                "meanlog": np.bincount(idx, weights=np.log(p)) / c}
        out = {}
        for kmax in KMAXS:
            tt = self._templates(n, px, kmax)
            if tt is None:
                continue
            sel, w, q, t, ok = tt
            for meth in METHODS:
                y = prof[meth][sel] * w
                y = y - q @ (q.T @ y)
                ny = float(np.linalg.norm(y))
                if not np.isfinite(ny) or ny <= 0 or not ok.any():
                    continue
                rho = np.where(ok, t @ (y / ny), -1.0)
                i = int(np.argmax(rho))
                df = float(DF_GRID[i])
                if 0 < i < len(rho) - 1 and ok[i - 1] and ok[i + 1]:
                    den = rho[i - 1] - 2 * rho[i] + rho[i + 1]
                    if den < 0:
                        df += 0.5 * (rho[i - 1] - rho[i + 1]) / den * float(DF_GRID[1] - DF_GRID[0])
                    out[(kmax, meth)] = (df, float(rho[i]))
                else:                                   # maximum at the edge of the search range: not a reading
                    out[(kmax, meth)] = (df, 0.0)
        return out, {"median": med, "mad_rel": mad / max(abs(med), 1e-9)}


def _scale_for(csum):
    """Scale of the |defocus| readings implied by the pair sum (1 for 300 kV), or None if implausible."""
    for kv in (300.0, 200.0, 120.0, 80.0):
        c = _wavelength(kv) / LAM
        if 0.970 <= csum / c <= 1.020:
            return c, kv
    return None


def _evaluate_pair(fp, fm, s, rho_min, max_corr):
    """Combine the fits at +s and -s. Returns a dict, or None if no analysis variant is consistent."""
    rows = []
    for cfg in fp:
        if cfg not in fm:
            continue
        ep, rp = fp[cfg]
        em, rm = fm[cfg]
        csum = (ep + em) / (2 * s)
        sc = _scale_for(csum)
        r = None
        if min(rp, rm) >= rho_min and sc is not None:
            r = (em - ep) / (2 * sc[0])
            if abs(r) > max_corr:
                r = None
        print("  pair %.2f/nm %s: E+ %.1f E- %.1f nm, rho %.2f/%.2f, csum %.4f, bias %.1f nm -> %s" % (
            cfg[0] * 1e-9, cfg[1], ep * 1e9, em * 1e9, rp, rm, csum, (ep + em - 2 * s) / 2 * 1e9,
            "rejected" if r is None else "r* %.1f nm" % (r * 1e9)))
        if r is not None:
            rows.append((r, csum, sc[1]))
    if not rows:
        return None
    rs = np.array([x[0] for x in rows])
    r = float(np.median(rs))
    return {"r": r, "n": len(rows), "spread": float(np.median(np.abs(rs - r))),
            "csum": float(np.median([x[1] for x in rows])), "kv": rows[0][2]}


def run(microscope, step_um=5.0, exposure_s=0.2, rho_min=0.6, max_corr_um=3.6, max_frames=14,
        single_bias_nm=-33.6, **_ignored):
    m = microscope
    t0 = time.time()
    tem = m.optics.focusing.tem
    d0 = float(tem.defocus)
    max_corr = max_corr_um * 1e-6
    fitter = ThonFitter()
    log = []                                            # one entry per frame
    state = {"pos": 0, "start": None}

    def next_position():
        if state["pos"] + 1 >= len(STAGE_OFFSETS_UM):
            return False
        if state["start"] is None:
            p = m.specimen.stage.position
            state["start"] = (float(p.x), float(p.y))
        state["pos"] += 1
        ox, oy = STAGE_OFFSETS_UM[state["pos"]]
        print("stage: move to offset (%.1f, %.1f) um" % (ox, oy))
        m.specimen.stage.absolute_move(StagePosition(x=state["start"][0] + ox * 1e-6,
                                                     y=state["start"][1] + oy * 1e-6))
        time.sleep(0.3)
        return True

    def frame(r):
        tem.defocus = d0 + r
        img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exposure_s)
        px = float(img.metadata.binary_result.pixel_size.x)
        fits, st = fitter.fit(img.data, px)
        good = [c for c in fits if fits[c][1] >= rho_min]
        best = max(fits, key=lambda c: fits[c][1]) if fits else None
        e, rho = fits[best] if best else (float("nan"), 0.0)
        log.append({"r": r, "fits": fits, "n_good": len(good), "best_rho": rho, "best_df": e,
                    "pos": state["pos"], "px": px})
        print("frame %d: r %+.2f um, pixel %.4f nm, median %.1f, MAD/median %.4f, |df| %.1f nm, rho %.2f, "
              "good variants %d/%d, t %.1f s" % (len(log), r * 1e6, px * 1e9, st["median"], st["mad_rel"],
                                                 e * 1e9, rho, len(good), len(fits), time.time() - t0))
        return fits, len(good) >= 2

    def measure(r):
        """Frame at lens offset r; on weak rings (vacuum, particles only) move the stage and repeat."""
        while len(log) < max_frames:
            fits, ok = frame(r)
            if ok:
                return fits
            print("  weak rings: vacuum or a poor area")
            if not next_position():
                return None
        return None

    result, candidate = None, None
    target = d0
    method = "none"
    finished = False
    try:
        for k, s_um in enumerate((step_um, step_um + 1.0, step_um + 0.5)):
            if len(log) + 2 > max_frames:
                break
            if k > 0:
                print("round %d: repeat with S = %.1f um" % (k + 1, s_um))
                next_position()
            s = s_um * 1e-6
            fp = measure(+s)
            if fp is None:
                break
            fm = measure(-s)
            if fm is None:
                break
            res = _evaluate_pair(fp, fm, s, rho_min, max_corr)
            if res is None:
                print("pair inconsistent")
                continue
            print("pair: r* %.1f nm, spread %.1f nm, %d variants, csum %.4f" % (
                res["r"] * 1e9, res["spread"] * 1e9, res["n"], res["csum"]))
            if candidate is None or (-res["n"], res["spread"]) < (-candidate["n"], candidate["spread"]):
                candidate = res
            if res["n"] >= 2 and res["spread"] <= 30e-9:
                result = res
                break

        if result is not None:
            target, method = d0 + result["r"], "pair"
        elif candidate is not None:
            target, method = d0 + candidate["r"], "pair_unconfirmed"
        else:
            # last resort: the best single frame, with the approximate estimator bias
            b = single_bias_nm * 1e-9
            for e in sorted(log, key=lambda q: -q["best_rho"]):
                if e["best_rho"] < rho_min:
                    break
                mag = e["best_df"] - b
                r = e["r"] - mag if e["r"] > 0 else e["r"] + mag
                if abs(r) <= max_corr:
                    target, method = d0 + r, "single"
                    break
        finished = True
    finally:
        # always leave the lens at the best known value (the start value if nothing was measured)
        tem.defocus = target if finished else d0
        if state["start"] is not None:
            m.specimen.stage.absolute_move(StagePosition(x=state["start"][0], y=state["start"][1]))

    final = float(tem.defocus)
    used = result or candidate
    print("done: method %s, defocus %.1f -> %.1f nm, %d frames, %.1f s" % (
        method, d0 * 1e9, final * 1e9, len(log), time.time() - t0))
    return {
        "method": method,
        "verified": method == "pair",
        "start_readback_nm": d0 * 1e9,
        "final_readback_nm": final * 1e9,
        "correction_nm": (target - d0) * 1e9,
        "estimated_start_defocus_nm": -(target - d0) * 1e9 if method != "none" else None,
        "pair_scale": used["csum"] if used else None,
        "pair_spread_nm": used["spread"] * 1e9 if used else None,
        "pair_variants": used["n"] if used else 0,
        "assumed_kv": used["kv"] if used else 300.0,
        "frames": len(log),
        "stage_moves": state["pos"],
        "readings": [{"offset_um": e["r"] * 1e6, "best_rho": e["best_rho"], "best_abs_defocus_nm": e["best_df"] * 1e9,
                      "stage_position": e["pos"],
                      "variants": {"%.2f_%s" % (c[0] * 1e-9, c[1]): [round(v[0] * 1e9, 1), round(v[1], 3)]
                                   for c, v in e["fits"].items()}} for e in log],
        "elapsed_s": time.time() - t0,
    }
```