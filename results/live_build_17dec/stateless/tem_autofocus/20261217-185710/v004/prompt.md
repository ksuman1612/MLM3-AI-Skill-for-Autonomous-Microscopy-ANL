Repair the skill for the task `tem_autofocus`. This is iteration 4.

## Attempts so far

- v001: train 3/3, holdout 3/3, stress 3/9, mean final error 16.46, mean 1.8 s - stress 3/9
    change made: **Status:** this first version has not been run. It relies on the facts in your lessons, and I flag what needs checking below.
- v002: train 3/3, holdout 3/3, stress 2/9, mean final error 8.053, mean 2.1 s - stress 2/9
    change made: **Diagnosis**
- v003: train 3/3, holdout 3/3, stress 4/9, mean final error 9.211, mean 1.4 s - stress 4/9
    change made: **Diagnosis** (from the logs only; I could not run v003 here)



## The version just tested (v003)

```python
"""TEM autofocus from Thon rings at two known, large defocus offsets (+S and -S).

The start defocus D0 is within about +-3 um, so at +S and -S (S = 5 um) the sign of the defocus is known and
the rings are well developed:  E+ = S + D0,  E- = S - D0.  (E+ + E-)/(2S) = 1 is a built-in check.

If that pair is not clean, every plausible D0 is tested with a new pair at +-3.5 um around it (few rings, no
ambiguity), followed by a joint signed fit of defocus and amplitude-contrast phase. Spectra are analysed for the
whole frame, for agreeing tiles, and along the direction of the strongest edge. In a large hole the stage walks out
to the specimen edge."""
import math
import time

import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Bring the objective lens to true focus from Thon-ring fits at known defocus offsets.",
         "parameters": {"step_um": 5.0, "refine_um": 3.5, "exposure_s": 0.2, "ht_kv": 300.0, "rho_good": 0.8,
                        "csum_tol": 0.025, "bias_nm": -40.0, "max_d0_um": 3.6, "settle_s": 0.1,
                        "max_frames": 44, "max_time_s": 120.0}}

DF_STEP = 12.5e-9
DF_GRID = np.arange(0.3e-6, 11.0e-6, DF_STEP)      # |defocus| candidates (m)
PHASE = 0.07                                       # phase of the unsigned template (rad); causes the -40 nm bias
K_MIN, K_MAX = 0.15e9, 1.15e9                      # fit band (1/m)
TILE, HOP = 128, 64                                # tile analysis (px)
PHIS = np.linspace(-0.6, 1.2, 91)                  # signed phase grid of the joint fit; contains 0
SOURCES = ("whole", "tile", "edge")


def _wavelength(kv):
    v = kv * 1e3
    return 12.2643e-10 / math.sqrt(v * (1.0 + 0.978476e-6 * v))


def _square(data):
    a = np.asarray(data, dtype=float)
    n = min(a.shape[0], a.shape[1])
    r0, c0 = (a.shape[0] - n) // 2, (a.shape[1] - n) // 2
    return a[r0:r0 + n, c0:c0 + n], n


def _freq(n):
    ky = np.fft.fftfreq(n) * n
    kx = np.fft.rfftfreq(n) * n
    return ky[:, None] + 0 * kx[None, :], kx[None, :] + 0 * ky[:, None]


def _frame_spectrum(data):
    """Power spectrum of the whole frame, with the gold particles clipped."""
    a, n = _square(data)
    med = float(np.median(a))
    sig = 1.4826 * float(np.median(np.abs(a - med)))
    if sig <= 0:
        sig = float(a.std())
    if sig > 0:
        a = np.clip(a, med - 5 * sig, med + 5 * sig)
    a = a - a.mean()
    win = np.hanning(n)
    return np.abs(np.fft.rfft2(a * win[:, None] * win[None, :])) ** 2, n


def _radial(spec, use, r2, n):
    """k^2 (in samples^2), mean power and sample count of every non-empty ring."""
    nb = n // 2
    idx = np.rint(np.sqrt(r2[use])).astype(int)
    cnt = np.bincount(idx, minlength=nb + 1)[:nb].astype(float)
    p = np.bincount(idx, weights=spec[use], minlength=nb + 1)[:nb]
    k2 = np.bincount(idx, weights=r2[use], minlength=nb + 1)[:nb]
    ok = cnt > 0
    return k2[ok] / cnt[ok], p[ok] / cnt[ok], cnt[ok]


def _band(k, dk, px):
    return (k >= max(K_MIN, 4 * dk)) & (k <= min(K_MAX, 0.72 * 0.5 / px))


def _background(k, w):
    x = 2 * (k - k[0]) / (k[-1] - k[0]) - 1
    q, _ = np.linalg.qr(w[:, None] * np.vander(x, 5))     # degree-4 background, weighted
    return q


def _templates(k2, w, q, dk, lam):
    t = np.sin(math.pi * lam * DF_GRID[:, None] * k2[None, :] + PHASE) ** 2 * w[None, :]
    t = t - (t @ q) @ q.T
    t = t / np.maximum(np.sqrt((t ** 2).sum(axis=1)), 1e-30)[:, None]
    ring_px = 1.0 / (2 * lam * DF_GRID * math.sqrt(k2[-1])) / dk     # ring period at the band edge, in samples
    return t, ring_px >= 2.3


def _peak(curve):
    i = int(np.argmax(curve))
    df = float(DF_GRID[i])
    if 0 < i < curve.size - 1:
        y0, y1, y2 = curve[i - 1], curve[i], curve[i + 1]
        c = y0 - 2 * y1 + y2
        if c < 0:
            df += float(np.clip(0.5 * (y0 - y2) / c, -1, 1)) * DF_STEP
    return df, float(curve[i])


def _none():
    return {"df": float("nan"), "rho": 0.0, "ok": False, "prof": None}


def _fit_profile(k2, p, cnt, dk, px, lam, lo, hi):
    """Unsigned |defocus| fit of one radial profile (k2 in 1/m^2)."""
    out = _none()
    sel = _band(np.sqrt(k2), dk, px) & (p > 0)
    if int(sel.sum()) < 25:
        return out
    k2s, w = k2[sel], np.sqrt(cnt[sel])
    q = _background(np.sqrt(k2s), w)
    y = w * np.log(p[sel])
    y = y - q @ (q.T @ y)
    y = y / max(float(np.sqrt((y ** 2).sum())), 1e-30)
    t, sampled = _templates(k2s, w, q, dk, lam)
    curve = np.where(sampled & (DF_GRID >= lo) & (DF_GRID <= hi), t @ y, 0.0)
    out["df"], out["rho"] = _peak(curve)
    out["prof"] = {"k2": k2s, "w": w, "q": q, "y": y}
    return out


def _whole_fit(spec, n, px, lam, lo, hi):
    fy, fx = _freq(n)
    r2 = fy ** 2 + fx ** 2
    k2, p, cnt = _radial(spec, (fy != 0) & (fx != 0), r2, n)
    dk = 1.0 / (n * px)
    k2 = k2 * dk ** 2
    out = _fit_profile(k2, p, cnt, dk, px, lam, lo, hi)
    out["ok"] = out["rho"] >= 0.6
    k, nyq = np.sqrt(k2), 0.5 / px
    low = (k >= K_MIN) & (k <= 0.35 * nyq)
    high = (k >= 0.85 * nyq) & (k <= nyq)
    out["flat"] = 1.0
    if low.any() and high.any():
        out["flat"] = float(p[low].mean() / max(p[high].mean(), 1e-30))
    return out


def _edge_fit(spec, n, px, lam, lo, hi):
    """Fit along the direction in which the spectrum is strongest: the Fresnel fringes of a straight edge."""
    fy, fx = _freq(n)
    r2 = fy ** 2 + fx ** 2
    dk = 1.0 / (n * px)
    k = np.sqrt(r2) * dk
    ang = np.degrees(np.arctan2(fy, fx)) % 180.0
    band = (k >= K_MIN) & (k <= 0.45 / px * 0.6)
    ib = (ang[band] / 4.0).astype(int) % 45
    num = np.bincount(ib, weights=(spec * r2)[band], minlength=45)
    den = np.maximum(np.bincount(ib, minlength=45), 1)
    mean = num / den
    i = int(np.argmax(mean))
    aniso = float(mean[i] / max(float(np.median(mean)), 1e-30))
    vec = sum(mean[(i + j) % 45] * np.exp(2j * math.radians((i + j) * 4.0 + 2.0)) for j in (-1, 0, 1))
    direction = (math.degrees(float(np.angle(vec))) / 2.0) % 180.0
    off = np.abs((ang - direction + 90.0) % 180.0 - 90.0)
    k2, p, cnt = _radial(spec, (off <= 6.0) & (r2 > 0), r2, n)
    out = _fit_profile(k2 * dk ** 2, p, cnt, dk, px, lam, lo, hi)
    out.update({"aniso": aniso, "ok": bool(aniso >= 2.5 and out["rho"] >= 0.6)})
    return out


def _tile_fit(data, px, lam, lo, hi):
    """Fit |defocus| from the small tiles that agree with each other."""
    out = _none()
    out.update({"n_film": 0, "n_in": 0})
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
    fy, fx = _freq(TILE)
    r2, use = fy ** 2 + fx ** 2, (fy != 0) & (fx != 0)
    rad = [_radial(s, use, r2, TILE) for s in spec]
    dk = 1.0 / (TILE * px)
    k2, cnt = rad[0][0] * dk ** 2, rad[0][2]
    prof = np.maximum(np.stack([q[1] for q in rad]), 1e-30)
    k, nyq = np.sqrt(k2), 0.5 / px
    sel = _band(k, dk, px)
    low = (k >= K_MIN) & (k <= 0.35 * nyq)
    high = (k >= 0.85 * nyq) & (k <= nyq)
    if int(sel.sum()) < 18 or not low.any() or not high.any():
        return out
    film = prof[:, low].mean(axis=1) / prof[:, high].mean(axis=1) > 1.3
    out["n_film"] = int(film.sum())
    if out["n_film"] < 3:
        return out
    k2s, w = k2[sel], np.sqrt(cnt[sel])
    q = _background(np.sqrt(k2s), w)
    t, sampled = _templates(k2s, w, q, dk, lam)
    allowed = sampled & (DF_GRID >= lo) & (DF_GRID <= hi)
    if not allowed.any():
        return out
    y = np.log(prof[film][:, sel]) * w[None, :]
    y = y - (y @ q) @ q.T
    y = y / np.maximum(np.sqrt((y ** 2).sum(axis=1)), 1e-30)[:, None]
    rho_t = np.where(allowed[None, :], y @ t.T, 0.0)
    i0 = int(np.argmax((np.clip(rho_t, 0, None) ** 2).mean(axis=0)))
    inl = rho_t[:, i0] >= np.maximum(0.35, 0.8 * rho_t.max(axis=1))
    out["n_in"] = int(inl.sum())
    if out["n_in"] < 1:
        return out
    yc = y[inl].mean(axis=0)
    yc = yc / max(float(np.sqrt((yc ** 2).sum())), 1e-30)
    out["df"], out["rho"] = _peak(np.where(allowed, t @ yc, 0.0))
    out["prof"] = {"k2": k2s, "w": w, "q": q, "y": yc}
    out["ok"] = bool(out["n_in"] >= 3 and out["rho"] >= 0.55)
    return out


def _signed_fit(items, centre, lam, half=0.7e-6, step=5e-9):
    """Joint fit of D0 and a signed phase phi: spectrum ~ sin^2(pi*lam*k^2*(r + D0) + phi), same phi in all frames.
    phi > 0 (amplitude contrast) lengthens |defocus| on the positive side and shortens it on the negative side."""
    d = np.arange(centre - half, centre + half + step / 2, step)
    c2, s2 = np.cos(2 * PHIS)[None, :], np.sin(2 * PHIS)[None, :]
    score = np.zeros((d.size, PHIS.size))
    n_pts = 0
    for r, pr in items:
        a = 2 * math.pi * lam * (d[:, None] + r) * pr["k2"][None, :]
        c = -np.cos(a) * pr["w"][None, :]
        s = np.sin(a) * pr["w"][None, :]
        c = c - (c @ pr["q"]) @ pr["q"].T
        s = s - (s @ pr["q"]) @ pr["q"].T
        num = c2 * (c @ pr["y"])[:, None] + s2 * (s @ pr["y"])[:, None]
        den = (c2 ** 2 * (c * c).sum(axis=1)[:, None] + s2 ** 2 * (s * s).sum(axis=1)[:, None]
               + 2 * c2 * s2 * (c * s).sum(axis=1)[:, None])
        score += num / np.sqrt(np.maximum(den, 1e-30)) / len(items)
        n_pts += pr["y"].size

    def best(col):
        i = int(np.argmax(col))
        v = float(d[i])
        if 0 < i < d.size - 1:
            cc = col[i - 1] - 2 * col[i] + col[i + 1]
            if cc < 0:
                v += float(np.clip(0.5 * (col[i - 1] - col[i + 1]) / cc, -1, 1)) * step
        return v, float(col[i]), 0 < i < d.size - 1

    j0 = int(np.argmin(np.abs(PHIS)))
    d_fix, s_fix, _ = best(score[:, j0])
    j = int(np.argmax(score.max(axis=0)))
    d_free, s_free, inside = best(score[:, j])
    phi = float(PHIS[j])
    gain = (s_free ** 2 - s_fix ** 2) * n_pts / max(1 - s_free ** 2, 1e-6)
    use_free = bool(inside and 0 < j < PHIS.size - 1 and phi > 0.12 and gain > 16)
    return {"d0": d_free if use_free else d_fix, "score": s_free if use_free else s_fix, "free": use_free,
            "d_fix": d_fix, "s_fix": s_fix, "d_free": d_free, "s_free": s_free, "phi": phi, "gain": float(gain)}


def run(microscope, step_um=5.0, refine_um=3.5, exposure_s=0.2, ht_kv=300.0, rho_good=0.8, csum_tol=0.025,
        bias_nm=-40.0, max_d0_um=3.6, settle_s=0.1, max_frames=44, max_time_s=120.0, **_ignored):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    lam = _wavelength(ht_kv)
    s, h = step_um * 1e-6, refine_um * 1e-6
    bias, max_d0 = bias_nm * 1e-9, max_d0_um * 1e-6
    d_start = float(foc.defocus)
    target = d_start                                      # written in `finally`, whatever happens
    frames, refines, unverified, notes = [], [], [], []
    st = {"d0": None, "method": "none", "verified": False, "csum": None, "stage0": None, "offset": (0.0, 0.0),
          "vac_rate": None}

    def budget(n=2):
        return len(frames) + n <= max_frames and time.time() - t0 < max_time_s

    def measure(r, expo, lo, hi):
        foc.defocus = float(d_start + r)
        if settle_s > 0:
            time.sleep(settle_s)
        img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, expo)
        px = float(img.metadata.binary_result.pixel_size.x)
        data = np.asarray(img.data)
        spec, n = _frame_spectrum(data)
        f = {"r": float(r), "px": px, "n": n, "data": data, "spec": spec, "lo": lo, "hi": hi,
             "rate": float(data.mean()) / expo, "offset": st["offset"],
             "whole": _whole_fit(spec, n, px, lam, lo, hi), "tile": None, "edge": None}
        frames.append(f)
        print("frame %d: at (%.2f, %.2f) r=%+.2f um |df|=%.0f rho=%.3f flat=%.2f rate=%.0f px=%.3f nm t=%.1fs" % (
            len(frames), f["offset"][0], f["offset"][1], r * 1e6, f["whole"]["df"] * 1e9, f["whole"]["rho"],
            f["whole"]["flat"], f["rate"], px * 1e9, time.time() - t0))
        return f

    def analyse(f):
        if f["tile"] is None:
            f["tile"] = _tile_fit(f["data"], f["px"], lam, f["lo"], f["hi"])
            f["edge"] = _edge_fit(f["spec"], f["n"], f["px"], lam, f["lo"], f["hi"])
            print("  tile |df|=%.0f rho=%.2f film/in=%d/%d; edge |df|=%.0f rho=%.2f aniso=%.1f" % (
                f["tile"]["df"] * 1e9, f["tile"]["rho"], f["tile"]["n_film"], f["tile"]["n_in"],
                f["edge"]["df"] * 1e9, f["edge"]["rho"], f["edge"]["aniso"]))

    def go(ox, oy):
        if st["stage0"] is None:
            p = m.specimen.stage.position
            st["stage0"] = (float(p.x), float(p.y))
        m.specimen.stage.absolute_move(StagePosition(x=st["stage0"][0] + ox * 1e-6, y=st["stage0"][1] + oy * 1e-6))
        st["offset"] = (ox, oy)

    def refine(dc, expo):
        """Test the candidate dc with a pair at +-h around it; accept and refine it if both frames agree."""
        fa = measure(-dc + h, expo, h - 1.3e-6, h + 1.3e-6)
        fb = measure(-dc - h, expo, h - 1.3e-6, h + 1.3e-6)
        analyse(fa)
        analyse(fb)
        best = None
        for src in SOURCES:
            a, b = fa[src], fb[src]
            if not (a["ok"] and b["ok"]):
                continue
            total = (a["df"] + b["df"]) / (2 * h)
            centre = dc + 0.5 * (a["df"] - b["df"])
            if abs(total - 1) > 0.08 or abs(centre) > max_d0:
                print("  refine %s: rejected, sum=%.3f D0=%.0f nm" % (src, total, centre * 1e9))
                continue
            j = _signed_fit([(fa["r"], a["prof"]), (fb["r"], b["prof"])], centre, lam)
            print("  refine %s: sum=%.3f diff D0=%.0f | phi=0: D0=%.0f (%.3f) | phi=%.2f: D0=%.0f (%.3f) gain=%.0f" % (
                src, total, centre * 1e9, j["d_fix"] * 1e9, j["s_fix"], j["phi"], j["d_free"] * 1e9, j["s_free"],
                j["gain"]))
            refines.append({"src": src, "sum": round(total, 4), "D_diff": round(centre * 1e9),
                            "D_fix": round(j["d_fix"] * 1e9), "s_fix": round(j["s_fix"], 3),
                            "D_free": round(j["d_free"] * 1e9), "s_free": round(j["s_free"], 3),
                            "phi": round(j["phi"], 2), "gain": round(j["gain"])})
            if best is None or j["score"] > best[0]["score"]:
                best = (j, src, total)
        if best is None:
            return False
        j, src, total = best
        if j["score"] < 0.6 or abs(j["d0"]) > max_d0:
            unverified.append((j["score"], j["d0"]))
            return False
        st.update({"d0": j["d0"], "method": "refined_%s%s" % (src, "_phase" if j["free"] else ""),
                   "verified": True, "csum": total})
        return True

    def visit(ox, oy, expo):
        """Measure at one stage position. Returns 'done', 'vacuum', 'solid' (no texture, not vacuum) or 'weak'."""
        if (ox, oy) != st["offset"]:
            go(ox, oy)
        lo, hi = s - max_d0, s + max_d0
        fp = measure(+s, expo, lo, hi)
        if not fp["whole"]["ok"]:
            analyse(fp)
            if fp["whole"]["flat"] < 1.3 and fp["tile"]["n_film"] < 3 and fp["edge"]["aniso"] < 2.5:
                if st["vac_rate"] is None:
                    st["vac_rate"] = fp["rate"]
                return "vacuum" if abs(fp["rate"] / st["vac_rate"] - 1) < 0.0015 else "solid"
        fm = measure(-s, expo, lo, hi)

        wp, wm = fp["whole"], fm["whole"]
        if min(wp["rho"], wm["rho"]) >= rho_good:
            ep, em = wp["df"] - bias, wm["df"] - bias
            csum = (ep + em) / (2 * s)
            if min(ep, em) >= 3.0e-6:
                d = 0.5 * (ep - em)
            else:                                         # few rings in the short one: trust the long one
                d = ep - s if ep > em else s - em
            print("pair: D0=%+.1f nm csum=%.4f" % (d * 1e9, csum))
            if abs(csum - 1) <= csum_tol and abs(d) <= max_d0:
                st.update({"d0": d, "method": "pair", "verified": True, "csum": csum})
                return "done"

        analyse(fp)
        analyse(fm)
        found = []
        for src in SOURCES:
            a, b = fp[src], fm[src]
            if a["ok"] and b["ok"] and abs((a["df"] + b["df"]) / (2 * s) - 1) <= 0.05:
                found.append((1 + min(a["rho"], b["rho"]), 0.5 * (a["df"] - b["df"])))
            if a["ok"]:
                found.append((a["rho"], a["df"] - s))
            if b["ok"]:
                found.append((b["rho"], s - b["df"]))
        tested = []
        for score, d in sorted(found, key=lambda q: -q[0]):
            if abs(d) > max_d0 or any(abs(d - q) < 0.3e-6 for q in tested):
                continue
            unverified.append((0.5 * score, d))
            if len(tested) >= 2 or not budget():
                break
            tested.append(d)
            print("testing candidate D0=%+.0f nm (score %.2f)" % (d * 1e9, score))
            if refine(d, max(expo, 2 * exposure_s)):
                return "done"
        return "weak"

    def walk(ux, uy, expo):
        """From inside a large hole: go out until the specimen appears, then search back to its thin edge."""
        lo, hi = 0.0, None
        for dist in (4.0, 7.0, 10.0, 13.0, 16.0, 19.0, 22.0, 26.0, 32.0, 40.0, 50.0):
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
        while hi - lo > 0.12 and budget():
            mid = lo + 0.35 * (hi - lo)                   # vacuum side: thin specimen, and quick frames
            state = visit(ux * mid, uy * mid, expo)
            if state == "done":
                return
            if state == "vacuum":
                lo = mid
            else:
                hi = mid
        notes.append("walk (%g, %g): edge at %.2f-%.2f um, not usable" % (ux, uy, lo, hi))

    near = [(1.5, 0.5), (-1.0, 1.8), (-2.0, -2.0), (2.5, -2.0), (0.8, -3.0), (-3.2, 0.4)]
    expo2 = 2 * exposure_s
    try:
        try:
            states = [visit(0.0, 0.0, exposure_s)]
            for ox, oy in near:
                if st["d0"] is not None or not budget():
                    break
                if len(states) == 3 and all(q in ("vacuum", "solid") for q in states):
                    print("three positions without texture: walking out to the specimen edge")
                    for ux, uy in ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)):
                        if st["d0"] is None and budget():
                            walk(ux, uy, expo2)
                    if st["d0"] is not None or not budget():
                        break
                states.append(visit(ox, oy, expo2))
        except Exception as exc:                          # keep what was measured so far
            notes.append("search stopped: %s" % str(exc)[:120])
            print(notes[-1])

        if st["d0"] is None and unverified:
            best = max(unverified, key=lambda q: q[0])
            st.update({"d0": float(best[1]), "method": "unverified_candidate"})
        if st["d0"] is not None:
            target = d_start - st["d0"]
        elif st["offset"] != (0.0, 0.0):
            go(0.0, 0.0)
    finally:
        foc.defocus = float(target)

    final = float(foc.defocus)
    print("done: method=%s verified=%s D0=%s final readback=%.1f nm, %d frames, %.1f s" % (
        st["method"], st["verified"], None if st["d0"] is None else "%.1f nm" % (st["d0"] * 1e9), final * 1e9,
        len(frames), time.time() - t0))

    def brief(f):
        o = {"at": [round(v, 2) for v in f["offset"]], "r": round(f["r"] * 1e9), "rate": round(f["rate"]),
             "flat": round(f["whole"]["flat"], 2)}
        for src in SOURCES:
            g = f[src]
            if g is not None and math.isfinite(g["df"]):
                o[src] = [round(g["df"] * 1e9), round(g["rho"], 2)]
        return o

    return {
        "method": st["method"],
        "verified": st["verified"],
        "start_defocus_estimate_nm": None if st["d0"] is None else st["d0"] * 1e9,
        "final_defocus_readback_nm": final * 1e9,
        "start_defocus_readback_nm": d_start * 1e9,
        "n_frames": len(frames),
        "pair_csum": st["csum"],
        "refine": refines[-4:],
        "stage_offset_um": list(st["offset"]),
        "notes": notes,
        "frames": [brief(f) for f in frames],
        "elapsed_s": time.time() - t0,
    }

```

## What happened

### seed 1: PASS in 1.4 s
check (ground truth): {"defocus_nm": 13.004354978499507}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 853.3844670564013, "final_defocus_readback_nm": -853.3844670564011, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 0.9979323607250531, "refine": [], "stage_offset_um": [0.0, 0.0], "notes": [], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 63276, "flat": 10.55, "whole": [5803, 0.96]}, {"at": [0.0, 0.0], "r": -5000, "rate": 53218, "flat": 9.88, "whole": [4096, 0.94]}], "elapsed_s": 1.4281139373779297}

### seed 2: PASS in 1.5 s
check (ground truth): {"defocus_nm": -4.216888450953847}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": -2531.3209862863914, "final_defocus_readback_nm": 2531.3209862863914, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 1.0024682513884402, "refine": [], "stage_offset_um": [0.0, 0.0], "notes": [], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 59519, "flat": 6.26, "whole": [2453, 0.92]}, {"at": [0.0, 0.0], "r": -5000, "rate": 50334, "flat": 9.64, "whole": [7491, 0.94]}], "elapsed_s": 1.4863500595092773}

### seed 3: PASS in 1.4 s
check (ground truth): {"defocus_nm": 10.410721790271689}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 2498.795439375222, "final_defocus_readback_nm": -2498.795439375222, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 1.0033200587673563, "refine": [], "stage_offset_um": [0.0, 0.0], "notes": [], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 65170, "flat": 10.91, "whole": [7459, 0.95]}, {"at": [0.0, 0.0], "r": -5000, "rate": 54672, "flat": 7.24, "whole": [2494, 0.91]}], "elapsed_s": 1.4184479713439941}

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 1.4 s

### stress cases (harder starts): 4/9 passed; the failures:

### seed 1 (stress case {"seed": 1, "specimen": "MgO_cubes_on_lacey"}): FAIL in 5.8 s
check (ground truth): {"defocus_nm": 3596.750610329395}
returned: {"method": "refined_tile", "verified": true, "start_defocus_estimate_nm": -2736.3559307248906, "final_defocus_readback_nm": 2248.4125159126024, "start_defocus_readback_nm": -487.9434148122888, "n_frames": 8, "pair_csum": 1.002570369686202, "refine": [{"src": "tile", "sum": 1.0643, "D_diff": 1191, "D_fix": 1165, "s_fix": 0.492, "D_free": 981, "s_free": 0.498, "phi": 0.24, "gain": 1}, {"src": "tile", "sum": 1.0026, "D_diff": -2751, "D_fix": -2736, "s_fix": 0.706, "D_free": -2430, "s_free": 0.72, "phi": -0.42, "gain": 3}], "stage_offset_um": [-1.0, 1.8], "notes": [], "frames": [{"at": [0.0, 0.0],
log (skill's prints, tail):
```
frame 1: at (0.00, 0.00) r=+5.00 um |df|=4140 rho=0.202 flat=1.03 rate=63308 px=0.609 nm t=0.6s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=7010 rho=0.23 aniso=1.4
frame 2: at (1.50, 0.50) r=+5.00 um |df|=7873 rho=0.314 flat=1.06 rate=63432 px=0.609 nm t=1.5s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=6968 rho=0.24 aniso=1.2
frame 3: at (-1.00, 1.80) r=+5.00 um |df|=2805 rho=0.377 flat=6.75 rate=64014 px=0.609 nm t=2.2s
  tile |df|=2835 rho=0.58 film/in=13/7; edge |df|=2786 rho=0.39 aniso=122.4
frame 4: at (-1.00, 1.80) r=-5.00 um |df|=1469 rho=0.407 flat=6.60 rate=53642 px=0.609 nm t=2.9s
  tile |df|=4063 rho=0.71 film/in=13/12; edge |df|=3958 rho=0.38 aniso=61.0
testing candidate D0=+937 nm (score 0.71)
frame 5: at (-1.00, 1.80) r=+2.56 um |df|=3972 rho=0.490 flat=8.37 rate=60958 px=0.609 nm t=3.6s
frame 6: at (-1.00, 1.80) r=-4.44 um |df|=3690 rho=0.250 flat=5.69 rate=54062 px=0.609 nm t=4.2s
  tile |df|=3979 rho=0.67 film/in=13/11; edge |df|=3988 rho=0.44 aniso=79.6
  tile |df|=3471 rho=0.60 film/in=13/9; edge |df|=3525 rho=0.20 aniso=63.1
  refine tile: sum=1.064 diff D0=1191 | phi=0: D0=1165 (0.492) | phi=0.24: D0=981 (0.498) gain=1
testing candidate D0=-2165 nm (score 0.58)
frame 7: at (-1.00, 1.80) r=+5.67 um |df|=2840 rho=0.393 flat=6.61 rate=64934 px=0.609 nm t=4.9s
frame 8: at (-1.00, 1.80) r=-1.33 um |df|=4092 rho=0.625 flat=2.43 rate=56653 px=0.609 nm t=5.5s
  tile |df|=2924 rho=0.71 film/in=13/7; edge |df|=2874 rho=0.40 aniso=124.0
  tile |df|=4094 rho=0.74 film/in=11/10; edge |df|=4059 rho=0.45 aniso=22.4
  refine tile: sum=1.003 diff D0=-2751 | phi=0: D0=-2736 (0.706) | phi=-0.42: D0=-2430 (0.720) gain=3
done: method=refined_tile verified=True D0=-2736.4 nm final readback=2248.4 nm, 8 frames, 5.8 s
```
microscope calls: 22 total, 8 frames; most used: set m.optics.focusing.tem.defocus x9 (0.86s), call m.acquisition.acquire_camera_image x8 (3.42s), get m.optics.focusing.tem.defocus x2 (0.08s), call m.specimen.stage.absolute_move x2 (0.2s), get m.specimen.stage.position x1 (0.03s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=-9.440829e-07, y=3.60185)  [0.10s]
set  m.optics.focusing.tem.defocus = 4.512056585187711e-06  [0.07s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.43s]
set  m.optics.focusing.tem.defocus = -5.487943414812288e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.44s]
set  m.optics.focusing.tem.defocus = 2.074888705610437e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.41s]
set  m.optics.focusing.tem.defocus = -4.925111294389563e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.45s]
set  m.optics.focusing.tem.defocus = 5.177262938348811e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.41s]
set  m.optics.focusing.tem.defocus = -1.8227370616511892e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.41s]
set  m.optics.focusing.tem.defocus = 2.248412515912602e-06  [0.13s]
get  m.optics.focusing.tem.defocus  [0.04s]
```

### seed 2 (stress case {"seed": 2, "specimen": "MgO_cubes_on_lacey"}): FAIL in 2.8 s
check (ground truth): {"defocus_nm": 326.1414547173914}
returned: {"method": "refined_tile_phase", "verified": true, "start_defocus_estimate_nm": -2855.7067868549448, "final_defocus_readback_nm": 875.7773495241614, "start_defocus_readback_nm": -1979.9294373307835, "n_frames": 4, "pair_csum": 1.0531224381830018, "refine": [{"src": "whole", "sum": 1.0529, "D_diff": -2244, "D_fix": -2258, "s_fix": 0.606, "D_free": -2730, "s_free": 0.65, "phi": 0.6, "gain": 27}, {"src": "tile", "sum": 1.0531, "D_diff": -2318, "D_fix": -2304, "s_fix": 0.749, "D_free": -2856, "s_free": 0.825, "phi": 0.72, "gain": 26}], "stage_offset_um": [0.0, 0.0], "notes": [], "frames": [{"at": 
log (skill's prints, tail):
```
frame 1: at (0.00, 0.00) r=+5.00 um |df|=6466 rho=0.314 flat=3.89 rate=59759 px=0.609 nm t=0.6s
  tile |df|=2705 rho=0.89 film/in=13/8; edge |df|=2936 rho=0.64 aniso=3.6
frame 2: at (0.00, 0.00) r=-5.00 um |df|=3969 rho=0.597 flat=5.99 rate=50964 px=0.609 nm t=1.4s
  tile |df|=1601 rho=0.74 film/in=16/11; edge |df|=6949 rho=0.63 aniso=14.6
testing candidate D0=-2006 nm (score 1.63)
frame 3: at (0.00, 0.00) r=+5.51 um |df|=3447 rho=0.653 flat=3.59 rate=60323 px=0.609 nm t=2.0s
frame 4: at (0.00, 0.00) r=-1.49 um |df|=3923 rho=0.798 flat=3.95 rate=53643 px=0.609 nm t=2.6s
  tile |df|=3374 rho=0.95 film/in=14/11; edge |df|=3418 rho=0.49 aniso=4.5
  tile |df|=3998 rho=0.88 film/in=13/12; edge |df|=3763 rho=0.53 aniso=8.8
  refine whole: sum=1.053 diff D0=-2244 | phi=0: D0=-2258 (0.606) | phi=0.60: D0=-2730 (0.650) gain=27
  refine tile: sum=1.053 diff D0=-2318 | phi=0: D0=-2304 (0.749) | phi=0.72: D0=-2856 (0.825) gain=26
done: method=refined_tile_phase verified=True D0=-2855.7 nm final readback=875.8 nm, 4 frames, 2.8 s
```
microscope calls: 11 total, 4 frames; most used: set m.optics.focusing.tem.defocus x5 (0.38s), call m.acquisition.acquire_camera_image x4 (1.76s), get m.optics.focusing.tem.defocus x2 (0.06s)
last calls:
```
get  m.optics.focusing.tem.defocus  [0.03s]
set  m.optics.focusing.tem.defocus = 3.020070562669216e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.2)  [0.39s]
set  m.optics.focusing.tem.defocus = -6.979929437330783e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.2)  [0.50s]
set  m.optics.focusing.tem.defocus = 3.526239994089268e-06  [0.06s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.41s]
set  m.optics.focusing.tem.defocus = -3.4737600059107313e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.46s]
set  m.optics.focusing.tem.defocus = 8.757773495241614e-07  [0.07s]
get  m.optics.focusing.tem.defocus  [0.03s]
```

### seed 1 (stress case {"seed": 1, "specimen": "SrTiO3_ion_milled"}): FAIL in 135.9 s
check (ground truth): {"defocus_nm": 4108.139899197945}
returned: {"method": "unverified_candidate", "verified": false, "start_defocus_estimate_nm": -3247.714770807277, "final_defocus_readback_nm": 2759.7647673789743, "start_defocus_readback_nm": -487.95000342830247, "n_frames": 24, "pair_csum": null, "refine": [], "stage_offset_um": [0.0, 11.05], "notes": ["walk (1, 0): edge at 11.34-11.44 um, not usable", "walk (0, 1): edge at 10.00-11.05 um, not usable"], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 63320, "flat": 1.06, "whole": [4654, 0.29], "edge": [6375, 0.15]}, {"at": [1.5, 0.5], "r": 5000, "rate": 63314, "flat": 1.02, "whole": [3169, 0.21], "edge
log (skill's prints, tail):
```
...
6.8s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=1419 rho=0.20 aniso=1.2
frame 12: at (11.44, 0.00) r=+5.00 um |df|=5870 rho=0.224 flat=1.11 rate=63282 px=0.609 nm t=29.1s
  tile |df|=1743 rho=0.49 film/in=7/1; edge |df|=4546 rho=0.22 aniso=1.8
frame 13: at (11.44, 0.00) r=-5.00 um |df|=2975 rho=0.228 flat=1.07 rate=53248 px=0.609 nm t=31.5s
  tile |df|=3912 rho=0.78 film/in=6/3; edge |df|=5925 rho=0.16 aniso=1.3
testing candidate D0=+1088 nm (score 0.78)
frame 14: at (11.44, 0.00) r=+2.41 um |df|=4795 rho=0.066 flat=1.02 rate=60418 px=0.609 nm t=33.4s
frame 15: at (11.44, 0.00) r=-4.59 um |df|=4794 rho=0.113 flat=1.06 rate=53595 px=0.609 nm t=35.4s
  tile |df|=3067 rho=0.48 film/in=6/1; edge |df|=4356 rho=0.44 aniso=2.3
  tile |df|=3746 rho=0.72 film/in=6/2; edge |df|=4582 rho=0.23 aniso=1.3
frame 16: at (11.34, 0.00) r=+5.00 um |df|=6930 rho=0.196 flat=1.04 rate=63246 px=0.609 nm t=36.9s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=4140 rho=0.28 aniso=1.3
frame 17: at (0.00, 4.00) r=+5.00 um |df|=5768 rho=0.228 flat=0.98 rate=63245 px=0.609 nm t=37.6s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=7841 rho=0.09 aniso=1.2
frame 18: at (0.00, 7.00) r=+5.00 um |df|=5528 rho=0.264 flat=1.06 rate=63242 px=0.609 nm t=38.3s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=1537 rho=0.14 aniso=1.2
frame 19: at (0.00, 10.00) r=+5.00 um |df|=6599 rho=0.164 flat=1.01 rate=63239 px=0.609 nm t=39.1s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=7213 rho=0.20 aniso=1.2
frame 20: at (0.00, 13.00) r=+5.00 um |df|=7176 rho=0.363 flat=1.05 rate=62811 px=0.609 nm t=49.0s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=7441 rho=0.19 aniso=1.2
frame 21: at (0.00, 11.05) r=+5.00 um |df|=1704 rho=0.267 flat=1.41 rate=63248 px=0.609 nm t=69.7s
  tile |df|=1752 rho=0.83 film/in=7/5; edge |df|=5654 rho=0.39 aniso=2.6
frame 22: at (0.00, 11.05) r=-5.00 um |df|=1419 rho=0.337 flat=1.28 rate=53213 px=0.609 nm t=90.0s
  tile |df|=1621 rho=0.75 film/in=7/4; edge |df|=3764 rho=0.51 aniso=2.8
testing candidate D0=-3248 nm (score 0.83)
frame 23: at (0.00, 11.05) r=+6.75 um |df|=2219 rho=0.130 flat=1.94 rate=65257 px=0.609 nm t=114.2s
frame 24: at (0.00, 11.05) r=-0.25 um |df|=4262 rho=0.066 flat=1.07 rate=57619 px=0.609 nm t=135.7s
  tile |df|=2219 rho=0.41 film/in=7/1; edge |df|=2218 rho=0.08 aniso=4.0
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=4215 rho=0.17 aniso=2.4
done: method=unverified_candidate verified=False D0=-3247.7 nm final readback=2759.8 nm, 24 frames, 135.8 s
```
microscope calls: 68 total, 24 frames; most used: set m.optics.focusing.tem.defocus x25 (2.81s), call m.acquisition.acquire_camera_image x24 (127.28s), call m.specimen.stage.absolute_move x16 (1.88s), get m.optics.focusing.tem.defocus x2 (0.06s), get m.specimen.stage.position x1 (0.05s)
last calls:
```
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.32s]
call m.specimen.stage.absolute_move(StagePosition(x=3.2132887e-08, y=1.48018)  [0.11s]
set  m.optics.focusing.tem.defocus = 4.512049996571697e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [9.59s]
call m.specimen.stage.absolute_move(StagePosition(x=3.2132887e-08, y=1.28518)  [0.10s]
set  m.optics.focusing.tem.defocus = 4.512049996571697e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [20.30s]
set  m.optics.focusing.tem.defocus = -5.487950003428302e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [20.02s]
set  m.optics.focusing.tem.defocus = 6.259764767378974e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [23.90s]
set  m.optics.focusing.tem.defocus = -7.402352326210255e-07  [0.12s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [21.27s]
set  m.optics.focusing.tem.defocus = 2.7597647673789744e-06  [0.09s]
get  m.optics.focusing.tem.defocus  [0.03s]
```

### seed 2 (stress case {"seed": 2, "specimen": "SrTiO3_ion_milled"}): FAIL in 53.4 s
check (ground truth): {"defocus_nm": 201.40107836290727}
returned: {"method": "refined_tile", "verified": true, "start_defocus_estimate_nm": -2730.950380535306, "final_defocus_readback_nm": 751.0191939471774, "start_defocus_readback_nm": -1979.9311865881286, "n_frames": 26, "pair_csum": 1.025276490486089, "refine": [{"src": "tile", "sum": 1.0678, "D_diff": -2460, "D_fix": -2462, "s_fix": 0.578, "D_free": -2224, "s_free": 0.592, "phi": -0.3, "gain": 2}, {"src": "tile", "sum": 1.0253, "D_diff": -2716, "D_fix": -2731, "s_fix": 0.739, "D_free": -2713, "s_free": 0.739, "phi": -0.02, "gain": 0}], "stage_offset_um": [0.0, 13.0], "notes": ["walk (1, 0): edge at 10.97
log (skill's prints, tail):
```
...
hi=-0.30: D0=-2224 (0.592) gain=2
frame 14: at (10.37, 0.00) r=+5.00 um |df|=7006 rho=0.240 flat=1.01 rate=59622 px=0.609 nm t=31.1s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=8594 rho=0.29 aniso=1.2
frame 15: at (10.61, 0.00) r=+5.00 um |df|=4481 rho=0.112 flat=1.06 rate=59622 px=0.609 nm t=32.0s
  tile |df|=nan rho=0.00 film/in=2/0; edge |df|=4586 rho=0.22 aniso=1.3
frame 16: at (10.76, 0.00) r=+5.00 um |df|=4860 rho=0.284 flat=1.05 rate=59630 px=0.609 nm t=32.6s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=4902 rho=0.28 aniso=1.2
frame 17: at (10.86, 0.00) r=+5.00 um |df|=8529 rho=0.374 flat=1.01 rate=59625 px=0.609 nm t=33.3s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=8594 rho=0.15 aniso=1.3
frame 18: at (10.93, 0.00) r=+5.00 um |df|=2232 rho=0.271 flat=1.03 rate=59626 px=0.609 nm t=34.0s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=5957 rho=0.12 aniso=1.2
frame 19: at (10.97, 0.00) r=+5.00 um |df|=1573 rho=0.311 flat=1.03 rate=59618 px=0.609 nm t=34.8s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=1535 rho=0.17 aniso=1.2
frame 20: at (0.00, 4.00) r=+5.00 um |df|=6243 rho=0.218 flat=1.03 rate=59624 px=0.609 nm t=35.6s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=6637 rho=0.14 aniso=1.2
frame 21: at (0.00, 7.00) r=+5.00 um |df|=3496 rho=0.291 flat=1.03 rate=59625 px=0.609 nm t=36.4s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=6255 rho=0.35 aniso=1.1
frame 22: at (0.00, 10.00) r=+5.00 um |df|=5296 rho=0.193 flat=1.01 rate=59624 px=0.609 nm t=37.2s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=3461 rho=0.25 aniso=1.3
frame 23: at (0.00, 13.00) r=+5.00 um |df|=3207 rho=0.146 flat=1.26 rate=59615 px=0.609 nm t=40.8s
  tile |df|=2609 rho=0.67 film/in=6/2; edge |df|=2300 rho=0.32 aniso=2.4
frame 24: at (0.00, 13.00) r=-5.00 um |df|=7421 rho=0.450 flat=1.53 rate=50404 px=0.609 nm t=45.2s
  tile |df|=7730 rho=0.62 film/in=8/3; edge |df|=7385 rho=0.34 aniso=1.8
testing candidate D0=-2730 nm (score 0.62)
frame 25: at (0.00, 13.00) r=+6.23 um |df|=3534 rho=0.214 flat=1.51 rate=60902 px=0.609 nm t=49.5s
frame 26: at (0.00, 13.00) r=-0.77 um |df|=3713 rho=0.431 flat=1.33 rate=54009 px=0.609 nm t=53.2s
  tile |df|=3603 rho=0.70 film/in=9/3; edge |df|=3563 rho=0.46 aniso=2.3
  tile |df|=3574 rho=0.85 film/in=9/6; edge |df|=3795 rho=0.34 aniso=1.9
  refine tile: sum=1.025 diff D0=-2716 | phi=0: D0=-2731 (0.739) | phi=-0.02: D0=-2713 (0.739) gain=0
done: method=refined_tile verified=True D0=-2731.0 nm final readback=751.0 nm, 26 frames, 53.4 s
```
microscope calls: 73 total, 26 frames; most used: set m.optics.focusing.tem.defocus x27 (3.06s), call m.acquisition.acquire_camera_image x26 (44.13s), call m.specimen.stage.absolute_move x17 (2.03s), get m.optics.focusing.tem.defocus x2 (0.07s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.28s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.5355146e-07, y=9.1939)  [0.12s]
set  m.optics.focusing.tem.defocus = 3.020068813411871e-06  [0.18s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.33s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.5355146e-07, y=1.2193)  [0.11s]
set  m.optics.focusing.tem.defocus = 3.020068813411871e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [3.29s]
set  m.optics.focusing.tem.defocus = -6.979931186588128e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [4.11s]
set  m.optics.focusing.tem.defocus = 4.250201671338337e-06  [0.06s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [4.05s]
set  m.optics.focusing.tem.defocus = -2.749798328661663e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [3.55s]
set  m.optics.focusing.tem.defocus = 7.510191939471774e-07  [0.09s]
get  m.optics.focusing.tem.defocus  [0.03s]
```

### seed 3 (stress case {"seed": 3, "specimen": "SrTiO3_ion_milled"}): FAIL in 46.2 s
check (ground truth): {"defocus_nm": 407.7289343528246}
returned: {"method": "refined_tile", "verified": true, "start_defocus_estimate_nm": 2101.376857337385, "final_defocus_readback_nm": -542.5343299910688, "start_defocus_readback_nm": 1558.8425273463165, "n_frames": 20, "pair_csum": 0.9867232956054763, "refine": [{"src": "tile", "sum": 0.9867, "D_diff": 2102, "D_fix": 2101, "s_fix": 0.701, "D_free": 2086, "s_free": 0.701, "phi": 0.02, "gain": 0}], "stage_offset_um": [13.928169484375001, 0.0], "notes": [], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 65240, "flat": 1.03, "whole": [8594, 0.16], "edge": [3270, 0.32]}, {"at": [1.5, 0.5], "r": 5000, "rate":
log (skill's prints, tail):
```
...
lat=1.02 rate=64678 px=0.609 nm t=17.0s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=5961 rho=0.28 aniso=1.2
frame 9: at (14.05, 0.00) r=+5.00 um |df|=7558 rho=0.463 flat=1.53 rate=65241 px=0.609 nm t=22.3s
  tile |df|=7501 rho=0.74 film/in=8/4; edge |df|=7570 rho=0.39 aniso=1.8
frame 10: at (14.05, 0.00) r=-5.00 um |df|=2691 rho=0.175 flat=1.19 rate=54764 px=0.609 nm t=26.0s
  tile |df|=8312 rho=0.55 film/in=7/2; edge |df|=6409 rho=0.28 aniso=1.6
testing candidate D0=+2501 nm (score 0.74)
frame 11: at (14.05, 0.00) r=+1.00 um |df|=3911 rho=0.365 flat=1.38 rate=60709 px=0.609 nm t=29.3s
frame 12: at (14.05, 0.00) r=-6.00 um |df|=4794 rho=0.247 flat=1.33 rate=53863 px=0.609 nm t=32.4s
  tile |df|=3726 rho=0.70 film/in=7/4; edge |df|=3895 rho=0.28 aniso=2.5
  tile |df|=3899 rho=0.59 film/in=7/3; edge |df|=3483 rho=0.38 aniso=1.6
  refine tile: rejected, sum=1.089 D0=2414 nm
frame 13: at (13.37, 0.00) r=+5.00 um |df|=5450 rho=0.215 flat=0.99 rate=65254 px=0.609 nm t=33.2s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=7369 rho=0.23 aniso=1.3
frame 14: at (13.61, 0.00) r=+5.00 um |df|=2518 rho=0.248 flat=1.05 rate=65247 px=0.609 nm t=33.9s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=7739 rho=0.23 aniso=1.2
frame 15: at (13.76, 0.00) r=+5.00 um |df|=7770 rho=0.196 flat=1.02 rate=65252 px=0.609 nm t=34.8s
  tile |df|=nan rho=0.00 film/in=0/0; edge |df|=6895 rho=0.11 aniso=1.2
frame 16: at (13.86, 0.00) r=+5.00 um |df|=3810 rho=0.211 flat=1.03 rate=65242 px=0.609 nm t=37.0s
  tile |df|=nan rho=0.00 film/in=1/0; edge |df|=7072 rho=0.24 aniso=1.2
frame 17: at (13.93, 0.00) r=+5.00 um |df|=4675 rho=0.274 flat=1.09 rate=65237 px=0.609 nm t=39.5s
  tile |df|=7114 rho=0.79 film/in=12/4; edge |df|=3366 rho=0.17 aniso=1.1
frame 18: at (13.93, 0.00) r=-5.00 um |df|=4868 rho=0.309 flat=1.05 rate=54766 px=0.609 nm t=41.6s
  tile |df|=3433 rho=0.66 film/in=8/2; edge |df|=4640 rho=0.34 aniso=1.1
testing candidate D0=+2114 nm (score 0.79)
frame 19: at (13.93, 0.00) r=+1.39 um |df|=3293 rho=0.251 flat=1.08 rate=61124 px=0.609 nm t=43.9s
frame 20: at (13.93, 0.00) r=-5.61 um |df|=2353 rho=0.310 flat=1.04 rate=54189 px=0.609 nm t=46.0s
  tile |df|=3442 rho=0.66 film/in=10/3; edge |df|=4794 rho=0.21 aniso=1.7
  tile |df|=3465 rho=0.74 film/in=10/3; edge |df|=2891 rho=0.08 aniso=1.2
  refine tile: sum=0.987 diff D0=2102 | phi=0: D0=2101 (0.701) | phi=0.02: D0=2086 (0.701) gain=0
done: method=refined_tile verified=True D0=2101.4 nm final readback=-542.5 nm, 20 frames, 46.2 s
```
microscope calls: 57 total, 20 frames; most used: set m.optics.focusing.tem.defocus x21 (2.34s), call m.acquisition.acquire_camera_image x20 (39.21s), call m.specimen.stage.absolute_move x13 (1.44s), get m.optics.focusing.tem.defocus x2 (0.06s), get m.specimen.stage.position x1 (0.03s)
last calls:
```
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.52s]
call m.specimen.stage.absolute_move(StagePosition(x=1.2205165e-05, y=-1.0451)  [0.11s]
set  m.optics.focusing.tem.defocus = 6.558842527346316e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.86s]
call m.specimen.stage.absolute_move(StagePosition(x=1.2270766e-05, y=-1.0451)  [0.09s]
set  m.optics.focusing.tem.defocus = 6.558842527346316e-06  [0.06s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [2.20s]
set  m.optics.focusing.tem.defocus = -3.4411574726536834e-06  [0.12s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.84s]
set  m.optics.focusing.tem.defocus = 2.9450833753692847e-06  [0.13s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.95s]
set  m.optics.focusing.tem.defocus = -4.054916624630715e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.96s]
set  m.optics.focusing.tem.defocus = -5.425343299910688e-07  [0.11s]
get  m.optics.focusing.tem.defocus  [0.03s]
```

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]