**Diagnosis** (from the logs only; I could not run v003 here)

- **Hole, seed 2:** v002 divided the pair by `csum`, which turns a constant bias into a scale error. The short-defocus frame (2.15 µm) was also 120 nm off, while the long one was only 34 nm off. Undivided, the same pair misses by about 43 nm and passes.
- **Bias:** across the Au runs, fits above 3 µm read about 40 nm low. This matches the template's fixed 0.07 rad phase. I now correct for it, and if one frame is below 3 µm I use only the longer one. On the four logged Au and hole pairs this leaves errors of about 2-8 nm.
- **MgO:** most ±5 µm fits lock onto false values, and the joint fallback then picked a wrong peak. The believable fits are also shifted by about +230 nm on all three seeds.
    - That shift could be amplitude contrast from thick lacey film, or a real height offset of the film.
    - v003 tests each candidate with a new pair at ±3.5 µm around it, then fits defocus and a signed phase together.
    - This only fixes the shift if it is a phase effect. If `phi` comes back near 0 and the error stays near 230 nm, it is a height offset.
- **SrTiO3:** the start is in a large vacuum, and the crystal interior shows no rings and costs 8-40 s per frame. The 1% vacuum test also mistook thin crystal for vacuum, so the search missed the edge.
    - v003 uses a 0.15% test, 3 µm steps and a search biased to the vacuum side.
    - It also fits the Fresnel fringes along the edge direction. This part is new and the least certain.

The normal path is still two frames.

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