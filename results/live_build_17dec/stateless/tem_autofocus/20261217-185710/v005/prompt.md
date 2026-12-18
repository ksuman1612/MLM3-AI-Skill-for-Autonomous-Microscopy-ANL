Repair the skill for the task `tem_autofocus`. This is iteration 5.

## Attempts so far

- v001: train 3/3, holdout 3/3, stress 3/9, mean final error 16.46, mean 1.8 s - stress 3/9
    change made: **Status:** this first version has not been run. It relies on the facts in your lessons, and I flag what needs checking below.
- v002: train 3/3, holdout 3/3, stress 2/9, mean final error 8.053, mean 2.1 s - stress 2/9
    change made: **Diagnosis**
- v003: train 3/3, holdout 3/3, stress 4/9, mean final error 9.211, mean 1.4 s - stress 4/9
    change made: **Diagnosis** (from the logs only; I could not run v003 here)
- v004: train 3/3, holdout 3/3, stress 6/9, mean final error 5.467, mean 1.4 s - stress 6/9
    change made: **Diagnosis** (from the logs only; I had only a file reader here, so v004 has not been run)



## The version just tested (v004)

```python
"""TEM autofocus.

Normal case: Thon rings at two known, large defocus offsets (+S and -S, S = 5 um). The start defocus D0 is within about
+-3 um, so the signs are known:  E+ = S + D0,  E- = S - D0, and (E+ + E-)/(2S) = 1 is a built-in check.

Fallback (edges, crystals, little film): a focal series at one stage position. All frames show the same object, so
F_i(k) = O(k) sin(pi lam k^2 (r_i + D0)) with the same unknown O(k). The cross-spectra between the frames give D0 with
its sign, without any assumption about the spectrum of the object. An image shift proportional to defocus (beam tilt)
is fitted too. The series is then repeated close to focus, where strong phase objects are linear in defocus as well.
In a large hole the stage walks out to the specimen edge."""
import math
import time

import numpy as np
from scipy import fft as sfft
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Bring the objective lens to true focus from Thon rings or a focal series at known offsets.",
         "parameters": {"step_um": 5.0, "exposure_s": 0.2, "ht_kv": 300.0, "rho_good": 0.8,
                        "csum_tol": 0.025, "bias_nm": -40.0, "max_d0_um": 3.6, "settle_s": 0.1,
                        "stable_nm": 45.0, "max_frames": 70, "max_time_s": 300.0}}

DF_STEP = 12.5e-9
DF_GRID = np.arange(0.3e-6, 11.0e-6, DF_STEP)      # |defocus| candidates of the Thon fit (m)
PHASE = 0.07                                       # phase of the unsigned template (rad); causes the -40 nm bias
K_MIN, K_MAX = 0.15e9, 1.15e9                      # band of the Thon fit (1/m)
TILE, HOP = 128, 64                                # tile analysis (px)
SER_KMIN = 0.06e9                                  # focal series: lowest spatial frequency (1/m)
SER_K_WIDE, SER_K_NEAR = 0.50e9, 0.75e9            # highest one for the coarse and the near-focus fit (1/m)
CLIP = 0.15                                        # focal series: contrast limit relative to the median
MODEL_ERR = 0.10                                   # share of the signal that the linear model may miss
AMP2 = (0.03, 0.3)                                 # power of independent amplitude contrast / phase contrast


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


# ---------------------------------------------------------------- Thon rings of one frame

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
    return {"df": float("nan"), "rho": 0.0, "ok": False}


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


def _anisotropy(spec, n, px):
    """Strength of the strongest direction in the spectrum (Fresnel fringes of a straight edge)."""
    fy, fx = _freq(n)
    r2 = fy ** 2 + fx ** 2
    k = np.sqrt(r2) / (n * px)
    ang = np.degrees(np.arctan2(fy, fx)) % 180.0
    band = (k >= K_MIN) & (k <= 0.27 / px)
    ib = (ang[band] / 4.0).astype(int) % 45
    num = np.bincount(ib, weights=(spec * r2)[band], minlength=45)
    mean = num / np.maximum(np.bincount(ib, minlength=45), 1)
    return float(mean.max() / max(float(np.median(mean)), 1e-30))


def _tile_fit(data, px, lam, lo, hi):
    """Number of tiles with texture, and |defocus| from the tiles that agree with each other."""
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
    out["ok"] = bool(out["n_in"] >= 3 and out["rho"] >= 0.55)
    return out


# ---------------------------------------------------------------- focal series

def _geometry(n, px):
    fy, fx = _freq(n)
    k = np.sqrt(fy ** 2 + fx ** 2) / (n * px)
    return {"n": n, "px": px, "cy": fy / n, "cx": fx / n, "k": k, "k2": k ** 2, "nyq": 0.5 / px,
            "use": (fy != 0) & (fx != 0), "bin": np.rint(k * n * px / 2.0).astype(int)}


def _series_item(data, r, g):
    """Fourier transform of the normalised frame; white noise has power s2 in every Fourier pixel."""
    a, n = _square(data)
    med = max(float(np.median(a)), 1e-9)
    a = a / med - 1.0
    sig = 1.4826 * float(np.median(np.abs(a)))
    lim = max(5 * sig, CLIP)
    a = np.clip(a, -lim, lim)
    a = a - a.mean()
    win = np.hanning(n)
    w2 = win[:, None] * win[None, :]
    f = sfft.rfft2((a * w2).astype(np.float32)) / math.sqrt(float((w2 ** 2).sum()))
    p = np.abs(f) ** 2
    high = g["use"] & (g["k"] >= 0.88 * g["nyq"]) & (g["k"] <= g["nyq"])
    low = g["use"] & (g["k"] >= SER_KMIN) & (g["k"] <= 0.4e9)
    s2 = max(float(p[high].mean()), 1e-20)
    return {"r": float(r), "F": f.astype(np.complex64), "s2": s2, "contrast": float(p[low].mean() / s2 - 1.0)}


def _cross_products(items, g, kmax, min_dr=0.0):
    """Whitened cross-spectra of all pairs of frames."""
    band = g["use"] & (g["k"] >= SER_KMIN) & (g["k"] <= min(kmax, 0.92 * g["nyq"]))
    powers = [np.abs(it["F"]) ** 2 for it in items]
    mean = sum(powers) / len(items)
    cnt = np.maximum(np.bincount(g["bin"][g["use"]], minlength=int(g["bin"].max()) + 1), 1)
    ring = np.bincount(g["bin"][g["use"]], weights=mean[g["use"]], minlength=int(g["bin"].max()) + 1) / cnt
    white = np.where(band, 1.0 / np.maximum(ring[g["bin"]], 1e-20), 0.0).astype(np.float32)
    pairs = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            dr = (items[i]["r"] - items[j]["r"]) * 1e6
            if abs(dr) >= min_dr:
                pairs.append((i, j, dr, white * items[i]["F"] * np.conj(items[j]["F"])))
    return {"pairs": pairs, "diag": [white * p for p in powers]}


def _pair_maps(items, g, cross, d, lam):
    """Correlation maps of all pairs, with the contrast transfer expected for start defocus d undone."""
    n = g["n"]
    s = [np.sin(math.pi * lam * (it["r"] + d) * g["k2"]).astype(np.float32) for it in items]
    den = sum(q * q for q in s) + 0.02
    diag = 2.0 / n ** 2 * float(sum((q * q / den * p).sum() for q, p in zip(s, cross["diag"])))
    maps = [(dr, sfft.irfft2(x * (s[i] * s[j] / den), s=(n, n))) for i, j, dr, x in cross["pairs"]]
    return diag, maps


def _shift_coarse(items, g, lam, d_list, vmax=3.0, step=0.1):
    """For every start defocus: the best image shift per defocus (px/um), and its score."""
    cross = _cross_products(items, g, SER_K_WIDE)
    v = np.arange(-vmax, vmax + step / 2, step)
    n, res = g["n"], []
    for d in d_list:
        diag, maps = _pair_maps(items, g, cross, d, lam)
        tot = np.zeros((v.size, v.size))
        for dr, c in maps:
            ix = np.rint(v * dr).astype(int) % n
            tot += 2.0 * c[ix[:, None], ix[None, :]]
        i, j = np.unravel_index(int(np.argmax(tot)), tot.shape)
        res.append((diag + float(tot[i, j]), float(d), (float(v[i]), float(v[j]))))
    return res


def _shift_fine(items, g, lam, d, v0, half=0.3, step=0.03):
    cross = _cross_products(items, g, SER_K_WIDE, min_dr=0.9)
    if not cross["pairs"]:
        return v0
    _, maps = _pair_maps(items, g, cross, d, lam)
    e = np.arange(-half, half + step / 2, step)
    vy, vx = np.meshgrid(v0[0] + e, v0[1] + e, indexing="ij")
    tot = np.zeros(vy.shape)
    for dr, c in maps:
        tot += ndi.map_coordinates(c.astype(float), [vy * dr, vx * dr], order=3, mode="grid-wrap")
    i, j = np.unravel_index(int(np.argmax(tot)), tot.shape)
    return float(vy[i, j]), float(vx[i, j])


def _ring_matrix(items, g, v, kmax):
    """Mean cross-power between all frames in every ring, after removing the defocus-dependent shift."""
    sel = g["use"] & (g["k"] >= SER_KMIN) & (g["k"] <= min(kmax, 0.92 * g["nyq"]))
    _, inv = np.unique(g["bin"][sel], return_inverse=True)
    inv = np.asarray(inv).ravel()
    cnt = np.bincount(inv).astype(float)
    k2 = np.bincount(inv, weights=g["k2"][sel]) / cnt
    ramp = 2j * math.pi * (g["cy"][sel] * v[0] + g["cx"][sel] * v[1])
    f = [it["F"][sel] * np.exp(ramp * it["r"] * 1e6) for it in items]
    m = len(items)
    mat = np.zeros((cnt.size, m, m))
    for i in range(m):
        for j in range(i, m):
            mat[:, i, j] = np.bincount(inv, weights=(f[i] * np.conj(f[j])).real) / cnt
            mat[:, j, i] = mat[:, i, j]
    return mat, k2, cnt


def _likelihood(items, rings, d, lam, phi=0.0):
    """Negative log-likelihood for every start defocus in d (smaller is better)."""
    mat, k2, cnt = rings
    m = len(items)
    r = np.array([it["r"] for it in items])
    s2 = np.array([it["s2"] for it in items])
    total = np.trace(mat, axis1=1, axis2=2)
    signal = np.maximum(total - s2.sum(), 1e-3 * total)
    chi = math.pi * lam * k2[None, :, None] * (d[:, None, None] + r[None, None, :]) + phi
    s, c = np.sin(chi), np.cos(chi)
    best = None
    for a2 in AMP2:
        model = s[..., :, None] * s[..., None, :] + a2 * c[..., :, None] * c[..., None, :]
        tr = np.maximum(np.trace(model, axis1=2, axis2=3), 1e-12)
        cov = ((1 - MODEL_ERR) * signal[None, :] / tr)[..., None, None] * model
        cov = cov + (MODEL_ERR * signal / m)[None, :, None, None] * np.eye(m) + np.diag(s2)
        _, logdet = np.linalg.slogdet(cov)
        fit = np.einsum("dkij,kij->dk", np.linalg.inv(cov), mat)
        nll = ((logdet + fit) * cnt[None, :]).sum(axis=1)
        if best is None or nll.min() < best.min():
            best = nll
    return best


def _best_d(items, rings, lo, hi, step, lam, phi=0.0):
    d = np.arange(lo, hi + step / 2, step)
    nll = _likelihood(items, rings, d, lam, phi)
    i = int(np.argmin(nll))
    v, inside = float(d[i]), bool(0 < i < d.size - 1)
    if inside:
        c = nll[i - 1] - 2 * nll[i] + nll[i + 1]
        if c > 0:
            v += float(np.clip(0.5 * (nll[i - 1] - nll[i + 1]) / c, -1, 1)) * step
    return v, float(nll[i]), inside


def _explained(items, rings, d, lam):
    """Share of the signal (noise removed) that follows sin(pi lam k^2 (r + d)) over the series."""
    mat, k2, cnt = rings
    r = np.array([it["r"] for it in items])
    s2 = np.array([it["s2"] for it in items])
    s = np.sin(math.pi * lam * k2[:, None] * (d + r[None, :]))
    norm = np.maximum((s * s).sum(axis=1), 1e-12)
    e = (np.einsum("ki,kij,kj->k", s, mat, s) - (s * s * s2[None, :]).sum(axis=1)) / norm
    total = np.trace(mat, axis1=1, axis2=2)
    w = cnt / np.maximum(total, 1e-20)
    return float((w * e).sum() / max(float((w * np.maximum(total - s2.sum(), 0)).sum()), 1e-12))


# ---------------------------------------------------------------- the skill

def run(microscope, step_um=5.0, exposure_s=0.2, ht_kv=300.0, rho_good=0.8, csum_tol=0.025, bias_nm=-40.0,
        max_d0_um=3.6, settle_s=0.1, stable_nm=45.0, max_frames=70, max_time_s=300.0, **_ignored):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    lam = _wavelength(ht_kv)
    s = step_um * 1e-6
    bias, max_d0 = bias_nm * 1e-9, max_d0_um * 1e-6
    d_start = float(foc.defocus)
    target = d_start                                      # written in `finally`, whatever happens
    frames, series_log, unverified, notes = [], [], [], []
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
             "whole": _whole_fit(spec, n, px, lam, lo, hi), "tile": None, "aniso": None}
        frames.append(f)
        print("frame %d: at (%.2f, %.2f) r=%+.2f um |df|=%.0f rho=%.3f flat=%.2f rate=%.0f px=%.3f nm t=%.1fs" % (
            len(frames), f["offset"][0], f["offset"][1], r * 1e6, f["whole"]["df"] * 1e9, f["whole"]["rho"],
            f["whole"]["flat"], f["rate"], px * 1e9, time.time() - t0))
        return f

    def analyse(f):
        if f["tile"] is None:
            f["tile"] = _tile_fit(f["data"], f["px"], lam, f["lo"], f["hi"])
            f["aniso"] = _anisotropy(f["spec"], f["n"], f["px"])
            print("  tile |df|=%.0f rho=%.2f film/in=%d/%d; aniso=%.1f" % (
                f["tile"]["df"] * 1e9, f["tile"]["rho"], f["tile"]["n_film"], f["tile"]["n_in"], f["aniso"]))

    def go(ox, oy):
        if st["stage0"] is None:
            p = m.specimen.stage.position
            st["stage0"] = (float(p.x), float(p.y))
        m.specimen.stage.absolute_move(StagePosition(x=st["stage0"][0] + ox * 1e-6, y=st["stage0"][1] + oy * 1e-6))
        st["offset"] = (ox, oy)

    def series(first, expo):
        """Focal series at this stage position: coarse fit over the whole range, then pairs close to focus."""
        g = _geometry(first[0]["n"], first[0]["px"])
        items = [_series_item(f["data"], f["r"], g) for f in first]

        def add(r):
            f = measure(r, expo, 0.3e-6, s + max_d0)
            items.append(_series_item(f["data"], r, g))

        for r in (0.0, -0.5 * s, 0.5 * s):
            add(r)
        scan = _shift_coarse(items, g, lam, np.arange(-max_d0, max_d0 + 1e-9, 0.15e-6))
        tried, best = [], None
        for sc, d, v in sorted(scan, key=lambda q: -q[0]):
            if any(abs(d - q) < 0.4e-6 for q in tried):
                continue
            tried.append(d)
            v = _shift_fine(items, g, lam, d, v)
            dd, nll, _ = _best_d(items, _ring_matrix(items, g, v, SER_K_WIDE), -max_d0, max_d0, 25e-9, lam)
            print("  series start %+.0f nm (score %.4f): D0=%+.0f nm nll=%.0f shift=(%.2f, %.2f) px/um" % (
                d * 1e9, sc, dd * 1e9, nll, v[0], v[1]))
            if best is None or nll < best[0]:
                best = (nll, dd, v)
            if len(tried) >= 3:
                break
        _, d, v = best
        entry = {"at": [round(q, 2) for q in st["offset"]], "coarse": round(d * 1e9),
                 "contrast": [[round(it["r"] * 1e9), round(it["contrast"], 2)] for it in items], "steps": []}
        series_log.append(entry)

        last, quality = None, 0.0
        for h in (0.8e-6, 0.5e-6, 0.4e-6, 0.4e-6, 0.4e-6):
            if not budget():
                break
            add(-d + h)
            add(-d - h)
            v = _shift_fine(items, g, lam, d, v)
            wide, _, _ = _best_d(items, _ring_matrix(items, g, v, SER_K_WIDE), -max_d0, max_d0, 25e-9, lam)
            reach = 1.7e-6 if last is None else 1.0e-6
            # Stay with the near-focus result once there is one; the wide fit only chooses the first region.
            centre = wide if last is None else last
            near = [it for it in items if abs(it["r"] + centre) <= reach]
            step = {"h": round(h * 1e9), "wide": round(wide * 1e9), "n_near": len(near),
                    "shift": [round(q, 2) for q in v]}
            entry["steps"].append(step)
            if len(near) < 3:
                print("  series: wide D0=%+.0f nm, only %d frames near it" % (wide * 1e9, len(near)))
                d, last = wide, None
                continue
            rings = _ring_matrix(near, g, v, SER_K_NEAR)
            new, nll, inside = _best_d(near, rings, centre - 0.6e-6, centre + 0.6e-6, 10e-9, lam)
            quality = _explained(near, rings, new, lam)
            alt = []
            for phi in (-0.1, 0.1, 0.2):                  # diagnostics only: effect of amplitude contrast
                da, na, _ = _best_d(near, rings, centre - 0.6e-6, centre + 0.6e-6, 20e-9, lam, phi)
                alt.append([phi, round(da * 1e9), round(na - nll)])
            step.update({"D0": round(new * 1e9, 1), "q": round(quality, 3), "inside": inside, "phi_alt": alt,
                         "contrast": [[round(it["r"] * 1e9), round(it["contrast"], 2)] for it in near]})
            print("  series h=%.0f: wide D0=%+.0f, near D0=%+.1f nm (%d frames) q=%.2f inside=%s phi=%s t=%.1fs" % (
                h * 1e9, wide * 1e9, new * 1e9, len(near), quality, inside, alt, time.time() - t0))
            if abs(new) > max_d0:
                break
            stable = last is not None and inside and len(near) >= 4 and abs(new - last) <= stable_nm * 1e-9
            d, last = new, (new if inside else None)
            if stable and quality >= 0.35:
                st.update({"d0": new, "method": "series", "verified": True})
                return True
        if abs(d) <= max_d0:
            unverified.append((1.0 + quality, d))
        return False

    def visit(ox, oy, expo):
        """Measure at one stage position. Returns 'done', 'vacuum', 'solid' (no texture, not vacuum) or 'weak'."""
        if (ox, oy) != st["offset"]:
            go(ox, oy)
        lo, hi = s - max_d0, s + max_d0
        fp = measure(+s, expo, lo, hi)
        if not fp["whole"]["ok"]:
            analyse(fp)
            if fp["whole"]["flat"] < 1.3 and fp["tile"]["n_film"] < 3 and fp["aniso"] < 2.5:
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
        for src in ("whole", "tile"):                     # last resort only
            a, b = fp[src], fm[src]
            for f, d in ((a, a["df"] - s), (b, s - b["df"])):
                if f["ok"] and abs(d) <= max_d0:
                    unverified.append((0.1 * f["rho"], d))
        if not budget(5):
            return "weak"
        try:
            if series([fp, fm], max(expo, 2 * exposure_s)):
                return "done"
        except (ValueError, IndexError, FloatingPointError, np.linalg.LinAlgError) as exc:
            notes.append("series failed: %s" % str(exc)[:120])
            print(notes[-1])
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

    near_moves = [(1.5, 0.5), (-1.0, 1.8), (-2.0, -2.0), (2.5, -2.0), (0.8, -3.0), (-3.2, 0.4)]
    expo2 = 2 * exposure_s
    try:
        try:
            states = [visit(0.0, 0.0, exposure_s)]
            for ox, oy in near_moves:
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
        for src in ("whole", "tile"):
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
        "notes": notes,
        "series": series_log[-3:],
        "stage_offset_um": list(st["offset"]),
        "frames": [brief(f) for f in frames],
        "elapsed_s": time.time() - t0,
    }

```

## What happened

### seed 1: PASS in 1.5 s
check (ground truth): {"defocus_nm": 6.59199699757705}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 853.7971892625185, "final_defocus_readback_nm": -853.7971892625184, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 0.9964420945579142, "notes": [], "series": [], "stage_offset_um": [0.0, 0.0], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 63271, "flat": 9.84, "whole": [5796, 0.95]}, {"at": [0.0, 0.0], "r": -5000, "rate": 53206, "flat": 8.9, "whole": [4088, 0.94]}], "elapsed_s": 1.5420520305633545}

### seed 2: PASS in 1.4 s
check (ground truth): {"defocus_nm": -2.9198095569603817}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": -2532.622208891183, "final_defocus_readback_nm": 2532.622208891183, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 1.0021509973860607, "notes": [], "series": [], "stage_offset_um": [0.0, 0.0], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 59525, "flat": 6.33, "whole": [2449, 0.92]}, {"at": [0.0, 0.0], "r": -5000, "rate": 50341, "flat": 9.65, "whole": [7493, 0.94]}], "elapsed_s": 1.4478228092193604}

### seed 3: PASS in 1.4 s
check (ground truth): {"defocus_nm": 6.890567770318577}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 2502.3175160359524, "final_defocus_readback_nm": -2502.3175160359524, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 1.0049110119513998, "notes": [], "series": [], "stage_offset_um": [0.0, 0.0], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 65167, "flat": 10.98, "whole": [7462, 0.94]}, {"at": [0.0, 0.0], "r": -5000, "rate": 54669, "flat": 7.18, "whole": [2507, 0.9]}], "elapsed_s": 1.4758520126342773}

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 1.4 s

### stress cases (harder starts): 6/9 passed; the failures:

### seed 1 (stress case {"seed": 1, "specimen": "SrTiO3_ion_milled"}): FAIL in 192.9 s
check (ground truth): {"defocus_nm": 2892.8886276650596}
returned: {"method": "unverified_candidate", "verified": false, "start_defocus_estimate_nm": -2038.4084072592661, "final_defocus_readback_nm": 1550.467448620094, "start_defocus_readback_nm": -487.94095863917204, "n_frames": 69, "pair_csum": null, "notes": ["walk (1, 0): edge at 13.61-13.66 um, not usable", "walk (0, 1): edge at 10.13-10.21 um, not usable", "walk (-1, 0): edge at 9.18-10.00 um, not usable"], "series": [{"at": [13.76, 0.0], "coarse": 1666, "contrast": [["5000", "0.28"], ["-5000", "0.19"], ["0", "0.05"], ["-2500", "0.09"], ["2500", "0.19"]], "steps": [{"h": "800", "wide": "1567", "n_near":
log (skill's prints, tail):
```
...
=(0.50, -1.00) px/um
  series start -2100 nm (score 0.2919): D0=-2172 nm nll=-1362748 shift=(0.70, -0.60) px/um
  series start -3150 nm (score 0.2912): D0=-2875 nm nll=-1362718 shift=(0.43, 2.96) px/um
frame 57: at (-10.00, 0.00) r=+3.34 um |df|=8025 rho=0.238 flat=1.03 rate=61460 px=0.609 nm t=172.4s
frame 58: at (-10.00, 0.00) r=+1.74 um |df|=4618 rho=0.302 flat=1.01 rate=59752 px=0.609 nm t=174.1s
  series h=800: wide D0=-2293, near D0=-2379.1 nm (3 frames) q=0.06 inside=True phi=[[-0.1, -2259, 1], [0.1, -2452, 0], [0.2, -2513, 0]] t=174.3s
frame 59: at (-10.00, 0.00) r=+2.88 um |df|=7699 rho=0.193 flat=1.01 rate=60952 px=0.609 nm t=176.1s
frame 60: at (-10.00, 0.00) r=+1.88 um |df|=1919 rho=0.258 flat=0.99 rate=59893 px=0.609 nm t=177.8s
  series h=500: wide D0=-2321, near D0=-2251.7 nm (5 frames) q=0.23 inside=True phi=[[-0.1, -2148, -1], [0.1, -2349, 1], [0.2, -2442, 4]] t=178.2s
frame 61: at (-10.00, 0.00) r=+2.65 um |df|=4294 rho=0.196 flat=1.09 rate=60720 px=0.609 nm t=180.0s
frame 62: at (-10.00, 0.00) r=+1.85 um |df|=4873 rho=0.223 flat=1.02 rate=59867 px=0.609 nm t=181.8s
  series h=400: wide D0=-2262, near D0=-1850.5 nm (6 frames) q=0.29 inside=True phi=[[-0.1, -1804, -3], [0.1, -1896, 5], [0.2, -1940, 12]] t=182.2s
frame 63: at (-10.00, 0.00) r=+2.25 um |df|=1493 rho=0.261 flat=1.06 rate=60301 px=0.609 nm t=183.9s
frame 64: at (-10.00, 0.00) r=+1.45 um |df|=1940 rho=0.347 flat=1.07 rate=59453 px=0.609 nm t=185.7s
  series h=400: wide D0=-2216, near D0=-1814.9 nm (7 frames) q=0.19 inside=True phi=[[-0.1, -1753, -6], [0.1, -1881, 8], [0.2, -1956, 18]] t=186.3s
frame 65: at (-10.00, 0.00) r=+2.21 um |df|=5416 rho=0.260 flat=1.00 rate=60261 px=0.609 nm t=187.9s
frame 66: at (-10.00, 0.00) r=+1.41 um |df|=1789 rho=0.318 flat=1.01 rate=59421 px=0.609 nm t=189.7s
  series h=400: wide D0=-2151, near D0=-2038.4 nm (9 frames) q=0.17 inside=True phi=[[-0.1, -1918, 1], [0.1, -2151, -1], [0.2, -2256, -1]] t=190.5s
frame 67: at (-8.05, 0.00) r=+5.00 um |df|=2841 rho=0.286 flat=1.00 rate=63326 px=0.609 nm t=191.2s
  tile |df|=nan rho=0.00 film/in=1/0; aniso=1.2
frame 68: at (-8.73, 0.00) r=+5.00 um |df|=3562 rho=0.129 flat=1.00 rate=63329 px=0.609 nm t=191.9s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.1
frame 69: at (-9.18, 0.00) r=+5.00 um |df|=4042 rho=0.114 flat=1.02 rate=63335 px=0.609 nm t=192.7s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.1
done: method=unverified_candidate verified=False D0=-2038.4 nm final readback=1550.5 nm, 69 frames, 192.9 s
```
microscope calls: 168 total, 69 frames; most used: set m.optics.focusing.tem.defocus x70 (6.73s), call m.acquisition.acquire_camera_image x69 (162.67s), call m.specimen.stage.absolute_move x26 (2.91s), get m.optics.focusing.tem.defocus x2 (0.07s), get m.specimen.stage.position x1 (0.03s)
last calls:
```
set  m.optics.focusing.tem.defocus = 1.726974643979739e-06  [0.07s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.36s]
set  m.optics.focusing.tem.defocus = 9.269746439797393e-07  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.57s]
call m.specimen.stage.absolute_move(StagePosition(x=-7.9878902e-06, y=1.7946)  [0.10s]
set  m.optics.focusing.tem.defocus = 4.512059041360827e-06  [0.16s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.28s]
call m.specimen.stage.absolute_move(StagePosition(x=-8.6703902e-06, y=1.7946)  [0.08s]
set  m.optics.focusing.tem.defocus = 4.512059041360827e-06  [0.17s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.30s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.1140152e-06, y=1.7946)  [0.14s]
set  m.optics.focusing.tem.defocus = 4.512059041360827e-06  [0.17s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.34s]
set  m.optics.focusing.tem.defocus = 1.550467448620094e-06  [0.14s]
get  m.optics.focusing.tem.defocus  [0.04s]
```

### seed 2 (stress case {"seed": 2, "specimen": "SrTiO3_ion_milled"}): FAIL in 140.8 s
check (ground truth): {"defocus_nm": -316.29412504374636}
returned: {"method": "unverified_candidate", "verified": false, "start_defocus_estimate_nm": -2213.4317241848653, "final_defocus_readback_nm": 233.5016527222824, "start_defocus_readback_nm": -1979.9300714625826, "n_frames": 69, "pair_csum": null, "notes": ["walk (1, 0): edge at 12.05-12.10 um, not usable", "walk (0, 1): edge at 12.85-12.90 um, not usable"], "series": [{"at": [12.18, 0.0], "coarse": -2853, "contrast": [["5000", "0.16"], ["-5000", "0.61"], ["0", "0.23"], ["-2500", "0.42"], ["2500", "0.01"]], "steps": [{"h": "800", "wide": "-2662", "n_near": "3", "shift": "[-0.24, -0.63]", "D0": "-2335.4",
log (skill's prints, tail):
```
...
131, 1]] t=117.9s
frame 55: at (0.00, 13.00) r=+2.62 um |df|=7400 rho=0.219 flat=1.05 rate=57243 px=0.609 nm t=119.7s
frame 56: at (0.00, 13.00) r=+1.82 um |df|=6976 rho=0.162 flat=0.99 rate=56454 px=0.609 nm t=121.7s
  series h=400: wide D0=-2101, near D0=-2281.5 nm (7 frames) q=0.09 inside=True phi=[[-0.1, -2185, 1], [0.1, -2381, 2], [0.2, -2485, 7]] t=122.2s
frame 57: at (0.00, 13.00) r=+2.68 um |df|=4157 rho=0.170 flat=1.03 rate=57298 px=0.609 nm t=124.0s
frame 58: at (0.00, 13.00) r=+1.88 um |df|=7400 rho=0.257 flat=1.01 rate=56521 px=0.609 nm t=125.7s
  series h=400: wide D0=-2142, near D0=-2528.2 nm (8 frames) q=0.02 inside=True phi=[[-0.1, -2438, 3], [0.1, -2612, -1], [0.2, -2690, 1]] t=126.3s
frame 59: at (0.00, 13.00) r=+2.93 um |df|=6781 rho=0.205 flat=0.99 rate=57557 px=0.609 nm t=128.1s
frame 60: at (0.00, 13.00) r=+2.13 um |df|=4613 rho=0.308 flat=0.99 rate=56769 px=0.609 nm t=129.8s
  series h=400: wide D0=-2325, near D0=-2453.8 nm (10 frames) q=0.04 inside=True phi=[[-0.1, -2373, -1], [0.1, -2535, 3], [0.2, -2615, 10]] t=130.6s
frame 61: at (0.00, 11.05) r=+5.00 um |df|=7139 rho=0.170 flat=1.03 rate=59656 px=0.609 nm t=131.2s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.4
frame 62: at (0.00, 11.73) r=+5.00 um |df|=2099 rho=0.185 flat=1.03 rate=59657 px=0.609 nm t=132.0s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.3
frame 63: at (0.00, 12.18) r=+5.00 um |df|=4595 rho=0.165 flat=1.00 rate=59657 px=0.609 nm t=132.7s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.3
frame 64: at (0.00, 12.46) r=+5.00 um |df|=6856 rho=0.172 flat=1.03 rate=59663 px=0.609 nm t=133.4s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.1
frame 65: at (0.00, 12.65) r=+5.00 um |df|=6432 rho=0.158 flat=1.05 rate=59660 px=0.609 nm t=134.0s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.2
frame 66: at (0.00, 12.77) r=+5.00 um |df|=7270 rho=0.298 flat=1.01 rate=59663 px=0.609 nm t=134.8s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.2
frame 67: at (0.00, 12.85) r=+5.00 um |df|=4503 rho=0.197 flat=1.02 rate=59657 px=0.609 nm t=136.1s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.1
frame 68: at (0.00, 12.90) r=+5.00 um |df|=2934 rho=0.341 flat=1.04 rate=59658 px=0.609 nm t=138.2s
  tile |df|=4143 rho=0.43 film/in=4/1; aniso=1.2
frame 69: at (0.00, 12.90) r=-5.00 um |df|=8139 rho=0.266 flat=1.04 rate=50442 px=0.609 nm t=140.6s
  tile |df|=7889 rho=0.71 film/in=8/2; aniso=1.2
done: method=unverified_candidate verified=False D0=-2213.4 nm final readback=233.5 nm, 69 frames, 140.8 s
```
microscope calls: 167 total, 69 frames; most used: set m.optics.focusing.tem.defocus x70 (6.36s), call m.acquisition.acquire_camera_image x69 (112.48s), call m.specimen.stage.absolute_move x25 (2.83s), get m.optics.focusing.tem.defocus x2 (0.07s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
set  m.optics.focusing.tem.defocus = 3.020069928537417e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.26s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.6503013e-07, y=1.1967)  [0.16s]
set  m.optics.focusing.tem.defocus = 3.020069928537417e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.44s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.6503013e-07, y=1.2046)  [0.10s]
set  m.optics.focusing.tem.defocus = 3.020069928537417e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.92s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.6503013e-07, y=1.2098)  [0.09s]
set  m.optics.focusing.tem.defocus = 3.020069928537417e-06  [0.09s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.74s]
set  m.optics.focusing.tem.defocus = -6.979930071462582e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [2.22s]
set  m.optics.focusing.tem.defocus = 2.335016527222824e-07  [0.11s]
get  m.optics.focusing.tem.defocus  [0.03s]
```

### seed 3 (stress case {"seed": 3, "specimen": "SrTiO3_ion_milled"}): FAIL in 235.4 s
check (ground truth): {"defocus_nm": 383.55330806445187}
returned: {"method": "unverified_candidate", "verified": false, "start_defocus_estimate_nm": 2119.801851591126, "final_defocus_readback_nm": -560.9581530039852, "start_defocus_readback_nm": 1558.8436985871406, "n_frames": 69, "pair_csum": null, "notes": ["walk (1, 0): edge at 14.05-14.13 um, not usable", "walk (0, 1): edge at 14.61-14.65 um, not usable"], "series": [{"at": [14.29, 0.0], "coarse": 2504, "contrast": [["5000", "34.02"], ["-5000", "0.0"], ["0", "0.05"], ["-2500", "0.02"], ["2500", "0.04"]], "steps": [{"h": "800", "wide": "2501", "n_near": "3", "shift": "[-1.98, -1.2]", "D0": "1901.1", "q": 
log (skill's prints, tail):
```
...
t=(-3.06, 2.39) px/um
  series start +1200 nm (score 0.2908): D0=-166 nm nll=-1367556 shift=(1.99, 0.46) px/um
  series start -1350 nm (score 0.2908): D0=-1469 nm nll=-1367611 shift=(-1.60, -1.77) px/um
frame 57: at (0.00, 14.65) r=+2.27 um |df|=943 rho=0.133 flat=1.00 rate=62144 px=0.609 nm t=213.8s
frame 58: at (0.00, 14.65) r=+0.67 um |df|=7901 rho=0.301 flat=1.02 rate=60415 px=0.609 nm t=215.3s
  series h=800: wide D0=-1480, near D0=-2080.4 nm (4 frames) q=0.24 inside=False phi=[[-0.1, -2080, -2], [0.1, -2080, 4], [0.2, -2080, 9]] t=215.6s
frame 59: at (0.00, 14.65) r=+2.58 um |df|=1853 rho=0.191 flat=1.05 rate=62505 px=0.609 nm t=217.3s
frame 60: at (0.00, 14.65) r=+1.58 um |df|=6380 rho=0.112 flat=1.02 rate=61397 px=0.609 nm t=219.3s
  series h=500: wide D0=-1647, near D0=-2109.0 nm (6 frames) q=0.25 inside=True phi=[[-0.1, -1709, 2], [0.1, -2247, -3], [0.2, -2247, -3]] t=219.6s
frame 61: at (0.00, 14.65) r=+2.51 um |df|=7868 rho=0.296 flat=1.02 rate=62423 px=0.609 nm t=221.6s
frame 62: at (0.00, 14.65) r=+1.71 um |df|=7167 rho=0.337 flat=1.03 rate=61538 px=0.609 nm t=223.6s
  series h=400: wide D0=-1985, near D0=-2511.0 nm (6 frames) q=0.22 inside=True phi=[[-0.1, -2473, 8], [0.1, -2551, -7], [0.2, -2593, -12]] t=224.1s
frame 63: at (0.00, 14.65) r=+2.91 um |df|=1972 rho=0.288 flat=1.06 rate=62865 px=0.609 nm t=225.9s
frame 64: at (0.00, 14.65) r=+2.11 um |df|=1540 rho=0.251 flat=1.02 rate=61971 px=0.609 nm t=227.6s
  series h=400: wide D0=-2406, near D0=-2481.4 nm (8 frames) q=0.10 inside=True phi=[[-0.1, -2431, 12], [0.1, -2535, -9], [0.2, -2589, -15]] t=228.3s
frame 65: at (0.00, 14.65) r=+2.88 um |df|=8381 rho=0.292 flat=1.05 rate=62835 px=0.609 nm t=230.3s
frame 66: at (0.00, 14.65) r=+2.08 um |df|=7062 rho=0.166 flat=1.00 rate=61943 px=0.609 nm t=232.3s
  series h=400: wide D0=-2325, near D0=-2442.6 nm (10 frames) q=0.10 inside=True phi=[[-0.1, -2363, 16], [0.1, -2515, -13], [0.2, -2583, -22]] t=233.2s
frame 67: at (-4.00, 0.00) r=+5.00 um |df|=5068 rho=0.239 flat=1.03 rate=65303 px=0.609 nm t=233.9s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.2
frame 68: at (-7.00, 0.00) r=+5.00 um |df|=5768 rho=0.135 flat=1.00 rate=65305 px=0.609 nm t=234.5s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.2
frame 69: at (-10.00, 0.00) r=+5.00 um |df|=2783 rho=0.221 flat=0.97 rate=65304 px=0.609 nm t=235.1s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.2
done: method=unverified_candidate verified=False D0=2119.8 nm final readback=-561.0 nm, 69 frames, 235.3 s
```
microscope calls: 168 total, 69 frames; most used: set m.optics.focusing.tem.defocus x70 (6.01s), call m.acquisition.acquire_camera_image x69 (206.6s), call m.specimen.stage.absolute_move x26 (2.87s), get m.optics.focusing.tem.defocus x2 (0.09s), get m.specimen.stage.position x1 (0.05s)
last calls:
```
set  m.optics.focusing.tem.defocus = 4.4402285175187775e-06  [0.06s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.82s]
set  m.optics.focusing.tem.defocus = 3.6402285175187775e-06  [0.07s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [1.82s]
call m.specimen.stage.absolute_move(StagePosition(x=-5.6574033e-06, y=-1.042)  [0.11s]
set  m.optics.focusing.tem.defocus = 6.55884369858714e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.36s]
call m.specimen.stage.absolute_move(StagePosition(x=-8.6574033e-06, y=-1.042)  [0.10s]
set  m.optics.focusing.tem.defocus = 6.55884369858714e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.30s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.1657403e-05, y=-1.042)  [0.11s]
set  m.optics.focusing.tem.defocus = 6.55884369858714e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.30s]
set  m.optics.focusing.tem.defocus = -5.609581530039852e-07  [0.11s]
get  m.optics.focusing.tem.defocus  [0.05s]
```

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]