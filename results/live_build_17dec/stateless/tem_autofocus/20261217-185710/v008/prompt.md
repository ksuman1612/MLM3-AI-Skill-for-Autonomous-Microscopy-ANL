Repair the skill for the task `tem_autofocus`. This is iteration 8.

## Attempts so far

- v001: train 3/3, holdout 3/3, stress 3/9, mean final error 16.46, mean 1.8 s - stress 3/9
    change made: **Status:** this first version has not been run. It relies on the facts in your lessons, and I flag what needs checking below.
- v002: train 3/3, holdout 3/3, stress 2/9, mean final error 8.053, mean 2.1 s - stress 2/9
    change made: **Diagnosis**
- v003: train 3/3, holdout 3/3, stress 4/9, mean final error 9.211, mean 1.4 s - stress 4/9
    change made: **Diagnosis** (from the logs only; I could not run v003 here)
- v004: train 3/3, holdout 3/3, stress 6/9, mean final error 5.467, mean 1.4 s - stress 6/9
    change made: **Diagnosis** (from the logs only; I had only a file reader here, so v004 has not been run)
- v005: train 3/3, holdout 3/3, stress 8/9, mean final error 2.185, mean 1.4 s - stress 8/9
    change made: **Diagnosis** (from the logs only; I had just a file reader, so v005 has not been run)
- v006: train 3/3, holdout 3/3, stress 8/9, mean final error 4.583, mean 1.4 s - stress 8/9
    change made: **Diagnosis** (from the logs only; I had just a file reader here, so v006 has not been run)
- v007: train 3/3, holdout 3/3, stress 7/9, mean final error 5.382, mean 1.5 s - stress 7/9
    change made: **Diagnosis** (from the logs only; v007 has not been run)

## Best version so far (v005)

- v005: train 3/3, holdout 3/3, stress 8/9, mean final error 2.185, mean 1.4 s - stress 8/9
    change made: **Diagnosis** (from the logs only; I had just a file reader, so v005 has not been run)

```python
"""TEM autofocus.

Normal case: Thon rings at two known, large defocus offsets (+S and -S, S = 5 um). The start defocus D0 is within about
+-3 um, so the signs are known:  E+ = S + D0,  E- = S - D0, and (E+ + E-)/(2S) = 1 is a built-in check.

Fallback 1 (edges, crystals, little film): a focal series at one stage position. All frames show the same object, so
F_i(k) = O(k) sin(pi lam k^2 (r_i + D0)) with the same unknown O(k). The cross-spectra between the frames give D0 with
its sign, without any assumption about the spectrum of the object. An image shift proportional to defocus (beam tilt)
is fitted too. The series is then repeated close to focus, where strong phase objects are linear in defocus as well.

Fallback 2 (only vacuum within reach): the objective lens also changes the spread of the beam, so the count rate in
vacuum depends on the lens setting: 1/sqrt(rate) is linear in defocus. With a stored calibration of that line the rate
gives the lens setting for focus. This is a calibrated preset and not a measurement on the specimen: it holds only for
the default illumination, the calibrated pixel size and a specimen at z = 0. It is always reported as not verified.

Fallback 3: if the beam calibration is rejected, the stage walks out of the hole to the specimen edge."""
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
                        "stable_nm": 45.0, "max_frames": 70, "max_time_s": 300.0, "beam_log_um": 30.0}}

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

# Beam-spread calibration in vacuum: 1e3 / sqrt(counts per s and pixel) = BEAM_Y0 - BEAM_SLOPE * defocus[um].
# Fitted to three runs with known defocus (residuals 7, 15 and 22 nm); default illumination, specimen at z = 0.
BEAM_Y0, BEAM_SLOPE = 4.183048, 0.0358943
BEAM_PX, BEAM_INTENSITY = 0.609e-9, 0.457          # conditions of the calibration
BEAM_SAME = 4e-4                                   # vacuum frames must agree to this relative count rate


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
        max_d0_um=3.6, settle_s=0.1, stable_nm=45.0, max_frames=70, max_time_s=300.0, beam_log_um=30.0, **_ignored):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    lam = _wavelength(ht_kv)
    s = step_um * 1e-6
    bias, max_d0 = bias_nm * 1e-9, max_d0_um * 1e-6
    d_start = float(foc.defocus)
    target = d_start                                      # written in `finally`, whatever happens
    frames, series_log, unverified, notes = [], [], [], []
    empty = []                                            # (rate, stage offset) of frames without any texture at +S
    st = {"d0": None, "method": "none", "verified": False, "csum": None, "stage0": None, "offset": (0.0, 0.0),
          "vac_rate": None, "beam": None}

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
                if expo > exposure_s:                     # same exposure as the beam calibration
                    empty.append((fp["rate"], st["offset"]))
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

    def beam_focus(expo):
        """Lens setting for focus from the beam spread in vacuum (stored calibration, not a specimen measurement)."""
        info = {"n_empty": len(empty), "accepted": False}
        st["beam"] = info

        def reject(why):
            info["rejected"] = why
            notes.append("beam calibration rejected: " + why)
            print(notes[-1])
            return False

        if len(empty) < 3:
            return reject("only %d frames without texture" % len(empty))
        top, where = max(empty, key=lambda q: q[0])       # vacuum transmits most
        same = [q[0] for q in empty if q[0] >= top * (1 - BEAM_SAME)]
        info["rates"] = [round(q[0], 1) for q in empty]
        if len(same) < 3:
            return reject("count rates differ, vacuum not certain")
        px = frames[-1]["px"]
        if abs(px / BEAM_PX - 1) > 0.01:
            return reject("pixel size %.4f nm" % (px * 1e9))
        intensity = float(m.optics.intensity)
        info["intensity"] = intensity
        if abs(intensity - BEAM_INTENSITY) > 0.002:
            return reject("beam intensity %.5f is not the default" % intensity)

        if where != st["offset"]:
            go(*where)
        y_plus = 1e3 / math.sqrt(float(np.median(same)))
        y_minus = 1e3 / math.sqrt(max(measure(-s, expo, s - max_d0, s + max_d0)["rate"], 1e-9))
        slope = (y_minus - y_plus) / (2 * step_um)
        d = (BEAM_Y0 - y_plus) / BEAM_SLOPE * 1e-6 - s
        info.update({"y_plus": round(y_plus, 6), "y_minus": round(y_minus, 6), "slope": round(slope, 7),
                     "D0_nm": round(d * 1e9, 1),
                     "D0_from_minus_nm": round(((BEAM_Y0 - y_minus) / BEAM_SLOPE + step_um) * 1e3, 1)})
        print("beam spread: D0=%+.1f nm (from -S: %+.1f), slope %.6f (stored %.6f), intensity %.5f" % (
            d * 1e9, info["D0_from_minus_nm"], slope, BEAM_SLOPE, intensity))
        if abs(slope / BEAM_SLOPE - 1) > 0.02:
            return reject("slope %.6f" % slope)
        if abs(d) > max_d0:
            return reject("D0 = %.0f nm is out of range" % (d * 1e9))
        info["accepted"] = True
        st.update({"d0": d, "method": "beam_spread_calibration", "verified": False})
        if beam_log_um > 0:                               # data for a calibration without the beam current; not used
            try:
                far = [[r, round(measure(r * 1e-6, expo, s - max_d0, s + max_d0)["rate"], 1)]
                       for r in (-beam_log_um, beam_log_um)]
                info["far_rates"] = far
            except Exception as exc:
                notes.append("far beam frames failed: %s" % str(exc)[:100])
        return True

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
                states.append(visit(ox, oy, expo2))
            if st["d0"] is None and budget() and not beam_focus(expo2):
                if all(q in ("vacuum", "solid") for q in states):
                    print("no texture nearby: walking out to the specimen edge")
                    for ux, uy in ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)):
                        if st["d0"] is None and budget():
                            walk(ux, uy, expo2)
        except Exception as exc:                          # keep what was measured so far
            notes.append("search stopped: %s" % str(exc)[:120])
            print(notes[-1])

        if st["d0"] is None and unverified:
            best = max(unverified, key=lambda q: q[0])
            st.update({"d0": float(best[1]), "method": "unverified_candidate"})
        if st["d0"] is not None:
            target = d_start - st["d0"]
        if st["method"] in ("none", "beam_spread_calibration") and st["offset"] != (0.0, 0.0):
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
        "beam_calibration": st["beam"],
        "notes": notes,
        "series": series_log[-3:],
        "stage_offset_um": list(st["offset"]),
        "frames": [brief(f) for f in frames],
        "elapsed_s": time.time() - t0,
    }

```

## The version just tested (v007)

```python
"""TEM autofocus.

Normal case: Thon rings at two known, large defocus offsets (+S and -S, S = 5 um). The start defocus D0 is within about
+-3 um, so the signs are known:  E+ = S + D0,  E- = S - D0, and (E+ + E-)/(2S) = 1 is a built-in check.
If one of the two |defocus| values is short (few rings) and the sum is not the usual one, both readings can share an
error. A second pair, centred on the first estimate, then has |defocus| = S on both sides and the shared error cancels.

Fallback 1 (edges, crystals, little film): a focal series at one stage position. All frames show the same object, so
F_i(k) = O(k) sin(pi lam k^2 (r_i + D0)) with the same unknown O(k). The cross-spectra between the frames give D0 with
its sign, without any assumption about the spectrum of the object. An image shift proportional to defocus (beam tilt)
is fitted too. The series is then repeated close to focus, where strong phase objects are linear in defocus as well.
Very strong objects still bias it, so its result is compared with the beam spread (below) before it is accepted.

Fallback 2 (vacuum): the objective lens also changes the spread of the beam, so the count rate in vacuum depends on the
lens setting: 1/sqrt(rate) is linear in defocus. With a stored calibration of that line the rate gives the lens setting
for focus. It is used when only vacuum is within reach, or when it contradicts a focal series. This is a calibrated
preset and not a measurement on the specimen: it holds only for the default illumination, the calibrated pixel size and
a specimen at z = 0. A result taken from it is always reported as not verified.

Fallback 3: if the beam calibration is rejected, the stage walks out of the hole to the specimen edge."""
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
                        "stable_nm": 45.0, "max_frames": 70, "max_time_s": 300.0, "beam_log_um": 0.0,
                        "beam_tol_nm": 40.0}}

DF_STEP = 12.5e-9
DF_GRID = np.arange(0.3e-6, 11.0e-6, DF_STEP)      # |defocus| candidates of the Thon fit (m)
PHASE = 0.07                                       # phase of the unsigned template (rad); causes the -40 nm bias
K_MIN, K_MAX = 0.15e9, 1.15e9                      # band of the Thon fit (1/m)
SHORT_DF = 3.0e-6                                  # below this |defocus| the Thon fit has few rings
SHORT_EXCESS, SHORT_TOL = 40e-9, 50e-9             # usual E+ + E- - 2S of a pair with one short |defocus|
RECENTRE_TOL = 0.04                                # largest |csum - 1| for which a second, centred pair is tried
RECENTRE_STEP = 150e-9                             # largest change of the start defocus by the second pair
TILE, HOP = 128, 64                                # tile analysis (px)
SER_KMIN = 0.06e9                                  # focal series: lowest spatial frequency (1/m)
SER_K_WIDE, SER_K_NEAR = 0.50e9, 0.75e9            # highest one for the coarse and the near-focus fit (1/m)
CLIP = 0.15                                        # focal series: contrast limit relative to the median
MODEL_ERR = 0.10                                   # share of the signal that the linear model may miss
AMP2 = (0.03, 0.3)                                 # power of independent amplitude contrast / phase contrast

# Beam-spread calibration in vacuum: 1e3 / sqrt(counts per s and pixel) = BEAM_Y0 - BEAM_SLOPE * defocus[um].
# Fitted to three runs with known defocus (residuals 7, 15 and 22 nm); default illumination, specimen at z = 0.
BEAM_Y0, BEAM_SLOPE = 4.183048, 0.0358943
BEAM_PX, BEAM_INTENSITY = 0.609e-9, 0.457          # conditions of the calibration
BEAM_SAME = 4e-4                                   # vacuum frames must agree to this relative count rate
# The specimen absorbs a little, so the rate on it gives a start defocus that is too low (35-120 nm in logged runs).
SPEC_LOW, SPEC_HIGH = -60e-9, 130e-9               # accepted (series - estimate from the rate on the specimen)
VAC_LOW, VAC_HIGH = -60e-9, 600e-9                 # accepted (vacuum estimate - estimate on the specimen)


def _wavelength(kv):
    v = kv * 1e3
    return 12.2643e-10 / math.sqrt(v * (1.0 + 0.978476e-6 * v))


def _rate_d0(rate, r):
    """Start defocus (m) from the count rate at lens offset r, with the stored beam-spread line."""
    return (BEAM_Y0 - 1e3 / math.sqrt(max(rate, 1e-9))) / BEAM_SLOPE * 1e-6 - r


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
        max_d0_um=3.6, settle_s=0.1, stable_nm=45.0, max_frames=70, max_time_s=300.0, beam_log_um=0.0,
        beam_tol_nm=40.0, **_ignored):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    lam = _wavelength(ht_kv)
    s = step_um * 1e-6
    bias, max_d0, beam_tol = bias_nm * 1e-9, max_d0_um * 1e-6, beam_tol_nm * 1e-9
    d_start = float(foc.defocus)
    target = d_start                                      # written in `finally`, whatever happens
    frames, series_log, unverified, notes = [], [], [], []
    recentred = []                                        # log of the second, centred pairs
    empty = []                                            # (rate, stage offset) of frames without any texture at +S
    holes = []                                            # the same, but for every exposure time
    st = {"d0": None, "method": "none", "verified": False, "csum": None, "stage0": None, "offset": (0.0, 0.0),
          "vac_rate": None, "beam": None, "conflict": None, "use_beam": True, "intensity": None}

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
        f = {"r": float(r), "px": px, "n": n, "data": data, "spec": spec, "lo": lo, "hi": hi, "expo": expo,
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

    def beam_conditions():
        """Reason why the stored beam calibration does not apply, or None."""
        px = frames[-1]["px"]
        if abs(px / BEAM_PX - 1) > 0.01:
            return "pixel size %.4f nm" % (px * 1e9)
        if st["intensity"] is None:
            st["intensity"] = float(m.optics.intensity)
        if abs(st["intensity"] - BEAM_INTENSITY) > 0.002:
            return "beam intensity %.5f is not the default" % st["intensity"]
        return None

    def contradicted(d, near, quality):
        """Compare a focal-series result with the beam spread; a contradiction is stored in st['conflict']."""
        if not st["use_beam"] or beam_conditions() is not None:
            return False
        spec = float(np.median([_rate_d0(it["rate"], it["r"]) for it in near]))
        vac = _rate_d0(max(q[0] for q in empty), s) if empty else None
        if vac is not None:
            bad = abs(d - vac) > beam_tol
        else:
            bad = not (SPEC_LOW <= d - spec <= SPEC_HIGH)
        print("  beam check: series %+.0f nm, rate on specimen %+.0f nm, vacuum %s -> %s" % (
            d * 1e9, spec * 1e9, "none" if vac is None else "%+.0f nm" % (vac * 1e9), "conflict" if bad else "ok"))
        if bad:
            st["conflict"] = {"series": d, "quality": quality, "spec": spec, "vac_first": vac, "checks": [],
                              "outcome": "open"}
        return bad

    def series(first, expo):
        """Focal series at this stage position: coarse fit over the whole range, then pairs close to focus."""
        g = _geometry(first[0]["n"], first[0]["px"])
        items = []

        def keep(f):
            it = _series_item(f["data"], f["r"], g)
            it["rate"] = f["rate"]
            items.append(it)

        def add(r):
            keep(measure(r, expo, 0.3e-6, s + max_d0))

        for f in first:
            keep(f)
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
                if contradicted(new, near, quality):
                    unverified.append((2.0 + quality, new))
                    return False
                st.update({"d0": new, "method": "series", "verified": True})
                return True
        if abs(d) <= max_d0:
            unverified.append((1.0 + quality, d))
        return False

    def centred_pair(ep, em, expo):
        """Second Thon pair around the first estimate: |defocus| is about S on both sides, so shared errors cancel.

        Returns True if st['d0'] was set."""
        # half difference, corrected for the usual excess of the short reading
        guess = 0.5 * (ep - em) + (-0.5 if ep < em else 0.5) * SHORT_EXCESS
        csum = (ep + em) / (2 * s)
        log = {"first_csum": round(csum, 4), "first_long_only_nm": round((s - em if ep < em else ep - s) * 1e9, 1),
               "first_half_difference_nm": round(guess * 1e9, 1), "accepted": False}
        recentred.append(log)
        if abs(guess) > max_d0:
            return False
        if budget(2):
            lo, hi = s - 1.5e-6, s + 1.5e-6
            a = measure(-guess + s, expo, lo, hi)["whole"]
            b = measure(-guess - s, expo, lo, hi)["whole"]
            if min(a["rho"], b["rho"]) >= rho_good:
                e1, e2 = a["df"] - bias, b["df"] - bias
                d = guess + 0.5 * (e1 - e2)
                csum2 = (e1 + e2) / (2 * s)
                ok = abs(csum2 - 1) <= csum_tol and abs(d - guess) <= RECENTRE_STEP and abs(d) <= max_d0
                log.update({"D0_nm": round(d * 1e9, 1), "csum": round(csum2, 4), "accepted": bool(ok)})
                print("centred pair: D0=%+.1f nm (first %+.1f) csum=%.4f accepted=%s" % (
                    d * 1e9, guess * 1e9, csum2, ok))
                if ok:
                    st.update({"d0": d, "method": "centred_pair", "verified": True, "csum": csum2})
                    return True
        if abs(csum - 1) <= csum_tol:
            print("centred pair not usable: half difference of the first pair, %+.1f nm" % (guess * 1e9))
            st.update({"d0": guess, "method": "pair_half_difference", "verified": False, "csum": csum})
            return True
        return False

    def visit(ox, oy, expo, scout=False):
        """Measure at one stage position. Returns 'done', 'vacuum', 'solid' (no texture, not vacuum) or 'weak'.

        scout: only the Thon pair and the search for vacuum, no focal series."""
        if (ox, oy) != st["offset"]:
            go(ox, oy)
        lo, hi = s - max_d0, s + max_d0
        fp = measure(+s, expo, lo, hi)
        if not fp["whole"]["ok"]:
            analyse(fp)
            if fp["whole"]["flat"] < 1.3 and fp["tile"]["n_film"] < 3 and fp["aniso"] < 2.5:
                holes.append((fp["rate"], st["offset"]))
                if expo > exposure_s:                     # same exposure as the beam calibration
                    empty.append((fp["rate"], st["offset"]))
                if st["vac_rate"] is None:
                    st["vac_rate"] = fp["rate"]
                return "vacuum" if abs(fp["rate"] / st["vac_rate"] - 1) < 0.0015 else "solid"
        fm = measure(-s, expo, lo, hi)

        wp, wm = fp["whole"], fm["whole"]
        if min(wp["rho"], wm["rho"]) >= rho_good:
            ep, em = wp["df"] - bias, wm["df"] - bias
            excess = ep + em - 2 * s
            csum = (ep + em) / (2 * s)
            d = None
            if min(ep, em) >= SHORT_DF:
                if abs(csum - 1) <= csum_tol:
                    d = 0.5 * (ep - em)
            elif abs(excess - SHORT_EXCESS) <= SHORT_TOL:  # usual sum: the long reading is accurate
                d = ep - s if ep > em else s - em
            print("pair: E+=%.1f E-=%.1f nm csum=%.4f D0=%s" % (
                ep * 1e9, em * 1e9, csum, "open" if d is None else "%+.1f nm" % (d * 1e9)))
            if d is not None and abs(d) <= max_d0:
                st.update({"d0": d, "method": "pair", "verified": True, "csum": csum})
                return "done"
            if d is None and min(ep, em) < SHORT_DF and abs(csum - 1) <= RECENTRE_TOL:
                if centred_pair(ep, em, expo):
                    return "done"
        if scout:
            return "weak"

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

    def vacuum_check(where, expo):
        """Measure the beam spread in a hole and settle the conflict with the focal series."""
        c = st["conflict"]
        if where != st["offset"]:
            go(*where)
        lo, hi = s - max_d0, s + max_d0
        fp = next((f for f in frames if f["offset"] == where and f["r"] == float(s) and f["expo"] == expo), None)
        if fp is None:
            fp = measure(+s, expo, lo, hi)
        fm = measure(-s, expo, lo, hi)
        slope = (1e3 / math.sqrt(max(fm["rate"], 1e-9)) - 1e3 / math.sqrt(max(fp["rate"], 1e-9))) / (2 * step_um)
        d, d_minus = _rate_d0(fp["rate"], s), _rate_d0(fm["rate"], -s)
        ok = (abs(slope / BEAM_SLOPE - 1) <= 0.01 and abs(d) <= max_d0 and VAC_LOW <= d - c["spec"] <= VAC_HIGH)
        c["checks"].append({"at": list(where), "D0_nm": round(d * 1e9, 1), "D0_from_minus_nm": round(d_minus * 1e9, 1),
                            "slope": round(slope, 7), "rates": [round(fp["rate"], 1), round(fm["rate"], 1)],
                            "accepted": ok})
        print("vacuum check at (%.2f, %.2f): D0=%+.1f nm (from -S: %+.1f), slope %.6f (stored %.6f), accepted=%s" % (
            where[0], where[1], d * 1e9, d_minus * 1e9, slope, BEAM_SLOPE, ok))
        if not ok:
            return False
        if abs(d - c["series"]) <= beam_tol:              # the independent value confirms the series
            c["outcome"] = "series confirmed in vacuum"
            st.update({"d0": c["series"], "method": "series", "verified": True})
        else:
            c["outcome"] = "series replaced by the beam calibration"
            st.update({"d0": d, "method": "beam_spread_calibration", "verified": False})
        print(c["outcome"])
        return True

    def settle_conflict(moves, expo):
        """Known holes first, then look for a hole (or a good film area) at the positions not visited yet."""
        for _, where in sorted(holes, key=lambda q: -q[0])[:2]:
            if not budget():
                return
            if vacuum_check(where, expo):
                return
        for ox, oy in moves:
            if not budget(4):
                return
            state = visit(ox, oy, expo, scout=True)
            if state == "done":
                st["conflict"]["outcome"] = "replaced by a Thon pair"
                return
            if state in ("vacuum", "solid") and vacuum_check((ox, oy), expo):
                return
        notes.append("focal series contradicts the beam spread and no vacuum was found to settle it")
        print(notes[-1])

    def beam_focus(expo):
        """Lens setting for focus from the beam spread in vacuum (stored calibration, not a specimen measurement)."""
        info = {"n_empty": len(empty), "accepted": False}
        st["beam"] = info

        def reject(why):
            info["rejected"] = why
            notes.append("beam calibration rejected: " + why)
            print(notes[-1])
            return False

        if len(empty) < 3:
            return reject("only %d frames without texture" % len(empty))
        top, where = max(empty, key=lambda q: q[0])       # vacuum transmits most
        same = [q[0] for q in empty if q[0] >= top * (1 - BEAM_SAME)]
        info["rates"] = [round(q[0], 1) for q in empty]
        if len(same) < 3:
            return reject("count rates differ, vacuum not certain")
        why = beam_conditions()
        info["intensity"] = st["intensity"]
        if why is not None:
            return reject(why)

        if where != st["offset"]:
            go(*where)
        y_plus = 1e3 / math.sqrt(float(np.median(same)))
        y_minus = 1e3 / math.sqrt(max(measure(-s, expo, s - max_d0, s + max_d0)["rate"], 1e-9))
        slope = (y_minus - y_plus) / (2 * step_um)
        d = (BEAM_Y0 - y_plus) / BEAM_SLOPE * 1e-6 - s
        info.update({"y_plus": round(y_plus, 6), "y_minus": round(y_minus, 6), "slope": round(slope, 7),
                     "D0_nm": round(d * 1e9, 1),
                     "D0_from_minus_nm": round(((BEAM_Y0 - y_minus) / BEAM_SLOPE + step_um) * 1e3, 1)})
        print("beam spread: D0=%+.1f nm (from -S: %+.1f), slope %.6f (stored %.6f), intensity %.5f" % (
            d * 1e9, info["D0_from_minus_nm"], slope, BEAM_SLOPE, st["intensity"]))
        if abs(slope / BEAM_SLOPE - 1) > 0.02:
            return reject("slope %.6f" % slope)
        if abs(d) > max_d0:
            return reject("D0 = %.0f nm is out of range" % (d * 1e9))
        info["accepted"] = True
        st.update({"d0": d, "method": "beam_spread_calibration", "verified": False})
        if beam_log_um > 0:                               # optional calibration data; not used for the result
            try:
                far = [[r, round(measure(r * 1e-6, expo, s - max_d0, s + max_d0)["rate"], 1)]
                       for r in (-beam_log_um, beam_log_um)]
                info["far_rates"] = far
            except Exception as exc:
                notes.append("far beam frames failed: %s" % str(exc)[:100])
        return True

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
                if st["d0"] is not None or st["conflict"] is not None or not budget():
                    break
                states.append(visit(ox, oy, expo2))
            if st["conflict"] is not None:
                if st["d0"] is None:
                    settle_conflict(near_moves[len(states) - 1:], expo2)
            elif st["d0"] is None and budget() and not beam_focus(expo2):
                st["use_beam"] = False                    # calibration rejected: do not judge a series with it
                if all(q in ("vacuum", "solid") for q in states):
                    print("no texture nearby: walking out to the specimen edge")
                    for ux, uy in ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)):
                        if st["d0"] is None and budget():
                            walk(ux, uy, expo2)
        except Exception as exc:                          # keep what was measured so far
            notes.append("search stopped: %s" % str(exc)[:120])
            print(notes[-1])

        if st["d0"] is None and unverified:
            best = max(unverified, key=lambda q: q[0])
            st.update({"d0": float(best[1]), "method": "unverified_candidate"})
        if st["d0"] is not None:
            target = d_start - st["d0"]
        if (st["method"] in ("none", "beam_spread_calibration") or st["conflict"] is not None) \
                and st["offset"] != (0.0, 0.0):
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

    conflict = None
    if st["conflict"] is not None:
        c = st["conflict"]
        conflict = {"outcome": c["outcome"], "series_nm": round(c["series"] * 1e9, 1),
                    "series_q": round(c["quality"], 3), "rate_on_specimen_nm": round(c["spec"] * 1e9, 1),
                    "first_vacuum_nm": None if c["vac_first"] is None else round(c["vac_first"] * 1e9, 1),
                    "vacuum_checks": c["checks"]}

    return {
        "method": st["method"],
        "verified": st["verified"],
        "start_defocus_estimate_nm": None if st["d0"] is None else st["d0"] * 1e9,
        "final_defocus_readback_nm": final * 1e9,
        "start_defocus_readback_nm": d_start * 1e9,
        "n_frames": len(frames),
        "pair_csum": st["csum"],
        "pair_recentred": recentred,
        "series_conflict": conflict,
        "beam_calibration": st["beam"],
        "notes": notes,
        "series": series_log[-3:],
        "stage_offset_um": list(st["offset"]),
        "frames": [brief(f) for f in frames],
        "elapsed_s": time.time() - t0,
    }

```

## What happened

### seed 1: PASS in 1.5 s
check (ground truth): {"defocus_nm": 4.655451395972727}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 855.73950251403, "final_defocus_readback_nm": -855.7395025140302, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 0.9975324808823033, "pair_recentred": [], "series_conflict": null, "beam_calibration": null, "notes": [], "series": [], "stage_offset_um": [0.0, 0.0], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 63269, "flat": 10.79, "whole": [5803, 0.95]}, {"at": [0.0, 0.0], "r": -5000, "rate": 53207, "flat": 9.39, "whole": [4092, 0.94]}], "elapsed_s": 1.5055229663848877}

### seed 2: PASS in 1.5 s
check (ground truth): {"defocus_nm": -3.2343399901272183}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": -2532.315255877992, "final_defocus_readback_nm": 2532.315255877992, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 1.002002187464717, "pair_recentred": [], "series_conflict": null, "beam_calibration": null, "notes": [], "series": [], "stage_offset_um": [0.0, 0.0], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 59521, "flat": 6.31, "whole": [2448, 0.93]}, {"at": [0.0, 0.0], "r": -5000, "rate": 50340, "flat": 9.75, "whole": [7492, 0.94]}], "elapsed_s": 1.482574224472046}

### seed 3: PASS in 1.4 s
check (ground truth): {"defocus_nm": 8.255435562552888}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 2500.9441614387374, "final_defocus_readback_nm": -2500.9441614387374, "start_defocus_readback_nm": 0.0, "n_frames": 2, "pair_csum": 1.0038724613250392, "pair_recentred": [], "series_conflict": null, "beam_calibration": null, "notes": [], "series": [], "stage_offset_um": [0.0, 0.0], "frames": [{"at": [0.0, 0.0], "r": 5000, "rate": 65173, "flat": 11.21, "whole": [7461, 0.95]}, {"at": [0.0, 0.0], "r": -5000, "rate": 54669, "flat": 7.24, "whole": [2498, 0.91]}], "elapsed_s": 1.4044768810272217}

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 1.4 s

### stress cases (harder starts): 7/9 passed; the failures:

### seed 1 (stress case {"seed": 1, "specimen": "MgO_cubes_on_lacey"}): FAIL in 18.7 s
check (ground truth): {"defocus_nm": -83.03855277624194}
returned: {"method": "pair", "verified": true, "start_defocus_estimate_nm": 943.445677963966, "final_defocus_readback_nm": -1431.3835083241147, "start_defocus_readback_nm": -487.937830360149, "n_frames": 21, "pair_csum": 1.0153247746517782, "pair_recentred": [], "series_conflict": null, "beam_calibration": null, "notes": [], "series": [{"at": [1.5, 0.5], "coarse": 765, "contrast": [["5000", "0.5"], ["-5000", "0.39"], ["0", "0.26"], ["-2500", "0.35"], ["2500", "0.39"]], "steps": [{"h": "800", "wide": "1050", "n_near": "4", "shift": "[-0.36, 0.44]", "D0": "1154.9", "q": "0.428", "inside": "True", "phi_alt
log (skill's prints, tail):
```
...
ft=(-0.27, 0.47) px/um
frame 7: at (1.50, 0.50) r=+0.04 um |df|=4318 rho=0.436 flat=1.10 rate=58003 px=0.609 nm t=6.0s
frame 8: at (1.50, 0.50) r=-1.56 um |df|=4297 rho=0.371 flat=1.09 rate=56444 px=0.609 nm t=6.7s
  series h=800: wide D0=+1050, near D0=+1154.9 nm (4 frames) q=0.43 inside=True phi=[[-0.1, 1462, -27], [0.1, 786, 504], [0.2, 696, 882]] t=6.9s
frame 9: at (1.50, 0.50) r=-0.65 um |df|=4392 rho=0.454 flat=1.09 rate=57311 px=0.609 nm t=7.6s
frame 10: at (1.50, 0.50) r=-1.65 um |df|=4341 rho=0.495 flat=1.14 rate=56344 px=0.609 nm t=8.3s
  series h=500: wide D0=+1049, near D0=+1236.2 nm (3 frames) q=0.38 inside=True phi=[[-0.1, 1364, -18], [0.1, 1112, 23], [0.2, 994, 48]] t=8.6s
frame 11: at (1.50, 0.50) r=-0.84 um |df|=4303 rho=0.400 flat=1.07 rate=57129 px=0.609 nm t=9.2s
frame 12: at (1.50, 0.50) r=-1.64 um |df|=4272 rho=0.542 flat=1.14 rate=56359 px=0.609 nm t=9.9s
  series h=400: wide D0=+776, near D0=+847.0 nm (5 frames) q=0.54 inside=True phi=[[-0.1, 958, 29], [0.1, 711, 251], [0.2, 636, 706]] t=10.3s
frame 13: at (1.50, 0.50) r=-0.45 um |df|=4026 rho=0.323 flat=1.07 rate=57516 px=0.609 nm t=11.0s
frame 14: at (1.50, 0.50) r=-1.25 um |df|=4223 rho=0.446 flat=1.09 rate=56736 px=0.609 nm t=11.7s
  series h=400: wide D0=+846, near D0=+867.5 nm (9 frames) q=0.34 inside=True phi=[[-0.1, 1042, 329], [0.1, 683, 741], [0.2, 536, 1916]] t=12.4s
frame 15: at (1.50, 0.50) r=-0.47 um |df|=1709 rho=0.318 flat=1.04 rate=57492 px=0.609 nm t=13.1s
frame 16: at (1.50, 0.50) r=-1.27 um |df|=4408 rho=0.393 flat=1.08 rate=56702 px=0.609 nm t=13.8s
  series h=400: wide D0=+883, near D0=+878.8 nm (11 frames) q=0.30 inside=True phi=[[-0.1, 1067, 385], [0.1, 686, 835], [0.2, 535, 2205]] t=14.7s
frame 17: at (-1.00, 1.80) r=+5.00 um |df|=6264 rho=0.247 flat=0.99 rate=63310 px=0.609 nm t=15.4s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.3
frame 18: at (-2.00, -2.00) r=+5.00 um |df|=7366 rho=0.378 flat=1.02 rate=63307 px=0.609 nm t=16.2s
  tile |df|=nan rho=0.00 film/in=0/0; aniso=1.5
frame 19: at (2.50, -2.00) r=+5.00 um |df|=8174 rho=0.235 flat=1.03 rate=63305 px=0.609 nm t=16.9s
  tile |df|=nan rho=0.00 film/in=1/0; aniso=1.2
frame 20: at (0.80, -3.00) r=+5.00 um |df|=5980 rho=0.897 flat=17.03 rate=63678 px=0.609 nm t=17.8s
frame 21: at (0.80, -3.00) r=-5.00 um |df|=4093 rho=0.918 flat=12.93 rate=53425 px=0.609 nm t=18.5s
pair: E+=6020.1 E-=4133.2 nm csum=1.0153 D0=+943.4 nm
done: method=pair verified=True D0=943.4 nm final readback=-1431.4 nm, 21 frames, 18.7 s
```
microscope calls: 51 total, 21 frames; most used: set m.optics.focusing.tem.defocus x22 (1.88s), call m.acquisition.acquire_camera_image x21 (10.09s), call m.specimen.stage.absolute_move x5 (0.5s), get m.optics.focusing.tem.defocus x2 (0.08s), get m.specimen.stage.position x1 (0.04s)
last calls:
```
set  m.optics.focusing.tem.defocus = 4.51206216963985e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.35s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.9415431e-06, y=-1.842)  [0.09s]
set  m.optics.focusing.tem.defocus = 4.51206216963985e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.46s]
call m.specimen.stage.absolute_move(StagePosition(x=2.5584569e-06, y=-1.8425)  [0.11s]
set  m.optics.focusing.tem.defocus = 4.51206216963985e-06  [0.06s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.44s]
call m.specimen.stage.absolute_move(StagePosition(x=8.5845691e-07, y=-1.1842)  [0.08s]
set  m.optics.focusing.tem.defocus = 4.51206216963985e-06  [0.07s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.60s]
set  m.optics.focusing.tem.defocus = -5.487937830360149e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.51s]
set  m.optics.focusing.tem.defocus = -1.431383508324115e-06  [0.10s]
get  m.optics.focusing.tem.defocus  [0.05s]
```

### seed 2 (stress case {"seed": 2, "specimen": "MgO_cubes_on_lacey"}): FAIL in 12.2 s
check (ground truth): {"defocus_nm": -137.5894389604525}
returned: {"method": "centred_pair", "verified": true, "start_defocus_estimate_nm": -2398.021916845877, "final_defocus_readback_nm": 412.0906792015308, "start_defocus_readback_nm": -1985.9312376443465, "n_frames": 15, "pair_csum": 1.009316717386434, "pair_recentred": [{"first_csum": 0.9843, "first_long_only_nm": -2303.6, "first_half_difference_nm": -2402.1, "accepted": true, "D0_nm": -2398.0, "csum": 1.0093}], "series_conflict": {"outcome": "replaced by a Thon pair", "series_nm": -2728.0, "series_q": 0.766, "rate_on_specimen_nm": -2573.9, "first_vacuum_nm": null, "vacuum_checks": []}, "beam_calibration"
log (skill's prints, tail):
```
frame 1: at (0.00, 0.00) r=+5.00 um |df|=3971 rho=0.592 flat=2.17 rate=59677 px=0.609 nm t=0.6s
  tile |df|=2684 rho=0.86 film/in=10/5; aniso=3.3
frame 2: at (0.00, 0.00) r=-5.00 um |df|=6956 rho=0.597 flat=3.57 rate=50777 px=0.609 nm t=1.4s
  tile |df|=1605 rho=0.72 film/in=13/6; aniso=11.2
frame 3: at (0.00, 0.00) r=+0.00 um |df|=3665 rho=0.488 flat=2.52 rate=54846 px=0.609 nm t=2.1s
frame 4: at (0.00, 0.00) r=-2.50 um |df|=3920 rho=0.381 flat=3.07 rate=52796 px=0.609 nm t=2.8s
frame 5: at (0.00, 0.00) r=+2.50 um |df|=3973 rho=0.674 flat=1.22 rate=57078 px=0.609 nm t=3.4s
  series start -2550 nm (score 0.5025): D0=-2525 nm nll=-1108776 shift=(0.16, 0.86) px/um
  series start -2100 nm (score 0.4671): D0=-2496 nm nll=-1108708 shift=(0.04, 0.96) px/um
  series start -3000 nm (score 0.4630): D0=-2635 nm nll=-1107408 shift=(0.47, 0.69) px/um
frame 6: at (0.00, 0.00) r=+3.33 um |df|=1725 rho=0.345 flat=2.22 rate=57893 px=0.609 nm t=4.9s
frame 7: at (0.00, 0.00) r=+1.73 um |df|=3921 rho=0.653 flat=2.14 rate=56344 px=0.609 nm t=5.6s
  series h=800: wide D0=-2743, near D0=-2761.8 nm (3 frames) q=0.63 inside=True phi=[[-0.1, -2558, 4885], [0.1, -2982, -176], [0.2, -3187, 3181]] t=5.8s
frame 8: at (0.00, 0.00) r=+3.26 um |df|=1697 rho=0.338 flat=2.17 rate=57837 px=0.609 nm t=6.4s
frame 9: at (0.00, 0.00) r=+2.26 um |df|=3927 rho=0.558 flat=1.64 rate=56843 px=0.609 nm t=7.0s
  series h=500: wide D0=-2770, near D0=-2728.0 nm (4 frames) q=0.77 inside=True phi=[[-0.1, -2534, 4940], [0.1, -2911, 695], [0.2, -3068, 4982]] t=7.4s
  beam check: series -2728 nm, rate on specimen -2574 nm, vacuum none -> conflict
frame 10: at (1.50, 0.50) r=+5.00 um |df|=2398 rho=0.620 flat=6.17 rate=59706 px=0.609 nm t=8.3s
frame 11: at (1.50, 0.50) r=-5.00 um |df|=6995 rho=0.799 flat=12.35 rate=50875 px=0.609 nm t=9.0s
frame 12: at (-1.00, 1.80) r=+5.00 um |df|=2499 rho=0.928 flat=7.51 rate=59952 px=0.609 nm t=9.8s
frame 13: at (-1.00, 1.80) r=-5.00 um |df|=7264 rho=0.830 flat=19.68 rate=51537 px=0.609 nm t=10.5s
pair: E+=2539.5 E-=7303.6 nm csum=0.9843 D0=open
frame 14: at (-1.00, 1.80) r=+7.40 um |df|=5011 rho=0.941 flat=14.57 rate=62689 px=0.609 nm t=11.2s
frame 15: at (-1.00, 1.80) r=-2.60 um |df|=5003 rho=0.947 flat=14.80 rate=52949 px=0.609 nm t=11.9s
centred pair: D0=-2398.0 nm (first -2402.1) csum=1.0093 accepted=True
done: method=centred_pair verified=True D0=-2398.0 nm final readback=412.1 nm, 15 frames, 12.2 s
```
microscope calls: 38 total, 15 frames; most used: set m.optics.focusing.tem.defocus x16 (1.41s), call m.acquisition.acquire_camera_image x15 (7.13s), call m.specimen.stage.absolute_move x3 (0.32s), get m.optics.focusing.tem.defocus x2 (0.07s), get m.optics.intensity x1 (0.04s), get m.specimen.stage.position x1 (0.06s)
last calls:
```
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.50s]
set  m.optics.focusing.tem.defocus = -6.9859312376443465e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.46s]
call m.specimen.stage.absolute_move(StagePosition(x=-1.9535515e-06, y=9.8693)  [0.10s]
set  m.optics.focusing.tem.defocus = 3.014068762355653e-06  [0.10s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.50s]
set  m.optics.focusing.tem.defocus = -6.9859312376443465e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.51s]
set  m.optics.focusing.tem.defocus = 5.416151527988259e-06  [0.08s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.49s]
set  m.optics.focusing.tem.defocus = -4.5838484720117404e-06  [0.11s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.4)  [0.51s]
call m.specimen.stage.absolute_move(StagePosition(x=-9.5355146e-07, y=-8.130)  [0.10s]
set  m.optics.focusing.tem.defocus = 4.1209067920153074e-07  [0.11s]
get  m.optics.focusing.tem.defocus  [0.04s]
```

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


## Progress has stalled

The final error has improved by less than 20% over the last 2 tested versions (best before: 2.185;
best since: 4.583). A procedure that converges cleanly to the wrong point usually has a systematic bias in
its measurement, not a bug in its search. Before writing another algorithm, decide which of these it is and make the
next version test it (print the numbers that would tell):

- measurement order or drift: does the signal change if the same setting is measured again later, or if the order
  of measurements is reversed? Symmetric sequences (A-B-A) cancel linear drift.
- history or hysteresis: does a setting read differently depending on the direction it was approached from?
  Approaching every value from the same side makes the history identical.
- signal too weak for the precision needed: compare the signal per unit of correction with the frame-to-frame
  scatter; a larger lever arm or averaging may be needed.
- image artefacts: clipping at the field edge, saturation, a threshold that moves with brightness.
- calibration: a wrong sign, scale or a Jacobian measured under different conditions than it is used in.

State in your diagnosis which cause the evidence points to and how the new version checks it.

Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]