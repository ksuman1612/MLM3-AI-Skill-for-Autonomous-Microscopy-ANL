Before writing the skill I want to measure four things: how the Thon rings look at 512 px and 1024 px, the sign and scale of the defocus control, whether it has hysteresis, and what each image costs in time.

At 200 kx, a 512 px image has a Nyquist limit near 0.86 /nm. Rings should therefore be plentiful at 2 to 6 um of defocus but missing below about 0.7 um. If so, deliberate offsets should give both magnitude and sign from a few quick images.

The experiment steps only the defocus. It returns power spectra in equal k² bins, image statistics, timings and a trial ring fit, which I can compare with the true defocus. A repeat at the starting setting checks for drift and hysteresis.

```experiment
import time
import numpy as np
from scipy.ndimage import gaussian_filter1d
from autoscript_tem_microscope_client.enumerations import CameraType

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Experiment: ring profiles against defocus steps", "parameters": {}}


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def profile(img, px_nm, nb):
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    p = np.abs(np.fft.fftshift(np.fft.fft2(a))) ** 2
    f = np.fft.fftshift(np.fft.fftfreq(n, px_nm))
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * nb).astype(int)
    ok = idx < nb
    s = np.bincount(idx[ok], weights=p[ok], minlength=nb)
    c = np.bincount(idx[ok], minlength=nb)
    return (np.arange(nb) + 0.5) / nb * kmax2, s / np.maximum(c, 1)


def fit(k2, p, lam):
    y = np.log(p + 1e-9)
    y = y - gaussian_filter1d(y, len(y) / 12.0)
    use = np.arange(len(y)) >= max(2, len(y) // 25)
    grid = np.arange(300.0, 9000.0, 20.0)
    sc = []
    for d in grid:
        t = -np.cos(2 * np.pi * lam * d * k2)
        t = t - gaussian_filter1d(t, len(y) / 12.0)
        a = y[use] - y[use].mean()
        b = t[use] - t[use].mean()
        sc.append(float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-12)))
    sc = np.array(sc)
    i = int(np.argmax(sc))
    far = np.abs(grid - grid[i]) > 300
    j = int(np.argmax(np.where(far, sc, -9)))
    return [float(grid[i]), round(float(sc[i]), 3), float(grid[j]), round(float(sc[j]), 3)]


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    d0 = foc.defocus
    volts = float(m.optics.acceleration_voltage.value)
    lam = wavelength_nm(volts)
    out = {"volts": volts, "d0": float(d0), "images": []}
    plan = [(0.0, 512, 1.0), (1.0, 512, 1.0), (3.0, 512, 1.0), (-1.0, 512, 1.0),
            (-3.0, 512, 1.0), (0.0, 512, 1.0), (0.0, 1024, 1.0), (3.0, 1024, 1.0)]
    try:
        for off, size, expo in plan:
            foc.defocus = d0 + off * 1e-6
            t = time.time()
            r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, expo)
            dt = time.time() - t
            a = np.asarray(r.data, dtype=float)
            px = float(r.metadata.binary_result.pixel_size.x) * 1e9
            k2, p = profile(a, px, 256)
            f = fit(k2, p, lam)
            nb = 64 if size == 512 else 96
            _, q = profile(a, px, nb)
            lg = np.log10(q + 1e-9)
            out["images"].append({
                "off_um": off, "size": size, "t": round(dt, 2), "px_nm": round(px, 4),
                "mean": round(float(a.mean()), 1), "std": round(float(a.std()), 1),
                "max": float(a.max()), "min": float(a.min()),
                "fit": f, "top": round(float(lg.max()), 2),
                "lp": " ".join(str(int(round(100 * (v - lg.min())))) for v in lg)})
    finally:
        foc.defocus = d0
    return out
```