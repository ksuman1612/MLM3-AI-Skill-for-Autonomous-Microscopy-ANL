**Design.** The e01 fits track |defocus| to within about 30 nm at 512 px, and a lens step changes true defocus 1:1 with the same sign. One image gives only the magnitude, so the skill does this:

1. **Coarse:** it takes three 512 px images at lens offsets 0, +2 and -2 um. It then fits one signed defocus to all three ring profiles together. At least two of the three always show strong rings, and the steps settle the sign and reject harmonics.
2. **Check:** it images at +1.5 and -1.5 um around the estimated focus. Half the difference of the two magnitudes is the remaining error, and their mean must equal 1.5 um. The skill corrects the lens, and repeats the check if the error was large.
3. **Fallbacks:** an empty view (contrast near shot noise) triggers a small outward stage search. A poor fit on material is retried at 1024 px, then elsewhere. If nothing verifies, the lens and stage go back and it returns `"verified": False`.

A normal run needs five images, about 3 s of acquisition going by the e01 timings. The search is untested.

```python
import time
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Signed defocus from a joint Thon ring fit at known lens steps, "
                        "checked symmetrically on both sides of focus",
         "parameters": {}}

NB = 256                                  # bins, linear in k^2
GRID = np.arange(300.0, 9000.0, 10.0)     # |defocus| in nm
TIME_BUDGET_S = 45.0


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def ring_profile(img, px_nm):
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    p = np.abs(np.fft.fft2(a)) ** 2
    f = np.fft.fftfreq(n, px_nm)
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * NB).astype(int)
    ok = idx < NB
    s = np.bincount(idx[ok], weights=p[ok], minlength=NB)
    c = np.bincount(idx[ok], minlength=NB)
    return (np.arange(NB) + 0.5) / NB * kmax2, s / np.maximum(c, 1)


class Fitter:
    """Correlation of a detrended log power profile with ring patterns."""

    def __init__(self, lam):
        self.lam = lam
        self.cache = {}
        self.first = NB // 25

    def templates(self, k2, px_nm):
        key = round(px_nm, 5)
        if key not in self.cache:
            t = -np.cos(2 * np.pi * self.lam * GRID[:, None] * k2[None, :])
            t = t - gaussian_filter1d(t, NB / 12.0, axis=1)
            t = t[:, self.first:]
            t = t - t.mean(axis=1, keepdims=True)
            t = t / np.sqrt((t * t).sum(axis=1, keepdims=True) + 1e-12)
            self.cache[key] = t
        return self.cache[key]

    def curve(self, img, px_nm):
        k2, p = ring_profile(img, px_nm)
        y = np.log(p + 1e-9)
        y = y - gaussian_filter1d(y, NB / 12.0)
        y = y[self.first:]
        y = y - y.mean()
        y = y / np.sqrt((y * y).sum() + 1e-12)
        return self.templates(k2, px_nm) @ y


def is_empty(img):
    """True when the view holds little more than shot noise."""
    a = np.asarray(img, dtype=float)
    mean = float(a.mean())
    if mean < 20:
        return True
    n = min(a.shape)
    r = a - gaussian_filter(a, n / 25.0)
    return float(r.std()) / mean < 2.0 / np.sqrt(mean)


def joint_fit(curves, offsets_nm):
    """One signed defocus (at offset 0) that explains all images."""
    d = np.arange(-6000.0, 6001.0, 10.0)
    total = np.zeros_like(d)
    for c, off in zip(curves, offsets_nm):
        total += np.interp(np.abs(d + off), GRID, c, left=0.0, right=0.0)
    i = int(np.argmax(total))
    far = np.abs(d - d[i]) > 400
    return float(d[i]), float(total[i]), float(total[far].max())


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    t0 = time.time()
    start_lens = float(foc.defocus)
    p0 = m.specimen.stage.position
    x0, y0 = float(p0.x), float(p0.y)
    fitter = Fitter(wavelength_nm(float(m.optics.acceleration_voltage.value)))
    log = []
    state = {"images": 0, "expo": 1.0, "moved": False}

    def left():
        return TIME_BUDGET_S - (time.time() - t0)

    def shoot(lens, size):
        foc.defocus = lens
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, state["expo"])
        state["images"] += 1
        a = np.asarray(r.data, dtype=float)
        return a, float(r.metadata.binary_result.pixel_size.x) * 1e9

    def check(lens, size):
        """Image both sides of the supposed focus; return error in nm or None."""
        step = 1500.0
        mags, scores = [], []
        for sign in (1.0, -1.0):
            a, px = shoot(lens + sign * step * 1e-9, size)
            c = fitter.curve(a, px)
            near = np.abs(GRID - step) <= 700
            cc = np.where(near, c, -9.0)
            i = int(np.argmax(cc))
            mags.append(float(GRID[i]))
            scores.append(float(cc[i]))
        err = 0.5 * (mags[0] - mags[1])
        half_sum = 0.5 * (mags[0] + mags[1])
        ok = min(scores) > 0.5 and abs(half_sum - step) < 100
        log.append({"check_nm": mags, "scores": [round(s, 3) for s in scores],
                    "error_nm": err, "ok": ok})
        return err if ok else None

    def focus_here(size, first=None):
        """Return the verified lens value, or None."""
        offs = [0.0, 2000.0, -2000.0]
        curves = []
        for off in offs:
            if off == 0.0 and first is not None:
                a, px = first
            else:
                a, px = shoot(start_lens + off * 1e-9, size)
            curves.append(fitter.curve(a, px))
        d, best, second = joint_fit(curves, offs)
        log.append({"size": size, "defocus_nm": d, "score": round(best, 3),
                    "second": round(second, 3)})
        if best < 0.8 or best - second < 0.15:
            return None
        lens = start_lens - d * 1e-9
        for _ in range(3):
            if left() < 5:
                return None
            err = check(lens, size)
            if err is None:
                return None
            lens -= err * 1e-9
            if abs(err) < 150:
                return lens
        return None

    # start view first, then rings of growing radius around it
    places = [(0.0, 0.0)]
    for radius, count in ((0.4, 4), (0.9, 6), (1.6, 8), (2.6, 8)):
        for j in range(count):
            ang = 2 * np.pi * j / count
            places.append((radius * np.cos(ang), radius * np.sin(ang)))

    result = None
    error = None
    try:
        for dx, dy in places:
            if left() < 8:
                break
            if dx != 0.0 or dy != 0.0:
                m.specimen.stage.absolute_move(
                    StagePosition(x=x0 + dx * 1e-6, y=y0 + dy * 1e-6))
                state["moved"] = True
            first = shoot(start_lens, 512)
            mean = float(first[0].mean())
            if mean < 5000 and state["expo"] < 8:
                state["expo"] = float(min(8.0, state["expo"] * 40000.0 / max(mean, 1.0)))
                first = shoot(start_lens, 512)
            elif first[0].max() >= 0.98 * 8000 * 64:
                state["expo"] = state["expo"] * 0.1
                first = shoot(start_lens, 512)
            if is_empty(first[0]):
                log.append({"place_um": [round(dx, 2), round(dy, 2)], "empty": True})
                continue
            result = focus_here(512, first)
            if result is None and left() > 18:
                result = focus_here(1024)
            if result is not None:
                break
    except Exception as exc:
        error = repr(exc)
        result = None

    if result is not None:
        foc.defocus = result
    else:
        foc.defocus = start_lens
        if state["moved"]:
            try:
                m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            except Exception as exc:
                error = (error or "") + " restore: " + repr(exc)

    out = {"verified": result is not None,
           "lens_change_nm": (float(foc.defocus) - start_lens) * 1e9,
           "images": state["images"], "stage_moved": state["moved"],
           "time_s": round(time.time() - t0, 2), "log": log}
    if error:
        out["error"] = error
    return out
```