**Diagnosis**
- **Empty test:** empty views measure std/mean ≈ 2.4/√mean at both 512 and 1024 px. My threshold is 2.0, so no hole was recognised and each one cost about 6 useless images.
- **SrTiO3:** all logged views are empty. The search reaches only 2.6 µm, while material was measured 10 to 32 µm away. Finer stepping cannot fix this, so it needs a low-magnification overview.
- **MgO:** this result was verified but 60 nm off. Both 512 px check fits gave 1510 nm (true 1440 and 1565) with weak scores of 0.64. A 1024 px check reaches twice the spatial frequency, so it is about 4 times more sensitive to defocus.

The last two fixes to the threshold and the check are clear. The overview is not: I don't know the available fields, beam coverage, saturation, image-to-stage axes, or whether focus survives a magnification change. This experiment measures those.

```experiment
import time
import numpy as np
from scipy.ndimage import gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Experiment: low magnification overview, axes, beam coverage",
         "parameters": {}}

CHARS = "0123456789abcdefghijklmnopqrstuvwxyz"


def thumb(a, n=12):
    s = min(a.shape) // n
    b = a[:n * s, :n * s].reshape(n, s, n, s).mean(axis=(1, 3))
    top = max(float(b.max()), 1e-9)
    q = np.clip(b / top * 35, 0, 35).astype(int)
    return "/".join("".join(CHARS[v] for v in row) for row in q)


def shift_px(a, b):
    """Displacement (row, col) of the content of b relative to a."""
    n = min(a.shape)
    w = np.outer(np.hanning(n), np.hanning(n))

    def prep(u):
        u = gaussian_filter(u[:n, :n], 1.5)
        u = u / max(float(u.mean()), 1e-9)
        u = u - gaussian_filter(u, n / 10.0)
        return np.fft.fft2((u - u.mean()) * w)

    c = np.real(np.fft.ifft2(prep(b) * np.conj(prep(a))))
    i, j = np.unravel_index(int(np.argmax(c)), c.shape)
    peak = float((c.max() - c.mean()) / (c.std() + 1e-12))
    i = int(i) - n if i > n // 2 else int(i)
    j = int(j) - n if j > n // 2 else int(j)
    return [i, j, round(peak, 1)]


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    mag = m.optics.magnification
    foc = m.optics.focusing.tem
    mag0 = mag.value
    d0 = float(foc.defocus)
    int0 = float(m.optics.intensity)
    spot0 = int(m.optics.spot_size_index)
    p = m.specimen.stage.position
    x0, y0 = float(p.x), float(p.y)
    vals = list(mag.available_values)
    noms = np.array([float(v.nominal) for v in vals])
    modes = [str(v.objective_lens_mode) for v in vals]
    out = {"mags": " ".join("%g%s" % (n, "L" if "LM" in s.upper() else "")
                            for n, s in zip(noms, modes)),
           "int0": int0, "spot0": spot0, "images": []}
    ref = {"px": None}

    def raw(expo):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, expo)
        a = np.asarray(r.data, dtype=float)
        px = float(r.metadata.binary_result.pixel_size.x) * 1e9
        return a, px, time.time() - t

    def shoot(tag, expo, show=True):
        """Image with exposure and, if needed, spot size adapted to the camera."""
        for _ in range(4):
            a, px, dt = raw(expo)
            hi = float(np.percentile(a, 99))
            if hi > 400000:
                if expo <= 0.00101:
                    s = int(m.optics.spot_size_index)
                    if s >= 9:
                        break
                    m.optics.spot_size_index = min(9, s + 3)
                else:
                    expo = max(0.001, expo * 0.1)
            elif hi < 3000 and expo < 5:
                expo = min(5.0, expo * 30000.0 / max(hi, 10.0))
            else:
                break
        mean = float(a.mean())
        hp = a - gaussian_filter(a, 20)
        rec = {"tag": tag, "t": round(dt, 2), "px": round(px, 3),
               "ex": round(expo, 4), "spot": int(m.optics.spot_size_index),
               "mean": round(mean), "p1": round(float(np.percentile(a, 1))),
               "p99": round(hi),
               "nz": round(float(hp.std()) / np.sqrt(max(mean, 1.0)), 2),
               "lit": round(float((a > 0.2 * hi).mean()), 2),
               "dI": round(float(m.optics.intensity) - int0, 4),
               "df": round((float(foc.defocus) - d0) * 1e9)}
        if show:
            rec["im"] = thumb(a)
        out["images"].append(rec)
        return a, px, expo

    def guess(px):
        return float(np.clip((ref["px"] / px) ** 2, 0.001, 1.0))

    try:
        a, px, _ = shoot("start", 1.0, False)
        ref["px"] = px
        nom0 = 200000.0
        picks = []
        for target in (50000, 20000, 10000, 5000, 3000, 1500, 600):
            i = int(np.argmin(np.abs(np.log(noms / target))))
            if i not in picks:
                picks.append(i)
        done = {}
        for i in picks:
            if time.time() - t0 > 24:
                break
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            a, px, ex = shoot("m%g" % noms[i], guess(px * nom0 / noms[i])
                              if i == picks[0] else guess(px * last / noms[i]))
            last = float(noms[i])
            done[i] = (px, ex)

        # image axes against stage axes at two low magnifications
        out["moves"] = []
        for target in (5000, 1500):
            if time.time() - t0 > 38 or not done:
                break
            i = min(done, key=lambda k: abs(np.log(noms[k] / target)))
            px, ex = done[i]
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            step = 0.12 * 512 * px * 1e-9
            base, px, ex = shoot("base%g" % noms[i], ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0 + step, y=y0))
            ax, _, ex = shoot("x+", ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0 + step, y=y0 + step))
            ay, _, ex = shoot("y+", ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            out["moves"].append({"mag": float(noms[i]), "step_px": round(0.12 * 512, 1),
                                 "x_rc": shift_px(base, ax), "y_rc": shift_px(ax, ay)})

        # beam size against the C2 lens at a low magnification
        if done:
            i = min(done, key=lambda k: abs(np.log(noms[k] / 3000)))
            px, ex = done[i]
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            for di in (-0.05, 0.05, 0.15):
                if time.time() - t0 > 48:
                    break
                m.optics.intensity = float(np.clip(int0 + di, 0.0, 1.0))
                shoot("int", ex)
    except Exception as exc:
        out["error"] = repr(exc)[:300]
    finally:
        m.optics.intensity = int0
        m.optics.spot_size_index = spot0
        mag.value = mag0
        m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
        foc.defocus = d0
    try:
        shoot("end", 1.0, False)
    except Exception as exc:
        out["end_error"] = repr(exc)[:200]
    out["time_s"] = round(time.time() - t0, 1)
    return out
```