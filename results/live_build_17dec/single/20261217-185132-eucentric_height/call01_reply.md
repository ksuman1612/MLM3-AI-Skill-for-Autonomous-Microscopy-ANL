I'm starting with an experiment, because four things would otherwise be guesses:
- how C2 intensity and beam offset light the 20 kx view
- image contrast against defocus
- the sign and gain of the tilt, Y and Z shifts
- the time each step takes

20 kx looks right for the whole job. Its 3 um field tolerates a 50 um height error at about 1° of tilt. A 0.5 um error at ±10° still moves the picture by about 170 nm, or roughly 29 px. The experiment changes one control at a time and records correlation shifts with their peak quality.

```experiment
SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Measure illumination, contrast, tilt/Y/Z image shifts at 20 kx", "parameters": {}}
import time, math
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def corr(a, b):
    def prep(d):
        d = np.asarray(d, float)
        bg = ndi.gaussian_filter(d, 25)
        h = ndi.gaussian_filter(d, 1.0) / np.maximum(bg, 1.0) - 1
        h = np.clip(h, -5 * h.std(), 5 * h.std())
        w = np.hanning(d.shape[0])
        return (h - h.mean()) * np.outer(w, w)
    A, B = np.fft.fft2(prep(a)), np.fft.fft2(prep(b))
    X = B * np.conj(A)
    c = np.real(np.fft.ifft2(X / (np.abs(X) ** 0.5 + 1e-12)))
    n = c.shape[0]
    iy, ix = np.unravel_index(np.argmax(c), c.shape)
    q = (c[iy, ix] - np.median(c)) / (1.4826 * np.median(np.abs(c - np.median(c))) + 1e-12)
    return [int((ix + n // 2) % n - n // 2), int((iy + n // 2) % n - n // 2), round(float(q), 1)]


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    out = {"log": []}
    foc = m.optics.focusing.tem
    st = m.specimen.stage

    def grab(label, exp=0.5):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exp)
        d = np.asarray(r.data, float)
        k = d.reshape(4, 128, 4, 128).mean(axis=(1, 3))
        c = d[128:384, 128:384]
        hp = ndi.gaussian_filter(c, 1) / np.maximum(ndi.gaussian_filter(c, 25), 1) - 1
        p = st.position
        out["log"].append([label, round(time.time() - t0, 1), int(d.mean()), int(k.min()), int(k.max()),
                           round(float(hp.std()), 4), round(math.degrees(p.a), 3), round(p.z * 1e6, 2)])
        out["px_nm"] = r.metadata.binary_result.pixel_size.x * 1e9
        return d, k

    v = list(m.optics.magnification.available_values)
    out["mags"] = [[i, int(x.nominal), str(x.objective_lens_mode)[-4:]] for i, x in enumerate(v)]
    i0 = float(m.optics.intensity)
    out["i0"] = i0
    out["spot"] = int(m.optics.spot_size_index)
    bs = m.optics.deflectors.beam_shift
    out["beam_shift"] = [bs.x, bs.y]
    p = st.position
    out["stage0"] = [p.x, p.y, p.z, p.a]
    out["def0"] = float(foc.defocus)
    old = m.optics.magnification.value
    grab("start100k")
    sel = min([i for i, x in enumerate(v) if "LM" not in str(x.objective_lens_mode)],
              key=lambda i: abs(v[i].nominal - 20000))
    m.optics.magnification.value = v[sel]
    out["sel"] = sel
    best = None
    for di in (0.0, -0.1, 0.1, 0.2, 0.35):
        iv = i0 + di
        if not 0 <= iv <= 1:
            continue
        m.optics.intensity = iv
        d, k = grab("I%.3f" % iv)
        s = k.min() / max(k.max(), 1.0) if k.mean() > 100 else 0
        out.setdefault("blocks", []).append([round(iv, 3), [[int(x) for x in row] for row in k]])
        if best is None or s > best[0]:
            best = (s, iv)
    m.optics.intensity = best[1]
    out["I_used"] = best[1]
    ref, _ = grab("ref")
    sh = out["shifts"] = {}
    for df in (-4e-6, 4e-6):
        foc.defocus = out["def0"] + df
        d, _ = grab("df%+.0f" % (df * 1e6))
        sh["df%+.0f" % (df * 1e6)] = corr(ref, d)
    foc.defocus = out["def0"]

    def tilt(deg):
        st.absolute_move(StagePosition(a=math.radians(deg)))

    for a in (0.5, 1.0, 2.0):
        tilt(a)
        d, _ = grab("tilt%.1f" % a)
        sh["ref->tilt%.1f" % a] = corr(ref, d)
        last = d
    st.relative_move(StagePosition(y=3e-7))
    d, _ = grab("y+300nm")
    sh["tilt2->y+300nm"] = corr(last, d)
    tilt(0.0)
    b0, _ = grab("back0")
    sh["ref->back0(with y)"] = corr(ref, b0)
    for dz in (5e-6, -10e-6):
        st.relative_move(StagePosition(z=dz))
        d, _ = grab("z%+.0f" % (dz * 1e6))
        sh["z%+.0f" % (dz * 1e6)] = corr(b0, d)
        b0 = d
        tilt(0.5)
        e, _ = grab("z tilt0.5")
        sh["z%+.0f tilt0->0.5" % (dz * 1e6)] = corr(d, e)
        tilt(0.0)
    tm = time.time()
    tilt(10.0)
    out["t_tilt10"] = round(time.time() - tm, 2)
    tilt(0.0)
    m.optics.intensity = i0
    m.optics.magnification.value = old
    out["t"] = round(time.time() - t0, 1)
    return out
```