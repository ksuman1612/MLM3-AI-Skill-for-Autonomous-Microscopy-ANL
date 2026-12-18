**Cause:** the failures come from aliasing. At 20 kx the field is 3 µm. A 130-145 µm height error with a 1° tilt moves the picture 2.3-2.5 µm (about 390-430 px of 512), so almost no overlap is left. The correlation then locks onto chance peaks (q about 8-20, against 100 or more for most true shifts). Loose quality and direction limits let two of these through as "verified".

**Repair:**
- **Coarse tilt:** now 0.25°, so 150 µm gives about 110 px. Later rounds fall back to 0.1°. A normal start should still need 4 pictures.
- **Backlash:** repeated coarse pairs are approached from one side, and a tilt step that falls short is commanded again.
- **Acceptance:** the peak quality and shift direction limits are stricter, above all for the fine ±3° check that decides `verified`.
- **Large Z moves:** the illumination is set again afterwards, because height changes the beam size on the specimen.
- **Z range:** widened to ±250 µm, since the old ±150 µm limit could block a valid correction.

```python
SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Eucentric height from image shift under small stage tilts at 20 kx: "
                        "coarse 0/0.25 deg (no aliasing up to about 170 um), then symmetric "
                        "+-3 deg with defocus contrast",
         "parameters": {}}
import time, math
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

Q_COARSE = 15.0      # correlation peak height in robust sigmas; chance peaks reach 8 to 20
Q_FINE = 20.0
Q_CAL = 20.0
CLIP = 8000.0 * 64   # camera limit at 512 px
Z_RANGE = 2.5e-4     # largest total Z change (m)


def prep(d):
    bg = ndi.gaussian_filter(d, 25)
    h = ndi.gaussian_filter(d, 1.0) / np.maximum(bg, 1.0) - 1
    s = h.std()
    h = np.clip(h, -5 * s, 5 * s)
    w = np.hanning(d.shape[0])
    return (h - h.mean()) * np.outer(w, w)


def corr(a, b):
    """Shift (x, y) in pixels of picture b against a, and the peak quality."""
    A, B = np.fft.fft2(prep(a)), np.fft.fft2(prep(b))
    X = B * np.conj(A)
    c = np.real(np.fft.ifft2(X / (np.abs(X) ** 0.5 + 1e-12)))
    n = c.shape[0]
    iy, ix = np.unravel_index(np.argmax(c), c.shape)
    med = np.median(c)
    q = (c[iy, ix] - med) / (1.4826 * np.median(np.abs(c - med)) + 1e-12)

    def sub(lo, mid, hi):
        den = lo - 2 * mid + hi
        return 0.0 if den >= 0 else float(np.clip(0.5 * (lo - hi) / den, -0.5, 0.5))

    fx = sub(c[iy, ix - 1], c[iy, ix], c[iy, (ix + 1) % n])
    fy = sub(c[iy - 1, ix], c[iy, ix], c[(iy + 1) % n, ix])
    s = np.array([(ix + n // 2) % n - n // 2 + fx, (iy + n // 2) % n - n // 2 + fy])
    return s, float(q)


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    st = m.specimen.stage
    p0 = st.position
    z0, a0 = p0.z, p0.a
    i0 = float(m.optics.intensity)
    def0 = float(foc.defocus)
    mag0 = m.optics.magnification.value
    log = []
    # u: image direction of a +Y stage step at 20 kx (logged default)
    state = {"exp": 2.0, "px": 5.872e-9, "u": np.array([-0.995, 0.10])}

    def grab():
        for _ in range(3):
            r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, state["exp"])
            d = np.asarray(r.data, float)
            state["px"] = r.metadata.binary_result.pixel_size.x
            top = float(np.percentile(d, 99.5))
            if top > 0.93 * CLIP and state["exp"] > 0.002:
                state["exp"] = max(0.001, state["exp"] * (0.5 if top < 0.99 * CLIP else 0.2))
                continue
            break
        return d

    def light():
        """Spread the beam until the whole view is evenly lit."""
        best = None
        for di in (-0.1, -0.15, 0.15, 0.2, -0.25, 0.35):
            iv = i0 + di
            if not 0 <= iv <= 1:
                continue
            m.optics.intensity = iv
            state["exp"] = 2.0
            d = grab()
            k = d.reshape(8, 64, 8, 64).mean(axis=(1, 3))
            even = k.min() / max(k.max(), 1.0)
            if k.mean() < 1000:
                even = 0.0
            if best is None or even > best[0]:
                best = (even, iv, state["exp"], d)
            if even > 0.7:
                break
        if best is None:
            return None, 0.0
        m.optics.intensity = best[1]
        state["exp"] = best[2]
        mean = float(best[3].mean())
        if 0 < mean < 0.2 * CLIP:
            state["exp"] = min(10.0, state["exp"] * 0.5 * CLIP / mean)
        return best[3], best[0]

    def tilt(deg):
        st.absolute_move(StagePosition(a=math.radians(deg)))
        return st.position.a

    def measure(d1, d2, lens, qmin, first=None):
        """Height error (m) from pictures at two tilts, and a flag for a shift
        off the tilt line. Error is None if unreliable."""
        want = math.radians(abs(d2 - d1))
        for k in range(4):
            if k == 1:
                first = None
                lens = lens - 16e-6 if lens > 0 else lens + 8e-6
            elif k >= 2:
                first = None
                st.relative_move(StagePosition(x=1.5e-6))
            foc.defocus = def0 + lens
            if first is not None:
                im1, a1 = first, st.position.a
            else:
                if abs(d2 - d1) < 2:
                    # take up the backlash: both tilts are reached from one side
                    tilt(d1 - math.copysign(0.6, d2 - d1))
                a1 = tilt(d1)
                im1 = grab()
            a2 = tilt(d2)
            if abs(a2 - a1) < 0.6 * want:
                a2 = tilt(d2)      # the first step was lost in the backlash
            im2 = grab()
            s, q = corr(im1, im2)
            par = float(np.dot(s, state["u"]))
            perp = float(abs(s[0] * state["u"][1] - s[1] * state["u"][0]))
            ds = math.sin(a2) - math.sin(a1)
            good = q > qmin and abs(ds) > 1e-3
            err = par * state["px"] / ds if good else None
            log.append([round(d1, 2), round(d2, 2), round(float(s[0]), 2),
                        round(float(s[1]), 2), round(q, 1),
                        None if err is None else round(err * 1e6, 3)])
            if good:
                return err, perp > 2.0 + 0.1 * abs(par)
        return None, True

    def calibrate():
        """Image direction of +Y; only the direction of the step is used."""
        for step in (3e-7, 5e-7):
            im1 = grab()
            st.relative_move(StagePosition(y=step))
            im2 = grab()
            s, q = corr(im1, im2)
            n = float(np.hypot(s[0], s[1]))
            log.append(["cal", round(float(s[0]), 2), round(float(s[1]), 2), round(q, 1)])
            if q > Q_CAL and n > 8:
                state["u"] = s / n
                return True
        return False

    def move_z(err):
        target = st.position.z - err
        target = min(max(target, z0 - Z_RANGE), z0 + Z_RANGE)
        st.absolute_move(StagePosition(z=target))

    verified = False
    residual = None
    message = ""
    try:
        v = list(m.optics.magnification.available_values)
        idx = [i for i, x in enumerate(v) if "LM" not in str(x.objective_lens_mode)]
        sel = min(idx, key=lambda i: abs(v[i].nominal - 20000))
        m.optics.magnification.value = v[sel]
        first, even = light()
        if even < 0.3:
            message = "field not evenly lit"
        if abs(math.degrees(a0)) > 0.05:
            first = None
        # small tilts keep the shift well inside the 3 um view
        for rnd, small in enumerate((0.25, 0.1, 0.25)):
            lens = 8e-6 if rnd else 0.0
            err, odd = measure(0.0, small, lens, Q_COARSE, first)
            first = None
            if err is None:
                message = "no reliable coarse shift"
                continue
            if odd:
                # shift is not along the expected line: measure the line and repeat
                calibrate()
                err, odd = measure(0.0, small, 8e-6, Q_COARSE)
                if err is None or odd:
                    message = "shift direction inconsistent"
                    continue
            move_z(err)
            if abs(err) > 40e-6:
                # a large height change alters the beam size on the specimen
                light()
            sgn = 1
            for _ in range(4):
                e, odd = measure(3.0 * sgn, -3.0 * sgn, 8e-6, Q_FINE)
                sgn = -sgn
                if e is None or odd or abs(e) > 8e-6:
                    break
                move_z(e)
                if abs(e) < 1e-6:
                    verified = True
                    residual = e
                    break
            if verified:
                message = "ok"
                break
            message = "fine measurement did not converge"
            calibrate()
    except Exception as ex:
        verified = False
        message = "error: " + str(ex)[:200]
    finally:
        if not verified:
            st.absolute_move(StagePosition(z=z0))
        st.absolute_move(StagePosition(a=a0))
        foc.defocus = def0
        m.optics.intensity = i0
        m.optics.magnification.value = mag0

    return {"verified": bool(verified), "message": message,
            "z_change_um": round((st.position.z - z0) * 1e6, 3),
            "last_correction_um": None if residual is None else round(residual * 1e6, 3),
            "u": [round(float(x), 3) for x in state["u"]],
            "exposure_s": state["exp"], "log": log, "time_s": round(time.time() - t0, 1)}
```